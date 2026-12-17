"""Optional matched-node comparison using the owner-supplied XFOIL 6.99 build."""

import argparse
import csv
import hashlib
import re
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from aerolab import NACA4, solve

BUILD = Path(__file__).resolve().parents[1] / "build"
EXE_SHA256 = "c17342f84ae260c2b11a74cd0e2fb8189a5f8954c6bb7a8467a0f27055c7faea"
ANGLES = (-4, 0, 4)
CODES = ("0012", "2412")
MESHES = (80, 160)


def _run(exe, folder, code, n):
    folder.mkdir()
    data = BUILD / "b4-studies" / f"naca{code}-{n}.dat"
    points = NACA4(code).coordinates(n)
    if not np.array_equal(np.loadtxt(data), points):
        raise ValueError(f"Prepared nodes differ from AeroLab coordinates in {data}")
    # Give LOAD a label so it never prompts for a name. Preserve all data rows.
    (folder / "foil.dat").write_bytes(f"AeroLab {code}\n".encode() + data.read_bytes())
    commands = [
        "PLOP",
        "G",
        "",
        "LOAD foil.dat",
        "PCOP",
        "PSAV nodes.dat",
        "OPER",
        "MACH 0",
        "PACC",
        "polar.dat",
        "",
    ]
    for alpha in ANGLES:
        commands.extend([f"ALFA {alpha}", f"CPWR cp{alpha}.dat"])
    commands.extend(["PACC", "", "QUIT", ""])
    deck = folder / "input.txt"
    deck.write_text("\n".join(commands), encoding="ascii", newline="\r\n")
    with deck.open("rb") as stdin, (folder / "console.txt").open("wb") as log:
        subprocess.run(
            [str(exe)],
            cwd=folder,
            stdin=stdin,
            stdout=log,
            stderr=subprocess.STDOUT,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
            timeout=15,
            check=True,
        )


def _coordinates(actual, expected, digits):
    # PSAV and CPWR use fixed decimals. Allow one single-precision ulp at x=1.
    limit = 0.5 * 10**-digits + np.finfo(np.float32).eps
    if actual.shape != expected.shape or not np.allclose(
        actual, expected, rtol=0, atol=limit
    ):
        raise ValueError("XFOIL changed the node count, coordinates or ordering")
    return np.max(np.abs(actual - expected))


def _polar(folder, code, points):
    log = (folder / "console.txt").read_text("ascii")
    polar = (folder / "polar.dat").read_text("ascii")
    if not (
        "XFOIL Version 6.99" in log
        and "Counterclockwise ordering" in log
        and re.search(r"reference location, currently\s+0\.25000\s+0\.00000", log)
        and ".OPERia" in log
        and ".OPERv" not in log
        and f"Calculated polar for: AeroLab {code}" in polar
        and re.search(r"Mach =\s+0\.000\s+Re =\s+0\.000 e 6", polar)
    ):
        raise ValueError(f"Unconfirmed XFOIL conditions in {folder}")
    if not np.array_equal(np.loadtxt(folder / "foil.dat", skiprows=1), points):
        raise ValueError("Input geometry differs from the AeroLab contour")
    deviation = _coordinates(np.loadtxt(folder / "nodes.dat"), points, 6)
    lines = polar.splitlines()
    start = next(i for i, line in enumerate(lines) if line.strip().startswith("alpha"))
    if lines[start].split()[:5] != ["alpha", "CL", "CD", "CDp", "CM"]:
        raise ValueError("Unexpected polar columns")
    rows = np.loadtxt(lines[start + 2 :], ndmin=2)
    if not np.array_equal(rows[:, 0], ANGLES) or not np.isfinite(rows).all():
        raise ValueError("Missing or nonfinite polar results")
    return deviation, rows[:, [1, 4]]


def _pressure(folder, code, angle, points, cl, cm):
    lines = (folder / f"cp{angle}.dat").read_text("ascii").splitlines()
    if not (
        lines[0].strip() == f"AeroLab {code}"
        and float(lines[1].split()[2]) == angle
        and lines[2].split() == ["#", "x", "y", "Cp"]
    ):
        raise ValueError("Unexpected CPWR header")
    data = np.loadtxt(lines[3:])
    if data.shape != (len(points), 3) or not np.isfinite(data).all():
        raise ValueError("Missing or nonfinite CPWR data")
    deviation = _coordinates(data[:, :2], points, 5)
    cp = data[:, 2]
    mean = (cp[:-1] + cp[1:]) / 2
    # Independent check of native loads using linear pressure on each segment.
    dr = np.diff(points, axis=0)
    arm = (points[1:] + points[:-1]) / 2 - [0.25, 0]
    alpha = np.deg2rad(angle)
    lift = mean @ dr @ [np.cos(alpha), np.sin(alpha)]
    moment = -np.sum(mean[:, None] * arm * dr + np.diff(cp)[:, None] * dr**2 / 12)
    # Polar precision 1e-4, Cp precision 1e-5 on a perimeter near 2.
    if max(abs(lift - cl), abs(moment - cm)) > 7e-5:
        raise ValueError("Nodal pressure integration disagrees with native loads")
    return cp, deviation, lift - cl, moment - cm


def _norms(delta, lengths):
    return {
        "rms": np.sqrt(np.average(delta**2, weights=lengths)),
        "max": np.max(abs(delta)),
    }


def _write(path, rows):
    with path.open("w", encoding="ascii", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def report(root):
    """Validate raw outputs before writing any comparison tables."""
    results, fields, sensitivity = [], [], []
    for code in CODES:
        foil = NACA4(code)
        coarse = {}
        for n in MESHES:
            folder = root / f"naca{code}-{n}"
            points = foil.coordinates(n)
            node_error, loads = _polar(folder, code, points)
            for alpha, (cl, cm) in zip(ANGLES, loads, strict=True):
                cp, xy_error, dl, dm = _pressure(folder, code, alpha, points, cl, cm)
                r = solve(foil, alpha_deg=alpha, speed=1, n_panels=n)
                mid = (cp[:-1] + cp[1:]) / 2
                diff = r.cp - mid
                key = dict(naca4=code, alpha_deg=alpha, n_panels=n)
                row = dict(
                    **key,
                    xf_cl=cl,
                    xf_cm_c4=cm,
                    psav_max=node_error,
                    cpwr_max=xy_error,
                    cl_closure=dl,
                    cm_closure=dm,
                )
                for name, value, ref in (
                    ("cl_pressure", r.cl, cl),
                    ("cl_circulation", r.cl_circulation, cl),
                    ("cm_c4", r.cm_c4, cm),
                ):
                    row[name] = value
                    row[name + "_abs"] = abs(value - ref)
                    # Require polar rounding half-width <= 0.5% of the denominator.
                    row[name + "_rel"] = (
                        abs(value - ref) / abs(ref) if abs(ref) >= 0.01 else ""
                    )
                for label, side in (
                    ("upper", slice(0, n // 2)),
                    ("lower", slice(n // 2, n)),
                ):
                    for metric, val in _norms(
                        diff[side], r.panels.lengths[side]
                    ).items():
                        row[f"cp_{label}_{metric}"] = val
                results.append(row)
                for i, (x, y) in enumerate(r.panels.midpoints):
                    fields.append(
                        dict(
                            **key,
                            panel=i,
                            surface="upper" if i < n // 2 else "lower",
                            x_mid_m=x,
                            y_mid_m=y,
                            length_m=r.panels.lengths[i],
                            cp=r.cp[i],
                            xf_cp_start=cp[i],
                            xf_cp_end=cp[i + 1],
                            xf_cp_mid=mid[i],
                            cp_difference=diff[i],
                        )
                    )
                if n == MESHES[0]:
                    coarse[alpha] = (cl, cm, cp, points)
                else:
                    cl0, cm0, cp0, points0 = coarse[alpha]
                    # Each second fine node shares the same cosine station.
                    if not np.array_equal(points[::2], points0):
                        raise ValueError("Expected nested cosine stations")
                    delta = cp[::2] - cp0
                    nose = len(delta) // 2
                    sensitivity.append(
                        dict(
                            naca4=code,
                            alpha_deg=alpha,
                            xf_cl_change=cl - cl0,
                            xf_cm_change=cm - cm0,
                            upper_common_node_max=max(abs(delta[: nose + 1])),
                            lower_common_node_max=max(abs(delta[nose:])),
                        )
                    )
    _write(root / "comparison.csv", results)
    _write(root / "pressure.csv", fields)
    _write(root / "resolution.csv", sensitivity)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, help="Path to the reviewed xfoil.exe")
    exe = parser.parse_args().executable.resolve(strict=True)
    if hashlib.sha256(exe.read_bytes()).hexdigest() != EXE_SHA256:
        parser.error("This study targets the documented XFOIL 6.99 executable only.")
    output = BUILD / "b4-xfoil"
    output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="matched-", dir=output))
    print(root)
    for code in CODES:
        for n in MESHES:
            _run(exe, root / f"naca{code}-{n}", code, n)
    report(root)


if __name__ == "__main__":
    main()
