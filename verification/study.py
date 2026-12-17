"""Run from the checkout root with python -m verification.study."""

import cmath
import csv
import math
from dataclasses import asdict
from pathlib import Path

from aerolab import NACA4, Solution, solve

from .compare import MESHES, compare
from .joukowski import CASES, ORDERS, REFERENCE_TOL

OUTPUT = Path(__file__).resolve().parents[1] / "build" / "b3-verification"
NACA_CASES = (("0012", 4), ("2412", 0), ("2412", 4))


def _write(filename, rows):
    with (OUTPUT / filename).open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _diagnostics(case: str, result: Solution):
    lengths = result.panels.lengths
    return {
        "case": case,
        "alpha_deg": result.alpha_deg,
        "n": result.panels.n_panels,
        "length_min_m": lengths.min(),
        "length_max_m": lengths.max(),
        "cl": result.cl,
        "cl_circulation": result.cl_circulation,
        "cm_c4": result.cm_c4,
        "cd_pressure": result.cd_pressure,
        **asdict(result.diagnostics),
    }


def main() -> None:
    from .plots import plot_errors, plot_pressure

    references, quadrature, diagnostics, comparisons, surfaces = [], [], [], [], []
    loads = {s.name: s.checked_loads() for s in CASES}
    for s in CASES:
        cm = loads[s.name][ORDERS[-1]][2]
        references.append(
            {
                "case": s.name,
                "a": 1,
                "center_x": s.center.real,
                "center_y": s.center.imag,
                "radius": s.radius,
                "theta_te_rad": s.theta_te,
                "q_le_rad": s.q_le,
                "raw_chord": abs(s.chord_vector),
                "chord_angle_rad": cmath.phase(s.chord_vector),
                "alpha_map_deg": math.degrees(s.alpha_map),
                "alpha_deg": s.alpha_deg,
                "chord_m": 1,
                "speed_m_s": 1,
                "circulation_m2_s": s.circulation,
                "cl_exact": s.cl,
                "cm_quadrature": cm,
                "cm_residue": s.moment_from_residue(),
                "reference_tol": REFERENCE_TOL,
            }
        )
        for order, (cl, cd, moment) in loads[s.name].items():
            quadrature.append(
                {
                    "case": s.name,
                    "points": order,
                    "cl": cl,
                    "cd": cd,
                    "cm_c4": moment,
                    "cl_error": cl - s.cl,
                    "cm_error": moment - s.moment_from_residue(),
                }
            )

        previous = None
        for n in MESHES:
            result, errors, samples = compare(s, n, cm)
            row = _diagnostics(s.name, result)
            diagnostics.append(row)
            rates = {}
            for key in ("cl_abs", "cl_circulation_abs", "cm_abs", "cp_rms", "cp_max"):
                rates[key + "_rate"] = (
                    math.log2(previous[key] / errors[key]) if previous else ""
                )
            comparisons.append({**row, **errors, **rates})
            previous = errors
            surfaces.extend(
                {"case": s.name, "n": n, **dict(zip(samples, values, strict=True))}
                for values in zip(*samples.values(), strict=True)
            )
            print(
                f"{s.name:10} N={n:3}  Cl={result.cl:.8f}  Cm={result.cm_c4:.8f}"
                f"  Cp RMS={errors['cp_rms']:.6f}  max={errors['cp_max']:.6f}"
            )

    for code, alpha in NACA_CASES:
        for n in MESHES:
            result = solve(NACA4(code), alpha_deg=alpha, n_panels=n)
            diagnostics.append(_diagnostics(f"NACA{code}", result))

    OUTPUT.mkdir(parents=True, exist_ok=True)
    _write("reference.csv", references)
    _write("quadrature.csv", quadrature)
    _write("diagnostics.csv", diagnostics)
    _write("errors.csv", comparisons)
    _write("surface.csv", surfaces)
    plot_pressure(OUTPUT / "pressure.png", surfaces)
    plot_errors(OUTPUT / "errors.png", comparisons)
    print(f"Saved study to {OUTPUT}")


if __name__ == "__main__":
    main()
