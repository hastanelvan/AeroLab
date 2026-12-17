"""Reproduce the AeroLab side of the B4 studies, without any external executable."""

import csv
from pathlib import Path

import numpy as np

from aerolab import NACA4
from aerolab.analysis import Case, compare, refine, sweep
from aerolab.exports import summary_csv, surface_csv
from dashboard.plots import render, render_field

OUTPUT = Path(__file__).resolve().parents[1] / "build" / "b4-studies"


def tunnel_comparison():
    """NASA TM-4074 Table I, M=0.15, Re=5.97 million, free transition, |α|≤5°."""
    angles = (-4.05, -2.00, 0.05, 1.98, 4.18)
    measured = (-0.4280, -0.2150, 0.0040, 0.2080, 0.4520)
    section = NACA4("0012", chord=0.6010)
    with (OUTPUT / "tunnel.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            [
                "naca4",
                "chord_m",
                "speed_m_s",
                "alpha_deg",
                "n_panels",
                "cl_measured",
                "cl_pressure",
                "signed_difference",
                "abs_difference",
            ]
        )
        for n in (320, 640):
            results = sweep(Case(section, n_panels=n), angles)
            for r, cl in zip(results, measured, strict=True):
                writer.writerow(
                    [
                        section.designation,
                        section.chord,
                        r.speed,
                        r.alpha_deg,
                        n,
                        cl,
                        r.cl,
                        r.cl - cl,
                        abs(r.cl - cl),
                    ]
                )
            secant = (results[-1].cl - results[0].cl) / (angles[-1] - angles[0])
            print(f"NACA 0012, {n} panels, pressure lift secant {secant:.8f}/deg")


def main():
    OUTPUT.mkdir(exist_ok=True, parents=True)
    studies = []
    for code in ("0012", "2412"):
        section = NACA4(code)
        for n in (80, 160, 320):
            case = Case(section, n_panels=n)
            results = sweep(case, range(-8, 9, 2))
            studies.extend(results)
            if n <= 160:
                # XFOIL plain format. Retain both copies of the trailing edge.
                np.savetxt(OUTPUT / f"naca{code}-{n}.dat", results[0].panels.endpoints)
            else:
                (OUTPUT / f"naca{code}-sweep.png").write_bytes(
                    render("Angle sweep", results)
                )
    (OUTPUT / "summary.csv").write_bytes(summary_csv(studies))
    (OUTPUT / "surface.csv").write_bytes(surface_csv(studies))

    baseline = Case(NACA4("2412"))
    pair = compare(baseline, "0012")
    meshes = refine(baseline)
    (OUTPUT / "refinement.csv").write_bytes(summary_csv(meshes))
    (OUTPUT / "refinement.png").write_bytes(render("Mesh refinement", meshes))
    (OUTPUT / "comparison.png").write_bytes(render("Compare airfoils", pair))
    (OUTPUT / "flow.png").write_bytes(render_field(pair[0]))
    tunnel_comparison()
    print(f"Wrote AeroLab results to {OUTPUT}")


if __name__ == "__main__":
    main()
