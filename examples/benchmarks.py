"""Write the B2 baseline, refinement diagnostics and two pressure plots."""

import csv
from dataclasses import asdict
from pathlib import Path

from matplotlib.figure import Figure

from aerolab import NACA4, Solution, solve

OUTPUT = Path(__file__).resolve().parents[1] / "build" / "b2-benchmarks"
CASES = [("0012", 0), ("0012", 4), ("0012", -4), ("2412", 0), ("2412", 4)]


def summary(result: Solution) -> dict[str, str | float]:
    return {
        "naca": result.section.designation,
        "alpha_deg": result.alpha_deg,
        "chord_m": result.section.chord,
        "speed_m_s": result.speed,
        "n_panels": result.panels.n_panels,
        "gamma_m_s": result.gamma,
        "circulation_m2_s": result.circulation,
        "cl": result.cl,
        "cl_circulation": result.cl_circulation,
        "cm_c4": result.cm_c4,
        "cd_pressure": result.cd_pressure,
        **asdict(result.diagnostics),
    }


def write_summary(filename: str, results: list[Solution]) -> None:
    with (OUTPUT / filename).open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary(results[0])))
        writer.writeheader()
        writer.writerows(summary(r) for r in results)


def write_surfaces(results: list[Solution]) -> None:
    with (OUTPUT / "surface.csv").open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "naca",
                "alpha_deg",
                "panel",
                "side",
                "x_m",
                "y_m",
                "length_m",
                "sigma_m_s",
                "vt_over_u",
                "cp",
            ]
        )
        for r in results:
            for i, (x, y) in enumerate(r.panels.midpoints):
                side = "upper" if i < r.panels.n_panels // 2 else "lower"
                writer.writerow(
                    [
                        r.section.designation,
                        r.alpha_deg,
                        i,
                        side,
                        x,
                        y,
                        r.panels.lengths[i],
                        r.sigma[i],
                        r.vt_over_u[i],
                        r.cp[i],
                    ]
                )


def plot_cp(r: Solution) -> None:
    fig = Figure(figsize=(9, 5), dpi=160)
    ax = fig.subplots()
    fig.subplots_adjust(left=0.105, right=0.96, top=0.78, bottom=0.14)
    title = f"NACA {r.section.designation}   /   α = {r.alpha_deg:g}°"
    fig.text(0.105, 0.90, title, fontsize=18, weight="bold", color="#17344b")
    fig.text(
        0.105,
        0.83,
        f"{r.panels.n_panels} panels   ·   {r.section.chord:g} m chord   ·   "
        f"{r.speed:g} m/s   ·   Closed trailing edge",
        color="#496276",
    )
    x = r.panels.midpoints[:, 0] / r.section.chord
    half = r.panels.n_panels // 2
    ax.plot(x[:half], r.cp[:half], "o-", ms=3, lw=1.8, color="#00777c", label="Upper")
    ax.plot(x[half:], r.cp[half:], "s--", ms=3, lw=1.5, color="#b54a15", label="Lower")
    ax.set(
        xlabel="Chordwise position  x/c",
        ylabel="Pressure coefficient  Cp  (inverted)",
        xlim=(-0.015, 1.015),
    )
    ax.invert_yaxis()
    ax.set_axisbelow(True)
    ax.grid(color="#e2e9ee")
    ax.axhline(0, color="#859aa9", lw=0.8, zorder=1)
    ax.spines[:].set_color("#c5d1d9")
    ax.tick_params(colors="#496276")
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.02), frameon=False, ncols=2)
    fig.savefig(OUTPUT / f"naca{r.section.designation}_alpha{r.alpha_deg:g}_cp.png")


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    baseline = {
        (code, angle): solve(
            NACA4(code, chord=1.0), alpha_deg=angle, speed=1.0, n_panels=80
        )
        for code, angle in CASES
    }
    write_summary("summary.csv", list(baseline.values()))
    write_surfaces(list(baseline.values()))
    refinement = []
    for code in ("0012", "2412"):
        for n in (40, 80, 160):
            case = (
                baseline[code, 4]
                if n == 80
                else solve(NACA4(code), alpha_deg=4, n_panels=n)
            )
            refinement.append(case)
    write_summary("refinement.csv", refinement)
    plot_cp(baseline["0012", 4])
    plot_cp(baseline["2412", 0])
    print(f"Wrote B2 tables and pressure plots to {OUTPUT}")


if __name__ == "__main__":
    main()
