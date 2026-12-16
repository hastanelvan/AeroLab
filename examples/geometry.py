"""Export the two B1 profiles and their panel directions without opening a GUI."""

from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from aerolab import NACA4, PanelGeometry, build_panels

OUTPUT = Path(__file__).resolve().parents[1] / "build" / "b1-geometry"
CHORD_M = 1.0
N_PANELS = 80
INK, TEAL, ORANGE = "#17344b", "#007b80", "#c3541f"


def plot_geometry(section: NACA4, panels: PanelGeometry, path: Path) -> None:
    fig = Figure(figsize=(10, 7.6), dpi=150)
    profile, detail = fig.subplots(2, 1)
    fig.subplots_adjust(left=0.09, right=0.97, top=0.83, bottom=0.09, hspace=0.52)
    fig.text(
        0.09, 0.93, f"NACA {section.designation}", color=INK, size=20, weight="bold"
    )
    fig.text(
        0.97,
        0.935,
        f"{section.chord:.2f} m chord    /    {panels.n_panels} panels"
        "    /    Closed trailing edge",
        ha="right",
        color=INK,
        size=11,
    )

    x, y = panels.endpoints.T
    for ax, title in [(profile, "Section profile"), (detail, "Panel geometry")]:
        ax.set_title(title, loc="left", pad=12, color=INK, weight="bold")
        ax.set(xlabel="x (m)", ylabel="y (m)", xlim=(-0.055, 1.055), ylim=(-0.13, 0.15))
        ax.set_aspect("equal", adjustable="box")
        ax.set_axisbelow(True)
        ax.grid(color="#e2e9ee", linewidth=0.7)
        ax.spines[:].set_color("#c5d1d9")
        ax.tick_params(colors="#496276", labelsize=9, length=3)
        ax.fill(x, y, color="#e1f1f2")

    profile.plot(x, y, color=INK, lw=1.8, label="Surface")
    stations = np.linspace(0, 1, 301)
    heights, _ = section.mean_line(stations)
    profile.plot(stations * section.chord, heights, "--", color=TEAL, label="Mean line")
    profile.legend(
        loc="lower right", bbox_to_anchor=(1, 1.018), frameon=False, ncols=2, fontsize=9
    )
    for label, edge, shift in [("LE", 0, -20), ("TE", section.chord, 7)]:
        profile.annotate(
            label,
            (edge, 0),
            (shift, 0),
            textcoords="offset points",
            va="center",
            fontsize=9,
            color=INK,
        )

    detail.plot(x, y, ".-", color=INK, markersize=3.8, lw=1)
    # Sample both directions sparsely so adjacent arrows stay distinguishable.
    for indices, vectors, length, color, pivot, label, key_x in [
        (
            slice(10, None, 20),
            panels.tangents,
            0.042,
            TEAL,
            "middle",
            "Tangent (CCW)",
            0.60,
        ),
        (
            slice(2, None, 5),
            panels.normals,
            0.047,
            ORANGE,
            "tail",
            "Outward normal",
            0.81,
        ),
    ]:
        arrows = detail.quiver(
            *panels.midpoints[indices].T,
            *(length * vectors[indices]).T,
            angles="xy",
            scale_units="xy",
            scale=1,
            width=0.003,
            color=color,
            pivot=pivot,
            zorder=3,
        )
        detail.quiverkey(
            arrows, key_x, 1.08, length, label, labelpos="E", fontproperties={"size": 9}
        )
    fig.savefig(path)


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for code in ("0012", "2412"):
        section = NACA4(code, chord=CHORD_M)
        panels = build_panels(section.coordinates(N_PANELS))
        base = OUTPUT / f"naca{code}"
        np.savetxt(
            base.with_suffix(".csv"),
            np.column_stack((np.arange(panels.n_panels + 1), panels.endpoints)),
            fmt=("%d", "%.17g", "%.17g"),
            delimiter=",",
            header="endpoint_index,x_m,y_m",
            comments="",
        )
        plot_geometry(section, panels, base.with_suffix(".png"))
        print(
            f"NACA {code} | chord {section.chord:g} m | {panels.n_panels} panels | "
            f"closed trailing edge | {base}.csv and {base}.png"
        )


if __name__ == "__main__":
    main()
