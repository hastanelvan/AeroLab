"""Plot the records written by the B3 study."""

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import ScalarFormatter

from .compare import MESHES
from .joukowski import CASES, TAU

INK = "#19384e"
COLORS = ("#00767a", "#bc481c")


def _figure(title):
    fig = Figure(figsize=(11, 7.4), dpi=135)
    axes = fig.subplots(2, 2)
    fig.subplots_adjust(
        left=0.08, right=0.97, bottom=0.09, top=0.84, hspace=0.48, wspace=0.25
    )
    fig.text(0.08, 0.93, title, size=17, weight="bold", color=INK)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(color="#dce6e9", linewidth=0.7)
        ax.spines[:].set_color("#c5d1d9")
        ax.tick_params(colors=INK, labelsize=9)
    return fig, axes


def plot_pressure(path, rows):
    fig, axes = _figure("Joukowski sections   /   Surface pressure at +4°")
    for col, case in enumerate(CASES):
        upper, lower = axes[:, col]
        upper.set_title(case.name.capitalize(), loc="left", color=INK, weight="bold")
        q = np.linspace(0, TAU, 1601)
        z, _, vt = case.surface(q)
        upper.plot(z.real, 1 - vt**2, color=INK, lw=1.5, label="Analytical")
        for n, color in zip((80, 640), COLORS, strict=True):
            data = [r for r in rows if r["case"] == case.name and r["n"] == n]
            x = np.array([r["x_ref_m"] for r in data])
            cp = np.array([r["cp"] for r in data])
            err = np.array([r["cp_error"] for r in data])
            phase = np.array([r["q_rad"] for r in data])
            upper.plot(
                x,
                cp,
                "o",
                ms=3.5 if n == 80 else 1.4,
                color=color,
                markerfacecolor="none",
                markeredgewidth=0.8,
                label=f"N = {n}",
            )
            # Both ends of the curve are retained. Separate the sides at the
            # analytical nose, which need not be a polygon vertex.
            for mask in (phase <= case.q_le, phase > case.q_le):
                lower.plot(1 - x[mask], err[mask], ".-", ms=3, lw=1.2, color=color)
        upper.invert_yaxis()
        upper.set(xlabel="Smooth station  x/c", ylabel="Cp  (inverted)")
        lower.set_xscale("log")
        lower.invert_xaxis()
        lower.set(
            xlabel="1 − x/c   (trailing edge to the right)", ylabel="Cp − analytical Cp"
        )
        lower.axhline(0, lw=0.7, color=INK)
        lower.set_title("Signed pressure error", loc="left", color=INK)
    axes[0, 1].legend(
        loc="lower right",
        bbox_to_anchor=(1.02, 1.22),
        frameon=False,
        ncols=3,
        fontsize=9,
    )
    fig.savefig(path)


def plot_errors(path, rows):
    fig, axes = _figure("Joukowski sections   /   Error by panel count")
    for case, color in zip(CASES, COLORS, strict=True):
        data = [r for r in rows if r["case"] == case.name]
        for ax, title, key, second, factor in [
            (
                axes[0, 0],
                "Relative lift error (%)",
                "cl_rel",
                "cl_circulation_rel",
                100,
            ),
            (axes[0, 1], "Absolute quarter-chord moment error", "cm_abs", None, 1),
            (axes[1, 0], "Length-weighted RMS pressure error", "cp_rms", None, 1),
            (
                axes[1, 1],
                "Maximum absolute pressure error",
                "cp_max",
                "cp_max_to_98",
                1,
            ),
        ]:
            ax.set_title(
                title,
                loc="left",
                size=11,
                color=INK,
                weight="bold",
                pad=17 if second else 6,
            )
            ax.plot(
                MESHES,
                [factor * r[key] for r in data],
                "o-",
                ms=4,
                lw=2,
                color=color,
                label=case.name.capitalize(),
            )
            if second:
                ax.plot(
                    MESHES,
                    [factor * r[second] for r in data],
                    "s--",
                    color=color,
                    ms=4,
                    markerfacecolor="white",
                )
    for ax in axes.flat:
        ax.set_xscale("log", base=2)
        ax.set_xticks(MESHES)
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.set_xlabel("Total panels")
        ax.set_ylim(bottom=0)
    for ax, note in [
        (axes[0, 0], "Solid = pressure     Dashed = circulation"),
        (axes[1, 1], "Solid = full     Dashed = x/c ≤ 0.98"),
    ]:
        ax.text(0.02, 1.015, note, transform=ax.transAxes, color=INK, fontsize=8)
    axes[0, 1].legend(
        loc="lower right",
        bbox_to_anchor=(1.02, 1.23),
        frameon=False,
        ncols=2,
        fontsize=10,
    )
    fig.savefig(path)
