"""Render the same self-contained PNG for the dashboard and its download."""

import json
from io import BytesIO
from threading import Lock

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

from aerolab import Solution

_RENDER_LOCK = Lock()  # Matplotlib shares font and renderer state across sessions.
INK = "#17334B"
MUTED = "#465E72"
BLUE = "#1261A0"
TEAL = "#078575"
RUST = "#BF521F"
WIDTH = 10.8


def _header(fig, title, settings):
    y = 1 - 0.28 / fig.get_figheight()
    fig.text(0.068, y, title, va="center", weight="bold", color=INK, fontsize=14)
    fig.text(0.978, y, settings, va="center", ha="right", color=MUTED, fontsize=10)


def _style(ax):
    ax.set_axisbelow(True)
    ax.grid(color="#DFE8EE", lw=0.7)
    ax.spines[:].set_color("#CAD8E2")
    ax.tick_params(colors=MUTED, labelsize=9, length=0, pad=5)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))


def _surfaces(results):
    # Keep equal physical x and y scales even for thick or cambered profiles.
    traces = [r.panels.endpoints / r.section.chord for r in results]
    xy = np.concatenate(traces)
    lo, hi = xy.min(axis=0) - 0.018, xy.max(axis=0) + 0.018
    profile_height = WIDTH * 0.9 * (hi[1] - lo[1]) / (hi[0] - lo[0])
    height = profile_height + 4.28
    fig = Figure(figsize=(WIDTH, height), dpi=165)
    shape = fig.add_axes([0.078, 3.76 / height, 0.9, profile_height / height])
    cp, vt = [
        fig.add_axes([left, 0.52 / height, 0.399, 2.37 / height])
        for left in (0.078, 0.579)
    ]
    shape.set(aspect="equal", ylim=(lo[1], hi[1]), ylabel="y/c")
    shape.set_xlabel("x/c", loc="right")
    cp.set_ylabel("Pressure coefficient  Cp  (inverted)")
    cp.invert_yaxis()
    vt.set_ylabel("Signed tangential velocity  Vt/U")
    for ax in (shape, cp, vt):
        _style(ax)
        ax.set_xlim(lo[0], hi[0])
        ax.set_xticks(np.linspace(0, 1, 6))
        ax.axhline(0, color="#98AEBC", lw=0.85, zorder=1)
    shape.yaxis.set_major_locator(MaxNLocator(nbins=3))
    for ax in (cp, vt):
        ax.set_xlabel("Chordwise position  x/c")

    for i, (r, trace) in enumerate(zip(results, traces, strict=True)):
        middle = r.panels.n_panels // 2
        x = r.panels.midpoints[:, 0] / r.section.chord
        colors = (BLUE, TEAL) if not i else (RUST, "#86519E")
        shape.fill(*trace.T, color=colors[0], alpha=0.07)
        prefix = f"{r.section.designation}  " if len(results) > 1 else ""
        for name, color, line, edges, panels in [
            ("Upper", colors[0], "-", trace[: middle + 1], slice(None, middle)),
            ("Lower", colors[1], "--", trace[middle:], slice(middle, None)),
        ]:
            style = dict(color=color, ls=line, lw=1.8)
            shape.plot(*edges.T, label=prefix + name, **style)
            cp.plot(x[panels], r.cp[panels], **style)
            vt.plot(x[panels], r.vt_over_u[panels], **style)
    shape.legend(
        loc="center",
        bbox_to_anchor=(0.53, 3.21 / height),
        bbox_transform=fig.transFigure,
        frameon=False,
        labelcolor=INK,
        ncols=len(results) * 2,
    )
    return fig


def _series(results, mesh):
    fig = Figure(figsize=(WIDTH, 6), dpi=165)
    axes = fig.subplots(2, 2, sharex=True)
    fig.subplots_adjust(
        left=0.09, right=0.975, bottom=0.096, top=0.842, hspace=0.42, wspace=0.26
    )
    x = [r.panels.n_panels if mesh else r.alpha_deg for r in results]
    lift, moment, gap, residual = axes.flat
    for ax, name, series, color in (
        (lift, "Lift coefficient", [r.cl for r in results], BLUE),
        (moment, "Quarter-chord moment coefficient", [r.cm_c4 for r in results], TEAL),
        (gap, "Lift coefficient gap", [r.diagnostics.lift_gap for r in results], RUST),
        (
            residual,
            "Signed pressure-drag residual",
            [r.cd_pressure for r in results],
            RUST,
        ),
    ):
        _style(ax)
        ax.set_title(name, loc="left", color=INK, weight="bold", fontsize=11, pad=9)
        # Adaptive tick precision matters on narrow sweeps and near symmetry.
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 4))
        ax.yaxis.get_offset_text().set(x=-0.015, ha="right", size=8, color=MUTED)
        ax.plot(x, series, "o-", color=color, lw=1.8, ms=5, label="Pressure")
    lift.plot(
        x,
        [r.cl_circulation for r in results],
        "s--",
        ms=4,
        mfc="white",
        lw=1.35,
        color=RUST,
        label="Circulation",
    )
    lift.legend(
        loc="lower right",
        bbox_to_anchor=(1.025, 1),
        frameon=False,
        labelcolor=INK,
        ncols=2,
        fontsize=9,
        columnspacing=1,
        handlelength=2,
    )
    # Include zero before automatic margins, even for nearly constant gaps.
    gap.update_datalim([(x[0], 0)])
    if mesh:
        lift.set_xscale("log", base=2)
        lift.set_xticks(x, labels=[str(n) for n in x])
    for ax in axes[1]:
        ax.set_xlabel("Total panels" if mesh else "Angle of attack  α  (°)")
    return fig


def _png(fig, view, results):
    """Keep exact inputs in PNG metadata for all views."""
    first = results[0]
    title = f"NACA {first.section.designation}"
    controls = f"α = {first.alpha_deg:g}°    ·    {first.panels.n_panels} panels"
    if view == "Compare airfoils":
        title += f"   /   {results[1].section.designation}"
    elif view == "Angle sweep":
        controls = (
            f"{len(results)} angles from {first.alpha_deg:g}° to "
            f"{results[-1].alpha_deg:g}°   ·   {first.panels.n_panels} panels"
        )
    elif view == "Mesh refinement":
        controls = f"α = {first.alpha_deg:g}°    ·    Mesh refinement"
    elif view == "Streamlines":
        title += "   /   Streamlines"
    settings = (
        f"{controls}   ·   {first.section.chord:g} m chord   ·   "
        f"{first.speed:g} m/s   ·   Closed trailing edge"
    )
    description = {
        "view": view,
        "trailing_edge": "closed (-0.1036)",
        "cases": [
            dict(
                naca=r.section.designation,
                chord_m=r.section.chord,
                speed_m_s=r.speed,
                alpha_deg=r.alpha_deg,
                panels=r.panels.n_panels,
            )
            for r in results
        ],
    }
    _header(fig, title, settings)
    buffer = BytesIO()
    FigureCanvasAgg(fig).print_png(
        buffer, metadata={"Description": json.dumps(description)}
    )
    return buffer.getvalue()


def render(view: str, results: tuple[Solution, ...]) -> bytes:
    """Plot the completed NACA study."""
    with _RENDER_LOCK:
        if view in ("Single airfoil", "Compare airfoils"):
            fig = _surfaces(results)
        elif view in ("Angle sweep", "Mesh refinement"):
            fig = _series(results, view == "Mesh refinement")
        else:
            raise ValueError("Unknown analysis view")
        return _png(fig, view, results)


def render_field(result: Solution) -> bytes:
    """Streamlines in the solved exterior field, clipped by the grid mask."""
    from aerolab.field import velocity_grid

    x, y, u, v = velocity_grid(result)
    with _RENDER_LOCK:
        fig = Figure(figsize=(WIDTH, 5.65), dpi=165)
        ax = fig.add_axes([0.075, 0.119, 0.792, 0.777])
        speed = ax.contourf(
            x, y, np.hypot(u, v), levels=80, cmap="viridis", corner_mask=False
        )
        bar = fig.colorbar(speed, cax=fig.add_axes([0.886, 0.126, 0.018, 0.757]))
        bar.set_label("Speed  |V|/U", color=INK)
        bar.ax.tick_params(colors=MUTED, labelsize=9)
        bar.outline.set_visible(False)
        # Explicit seeds separate line count from the integration lattice.
        # Streamplot uses 30 cells per density unit and caps its step at one
        # such cell, so use at least two per velocity-grid interval.
        seeds = np.linspace([x[0], y[0]], [x[0], y[-1]], 28)[1:-1]
        ax.streamplot(
            x,
            y,
            u,
            v,
            density=2 * max(len(x), len(y)) / 30,
            start_points=seeds,
            integration_direction="forward",
            broken_streamlines=False,
            color="white",
            linewidth=0.85,
            arrowsize=0.9,
        )
        ax.fill(*(result.panels.endpoints / result.section.chord).T, color=INK)
        ax.set(
            aspect="equal",
            xlabel="x/c",
            ylabel="y/c",
            xlim=(x[0], x[-1]),
            ylim=(y[0], y[-1]),
        )
        ax.tick_params(colors=MUTED, labelsize=9)
        ax.spines[:].set_visible(False)
        fig.text(
            0.864,
            0.041,
            "White band = excluded near-surface grid",
            ha="right",
            color=MUTED,
            fontsize=9,
        )
        return _png(fig, "Streamlines", (result,))
