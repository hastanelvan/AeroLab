"""AeroLab local dashboard. Run from the repository root."""

import numpy as np
import streamlit as st

from aerolab import NACA4
from aerolab.analysis import MAX_ANGLES, MESHES, Case, compare, refine, sweep
from aerolab.exports import summary_csv, surface_csv
from dashboard.plots import render, render_field

SINGLE = "Single airfoil"
SWEEP = "Angle sweep"
COMPARE = "Compare airfoils"
MESH = "Mesh refinement"
THEORY = "Theory & verification"
DEFAULTS = dict(
    code="2412",
    other="0012",
    chord=1.0,
    speed=1.0,
    alpha=4.0,
    panels=320,
    start=-6.0,
    stop=6.0,
    samples=13,
    flow=False,
)


def reset():
    st.session_state.update({k: DEFAULTS[k] for k in st.session_state.active})
    st.session_state.settings = DEFAULTS.copy()


def controls(view):
    """Only form submissions and explicit view changes trigger calculations."""
    saved = st.session_state.setdefault("settings", DEFAULTS.copy())
    active = ["code", "chord", "speed"]
    active.extend(["start", "stop", "samples"] if view == SWEEP else ["alpha"])
    if view != MESH:
        active.append("panels")
    if view == COMPARE:
        active.append("other")
    if view == SINGLE:
        active.append("flow")
    st.session_state.active = active
    for key in active:
        st.session_state.setdefault(key, saved[key])
    with st.sidebar:
        st.subheader("Analysis settings")
        with st.form("inputs", border=False):
            st.text_input("NACA designation", max_chars=4, key="code")
            if view == COMPARE:
                st.text_input("Second NACA designation", max_chars=4, key="other")
            c1, c2 = st.columns(2)
            c1.number_input("Chord (m)", 0.01, 100.0, step=0.1, key="chord")
            c2.number_input("Speed (m/s)", 0.1, 100.0, step=1.0, key="speed")
            if view == SWEEP:
                a, b = st.columns(2)
                a.number_input("Start (°)", -15.0, 15.0, step=1.0, key="start")
                b.number_input("End (°)", -15.0, 15.0, step=1.0, key="stop")
                st.number_input(
                    "Angles including endpoints", 2, MAX_ANGLES, key="samples"
                )
            else:
                st.number_input(
                    "Angle of attack (°)", -15.0, 15.0, step=0.5, key="alpha"
                )
            if view == MESH:
                st.caption("Total panels · 40 / 80 / 160 / 320 / 640")
            else:
                st.select_slider("Total panels", MESHES, key="panels")
            if view == SINGLE:
                st.checkbox("Compute streamlines", key="flow")
            go, clear = st.columns([2, 1])
            go.form_submit_button("Run analysis", type="primary", width="stretch")
            clear.form_submit_button("Reset", on_click=reset, width="stretch")
        st.caption(
            "Apply edits with Run analysis. Start at 320 panels for the studied "
            "0012 and 2412 cases. Check 640 for mesh sensitivity."
        )
        st.caption(
            "Steady · 2D · Incompressible · Inviscid. No stall or viscous drag "
            "prediction. Pressure peaks on thin noses can be mesh-sensitive."
        )
    saved.update({k: st.session_state[k] for k in active})
    return saved


def run(view, s):
    case = Case(NACA4(s["code"], s["chord"]), s["alpha"], s["speed"], s["panels"])
    if view == SWEEP:
        if not 2 <= s["samples"] <= MAX_ANGLES or s["start"] >= s["stop"]:
            raise ValueError("Select an increasing angle range and 2 to 25 samples.")
        return sweep(case, np.linspace(s["start"], s["stop"], s["samples"]))
    if view == COMPARE:
        return compare(case, s["other"])
    if view == MESH:
        return refine(case)
    return (case.run(),)


def theory():
    st.sidebar.subheader("Reading the results")
    st.sidebar.write(
        "Use mesh refinement to gauge sensitivity. Use independent solutions "
        "to measure numerical error. Test data also include physical effects "
        "outside the model."
    )
    st.header("What the solver measures")
    st.write(
        "Hess–Smith represents the closed section with one source per panel and "
        "a common vortex sheet. No penetration fixes normal velocity. The two "
        "trailing-edge tangential velocities sum to zero in contour order."
    )
    st.latex(r"C_p = 1 - (V_t/U)^2 \qquad C_{l,\Gamma}=-2\Gamma/(Uc)")
    st.write(
        "Integrating pressure gives lift and moment about (c/4, 0). Positive "
        "moment is nose-up. Circulation is positive counterclockwise. "
        "The lift gap measures agreement between two estimates. A small "
        "equation residual only establishes how well the discrete system was solved."
    )
    st.subheader("Measured errors · Joukowski airfoils")
    st.caption("Independent analytical solutions at +4° and 640 panels · B3 study")
    st.table(
        [
            {
                "Section": "Symmetric",
                "Pressure lift": "2.60%",
                "Circulation lift": "1.06%",
                "Peak |ΔCp|": "0.120",
                "|ΔCm|": "0.00561",
            },
            {
                "Section": "Cambered",
                "Pressure lift": "2.65%",
                "Circulation lift": "1.07%",
                "Peak |ΔCp|": "0.358",
                "|ΔCm|": "0.01023",
            },
        ],
        hide_index=True,
    )
    st.warning(
        "Local pressure errors grow near the cusp. The small symmetric moment "
        "has the wrong sign at every tested resolution. These measurements apply "
        "only to the two mapped sections."
    )
    st.subheader("NACA evidence")
    st.write(
        "For 0012 at +4° and 2412 at 0° and +4°, increasing from 320 to 640 panels "
        "changed pressure lift by at most 0.00112. On matched 160-panel meshes "
        "at −4°, 0° and +4°, the largest pressure lift difference from XFOIL 6.99 "
        "was about 0.00418. Neither comparison establishes absolute "
        "NACA accuracy."
    )
    st.write(
        "NASA TM-4074, Table I · NACA 0012, Mach 0.15, Re 5.97 million, free "
        "transition. From −4.05° to +4.18° the 320-panel endpoint lift slope "
        "exceeded the measured slope by 12.79%. Viscosity, tunnel conditions "
        "and uncertainty about the model’s edge geometry limit this comparison."
    )
    st.caption(
        "See docs/lifting-reference.md, docs/xfoil.md and docs/experiment.md. "
        "The solver does not model separation, stall, viscous drag or compressibility."
    )


def diagnostics(results):
    st.subheader("Numerical diagnostics")
    st.caption(
        "The absolute lift gap compares estimators. Signed pressure drag tracks "
        "force imbalance in potential flow. Neither gives an accuracy bound."
    )
    rows = []
    for r in results:
        d = r.diagnostics
        rows.append(
            {
                "Section": r.section.designation,
                "α (°)": f"{r.alpha_deg:g}",
                "N": r.panels.n_panels,
                "Lift gap": f"{d.lift_gap:.3e}",
                "Drag residual": f"{r.cd_pressure:+.3e}",
                "κ₂": f"{d.condition_2:.2f}",
                "Backward error": f"{d.backward_error:.2e}",
                "Max |Vn|/U": f"{d.max_normal_over_u:.2e}",
                "Kutta / U": f"{d.kutta_over_u:+.2e}",
                "Source flux": f"{d.source_flux:+.3e}",
            }
        )
    st.dataframe(rows, hide_index=True)
    st.caption(
        "κ₂ is the system condition number. Backward error uses the infinity "
        "norm. Net source flux is normalized by speed × chord."
    )


def present(view, results, png, field):
    r = results[0]
    if view == SINGLE:
        st.header("Section coefficients")
        pressure, vortex, moment, gap = st.columns(4)
        pressure.metric("Pressure lift", f"{r.cl:.6f}", border=True)
        vortex.metric("Circulation lift", f"{r.cl_circulation:.6f}", border=True)
        moment.metric("Moment at c/4", f"{r.cm_c4:.6f}", border=True)
        gap.metric(
            "Lift gap · diagnostic", f"{r.diagnostics.lift_gap:.3e}", border=True
        )
    else:
        st.header(view)
    if view == SWEEP:
        st.info(
            "Inviscid angle study only. The model cannot predict stall or separation."
        )
    elif view == MESH:
        st.info(
            "Changes with resolution measure mesh sensitivity. "
            "Absolute NACA accuracy remains unknown."
        )
    st.image(png, width="stretch")
    if view in (SINGLE, COMPARE):
        st.caption(
            "Equal geometry scales · Signed Vt follows the contour from the "
            "upper trailing edge around the nose to the lower trailing edge."
        )
    if view != SINGLE:
        st.subheader("Section coefficients")
        st.dataframe(
            [
                {
                    "Section": x.section.designation,
                    "α (°)": x.alpha_deg,
                    "N": x.panels.n_panels,
                    "Pressure lift": f"{x.cl:.6f}",
                    "Circulation lift": f"{x.cl_circulation:.6f}",
                    "Moment at c/4": f"{x.cm_c4:.6f}",
                }
                for x in results
            ],
            hide_index=True,
        )
    if field is not None:
        st.subheader("Computed exterior flow")
        st.image(field, width="stretch")
        st.caption(
            "Streamlines start on the left boundary. Unseeded regions can still "
            "carry flow. Speed colors rescale per case. The white clearance band "
            "excludes near-panel samples."
        )
    diagnostics(results)
    filename = "aerolab-" + view.lower().replace(" ", "-")
    files = [
        ("Summary CSV", summary_csv(results), "summary.csv", "text/csv"),
        ("Surface CSV", surface_csv(results), "surface.csv", "text/csv"),
        ("Figure PNG", png, "figure.png", "image/png"),
    ]
    if field is not None:
        files.append(("Flow PNG", field, "flow.png", "image/png"))
    with st.container(horizontal=True):
        for label, data, suffix, mime in files:
            st.download_button(
                label, data, f"{filename}-{suffix}", mime, on_click="ignore"
            )


def main():
    st.set_page_config(page_title="AeroLab · Airfoil analysis", layout="wide")
    st.html("""
        <style>
          .stMainBlockContainer {padding-top: 3.5rem; max-width: 84rem}
          [data-testid="stSidebarUserContent"] {padding-top: 2.25rem}
        </style>
    """)
    st.sidebar.title("AeroLab")
    st.sidebar.caption("AIRFOIL ANALYSIS   /   HESS–SMITH")
    view = st.pills(
        "Workspace",
        [SINGLE, SWEEP, COMPARE, MESH, THEORY],
        default=SINGLE,
        required=True,
        label_visibility="collapsed",
    )
    if view == THEORY:
        theory()
        return
    settings = controls(view)
    try:
        with st.spinner("Solving panel equations…"):
            results = run(view, settings)
            png = render(view, results)
            field = (
                render_field(results[0])
                if view == SINGLE and settings["flow"]
                else None
            )
    except (ValueError, ArithmeticError) as exc:
        st.error(f"Analysis stopped. {exc}")
        return
    present(view, results, png, field)


if __name__ == "__main__":
    main()
