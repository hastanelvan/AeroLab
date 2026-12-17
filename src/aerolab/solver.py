"""Steady incompressible Hess–Smith flow about one closed NACA four-digit foil."""

import math
from dataclasses import dataclass
from numbers import Real

import numpy as np
from numpy.typing import NDArray

from ._influence import influences
from .naca import NACA4
from .panels import PanelGeometry, build_panels

Array = NDArray[np.float64]


@dataclass(frozen=True, slots=True)
class Diagnostics:
    """Dimensionless checks. Kutta residual and source flux retain their signs."""

    backward_error: float
    max_normal_over_u: float
    kutta_over_u: float
    condition_2: float
    source_flux: float
    lift_gap: float


@dataclass(frozen=True, slots=True, eq=False)
class Solution:
    """Exterior midpoint results in contour order.

    Speed, sigma and gamma are in m/s. Circulation is in m²/s, positive CCW.
    cl is pressure lift, cm_c4 is nose-up positive and cd_pressure is a
    signed integration residual. The surface arrays are read-only.
    """

    section: NACA4 | None  # Always NACA4 for public solve() calls.
    panels: PanelGeometry
    alpha_deg: float
    speed: float
    sigma: Array
    gamma: float
    circulation: float
    vt_over_u: Array
    cp: Array
    cl: float
    cl_circulation: float
    cm_c4: float
    cd_pressure: float
    diagnostics: Diagnostics


def _pressure_loads(
    panels: PanelGeometry, cp: Array, chord: float, stream: Array
) -> tuple[float, float, float]:
    """Return lift, signed streamwise force and nose-up moment about c/4."""
    force = (-cp * (panels.lengths / chord))[:, None] * panels.normals
    total = force.sum(axis=0)
    arm = panels.midpoints / chord - (0.25, 0.0)
    moment = np.sum(arm[:, 1] * force[:, 0] - arm[:, 0] * force[:, 1])
    lift = total @ (-stream[1], stream[0])
    return float(lift), float(total @ stream), float(moment)


def _finite_real(value: float, name: str) -> float:
    message = f"{name} must be a finite real number"
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(message)
    try:
        value = float(value)
    except OverflowError as exc:
        raise ValueError(message) from exc
    if not math.isfinite(value):
        raise ValueError(message)
    return value


def _solve_system(matrix: Array, rhs: Array) -> tuple[Array, float, float]:
    """Direct solve, normwise infinity backward error and 2-norm condition."""
    if not (np.isfinite(matrix).all() and np.isfinite(rhs).all()):
        raise FloatingPointError("nonfinite Hess–Smith system")
    try:
        q = np.linalg.solve(matrix, rhs)
        condition = float(np.linalg.cond(matrix, p=2))
    except np.linalg.LinAlgError as exc:
        raise np.linalg.LinAlgError(f"Hess–Smith system failed: {exc}") from exc
    if not (np.isfinite(q).all() and math.isfinite(condition)):
        raise FloatingPointError("nonfinite Hess–Smith strengths or condition number")
    norm = np.linalg.norm
    scale = norm(matrix, np.inf) * norm(q, np.inf) + norm(rhs, np.inf)
    error = norm(matrix @ q - rhs, np.inf) / scale
    return q, float(error), condition


def solve(
    section: NACA4, *, alpha_deg: float, speed: float = 1.0, n_panels: int = 80
) -> Solution:
    """Solve one B1 NACA4 section at incidence in degrees and speed in m/s.

    Requires a simple contour with a single closed trailing edge. Arbitrary
    polygons have no prescribed Kutta pair and are outside this API.
    """
    if not isinstance(section, NACA4):
        raise TypeError("solve requires a B1 NACA4 section with a closed trailing edge")
    alpha_deg = _finite_real(alpha_deg, "alpha_deg")
    speed = _finite_real(speed, "speed")
    if speed <= 0:
        raise ValueError("speed must be positive")
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        panels = build_panels(section.coordinates(n_panels))
    return _solve_airfoil(
        panels,
        chord=section.chord,
        alpha_deg=alpha_deg,
        speed=speed,
        trailing_edge=(0, panels.n_panels - 1),
        section=section,
    )


@np.errstate(over="raise", invalid="raise", divide="raise")
def _solve_airfoil(
    panels: PanelGeometry,
    *,
    chord: float,
    alpha_deg: float,
    speed: float,
    trailing_edge: tuple[int, int],
    section: NACA4 | None = None,
) -> Solution:
    """Validated inputs in the LE=(0,0), TE=(chord,0) frame, moment at c/4.

    Only internal analytical fixtures omit section. No nose index is assumed.
    """
    upper, lower = trailing_edge
    if not (
        0 <= upper < panels.n_panels
        and 0 <= lower < panels.n_panels
        and (lower + 1) % panels.n_panels == upper
        and np.array_equal(panels.endpoints[upper], [chord, 0])
        and panels.tangents[upper, 0] < 0 < panels.tangents[lower, 0]
    ):
        raise ValueError("expected opposing upper and lower trailing-edge panels")
    alpha = math.radians(alpha_deg)
    stream = np.array([math.cos(alpha), math.sin(alpha)])
    influence = influences(panels)
    # The last column acts on the one shared vortex density, gamma/U.
    normal = np.column_stack((influence.source_n, influence.vortex_n.sum(axis=1)))
    tangent = np.column_stack((influence.source_t, influence.vortex_t.sum(axis=1)))
    free_n = panels.normals @ stream
    free_t = panels.tangents @ stream
    matrix = np.vstack((normal, tangent[upper] + tangent[lower]))
    rhs = -np.append(free_n, free_t[upper] + free_t[lower])
    q, error, condition = _solve_system(matrix, rhs)

    vn = free_n + normal @ q
    vt = free_t + tangent @ q
    cp = 1 - vt**2
    cl, cd, cm = _pressure_loads(panels, cp, chord, stream)
    sigma = speed * q[:-1]
    gamma = speed * q[-1]
    circulation = gamma * panels.lengths.sum()
    cl_circulation = -2 * q[-1] * (panels.lengths / chord).sum()
    flux = q[:-1] @ (panels.lengths / chord)
    diagnostics = Diagnostics(
        backward_error=error,
        max_normal_over_u=float(np.max(np.abs(vn))),
        kutta_over_u=float(vt[upper] + vt[lower]),
        condition_2=condition,
        source_flux=float(flux),
        lift_gap=float(abs(cl - cl_circulation)),
    )
    for array in (sigma, vt, cp):
        if not np.isfinite(array).all():
            raise FloatingPointError("nonfinite Hess–Smith surface field")
        array.setflags(write=False)
    if not np.isfinite([gamma, circulation, cl, cd, cm, cl_circulation, flux]).all():
        raise FloatingPointError("nonfinite Hess–Smith result")
    return Solution(
        section=section,
        panels=panels,
        alpha_deg=alpha_deg,
        speed=speed,
        sigma=sigma,
        gamma=float(gamma),
        circulation=float(circulation),
        vt_over_u=vt,
        cp=cp,
        cl=cl,
        cl_circulation=float(cl_circulation),
        cm_c4=cm,
        cd_pressure=cd,
        diagnostics=diagnostics,
    )
