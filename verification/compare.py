"""Compare the production solver to the independent, smooth Joukowski solution."""

import numpy as np

from aerolab import Solution, build_panels
from aerolab._influence import source_velocity
from aerolab.solver import _solve_airfoil

from .joukowski import TAU, Array, Section

MESHES = (40, 80, 160, 320, 640)
INTERIOR_END = 0.98


def mesh(section: Section, count: int):
    """Uniform increments on the generating circle, from upper TE to lower TE."""
    q = np.linspace(0, TAU, count + 1)
    z, _, _ = section.surface(q)
    z[-1] = z[0]
    p = build_panels(np.column_stack((z.real, z.imag)))
    return q, p


def _projected_cp(section: Section, q: Array, result: Solution) -> Array:
    """Sensitivity check only. Match along each straight panel's normal."""
    p = result.panels
    mid = p.midpoints @ np.array([1, 1j])
    tangent = p.tangents @ np.array([1, 1j])
    lo, hi = q[:-1], q[1:]
    for _ in range(48):
        trial = (lo + hi) / 2
        z, _, _ = section.surface(trial)
        forward = ((z - mid) * tangent.conj()).real > 0
        lo, hi = np.where(forward, lo, trial), np.where(forward, trial, hi)
    _, _, vt = section.surface((lo + hi) / 2)
    return 1 - vt**2


def compare(section: Section, count: int, cm_reference: float):
    """Return the production result, load and field errors, and matched samples."""
    q, p = mesh(section, count)
    r = _solve_airfoil(
        p,
        chord=1.0,
        alpha_deg=section.alpha_deg,
        speed=1.0,
        trailing_edge=(0, count - 1),
    )
    phase = (q[:-1] + q[1:]) / 2
    z, _, vt = section.surface(phase)
    cp = 1 - vt**2
    error = r.cp - cp
    peak = int(np.argmax(abs(error)))
    interior = z.real <= INTERIOR_END
    # Apply exact smooth pressures to the polygon to isolate the part of the
    # moment error that would remain even with perfect sampled pressures.
    mid = p.midpoints @ np.array([1, 1j])
    dz = np.diff(p.endpoints @ np.array([1, 1j]))
    polygon_cm = -np.sum(cp * ((mid - 0.25).conj() * dz).real)
    opposite = source_velocity(p.endpoints[-2], p.endpoints[-1], p.midpoints[0])
    gap = np.linalg.norm(p.midpoints[0] - p.midpoints[-1])
    errors = {
        "cl_abs": abs(r.cl - section.cl),
        "cl_rel": abs(r.cl - section.cl) / abs(section.cl),
        "cl_circulation_abs": abs(r.cl_circulation - section.cl),
        "cl_circulation_rel": abs(r.cl_circulation - section.cl) / abs(section.cl),
        "cm_abs": abs(r.cm_c4 - cm_reference),
        "cp_rms": np.sqrt(np.average(error**2, weights=p.lengths)),
        "cp_max": abs(error[peak]),
        "peak_panel": peak,
        "peak_x_c": z.real[peak],
        "cp_max_to_98": np.max(abs(error[interior])),
        "projected_cp_max": np.max(abs(r.cp - _projected_cp(section, q, r))),
        "polygon_cm_error": polygon_cm - cm_reference,
        "te_gap_ratio": gap / p.lengths[[0, -1]].mean(),
        "te_cross_normal": opposite @ p.normals[0],
        "max_abs_sigma_over_u": np.max(abs(r.sigma)) / r.speed,
    }
    samples = {
        "panel": np.arange(count),
        "q_rad": phase,
        "x_mid_m": mid.real,
        "y_mid_m": mid.imag,
        "length_m": p.lengths,
        "x_ref_m": z.real,
        "y_ref_m": z.imag,
        "vt_ref_over_u": vt,
        "vt_over_u": r.vt_over_u,
        "cp_ref": cp,
        "cp": r.cp,
        "cp_error": error,
    }
    return r, errors, samples
