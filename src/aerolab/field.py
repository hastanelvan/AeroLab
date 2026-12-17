"""Exterior velocity samples for visualizing a solved NACA section."""

import math

import numpy as np
from numpy.typing import NDArray

from ._influence import source_velocity
from .naca import NACA4
from .solver import Solution

Array = NDArray[np.float64]


def _excluded(
    points: Array, vertices: Array, tangents: Array, lengths: Array, clearance: float
) -> NDArray[np.bool_]:
    """Test inside by ray crossings and proximity by finite-segment distance."""
    start, end = vertices[:-1], vertices[1:]
    dx, dy = (points[:, None, :] - start).transpose(2, 0, 1)
    tx, ty = tangents.T
    left = tx * dy - ty * dx
    # Half-open vertical intervals count a vertex only once. Horizontal edges
    # never cross the ray. The signed side test avoids dividing by dy.
    y = points[:, 1, None]
    crosses = (start[:, 1] > y) != (end[:, 1] > y)
    to_right = (left > 0) == (ty > 0)
    inside = np.count_nonzero(crosses & to_right, axis=1) % 2 == 1

    along = tx * dx + ty * dy
    beyond = along - np.clip(along, 0.0, lengths)
    close = np.any(left**2 + beyond**2 <= clearance**2, axis=1)
    return inside | close


def velocity_grid(
    result: Solution,
) -> tuple[Array, Array, np.ma.MaskedArray, np.ma.MaskedArray]:
    """Return x/c, y/c and masked Ux/U, Uy/U in [y, x] order.

    A 121 by 61 grid covers [-0.4, 1.4] by [-0.45, 0.45] in chord units.
    Interior points and points within one grid diagonal of any panel are
    excluded before kernel evaluation. Use the solver for surface velocities.
    """
    if not isinstance(result, Solution) or not isinstance(result.section, NACA4):
        raise TypeError("velocity_grid requires a solved NACA4 section")
    panels = result.panels
    if panels.n_panels > 640:
        raise ValueError("velocity_grid supports at most 640 panels")

    x = np.linspace(-0.4, 1.4, 121)
    y = np.linspace(-0.45, 0.45, 61)
    clearance = math.hypot(x[1] - x[0], y[1] - y[0])
    alpha = math.radians(result.alpha_deg)
    stream = np.array([math.cos(alpha), math.sin(alpha)])
    # The unit sheet integral is scale invariant. Work entirely in chord units.
    vertices = panels.endpoints / result.section.chord
    lengths = panels.lengths / result.section.chord
    sigma, gamma = result.sigma / result.speed, result.gamma / result.speed
    mask = np.empty((len(y), len(x)), dtype=bool)
    velocity = np.full((*mask.shape, 2), np.nan)
    # Bound the intermediate point-panel arrays to one grid row.
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        for row, height in enumerate(y):
            points = np.column_stack((x, np.full_like(x, height)))
            mask[row] = _excluded(points, vertices, panels.tangents, lengths, clearance)
            keep = ~mask[row]
            unit = source_velocity(vertices[:-1], vertices[1:], points[keep, None, :])
            induced = np.einsum("ijk,j->ik", unit, sigma)
            # A positive vortex rotates each source velocity 90 degrees CCW.
            sx, sy = unit.sum(axis=1).T
            velocity[row, keep] = stream + induced + gamma * np.column_stack((-sy, sx))
    if not np.isfinite(velocity[~mask]).all():
        raise FloatingPointError("nonfinite exterior field velocity")
    ux = np.ma.array(velocity[..., 0], mask=mask)
    uy = np.ma.array(velocity[..., 1], mask=mask)
    return x, y, ux, uy
