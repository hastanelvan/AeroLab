"""Constant-strength straight panels in the B1 right-normal convention."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from .panels import PanelGeometry

Array = NDArray[np.float64]


def _dot(a: Array, b: Array) -> Array:
    return np.einsum("...k,...k->...", a, b)


def source_velocity(start: Array, end: Array, point: Array) -> Array:
    """Unit source velocity at off-panel points, with final axis (x, y)."""
    delta = end - start
    length = np.hypot(delta[..., 0], delta[..., 1])[..., None]
    tangent = delta / length
    normal = np.stack((tangent[..., 1], -tangent[..., 0]), axis=-1)
    # Scale each pair by its emitting panel length before taking products.
    a = (point - start) / length
    b = (point - end) / length
    y = _dot(a, normal)
    dot = _dot(a, b)
    if np.any((y == 0) & (dot <= 0)):
        raise ValueError("off-panel kernel received a point on the emitting panel")

    # asinh((r0²-r1²)/(2 r0 r1)) = log(r0/r1). Factor the difference
    # using a-b = tangent, preserving the small far-field contribution.
    r0 = np.hypot(a[..., 0], a[..., 1])
    r1 = np.hypot(b[..., 0], b[..., 1])
    log_ratio = np.arcsinh(_dot(a + b, tangent) / (2 * r0 * r1))
    angle = np.arctan2(y, dot)
    return (log_ratio[..., None] * tangent + angle[..., None] * normal) / (2 * np.pi)


@dataclass(frozen=True, slots=True, eq=False)
class Influences:
    """Rows are receiving midpoints, columns are emitting panels."""

    source_n: Array
    source_t: Array

    # A physical +90° rotation maps t to -n and n to t in the target frame.
    @property
    def vortex_n(self) -> Array:
        return -self.source_t

    @property
    def vortex_t(self) -> Array:
        return self.source_n


def influences(panels: PanelGeometry) -> Influences:
    """Project the off-diagonal integrals and use exterior midpoint limits."""
    count = panels.n_panels
    i, j = np.nonzero(~np.eye(count, dtype=bool))
    velocity = source_velocity(
        panels.endpoints[j], panels.endpoints[j + 1], panels.midpoints[i]
    )
    normal = np.empty((count, count))
    tangent = np.empty_like(normal)
    normal[i, j] = _dot(velocity, panels.normals[i])
    tangent[i, j] = _dot(velocity, panels.tangents[i])
    np.fill_diagonal(normal, 0.5)
    np.fill_diagonal(tangent, 0.0)
    return Influences(normal, tangent)
