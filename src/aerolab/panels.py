"""Straight panels on a closed, counterclockwise contour."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray


@dataclass(frozen=True, slots=True, eq=False)
class PanelGeometry:
    """Panel i runs from endpoints[i] to endpoints[i+1]. Lengths are in metres."""

    endpoints: NDArray[np.float64]
    midpoints: NDArray[np.float64]
    lengths: NDArray[np.float64]
    tangents: NDArray[np.float64]
    normals: NDArray[np.float64]

    @property
    def n_panels(self) -> int:
        return len(self.lengths)


def build_panels(endpoints: ArrayLike) -> PanelGeometry:
    """Build read-only arrays from a simple CCW polygon with a repeated endpoint."""
    points = np.asarray(endpoints)
    if points.ndim != 2 or points.shape[1] != 2 or len(points) < 4:
        raise ValueError("expected (N+1, 2) endpoints for at least three panels")
    if points.dtype.kind not in "iuf" or not np.isfinite(points).all():
        raise ValueError("endpoints must be finite real coordinates")
    points = points.astype(np.float64, copy=True)
    if not np.array_equal(points[0], points[-1]):
        raise ValueError("contour must be closed with the first endpoint repeated")

    delta = np.diff(points, axis=0)
    lengths = np.hypot(delta[:, 0], delta[:, 1])
    if not np.isfinite(lengths).all() or np.any(lengths == 0):
        raise ValueError("each panel must have finite, positive length")

    # Translate and scale before the shoelace sum to reduce cancellation and
    # keep the orientation test independent of the length scale.
    local = points - points[0]
    x, y = (local / np.max(np.abs(local))).T
    if np.sum(x[:-1] * y[1:] - x[1:] * y[:-1]) <= 0:
        raise ValueError("contour must be counterclockwise with positive area")

    midpoints = points[:-1] + 0.5 * delta
    tangents = delta / lengths[:, None]
    normals = np.column_stack((tangents[:, 1], -tangents[:, 0]))
    for array in (points, midpoints, lengths, tangents, normals):
        array.setflags(write=False)
    return PanelGeometry(points, midpoints, lengths, tangents, normals)
