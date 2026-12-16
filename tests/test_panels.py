import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from aerolab import NACA4, build_panels

EPS = np.finfo(np.float64).eps


def test_translated_right_triangle_has_known_outward_normals():
    # Interior above the base, below the hypotenuse and right of the left edge.
    points = np.array([[1, 2], [4, 2], [1, 6], [1, 2]])
    panels = build_panels(points)
    assert_array_equal(panels.endpoints, points)
    assert_array_equal(panels.midpoints, [[2.5, 2], [2.5, 4], [1, 4]])
    assert_array_equal(panels.lengths, [3, 5, 4])
    assert_allclose(panels.tangents, [[1, 0], [-0.6, 0.8], [0, -1]], rtol=0, atol=EPS)
    assert_allclose(panels.normals, [[0, -1], [0.8, 0.6], [-1, 0]], rtol=0, atol=EPS)


@pytest.mark.parametrize("designation", ["0012", "2412"])
@pytest.mark.parametrize("count", [4, 10, 160])
def test_finite_panels_and_local_unit_vectors(designation, count):
    points = NACA4(designation).coordinates(count)
    panels = build_panels(points)
    assert panels.n_panels == count
    assert panels.endpoints.shape == (count + 1, 2)
    assert panels.lengths.shape == (count,)
    assert np.all(panels.lengths > 0)
    assert np.isfinite(panels.endpoints).all()
    assert np.isfinite(panels.lengths).all()
    for vectors in (panels.midpoints, panels.tangents, panels.normals):
        assert vectors.shape == (count, 2)
        assert np.isfinite(vectors).all()
    for directions in (panels.tangents, panels.normals):
        assert_allclose(np.linalg.norm(directions, axis=1), 1, rtol=0, atol=4 * EPS)
    dot = (panels.tangents * panels.normals).sum(axis=1)
    assert_allclose(dot, 0, rtol=0, atol=4 * EPS)


def test_chord_scaling_preserves_panel_directions():
    scale = 2.75
    base = build_panels(NACA4("2412").coordinates(160))
    scaled = build_panels(NACA4("2412", chord=scale).coordinates(160))
    for key in ("endpoints", "midpoints", "lengths"):
        assert_allclose(
            getattr(scaled, key),
            scale * getattr(base, key),
            rtol=0,
            atol=8 * scale * EPS,
        )
    # Endpoint subtraction can amplify chord-scale roundoff on short panels.
    direction_tol = 8 * EPS / base.lengths.min()
    for key in ("tangents", "normals"):
        assert_allclose(
            getattr(scaled, key), getattr(base, key), rtol=0, atol=direction_tol
        )


def test_panel_geometry_does_not_alias_caller_data():
    points = NACA4("0012").coordinates(10)
    panels = build_panels(points)
    points[0] = [2, 3]
    assert_array_equal(panels.endpoints[0], [1, 0])
    with pytest.raises(ValueError, match="read-only"):
        panels.endpoints[0] = [2, 3]


@pytest.mark.parametrize(
    ("points", "reason"),
    [
        ([[0, 0], [1, 0], [0, 0]], "three panels"),
        ([[0], [1], [2], [0]], "endpoints"),
        ([[0, 0], [1, 0], [0, 1], [0, 1e-15]], "closed"),
        ([[0, 0], [1, np.nan], [0, 1], [0, 0]], "finite"),
        ([[0, 0], [1, 0], [0, 1], [0, 0], [0, 0]], "positive length"),
        ([[0, 0], [0, 1], [1, 0], [0, 0]], "counterclockwise"),
        ([[0, 0], [1, 0], [2, 0], [0, 0]], "positive area"),
    ],
)
def test_invalid_contours(points, reason):
    with pytest.raises(ValueError, match=reason):
        build_panels(points)
