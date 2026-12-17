from dataclasses import replace

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from aerolab import NACA4, build_panels, field, solve


def _point_integral(result, points, order):
    """Integrate dimensional point singularities, representing vectors by u+iv."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    ex, ey = result.panels.endpoints.T
    vertices = ex + 1j * ey
    edges = np.diff(vertices)
    emitters = vertices[:-1, None] + edges[:, None] * (1 + nodes) / 2
    r = points[:, None, None] - emitters
    # 1/conj(r) = r/|r|², multiplication by i rotates a vector CCW.
    strength = result.sigma + 1j * result.gamma
    ds = abs(edges)[:, None] * weights / 2
    induced = np.sum(strength[:, None] * ds / r.conj(), axis=(1, 2)) / (2 * np.pi)
    return np.exp(1j * np.deg2rad(result.alpha_deg)) + induced / result.speed


def test_velocity_grid_agrees_with_point_kernel_quadrature():
    result = solve(NACA4("2412", chord=1.7), alpha_deg=4, speed=7.5, n_panels=80)
    x, y, ux, uy = field.velocity_grid(result)
    # Both sides, upstream and downstream, including the chord-line extensions.
    i = np.array([1, 15, 38, 28, 30, 44, 24, 39, 32, 30])
    j = np.array([17, 82, 41, 102, 22, 66, 60, 76, 95, 95])
    assert not ux.mask[i, j].any()
    assert not uy.mask[i, j].any()
    points = result.section.chord * (x[j] + 1j * y[i])
    low = _point_integral(result, points, 24)
    high = _point_integral(result, points, 48)
    tol = 2 * result.panels.n_panels * np.finfo(float).eps  # panel accumulation
    assert_allclose(low, high, rtol=0, atol=tol)
    assert_allclose(ux[i, j] + 1j * uy[i, j], high, rtol=0, atol=tol)


def test_mask_is_applied_before_evaluation(monkeypatch):
    result = solve(NACA4("0012"), alpha_deg=0, n_panels=40)
    kernel = field.source_velocity
    evaluated = []

    def record(start, end, points):
        evaluated.append(points.reshape(-1, 2))
        return kernel(start, end, points)

    monkeypatch.setattr(field, "source_velocity", record)
    x, y, ux, uy = field.velocity_grid(result)
    assert ux.shape == uy.shape == (61, 121)
    assert_array_equal(ux.mask, uy.mask)
    for component in (ux, uy):
        assert np.isfinite(component.compressed()).all()
    xx, yy = np.meshgrid(x, y)
    assert_array_equal(
        np.concatenate(evaluated), np.column_stack((xx[~ux.mask], yy[~ux.mask]))
    )

    # The 0012 polygon has a single-valued symmetric surface. Interpolate
    # its upper half and independently compute the distance to each edge.
    px, py = result.panels.endpoints.T
    inside = (0 <= xx) & (xx <= 1) & (abs(yy) <= np.interp(xx, px[20:], -py[20:]))
    vertices = px + 1j * py
    samples = xx + 1j * yy
    distance = np.full_like(xx, np.inf)
    for a, b in zip(vertices[:-1], vertices[1:], strict=True):
        local = (samples - a) / (b - a)
        gap = np.where(
            (0 <= local.real) & (local.real <= 1),
            abs(local.imag) * abs(b - a),
            np.minimum(abs(samples - a), abs(samples - b)),
        )
        distance = np.minimum(distance, gap)
    diagonal = np.hypot(x[1] - x[0], y[1] - y[0])
    assert_array_equal(ux.mask, inside | (distance <= diagonal))


def test_exclusion_covers_singular_points_and_finite_segment_ends():
    p = build_panels([[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]])
    samples = np.array(
        [[0, 0], [0.5, 0], [0.5, 0.5], [0.5, -0.125], [-0.06, -0.06], [-1, 0]]
    )
    assert_array_equal(
        field._excluded(samples, p.endpoints, p.tangents, p.lengths, 0.125),
        [True, True, True, True, True, False],
    )


def test_field_rejects_unsupported_solutions_and_nonfinite_velocity():
    section = NACA4("0012")
    result = solve(section, alpha_deg=2)
    with pytest.raises(TypeError, match="NACA4"):
        field.velocity_grid(replace(result, section=None))
    oversized = build_panels(section.coordinates(642))
    with pytest.raises(ValueError, match="640"):
        field.velocity_grid(replace(result, panels=oversized))
    with pytest.raises(FloatingPointError, match="nonfinite"):
        field.velocity_grid(replace(result, gamma=np.nan))
