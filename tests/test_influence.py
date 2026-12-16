"""Reference integrations use Cartesian point kernels, with no panel formulas."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from aerolab import NACA4, build_panels, solve
from aerolab._influence import influences, source_velocity

EPS = np.finfo(float).eps


def _quadrature(panels, order):
    """Integrate source and CCW vortex velocities only for distinct i, j."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    i, j = np.nonzero(~np.eye(panels.n_panels, dtype=bool))
    a, b = panels.endpoints[j], panels.endpoints[j + 1]
    samples = a[:, None, :] + (b - a)[:, None, :] * ((1 + nodes) / 2)[:, None]
    r = panels.midpoints[i, None, :] - samples
    factor = panels.lengths[j, None] * weights / (4 * np.pi * (r**2).sum(axis=2))
    dx, dy = r[:, :, 0], r[:, :, 1]
    source = np.column_stack(((factor * dx).sum(1), (factor * dy).sum(1)))
    vortex = np.column_stack(((factor * -dy).sum(1), (factor * dx).sum(1)))
    return i, j, source, vortex


def test_exterior_midpoint_jumps():
    p = build_panels([[2, -1], [5, 3], [0, 3], [2, -1]])
    m = influences(p)
    assert_array_equal(m.source_n.diagonal(), 0.5)
    assert_array_equal(m.source_t.diagonal(), 0)
    assert_array_equal(m.vortex_n.diagonal(), 0)
    assert_array_equal(m.vortex_t.diagonal(), 0.5)
    # Approach a horizontal panel from outside (below) and inside (above).
    for sign in (1, -1):
        start, end = np.array([0.0, 0.0]), np.array([2.0, 0.0])
        point = np.array([1.0, -sign * 1e-9])
        # At unit half-length the jump differs from 1/2 by atan(1e-9)/pi.
        assert_allclose(
            source_velocity(start, end, point), [0, -0.5 * sign], rtol=0, atol=3.2e-10
        )
    with pytest.raises(ValueError, match="on the emitting panel"):
        source_velocity(start, end, start)


@pytest.mark.parametrize(
    "angle,scale,shift", [(0, 1, (0, 0)), (0.83, 1.7, (3, -2)), (-2.1, 0.45, (-1, 3))]
)
def test_both_point_kernels_against_converged_quadrature(angle, scale, shift):
    # Concave L. Midpoints lie on both sides of the reentrant edges, with
    # projections inside and beyond the emitting segments.
    points = np.array([[0, 0], [3, 0], [3, 1], [1, 1], [1, 3], [0, 3], [0, 0]])
    c, s = np.cos(angle), np.sin(angle)
    panels = build_panels(scale * points @ [[c, s], [-s, c]] + shift)
    m = influences(panels)
    i, j, src, vor = _quadrature(panels, 96)
    coarse = _quadrature(panels, 48)
    for coarse_ref, ref, normal, tangent in [
        (coarse[2], src, m.source_n, m.source_t),
        (coarse[3], vor, m.vortex_n, m.vortex_t),
    ]:
        actual = (
            normal[i, j, None] * panels.normals[i]
            + tangent[i, j, None] * panels.tangents[i]
        )
        assert_allclose(coarse_ref, ref, rtol=0, atol=64 * EPS)
        assert_allclose(actual, ref, rtol=0, atol=64 * EPS)


def test_reconstruct_lifting_surface_from_point_kernels():
    # Check the strength units, shared vortex column and Kutta row together.
    result = solve(NACA4("2412", chord=1.7), alpha_deg=4, speed=7.5)
    p = result.panels
    alpha = np.deg2rad(4)
    free = np.array([np.cos(alpha), np.sin(alpha)])
    diagonal = (p.normals * result.sigma[:, None] + p.tangents * result.gamma) / 2
    velocities = []
    for order in (96, 128):
        i, j, src, vor = _quadrature(p, order)
        v = diagonal + result.speed * free
        np.add.at(v, i, src * result.sigma[j, None] + vor * result.gamma)
        velocities.append(v / result.speed)
    expected = result.vt_over_u[:, None] * p.tangents
    tol = 32 * p.n_panels * EPS  # accumulation and near-TE integration
    assert_allclose(velocities[0], velocities[1], rtol=0, atol=tol)
    assert_allclose(velocities[1], expected, rtol=0, atol=tol)
    vt = (velocities[1] * p.tangents).sum(1)
    assert abs(vt[0] + vt[-1]) < 2 * tol


@pytest.mark.parametrize("stretch", [0.0, 0.25])
def test_source_only_cylinder(stretch):
    alpha = np.deg2rad(13)
    free = np.array([np.cos(alpha), np.sin(alpha)])
    errors = []
    for n in (40, 80, 160):
        phi = np.arange(n) * (2 * np.pi / n)
        phi += stretch * np.sin(phi)
        vertices = np.column_stack((np.cos(phi), np.sin(phi)))
        p = build_panels(np.vstack((vertices, vertices[0])))
        m = influences(p)
        sigma = np.linalg.solve(m.source_n, -p.normals @ free)
        vt = p.tangents @ free + m.source_t @ sigma
        theta = np.arctan2(p.midpoints[:, 1], p.midpoints[:, 0])
        exact = -2 * np.sin(theta - alpha)
        error = np.max(np.abs((1 - vt**2) - (1 - exact**2)))
        errors.append(error)
        print(f"stretch={stretch} N={n} max Cp error={error:.6g}")
        if stretch == 0:
            assert_allclose(vt, exact, rtol=0, atol=8 * n * EPS)
            assert error < 8 * n * EPS
    if stretch:
        # Breaking rotational symmetry exposes finite panel errors. Require
        # improvement and <0.25% of one Cp unit on the finest mesh.
        assert errors[-1] < min(errors[0], 0.0025)
