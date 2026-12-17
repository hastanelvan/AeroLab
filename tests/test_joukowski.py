"""Analytical checks and measured accuracy for the two fixed lifting fixtures."""

import math

import numpy as np
import pytest
from numpy.testing import assert_allclose

from aerolab import NACA4, build_panels, solve
from aerolab.solver import _solve_airfoil
from verification.compare import MESHES, compare, mesh
from verification.joukowski import CASES, ORDERS, REFERENCE_TOL, TAU

EPS = np.finfo(float).eps


def _assert_simple(points):
    # Each nonadjacent pair has at least one supporting line with both
    # endpoints of the other segment strictly on the same side.
    i, j = np.triu_indices(len(points) - 1, k=2)
    keep = (i != 0) | (j != len(points) - 2)
    i, j = i[keep], j[keep]
    z = points[:, 0] + 1j * points[:, 1]

    def separated(a, b):
        line = (z[a + 1] - z[a]).conj()
        return (line * (z[b] - z[a])).imag * (line * (z[b + 1] - z[a])).imag > 0

    assert np.all(separated(i, j) | separated(j, i))


@pytest.mark.parametrize("s", CASES)
def test_circle_critical_points_nose_and_simple_polygons(s):
    assert abs(-1 - s.center) < s.radius
    assert abs(s.center) < s.radius
    assert abs(1 - s.center) == s.radius
    z, dz, _ = s.surface(np.array([0, s.q_le, TAU]))
    assert_allclose(z, [1, 0, 1], rtol=0, atol=8 * EPS)
    assert_allclose(dz.real, 0, rtol=0, atol=8 * EPS)
    assert_allclose(dz[[0, 2]], 0, rtol=0, atol=8 * EPS)
    assert dz[1].imag < 0
    for count in MESHES:
        q, p = mesh(s, count)
        _assert_simple(p.endpoints)
        assert np.ptp(p.endpoints[:, 1]) > 0.1  # finite thickness
        assert p.tangents[0, 0] < 0 < p.tangents[-1, 0]
        if s.center.imag:
            assert q[count // 2] < s.q_le


@pytest.mark.parametrize("s", CASES)
def test_signed_speed_and_cusp_limits(s):
    # Direct circle solution away from the critical point. Recover the raw
    # incidence from the physical chord, without using Section.alpha_map.
    q = np.linspace(0, TAU, 65)[1:-1]
    theta = q + s.theta_te
    zeta = s.center + s.radius * np.exp(1j * theta)
    angle = np.deg2rad(s.alpha_deg) + np.angle(s.chord_vector)
    raw_gamma = s.circulation * abs(s.chord_vector)
    circle_vt = -2 * np.sin(theta - angle) + raw_gamma / (TAU * s.radius)
    expected = circle_vt / abs(1 - 1 / zeta**2)
    _, _, vt = s.surface(q)
    assert_allclose(vt, expected, atol=128 * EPS, rtol=0)
    limit = math.cos(s.theta_te - angle) / s.radius
    _, _, edges = s.surface(np.array([0, TAU]))
    assert_allclose(edges, [-limit, limit], atol=8 * EPS, rtol=0)


@pytest.mark.parametrize("s", CASES)
def test_independent_load_identities(s):
    loads = s.checked_loads()
    for n in ORDERS[-3:]:
        assert_allclose(
            loads[n], [s.cl, 0, s.moment_from_residue()], atol=REFERENCE_TOL, rtol=0
        )
    # Integrate signed speed along the smooth contour to recover circulation.
    step = TAU / 512
    _, dz, vt = s.surface((np.arange(512) + 0.5) * step)
    assert_allclose(step * (vt @ abs(dz)), s.circulation, atol=REFERENCE_TOL, rtol=0)


def test_cambered_lift_uses_rotated_chord():
    case = CASES[1]
    # See the separate half-angle cubic derivation in docs/lifting-reference.md.
    t = np.roots([2, -0.36, 2.4544, -0.12])
    root = t[np.isreal(t)].real.item()
    assert_allclose(case.q_le, np.pi + 2 * np.arctan(root), atol=8 * EPS, rtol=0)
    assert_allclose(case.cl, 0.844955476072479, atol=REFERENCE_TOL, rtol=0)


def test_explicit_kutta_pair_and_preserved_naca_result():
    r = solve(NACA4("2412"), alpha_deg=4)
    assert isinstance(r.section, NACA4)
    assert_allclose(
        [r.cl, r.cl_circulation, r.cm_c4],
        [0.732044784286, 0.744351139608, -0.058310241659],
        rtol=0,
        atol=5e-13 + 8 * EPS * r.diagnostics.condition_2,
    )
    vertices = np.roll(r.panels.endpoints[:-1], 17, axis=0)
    p = build_panels(np.vstack([vertices, vertices[0]]))
    shifted = _solve_airfoil(p, chord=1, speed=1, alpha_deg=4, trailing_edge=(17, 16))
    assert_allclose(shifted.cp, np.roll(r.cp, 17), rtol=0, atol=4096 * EPS)
    with pytest.raises(ValueError, match="trailing-edge"):
        _solve_airfoil(p, chord=1, speed=1, alpha_deg=4, trailing_edge=(0, 79))


@pytest.mark.parametrize("case", CASES)
def test_lifting_accuracy_envelope(case):
    cm = case.checked_loads()[ORDERS[-1]][2]
    errors = {}
    for n in MESHES:
        r, e, data = compare(case, n, cm)
        errors[n] = e
        assert len(data["cp_error"]) == n
        assert e["cp_max"] == np.max(abs(data["cp_error"]))
        assert_allclose(
            e["cp_rms"],
            math.sqrt(
                np.average((r.cp - data["cp_ref"]) ** 2, weights=r.panels.lengths)
            ),
            rtol=4 * EPS,
        )
        d = r.diagnostics
        assert (
            max(d.backward_error, d.max_normal_over_u, abs(d.kutta_over_u))
            < 8 * n * EPS
        )
        assert d.condition_2 * EPS < 1e-11
    # These bounds express the measured guarantees, with no assumed order.
    for n, limits in [
        (320, (0.05, 0.02, 0.020, 0.035)),
        (640, (0.03, 0.011, 0.011, 0.025)),
    ]:
        for key, bound in zip(
            ("cl_rel", "cl_circulation_rel", "cm_abs", "cp_rms"), limits, strict=True
        ):
            assert errors[n][key] < bound
    fine = errors[640]
    assert fine["peak_x_c"] > 0.999
    assert fine["cp_max_to_98"] < 0.09
    assert abs(fine["projected_cp_max"] - fine["cp_max"]) < 0.001
    assert abs(fine["polygon_cm_error"]) < 2e-6
