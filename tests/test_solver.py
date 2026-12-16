import numpy as np
import pytest
from numpy.testing import assert_allclose

from aerolab import NACA4, build_panels, solve
from aerolab.solver import _pressure_loads, _solve_system

EPS = np.finfo(float).eps
# On the 80-panel mesh kappa_2 is about 86. Allow for conditioning, the
# subtraction of close endpoints and the velocity square in Cp.
FIELD_TOL = 4096 * EPS


def test_quarter_chord_force_and_moment_on_rectangle():
    p = build_panels([[0, 0], [2, 0], [2, 1], [0, 1], [0, 0]])
    # Unit bottom and right pressures give forces (0,1) and (-1/2,0).
    # About (0.5,0), both turn CCW, contributing -1/4 and -1/8 nose-up.
    loads = _pressure_loads(p, np.array([1, 1, 0, 0]), 2, np.array([12, 5]) / 13)
    assert_allclose(loads, [29 / 26, -1 / 13, -3 / 8], rtol=0, atol=4 * EPS)


def test_symmetric_zero_incidence():
    r = solve(NACA4("0012"), alpha_deg=0)
    assert_allclose(r.cp, r.cp[::-1], atol=FIELD_TOL, rtol=0)
    assert_allclose([r.cl, r.cl_circulation, r.cm_c4, r.gamma], 0, atol=128 * EPS)


def test_incidence_reversal_swaps_sides_and_reverses_lift():
    plus = solve(NACA4("0012"), alpha_deg=4)
    minus = solve(NACA4("0012"), alpha_deg=-4)
    assert plus.cl > 0 > minus.cl
    assert plus.circulation < 0 < minus.circulation
    assert_allclose(plus.cp, minus.cp[::-1], rtol=0, atol=FIELD_TOL)
    assert_allclose(plus.vt_over_u, -minus.vt_over_u[::-1], rtol=0, atol=FIELD_TOL)
    assert_allclose(
        [plus.cl, plus.cm_c4, plus.cd_pressure],
        [-minus.cl, -minus.cm_c4, minus.cd_pressure],
        rtol=0,
        atol=128 * EPS,
    )


def test_cambered_zero_incidence():
    r = solve(NACA4("2412"), alpha_deg=0)
    assert r.cl > 0 and r.cl_circulation > 0
    assert r.cm_c4 < 0


@pytest.mark.parametrize("chord,speed", [(1.0, 19.0), (1.7, 1.0), (0.31, 12.0)])
def test_dimensionless_fields_and_strength_units(chord, speed):
    base = solve(NACA4("2412"), alpha_deg=4)
    r = solve(NACA4("2412", chord), alpha_deg=4, speed=speed)
    assert r.section.chord == chord and r.speed == speed and r.alpha_deg == 4
    assert_allclose(r.sigma / speed, base.sigma, rtol=0, atol=FIELD_TOL)
    assert_allclose(r.gamma / speed, base.gamma, rtol=0, atol=FIELD_TOL)
    assert_allclose(r.circulation, r.gamma * sum(r.panels.lengths), rtol=80 * EPS)
    assert_allclose(
        r.cl_circulation, -2 * r.circulation / (speed * chord), rtol=8 * EPS
    )
    for attr in ("cl", "cm_c4", "cd_pressure", "cl_circulation", "vt_over_u", "cp"):
        assert_allclose(getattr(r, attr), getattr(base, attr), rtol=0, atol=FIELD_TOL)
    assert_allclose(r.cp, 1 - r.vt_over_u**2, rtol=0, atol=4 * EPS)
    assert_allclose(
        r.diagnostics.source_flux,
        r.sigma @ r.panels.lengths / (speed * chord),
        rtol=0,
        atol=80 * EPS,
    )
    for field in (r.cp, r.vt_over_u, r.sigma):
        assert not field.flags.writeable


@pytest.mark.parametrize("code", ["0012", "2412"])
def test_refinement_and_boundary_conditions(code):
    results = [solve(NACA4(code), alpha_deg=4, n_panels=n) for n in (40, 80, 160)]
    for r in results:
        d = r.diagnostics
        tol = 8 * r.panels.n_panels * EPS
        assert 0 <= d.backward_error < tol
        assert 0 <= d.max_normal_over_u < tol
        assert abs(d.kutta_over_u) < tol
        assert d.kutta_over_u == r.vt_over_u[0] + r.vt_over_u[-1]
        assert r.vt_over_u[0] < 0 < r.vt_over_u[-1]
        assert 1 < d.condition_2 < 200
        assert d.lift_gap == abs(r.cl - r.cl_circulation)

    coarse, _, fine = results
    assert abs(fine.diagnostics.source_flux) < abs(coarse.diagnostics.source_flux)
    assert fine.diagnostics.lift_gap < coarse.diagnostics.lift_gap
    # No monotonicity requirement for a signed difference of projections.
    assert abs(fine.cd_pressure) < abs(coarse.cd_pressure)


def test_scaled_residual_and_spectral_condition(monkeypatch):
    # A nonsymmetric scaled rotation has singular values 2 and 0.5.
    matrix = np.array([[0.0, -0.5], [2.0, 0.0]])
    q, error, condition = _solve_system(matrix, np.array([-1.0, 6.0]))
    assert_allclose(q, [3.0, 2.0], atol=EPS, rtol=0)
    assert error == 0
    assert_allclose(condition, 4.0, rtol=4 * EPS)
    # Deliberately perturb q. ||Aq-b||_inf = 2, denominator = 2*4 + 6.
    monkeypatch.setattr(np.linalg, "solve", lambda a, b: np.array([4.0, 2.0]))
    _, error, _ = _solve_system(matrix, np.array([-1.0, 6.0]))
    assert_allclose(error, 1 / 7, rtol=4 * EPS)


def test_no_airfoil_kutta_on_generic_geometry():
    triangle = build_panels([[0, 0], [1, 0], [0, 1], [0, 0]])
    with pytest.raises(TypeError, match="NACA4"):
        solve(triangle, alpha_deg=0)


@pytest.mark.parametrize("speed", [0, -1, np.inf, np.nan, True, "1"])
def test_invalid_speed(speed):
    with pytest.raises(ValueError, match="speed"):
        solve(NACA4("0012"), alpha_deg=0, speed=speed)


@pytest.mark.parametrize("alpha", [np.nan, np.inf, None, "4", False])
def test_invalid_angle(alpha):
    with pytest.raises(ValueError, match="alpha_deg"):
        solve(NACA4("0012"), alpha_deg=alpha)


def test_invalid_mesh_count():
    with pytest.raises(ValueError, match="even"):
        solve(NACA4("0012"), alpha_deg=0, n_panels=41)


def test_singular_system_raises_without_fallback():
    with pytest.raises(np.linalg.LinAlgError, match="Hess"):
        _solve_system(np.ones((2, 2)), np.ones(2))


def test_nonfinite_solve_is_rejected(monkeypatch):
    monkeypatch.setattr(np.linalg, "solve", lambda a, b: np.full_like(b, np.nan))
    with pytest.raises(FloatingPointError, match="nonfinite"):
        solve(NACA4("2412"), alpha_deg=4)
