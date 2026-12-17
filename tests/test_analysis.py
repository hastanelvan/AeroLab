"""Study orchestration must preserve each individual production solution."""

import csv
import itertools
import subprocess
import sys
from io import StringIO

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from aerolab import NACA4, analysis, solve
from aerolab.analysis import Case, compare, refine, sweep
from aerolab.exports import summary_csv, surface_csv

SECTION = NACA4("2412", 1.7)
CASE = Case(SECTION, speed=7.5, n_panels=80)


def _matches(actual, section, alpha, n):
    ref = solve(section, alpha_deg=alpha, speed=7.5, n_panels=n)
    assert actual.section == section
    assert (actual.alpha_deg, actual.speed, actual.panels.n_panels) == (alpha, 7.5, n)
    assert_array_equal(actual.cp, ref.cp)
    assert_array_equal(actual.vt_over_u, ref.vt_over_u)
    assert actual.cl == ref.cl
    assert actual.cl_circulation == ref.cl_circulation
    assert actual.cm_c4 == ref.cm_c4
    assert actual.cd_pressure == ref.cd_pressure
    assert actual.diagnostics == ref.diagnostics


def test_sweep_preserves_inputs_and_symmetric_solution():
    section = NACA4("0012", 1.7)
    angles = [-4, 0, 4]
    results = sweep(Case(section, speed=7.5, n_panels=80), iter(angles))
    for r, angle in zip(results, angles, strict=True):
        _matches(r, section, angle, 80)
    negative, zero, positive = results
    tol = 80 * 32 * np.finfo(float).eps  # accumulated projection roundoff
    assert_allclose([zero.cl, zero.cm_c4], 0, atol=tol)
    assert negative.cl < 0 < positive.cl
    assert_allclose(negative.cp, positive.cp[::-1], rtol=0, atol=tol)


def test_compare_holds_dimensional_inputs_and_refine_changes_only_mesh():
    first, second = compare(CASE, "0012")
    _matches(first, SECTION, 4, 80)
    _matches(second, NACA4("0012", 1.7), 4, 80)
    counts = [40, 60, 120]
    for result, n in zip(refine(CASE, counts), counts, strict=True):
        _matches(result, SECTION, 4, n)
    assert CASE.n_panels == 80


@pytest.mark.parametrize(
    "settings",
    [
        {"alpha_deg": np.nan},
        {"alpha_deg": True},
        {"alpha_deg": 15.01},
        {"speed": np.inf},
        {"speed": 0.09},
        {"speed": 101},
        {"n_panels": 41},
        {"n_panels": 38},
        {"n_panels": 642},
        {"n_panels": 80.0},
    ],
)
def test_invalid_study_inputs(settings):
    with pytest.raises(ValueError):
        Case(SECTION, **settings)


def test_section_envelope_and_invalid_comparison():
    for code in ("7412", "2112", "0031"):
        with pytest.raises(ValueError):
            Case(NACA4(code))
    for chord in (0.009, 101):
        with pytest.raises(ValueError, match="chord"):
            Case(NACA4("0012", chord))
    with pytest.raises(TypeError, match="NACA4"):
        Case("0012")
    for second in ("2412", "12", "2112", "=2+2"):
        with pytest.raises(ValueError):
            compare(CASE, second)


def test_invalid_batches_never_solve_even_a_prefix(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("started a solve on an invalid batch")

    monkeypatch.setattr(analysis, "solve", unexpected)
    for values in ([], [4], [3, -1], [0, 0], [1, np.inf], itertools.count()):
        with pytest.raises(ValueError):
            sweep(CASE, values)
    for values in ([80, 80], [40, 81], [80, 40], range(40, 58, 2)):
        with pytest.raises(ValueError):
            refine(CASE, values)


@pytest.mark.parametrize("failure", [FloatingPointError, np.linalg.LinAlgError])
def test_failure_has_case_context_and_aborts_batch(monkeypatch, failure):
    calls = []

    def fail_second(*args, **kw):
        calls.append(kw["alpha_deg"])
        if len(calls) == 2:
            raise failure("test fault")
        return solve(*args, **kw)

    monkeypatch.setattr(analysis, "solve", fail_second)
    with pytest.raises(ArithmeticError, match="2412, 2°.*80 panels") as caught:
        sweep(CASE, [0, 2, 4])
    assert isinstance(caught.value.__cause__, failure)
    assert calls == [0, 2]


def test_export_round_trip_schema_units_order_and_diagnostics():
    results = compare(CASE, "0012")
    totals = summary_csv(results)
    surface = surface_csv(results)
    assert summary_csv(iter(results)) == totals
    assert surface_csv(iter(results)) == surface
    assert b"\r" not in totals + surface
    rows = list(csv.DictReader(StringIO(totals.decode())))
    settings = [
        "naca4",
        "chord_m",
        "speed_m_s",
        "alpha_deg",
        "n_panels",
        "trailing_edge",
    ]
    assert list(rows[0]) == settings + [
        "cl_pressure",
        "cl_circulation",
        "cm_c4",
        "gamma_m_s",
        "circulation_m2_s",
        "cd_pressure_residual",
        "backward_error",
        "max_normal_over_u",
        "kutta_over_u",
        "condition_2",
        "source_flux",
        "lift_gap",
    ]
    panels = list(csv.DictReader(StringIO(surface.decode())))
    assert list(panels[0]) == settings + [
        "panel",
        "surface",
        "x_start_m",
        "y_start_m",
        "x_end_m",
        "y_end_m",
        "x_mid_m",
        "y_mid_m",
        "length_m",
        "sigma_m_s",
        "vt_over_u",
        "cp",
    ]
    assert len(panels) == 160
    for k, (row, r) in enumerate(zip(rows, results, strict=True)):
        assert [row[name] for name in settings] == [
            ("2412", "0012")[k],
            "1.7",
            "7.5",
            "4.0",
            "80",
            "closed",
        ]
        d = r.diagnostics
        assert list(map(float, list(row.values())[6:])) == [
            r.cl,
            r.cl_circulation,
            r.cm_c4,
            r.gamma,
            r.circulation,
            r.cd_pressure,
            d.backward_error,
            d.max_normal_over_u,
            d.kutta_over_u,
            d.condition_2,
            d.source_flux,
            d.lift_gap,
        ]
        p = r.panels
        for i, record in enumerate(panels[k * 80 : (k + 1) * 80]):
            assert all(record[name] == row[name] for name in settings)
            assert int(record["panel"]) == i
            assert record["surface"] == ("upper" if i < 40 else "lower")
            assert list(map(float, list(record.values())[8:])) == [
                *p.endpoints[i],
                *p.endpoints[i + 1],
                *p.midpoints[i],
                p.lengths[i],
                r.sigma[i],
                r.vt_over_u[i],
                r.cp[i],
            ]
    for export in (summary_csv, surface_csv):
        with pytest.raises(ValueError, match="at least one"):
            export([])


def test_numerical_imports_are_independent_of_presentation():
    code = """
import sys
from aerolab import analysis, exports, field, NACA4
r = analysis.Case(NACA4("2412"), n_panels=40).run()
assert exports.summary_csv([r]) and field.velocity_grid(r)
assert not {"matplotlib", "streamlit", "pandas", "dashboard", "examples",
            "verification"}.intersection(sys.modules)
"""
    subprocess.run([sys.executable, "-I", "-c", code], check=True, timeout=30)
