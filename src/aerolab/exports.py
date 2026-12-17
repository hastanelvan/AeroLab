"""Deterministic, in-memory CSVs for NACA settings, diagnostics and surface fields."""

import csv
from collections.abc import Iterable, Iterator
from dataclasses import asdict
from io import StringIO

from .solver import Solution


def _settings(result: Solution) -> dict:
    section = result.section
    if section is None:
        raise ValueError("study exports require a NACA solution")
    return {
        "naca4": section.designation,
        "chord_m": section.chord,
        "speed_m_s": result.speed,
        "alpha_deg": result.alpha_deg,
        "n_panels": result.panels.n_panels,
        "trailing_edge": "closed",
    }


def summary(result: Solution) -> dict:
    """One row per case, including each signed residual from the production solve."""
    return {
        **_settings(result),
        "cl_pressure": result.cl,
        "cl_circulation": result.cl_circulation,
        "cm_c4": result.cm_c4,
        "gamma_m_s": result.gamma,
        "circulation_m2_s": result.circulation,
        "cd_pressure_residual": result.cd_pressure,
        **asdict(result.diagnostics),
    }


def _panels(result: Solution) -> Iterator[dict]:
    settings = _settings(result)
    p = result.panels
    for i, (x, y) in enumerate(p.midpoints):
        yield {
            **settings,
            "panel": i,
            "surface": "upper" if i < p.n_panels // 2 else "lower",
            "x_start_m": p.endpoints[i, 0],
            "y_start_m": p.endpoints[i, 1],
            "x_end_m": p.endpoints[i + 1, 0],
            "y_end_m": p.endpoints[i + 1, 1],
            "x_mid_m": x,
            "y_mid_m": y,
            "length_m": p.lengths[i],
            "sigma_m_s": result.sigma[i],
            "vt_over_u": result.vt_over_u[i],
            "cp": result.cp[i],
        }


def _csv(rows: Iterator[dict]) -> bytes:
    first = next(rows, None)
    if first is None:
        raise ValueError("at least one solution is required")
    stream = StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=first.keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerow(first)
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def summary_csv(results: Iterable[Solution]) -> bytes:
    """UTF-8 CSV of loads and diagnostics, in study order."""
    return _csv(summary(r) for r in results)


def surface_csv(results: Iterable[Solution]) -> bytes:
    """UTF-8 CSV of straight panels and exterior midpoint fields, in contour order."""
    return _csv(row for r in results for row in _panels(r))
