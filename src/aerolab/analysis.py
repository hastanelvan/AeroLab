"""Bounded NACA studies. Each case uses the public, single-section solver."""

from collections.abc import Iterable
from dataclasses import dataclass, replace
from itertools import islice, pairwise
from numbers import Integral

import numpy as np

from .naca import NACA4
from .solver import Solution, _finite_real, solve

MESHES = (40, 80, 160, 320, 640)
MAX_ANGLES = 25
MAX_MESHES = 8


def _bounded(value: float, name: str, low: float, high: float) -> float:
    value = _finite_real(value, name)
    if not low <= value <= high:
        raise ValueError(f"{name} must be between {low} and {high}")
    return value


@dataclass(frozen=True, slots=True)
class Case:
    """Study settings in metres, degrees and m/s. Panel count covers both sides."""

    section: NACA4
    alpha_deg: float = 4.0
    speed: float = 1.0
    n_panels: int = 320

    def __post_init__(self) -> None:
        s = self.section
        if not isinstance(s, NACA4):
            raise TypeError("a study requires a NACA4 section")
        _bounded(s.chord, "chord (m)", 0.01, 100)
        if s.max_camber > 0.06 or s.thickness_ratio > 0.30:
            raise ValueError("studies support up to 6% camber and 30% thickness")
        if s.max_camber and not 0.2 <= s.camber_position <= 0.8:
            raise ValueError("camber position must be from 20% to 80% chord")
        alpha = _bounded(self.alpha_deg, "incidence (degrees)", -15, 15)
        speed = _bounded(self.speed, "speed (m/s)", 0.1, 100)
        n = self.n_panels
        if not isinstance(n, Integral) or not 40 <= n <= 640 or n % 2:
            raise ValueError("panel count must be an even integer from 40 to 640")
        object.__setattr__(self, "alpha_deg", alpha)
        object.__setattr__(self, "speed", speed)
        object.__setattr__(self, "n_panels", int(n))

    def run(self) -> Solution:
        """Solve once. A numerical failure aborts the study with case context."""
        try:
            return solve(
                self.section,
                alpha_deg=self.alpha_deg,
                speed=self.speed,
                n_panels=self.n_panels,
            )
        except (np.linalg.LinAlgError, FloatingPointError) as exc:
            raise ArithmeticError(
                f"Solver failed for NACA {self.section.designation}, "
                f"{self.alpha_deg:g}°, {self.n_panels} panels. "
                "Check the geometry and try another resolution."
            ) from exc


def _series(
    case: Case, field: str, values: Iterable, limit: int
) -> tuple[Solution, ...]:
    # Bound consumption even for generators. Validate the whole batch before solving.
    sample = list(islice(values, limit + 1))
    if not 2 <= len(sample) <= limit:
        raise ValueError(f"provide 2 to {limit} values for {field}")
    cases = [replace(case, **{field: v}) for v in sample]
    if any(getattr(a, field) >= getattr(b, field) for a, b in pairwise(cases)):
        raise ValueError(f"{field} values must be strictly increasing")
    return tuple(c.run() for c in cases)


def sweep(case: Case, angles_deg: Iterable[float]) -> tuple[Solution, ...]:
    """Run 2–25 strictly increasing angles, inclusive of the supplied endpoints."""
    return _series(case, "alpha_deg", angles_deg, MAX_ANGLES)


def compare(case: Case, other_designation: str) -> tuple[Solution, Solution]:
    """Compare two distinct sections with identical chord, flow and panel count."""
    other = NACA4(other_designation, chord=case.section.chord)
    if other == case.section:
        raise ValueError("choose two different NACA sections")
    second = replace(case, section=other)
    return case.run(), second.run()


def refine(case: Case, counts: Iterable[int] = MESHES) -> tuple[Solution, ...]:
    """Solve on 2–8 increasing grids. The supplied counts replace case.n_panels."""
    return _series(case, "n_panels", counts, MAX_MESHES)
