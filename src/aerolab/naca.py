"""NACA four-digit profiles with a closed trailing edge."""

import math
import re
from dataclasses import dataclass
from numbers import Integral, Real

import numpy as np
from numpy.typing import ArrayLike, NDArray


def _stations(x_over_c: ArrayLike) -> NDArray[np.float64]:
    x = np.asarray(x_over_c)
    if x.dtype.kind not in "iuf" or not np.all((0 <= x) & (x <= 1)):
        raise ValueError("x_over_c must contain only real stations in [0, 1]")
    return x.astype(np.float64, copy=False)


@dataclass(frozen=True, slots=True)
class NACA4:
    """A four-digit designation and a positive chord in metres."""

    designation: str
    chord: float = 1.0

    def __post_init__(self) -> None:
        if not isinstance(self.designation, str) or not re.fullmatch(
            r"[0-9]{4}", self.designation
        ):
            raise ValueError("designation must be a string of four ASCII digits")
        if (self.designation[0] == "0") != (self.designation[1] == "0"):
            raise ValueError("camber and camber position must both be zero or nonzero")
        if self.designation[2:] == "00":
            raise ValueError("thickness must be positive")

        message = "chord must be a finite positive length in metres"
        if isinstance(self.chord, bool) or not isinstance(self.chord, Real):
            raise ValueError(message)
        try:
            chord = float(self.chord)
        except OverflowError as exc:
            raise ValueError(message) from exc
        if not math.isfinite(chord) or chord <= 0:
            raise ValueError(message)
        object.__setattr__(self, "chord", chord)

    @property
    def max_camber(self) -> float:
        """Maximum mean-line height as a fraction of chord."""
        return int(self.designation[0]) / 100

    @property
    def camber_position(self) -> float:
        """Chord fraction at maximum camber, or zero for symmetric sections."""
        return int(self.designation[1]) / 10

    @property
    def thickness_ratio(self) -> float:
        """Nominal full thickness as a fraction of chord."""
        return int(self.designation[2:]) / 100

    def mean_line(
        self, x_over_c: ArrayLike
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """Return mean-line height in metres and dimensionless dy/dx at x/c."""
        x = _stations(x_over_c)
        m, p = self.max_camber, self.camber_position
        if m == 0:
            return np.zeros_like(x), np.zeros_like(x)

        # Measure from each end toward the shared vertex to retain small heights.
        span = np.where(x <= p, p, 1 - p)
        u = np.where(x <= p, x, 1 - x) / span
        height = m * u * (2 - u)
        slope = 2 * m * (p - x) / span**2
        return np.asarray(self.chord * height), np.asarray(slope)

    def half_thickness(self, x_over_c: ArrayLike) -> NDArray[np.float64]:
        """Return the distance in metres measured normal to the mean line."""
        x = _stations(x_over_c)
        # Factor the closed (-0.1036) polynomial to avoid cancellation as x -> 1.
        # See docs/geometry.md for the expansion in the conventional basis.
        root = np.sqrt(x)
        shape = (1 - x) * (
            0.2969 * root / (1 + root) + 0.1709 * x - 0.1807 * x**2 + 0.1036 * x**3
        )
        return np.asarray(self.chord * (5 * self.thickness_ratio * shape))

    def coordinates(self, n_panels: int) -> NDArray[np.float64]:
        """Return (N+1, 2) CCW endpoints in metres, upper TE to LE to lower TE."""
        if not isinstance(n_panels, Integral) or n_panels < 4 or n_panels % 2:
            raise ValueError("n_panels must be an even integer of at least 4")

        angles = np.linspace(0, np.pi, int(n_panels) // 2 + 1)
        x = (1 - np.cos(angles)) / 2
        height, slope = self.mean_line(x)
        theta = np.arctan(slope)
        thickness = self.half_thickness(x)

        mean = np.column_stack((self.chord * x, height))
        offset = thickness[:, None] * np.column_stack((-np.sin(theta), np.cos(theta)))
        upper, lower = mean + offset, mean - offset
        return np.concatenate((upper[::-1], lower[1:]))
