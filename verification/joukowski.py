"""Independent smooth-boundary reference for two unit-chord Joukowski sections.

Mapping length a = 1. Speed U = 1 m/s. Phase q increases CCW from the cusp.
No panel geometry, influence kernels or discrete solutions enter this module.
"""

import cmath
import math
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]
ComplexArray = NDArray[np.complex128]
TAU = 2 * math.pi
ORDERS = (64, 128, 256, 512, 1024)
REFERENCE_TOL = 512 * np.finfo(float).eps


def _nose_phase(center: complex) -> float:
    """Find the smooth point farthest from J(1) by log-distance stationarity."""
    lo, hi = math.pi / 2, 3 * math.pi / 2
    for _ in range(55):
        q = (lo + hi) / 2
        radial = (1 - center) * cmath.exp(1j * q)
        slope = 1 / math.tan(q / 2) - (1j * radial / (center + radial)).real
        if slope > 0:
            lo = q
        else:
            hi = q
    return (lo + hi) / 2


@dataclass(frozen=True)
class Section:
    name: str
    center: complex
    q_le: float
    chord_vector: complex
    alpha_deg: float = 4.0

    @classmethod
    def from_center(cls, name: str, center: complex) -> "Section":
        # The nose bracket and uniqueness bound are for these small offsets.
        if center.real >= 0 or abs(center) > 0.15:
            raise ValueError("expected a small leftward circle offset")
        q_le = _nose_phase(center)
        zeta = center + (1 - center) * cmath.exp(1j * q_le)
        return cls(name, center, q_le, 2 - (zeta + 1 / zeta))

    @property
    def radius(self) -> float:
        return abs(1 - self.center)

    @property
    def theta_te(self) -> float:
        return cmath.phase(1 - self.center)

    @property
    def alpha_map(self) -> float:
        return math.radians(self.alpha_deg) + cmath.phase(self.chord_vector)

    @property
    def circulation(self) -> float:
        raw = 2 * TAU * self.radius * math.sin(self.theta_te - self.alpha_map)
        return raw / abs(self.chord_vector)

    @property
    def cl(self) -> float:
        return -2 * self.circulation

    def surface(self, q: Array) -> tuple[ComplexArray, ComplexArray, Array]:
        """Return physical position, dz/dq and signed Vt/U for 0 <= q <= 2 pi."""
        offset = (1 - self.center) * np.expm1(1j * q)
        zeta = 1 + offset
        # J(zeta) - 2 = (zeta - 1)^2 / zeta
        z = 1 + offset**2 / (zeta * self.chord_vector)
        derivative = offset * (zeta + 1) / zeta**2
        dz = 1j * (zeta - self.center) * derivative / self.chord_vector
        # Cancel sin(q/2) before evaluation, including both one-sided limits.
        vt = -2 * np.cos(q / 2 + self.theta_te - self.alpha_map)
        vt *= abs(zeta) ** 2 / (self.radius * abs(zeta + 1))
        return z, dz, vt

    def pressure_loads(self, count: int) -> tuple[float, float, float]:
        """Periodic midpoint quadrature of smooth pressure, returning Cl, Cd, Cm."""
        step = TAU / count
        z, dz, vt = self.surface((np.arange(count) + 0.5) * step)
        df = 1j * (1 - vt**2) * dz * step
        force = df.sum() * cmath.exp(-1j * math.radians(self.alpha_deg))
        moment = -np.imag(np.conj(z - 0.25) * df).sum()
        return float(force.imag), float(force.real), float(moment)

    def moment_from_residue(self) -> float:
        """Independent far-field contour integral, used to check quadrature."""
        a = self.alpha_map
        h = 2 - 0.75 * self.chord_vector
        k = 2 * self.radius * math.sin(self.theta_te - a)
        arm = ((h - self.center) * cmath.exp(-1j * a)).real
        return 2 * TAU * (math.sin(2 * a) - k * arm) / abs(self.chord_vector) ** 2

    def checked_loads(self) -> dict[int, tuple[float, float, float]]:
        """Resolve the smooth reference before comparing any panel solution."""
        loads = {n: self.pressure_loads(n) for n in ORDERS}
        exact = np.array([self.cl, 0.0, self.moment_from_residue()])
        fine = np.array(list(loads.values())[-3:])
        if not np.all(np.abs(fine - exact) <= REFERENCE_TOL):
            raise ArithmeticError(f"unresolved smooth loads for {self.name}")
        return loads


CASES = (
    Section.from_center("symmetric", -0.1 + 0j),
    Section.from_center("cambered", -0.1 + 0.06j),
)
