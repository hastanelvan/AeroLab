"""Two-dimensional airfoil geometry and incompressible potential flow."""

from .naca import NACA4
from .panels import PanelGeometry, build_panels
from .solver import Diagnostics, Solution, solve

__all__ = ["NACA4", "Diagnostics", "PanelGeometry", "Solution", "build_panels", "solve"]
