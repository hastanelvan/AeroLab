"""Two-dimensional airfoil and panel geometry."""

from .naca import NACA4
from .panels import PanelGeometry, build_panels

__all__ = ["NACA4", "PanelGeometry", "build_panels"]
