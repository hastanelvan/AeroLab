# AeroLab

**B1 · Two-dimensional geometry** generates closed NACA four-digit airfoils and
straight panels using NumPy. This is an independent engineering portfolio project.
Later milestones cover the Hess–Smith source/vortex solver, aerodynamic
coefficients, XFOIL comparisons, a Streamlit UI, ANSYS/CAD integration and
executable packaging.

## Reproduce B1

Run from the AeroLab root in PowerShell. The package declares Python 3.11+.
The numerical tests ran on Windows with CPython 3.14.10 and 3.15.2, NumPy 2.5.5
and pytest 9.2.0. The plots and quality checks used CPython 3.15.2,
Matplotlib 3.11.2 and Ruff 0.17.6. The installs used pip 26.2.2 and
setuptools 84.2.1. The checks below use a regular wheel installation.
Reinstall after editing `src/`.

```powershell
py -3.15 -m venv .venv
$python = (Resolve-Path .\.venv\Scripts\python.exe).Path
& $python -m pip install ".[dev,plot]"
Push-Location ..
try {
    & $python -I -c "import sys, aerolab; assert 'matplotlib' not in sys.modules; print(aerolab.__file__)"
} finally { Pop-Location }
& $python -m pytest -q
& $python -m ruff check .
& $python -m ruff format --check .
& $python -m pip check
```

For a NumPy-only installation, use `& $python -m pip install .` in a fresh
environment. The `dev` extra adds pytest and Ruff. Only the example needs
the `plot` extra.

Generate both examples with one command after installation.

```powershell
.\.venv\Scripts\python.exe examples\geometry.py
```

The ignored `build/b1-geometry/` directory receives `naca0012.csv`,
`naca0012.png`, `naca2412.csv` and `naca2412.png`. Both use a 1 m chord,
80 cosine-spaced panels and a closed trailing edge. Each CSV contains
`endpoint_index,x_m,y_m` with zero-based indices 0–80 and coordinates in
metres. Each PNG shows the profile and a second equal-scale view with selected
tangents and outward normals.

## Use the geometry

```python
from aerolab import NACA4, build_panels

section = NACA4("2412", chord=1.0)
points = section.coordinates(n_panels=80)
panels = build_panels(points)
```

Use four ASCII digits, including leading zeros. Supply an even total panel count
of at least four. The counterclockwise contour goes from the upper trailing edge
through the leading edge to the lower trailing edge. The [geometry notes](docs/geometry.md)
give the equations, trailing-edge adjustment, array contract, references and
independent numerical checkpoints.
