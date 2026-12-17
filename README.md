# AeroLab

AeroLab generates closed NACA four-digit sections and solves steady 2D
incompressible potential flow with an independently implemented Hess–Smith
source/vortex panel method. The numerical package uses only NumPy.

```python
from aerolab import NACA4, solve

result = solve(NACA4("2412", chord=1.0), alpha_deg=4, speed=1.0, n_panels=80)
print(result.cl, result.cm_c4, result.diagnostics)
```

The [solver notes](docs/solver.md) define the inputs, outputs and signs.
The [B2 checks](docs/verification.md) cover the kernels and boundary conditions.
The [B3 study](docs/lifting-reference.md) measures lifting accuracy against
two independent Joukowski solutions. Pressure drag is a signed numerical residual.
The model cannot predict viscous drag, separation or stall. XFOIL comparisons,
a UI, CAD integration and executable packaging remain future work.

## Install and check

Run from the AeroLab root in PowerShell. The package declares Python 3.11+.
The numerical tests ran on Windows with CPython 3.14.10 and 3.15.2, NumPy 2.5.5
and pytest 9.2.0. The plots and quality checks used CPython 3.15.2,
Matplotlib 3.11.2 and Ruff 0.17.6. The installs used pip 26.2.2 and
setuptools 84.2.1. Create the environment only if it is missing.

```powershell
if (!(Test-Path .venv)) { py -3.15 -m venv .venv }
$python = (Resolve-Path .\.venv\Scripts\python.exe).Path
& $python -m pip install -e ".[dev,plot]"
& $python -I -c "import aerolab; print(aerolab.__file__)"
& $python -m pytest -q
& $python -m ruff check .
& $python -m ruff format --check .
& $python -m pip check
```

For an offline install with cached wheels, add `--no-index --find-links .\build\wheels`
to the pip command. For a NumPy-only installation use `& $python -m pip install .`
in a fresh environment. The `dev` extra adds pytest and Ruff. The examples
and study figures need the `plot` extra.

## B3 · Lifting accuracy

```powershell
.\.venv\Scripts\python.exe -m verification.study
```

The study writes five CSVs and two plots under `build/b3-verification/`.
For the two Joukowski cases at +4°, 320 panels gave pressure lift within
5% and circulation lift within 2%. At 640 panels these fell below 3% and
1.1%. Peak pressure near the cusp and the small symmetric pitching moment
remain unreliable. See [panel guidance](docs/lifting-reference.md#panel-guidance)
for scope and separate NACA refinement results.

## B2 · Pressure and loads

```powershell
.\.venv\Scripts\python.exe examples\benchmarks.py
```

This writes the five baseline cases, two pressure plots and the +4° refinement
series to `build/b2-benchmarks/`. See the [CSV schemas](docs/verification.md#exports).

## B1 · Geometry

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
