# AeroLab

AeroLab generates closed NACA four-digit sections and solves steady 2D
incompressible potential flow with an independently implemented Hess–Smith
source/vortex panel method. Use the NumPy-only package from Python or run
the optional **local Streamlit dashboard** to explore surface loads, sweeps,
section comparisons, mesh sensitivity and computed streamlines.

![Local dashboard showing computed exterior flow and diagnostics for NACA 2412 at +4°](docs/images/naca2412-exterior-flow.png)

**Dashboard views**

[Single airfoil](docs/images/naca2412-single-airfoil.png) ·
[Angle sweep](docs/images/naca2412-angle-sweep.png) ·
[Compare airfoils](docs/images/naca2412-vs-0012.png) ·
[Mesh refinement](docs/images/naca2412-mesh-refinement.png) ·
[Theory & verification](docs/images/theory-and-verification.png)

```python
from aerolab import NACA4, solve
from aerolab.analysis import Case, compare, refine, sweep
from aerolab.exports import summary_csv

foil = NACA4("2412", chord=1.0)
result = solve(foil, alpha_deg=4, speed=1.0, n_panels=320)
print(result.cl, result.cm_c4, result.diagnostics)
case = Case(foil, alpha_deg=4, speed=1, n_panels=320)
polar = sweep(case, [-4, -2, 0, 2, 4])
pair = compare(case, "0012")
grids = refine(case)
print(summary_csv(polar).decode())
```

The [solver notes](docs/solver.md) define the inputs, outputs and signs.
The [B2 checks](docs/verification.md) cover the kernels and boundary conditions.
The [B3 study](docs/lifting-reference.md) measures lifting accuracy against
two independent Joukowski solutions. The [analysis guide](docs/analysis.md)
explains the dashboard, exported fields and external comparison status.

The lift gap measures agreement between estimators. Pressure drag is a signed
numerical residual. The model cannot predict physical drag, efficiency,
separation, stall or maximum physical lift.

## Install the solver

Run from the checkout root. Python 3.11+ is declared. Windows testing used
CPython 3.14.10 for numerical work and 3.15.2 for the full application, with
NumPy 2.5.5. Reuse an existing environment if available. For the standalone
solver and study helpers, install the package without extras.

Windows PowerShell

```powershell
if (!(Test-Path .venv)) { py -3.15 -m venv .venv }
$python = (Resolve-Path .\.venv\Scripts\python.exe).Path
& $python -m pip install .
& $python -I -c "import aerolab; print(aerolab.__file__)"
```

Unix shell

```sh
test -d .venv || python3 -m venv .venv
.venv/bin/python -m pip install .
```

## Run the dashboard

The app lives in the source checkout. Use the **dashboard** extra in a local
environment. Always launch from the root so Streamlit reads
`.streamlit/config.toml`. No API keys, XFOIL or internet connection are
required to run the installed app.

Windows PowerShell

```powershell
.\.venv\Scripts\python.exe -m pip install -e ".[dashboard]"
.\.venv\Scripts\python.exe -m streamlit run streamlit_app.py
```

Unix shell

```sh
.venv/bin/python -m pip install -e '.[dashboard]'
.venv/bin/python -m streamlit run streamlit_app.py
```

Open **http://127.0.0.1:8501**. Start with the 2412 section at +4°, edit
the sidebar and select **Run analysis**. Try **Compute streamlines** or
switch to the angle sweep, two-section comparison or mesh series. Download
the inputs, results and plots below the diagnostics. **Reset** restores
defaults. **Theory & verification** gives the relevant evidence. Stop the
server with Ctrl+C.

## Reproduce B4 and run checks

The `plot` extra provides Matplotlib for examples without Streamlit.
`dashboard` includes plotting. The `dev` extra adds pytest and Ruff. Use
the corresponding Unix interpreter path for these PowerShell commands.

```powershell
$python = (Resolve-Path .\.venv\Scripts\python.exe).Path
& $python -m pip install -e ".[dashboard,dev]"
$env:OPENBLAS_NUM_THREADS = "1"
& $python -m examples.studies
& $python -m pytest -W error -q
& $python -m ruff check .
& $python -m ruff format --check .
& $python -m pip check
```

The study writes to `build/b4-studies/`. It includes NACA 0012 and 2412
from −8° through +8°, closed-edge coordinates, plots and a
[wind-tunnel comparison](docs/experiment.md). For free-transition NACA 0012
at Mach 0.15 and Re = 5.97 million, the 320-panel lift slope between
−4.05° and +4.18° exceeded the NASA endpoint slope by 12.79%.
This discrepancy is specific to the experiment and interval.

The separate [XFOIL 6.99 comparison](docs/xfoil.md) used matched 80- and
160-panel geometries at −4°, 0° and +4°. On 160 panels, the largest
absolute differences in pressure and circulation lift against XFOIL were
about 0.00418 and 0.00207. Local pressure remained sensitive to XFOIL
resolution. Absolute NACA numerical accuracy remains unknown.

## B3 · Lifting accuracy

```powershell
.\.venv\Scripts\python.exe -m verification.study
```

The study writes five CSVs and two plots under `build/b3-verification/`.
For the two Joukowski cases at +4°, 320 panels gave pressure lift within
5% and circulation lift within 2%. At 640 panels, the measured errors were
2.60–2.65% and 1.06–1.07% respectively for these two cases. Local peak
pressure errors near the cusp grew with refinement. The small symmetric
moment had the wrong sign at every tested mesh. For 0012 at +4° and 2412
at 0° and +4°, increasing from 320 to 640 panels changed pressure lift
by at most 0.00112. Start at 320 for these cases and
check refinement for your case. See [panel guidance](docs/lifting-reference.md#panel-guidance)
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
