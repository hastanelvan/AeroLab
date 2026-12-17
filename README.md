# AeroLab
[![CI](https://github.com/hastanelvan/AeroLab/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/hastanelvan/AeroLab/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/License-BSD--3--Clause-blue.svg)](LICENSE)
![Python](https://img.shields.io/badge/Python-3.11%2B-blue)
[![Release](https://img.shields.io/github/v/release/hastanelvan/AeroLab)](https://github.com/hastanelvan/AeroLab/releases/latest)
![Tests](https://img.shields.io/badge/tests-123%20passed-brightgreen)

AeroLab generates closed NACA four-digit airfoils and solves steady, two-dimensional
incompressible potential flow with an independently implemented Hess–Smith
source/vortex panel method. Use Python for numerical work or the local
Streamlit dashboard for interactive studies and CSV and PNG exports.

![Local dashboard showing computed exterior flow and diagnostics for NACA 2412 at +4°](docs/images/naca2412-exterior-flow.png)

[Single airfoil](docs/images/naca2412-single-airfoil.png) ·
[Angle sweep](docs/images/naca2412-angle-sweep.png) ·
[Compare airfoils](docs/images/naca2412-vs-0012.png) ·
[Mesh refinement](docs/images/naca2412-mesh-refinement.png) ·
[Theory & verification](docs/images/theory-and-verification.png)

## Choose a distribution

| Goal | What to open |
| --- | --- |
| Dashboard, examples, verification and documentation | The full AeroLab source ZIP or a Git checkout |
| Numerical Python API | The `aerolab-0.1.0-py3-none-any.whl` wheel or a local project installation |
| Build the numerical library from source | The Python sdist `aerolab-0.1.0.tar.gz` |

Python 3.11 or newer is required. For a new installation, use a maintained
patch release with current security fixes, such as CPython 3.15.3 or later
in that series. Before installing over the network, check the
[interpreter and pip guidance](docs/advisories.md#interpreter-and-installer).
The wheel and sdist provide the `aerolab` package with NumPy as its only
required runtime dependency. They omit `streamlit_app.py`, the dashboard,
examples, verification programs, test suite and documentation tree.
Installing optional packages alone cannot supply those files.

## Run the dashboard

**From a ZIP**, extract the full archive first. **From Git**, clone the
repository using its actual clone address or open your existing checkout.
In either case, open a terminal in the folder containing `pyproject.toml`,
`streamlit_app.py` and `.streamlit/config.toml`. Keep the hidden configuration
folder when copying files.

Create the virtual environment once. The commands below use its Python
directly, so no activation or shell policy change is needed.

Windows PowerShell

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install ".[dashboard]"
.\.venv\Scripts\python.exe -m streamlit run streamlit_app.py --server.address 127.0.0.1
```

Unix shell

```sh
python3 -m venv .venv
.venv/bin/python -m pip install '.[dashboard]'
.venv/bin/python -m streamlit run streamlit_app.py --server.address 127.0.0.1
```

Keep the terminal open and visit **http://127.0.0.1:8501**. Use the port
shown in the terminal if it differs. For later sessions run the launch
command from the same folder. Ctrl+C stops that server. Once installed, the
dashboard works without internet access, accounts, API keys or XFOIL.
Open the local URL directly. For offline hosts, prefer Streamlit 1.68.0
or later in the 1.x series to avoid [delays during cross-origin checks](docs/advisories.md#dashboard-origins).

Start with NACA 2412 at +4°, 1 m chord, 1 m/s and 320 total panels. Select
**Run analysis** after changing settings. Enable **Compute streamlines**
for the flow figure. Compare a second section or use the sweep and
refinement views. Downloads appear below the diagnostics. **Reset** restores
the defaults. See the [analysis and export guide](docs/analysis.md).

## Numerical API

In a fresh virtual environment, run `python -m pip install .` from the
source root. For the standalone wheel, open a terminal in its directory
and use `python -m pip install ./aerolab-0.1.0-py3-none-any.whl` instead.
Here and below, `python` means the environment's interpreter as shown above.

```python
from aerolab import NACA4, solve
from aerolab.analysis import Case, compare, refine, sweep
from aerolab.exports import summary_csv

foil = NACA4("2412", chord=1.0)
result = solve(foil, alpha_deg=4, speed=1.0, n_panels=320)
print(result.cl, result.cl_circulation, result.cm_c4)
case = Case(foil, alpha_deg=4, speed=1, n_panels=320)
angles = sweep(case, [-4, -2, 0, 2, 4])
pair = compare(case, "0012")
grids = refine(case)
print(summary_csv(angles).decode())
```

The first line of output should be approximately `0.739476 0.742632 -0.060520`.
Pass four ASCII digits, including leading zeros. Coordinates are in metres.
The closed contour runs counterclockwise from the upper trailing edge around
the nose to the lower trailing edge. See the [geometry](docs/geometry.md)
and [solver](docs/solver.md) references for equations and conventions.

## How to interpret results

The [distributed tables](docs/data/README.md) preserve results from the
[verification studies](docs/verification.md). The lift-estimator gap and
small equation residuals describe consistency. Pressure drag is a signed
numerical imbalance. AeroLab does not predict physical profile drag,
efficiency, separation, stall or maximum physical lift.

- **Analytical lifting cases.** For the two [Joukowski sections](docs/lifting-reference.md)
  at +4° and 640 panels, pressure lift errors were 2.60–2.65% and
  circulation lift errors were 1.06–1.07%. Local pressure errors near the
  cusp grew with refinement. The small symmetric quarter-chord moment had
  the wrong sign on every tested mesh.
- **NACA mesh sensitivity.** For 0012 at +4° and 2412 at 0° and +4°,
  increasing from 320 to 640 panels changed pressure lift by at most
  0.00112. Start at 320 for these cases and check your own refinement.
  Absolute NACA numerical accuracy remains unknown.
- **Cross-solver comparison.** In the [XFOIL 6.99 study](docs/xfoil.md)
  at −4°, 0° and +4°, the largest 160-panel pressure and circulation lift
  differences were about 0.00418 and 0.00207. Local pressures remained
  sensitive to XFOIL resolution. Polar output precision limits comparisons
  of small coefficients.
- **Wind tunnel.** For the selected [NASA TM-4074 measurements](docs/experiment.md)
  of free-transition NACA 0012 at Mach 0.15 and Re = 5.97 million, the
  320-panel lift slope between −4.05° and +4.18° exceeded the measured
  endpoint slope by 12.79%. Viscosity, tunnel conditions and uncertainty
  about the model's trailing edge limit this comparison.

## Studies and checks

Use the full source tree. For plotting without Streamlit, install
`python -m pip install ".[plot]"`. The following commands generate new
outputs under the ignored `build/` directory. For repeatable reductions,
set `$env:OPENBLAS_NUM_THREADS = "1"` in PowerShell or
`export OPENBLAS_NUM_THREADS=1` in a Unix shell before launching Python.

| Command | Generated output |
| --- | --- |
| `python examples/geometry.py` | `build/b1-geometry/` · coordinates and panels |
| `python examples/benchmarks.py` | `build/b2-benchmarks/` · loads and surface fields |
| `python -m verification.study` | `build/b3-verification/` · analytical comparison |
| `python -m examples.studies` | `build/b4-studies/` · NACA studies and tunnel comparison |

The geometry example writes `naca0012` and `naca2412` CSV and PNG pairs.
The CSV columns are `endpoint_index,x_m,y_m` for endpoints 0–80 at 1 m
chord. For the load and surface schemas, see [B2 exports](docs/verification.md#exports)
and the [analysis guide](docs/analysis.md#reproduction-and-file-formats).

Running the separate [matched XFOIL procedure](docs/xfoil.md#reproduce)
requires the specified external executable. Ordinary checks use no XFOIL process.

For development, install the application and test extras together from
the root. The editable install picks up local numerical source changes.

```sh
python -m pip install -e ".[dashboard,dev]"
python -m pytest -W error -q
python -m ruff check .
python -m ruff format --check .
python -m pip check
```

## Local release checks

In the Windows compatibility runs, all 123 tests including dashboard
tests passed with CPython 3.11.9 in a clean installation and 3.15.2 in
the development environment.
Both used Streamlit 1.67.0 and Matplotlib 3.11.2. NumPy resolved to 2.4.6
and 2.5.5 respectively from the available local wheels. Earlier 3.14.10
coverage was numerical only. The [CI workflow](.github/workflows/ci.yml)
defines six Windows and Ubuntu jobs for 3.11, 3.14 and 3.15. Hosted
results are pending.

See the [proposed v0.1.0 changes](CHANGELOG.md) and
[dependency review](docs/advisories.md).
AeroLab is distributed under the [BSD 3-Clause License](LICENSE).
See [the data guide](docs/data/README.md) for the sources of the comparison records.
