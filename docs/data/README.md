# Numerical evidence

These tables ship in the full source ZIP and repository. They are a selection
of the original B3 and B4 results. They can be inspected without running the
solver, installing XFOIL or downloading experiment reports. The commands
below write new files under ignored `build/` directories and leave these
snapshots intact.

Use comma-separated UTF-8 text, a dot decimal separator and text fields for
four-digit designations. Coordinates are in metres, speeds in m/s and
angles in degrees unless marked `_rad`. Coefficients are dimensionless.
Relative differences are fractions. The DAT files use whitespace separators.
All tables here use LF line endings. Trailing whitespace and outer blank
lines were removed without changing the data tokens.

## Analytical reference and mesh sensitivity

[Case definitions and exact lift](analytical/reference.csv) give the two
circle centers, frame transforms and moment references. Check the pressure
integration in [quadrature.csv](analytical/quadrature.csv) and the 40–640
panel errors in [errors.csv](analytical/errors.csv). The ten rows include
full-surface pressure RMS and maxima, both lift estimators and absolute
moment error. The [diagnostics](analytical/diagnostics.csv) also contain
15 NACA runs for mesh sensitivity. See the [derivation and column definitions](../lifting-reference.md).

The Joukowski errors apply only to the specified +4° cases. Peak pressure
near the cusp remains unreliable and the small symmetric moment has the
wrong sign at every tested resolution. Mesh changes and agreement between
lift estimates do not bound absolute NACA error.

## Wind tunnel

[tunnel.csv](nasa/tunnel.csv) pairs five NACA 0012 pressure lift measurements
with 320- and 640-panel calculations. Charles L. Ladson reported the data in
[NASA TM-4074, Table I, p. 6, third block](https://ntrs.nasa.gov/api/citations/19880019495/downloads/19880019495.pdf#page=8).
The free-transition run used Mach 0.15, chord Reynolds number 5.97 million
and chord 0.6010 m. The recorded solver speed is a normalization.
The 12.79% excess is the difference in endpoint slopes relative to the
measured slope over −4.05° to +4.18°. See the [experimental conditions,
edge uncertainty and signed differences](../experiment.md).

## XFOIL 6.99

Each coordinate file is the AeroLab input in upper trailing edge → nose →
lower trailing edge order. Both copies of the closed edge are present.
The polar files contain the native XFOIL output, including its other
columns for context. Only CL and CM are used for the load comparison.

| Section | Panels | x, y | Native polar |
| --- | ---: | --- | --- |
| 0012 | 80 | [Nodes](xfoil/naca0012-80.dat) | [Loads](xfoil/naca0012-80-polar.dat) |
| 0012 | 160 | [Nodes](xfoil/naca0012-160.dat) | [Loads](xfoil/naca0012-160-polar.dat) |
| 2412 | 80 | [Nodes](xfoil/naca2412-80.dat) | [Loads](xfoil/naca2412-80-polar.dat) |
| 2412 | 160 | [Nodes](xfoil/naca2412-160.dat) | [Loads](xfoil/naca2412-160-polar.dat) |

- [comparison.csv](xfoil/comparison.csv) gives 12 matched cases with
  separate differences from the native pressure lift and moment.
- [pressure.csv](xfoil/pressure.csv) retains both nodal pressures per segment,
  their interpolated midpoint value and AeroLab midpoint Cp. The 1,440 rows
  preserve side, length and contour index for checking the weighted RMS.
- [resolution.csv](xfoil/resolution.csv) compares both XFOIL grids at
  common nodes. Local pressure and small load differences are sensitive
  to discretization and printed precision.

See [matched coordinates, signs, schemas and executable provenance](../xfoil.md)
for [XFOIL by Mark Drela and Harold Youngren](https://web.mit.edu/drela/Public/web/xfoil/) and the
tested archive and executable SHA-256 values. These are numerical records
from the two solvers. No external source code, executable or manual is included.

## Reproduction

With the [plotting extra installed](../../README.md#studies-and-checks),
run `python -m verification.study` for B3 and `python -m examples.studies`
for B4. The separate [XFOIL procedure](../xfoil.md#reproduce) needs that
specific external tool only for new matched runs.

The original Windows studies used CPython 3.15.2, NumPy 2.5.5 and Matplotlib
3.11.2. Set `OPENBLAS_NUM_THREADS=1` before Python starts. During B4 a
single-thread replay matched all 16 archived B1–B3 CSV and PNG files byte
for byte. A default-thread run differed in four CSVs, with changes up to
1.54×10⁻¹⁴ in Cp, 6.67×10⁻¹⁶ in lift and 1.21×10⁻⁹ in condition number.
Compare numerical values at their relevant precision across environments.
Rendering, BLAS and dependency versions can change file bytes.
