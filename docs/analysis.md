# Engineering analysis and local dashboard

## Run a study

Install the [dashboard extra](../README.md#run-the-dashboard) and start
`python -m streamlit run streamlit_app.py --server.address 127.0.0.1`
from the repository root. Open
http://127.0.0.1:8501. Each view uses the last submitted inputs. Apply
form edits with **Run analysis** before changing view. **Reset** restores
NACA 2412 at +4°, 320 panels, 1 m chord and 1 m/s, with 0012 as the
comparison section. If a solve fails, the affected study stops without
producing partial results or downloads.

| View | What to inspect |
| --- | --- |
| Single airfoil | Dimensionless loads, equal-scale profile, inverted pressure axis, signed tangential velocity, optional computed exterior flow |
| Angle sweep | Lift estimates, moment, lift gap and signed drag residual at evenly spaced angles including both endpoints |
| Compare airfoils | Two different sections at identical incidence, speed, chord and panel count with upper and lower surfaces identified separately |
| Mesh refinement | The same flow at 40, 80, 160, 320 and 640 panels, irrespective of the single-case setting |
| Theory & verification | Equations, independent analytical errors, mesh sensitivity and experimental context |

The default 320-panel mesh is a starting point for NACA 0012 at +4° and
2412 at 0° and +4°. Moving to 640 changed pressure lift by up to 0.00112
in those [B3 cases](lifting-reference.md#separate-naca-mesh-sensitivity).
Check your own refinement, especially near thin noses. Neither mesh
agreement nor the lift gap establishes absolute accuracy. The +4° Joukowski
study measured 2.60–2.65% pressure lift error and 1.06–1.07% circulation
lift error at 640 panels. Its cusp pressure errors grew locally and the
small symmetric quarter-chord moment had the wrong sign throughout.
Those measurements do not establish NACA error limits.

### Settings and computation

`aerolab.analysis.Case(section, alpha_deg=4, speed=1, n_panels=320).run()`
returns the existing [Solution](solver.md#results-and-diagnostics).
`sweep(case, angles_deg)`, `compare(case, other_designation)` and
`refine(case, counts)` return tuples in input order. Each case calls
`aerolab.solve` once. A nine-angle 320-panel sweep took about 0.27 s on
the development host with one OpenBLAS thread. The app batches form edits
and keeps no cross-session results cache. Only rendering uses Matplotlib.

The study layer limits chord to 0.01–100 m, speed to 0.1–100 m/s,
incidence to ±15° and even panel counts to 40–640. The dashboard offers
the five refinement sizes. Supply 2–25 strictly increasing angles, or
2–8 increasing grids. Use four ASCII digits with positive thickness up to
30%, camber up to 6% and camber position at 20–80% for cambered sections.
These conservative input limits avoid extreme normal offsets and bound
work. They do not establish a physical range of validity. The underlying
NACA and single-solve APIs retain their original limits.

An incidence sweep explores a steady 2D inviscid mathematical model.
Changing speed rescales dimensional quantities without introducing
compressibility or Reynolds-number effects. The model cannot estimate
physical profile drag, efficiency, separation, stall or maximum section lift.

### Reading the numbers

The [closed-edge geometry](geometry.md) uses −0.1036. The chord runs
from (0, 0) to (c, 0), with y up. The contour runs from the upper
trailing edge to the nose then back along the lower side. Signed Vt follows
the local contour tangent. Positive incidence gives an upward component of
freestream velocity, lift acts to the left of the freestream direction and
positive moment about (c/4, 0) is clockwise, nose-up.

For 2412 at +4°, 320 panels, 1 m and 1 m/s, the pressure and circulation
lift coefficients were 0.739476 and 0.742632. The moment was −0.060520.
The absolute lift gap was 0.003155 and the signed pressure-drag residual
was −0.000109. These last two values describe numerical consistency.
The 2-norm condition number was 170.84. A backward error of 5.35×10⁻¹⁶
indicates close satisfaction of the discretized equations.

## Computed flow

`aerolab.field.velocity_grid(result)` returns 1D x/c and y/c and two masked
arrays of velocity components divided by U, indexed by row y then column x.
On 121 × 61 points covering [−0.4, 1.4] × [−0.45, 0.45], the calculation adds
the freestream, each solved source times its unit integral and each vortex
contribution obtained by rotating that integral 90° counterclockwise and
multiplying by the shared sheet strength. The implementation evaluates one
grid row at a time. The panel count is capped at 640.

Before evaluation, ray crossings identify interior points. Projections onto
finite segments, including their endpoints, exclude all samples within one
grid diagonal (about 0.02121 chord) of the contour. The plot leaves cells
touching masked points blank. Matplotlib integrates forward from 26 inlet
seeds using the sampled velocities. Gaps between lines do not imply stagnant
flow. Speed colors rescale per case. Use the exterior midpoint solution
for surface data.

For 2412 at +4°, 1.7 m, 7.5 m/s and 80 panels, independent 24- and
48-point Gauss–Legendre integration of point singularities checked ten
unmasked sites. The maximum difference from the higher-order reference
was 3.56×10⁻¹⁶ in velocity divided by U. Both calculations use the same
discrete strengths. This checks reconstruction at those sites and does
not measure physical flow accuracy.

The grid tests check sample exclusion. In a separate inspection of a
default 2412 render (+4°, 320 panels, 1 m and 1 m/s), none of the 5,503
straight segments of the streamline paths intersected any of the 320
body edges. This check covered that rendering only.

## Reproduction and file formats

Run `python -m examples.studies` from the root with the plotting or dashboard
extra. For reproducible BLAS reductions set `OPENBLAS_NUM_THREADS=1`
before starting Python. The example writes to ignored `build/b4-studies/`.
The dashboard supplies the same CSV formats as in-memory downloads.
Use UTF-8, comma delimiters and LF lines. Import `naca4` as text to preserve
leading zeros. All coefficients and residuals are dimensionless.

- `summary.csv` contains 54 AeroLab runs, two sections × three grids
  (80, 160, 320) × nine incidences from −8° to +8° in steps of 2°.
  `refinement.csv` contains five 2412 cases at +4°. Both use the
  `aerolab.exports.summary_csv` schema. Settings are
  `naca4,chord_m,speed_m_s,alpha_deg,n_panels,trailing_edge`.
  Loads and strengths are `cl_pressure,cl_circulation,cm_c4,gamma_m_s,circulation_m2_s`.
  Diagnostics are `cd_pressure_residual,backward_error,max_normal_over_u,kutta_over_u,condition_2,source_flux,lift_gap`.
  The Kutta sum and net flux retain their signs. The [solver notes](solver.md)
  define the residuals, scaling and force projection.
- `surface.csv` contains 10,080 rows from `surface_csv`. Each repeats the
  six settings then gives zero-based `panel`, `surface`, endpoint pairs
  `x_start_m,y_start_m,x_end_m,y_end_m`, `x_mid_m,y_mid_m,length_m`,
  source density `sigma_m_s`, signed `vt_over_u` and `cp`.
- `tunnel.csv` contains [five NASA readings](experiment.md) each paired
  with 320 and 640 panels. It records the first five settings and
  `cl_measured,cl_pressure,signed_difference,abs_difference`. Speed is
  the solver normalization. Differences use AeroLab minus measurement.
- The sweep, comparison, refinement and computed flow PNGs record exact
  inputs, surface closure and view in their JSON `Description` metadata.
  The four plain coordinate files contain only x and y in metres.

## External comparisons

The [matched XFOIL study](xfoil.md) compares the two inviscid codes on
identical nominal geometry and panel stations. The [NASA comparison](experiment.md)
uses a physical model with viscous effects and uncertain trailing-edge
geometry. Neither provides an exact inviscid NACA reference.

## Local operation

The [Streamlit settings](https://docs.streamlit.io/develop/api-reference/configuration/config.toml)
in the repository restrict the listener and accepted host to 127.0.0.1,
enable CORS and XSRF protections, disable usage telemetry and file watching,
and suppress detailed error traces in the browser. Restart after edits.
The app uses local assets and in-memory exports. It has no upload, shell,
external solver or online service integration. Use a trusted local machine.
