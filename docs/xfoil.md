# Matched NACA comparison with XFOIL 6.99

AeroLab and XFOIL solved the same two closed profiles at −4°, 0° and +4°.
These incidences check reversal, the symmetric zero-lift case and the
cambered baseline. Across the six 160-panel cases, the largest absolute
differences were 0.00418 in pressure lift, 0.00207 in circulation lift and
0.00140 in quarter-chord moment, all for 2412 at +4° (rounded).
Both codes have discretization error. No exact NACA error bound follows.

## Reference sensitivity

From 80 to 160 panels, XFOIL lift changed by up to 0.0004 and moment
by up to 0.0002. These changes are comparable to some of the smaller
differences below. For 0012 at 0° XFOIL printed +0.0001 and −0.0001.
Reintegrating its nodal pressures gives about +0.000064 and −0.000072.
This small asymmetry changes sign with resolution. Printing precision
alone does not explain it. AeroLab's corresponding lift is at roundoff.

At **shared nodes**, XFOIL pressure changed by as much as 0.08454
near the 2412 lower nose at −4°. At the trailing edge the changes ranged
from 0.05844 to 0.06086. The comparison is informative for the scale and
signs of the loads. Treat individual pressure peaks with more caution.

## Matched results

The XFOIL columns give native pressure-integrated coefficients. P and Γ
denote AeroLab pressure and circulation lift. All Δ columns are absolute
differences from the corresponding XFOIL value. The last two columns are
full-side, length-weighted pressure RMS differences. No panels were removed.

| NACA | α (°) | Panels | XF Cl | ΔCl P | ΔCl Γ | XF Cm | ΔCm | Cp upper | Cp lower |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0012 | −4 | 80 | −0.4823 | 0.00054 | 0.00368 | +0.0056 | 0.00063 | 0.01088 | 0.00612 |
| 0012 | 0 | 80 | +0.0001 | 0.00010 | 0.00010 | 0.0000 | 0.00000 | 0.00755 | 0.00753 |
| 0012 | +4 | 80 | +0.4824 | 0.00064 | 0.00358 | −0.0056 | 0.00063 | 0.00615 | 0.01089 |
| 0012 | −4 | 160 | −0.4826 | 0.00039 | 0.00181 | +0.0055 | 0.00031 | 0.00280 | 0.00225 |
| 0012 | 0 | 160 | −0.0001 | 0.00010 | 0.00010 | 0.0000 | 0.00000 | 0.00212 | 0.00216 |
| 0012 | +4 | 160 | +0.4825 | 0.00029 | 0.00191 | −0.0054 | 0.00021 | 0.00217 | 0.00279 |
| 2412 | −4 | 80 | −0.2235 | 0.00781 | 0.00406 | −0.0499 | 0.00181 | 0.01217 | 0.00590 |
| 2412 | 0 | 80 | +0.2595 | 0.00869 | 0.00047 | −0.0555 | 0.00241 | 0.01007 | 0.00738 |
| 2412 | +4 | 80 | +0.7412 | 0.00916 | 0.00315 | −0.0614 | 0.00309 | 0.01003 | 0.01092 |
| 2412 | −4 | 160 | −0.2239 | 0.00336 | 0.00155 | −0.0499 | 0.00079 | 0.00344 | 0.00253 |
| 2412 | 0 | 160 | +0.2593 | 0.00383 | 0.00029 | −0.0554 | 0.00107 | 0.00338 | 0.00244 |
| 2412 | +4 | 160 | +0.7413 | 0.00418 | 0.00207 | −0.0612 | 0.00140 | 0.00400 | 0.00302 |

For example, 2412 at +4° and 160 panels gave AeroLab Cl = 0.737116,
ClΓ = 0.743375 and Cm = −0.059799. Relative differences from XFOIL
were 0.56%, 0.28% and 2.29%. XFOIL reports four decimal places.
The CSV omits relative differences for reference magnitudes below
0.01, where the half-step of 0.00005 exceeds 0.5% of the denominator.

## Geometry, signs and extraction

- Both codes used AeroLab's [cosine-spaced geometry](geometry.md) with
  the −0.1036 thickness term, upper trailing edge first, leading edge at
  index N/2, then lower surface to the repeated trailing edge. Each side
  has N/2 panels. XFOIL used `LOAD` and `PCOP` with 81 or 161 nodes
  (80 or 160 segments). No NACA generation, normalization or repaneling
  was requested. The 2412 spline nose gave XFOIL apparent chords 1.00007
  and 1.00008. Coordinates stayed in the original nominal 1 m chord frame.
- `PSAV` and each `CPWR` file agreed with the input order and coordinates
  to within 5.05×10⁻⁷ and 4.99×10⁻⁶ chord respectively. The checks allow
  half the last printed decimal plus one float32 spacing at unity. Every
  second fine node coincides with a coarse node. The common-node check
  compares nodal pressure directly, including the nose and trailing edge.
- The XFOIL console showed inviscid `.OPERi` and `.OPERia`. The polar
  reported Mach 0.000 and Re 0.000. Positive `ALFA` matches freestream
  direction (cos α, sin α), with lift along (−sin α, cos α). AeroLab
  uses counterclockwise-positive circulation and ClΓ = −2Γ/(Uc).
  The speed normalization was 1 m/s. Positive moment is nose-up
  (clockwise) about (0.25, 0). The [MIT primer](https://web.mit.edu/drela/Public/web/xfoil/xfoil_doc.txt)
  describes XFOIL's linear-vorticity method, unit reference chord and
  pressure integration.
- For each segment, linearly interpolate XFOIL's endpoint Cp values
  to the midpoint by averaging them. Subtract this mean from AeroLab
  midpoint Cp in contour order. The side RMS is the square root of
  the length-weighted mean squared difference. This includes interpolation
  effects. The largest pointwise difference dropped from 0.10357 near
  the nose to 0.02804 near the trailing edge.
- As an extraction check, integrate linear nodal pressure along each
  straight segment. With step **d**, midpoint arm **r** from the quarter
  chord and endpoint pressures p₀ and p₁, lift contributes
  mean(p) **d** · (cos α, sin α). Moment contributes
  −mean(p) **r** · **d** − (p₁ − p₀) |**d**|² / 12.
  The maximum absolute deviations from native lift and moment were
  4.56×10⁻⁵ and 4.73×10⁻⁵. The check allows 7×10⁻⁵ for polar rounding,
  five-decimal Cp integrated over about two chord lengths and arithmetic
  roundoff. The comparison uses the native polar values.

## Reproduce

The owner supplied [XFOIL6.99.zip](https://web.mit.edu/drela/Public/web/xfoil/XFOIL6.99.zip)
from the [MIT distribution](https://web.mit.edu/drela/Public/web/xfoil/).
The archive's recorded download URL and 3,813,300-byte size matched the
distribution. The program banner reported **XFOIL Version 6.99**.
These local SHA-256 values identify the tested files. They do not
independently authenticate the publisher.

| File | SHA-256 |
| --- | --- |
| XFOIL6.99.zip | `e13e8fe5cc38d8ac2626e9d3b17643bdcfaa63791619f042afdaa7cd103bcb08` |
| xfoil.exe | `c17342f84ae260c2b11a74cd0e2fb8189a5f8954c6bb7a8467a0f27055c7faea` |

The [distributed nodes, polar files and comparison tables](data/README.md#xfoil-699)
are readable without XFOIL. To run a fresh comparison, use the four coordinate
files in `build/b4-studies/` generated by `python -m examples.studies`
with the plotting extra.
With the reviewed executable extracted locally under the ignored build
directory, run from the checkout root in PowerShell.

```powershell
$env:OPENBLAS_NUM_THREADS = "1"
.\.venv\Scripts\python.exe -m verification.xfoil .\build\b4-xfoil\bin\xfoil.exe
```

The optional runner checks the executable digest and uses a fresh
`build/b4-xfoil/matched-*/` directory with a 15-second timeout per process.
Each mesh folder retains `foil.dat`, `input.txt`, `console.txt`, `nodes.dat`,
`polar.dat` and three `cp*.dat` files. No executable is distributed or
needed for ordinary AeroLab use.

- `comparison.csv` has 12 rows keyed by NACA string, degrees and total panels.
  It records the two XFOIL coefficients, coordinate maxima, signed load
  closure (reintegrated minus native), AeroLab coefficients, absolute
  differences, relative fractions and per-side Cp RMS and maxima.
- `pressure.csv` has 1,440 panel rows with the same keys, zero-based index,
  surface, midpoint and length in metres, AeroLab Cp, both XFOIL endpoint
  values, midpoint mean and signed AeroLab-minus-XFOIL difference.
- `resolution.csv` gives six XFOIL fine-minus-coarse lift and moment changes
  and maximum absolute Cp changes on common nodes of each surface.
