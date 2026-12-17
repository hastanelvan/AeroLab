# NACA 0012 lift at low incidence

**AeroLab predicts a steeper lift response than the tunnel measured.** Across
−4.05° to +4.18°, the 320-panel pressure lift slope was 0.12060211 per
degree in AeroLab and 0.10692588 per degree in the experiment. The
computed secant exceeded the measured secant by **12.79%**. Each secant
divides the difference between the two endpoint lift coefficients by
8.23°. The percentage describes only these slopes over this interval
for the selected free-transition NACA 0012 run.

## What can be compared

Charles L. Ladson's [NASA TM-4074 (1988)](https://ntrs.nasa.gov/citations/19880019495)
reports tests of a nominal NACA 0012 in the Langley Low-Turbulence Pressure
Tunnel. Both the experiment and AeroLab integrate surface pressure to obtain
section lift. Taking **all readings within ±5°** from one low-Mach run keeps
the comparison near zero lift and away from the high-incidence regime where
separation can dominate.

The selected run used **Mach 0.15**, chord Reynolds number **5.97 × 10⁶**
and **free transition**. The polished aluminum model had a 0.6010 m chord
and spanned the 0.9144 m tunnel width. The report describes a closed test
section, an unknown turbulence level during testing, and standard tunnel
boundary corrections already applied to the data. See the
[test description, pp. 1–3](https://ntrs.nasa.gov/api/citations/19880019495/downloads/19880019495.pdf#page=3).

AeroLab uses the [closed-edge section](geometry.md) with quartic coefficient
−0.1036. The reported designation alone does not establish the same
trailing-edge treatment on the physical model. The calculation uses the
reported chord and a reference speed of 1 m/s for normalization. The
incompressible, inviscid solver has no Mach, Reynolds number, boundary-layer
transition or tunnel-wall model.

## Direct comparison

The experimental columns come from [Table I, p. 6, third block](https://ntrs.nasa.gov/api/citations/19880019495/downloads/19880019495.pdf#page=8).
The calculations use the listed angles directly. All lift coefficients are
dimensionless. The signed difference is AeroLab minus tunnel.

| Incidence (°) | Tunnel lift | AeroLab lift, 320 panels | Difference |
| ---: | ---: | ---: | ---: |
| −4.05 | −0.4280 | −0.48845 | −0.06045 |
| −2.00 | −0.2150 | −0.24136 | −0.02636 |
| +0.05 | +0.0040 | +0.00604 | +0.00204 |
| +1.98 | +0.2080 | +0.23895 | +0.03095 |
| +4.18 | +0.4520 | +0.50410 | +0.05210 |

Increasing the cosine-spaced mesh from 320 to 640 panels changed lift by
less than 0.00011 at every angle. The outer-point differences are much larger
than that mesh change. The data support a comparison of lift sign and scale,
but cannot isolate the causes of the discrepancy or set a numerical accuracy
tolerance. The experiment measured drag by wake survey. AeroLab's signed
pressure-drag residual has no corresponding physical drag prediction.

Run `python -m examples.studies` from the checkout with the plotting extra
to write both meshes and the signed and absolute differences to
`build/b4-studies/tunnel.csv`. Alternatively, use the numerical package alone.

```python
from aerolab import NACA4, solve

section = NACA4("0012", chord=0.6010)
angles = [-4.05, -2.00, 0.05, 1.98, 4.18]
for n in (320, 640):
    lift = [solve(section, alpha_deg=a, speed=1.0, n_panels=n).cl for a in angles]
    slope = (lift[-1] - lift[0]) / (angles[-1] - angles[0])
    print(n, lift, slope)
```
