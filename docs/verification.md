# Focused numerical verification

The [solver conventions](solver.md) apply throughout. The results below
are numerical checks of the implementation. No experimental or external
airfoil accuracy claim follows from them.

## Point kernels and pressure loads

`tests/test_influence.py` maps Gauss–Legendre nodes onto each emitting
segment. It integrates $(r_x,r_y)/(2\pi |r|^2)$ and $(-r_y,r_x)/(2\pi |r|^2)$
in Cartesian coordinates, independently of the logarithm, panel angle and
projection formulas. Self pairs are excluded. A concave L supplies receivers
on both sides. Translated, rotated and rescaled copies exercise the axes
and length factors.

| Maximum absolute component difference | Measured | Bound |
| --- | ---: | ---: |
| Off-panel quadrature, 48 vs 96 nodes | 2.61e-15 | 1.42e-14 |
| Both analytical kernels vs 96 nodes | 1.23e-15 or less | 1.42e-14 |
| 2412 surface velocity / U, 96 vs 128 nodes | 2.36e-14 | 5.68e-13 |
| 2412 reconstructed velocity / U vs signed tangent field | 1.90e-14 | 5.68e-13 |

The lifting check uses 80 panels, 4°, 1.7 m and 7.5 m/s. It adds the
exterior jumps separately and checks the entire velocity vector, including
no penetration and the signed trailing-edge sum. The bounds use $64\epsilon$
for a single integral and $32N\epsilon$ for the sum over closely spaced
panels, with float64 $\epsilon\approx2.22\times10^{-16}$. A separate
two-sided approach to a horizontal panel tests the limiting sign.

For a 2 m by 1 m rectangle with lower left corner at the origin and
reference chord 2 m, assign $C_p=1$ on the bottom and right and zero
elsewhere. The two forces are $(0,1)$ and $(-1/2,0)$. At stream direction
$(12,5)/13$, the expected lift and streamwise coefficients are $29/26$
and $-1/13$. Both forces act counterclockwise about $(0.5,0)$, giving
nose-up moment $-1/4-1/8=-3/8$. This fixture bypasses the flow solver.

## Nonlifting cylinder

Inscribe a polygon in a unit circle, with vertices at angles
$\phi_j=u_j+k\sin u_j$ and $u_j=2\pi j/N$. Repeat vertex 0 for closure.
Set $\gamma=0$ and solve only the source normal equations at 13°.
At each straight midpoint use its polar angle $\theta$ to sample the
**circle surface** solution. Uniform flow plus the impermeability doublet
doubles the tangential stream component, so $V_t/U=-2\sin(\theta-\alpha)$
and $C_p=1-4\sin^2(\theta-\alpha)$. Run `python -m pytest -qs -k cylinder`
to print maximum absolute pressure errors.

| N | Regular, k = 0 | Uneven, k = 0.25 |
| ---: | ---: | ---: |
| 40 | 2.66e-15 | 0.00675331 |
| 80 | 6.66e-15 | 0.00352043 |
| 160 | 1.11e-14 | 0.00179858 |

The regular midpoint result is special. At a receiver of polar angle
zero, source normal influences are even and tangential influences odd
in the emitting normal angle $\phi$. The exterior point-source flux
through the closed polygon is zero, so
$\sum_j(S_{n,j}\cos\phi_j+S_{t,j}\sin\phi_j)=0$ at this receiver.
Rotational symmetry therefore gives equal normal and tangential harmonic
amplitudes. Cancelling the normal freestream doubles the tangent component.
The regular-grid test allows $8N\epsilon$ for accumulation and checks
signed velocity as well as pressure. Uneven spacing breaks the symmetry.
The fine-grid check requires improvement over 40 panels and error below
0.0025 (0.25% of one pressure coefficient unit). This checks the source
path alone, without imposing any airfoil Kutta condition or convergence order.

## Lifting sections

For $c=1$ m, $U=1$ m/s and 80 panels the results are

| NACA | α (°) | Pressure lift | Circulation lift | Moment at c/4 | Signed pressure drag |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0012 | 0 | −1.51e-17 | 3.37e-17 | −2.08e-17 | 0.00043428 |
| 0012 | +4 | 0.48175740 | 0.48598108 | −0.00496728 | 0.00051377 |
| 0012 | −4 | −0.48175740 | −0.48598108 | 0.00496728 | 0.00051377 |
| 2412 | 0 | 0.25080571 | 0.25902530 | −0.05308857 | 0.00035726 |
| 2412 | +4 | 0.73204478 | 0.74435114 | −0.05831024 | −0.00031330 |

The symmetry and scaling tests use $4096\epsilon$ absolute tolerance on
surface fields. This allows for the measured condition number near 86,
endpoint subtraction and squaring the velocity. A change to 1.7 m and
7.5 m/s changed $C_p$ by at most $4.47\times10^{-14}$. Integrated symmetry
checks allow $128\epsilon$. The sign checks on 2412 are qualitative.
No thin-airfoil slope is imposed.

### Refinement at +4°

The residual columns give the normwise backward error, maximum normal speed
divided by $U$, and signed Kutta sum divided by $U$, respectively.

| NACA | N | Lift gap | Source flux | Signed drag | Backward | Normal | Kutta | κ₂ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0012 | 40 | .007687 | .004913 | .0014768 | 3.83e-17 | 2.22e-16 | 0 | 61.96 |
| 0012 | 80 | .004224 | .002422 | .0005138 | 6.58e-17 | 4.16e-16 | 2.22e-16 | 85.90 |
| 0012 | 160 | .002201 | .001202 | .0002040 | 1.72e-16 | 1.19e-15 | −1.11e-16 | 120.76 |
| 2412 | 40 | .023651 | .003224 | −.0002871 | 5.94e-17 | 3.33e-16 | −1.11e-16 | 62.04 |
| 2412 | 80 | .012306 | .001570 | −.0003133 | 9.20e-17 | 5.55e-16 | −2.22e-16 | 86.03 |
| 2412 | 160 | .006259 | .000776 | −.0001986 | 1.01e-16 | 6.29e-16 | 2.22e-16 | 120.95 |

The algebraic checks allow $8N\epsilon$ for dot products. The condition
check below 200 is a regression guard for these six systems only. Flux
and lift gap decrease while the pressure residual for 2412 is nonmonotone.
The streamwise projections $C_x\cos\alpha$ and $C_y\sin\alpha$ are
$(-.05046541,.05017830)$, $(-.05125225,.05093895)$ and
$(-.05149100,.05129237)$. Both terms settle, but their small difference
changes unevenly. An independent point-kernel quadrature solve with
scalar elimination of the Kutta equation reproduced the signed residual.
Finite panel integration leaves a small imbalance. No drag correction
or extra flux constraint is applied.

## Exports

Run `python examples/benchmarks.py` with the plotting extra installed.
All files go to `build/b2-benchmarks/`. Treat `naca` as a four-character
string to preserve leading zeros. Every case uses the closed $-0.1036$
quartic, 1 m chord and 1 m/s speed.

- `summary.csv` has the five 80-panel cases above. `refinement.csv` uses
  the same columns for both +4° cases at 40, 80 and 160 panels.
  Inputs are `naca,alpha_deg,chord_m,speed_m_s,n_panels`. Outputs are
  `gamma_m_s,circulation_m2_s,cl,cl_circulation,cm_c4,cd_pressure` and all
  six [diagnostics](solver.md#results-and-diagnostics) in their documented order.
- `surface.csv` joins to `summary.csv` by `naca,alpha_deg`. It gives zero-based
  `panel`, `side` (upper or lower), midpoint `x_m,y_m` and `length_m` in
  metres, `sigma_m_s` in m/s, and dimensionless `vt_over_u,cp`. Each group
  contains 80 rows in contour order.
- `naca0012_alpha4_cp.png` and `naca2412_alpha0_cp.png` show midpoint
  pressures against surface $x/c$, with more negative pressure at the top.
