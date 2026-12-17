# B3 · Lifting accuracy against Joukowski sections

## Panel guidance

These results apply to the two **cusped Joukowski sections at +4°** defined
below, in steady 2D incompressible potential flow. Use total panel counts.

| Use | N | Pressure lift error | Circulation lift error | Absolute moment error | Full Cp RMS |
| --- | ---: | ---: | ---: | ---: | ---: |
| Preliminary loads | 320 | <5% | <2% | <0.020 | <0.035 |
| Tighter integrated loads | 640 | <3% | <1.1% | <0.011 | <0.025 |

Use circulation lift for the smaller measured lift error in these cases.
At 80 panels pressure lift missed by 11.50–12.01%. **No tested count
resolved the sign of the small symmetric quarter-chord moment.** Maximum
local pressure error near the cusp grew even as weighted RMS fell. Avoid
using these meshes to infer accurate peak local loads there. No 1% lift
claim is supported for both sections. The separate NACA series below
measures mesh sensitivity only.

## Reproduction

Run from the project root with the [development and plotting extras](../README.md#install-and-check).

~~~powershell
.\.venv\Scripts\python.exe -m verification.study
.\.venv\Scripts\python.exe -m pytest -q -W error
~~~

The first command generates all study files under `build/b3-verification/`.
The [reference](../verification/joukowski.py) imports no AeroLab code.
The [comparison](../verification/compare.py) builds B1 panels and calls
the private `_solve_airfoil` also used by `solve`. Both paths use the same
influences, Kutta row, direct solve and pressure integration. The private
call specifies the chord and upper/lower trailing-edge indices in the
leading-edge frame. The public API still requires a `NACA4` and returns
it in `Solution.section`. Only the internal fixture omits that metadata.

## Geometry, frame and velocity

Both fixtures have physical chord $c=1$ m and speed $U=1$ m/s. In raw
mapping coordinates take $a=1$, $J(\zeta)=\zeta+1/\zeta$, circle center
$b$, $R=|1-b|$, $\theta_t=\arg(1-b)$ and
$\zeta=b+(1-b)e^{iq}$. The phase $q$ increases CCW from 0 to $2\pi$.
The rear critical point $+1$ maps to 2. The pole and the other critical
point $-1$ lie strictly inside the circle. Hence there is no nose cusp.

The only possible distinct preimages of a mapped point are $\zeta$ and
$1/\zeta$. For $F(w)=|w-b|^2-R^2$,
$F(\zeta)+|\zeta|^2 F(1/\zeta)=2\Re(b)|\zeta-1|^2<0$ away from the cusp.
Both preimages cannot lie on or outside the circle. This proves simplicity
of the smooth boundary. Tests also check nonadjacent segments for
intersections on every study polygon.

Define the nose as the farthest point from 2. Differentiate
$\log|J-2|=2\log|\zeta-1|-\log|\zeta|$ and bisect the zero of
$\cot(q/2)-\Re[i(\zeta-b)/\zeta]$ between $\pi/2$ and $3\pi/2$.
The cotangent term has derivative at most $-1/2$ and the other derivative
has magnitude at most $|b|R/(R-|b|)^2<0.14$ here. An independent check sets
$t=\tan((q-\pi)/2)$ and minimizes
$(1+t^2)|2b-1-it|^2$. For the cambered case the stationary equation is
$2t^3-0.36t^2+2.4544t-0.12=0$.

Let $D=2-J_{\rm LE}$, $C=|D|$, $\delta=\arg D$. Physical coordinates
are $z=(J-J_{\rm LE})/D$ and the raw incidence is $A=\alpha+\delta$.
The physical quarter chord maps back to $h=2-3D/4$.

| Case | b | R | Nose q (rad) | C | δ (°) | A (°) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Symmetric | −0.10 | 1.100000 | 3.141593 | 4.033333 | 0 | 4 |
| Cambered | −0.10 + 0.06i | 1.101635 | 3.239812 | 4.033432 | −0.051528 | 3.948472 |

The circle tangential speed is $-2U\sin(\theta-A)+\Gamma_0/(2\pi R)$
with $\theta=\theta_t+q$. Positive circulation is CCW. At $q=0$ the Kutta
condition cancels the zero of $J'$, fixing

$$
\Gamma_0=4\pi UR\sin(\theta_t-A),\qquad
\Gamma=\Gamma_0/C,\qquad C_l=-2\Gamma/(Uc).
$$

Divide the circle velocity by $|J'|=|\zeta-1||\zeta+1|/|\zeta|^2$.
Since $|\zeta-1|=2R\sin(q/2)$, the sine difference in the numerator
cancels that zero. The result includes both signed endpoint limits,

$$
w=V_t/U=\frac{-2\cos(\theta_t+q/2-A)|\zeta|^2}{R|\zeta+1|},
\qquad C_p=1-w^2 .
$$

Thus $w(0)=-\cos(\theta_t-A)/R$ and $w(2\pi)=-w(0)$.
The pressure is continuous across the cusp. The expressions follow
[Kerwin, sections 1.3.2–1.3.7](https://ocw.mit.edu/courses/2-23-hydrofoils-and-propellers-spring-2007/6f698ed019180565602e04d6a7a71856_kerwin_notes.pdf#page=23),
using $\zeta$ for the circle plane and $J$ for the raw foil plane.
The [MIT course outline, §§10.6–10.7](https://web.mit.edu/2.25/www/225_sect_10.html)
summarizes the zero-drag and circulation results used as checks.

## Reference uncertainty

Integrate smooth pressure by the periodic midpoint rule in $q$, using
$dz/dq=i(\zeta-b)J'/D$. The complex force increment is $dF=iC_p\,dz$
for unit chord. The real and imaginary parts of $e^{-i\alpha}\int dF$
give drag and lift. The clockwise moment is
$-\Im\int\overline{(z-1/4)}\,dF$. The reported reference moment uses
1,024 quadrature points, independently of panel count.

As a separate check let $P=e^{-iA}$ and $k=\Gamma_0/(2\pi U)$.
The raw complex velocity $(u-iv)/U$ is
$Q=[P-R^2\bar P/(\zeta-b)^2-ik/(\zeta-b)]/J'$.
Tangency makes $Q\,dJ$ real on the surface. The constant-pressure
moment integrates to zero, giving $C_m=C^{-2}\Re\oint(J-h)Q^2\,dJ$.
At infinity $Q=P-ik/J+(P-ikb-R^2\bar P)/J^2+\cdots$.
Taking the $1/J$ coefficient gives the independent check
$C_m=4\pi[\sin(2A)-k\Re((h-b)P)]/C^2$.

| Case | Γ (m²/s) | Analytical lift | Quadrature moment | Cusp Cp |
| --- | ---: | ---: | ---: | ---: |
| Symmetric | −0.239068828 | 0.478137656 | −0.001881373 | 0.177575 |
| Cambered | −0.422477738 | 0.844955476 | −0.088032108 | 0.188490 |

Maximum absolute discrepancies over the two cases are shown below.

| Quadrature points | Lift vs circulation | Drag vs zero | Moment vs residue |
| ---: | ---: | ---: | ---: |
| 64 | 7.15e−7 | 5.87e−7 | 1.69e−7 |
| 128 | 1.89e−12 | 1.34e−12 | 4.47e−13 |
| 256, 512, 1024 | <3e−16 | <3e−16 | <3e−16 |

Use $512\epsilon=1.14\times10^{-13}$ as a conservative numerical
uncertainty allowance for the integrated references. It covers roundoff
in the mapped velocities, pressure cancellation and summation, and exceeds
the observed fine-grid variation by over two orders of magnitude. The
study stops if any of the last three integrations fails this check.
Tests compare the signed speed against the uncancelled derivative away
from the endpoints and verify both cusp limits separately.

## Correspondence and results

Use $q_j=2\pi j/N$ without additional clustering. Match each straight
midpoint to the **smooth** station $q_{j+1/2}$ on the same parameter
interval. This includes the chord-versus-arc geometry error. No analytical
flow is evaluated at a polygon midpoint. No split at $N/2$ is assumed.
With $e_j=C_{p,j}-C_p(q_{j+1/2})$ and straight lengths $L_j$, report
$\sqrt{\sum L_j e_j^2/\sum L_j}$ and $\max|e_j|$ over **all** panels.
The supplementary maximum for smooth $x/c\le0.98$ keeps the nose and
excludes the same aft 2% at every count.

Lift columns give computed values and absolute relative errors in percent.
Moment errors are absolute because the symmetric reference is small.

| Case | N | Pressure lift (%) | Circulation lift (%) | Moment | Moment error | Cp RMS | Cp max | Max to 98% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Sym. | 40 | .39941 (16.47) | .45008 (5.87) | +.02732 | .02920 | .04620 | .12718 | .12718 |
| Sym. | 80 | .42317 (11.50) | .45734 (4.35) | +.02019 | .02207 | .03473 | .10356 | .10344 |
| Sym. | 160 | .44290 (7.37) | .46432 (2.89) | +.01304 | .01492 | .02513 | .11079 | .08614 |
| Sym. | 320 | .45679 (4.46) | .46958 (1.79) | +.00749 | .00937 | .01770 | .11562 | .06666 |
| Sym. | 640 | .46569 (2.60) | .47308 (1.06) | +.00373 | .00561 | .01230 | .11998 | .03953 |
| Cam. | 40 | .69502 (17.75) | .79122 (6.36) | −.03101 | .05702 | .08955 | .21744 | .19208 |
| Cam. | 80 | .74348 (12.01) | .80690 (4.50) | −.04634 | .04169 | .06665 | .24628 | .19772 |
| Cam. | 160 | .78081 (7.59) | .82008 (2.94) | −.06033 | .02770 | .04800 | .28013 | .18386 |
| Cam. | 320 | .80640 (4.56) | .82966 (1.81) | −.07082 | .01722 | .03377 | .31998 | .15764 |
| Cam. | 640 | .82257 (2.65) | .83593 (1.07) | −.07780 | .01023 | .02344 | .35847 | .08182 |

For a doubling, the observed rate is $\log_2(E_N/E_{2N})$. From 320
to 640, the rates for pressure lift, circulation lift, moment, Cp RMS
and Cp maximum were respectively 0.78, 0.76, 0.74, 0.53, −0.05
(symmetric) and 0.78, 0.76, 0.75, 0.53, −0.16 (cambered). No
asymptotic order is imposed. The regression bounds in the guidance table
round the worst observed errors outward and apply only to those rows.

### What limits the comparison

From 40 to 640 panels the 2-norm condition number rose from about 251
to 14,350. The shortest length fell from about 0.0073 to 0.000029 m.
The longest fell from 0.079–0.083 to 0.0049–0.0052 m. Backward error
stayed below 1.3e−16 and both normalized boundary residuals below
3.3e−14. Tests allow $8N\epsilon$ for dot products and require
$\kappa_2\epsilon<10^{-11}$ to keep the expected roundoff scale small
relative to the measured errors.

Near $q=0$, $J-2=-(1-b)^2 q^2[1+ibq+O(q^2)]$. The two branches separate
as $O(q^3)$ while the first panel length scales as $O(q^2)$. The
opposite panel's source normal influence at the first midpoint tends
toward the self value $1/2$. It rose from about 0.490 to 0.499375.
Opposing source strengths then have nearly cancelling normal effects.
The largest absolute source strength divided by speed grew from 7.1
to 118 (symmetric) and 12.4 to 208 (cambered). Kutta fixes a signed sum,
leaving the common speed magnitude sensitive to this local discretization.

At 640 panels the largest errors occurred at smooth $x/c=0.999415$ and
0.999820. Matching by intersecting each midpoint normal with its smooth
arc instead gave maxima 0.119996 and 0.358585. This small change cannot
explain the peaks. Their support near the cusp shrinks, so the weighted RMS
can improve without uniform pointwise convergence. Applying analytical
pressures on the 640 straight panels gave moment errors of just −1.21e−6
and −8.36e−7. Thus the computed pressure distribution dominates the
moment discrepancy. Neither the symmetric sign nor the local maxima are
resolved by this mesh series.

## Separate NACA mesh sensitivity

These are fresh runs with the B1 closed trailing edge (−0.1036), cosine
sampling, 1 m chord and 1 m/s speed. The lift gap is the absolute difference
between estimators. Neither estimator supplies a known truth here.

| Section and α | Lift gaps at N = 40, 80, 160, 320, 640 | Pressure lift 320 → 640 | Moment 320 → 640 |
| --- | --- | --- | --- |
| 0012 +4° | .007687, .004224, .002201, .001123, .000567 | .482432 → .482536 | −.005315 → −.005376 |
| 2412 0° | .016291, .008220, .004121, .002062, .001032 | .257630 → .258653 | −.054918 → −.055201 |
| 2412 +4° | .023651, .012306, .006259, .003155, .001584 | .739476 → .740595 | −.060520 → −.060869 |

For these NACA cases start with 320 and compare with 640 when a change
of about 0.001 in pressure lift matters. The largest 320–640 change was
0.00112. At 640 the signed pressure drag residuals in table order were
+4.20e−5, +2.76e−5 and −5.66e−5. They describe integration imbalance
in inviscid flow. The NACA closed edge has a finite wedge angle, so the
Joukowski cusp error bounds should not be transferred to it.

XFOIL was unavailable on this host. No code-to-code or experimental
comparison was run. The [MIT XFOIL primer](https://web.mit.edu/drela/Public/web/xfoil/xfoil_doc.txt)
describes a distinct linear-vorticity formulation. A future comparison
would need matching imported coordinates and a documented paneling policy.

## Files and schema

CSV headers use SI units where relevant. Coefficients, errors, rates and
diagnostics are dimensionless. All indices are zero-based.

- `reference.csv` gives `case`, raw map `a,center_x,center_y,radius`,
  `theta_te_rad,q_le_rad,raw_chord,chord_angle_rad`, raw `alpha_map_deg`,
  physical `alpha_deg,chord_m,speed_m_s,circulation_m2_s` and
  `cl_exact,cm_quadrature,cm_residue,reference_tol`.
- `quadrature.csv` gives `case,points,cl,cd,cm_c4` and signed
  `cl_error,cm_error` against the two analytical identities.
- `diagnostics.csv` covers all 25 solves. The key is `case,alpha_deg,n`.
  Columns `length_min_m,length_max_m` describe the mesh. Loads are
  `cl,cl_circulation,cm_c4,cd_pressure` followed by the six
  [B2 diagnostics](solver.md#results-and-diagnostics), including signed flux
  and Kutta residual.
- `errors.csv` retains those columns for the ten Joukowski solves and adds
  `cl_abs,cl_rel,cl_circulation_abs,cl_circulation_rel,cm_abs`. Relative errors
  are positive fractions. `cp_rms,cp_max,peak_panel,peak_x_c,cp_max_to_98`
  describe full and fixed-interior pressure errors. `projected_cp_max` uses
  the alternate normal match. `polygon_cm_error` is signed, with exact
  sampled pressure on the polygon. `te_gap_ratio` divides the distance
  between the first and last midpoints by their mean panel length.
  `te_cross_normal` is the lower TE source's normal influence at the upper
  TE midpoint. `max_abs_sigma_over_u` is the peak absolute source density
  divided by speed. Columns ending `_rate` store successive error rates,
  blank for the first grid.
- `surface.csv` gives `case,n,panel,q_rad`, polygon `x_mid_m,y_mid_m,length_m`,
  smooth `x_ref_m,y_ref_m`, signed `vt_ref_over_u,vt_over_u` and
  `cp_ref,cp,cp_error` for every panel. `pressure.png` compares pressure
  and signed errors with a logarithmic distance-to-cusp axis. `errors.png`
  plots lift, moment and pressure errors against resolution.
