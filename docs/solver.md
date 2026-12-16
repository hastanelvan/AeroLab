# Hess–Smith airfoil solution

`solve(section, *, alpha_deg, speed=1.0, n_panels=80)` takes a B1 `NACA4`
section and returns a `Solution`. The model assumes one simple airfoil in
an unbounded uniform stream, with steady, two-dimensional, incompressible,
inviscid flow. It has no boundary layer, wake model or separation criterion.

## Geometry and signs

- The [B1 contract](geometry.md) puts the leading edge at the origin and
  the closed trailing edge at $(c,0)$ in metres. Positive $y$ points up.
  The thickness quartic uses $-0.1036$. The counterclockwise contour goes
  from upper trailing edge to nose to lower trailing edge. The unit tangent
  $t$ follows the contour and the outward normal is $n=(t_y,-t_x)$.
- Use an even total $N\ge4$. Panels 0 and $N-1$ must meet at the trailing
  edge with opposing chordwise directions. An arbitrary polygon does not
  supply this information. The solver accepts only B1 sections and assumes
  a simple boundary. It does not check general shapes for self-intersections.
- Convert finite `alpha_deg` once to radians $\alpha$. For finite speed
  $U>0$ in m/s, the stream is $Ue_D$ with $e_D=(\cos\alpha,\sin\alpha)$.
  Lift points along $e_L=(-\sin\alpha,\cos\alpha)$.
- Positive sources push outward. Positive vortex strength and circulation
  are counterclockwise (CCW). Positive aerodynamic pitching moment is
  nose-up, clockwise in this drawing, about $(c/4,0)$.

## From point kernels to panel velocities

Let $r$ point from singularity to field point. A unit source gives
$r/(2\pi |r|^2)$. A positive vortex gives $Jr/(2\pi |r|^2)$ where
$J(x,y)=(-y,x)$. Thus a vortex panel rotates the integrated source velocity
by 90° CCW.

For emitting panel $A\to B$ of length $L$, write
$a=(P-A)/L$, $b=(P-B)/L$, $x=a\cdot t$, $y=a\cdot n$ and
$r_0=|a|$, $r_1=|b|$. Integrating the source kernel with fractional
distance $s$ along the panel gives

$$
2\pi v_S=\int_0^1\frac{(x-s)t+yn}{(x-s)^2+y^2}\,ds
=t\log(r_0/r_1)+n\,\operatorname{atan2}(y,a\cdot b).
$$

The first integral is a difference of half-logarithms. The second is
the signed subtended angle, positive on the right side of the emitter.
The two-argument angle retains the quadrant for projections between the
endpoints. To preserve small far-field terms, evaluate the logarithm as
$\operatorname{asinh}(((a+b)\cdot t)/(2r_0r_1))$ using
$a-b=t$ and $\sinh(\log z)=(z-1/z)/2$.

At the panel's own midpoint $x=1/2$, the logarithm vanishes and the
angle tends to $+\pi$ as $y\to0^+$ from outside. Hence the source
limit is $n/2$. Since $Jn=t$ and $Jt=-n$, the vortex limit is $t/2$.
The interior jumps have the opposite signs and a principal value would
omit the jumps. Only distinct panel pairs enter the ordinary kernel.

## Linear system

Let $S_n,S_t$ be source velocity projections on **receiving** panel
normals and tangents. The corresponding vortex matrices are $-S_t,S_n$.
The sources vary by panel. One uniform vortex sheet covers the whole foil.
Divide velocities and strengths by $U$ and form

$$
q=(\sigma_0/U,\ldots,\sigma_{N-1}/U,\gamma/U)^T,\qquad
B_n=[S_n\ \ -S_t\mathbf1],\qquad B_t=[S_t\ \ S_n\mathbf1].
$$

The last columns sum over all emitters. Panel lengths are already in the
integrals. Define $f_{n,i}=n_i\cdot e_D$ and $f_{t,i}=t_i\cdot e_D$.
The first $N$ equations enforce $B_nq=-f_n$. The last row enforces
equal outgoing speeds in opposite contour directions,

$$
(B_t[0,:]+B_t[N-1,:])q=-(f_{t,0}+f_{t,N-1}).
$$

This is $V_{t,0}+V_{t,N-1}=0$. Matching pressures alone would also
allow velocities with the wrong relative sign. Stack the rows to form
$Aq=b$. The dense, generally nonsymmetric system uses `numpy.linalg.solve`.
Singular solves raise `LinAlgError` and nonfinite solutions raise
`FloatingPointError`. There is no least-squares fallback.

## Results and diagnostics

`section`, `alpha_deg`, `speed` and `panels` retain the inputs and B1 geometry.
`panels.midpoints` are the control points. Array order follows the contour.
`sigma` and `gamma` are dimensional strengths per unit length in m/s.
`circulation` is $\Gamma=\gamma\sum_j L_j$ in m²/s and
`cl_circulation` is $-2\Gamma/(Uc)$. The code evaluates the latter with
normalized strengths and lengths.

`vt_over_u` is $w=f_t+B_tq$. Bernoulli gives `cp` $=1-w^2$.
Each panel contributes $dC_F=-C_p nL/c$ to the pressure force divided by
dynamic pressure times chord, per unit span. Project the sum on $e_L$ for
`cl` and on $e_D$ for `cd_pressure`. The latter is a signed numerical drag
residual and cannot be used for profile drag or lift-to-drag ratio.
With $h=P/c-(1/4,0)$ at each midpoint, `cm_c4` is
$\sum(h_y\,dC_{F,x}-h_x\,dC_{F,y})$, normalized by dynamic pressure times
chord squared.

| `diagnostics` field | Dimensionless meaning |
| --- | --- |
| `backward_error` | $\lVert Aq-b\rVert_\infty / (\lVert A\rVert_\infty \lVert q\rVert_\infty + \lVert b\rVert_\infty)$ |
| `max_normal_over_u` | $\max_i \lvert(f_n+B_nq)_i\rvert$ |
| `kutta_over_u` | Signed $w_0+w_{N-1}$ |
| `condition_2` | Largest / smallest singular value of the assembled scaled $A$, including the summed Kutta row, without further equilibration |
| `source_flux` | Signed $\sum_j \sigma_j L_j/(Uc)$ |
| `lift_gap` | $\lvert C_l-C_{l,\Gamma}\rvert$ |

Small boundary and algebraic residuals show that the discrete equations
were satisfied. The [refinement results](verification.md) show finite
flux, lift and pressure integration errors even when those residuals are tiny.

## References consulted

- Oregon State, [Intermediate Fluid Mechanics, chapter 5](https://open.oregonstate.education/intermediate-fluid-mechanics/open/download?type=pdf#page=57),
  for uniform flow and source/sink definitions. The textbook PDF was
  accessible when the chapter webpage was unavailable.
- İTÜ, [Panel Method of Hess and Smith](https://web.itu.edu.tr/~atares/courses/CA/4.2_HessSmith.html),
  for the shared sheet and system structure. Its circulation convention is
  clockwise-positive. The projections and Kutta signs above follow directly
  from the point kernels and B1 geometry.
- MIT, [Fluids Lecture 16](https://web.mit.edu/course/16/16.unified/www/FALL/fluids/Lectures/f16.pdf),
  pp. 2–4, for the cylinder velocity, pressure integration and lift relation.
  Its clockwise-positive circulation equals $-\Gamma$ here.
- Stanford, [SUAVE panel method documentation](https://suave.stanford.edu/doxygen/group__Methods-Aerodynamics-Airfoil__Panel__Method.html),
  for the distinction between pressure loads and boundary-layer calculations.
  The [MIT XFOIL primer](https://web.mit.edu/drela/Public/web/xfoil/xfoil_doc.txt)
  describes a different linear-vorticity streamfunction formulation. Neither
  package supplied code or reference outputs for these checks.
