# B1 geometry and panel contract

## Coordinates and sampling

The origin is the nominal leading edge (LE). Positive $x$ points along the
chord toward the trailing edge (TE), and positive $y$ points up. The chord $c$
is a finite, positive length in metres. All coordinates use metres.

For a four-digit string `ABCD`, let $m=A/100$ be the maximum camber ratio,
$p=B/10$ its chordwise location and $t=(10C+D)/100$ the nominal thickness
ratio. B1 requires positive thickness and either `00` or two nonzero camber
digits. Thus `0012` is symmetric and `2412` has $m=0.02$, $p=0.4$, $t=0.12$.
These symbols for $m$ and $p$ are reversed relative to NASA TM-4741.

`NACA4.coordinates(N)` accepts an even integer $N \geq 4$ for the **whole**
contour. With $M=N/2$ panels on each surface, the mean-line stations are

$$
\xi_j = \frac{1-\cos(\pi j/M)}{2}, \qquad j=0,\ldots,M.
$$

Here $\xi=x/c$ is the station **before** the normal offset. Surface $x$
coordinates can differ from $c\xi$ and a cambered nose can extend slightly
forward of the origin. Use the LE index below instead of searching for minimum $x$.

## Mean line and surface construction

`mean_line(x_over_c)` returns height $y_c$ in metres and slope $s=dy_c/dx$.
For a symmetric section both are zero. Otherwise the two parabolas meet
at $(p,m)$ in chord units. With $d=p$ for $\xi\le p$ and $d=1-p$ aft of it,

$$
\frac{y_c}{c}=m\left[1-\left(\frac{\xi-p}{d}\right)^2\right],
\qquad s=\frac{2m(p-\xi)}{d^2}.
$$

The implementation evaluates the height as $cmu(2-u)$, where $u$ is
$\xi/p$ forward and $(1-\xi)/(1-p)$ aft. This keeps small end ordinates
accurate. Both `mean_line` and `half_thickness` take stations in $[0,1]$.

The half-thickness $h$ in metres is measured normal to the mean line.

$$
\frac{h}{c}=5t\left(0.2969\sqrt{\xi}-0.1260\xi-0.3516\xi^2
+0.2843\xi^3+a_4\xi^4\right).
$$

**B1 uses a closed TE.** The conventional $a_4=-0.1015$ leaves the
polynomial in parentheses equal to $0.0021$ at $\xi=1$. The full separation
normal to the mean line is then $0.021tc$, or $0.00252c$ for a 12% section.
Choosing $a_4=-(0.2969-0.1260-0.3516+0.2843)=-0.1036$ makes it zero.
This changes the half-thickness by $-0.0105tc\,\xi^4$ throughout the profile.
Match this convention in later comparisons, including the interior ordinates.

To avoid cancellation very close to the TE, the implementation factors
the closed polynomial using $\sqrt{\xi}-\xi=(1-\xi)\sqrt{\xi}/(1+\sqrt{\xi})$.

$$
\frac{h}{c}=5t(1-\xi)
\left(\frac{0.2969\sqrt{\xi}}{1+\sqrt{\xi}}+0.1709\xi-0.1807\xi^2+0.1036\xi^3\right).
$$

With $\theta=\arctan(s)$, take the plus sign for the upper surface and
the minus sign for the lower surface.

$$
(x,y)_{u,l}=(c\xi,y_c)\ \pm\ h(-\sin\theta,\cos\theta).
$$

## Panel indexing

Endpoints run counterclockwise (CCW). Index 0 is the upper TE $(c,0)$,
index $M$ is the single LE $(0,0)$, and index $N$ is the lower TE $(c,0)$.
Panels 0 through $M-1$ traverse the upper side and $M$ through $N-1$ the
lower side. Panel $i$ joins $P_i$ to $P_{i+1}$. The repeated final endpoint
closes panel $N-1$ and starts no further panel.

`build_panels(points)` returns a `PanelGeometry` with read-only float64 arrays.
Write $\Delta_i=P_{i+1}-P_i$ and $L_i=\|\Delta_i\|_2$.

| Array | Shape | Entry at index $i$ | Units |
| --- | --- | --- | --- |
| `endpoints` | `(N+1, 2)` | $P_i$ | m |
| `midpoints` | `(N, 2)` | $P_i+\Delta_i/2$ | m |
| `lengths` | `(N,)` | $L_i$ | m |
| `tangents` | `(N, 2)` | $T_i=\Delta_i/L_i$ | dimensionless |
| `normals` | `(N, 2)` | $(T_{i,y},-T_{i,x})$ | dimensionless |

The CCW interior lies to the left of each tangent, so the outward normal
is the right-hand normal. The builder also accepts simple CCW polygons with
at least three edges. It checks exact closure, finite coordinates, positive
lengths and positive signed area. It assumes a simple boundary and does
not test for self-intersections.

## Independent checkpoints

For $N=12$, stations $j=2,3,4$ are exactly $1/4,1/2,3/4$ by elementary
cosine values. For unit chord, the following rational reductions give
reference coordinates without using the production sampler or trigonometric
rotation. The 2412 mean-line segments expand to $\xi/10-\xi^2/8$ forward
and $1/50-(\xi-2/5)^2/18$ aft. Differentiate these and normalize $(-s,1)$.

| Section | Station | $y_c$ | Upper unit normal to the mean line | Closed $h$ |
| --- | --- | --- | --- | --- |
| 2412 | $1/4$ | $11/640$ | $(-3,80)/\sqrt{6409}$ | $23763/400000$ |
| 2412 | $3/4$ | $19/1440$ | $(7,180)/\sqrt{32449}$ | $8907\sqrt{3}/100000-196911/1600000$ |
| 0012 | $1/2$ | $0$ | $(0,1)$ | $8907\sqrt{2}/100000-29241/400000$ |

The last column uses the expanded quartic with exact decimal coefficients.
Adding and subtracting the tabulated normal times $h$ at $(\xi,y_c)$ using
52-digit decimal arithmetic gives the fixed values in `tests/test_naca.py`.
Upper and lower indices are $M-j$ and $M+j$. The coordinate tolerance of
$8\epsilon$ at unit chord covers decimal rounding and float64 sampling and
rotation, with $\epsilon\approx2.22\times10^{-16}$. The scaling test allows
direction errors proportional to $\epsilon c/L_{\min}$ because subtracting
nearby endpoints amplifies relative error. Edge equality is exact.

## Sources consulted

- Ladson, Brooks, Hill and Sproles, [NASA TM-4741, 1996](https://ntrs.nasa.gov/citations/19970008124).
  The [report on PDAS](https://www.pdas.com/refs/tm4741.pdf) gives the
  conventional thickness coefficients on p. 3, the two-digit mean line on
  p. 7 and normal offsets on p. 9. The closure adjustment above is a B1 choice.
- Jacobs, Ward and Pinkerton, [NACA Report 460, 1933](https://ntrs.nasa.gov/citations/19930091108).
  The [NASA reprint, document 4-6](https://www.nasa.gov/wp-content/uploads/2023/04/sp-4409-vol2.pdf#page=425)
  describes the four-digit code and parabolic mean line. The NASA catalog
  records were accessible, but the direct NTRS PDF downloads failed during
  review. The mirror and reprint supplied the report text.
- Ralph Carmichael, PDAS, [four-digit thickness](https://www.pdas.com/naca456thick4.html)
  and [two-digit camber](https://www.pdas.com/naca456mean2.html), for a
  cross-check of coefficient scaling, finite gap and parameter notation.
