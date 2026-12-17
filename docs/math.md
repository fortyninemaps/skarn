# Mathematical foundations of Skarn

Given two points on a spheroid, a numerical solver can find a geodesic
between them. That leaves two questions. Is the path shortest, and how
much could the reported distance change if we solved the equations
exactly? The first question needs a geometric argument about all possible
paths. The second needs a bound on the error in this particular solve.
Skarn uses both kinds of argument for distances, areas and intersections.

This chapter assumes calculus, vector algebra and some familiarity with
floating-point arithmetic. It develops the surface model and notation
first. The later sections cover the following questions.

- [How do rounding and truncation affect a decision?](#numerical-bounds)
- [How does a geodesic on a spheroid reduce to integrals on a sphere?](#geodesic-kernel)
- [Why is the inverse root shortest?](#why-the-inverse-root-is-shortest)
- [How accurate is a distance near a tie?](#distance-near-a-tie)
- [What bounds the errors on short arcs?](#short-arcs-for-point-queries)
- [How do edge contributions give a directed area?](#directed-area)
- [How can finite arcs, crossings and offsets be certified?](#predicates-and-constructed-geometries)

## Surface model and notation

Rotate an ellipse with equatorial radius `a > 0` and polar radius `b`
about its polar axis. The flattening `f = 1 − b/a` lies in
`[−0.02, 0.02]`. Positive flattening gives an oblate spheroid, negative
flattening a prolate spheroid, and zero a sphere. Write

```text
c = b/a = 1 − f        e² = 1 − c² = f(2 − f)        e′² = e²/c².
```

Both squared eccentricities are signed parameters. On a prolate body
they are negative. Unless a factor of `a` is shown, lengths and areas
are in units of `a` and `a²` respectively. The geodesic formulas use
`s` for physical distance and `ℓ = s/a` for normalised distance.
Angles in equations are in radians unless marked in degrees.
A subscript 1 or 2 refers to the start
or end of an oriented arc. The symbol `Δ` takes the end value minus the
start value, following the arc continuously for periodic quantities.

Longitude `λ` measures rotation eastwards about the axis. Geodetic
latitude `φ` is the elevation of the outward normal above the equatorial
plane. Reduced latitude `β` instead parametrises the meridian ellipse.
In Cartesian coordinates the position divided by `a` is

```text
p = (cos β cos λ, cos β sin λ, c sin β).
```

The normal is parallel to `(pₓ, pᵧ, p_z/c²)`. Comparing its vertical and
horizontal components gives `β = atan2(c sin φ, cos φ)`. The azimuth
`α` is the angle of the forward tangent clockwise from local north. At
a pole the supplied longitude fixes this frame.

### Metric and curvature

Differentiating `p` gives orthogonal coordinate vectors. Put
`z = sin β`, `w(z) = √(c² + e² z²)` and `W = 1 − e² sin²φ`. In terms
of physical arc length `s`, the same metric in the two latitudes is

```text
(ds/a)² = w(z)² dβ² + cos²β dλ² = M² dφ² + P² dλ²
M = c² / W^(3/2)        N = 1 / √W        P = N cos φ = cos β.
```

Here `M` and `N` are the meridional and prime vertical radii of
curvature divided by `a`. The parallel has radius `a P`. For example,
`dβ/dφ = c/W` and `w = c/√W` give `M` directly. Relative to the unit
normal, a change `dλ` at fixed `φ` subtends `cos φ dλ`, giving `N`.

Both principal radii in these units lie strictly between 0.96 and 1.05.
Indeed, the extrema of `M` are `c²` and `1/c`, and those of `N` are 1
and `1/c`. In particular the Gaussian curvature `1/(a² M N)` is positive.
These bounds will control endpoint errors, how early two geodesics can
meet again, and the error of approximating an arc by its tangent.

## Numerical bounds

### Decision procedure

The stored binary coordinates and parameters are the exact inputs to
the mathematical problem. An enclosure `[l,h]` must contain the result
for those inputs. A trial value can suggest where to search. Only a
bound on the whole enclosure, or an exact identity, settles a decision.

For example, a gap is within a tolerance `τ` if `h ≤ τ` and exceeds it
if `l > τ`. A straddling interval leaves the question open. For a
measurement returned as the binary64 number `v`, put

```text
r = max(|v − l|, |h − v|)
m = min {|x| : l ≤ x ≤ h}.
```

Then `r ≤ A + R m` suffices for absolute allowance `A` and relative
allowance `R`. Round the error upwards and the allowance downwards.
Use `m = 0` if the interval contains zero. This test includes the final
rounding. A stricter test, needed for some constructed coordinates,
requires both endpoints to round to the same number. Monotonicity of
rounding then determines the rounded value throughout the interval.

The default relative allowance for lengths and areas is `16 ε`, where
`ε = 2⁻⁵²` is the spacing above 1 in binary64. The default angular
allowance is `10⁻¹³` degrees. Unwrap an angle before comparing, so that a
rounded bearing of 0° can represent a value close to 360°. An explicit
absolute allowance replaces the default for that output. Neither kind
of allowance resolves an uncertain sign, branch or ordering.

Skarn uses outward rounding for interval operations. If uncertainty
prevents a decision, it can narrow a root bracket, include more series
terms or recompute from the inputs at higher precision. The general
geodesic calculation uses binary64, two binary64 components, then
fixed-point endpoints on grids with 128 and 256 fractional bits. Fixed
point gives exact addition on the grid but has finite absolute resolution.
In series bounds, `bits` denotes the working precision, respectively
53, 100, 128 or 256 at these four levels.
An unresolved comparison after the available retries gives insufficient
precision. See [Shewchuk](https://www.cs.cmu.edu/~quake/robust.html) for
the adaptive approach to predicates.

### Requested accuracy for measurements

Separate the radius into `a = m 2ᵉ` with `1/2 ≤ m < 1`. Include `m`
in a length interval and `m²` in an area interval. The remaining scale
is `2ᵏ` with `k = e` or `k = 2e` respectively. This avoids forming
a possibly unrepresentable `a²`. Scale the rounded output back by
`2⁻ᵏ` before the error test. For an absolute limit, the
[scale calculation](../src/numeric/mod.rs) rounds `limit × 2⁻ᵏ` down,
saturating overflow at the largest finite value. If the result is
subnormal or the smallest normal number, reverse the shift and step
down one float if rounding enlarged the allowance.

For an absolute position limit, compare the exact endpoint with the
rounded one on the surface. Let `δφ` and `δλ` bound the absolute latitude
error and wrapped longitude error in radians. Travel on a meridian to
the returned latitude `φ` and then along its parallel. The shortest
distance cannot exceed the length of this route. By the
[principal radius bounds](#metric-and-curvature) and
`cos φ ≤ min(1, π/2 − |φ|)`, it is at most

```text
1.05 a (δφ + δλ min(1, π/2 − |φ|)).
```

The longitude term vanishes at a pole. The bounds on the individual
coordinates must include their conversion back to stored degrees.

### Rounding the double-double correction

Assume round-to-nearest binary64 with gradual underflow. In the
arithmetic estimates below, `μ = ε/2 = 2⁻⁵³` is the unit roundoff.
A double-double number represents the sum of two binary64 values, a
leading part and a correction. TwoSum decomposes a sum into its rounded
value and exact residual. For instance, given `h = round(x+y)` and
`v = round(h−x)`, the residual is `(x−(h−v)) + (y−v)` with each
operation rounded. FastTwoSum uses `y−(h−x)` when `|x| ≥ |y|`.
The bounds here exclude overflow. See
[Ogita, Rump and Oishi, algorithms 3.1 and 3.5](https://doi.org/10.1137/030601818)
and [Rump, algorithm 3.3](https://doi.org/10.1017/S096249291000005X).

In this subsection `a` and `b` denote leading parts of operands.
Write the inputs as `a + α` and `b + β`, with `|α| ≤ μ |a|`,
`|β| ≤ μ |b|`. Renormalise with an error-free sum.
For addition, TwoSum gives the exact sum of the leading parts as a head
and a tail. If the low parts cancel, this is the result. Otherwise let
`M = |tail| + |α| + |β|`. Rounding the two additions of the low terms
and adding a signed allowance costs less than `4μ M` in total. Use
`8μ` times the computed sum of magnitudes to cover this and rounding
in the estimate of `M`. This bound also applies when the heads cancel.

For the other operations let `h` be the rounded leading result. Each
correction has magnitude below `5μ |h|`. The following bounds include
the error of computing the correction before rounding it outwards.

* For multiplication a fused multiply-add gives `ab − h` exactly.
  The cross products each have magnitude at most `μ |ab|`. Rounding
  them, their sum and its addition to the residual costs at most
  `(2 + 2 + 3)(1+μ)^3 μ² |ab|`. The omitted `αβ` costs at most
  another `μ² |ab|`.
* For division the exact correction is
  `(a − hb + α − hβ)/(b + β)`. Each of the three numerator terms
  has magnitude at most `(1+μ)μ |a|`. Fuse the residual, round the
  product, two additions and division by `b`. Their error contributes
  at most `(1 + 1 + 2 + 3 + 3)(1+μ)^6 μ² |a/b|`. Replacing the
  denominator contributes less than `4μ² |a/b|`.
* For square root the numerator `a − h² + α` is bounded by
  `(3 + μ)μ a`. Fuse the residual and divide the sum by `2h`.
  The relative change from the exact denominator `sqrt(a + α) + h`
  is below `2μ`. This change and the three roundings together cost
  less than `12μ² |h|`.

Use a signed allowance of `24μ² |h|`. The largest bound above is less
than `15μ² |h|`. Rounding the allowance and its addition costs less
than another `6μ² |h|`. FastTwoSum then normalises without loss.
Below `2^−900` in the product, quotient,
dividend, radicand or addition magnitude, use directed residual operations
instead. Above this cutoff a subnormal rounding error of at most `2^−1075`
in an intermediate low term is less than `2^−174` of the corresponding
scale. Exact operations on single-limb inputs can bypass the allowance.

### Arithmetic and angles

A second way to represent uncertainty is a ball `[A−r,A+r]` about a
double-double centre `A` with a single nonnegative radius `r`. This
avoids computing the same correction at both endpoints.

TwoSum normalises the centre without loss. In addition,
the sum of the low terms and the tail costs at most
`4μ (|tail| + |α| + |β|) < 12μ² (|a| + |b|)` for normal inputs.
The other corrections cost less than `15μ² |h|`. Add `10⁻³⁰` times
the respective scale, a factor greater than `64μ²`, to the propagated uncertainty.

For centres `A, B` with radii `r, s`, the propagated radii before
rounding are

```text
sum or difference   r + s
product             |A| s + |B| r + rs
quotient            (r + |A/B| s) / (B − s)
square root         r / √A
```

For example, perturbing the quotient by `δA` and `δB` changes it by
`(δA − (A/B) δB)/(B + δB)`. Bounding its numerator from above and its
positive denominator from below gives the third row. Rationalising the
difference of square roots gives the fourth.

Require the leading denominator or radicand to exceed twice its radius
plus `10⁻⁶⁰`. This also keeps subtraction in the quotient bound well
conditioned. Use leading limbs in these estimates and inflate the
result by `1 + 32 ε`, where `ε = 2μ`. Each leading limb differs from
its centre by at most one unit roundoff relative to that limb. Even in
the quotient the denominator loses at most twice that, and the formula
uses fewer than ten rounded operations on nonnegative terms. Include
an absolute `10⁻²⁰⁰` before inflation to cover subnormal rounding, even
after division by `10⁻⁶⁰`. Work in dimensionless quantities and pass
finite enclosures to the usual interval rounding and range checks.

#### Trigonometric series

Write `sinc x = sin(x)/x` with `sinc 0 = 1`. Reduce rotations by a
multiple of π/2, keeping the low part of π.
For `|x| < 0.001, 0.13, 0.8` retain respectively 3, 7, 11 nonconstant
terms of the cosine and sinc series. The next term bounds each tail
by `10⁻²⁴`. Retain the first 1, 2, 4 terms in compensated arithmetic.
Evaluate the remaining polynomial in `y = x²` in binary64. If `A` is the
magnitude of its leading (lowest order) cosine coefficient, successive
coefficients decrease by at least a factor of ten. The derivative of
either polynomial on `|y| ≤ 1` is bounded by
`A Σ j 0.1^j < A`. Allow `A` times the uncertainty in the leading limb
of `y`, plus `10⁻¹⁴ A` for coefficient rounding and up to seven Horner
steps on terms of total magnitude below `1.12 A`.

For the angle of a vector, use the platform atan2 only as a proposal.
Rotate back, require a positive dot product and divide the cross product
by the dot product. For the resulting tangent `|t| ≤ 10⁻⁹`, add `t`
with error at most `|t|³`. The result is an angle modulo a full turn.

For small steps use the degree-five polynomials for `1−sinc x` and
`1−cos x` in `y = x²`. On `|x| ≤ 0.13` each derivative in `y` has
magnitude below 0.51 and the absolute terms sum to less than `0.501 y`.
Allow `20μ` times this sum for coefficient and evaluation rounding and
`y⁶ / 12!` for truncation. The combined allowance is below `2 × 10⁻¹⁵ y`.
Add `0.51` times the radius about the leading limb of `y`. Form the
sine by multiplying `x` by one minus the first polynomial in compensated
arithmetic. Use the second polynomial directly for the north component,
where subtracting a rounded cosine from one would lose tiny steps.

At general working precision, for a reduced argument with `|x| < 2^−k`, choose
cosine and sinc order `n` with `(2n+2)! 2^(k(2n+2)) ≥ 2^(bits+4)`.
The first omitted cosine term bounds both alternating tails. After
`n` terms of `atan(t)/t` the tail is at most `2^(−2kn)` for
`|t| < 2^−k`.

For [angles in radians](../src/numeric/angle.rs), estimate the quadrant
`q` from the binary64 midpoint and enclose `x − qπ/2` at the working
precision. On very long walks, the quotient can round to a half-integer
on every retry. If the residual falls outside the series domain and has
a definite sign, try `q + 1` for a positive residual or `q − 1` for a
negative one. Recompute from the original `x`. Either choice requires
the entire residual interval to lie strictly inside `(−0.8, 0.8)`.

## Geodesic kernel

A geodesic has zero tangential acceleration when traversed at constant
speed. It minimises length locally. The **direct problem** follows such
a curve from a point and an initial azimuth for a specified distance.
The **inverse problem** finds the shortest path between two points.
Several initial azimuths can give the same minimum length.

### Angles and paths

On a unit sphere a geodesic is a great circle. A unit start vector `p`
and unit tangent `t` determine the position `p cos θ + t sin θ` after
arc angle `θ`. For endpoint `q`, the shorter arc has angle
`atan2(|p × q|, p · q)`. Coincident endpoints have zero distance.
Antipodal endpoints admit every initial tangent. Otherwise the projection
of `q` onto the tangent plane at `p` determines the initial direction.

Near coincidence or antipodes, compute the east and north components
from angular differences. Subtracting rounded position vectors can
erase those components. For a tiny tangent,
[scale both east and north](../src/numeric/interval.rs) by the same power
of two before squaring and undo the scaling after the square root.
Otherwise the squares can underflow even when the angle and distance
are representable.

On a meridian with one polar endpoint, the longitude supplied at the
pole defines the [bearing frame](../src/geodesic/mod.rs). Write the wrapped
longitude difference from start to end as `Δλ = h + l` in degrees.
At the pole the forward azimuth is `Δλ` for northbound travel and
`180° − Δλ` for southbound travel. Evaluate the latter as `(180° − h) − l`
in the working precision so the offset survives when `h = 180°`.
At the other endpoint the azimuth is exactly 0° or 180°, respectively.

### One set of integrals for spheroids

Because the metric is independent of longitude, the momentum conjugate
to `λ` is constant along a geodesic. With `ℓ = s/a` the unit-speed
equations give Clairaut's relation and the meridional velocity,

```text
u = cos²β dλ/dℓ = cos β sin α = sin α₀
w dβ/dℓ = cos α.
```

Here `α₀` is the azimuth at a northbound equator crossing. On the
auxiliary unit sphere, keep `β` and `α` but use arc parameter `σ` and
longitude `ω` with `dℓ = w dσ` and `dλ = w dω`. Then `dβ/dσ = cos α`
and `cos²β dω/dσ = u`, exactly the great-circle equations. Measuring
`σ` from the crossing gives

```text
z = sin β = cos α₀ sin σ         dz/dσ = cos β cos α = cos α₀ cos σ
k² = e′² cos²α₀                  x = k² sin²σ        D = √(1+x) = w/c.
```

An equatorial line has `z = 0` throughout, so the origin of `σ` is
arbitrary. To integrate longitude, use `1−w = e²(1−z²)/(1+w)`.
This cancels the denominator in `dω/dσ`. The resulting integrals,
taken from `σ₁` to `σ₂`, are those of
[Karney (2013), equations (7)–(9) and (40)](https://arxiv.org/pdf/1109.4448).

```text
ΔI₁ = ∫ D dσ        ΔI₃ = ∫ (2−f)/(1+cD) dσ        ΔJ = ∫ (x/D) dσ
s = b ΔI₁          Δλ = Δω − f u ΔI₃.
```

The **reduced length** `m₁₂` measures how far the endpoint moves
sideways per radian of variation in the initial azimuth at fixed
distance. The **geodesic scales** `M₁₂` and `M₂₁` measure how an
initial transverse separation of parallel geodesics changes on
travelling in each direction. Put `θ = σ₂−σ₁` and `δD = D₂−D₁`.
[Karney's equations (38)–(39)](https://arxiv.org/pdf/1109.4448#page=4)
give

```text
m₁₂/b = D₁ sin θ + δD cos σ₁ sin σ₂ − cos σ₁ cos σ₂ ΔJ
M₁₂   = cos θ + (δD sin σ₂ − cos σ₂ ΔJ) sin σ₁ / D₁
M₂₁   = cos θ − (δD sin σ₁ − cos σ₁ ΔJ) sin σ₂ / D₂.
```

On a sphere these reduce to `a sin θ` and `cos θ` respectively.
Integrating `x/D = D − 1/D` directly avoids subtracting two nearly
equal integrals.

### Power moments and truncation

Expand all three integrands in powers of `x`. Integrate each power
once and combine the results with the three sets of coefficients.

For the moments `Mⱼ = ∫ xʲ dσ`, integration by parts gives the
following recurrence. Evaluate endpoint differences together for short
arcs to control cancellation.

```text
M₀ = Δσ
2j Mⱼ = (2j − 1) k² Mⱼ₋₁ − (k²)^j Δ(sin^(2j−1)σ cos σ)
```

If `|k²| ≤ q < 1` and the coefficient magnitudes are at most one,
the error after degree `N` in any integral is at most

```text
|Δσ| Σ_{j>N} qʲ = |Δσ| q^(N+1)/(1−q).
```

Indeed, `|x| ≤ q` everywhere on the arc. To verify the coefficient
bound for `D` and `x/D`, expand the square root and its reciprocal by
the binomial theorem. For `I₃` put `y = −x` and `d = (1−f)/(2−f)`.
The series of `1/(1−d(1−√(1−y)))` has nonnegative coefficients
bounded term by term by those at `d = 1`, which gives `1/√(1−y)`.

For the supported flattenings, `|k²| < 0.041233`. Use an outward-rounded
upper bound `q ≥ |k²|` with `q < 1`. The maximum degrees at the four
[working precisions](#decision-procedure) are 12, 21, 25 and 50.
If the full interval for `|k²|` is below `1/128`, the
[moment recurrence](../src/geodesic/series.rs) takes `N+1 = ceil((bits+4)/7)`.
This gives degrees 8, 14, 18 and 37 respectively and applies throughout
WGS84. Evaluate the tail
using the actual bound on `|k²|` even here. A uniform upper bound can
obscure the sign of the cut test on a nearly spherical body.

For `a = 6,378,137 m` and `|Δσ| ≤ π`, degree 8 contributes at most
7.35 µm to distance and degree 12 at most 0.022 nm, using the worst
`b` and `q`. These bounds cover truncation alone at a given arc. Add
roundoff and uncertainty in the arc, parameters and solve separately.

### Direct and inverse solves

For a positive prescribed distance `s`, the direct problem is to solve
`ΔI₁ = s/b` for `θ`. Since `0.97 < D < 1.03`, a bracket is
`[s/(1.03b), s/(0.97b)]`. Take a Newton step within the bracket or
bisect. All three integrands have period π. On a long walk, integrate
complete periods and the remainder separately, retaining the longitude
drift of the complete periods. The binary exponents of distance and
radius may differ by −1021 through 50 in the [scaling step](../src/numeric/mod.rs).
This keeps the scaled mantissa normal and the quadrant count exactly
representable.

For the inverse problem the reduced latitudes are known. Vary the
auxiliary longitude separation until the computed geodetic separation
agrees with the target. Call the difference `F`, with the choice of sign
specified [below](#uniqueness-of-the-interior-root). A numerical estimate
supplies a trial `x`. A sign bracket safeguards Newton steps.

To verify a trial, enclose the derivative over a window `W` containing
`x`. If `F′(W) > 0`, the interval Newton test is

```text
x − F(x)/F′(W) ⊆ W.
```

For instance, if `F(x) > 0` and the lower derivative bound is `d > 0`,
the left endpoint of `W` lies at or to the left of `x − F(x)/d`.
Integrating the slope shows that the residual there is nonpositive.
The other sign is symmetric. A zero exists, strict monotonicity gives
uniqueness within `W`, and the mean value theorem places it in the
Newton interval. Evaluate the outputs over that interval.

### Why the inverse root is shortest

Interval Newton certifies a root in a small window. How do we know
there is no shorter path outside it? A minimiser exists because the
spheroid is compact and connected
([Lang, Theorem 1.23](https://people.math.ethz.ch/~lang/RG.pdf#page=18)).
Once the symmetry and cut tests exclude the limiting paths, every
minimiser must solve the same interior equation up to reflection.
That equation has at most one root.

#### Limits on a shortest path

The cut point along a geodesic is the last point up to which it
minimises distance from the start. The cut locus is the set of such
points over all initial directions. A path can stop minimising when
two distinct shortest routes meet, or when neighbouring geodesics
focus to first order. In the latter case the reduced length vanishes.

Fix nonpolar reduced latitudes `β₁, β₂` and let `L = |Δλ| ≤ π` be the
wrapped target separation. Reflect westgoing paths eastwards. Along a
nonmeridional geodesic, Clairaut's constant `u = sin α₀` is then positive
and both physical and auxiliary longitude increase. Two events limit
how far a minimising path can continue.

* **Opposite meridian.** Reflection in the starting meridian gives a
  second path of equal length to the same point with the opposite east
  component. Following it by the original continuation would leave a
  corner that could be shortened.
* **Auxiliary half-turn.** At `θ = σ₂ − σ₁ = π` the auxiliary endpoint
  is antipodal, so `β₂ = −β₁` and `ω = π`. Reversing the initial north
  component preserves `u` and `k²`. The integrands for distance and
  longitude correction are π-periodic, so the endpoint and length agree.
  If the north component is nonzero the two terminal tangents differ,
  giving the same corner argument. Otherwise `cos σ₁ = 0` or the line
  is equatorial with `k² = 0`. Either way the [reduced length](../src/geodesic/line.rs)
  `m₁₂ = b cos²σ₁ ΔJ` at the half-turn vanishes. Varying the initial
  heading at fixed distance gives a normal Jacobi field with scalar
  component `m₁₂` ([Karney, section 3](https://arxiv.org/pdf/1109.4448#page=4)).
  It starts at zero with unit derivative and vanishes again here.
  A minimiser cannot extend past this conjugate point
  ([Lang, Theorem 3.16](https://people.math.ethz.ch/~lang/RG.pdf#page=45)).

Before the half-turn the auxiliary path is the unique shorter great-circle
arc for some `0 < ω < π`. With `B = cos β₁ cos β₂ > 0` it satisfies

```text
cos θ = sin β₁ sin β₂ + B cos ω       0 < θ < π
u = B sin ω / sin θ                   λ(ω) = ω − C,   C = f u ΔI₃.
```

Any minimiser must have `λ ≤ π`. For `0 < L < π` the wrapped difference
determines whether it goes east or west. At `L = π` a nonmeridional
solution and its westgoing reflection have equal length.

#### Uniqueness of the interior root

The [inverse solver](../src/geodesic/inverse.rs) uses the far side when
the leading part of the absolute longitude difference exceeds 90°.
It retains the low part in the target. Working with gaps to π on the
far side preserves differences too small to survive a subtraction
of rounded angles.

| Side | Variable | Residual `F(t)` |
| --- | --- | --- |
| Near | `t = ω` | `t − L − C = λ − L` |
| Far | `t = π − ω` | `t − (π − L) + C = L − λ` |

Reversing both signs preserves `F′(t) = dλ/dω`. The target in either
coordinate is below 1.58 radians, even allowing for rounding at 90°.
Since `|C| < 0.021 π × 2.021/(1 + 0.979 × 0.97) < 0.07`, every interior
root lies in the solver's `0 < t < 2`.

Divide [Karney's equation (46)](https://arxiv.org/pdf/1109.4448#page=6)
for `dλ/dα₁` by its spherical counterpart for `dω/dα₁`. The common
factor `1/(cos α₂ cos β₂)` cancels, with the result extending by
continuity through a due east or west terminal heading. Write `c = 1−f`.

```text
F′ = m₁₂/(a sin θ)
   = c [ D₁ + (D₂−D₁) cos σ₁ sin σ₂ / sin θ
             − cos σ₁ cos σ₂ ΔJ / sin θ ].
```

For `|f| ≤ 0.02` we have `c > 0.979`, `|k²| < 0.042` and `D > 0.97`.
Since `sin²σ₂ − sin²σ₁ = sin(σ₁ + σ₂) sin θ`, rationalising `D₂−D₁`
gives `|D₂−D₁|/sin θ ≤ 0.042/(2 × 0.97)`. Also `|ΔJ| ≤ 0.042 θ/0.97`.
For `θ ≤ π/2`, `θ/sin θ ≤ π/2`, so `F′ > 0.8` for either sign of `f`.

**Oblate spheroids.** For `π/2 ≤ θ < π` we have `ΔJ ≥ 0` and

```text
cos σ₁ cos σ₂ = (cos(σ₁+σ₂) + cos θ)/2 ≤ (1 + cos θ)/2 ≤ (sin θ)/2.
F′ ≥ 0.979 (0.97 − 0.042/(2 × 0.97) − 0.042 π/(2 × 0.97)) > 0.861.
```

Hence `λ` increases strictly throughout the interior.

**Prolate spheroids.** Put `E = f(2−f) < 0` and `g = sin²(θ/2)`.

Parametrise the auxiliary arc by normalising the straight chord
`p(v) = (1−v)p₁ + v p₂`, `0 ≤ v ≤ 1`, between its two unit vectors.
Its squared norm is `H = 1−4g v(1−v)`. Since `p × p′ = p₁ × p₂`, its
angular speed is `dσ/dv = sin θ/H`. This cancels the factor `1/sin θ`
in `u`. Substituting in `C = f u ΔI₃` gives the following exact
formula. Here `Z` denotes the **squared** vertical coordinate.

```text
λ = ω + |E| B sin ω A(g)                  dg/dω = B sin ω / 2
A(g) = ∫₀¹ h(Z)/H dv                      h(Z) = 1/(1 + √(c² + E Z))
U = 4v(1−v)       H = 1−gU                Z = ((1−v) sin β₁ + v sin β₂)²/H.
```

For every interior arc `H ≥ 1−g > 0`. The squared height `Z` of the
normalised chord lies in `[0,1]`, so `c² + E Z ≥ 1`. The integrand is
smooth locally in `g` over the whole chord. Since `h` and `h′` are
positive, `A > 0` and `A′ = ∫₀¹ U (h + Z h′)/H² dv > 0`. Thus
`dλ/dω ≥ 1` for `ω ≤ π/2`. For `ω > π/2` put `q = π−ω`. Wherever
`λ ≤ π`, we have `|E| B A ≤ q/sin q` and therefore

```text
dλ/dω ≥ 1 − |E| B A cos q ≥ 1 − q cot q > 0.
```

The last inequality uses `tan q > q`. The prolate slope can change
sign beyond `λ = π`. For either shape every interior zero for `L ≤ π`
has positive slope. A second zero would require the continuous residual
to return to zero from above, which that slope excludes. This justifies
the sign updates in the bracketed solve. Either its [short-arc bound](#shortening-the-solves)
or interval Newton inclusion suffices to certify the unique interior root.

#### Symmetries and cut tests

Use the sign of the original flattening even when its fixed-point
enclosure contains zero. For distinct positions a pole or `L = 0`
requires a meridian. Opposite poles admit every meridian. For exact
antipodes, central inversion followed by reversal gives a second shortest
path. The paths differ because inversion fixes no midpoint.

**Oblate spheroids.** As `ω → π`, `u → 0` and `λ → π` unless
`β₂ = −β₁`. For opposite latitudes `cos θ = −1 + B(1 + cos ω)`,
so `u → uₘ = cos β₁`. Write `K(u) = f u ΔI₃` for the half-turn
correction. It increases strictly on `[0,uₘ]` because increasing `u`
decreases `k²` and increases `ΔI₃`. Thus the interior branch ends at
`L = π − K(uₘ)`. For opposite latitudes and `0 < L < π` the solver
compares the remaining longitude with this maximum correction.

* For `π−L > K(uₘ)` the solution is interior.
* Equality gives a single half-turn with zero initial north component.
  On the equator the solver accepts [exact equality](../tests/geodesics.rs)
  at `L = (1−f)π` by comparing in degrees. Away from the equator it
  requires strict separation or retries.
* For `0 < π−L < K(uₘ)`, solve `K(u) = π−L`. The two
  signs of the initial north component give equal shortest lengths.

At `L = π` only meridians can minimise on an oblate body since `C > 0`
for a nonmeridional path. Choose the shorter pole crossing, with a tie
at opposite latitudes.

**Prolate spheroids.** A nonmeridional half-turn would give `λ > π`.
On the equator `λ = c ω` directly, with a tie only at `L = π`.
At `L = π` consider the shorter meridian through a pole. For
`β₂ ≠ −β₁` its arc `θₘ = π − |β₁+β₂|` is below π, so `λ(π) = π`
by continuity and the limiting slope is `m₁₂/(a sin θₘ)`.

* If `m₁₂ > 0`, then `λ < π` just inside the endpoint. An earlier
  interior crossing is impossible, so this meridian is shortest.
* If `m₁₂ < 0`, the reduced length, initially positive, has already
  vanished. The meridian has passed a conjugate point. The interior
  solution and its reflection must minimise. This also covers opposite
  latitudes, where both meridians have `θ = π` and `b cos²σ₁ ΔJ < 0`.

Retry if the cut comparison is unresolved or the prolate meridian's
reduced length interval contains zero.

### Distance near a tie

Write `d(P,Q)` for the shortest distance. Applying the triangle
inequality in both directions gives

```text
|d(P,Q) − d(P′,Q′)| ≤ d(P,P′) + d(Q,Q′).
```

Thus a nearby symmetric pair with a known shortest path gives a
distance bound even when a tiny perturbation changes the preferred
heading. This argument gives no information about the original bearing
or uniqueness.

In binary64, try the symmetric pair when the latitudes sum to within
2⁻⁴⁴ degrees of zero. This threshold only controls cost. Enclose actual
displacements by outward rounding in radians and units of `a`.

If `|φ₁| + |φ₂|` is also within that threshold, move both endpoints to
the equator. Otherwise keep the endpoint nearer the equator and move
the other to its opposite latitude. The total meridian displacement
is bounded by `r = 1.05 (|φ₁| + |φ₂|)` or `r = 1.05 |φ₁ + φ₂|`,
respectively. For an equatorial pair on a prolate body, or on an oblate
body with `π−L > π f`, the shortest length is simply `L`. Widen by `r`.

For an oblate half-turn, use the [cut argument](#symmetries-and-cut-tests)
above. Propose `u` by iterating `u ← (π−L)/(f ΔI₃(u))` up to eight times
with ordinary floating-point arithmetic. Require `0 ≤ u ≤ cos β` for
the chosen latitude. For colatitude `t = 1 − 2|φ|/π`, concavity of sine
and the reduced latitude formula give
`t ≤ sin(πt/2) = cos φ ≤ cos β ≤ πt/(2(1−f)) ≤ 2t`. Only proposals
between those bounds need the full reduced latitude calculation.

An admissible half-turn is shortest to its own endpoint at longitude
separation `π−K(u)`. The case `u = 0` is a meridian. The parallel has
radius `a cos β ≤ a`, so the triangle inequality bounds the error in
the requested distance.

```text
|s/a − (1−f) ΔI₁(u)| ≤ r + |(π−L) − f u ΔI₃(u)|.
```

Evaluate both integrals with intervals. Over a half-turn the
boundary terms vanish, so the moments satisfy
`M₀ = π` and `Mⱼ = k² (2j−1) Mⱼ₋₁ / (2j)`. The [series evaluator](../src/geodesic/series.rs)
applies these factors in reverse order with the same geometric tail
bound as the general integral. If the interval is inconclusive, solve
the original pair.

If the inverse still fails at 256 fractional bits, shift the second
latitude by about 2⁻⁴⁴ degrees. Widen the resulting length by
`1.05 a |δφ|` using the actual shift in radians and the
[meridional radius bound](#requested-accuracy-for-measurements).

### Shortening the solves

The general inverse solver uses Simpson's rule on the auxiliary great
circle to estimate the longitude correction. Iterate this estimate five times
in binary64. For direct walks take two approximate Newton steps using
the same rule on `D`. These candidates must lie in the bracket. All
residuals used for a decision come from the bounded moment recurrence.

In a [walk](../src/geodesic/line.rs), a residual `R = ΔI₁ − s/b` bounds
the remaining arc error by `1.04 |R|` since `D > 0.97`. Sum the small
moment corrections before adding the leading arc in both integrals.
This avoids repeatedly widening the leading term, which matters when
the period is multiplied by a large turn count. The derivative
of `I₃` is `1/(1 + d(D−1))`, with `d < 0.51` and `|D−1| < 0.03`.
When the residual encloses zero, widening the computed `ΔI₃` by
`1.08 |R|` covers the remaining drift integral without another evaluation.

For a near-side [inverse](../src/geodesic/inverse.rs), put `θ = Δσ`.
On `0 < θ < π/2` the [longitude derivative](#uniqueness-of-the-interior-root)
exceeds 0.8 for both signs of flattening.
Set `r = 2 max |F(x)|` for a trial at `x`. Require `[x−r,x+r] ⊂ (0,2)`
and `cos θ(x) > r`. The latter keeps the arc below a quarter turn
throughout the window since the derivative of `cos θ` has magnitude
at most one. The slope bound then brackets a unique zero in the window.

Both paths are shorter than the cut distance. Their endpoints differ
only in longitude, so the parallel gives a distance error bound of
`1.05 a |F(x)| ≤ a r`. The unnormalised east components change by
at most `r`. The north components depend on `1−cos t` with coefficients
`sin β₁ cos β₂` and `−cos β₁ sin β₂`. Since `|sin t| ≤ min(1,x+r)`
on the window, widen north component `i` by `r min(1,x+r) |sin βᵢ|`.
Keeping this factor matters when comparing areas near the equator.
If the window test fails, use the general interval Newton test. The
fixed-point retries always use the general test.

## Short arcs for point queries

For short arcs, bounding a small correction can be more accurate than
enclosing a large leading term repeatedly. Both the inverse and direct
solvers use Gauss–Legendre quadrature for the corrections. A successful
bound covers three distinct effects.

1. The integrand varies between the quadrature nodes.
2. Each node, weight and function value is rounded.
3. The trial longitude or trial arc can still differ from the exact
   solution after integration.

If any check fails, the general solver can start again from the stored
inputs. In these sections `μ = 2⁻⁵³` denotes unit roundoff. A leading
limb is the larger component of a double-double number. A hat marks
that limb and `δx` bounds `|x − x̂|`, including the low limb.

### Short integrals

Write `c = 1−f`, `e′² = f(2−f)/c²`, `K = |e′²| < 0.042` and
`m = c/(1+c) < 0.51`. At arc offset `v` use

```text
z(v) = z₀ cos v + r₀ sin v      z₀ = sin β₁      r₀ = cos β₁ cos α₁
x = e′² z²      D = √(1+x)      d = D−1 = x/(1+D)
k = I₃′−1 = −c d/(1+cD) = −m d/(1+m d).
```

For `θ ≤ 1/8`, [Gauss–Legendre quadrature](../src/geodesic/local/quadrature.rs)
integrates the two corrections `d, k` for the inverse. Add one to each
mean and multiply by `θ`. [Walks](#normalised-walks) first divide each
integrand by its initial value. Spheres need neither correction.
For an `n`-node rule, Hermite interpolation at the nodes, each used
twice, bounds the mean error of a function `g` by

```text
θ^(2n) max |g^(2n)| / ((2n)! Nₙ)      Nₙ = (2n+1) binom(2n,n)².
```

Here `1/Nₙ` is the squared integral norm of the monic shifted Legendre
polynomial. To bound the derivatives, write `z(v) = ρ cos(v−δ)` with
`ρ ≤ 1`. The Fourier coefficients of `cos^(2j) v` are nonnegative by
the binomial expansion of `((exp(iv)+exp(−iv))/2)^(2j)`. Differentiating
each frequency `2n` times and taking absolute values gives

```text
|(d/dv)^(2n) z(v)^(2j)| / (2n)! ≤ [y^(2n)] cosh(y)^(2j).
```

The brackets select a power series coefficient. Sum this inequality
over the powers of `x` in each correction. The absolute coefficients
of the square root series after the constant give the first bound below.
Expanding the reciprocal in powers of `m d` gives the second.

```text
A(y) = 1 − √(1 − K cosh² y)       B(y) = m A(y) / (1 − m A(y)).
```

Both series converge around zero and their coefficients divided by `K`
are nondecreasing in positive `K, m`. At `K = 0.042`, `m = 0.51`,
bound the larger coefficient of `y^(2n)` divided by `K Nₙ` by `Cₙ`.

To reproduce the constants, equate coefficients successively in
`2A = K cosh² y + A²` and `B = m (A + AB)`, starting with the smaller
root for `A(0)`. The constants in the table allow at least 1% slack
for rounding the products in the bound `K Cₙ θ^(2n)`. The norm factor
above is the [Gaussian quadrature remainder](https://dlmf.nist.gov/3.5#v)
on the unit interval.

| Nodes | Upper arc limit in radians | Cₙ |
| ---: | ---: | ---: |
| 1 | 0.000000024 | 0.044 |
| 2 | 0.0004 | 0.001 |
| 3 | 0.0115 | 0.00001 |
| 4 | 0.065 | 0.00000007 |
| 5 | 0.125 inclusive | 0.00000000051 |

Choose the order using an upper bound on the arc. All remainders in
the table are below `0.01μ`. At the arc cap the five-node bound is at
most `2.0 × 10⁻²⁰` in the mean.

Enclose tabulated nodes and weights to `10⁻¹⁶` absolute. At each node
the leading argument has magnitude below 0.126. Degree 11 sine and
degree 10 cosine have remainders below `4 × 10⁻²⁰`. The nonconstant
terms inside cosine and sinc sum in absolute value to less than 0.009.
Allow 20 unit roundoffs times this sum for coefficients, squaring and
Horner evaluation, then two roundings for the final sum and product.
Use `5 × 10⁻¹⁶` per component plus the argument uncertainty for the
inverse. For walks retain the dependence of the sine error on the arc.

### Rounding the inverse integrals

Inverses evaluate both correction means in binary64. Write `δv` for the
absolute error about the leading limb of an input `v`, including its
low limb. Use an upper bound for `K` throughout. Require
`R = δz₀ + 0.126 δr₀ + δθ ≤ 10⁻⁶`. Add the quadrature remainder and the
following common radius to each computed mean before combining with
the compensated arc.

```text
K (32μ + 2R + δc) + δ(e′²)
```

* At a node the exact sinusoid has slope at most one. Node rounding
  and multiplying by the arc cost less than `0.25μ` in the argument.
  At the rounded argument the coefficient of the rate has magnitude
  below 0.126. By the unit amplitude, the two rotation errors contribute
  less than `6.4μ` together and the rounded dot product less than `2.1μ`.
  Thus the height error is at most `R + 9μ`.
* The height has magnitude at most `1 + R + 9μ` after rounding. Squaring,
  including both rounded products in `e′² z²`, gives an error bounded by
  `K (2.001 R + 21μ) + 1.001 δ(e′²)`. Over this range
  `|∂d/∂x| < 0.512`, `|∂k/∂d| < 0.55` and `|∂k/∂c| < 0.14 K`.
* The magnitudes of `d, k` are below `0.51 K, 0.27 K` respectively.
  With positive denominators above 1.9, forming `1+x`, the root, the
  sum and the quotient costs below `4μ |d|` in the rational expression
  for `d`. Allow `8μ |k|` for the extra products, sums and division in
  `k`. The positive exact weights sum to one. Their combined absolute
  error is at most `5 × 10⁻¹⁶`. A rounded weight product and at most
  four additions bring the weight and summation cost below `6μ K`.
  The common radius covers these contributions with room for rounding
  the bound. The ball's absolute allowance covers subnormal errors.

### Accepting an inverse solution

For an inverse, exclude poles and differences above 7° latitude or
40° longitude. Put `Wᵢ = 1 − e² sin²φᵢ`. The reduced-latitude formula
gives `sin(β₂−β₁) = c sin(φ₂−φ₁)/√(W₁ W₂)`. This preserves the exact
geodetic latitude difference before taking its sine. Reuse the rotation
for that difference to recover the second latitude by angle addition.

The [normalised chord](#uniqueness-of-the-interior-root) gives a
proposal for the longitude correction `g`. The interpolated height
and squared chord norm suffice because the angular speed cancels the
sine in the denominator of Clairaut's constant. A short series and,
for longer trials, one Newton step give a trial `t = Δλ + g`. Only
the residual on the actual arc determines whether the proposal is
adequate. Require `|t| ≤ 0.8`. In this subsection `s` denotes the sine
of the auxiliary arc and `p` is Clairaut's constant for the trial.

```text
E = cos β₂ sin t       N = sin(β₂−β₁) + sin β₁ cos β₂ (1−cos t)
q = E² + N²           s = √q          p = cos β₁ E / s.
```

Here `E,N` are the east and north components of the endpoint projected
onto the starting tangent plane. Use the [small-step polynomials](#trigonometric-series)
for the latitude difference and for `|t| ≤ 0.13`.
For larger longitude steps use the full rotation. Since `|dβ/dφ| < 1.021`,
`cos θ = cos(β₂−β₁) − cos β₁ cos β₂ (1−cos t) > 0.68`.
Thus `θ = asin s`. Require `q ≤ 1/64` and evaluate `θ = s (1 + H(q))`,
keeping the leading sine and final product compensated. In binary64 use
the terms of `H` through degree eight, with coefficients
`aⱼ = binom(2j,j)/(4ʲ (2j+1))` starting at `j = 1`. The coefficients
decrease, so `|H′| ≤ a₁/(1−q)² < 0.18` and
`a₉ q⁹/(1−q) < 10⁻¹⁸` bounds the tail. Rounding the coefficients and
Horner operations costs below `20μ a₁ q/(1−q) < 10⁻¹⁵ q`.
The integral check still requires `θ ≤ 0.125`.

The trial ends at longitude difference `Δλ + F`, where
`F = g − f p ΔI₃`. This expression retains the low part of the target
even for a tiny residual. Write `M = max |F|` from its enclosure.
Apply the [near-side derivative bound](#shortening-the-solves) after
reflecting westward paths. Require `2M ≤ 0.01` and a window of radius
`2M` around the trial that excludes zero, except for an exact meridian
where the root is known. The arc cap keeps `cos θ > 2M`.
The slope exceeds 0.8, so the root is within `1.25 M` of the trial.
The vector `(E,N)` changes at speed at most one. Widen each component
by `2M` for the bearing calculation.

For length use the [first variation of arc length](https://people.math.ethz.ch/~lang/RG.pdf#page=14).
Write `L = c ΔI₁` for length divided by the equatorial radius. Moving
the endpoint along its parallel gives `dL/dλ_end = cos β₂ sin α₂ = p`.
Differentiating the spherical cosine rule gives

```text
dθ/dt = p         dp/dt = (cos β₁ cos β₂ cos t − p² cos θ) / s.
```

The numerator is a difference of two values in [0, 1]. Require
`δs + 2M ≤ ŝ/8` with leading limb `ŝ`. Then `s ≥ 7ŝ/8` throughout the
window since `|ds/dt| ≤ 1`. The bound on `|dp/dλ_end|` is therefore
`1/(0.8 × 7ŝ/8)`. Integrating once more gives the corrected length
`L − p F` with a remainder at most `M²/(1.4 ŝ)`. Widen by `M²/ŝ`
before scaling and checking the requested accuracy.

The solution is uniquely shortest. The arc anywhere in the window is
at most 0.135, so the length in units of `a` is below 0.14. In these
units write the surface as `xᵀ A x = 1`, `A = diag(1,1,c⁻²)`, with
eigenvalues between 0.96 and 1.05. A geodesic of constant speed at
most 0.14 on [0, 1] satisfies `x″ = −λₓ A x`, where
`λₓ = x′ᵀ A x′ / |A x|² ≤ 1.05 × 0.14² / 0.96`. For two such paths
with the same endpoints, `d = x−y` vanishes at both ends. Integration
by parts and the two surface equations give

```text
∫ |d′|² = ∫ (λₓ + λᵧ) dᵀ A d / 2 ≤ 0.023 ∫ |d|² ≤ 0.023 ∫ |d′|².
```

The last inequality follows by integrating `d′` from zero and applying
Cauchy–Schwarz. Hence the paths agree, including any shorter competitor.

### Normalised walks

For a nonpolar start and `10⁻³⁰ ≤ distance/a ≤ 0.12`, let `N` now denote
the norm used to convert the starting latitude to reduced latitude.
Then `N² = cos² φ₁ + c² sin² φ₁`. Since
`z₀ = c sin φ₁/N`, we have `N D(0) = 1` for either sign of flattening.
Divide each integrand by its value at the start. Both corrections now
vanish there, so the error of the binary64 node calculations shrinks
with the arc. Factoring the height difference avoids cancellation.

```text
E = e′² N²                q = c/(N+c)           J₀ = I₃′(0) = (1+c)(1−q)
A = r₀² − z₀²             B = 2z₀r₀
F(v) = z(v)² − z₀² = sin v (A sin v + B cos v)
d(v) = N D(v) − 1 = E F(v)/(1 + √(1 + E F(v)))
k(v) = I₃′(v)/J₀ − 1 = −q d(v)/(1 + q d(v)).
```

Retain the compensated goal `G = N distance/(ac)`. Use the midpoint
for a first estimate when the leading limb of `G` is below 0.0005 and two
Gauss nodes otherwise. Treat the resulting trial arc `t` as an exact
binary64 number. Require `0 ≤ t < 0.125` and choose the quadrature order
at `t`. Only the residual controls the error of the proposal. On a
sphere both the arc and `ΔI₃` equal `distance/a` directly.

Use hats for leading limbs and `δ` for their absolute error bounds.
Require `δz₀ + δr₀ ≤ 4μ`, `δE ≤ μ`, `δq ≤ 2μ` and an upper bound
`L ≤ 0.043` on `|E|`. Widen each mean by

```text
P = |B̂| + t (ẑ₀² + r̂₀²) + 10⁻¹²
M = (|r̂₀| + t) δz₀ + (|ẑ₀| + t) δr₀
width = t [L (8μ P + 0.6 M) + 0.4 P δE] + 1.03 K Cₙ t^(2n).
```

Retain the squared amplitude `ρ² = z₀² + r₀² ≤ 1`, which can be small
near an equatorial track. Since `|A| ≤ ρ²`, forming `A` from the leading
inputs costs at most `2.01μ (ẑ₀² + r̂₀²)`. The error in either `ρ²` or
`B` from replacing the inputs by their leading limbs is below `9μ`.
The floor in `P` covers these differences and the rounded products,
so `|F(v)| ≤ v P` and `|F′(v)| ≤ 2P` throughout the trial.

On this interval the sine and cosine errors at a fixed binary64
argument `v` are below `2.06μ v` and `1.17μ`. The nonconstant sinc and
cosine sums are below 0.00261 and 0.00783 respectively. Apply the
20-unit allowance above, the Taylor tails and the final roundings.

To see how these bounds enter the mean, write the quadrature nodes as
`vᵢ = t sᵢ` with weights `wᵢ`. Exactness for linear functions gives
`Σ wᵢ sᵢ = 1/2`. The weights are positive, so we can average absolute
errors. Symmetry also gives `Σ sᵢ = n/2` without weights.

1. Node rounding and multiplication cost at most `(.91 + sᵢ) μ t` in
   `vᵢ`. The bound on `F′` gives mean error at most `2.82 μ P t`.
   At a fixed rounded argument `v`, the two partial derivatives of `F`
   in `z₀,r₀` are `2 sin v (r₀ cos v−z₀ sin v)` and `2 sin v z(v)`.
   The linear input error is bounded by `2v M`. The quadratic term
   costs at most `v (δz₀²+δr₀²)`. With the floor in `P`, allow
   `t (1.01 M + .003 μ P)` on average.
2. In `A sin v + B cos v`, forming the coefficients, rotating and
   summing the two products cost at most `2.02 μ P`, `2.07 μ P` and
   `2.01 μ P` respectively. Including the outer sine, multiplication
   and scaling by `Ê` gives less than `10.2 μ L P v`. The coefficient
   error adds `1.01 δE P v`. Combining with step 1 gives a mean error
   in `E F` at most `t [L (8.01 μ P + 1.02 M) + .51 P δE]`.
3. The derivative of the square-root correction is below .512.
   Evaluating the quotient for `d` adds less than `1.5 μ L P v`,
   since `|d| ≤ .51 L P v` and the denominator absorbs less than .51
   of the relative error of the root. For `k` the partial derivatives
   in `d,q` are bounded by .52 and `.52 L P v`. Six roundings cost
   less than `6 μ × .27 L P v`.

At the nodes, averaging absolute errors with the positive weights
gives at most `t [L (4.9μ P + 0.53 M) + 0.27 P δE]` for either
correction before summation. Weight errors, products and additions
cost less than `2.5μ L P t`. The original quadrature remainders scale
by `N` and `1/J₀`, both below 1.03. Ball widening covers the rounding
of the bound and additive underflow.

With bars denoting means over the trial, form the compensated residual
`R = (t − G) + t d̄` and set `h = R/(1+d(t))`. At the endpoint the
error in either correction is at most `t (24μ L + δE) < 0.26μ`.
Since `|F(t)| ≤ t √(A²+B²) ≤ t`, we have `1+d(t) > 0.997`. Allow
`1.02 δR + 6μ upper(|R|)` for the binary64 step, including the rounded
sum and quotient.

Globally `|F′| ≤ 1`, `1+d > 0.97`, `|d′| < 0.023`, `|k′| < 0.013`
and `|1+k| < 1.03`. The true arc lies within `|R|/0.97` of the trial.
Taylor's theorem gives an arc remainder below
`0.023 R²/(2 × 0.97³) < 0.015 R²`. For the normalised drift multiply
this allowance by 1.03 and add `0.013 R²/(2 × 0.97²)`. Thus enclose

```text
θ   = t − h ± 0.015 R²
ΔI₃ = J₀ [t (1 + k̄) − h (1 + k(t)) ± 0.025 R²].
```

When the destination lies across a pole, measure its longitude from
the opposite meridian. Wrap before rounding. For the default local
shortcut, require both ends of each coordinate enclosure to round to the
same binary64 value. This protects small offsets from Greenwich that could
otherwise vanish in an addition of 180° or 360°.
With a [position goal](#requested-accuracy-for-measurements)
test the rounded endpoint against the full coordinate enclosures.

### Several edges at once

The same estimates apply independently to each edge in a vectorised
calculation. Each lane retains its own angle reduction, series degree,
quadrature order, residual and rounding budget. Converting a ball to
an interval requires finite leading limb, correction and radius. An
inconclusive lane can be recomputed from its original endpoints.

### Total length and perimeter

Enclose `Σᵢ Lᵢ/a` across all edges, including closing edges of rings.
This postpones scaling and output rounding until the end. An edge too
small to represent individually can still contribute to the total.

The [length accumulator](../src/geodesic/length.rs) targets a relative
radius of 12ε per edge on the first pass. This leaves room for rounding
during summation and scaling.
The target guides refinement only. A small edge can tolerate a wider interval.
For a wider arithmetic type, project each endpoint to binary64 and step
one float outwards to enclose the rounding error. Accumulate lower and
upper bounds separately in input order. The [binary64 sum](../src/numeric/interval.rs)
uses TwoSum to recover each addition residual and rounds the running
correction outwards. This needs constant storage for any number of edges.

If the range or accuracy of the total remains undecided, replay the
edges with both endpoints of each interval in the working precision
throughout the sum. A single edge uses the scalar solver directly.

Squaring the tangent components of a tiny edge can lose some or all of
their significant bits on the fixed-point grid. If the final inverse
fails or yields a loose interval, recompute that edge with the first
pass solver and round the bounds outwards onto the grid. Keep the
tighter enclosure. If no inverse succeeds, a meridian and a parallel
give an upper bound `1.05 (|Δφ| + |Δλ|)` for angles in radians.
If it is below 2.9, [uniqueness follows](#validating-and-excluding-short-edges)
and the interval from zero to this bound can stand in for the unresolved
length. The same aggregate test must still pass. Even with a lower
bound of zero, distinct endpoints prove a positive length, so an upper
bound rounding to zero proves underflow.

Before reporting an edge error, check the sum of the preceding edges
for overflow. Lengths are positive, so a proven overflow takes precedence
and an uncertain overflow requires a retry. A prefix that rounds to zero
can still grow.

## Directed area

A simple directed ring selects the surface to the left of its boundary.
Reversing the ring exchanges the two sides. Write `S` for the total
surface area. A line integral around the boundary determines its area
modulo `S`. A reliable sign is essential because a tiny negative value
can select nearly the whole surface.

### Authalic line integral

The [surface metric](#metric-and-curvature) gives the area element
`a² w(z) cos β dλ dβ = a² w(z) dλ dz`, with `z = sin β`. Integrating
from the equator defines the primitive `H`,

```text
H(z) = ∫₀ᶻ √(c² + e² t²) dt          R² = a² H(1)         S = 4π R².
```

Keep longitude fixed and map the point to a sphere of radius `R` at
height `H(z)/H(1)` in units of `R`. Differentiating this height shows
that the map preserves area. It need not map a geodesic to a great
circle. Integrate along the actual image. With `u` now the unit
position on this sphere and `h` a unit anchor whose antipode avoids the
boundary, the [solid angle formula of Binysh and Alexander](https://arxiv.org/pdf/1805.10358#page=4)
gives the directed sum

```text
B = R² Σ ∫ h · (u × du) / (1 + h · u)
```

For a north polar anchor the numerator is
`(1−(H(z)/H(1))²) dλ`. Cancel the denominator to obtain

```text
B = a² Σ ∫ (H(1) − H(z)) dλ = n S/2 − a² Σ ∫ H(z) dλ,
```

where `n` counts net eastward longitude turns as an integer. A south
polar anchor replaces `H(1)` in the strip integrand by `−H(1)`, changing
the sum by `−n S`. At a polar vertex take a common reference meridian for
both incident edges and include the longitude jump. Use the same anchor
for every ring. For example, an eastward circuit of the equator has
`H(z) = 0` along every edge. Its one longitude turn supplies the entire
northern hemisphere area `S/2`.

For `f = 0` a triangle fan gives an alternative. For unit vectors
`p,q,r` the signed solid angle of a triangle is
`2 atan2(det(p,q,r), 1+p·q+q·r+r·p)`
([van Oosterom and Strackee](https://doi.org/10.1109/TBME.1983.325207)).
Joining every edge to a common vertex makes the internal edges cancel.
A singular fan or unresolved comparison with half the surface can use
the polar integral.

### Bounded edge integration

Following the separation of angle and correction in
[Karney, section 6](https://arxiv.org/pdf/1109.4448), use the auxiliary
sphere relations `dα = z dω`, `dλ = w dω` and
`dω/dσ = sin α₀ / (1 − z²)`. Define

```text
x = z²                 p = e²/c²
G(x) = w(z) H(z)/z     G(0) = c²     G(1) = H(1)
K(x) = (G(1) − G(x)) / (1 − x)
−∫ H(z) dλ = −H(1) Δα + sin α₀ ∫ z K(z²) dσ
```

The last equation removes the apparent pole singularity. A longitude
jump on a meridian contributes `−H(±1) Δλ` at the pole.

Both forward headings of a non-meridional shortest arc lie in the same
east or west half-plane. Reflect them east and write their unrounded
tangent components at a common scale as `(Eᵢ,Nᵢ)`. The half-angle identity

```text
tan((α₁−α₂)/2) = (N₂−N₁)/(E₁+E₂) = (E₁−E₂)/(N₁+N₂)
```

lets one arctangent resolve a small heading change directly. The
first denominator is positive. Use the second form only when its
denominator is proven larger in magnitude, normalising its sign.
Restore the longitude sign after doubling the angle.

Differentiate `G` to obtain `G + 2x(1 + p x) G′ = c²(1 + p x)²`.
For `G(x) = Σ gⱼ xʲ` this yields

```text
g₀ = c²      g₁ = 2e²/3      g₂ = −e² p/15
gⱼ = −2(j − 1) p gⱼ₋₁ / (2j + 1)     j ≥ 3
```

Recover the primitive as `H(z) = z G(z²)/w(z)`. For the correction,
each retained `gⱼ` with `j ≥ 1` contributes `gⱼ (1 + x + … + xʲ⁻¹)` to
`K`. Cache the suffix sums at each working precision. Since
`z = cos α₀ sin σ`, integration by parts gives the odd moments

```text
Pⱼ = ∫ z^(2j+1) dσ        z′ = cos β cos α
(2j+1) Pⱼ = 2j cos²α₀ Pⱼ₋₁ + x₁ʲ z′₁ − x₂ʲ z′₂
```

The term with `Pⱼ₋₁` vanishes for `j = 0`. This requires only the two
endpoint latitudes and tangents. Use degree `N = floor(bits/4) + 1`.
After degree two the coefficient ratio in magnitude is bounded by
`q = 0.042` over the whole flattening range. On `0 ≤ x ≤ 1`, the tail
of `G` is at most `|g_N| q/(1−q) < |g_N|` for nonzero flattening.
For `K` the omitted terms have bound

```text
|g_N| Σ_{k≥1} (N+k) q^k ≤ (N+1) |g_N|.
```

The correction integrates `z K(z²)`. Since
`z(σ₁+t) = z₁ cos t + z′₁ sin t`, multiply the tail bound by
`min(1, |z₁| + |z′₁|)` and by π for the maximum auxiliary arc span
before applying `sin α₀`. All bounds are rounded outwards. The correction
vanishes at zero flattening.

### An established area identity

The correction function `K` in [bounded edge integration](#bounded-edge-integration)
is already present in [Karney (2024a), equations (21)–(24)](https://doi.org/10.1007/s00190-023-01813-2).
Write `T` for Karney's function `t`, `x = z²`, `c = 1−f` and `p = e²/c²`.
Integrating `H′(z) = c √(1+p z²)` and substituting in `G = w H/z` gives

```text
T(y) = y + √(1+y) asinh(√y)/√y
G(x) = c² (1 + T(p x))/2
K(x) = (G(1) − G(x))/(1−x) = (e²/2) (T(p) − T(p x))/(p − p x).
```

For negative y use `asin(√(−y))/√(−y)` in place of the hyperbolic
ratio. Take `T(0) = 1` and use the derivative at equal arguments.
This establishes the equivalence algebraically.

### Small rings in geodetic coordinates

A ring whose vertices satisfy `|φ| ≤ 60°` and whose spans in latitude
and unwrapped longitude are each at most 0.0004° has zero winding.
Subtract the value of `H` at the southernmost vertex throughout that
ring. This changes the integral by a constant times `Σ Δλ = 0`.
Each ring can have its own origin.

In this section let `u = sin φ`. Express the same primitive in the
geodetic coordinate as `H(sin β(φ))`, abbreviated to `H` below.
From the metric, `dH/dφ = M P` and `dP/dφ = −u M`. Hence
`dH/du = c²/(1−e² u²)²`.

Put `L = Δλ`, `X = Δφ` and `r = hypot(L,X) < 10⁻⁵` in radians.
A meridian contributes zero. Otherwise set `λ(t) = λ₁+t L` for
`0 ≤ t ≤ 1`. In the following local calculation use `a₁ = u/P`,
`b₁ = cos φ/M`, `U = M φ′` and `V = P L`. Primes denote derivatives in
`t`. By Clairaut's relation, the speed is proportional to `P²`.
Changing the meridional geodesic equation from arc length to `t` thus
adds `2(P′/P) U` to the acceleration. This gives

```text
U′ = −a₁(V² + 2U²)      V′ = −a₁ U V      u′ = b₁ U
H′ = P U                H″ = −u (V² + 3U²) = −K.
```

Twice integrating by parts gives the mean of `H` as
`(H₁+H₂)/2 + ∫₀¹ t(1−t) K(t) dt / 2`. The weight integrates to
`1/12`. Approximate `K` at the midpoint using `m = (u₁+u₂)/2`,
evaluating `M` and `P` as functions of latitude sine. The resulting
edge contribution in units of `a²` is

```text
−L [(H₁ + H₂)/2 + m (P(m)² L² + 3 M(m)² X²)/12 ± 4(L² + X²)²].
```

#### Remainder of the endpoint rule

Linear interpolation in the two angles bounds the shortest length in
units of `a` by `1.05r`. The latitude stays within `1.1r` of either
endpoint and `P > 0.47`. The derivative of `P` in normalised arc length
has magnitude at most one. The ratio of maximum to minimum `P` is
therefore at most `1 + 1.05r/0.47`. Since speed is proportional to `P²`,
the maximum speed is at most `1.06r`.

Use |a₁| < 2, |b₁| ≤ 1.05, |d log M/dφ| < 0.065, |M_φφ| < 0.2,
|M_u| < 0.14, |(P²)_u| < 2.3. These follow by differentiating M and P
above with W ≥ 0.959. In particular |a₁′| ≤ (1.05/0.47 + 1/0.47²)1.06r
< 7.3r and |b₁′| ≤ (1+0.065)1.06r/0.96² < 1.3r. The preceding system,
using |UV| ≤ (U²+V²)/2, then gives

```text
|U′| < 4.5r²            |V′| < 1.13r²          |u′| < 1.12r
|U″| < 61r³             |V″| < 17r³            |u″| < 6.2r².
```

For A = V² + 3U², product differentiation yields |A| < 3.38r²,
|A′| < 31.1r³, |A″| < 549r⁴ and |K″| < 650r⁴. Symmetry of the
weight makes the linear term of K vanish, so the error from replacing
K by K(1/2) in the integral is at most 650r⁴/480.

At t = 1/2, the midpoint value satisfies |uₘ − m| ≤ 6.2r²/8.
Write an asterisk for evaluation at the midpoint.

```text
|U* − M(m) X| ≤ (61/24 + 0.2/24 + 0.14/8) r³ < 2.59r³.
```

The first term compares the midpoint value of `U` with `∫₀¹ U dt`.
The latter integral equals `∫φ₁^φ₂ M dφ` even for a latitude turn.
The second term is the midpoint error on that integral. The last
uses |sin((φ₁+φ₂)/2) − m| ≤ X²/8. Therefore

```text
|K* − m(P(m)² L² + 3M(m)² X²)|
   ≤ [0.775·3.38 + 2.3·0.775 + 3·2.11·2.59] r⁴ < 21r⁴.
```

The total error in the mean is below (650/480 + 21/12) r⁴ < 4r⁴.

For a centred primitive, let `φ₀` be the latitude of its origin and
`Δφ = φ − φ₀`. Compute the difference in latitude sines as
`du = sin(Δφ) [cos φ₀ − sin φ₀ sin(Δφ)/(1 + cos(Δφ))]`.
The density `g(u) = c²/W²` has fourth derivative

```text
g⁽⁴⁾(u) = c² [72(e²)²/W⁴ + 1152(e²)³ u²/W⁵ + 1920(e²)⁴ u⁴/W⁶].
```

Its magnitude is below 0.27. Simpson's rule for the mean density
therefore costs at most `0.27 |du|⁴ / 2880 < |du|⁴ / 1000`. Multiply
by `du` and propagate the complete interval through the directed sum.

### Short edges in larger boundaries

When the centred sum is unavailable or inconclusive on a nonspherical
body, [choose the formula per edge](../src/geodesic/area.rs). The same
curvature bound applies whenever both endpoint latitudes are within
±60° and the absolute latitude and wrapped longitude differences are
each at most 0.0004°. The diagonal stays below 10⁻⁵ radians even after
allowing for rounding in these screens. Use both parts of the longitude
difference in the integral. Meridians still contribute zero.

The eligible edges need not form a closed path. Use the same equatorial
origin as the general integral on every edge. With geodetic sine
`u = sin φ`, `c = 1 − f` and `q = f(2 − f) u²`, integrate the density
`c²/(1 − q)²` from zero to u by expanding in powers of the latitude sine.
The [unshifted primitive](../src/geodesic/local/area.rs) is

```text
H(u) = c² u Σ_{k≥0} [(k+1)/(2k+1)] qᵏ.
```

Since `|q| < 0.03031`, truncating after degree 14 in q leaves less
than `0.03031¹⁵/(1 − 0.03031) < 10⁻²²` inside the sum. Carry this bound,
the curvature remainder and rounding errors into the common directed
sum. All edge methods share the integer longitude turns and polar anchor.

### Regional edges on spheroids

For edges with endpoint latitudes within ±60° and spans up to 4° in
latitude and wrapped longitude, the
[regional formula](../src/geodesic/local/area/regional.rs) evaluates the
spherical angle directly, avoiding a solve for the endpoint bearings.
Evaluate both directions eastwards and restore the sign afterwards so
reversal uses the same scalar longitude proposal.

Let `L` be the target longitude difference in radians, `t` the trial
auxiliary longitude difference and `θ` the auxiliary arc length. Use the
reduced latitudes `βᵢ`, `z = sin β` and the functions `w, H, G, K` from
[bounded edge integration](#bounded-edge-integration). With `dⱼ` and
`kⱼ` the power coefficients of `Dₐ(z²) = (1−w(z))/(1−z²)` and `K(z²)`,
the longitude residual and trial area are

```text
m = (z₁+z₂)/2                         B = cos β₁ cos β₂
g₀ = sin²((β₂−β₁)/2)                  g = g₀ + B sin²(t/2) = sin²(θ/2)
y = B sin t / (1−g)                   Wⱼ = (1−g) ∫ zʲ dσ / sin θ
x = m sin t / [(1−g₀)(1+cos t)]
F = t − L − y Σ dⱼ W₂ⱼ
A = −2 H(1) atan(x) + y Σ kⱼ W₂ⱼ₊₁.
```

The spherical term follows from the [half-angle identity](https://arxiv.org/pdf/1109.4448)
in Karney's equation (64). In fact `x = tan(Δα/2)` because
`m/(1−g₀) = sin((β₁+β₂)/2)/cos((β₂−β₁)/2)`. Also
`y Wⱼ = sin α₀ ∫ zʲ dσ`. The longitude correction therefore uses the
even moments and the regular area correction the odd moments.

#### Shared moment recurrence

Write `P = z₁`, `Q = z₂`, `n = (Q−P)/2`, `l = 1−g`. At the midpoint
of the arc the height and its derivative in `σ` are `m/√l` and `n/√g`.
Since `z″ = −z`, the squared amplitude `C = z² + z′² = m²/l + n²/g`
is constant. Integrate `(zʲ⁻¹ z′)′ = (j−1) C zʲ⁻² − j zʲ` using the
endpoint derivatives `(Q−P cos θ)/sin θ` and `(Q cos θ−P)/sin θ`.
Combining the boundary terms gives

```text
W₀ = l θ/sin θ        W₁ = m
j Wⱼ = (j−1) C Wⱼ₋₂ + Sⱼ − (n²/g) Tⱼ₋₁             j ≥ 2
Sⱼ = (Pʲ+Qʲ)/2        Tⱼ = (Qʲ−Pʲ)/(Q−P)
S₁ = m                T₁ = 1
Sⱼ = m Sⱼ₋₁ + n² Tⱼ₋₁         Tⱼ = Sⱼ₋₁ + m Tⱼ₋₁.
```

The last recurrence gives the continuous limit `Tⱼ = j Pʲ⁻¹` even at
`Q = P`. Require `g > 0` and form `1−cos t = sin²t/(1+cos t)` so
division by a small `g` does not amplify an absolute cosine error.

#### Regional series bounds

Let `wᵢ` and `gᵢ` be coefficients of `w` and `G` in powers of `z²`.
Here `gᵢ` is a coefficient, independent of the angle variable `g`.
The binomial recurrence is `w₀ = c`, `wᵢ = wᵢ₋₁ p (3−2i)/(2i)`,
where `p = e²/c²`. Each `dⱼ` is the sum of `wᵢ` for `i > j` since
`w(1) = 1`. The same suffix sum of `gᵢ` gives `kⱼ`.

After factoring out `pⁱ`, both coefficient magnitudes decrease for
`i ≥ 11`. The recurrences at 11 give upper bounds 0.00817 and 0.00612,
respectively. Also `|Wⱼ| ≤ (1−g) θ/sin θ = (θ/2) cot(θ/2) ≤ 1`.
Thus truncating at `N ≥ 10` costs at most
`Σ_{i>N} 0.01 i |p|ⁱ ≤ 0.02 (N+1) |p|^(N+1)` for either moment sum
or `H(1)`. Use `N = 10` for `|p| < 0.007` and 16 otherwise. The
bound is then below `2 × 10⁻²⁴`.

Require `|t| ≤ 0.075`, `g ≤ 0.004` and `|x| ≤ 0.04`. The series of
`θ/sin θ` in `g` starts at one with coefficient ratio `2j/(2j+1)`.
Its tail after degree 10 is below `0.004¹¹/(1−0.004) < 5 × 10⁻²⁷`.
For `atan(x)/x` through degree seven in `x²` the alternating tail
is at most `0.04¹⁶/17 < 3 × 10⁻²⁴`.

#### Rescaling the trial area

If the trial longitude `L+F` is positive, the ratio `A/(L+F)` is
a weighted mean of `−H`. Factoring out the known span `L` removes
the leading effect of the longitude error. The remaining task is to
bound how much the mean changes with the shape of the arc.

Use the [normalised chord](#uniqueness-of-the-interior-root) with
`v ∈ [0,1]`, `U = 4v(1−v)`, squared norm `D = 1−g U` and unnormalised
height `Z = (1−v) z₁+v z₂`. Then `z = Z/√D` and `P = D−Z²` is the
squared horizontal component. Write `⟨·⟩` for the mean in `v`.
From `dω/dv = B sin t / P`,

```text
F(t) = t − L − e² B sin t C(g)         C(g) = ⟨1/[D(1+w)]⟩
A/(L+F) = −R(g)                        R(g) = ⟨w H/P⟩ / ⟨w/P⟩.
```

On `|t| ≤ 0.08` the latitude constraints give `|zᵢ| < .871`,
`|β₂−β₁| < 1.021 × .070` and `g < .003`. Thus `D > .997`,
`P > .237`, `|z| < .874` and `.979 < w < 1.021`. Differentiating
the integrand in `C` gives

```text
C′(g) = ⟨U/[D²(1+w)] · (1 − e² z²/[2w(1+w)])⟩.
```

Consequently `|C| < .52`, `|C′| < .54`, and
`|F′(t)−1| ≤ .041(.52 + .08² × .54/2) < .022`. For a residual
bound `|F| ≤ r ≤ 10⁻⁶` the exact root `t*` lies within `r/.978` of
`t`, inside the interval just analysed. Its length is below
`1.021 × 2 asin √.003 < .12`, so it is [uniquely shortest](#validating-and-excluding-short-edges).

Let `ν` be the probability measure proportional to `w/P` on the chord.
Differentiating the quotient for `R` gives

```text
dR/dg = E_ν[w ∂z/∂g] + Cov_ν(H, ∂ log(w/P)/∂g)
∂z/∂g = U z/(2D)       ∂ log(w/P)/∂g = U [1/P + e² z²/(2D w²)].
```

The first integrand has magnitude below .449. The logarithmic
derivative lies in `[0,4.25]`. Since `|z−Z| < .00176` and
`|n| < .03575`, the range of `H` is below .077. A variable's standard
deviation is at most half its range, by centring at the midpoint.
Cauchy–Schwarz therefore bounds the covariance by `.077 × 4.25/4`,
giving `|dR/dg| < .532`. Finally `dg/dt = B sin t/2`, so

```text
|g(t*)−g(t)| ≤ B (|t|+1.1r) r/(2 × .978)
|−L R(g(t*)) − A L/(L+F)| ≤ .28 |L| B (|t|+1.1r) r.
```

Add this bound to arithmetic and series errors. If a denominator or
other condition cannot be established, use the general integral.

### Selecting the area

Sum all directed contributions first, including the boundaries of
holes. For a region with boundary, the selected area `A` is the
representative of the sum modulo `S` in `(0,S)`. Empty and full
coverage are separate cases. Reduce only when the whole enclosure
lies strictly between adjacent multiples of `S`. Check the error on
the excluded side as well. When the magnitude can reach `S/2`, require
both endpoints to round to the same number at the output scale.

Requiring unique rounding for large areas prevents a hole from
increasing the returned area. If scaling a rounded endpoint into the
subnormal range produces a tie, use the original endpoint to decide
which neighbour is closer.

The smaller signed area is `A` below half and `A−S` above half. The
orientation test treats values within `8 ε (S/2)` of half as a
hemisphere, but the signed area still requires the actual sign of
`D = A−S/2`. If direct comparison is inconclusive, compute `D`
without first rounding either large term.

Let `w` count signed longitude turns. Sum the nonpolar terms
`−a² ∫ H(z) dλ` into `R`. For changes of longitude at a pole, add
`−sign(φ_pole) Δλ` in degrees to `J`. A full 360° turn at either pole
contributes half a surface in magnitude. The north anchor therefore gives

```text
D = R + S [360 (w − 1) + J − 720 k] / 720.
```

Remove even multiples of 360° before scaling. A midpoint estimate
proposes the remaining integer `k`. Require the entire interval for
`D` to lie strictly inside `(−S/2, S/2)`, which proves the representative
is unique. For one eastward circuit with no pole crossings, the
bracket vanishes exactly and the comparison uses the unshifted `R`.

Use symmetry before evaluating the edge integrals. On a validated
shortest arc with opposite endpoint latitudes a half-turn about the
equatorial midpoint exchanges the endpoints and the integral is zero.
Reflection across the equator and reversing traversal each negate an
edge integral. Swapping the latitudes at fixed longitude difference
preserves it by reflection in the middle meridian followed by reversal.
Group equivalent edges using the exact latitudes and both parts of the
longitude difference. Cancel opposite contributions before evaluating
the remaining terms.

An exact zero interval for `D` proves equality. On a sphere the final
retry can also prove that every vertex lies in the same plane through
the centre using [exact great-circle incidence](#incidence-and-coincidence).
A validated simple chain of unique shortest arcs in that plane traces
the full great circle once.

Only at proven equality does the sign of the polar sum choose between
`+S/2` and `−S/2`. Use the North Pole as anchor unless every vertex
lies strictly south of the equator. Reversal negates the sum. If neither
equality nor a strict sign is established, the comparison is unresolved.

### Equal-latitude edges near a pole

An independent formula is available for a short edge between two
vertices at the same latitude close to one pole. Write `u` for
physical distance from the rotation axis and `x = (u/a)²`. The
vertical coordinate is `±b √(1−x)`, so the surface metric is
`F(x)² du² + u² dλ²` with `F(x) = √((1−e²x)/(1−x))`.
Let `u₀` be the closest approach to the axis. Set `u = u₀ sec t`,
where `t` runs from 0 to `T` at the vertex. By Clairaut's relation
`u sin α = u₀` for increasing longitude, giving `dλ = F(x) dt`.
The area element is `u F(x) du dλ`. Integrating from the pole to
the edge and including both halves gives, for `Z < 10⁻⁵`,

```text
Z = cos²φ / (1 − e² sin²φ)        x(t) = Z cos²T sec²t
|Δλ| / 2 = ∫₀ᵀ F(x(t)) dt
wedge area = a² ∫₀ᵀ G(x(t)) dt    G(x) = F(x) ∫₀ˣ F(v) dv
```

Apply the longitude sign at the North Pole, reverse it at the South
Pole and assign zero to a meridian through the pole. Integrate the
series through degree `N` with moments `Mⱼ = ∫₀ᵀ x(t)^j dt`.
Integration by parts for even powers of the secant gives

```text
M₀ = T
(2j − 1) Mⱼ = Z^j sin T cos T + (2j − 2) Z cos²T Mⱼ₋₁
```

Coefficient bounds `|Fⱼ| ≤ 2` and `|Gⱼ| ≤ 4j` follow by expanding
`F = (1 − e²x)(1 − e²x)^(−1/2)(1 − x)^(−1/2)` and multiplying series.
Add tails `2T Z^(N+1)/(1 − Z)` and `4T (N+1) Z^(N+1)/(1 − Z)²`
respectively before scaling. Bound the error in `T` by the angular
residual including its tail divided by `1 − 4Z/(1 − Z)²`. This lower
slope bound follows from `Mⱼ′ = Z^j − 2j tan(T) Mⱼ` and
`tan(T) Mⱼ ≤ Z^(j−1) tan(T) M₁ ≤ Z^j` for `j ≥ 1`. Evaluate the area
over the resulting interval for `T`.

## Predicates and constructed geometries

A segment is the finite, unique shortest path between distinct
endpoints. A predicate can decide whether two arcs meet without
constructing their intersection. This distinction matters when the
intersection is extremely close to an endpoint or when a length in
the output unit would overflow.

### Validating and excluding short edges

The injectivity radius is the distance up to which every geodesic
from any point is uniquely shortest. The [principal radius bounds](#metric-and-curvature)
give Gaussian curvature at most `1/0.96²` in units of `a`.
On this compact, even-dimensional, positively curved surface,
[Klingenberg's estimate, Abresch and Meyer, theorem 1.5](https://library.slmath.org/books/Book30/files/abresch.pdf#page=5)
gives an injectivity radius of at least `0.96π > 2.9`. Thus any path
of length below `2.9` proves uniqueness of the shortest route between
its endpoints. The path used for the upper bound can be much simpler
than the geodesic.

Interpolate geodetic latitude and unwrapped longitude linearly. An upper
bound on the shortest length is `0.019 hypot(Δφ, h Δλ)` for angles in
degrees, since `1.05 π/180 < 0.019`. Use `h = 1` across the equator.
In one hemisphere cap it by `0.018 (90 − min |φ|)`, which bounds the
largest cosine. The implementation adds 16 binary64 epsilons. If this
bound reaches 2.9, solve the inverse and check for ambiguity as usual.

For [ring queries](../src/ring.rs) bound each component of the surface
normal along the entire arc. Let `p(s)` be the unit-speed geodesic,
`v = diag(1,1,(1−f)^−2) p` and `n = v/|v|`. Then `|p″| < 1.05`,
`|v| ≥ 1/1.02`, `|v′| < 1.05` and `|v″| < 1.05²`. Differentiating
the normalisation gives

```text
|n″| ≤ |v″|/|v| + 3 (|v′|/|v|)² < 8.
```

Linear interpolation of each component has error at most `8 L²/8` for
length bound `L`. Around the midpoint of the endpoint normals take the
smaller of half the component difference plus `L²` and `L/1.92` from
the principal radius bound. Add 192 epsilons for endpoint enclosures,
rounding and contact tolerance. If an endpoint normal is too uncertain,
disable pruning. Only disjoint boxes can exclude a pair.

### Incidence and coincidence

By Clairaut's relation a non-meridional arc is a graph of latitude
over unwrapped longitude. A unique shortest such arc spans less than
180° by the [opposite-meridian argument](#limits-on-a-shortest-path).
Keep both parts of the longitude difference to detect equality with
180°. For a meridian use latitude intervals, split at a pole if needed.

Compare two graphs at the ends of their common longitude interval.
At each limit one graph supplies a stored endpoint. To compare it to
the second arc, start at the nearer end of that arc in longitude.
The query meridian lies at most 90° away. On this side of the cut
locus the initial heading varies monotonically with target latitude.
Two distinct targets could share a heading only if one geodesic
visited that longitude twice. Thus the sign of the determinant of the
two initial tangent vectors gives the ordering.

Two distinct common points force the portion between them to be the
same unique shortest path. The geodesic equation then forces the same
continuation. Hence a change in strict order gives one crossing and
the same strict order excludes a crossing. Equality at one limit only
gives a touch, and equality at both ends of a positive span gives a
shared interval. If the common interval is a singleton, compare the
positions there directly.

Use identities for shared positions, meridians, the equator and
equatorial midpoints fixed by half-turn symmetry. On a sphere there
is also an [exact coplanarity check](../src/sphere.rs) when a tangent
determinant straddles zero. Every binary64 angle is an integer multiple
of 2⁻¹⁰⁷⁴ degrees. Expand the Cartesian determinant in powers of the
corresponding root of unity. There are only 48 terms. By the
[cyclotomic polynomial identities in Conrad, §5](https://kconrad.math.uconn.edu/blurbs/galoistheory/cyclotomic.pdf#page=9),
with D = 12 × 2¹⁰⁷⁴ the minimal polynomial is Φ₃₀(xᴰ).
Group exponents by residue modulo D and reduce each group modulo
Φ₃₀. All remainders must vanish to establish coplanarity. Elsewhere
an unresolved determinant requires refinement or a precision error.

### Comparing short graphs and headings

For adjacent geodetic longitude spans `L, R` around a query and
corresponding auxiliary spans `l, r`, we have
`dλ/dω = √(1 − e² cos²β)` between 0.9799 and 1.0201. On the auxiliary
great circle, `tan β` interpolates with sine weights. Since
`tan β = (1−f) tan φ`, the same holds for geodetic latitude. Let
`p` be the query latitude, `a, b` the west and east endpoint latitudes.
The sign of the following expression compares the query with the arc.

```text
cos²p [tan p sin(l+r) − tan a sin r − tan b sin l]
  = sin(p−a) cos p / cos a sin r + sin(p−b) cos p / cos b sin l
    − 4 sin p cos p sin(l/2) sin(r/2) sin((l+r)/2).
```

For a span of at most 20° and both latitude differences at most 20°,
bound each term in square degrees. For the first term multiply
`(p−a) R` by `cos p / cos a` and by
`sinc(p−a) sinc(r) r/R`. The latter factor lies between 0.94 and
1.021. The cosine ratio lies between 1 and `(90−|p|)/(90−|a|)` by
monotonicity of sinc on the polar distances. Apply the same bounds
to the second term. The subtracted term has the sign of `p`, with
magnitude at most `π L R (L+R)/(720 · 0.9799³)`.

Use the wider factors 0.92 and 1.03, and 0.005 for the last coefficient.
The slack exceeds 0.8% of each nonzero term's bound. Rounding in the
products, differences, ratio and final additions costs less than 32
binary64 epsilons times the sum of their magnitudes for normal results.
No nonpolar stored latitude is within 2⁻⁴⁶ degrees of a pole, so even
amplified subnormal errors are below the additional 10⁻²⁰⁰ guard.
Only strict separation decides the sign. All other cases use the
unrounded tangent test.

At a nonpolar vertex order outgoing directions clockwise in four groups
starting at north, then eastgoing, south and westgoing. Within one
half-plane compare heights at the far end of the common longitude
interval, reversing the order for westgoing arcs. Two unique shortest
geodesics with a common start cannot meet again without coinciding.
Three distinct directions are in clockwise cyclic order exactly when
there is one descent around the cycle. An unresolved order, tie or polar
vertex goes back to the determinant of the three unit tangents.

### Proximity

Use `τ = 64 ε` in radius units for segment contact and boundary
membership. Proximity does not identify graph vertices. Two points
closer than `τ` can still delimit a positive-length shared interval.

Suppose a shortest connector between two disjoint closed arcs meets
the interior of each. It is perpendicular to both. A parallel unit
normal field along the connector is tangent to both arcs at its ends.
Move the ends along those arcs. The geodesic boundary terms in the
second variation vanish, as does the derivative of the parallel field.
What remains is the negative integral of Gaussian curvature, strictly
negative here. This contradicts minimality. Thus it suffices to check
each endpoint against the opposite arc. See
[Petersen and Wilhelm, theorem 2](https://doi.org/10.4153/CMB-2003-013-4).

For a point `Q` and an arc of length `L` starting at `A`, set
`t = min(distance(A,Q), L)`. By the reverse triangle inequality any
station within `τ` of `Q` lies in `[t−τ,t+τ] ∩ [0,L]`. Project onto
the Cartesian tangent at `t` and clamp to this interval. The curvature
is at most `1/0.96`, so the tangent remainder is at most `0.53 τ²`.
For a chord of length `d ≤ τ`, dividing the vertical coordinate by
`c` gives a chord on the unit sphere of length at most `d/0.98`.
Mapping the corresponding great-circle arc back gives a surface path
of length at most `1.02 × 2 asin(d/1.96) < 2τ`. The same curvature
bound now limits the arc-to-chord difference by `0.53 (2τ)²`.
Widen the tangent distance by `4τ²` and refine if the comparison with
`τ` remains unresolved.

### Constructing crossings

Once an interior crossing is proved, consider how the two coordinates
can be certified. A binary64 interval has to collapse to a singleton
to round uniquely to binary64. If either edge has both endpoints in
the same open hemisphere, the crossing latitude cannot be fixed to
zero. A shortest arc cannot leave and re-enter that hemisphere, since
reflecting the excursion across the equator would violate uniqueness.
Request the double-double pass immediately in this case. Otherwise
allow the exact equatorial identities to succeed on the first pass.
The required coordinate accuracy is the same in both cases.

For a proven crossing of an equal-latitude arc and the meridian
bisecting its longitude span, reflection swaps the endpoints. The
unique shortest arc therefore meets the meridian at its vertex. Check
equality of both parts of the longitude differences and require each
half to be at most 89°. Clairaut gives
`cos βᵥ = cos β₁ |sin α₁|` and
`|sin βᵥ| = hypot(sin β₁, cos β₁ cos α₁)`. Preserve the hemisphere
and require unique rounding. The directions of the meridian and the
graph determine which side the second edge enters.

For a general crossing, seek stations (distances from the respective
starts) where the two Cartesian positions coincide. Propose auxiliary
arc parameters `σ`. One line evaluation gives the station `ℓ = c ΔI₁`,
speed `dℓ/dσ = c D` and longitude drift together. Advance a trial
by `Δℓ/(dℓ/dσ)`, clamped to [0, 1.03 times the normalised edge length]. This
avoids inverting distance at every trial. Keep the Newton inclusion,
projection and ordering in the original physical stations. If the
iteration fails, retry with distance as the trial parameter. Shallow
crossings and intersections close to an endpoint can converge from
only one of the two sequences of trials.

Evaluate Cartesian positions and unit tangents by rotating the auxiliary
great circle, subtracting the longitude drift and multiplying its vertical
coordinate by 1 − f. This works at the poles. As in
[Karney's geodesic intersections](https://arxiv.org/pdf/2308.00495),
a great-circle approximation helps generate candidates on long arcs.

The derivative of the difference in positions has two columns, the
first tangent and the negative of the second. To obtain a square
system, the [crossing solver](../src/geodesic/topology.rs) keeps the
two rows with the largest estimated absolute determinant. The omitted
coordinates must stay on the same side of zero in the search box,
making the projection injective on that part of the ellipsoid.
Over a box of radius r each component of either tangent varies by at
most 1.05 r by the curvature bound. For the projected difference `F`,
trial pair `x` and box `W`, enclose the Jacobian in `J(W)`. Require
every matrix in that interval to be nonsingular and the Newton image
`x − J(W)⁻¹ F(x)` strictly inside the box and both parent arcs.
The [interval Newton theorem](https://doi.org/10.1137/1.9780898717716.ch8)
then gives a unique zero there. Enclose the new
vertex with the tangent remainder and check coordinate rounding.

### Regions, overlay and buffers

A simple directed ring has its interior on the left. For a point off
the boundary, each transverse crossing toggles membership. To determine
the starting side, suppose there are no polar vertices and the unwrapped
longitude span is below 179.999°. Every edge lies in this strip since
it is a graph or meridian. The complement of the strip is connected
and occupies more than half the surface, so the side confined to the
strip must be smaller.

Unroll longitudes relative to the first vertex. At a westernmost vertex
compare the outgoing direction with the reverse incoming direction.
The smaller side lies to the left if the outgoing ray comes later
clockwise in the eastern half-plane, including its bounding meridians.
The South Pole is selected exactly for clockwise rings. The
[normal bounds](#validating-and-excluding-short-edges) can place an
edge above or below the query before a direct graph comparison.

From that pole count crossings along the query meridian. Taking a
limit from the east includes each edge's western end, excludes its
eastern end and ignores meridian edges. Outside this case one can
start at a vertex. The sector clockwise from the reverse incoming
tangent to the outgoing tangent is inside. A ray hitting another
vertex or following an edge needs a different start or a waypoint.

For several rings, reject crossings and shared arcs. At isolated
contacts both rays of one ring must remain on the same side of the
other. On each boundary away from contacts, count how many other
directed interiors contain it. A consistent region requires a common
count `k`. Crossing any edge into its left side increases coverage
from `k` to `k+1`. Since every face meets a boundary, these two levels
classify every face when there are edges.

An overlay splits edges at all contacts and applies the Boolean
operation on both sides of each fragment. Keep only changes of state,
oriented with the selected side on the left. Compare split stations on
the original arcs when rounded coordinates do not determine the order.
Check membership from both ends, preserve the geodesic branch near the
cut and verify cyclic tangent order at new and affected old junctions.
Changing that order by rounding can exchange a sliver with nearly the
whole surface.

For a buffer, each radial offset has to be a shortest path along the
requested initial heading. This check is independent of how closely
the sampled polygon approximates a circle or corridor.

For radius below `2.9 a`, the exact offset is already the shortest
path by the [cut bound](#validating-and-excluding-short-edges).
Moving both coordinates by at most 10⁻¹³ degrees changes the distance
by at most `1.05 a · 2 · 10⁻¹³ π/180 < 4 × 10⁻¹⁵ a`, well within
`64 ε a`. Reject an offset rounded back onto the origin. This removes
a second inverse per vertex. For longer offsets check the auxiliary
half-turn limit and the distance to each rounded vertex separately.
On prolate bodies also check the opposite meridian or the first
conjugate point for meridional travel.
