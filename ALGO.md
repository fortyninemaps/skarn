# Skarn's spheroidal geometry algorithms

For a tour of the current implementation, start with
[How Skarn works](docs/algorithms.md) and [Precision and error](docs/precision.md).
The [Python and Rust API](docs/api.md) describes the public operations.
These notes collect the detailed derivations, experiments and implementation
plans, including earlier approaches.

**Design and implementation plan.** Skarn implements the geometry in Rust.
GeographicLib serves as a test reference. The first priority is to
detect when numerical uncertainty could change an answer, especially a
choice of path, side or topology. Improving the number of cases we can
resolve comes next.

**Recommendation.** Build a checked reference calculation first. Solve
geodesics on the auxiliary sphere and measure areas on the authalic
(equal-area) sphere. Start with the polar band in issue 002. It exercises
the decision to accept, retry or report insufficient precision.
Keep the common case fast by accepting binary64 results as soon as their
error bounds settle the question.

See [CITATIONS.md](CITATIONS.md) for the published algorithms and
theorems used in the Rust implementation.

Jump to the [implementation plan](#implementation-plan),
[point query API](#api-decisions-before-switching-callers),
[precision rules](#when-can-skarn-give-an-answer),
[short arcs](#short-arcs-for-point-queries),
[geodesic experiments](#geodesic-experiments),
[polar experiment](#polar-experiment),
[finite arcs](#finite-arcs-and-issue-003) or
[potentially new analytical results](#potentially-new-analytical-results).

## What the kernel must support

Keep the [public geometry model](docs/api.md). Points use geodetic longitude
and latitude in degrees. A spheroid has equatorial radius `a`, polar radius
`b = a(1 − f)` and flattening `−0.02 ≤ f ≤ 0.02`. The unit of `a` sets the
length unit, and areas use its square. WGS84 uses metres. Support
spheres, oblate and prolate bodies throughout. Geometries own immutable
coordinates. The chosen spheroid supplies the metric at query time.

| Algorithm | Required results and invariants | Current callers |
| --- | --- | --- |
| Coordinate and spheroid arithmetic | Wrap longitudes and azimuths, preserve tiny angular residuals, handle the two poles and compute total surface area. A pole has one position but its longitude defines the bearing frame. | [Point and Spheroid](src/lib.rs), [area](src/ring.rs) |
| Inverse geodesic | Compute the shortest distance and, for a unique path, both forward azimuths. Distinguish coincident positions, a proven tie and insufficient precision. | [Point queries](src/geodesic/mod.rs), [segments](src/segment.rs) |
| Direct geodesic and position along a line | Given a start, azimuth and distance, return the destination and tangent. Preserve full travel through poles, date lines and multiple turns. Subdivide a selected path without changing branches. | [Walk](src/geodesic/line.rs), [bisection](src/segment.rs), [buffers](src/buffer.rs) |
| Geodesic derivatives and accumulation | Reduced length measures transverse displacement per radian of initial heading change. Geodesic scales measure separation of initially parallel paths. Accumulate lengths and signed areas with error information. | [Lengths and perimeters](src/geodesic/length.rs), [area](src/ring.rs), inverse solver |
| Finite segment relations | Locate a point on a bounded arc. Distinguish disjoint arcs, a touch, a transverse crossing and a shared interval. Return positions along both arcs for splitting. Preserve order along the first line for overlap. | [Predicates](src/segment.rs), [overlap and overlay](src/overlay.rs) |
| Ring and region validity | Check distinct vertices, implicit closure, unique shortest edges, retracing, self-contact, and consistency between components and holes on this spheroid. | [Preparation](src/ring.rs) |
| Directed area and membership | Measure the smaller signed side and the selected interior. Left is inside. Reversal selects the complement, including at equal halves. Separate boundary from strict interior for `contains` and `covers`. | [Rings and regions](src/ring.rs) |
| Boolean operations | Split true intersections, classify each side, trace oriented cycles and keep area only. Support union, intersection, difference and symmetric difference, including holes, disconnected components, empty and full coverage. | [Overlay](src/overlay.rs) |
| Buffers | Approximate discs and round-ended corridors with geodesic edges. Handle loops, bends, retracing, wide offsets and the shortest-path limit. Distinguish sampling error from arithmetic error. | [Buffer construction](src/buffer.rs) |

At the start of the migration `geographiclib-rs` supplied spheroid
coefficients, direct and inverse solves, reduced length, surface area and
polygon area. Skarn already owned the segment, topology and buffer logic
and a local area integrator. The planned convex
hull needs a separate definition for inputs spanning a hemisphere or more.

## When can Skarn give an answer?

Treat the stored binary coordinates and spheroid parameters as the input,
including their exact small differences. More arithmetic precision cannot
recover information already lost when coordinates were rounded. For a
constructed geometry distinguish two questions. Did the construction keep
the intended topology when it rounded its vertices? What is the area of
the polygon those vertices now describe?

Keep four quantities separate.

* **Numerical uncertainty** comes from rounding, approximating functions,
  truncating series, solving equations, integrating and accumulating results.
  Skarn must bound it for the particular calculation.
* **Requested accuracy** sets a maximum numerical error on the returned
  measurement of the stored inputs. A caller can choose this limit based on
  input uncertainty. Skarn does no uncertainty propagation between calls.
* **Geometric tolerance** defines a predicate. Preserve the documented
  segment tolerance `τ = 64 ε a` for now, where `ε = 2⁻⁵²` gives about
  91 nm on WGS84. A policy for snapping GPS measurements would be a
  separate, explicit choice. Proximity is non-transitive and cannot
  define graph vertex identity.
* **Approximation of a shape** depends on choices such as the number of
  edges in a buffer. Measuring a sampled polygon precisely says nothing by
  itself about how closely it approximates the ideal disc.

### Decision procedure

Represent a bounded value by an interval known to contain the mathematical
result. Keep unverified estimates in a different type. Use the adaptive
approach of [Shewchuk's geometric predicates](https://www.cs.cmu.edu/~quake/robust.html)
for deciding when to spend more work. Exact polynomial predicates alone
cannot certify trigonometric functions or a geodesic solve.

1. Try exact identities first, then a fast calculation with a conservative
   error bound. Include input conversion, function evaluation, algorithmic
   remainder and propagation through callers. Check all denominators and
   branch cuts. Keep angles unwrapped until the final conversion.
2. Accept a decision only if it holds for the whole interval. For distance
   `[lo, hi]` to an arc, `hi ≤ τ` confirms contact and `lo > τ` excludes it.
   Otherwise refine. For a scalar result `v` include final rounding in
   `r = max(|v − lo|, |hi − v|)`. A sufficient test is
   `r ≤ absolute_goal + relative_goal × min(|x| for x in [lo, hi])`.
   Express the absolute goal in the same unit as `v`. A magnitude goal
   never licenses an uncertain sign, ordering or choice of branch.
3. Tighten the dominant source of error. Subdivide an integral, extend a
   series or narrow a root bracket. If rounding dominates, recompute the
   affected expressions from the original data at higher precision. A
   wider accumulator cannot repair an already rounded edge or ring.
4. Cap work, including subdivisions and root iterations. Retry from
   binary64 with 128 and 256 fractional bits. Geodesic and area queries also
   try double-double arithmetic before the fixed-point retries. Exhaustion returns
   `Error::InsufficientPrecision` with the operation and failed decision.
   Keep invalid input, proven ambiguity and unrepresentable output distinct.
   Test this route by forcing low limits. No silent choice of a side.

The [interval implementation](src/numeric/interval.rs) uses binary64
endpoints with outward rounding and compensated sums. The
[double-double retry](src/numeric/double.rs) carries a leading value and
a residual in two binary64 numbers. In the normal working range it
bounds the error of a complete correction in one step.
The final retries use `num-bigint` fixed-point endpoints with exact
addition. This avoids a
native [MPFR](https://www.mpfr.org/mpfr-current/mpfr.html#Rounding) build
dependency. Fixed-point retries have an absolute resolution limit.
Extremely small residuals can still exhaust the budget.
[Rust's trigonometric functions](https://doc.rust-lang.org/std/primitive.f64.html#method.sin)
have unspecified precision. The [angle routines](src/numeric/angle.rs)
reduce the range and bound the first omitted term of the alternating
series for sine, cosine and arctangent.
For a reduced argument proven smaller in magnitude than `2^−k`, choose
the cosine and sinc order `n` with `(2n+2)! 2^(k(2n+2)) ≥ 2^(bits+4)`.
The first omitted cosine term bounds both tails. After `n` terms of
`atan(t)/t` the tail is at most `2^(−2kn)` for `|t| < 2^−k`.

Keep the trial bit counts internal. Choose the arithmetic backend based on
wheel size, licensing, portability and benchmarks. All geometry algorithms
belong in Skarn.

### Requested accuracy for measurements

The [measurement view](src/measurements.rs) sends each goal with the
problem through all attempts. By default the scalar test above uses
relative error `16 ε` for lengths and areas, or absolute error `10⁻¹³`
degrees for angles. An explicit limit sets the absolute term and sets
the relative term to zero. An inverse solve must satisfy both output
tests. Check a bearing on its continuous branch, so rounding to 360°
and returning zero preserves the bound.

For radius `a = m 2ᵉ`, the [scale calculation](src/numeric/mod.rs)
includes `m` in the length interval and `m²` in the area interval. Let
`k` be `e` or `2e` respectively. Bring the **rounded** binary64 answer
back to the interval scale and compare the worst error to `limit 2⁻ᵏ`.
Round the latter down. Saturate overflow at the largest finite value.
If scaling gives a subnormal or the smallest normal number, reverse the
shift and step down one float if rounding enlarged the allowance.
Keep range checks, side selection and the unique rounding requirement
for large areas. A full region with a requested area limit re-evaluates
the surface interval because the default cache stores only the rounded value.

For `walk`, a position goal bounds the geodesic distance to the returned
point. Let `δφ` and `δλ` be the absolute latitude and wrapped longitude
differences in radians between the endpoint enclosure and the stored
point. Follow a meridian to the returned latitude `φ`, then its parallel
to the returned longitude. Write `c = 1 − f`. The meridional and prime
vertical radii divided by `a` are at most `max(c², 1/c)` and `max(1, 1/c)`
respectively, both below 1.05. Since `cos φ ≤ min(1, π/2 − |φ|)`, the
following path length bounds the distance, including at the poles.

```text
1.05 a (δφ + δλ min(1, π/2 − |φ|))
```

Use interval operations throughout and compare the upper bound with the
position limit at the length scale. Only the position is requested here.
Internal stations retain the coordinate and terminal heading checks.

### Rounding the double-double correction

Write the inputs as `a + α` and `b + β`, with `|α| ≤ u |a|`,
`|β| ≤ u |b|` and `u = 2^−53`. Renormalise with an error-free sum.
For addition, TwoSum gives the exact sum of the leading parts as a head
and a tail. If the low parts cancel, this is the result. Otherwise let
`M = |tail| + |α| + |β|`. Rounding the two additions of the low terms
and adding a signed allowance costs less than `4u M` in total. Use
`8u` times the computed sum of magnitudes to cover this and rounding
in the estimate of `M`. This bound also applies when the heads cancel.

For the other operations let `h` be the rounded leading result. Each
correction has magnitude below `5u |h|`. The following bounds include
the error of computing the correction before rounding it outwards.

* For multiplication a fused multiply-add gives `ab − h` exactly.
  The cross products each have magnitude at most `u |ab|`. Rounding
  them, their sum and its addition to the residual costs at most
  `(2 + 2 + 3)(1+u)^3 u² |ab|`. The omitted `αβ` costs at most
  another `u² |ab|`.
* For division the exact correction is
  `(a − hb + α − hβ)/(b + β)`. Each of the three numerator terms
  has magnitude at most `(1+u)u |a|`. Fuse the residual, round the
  product, two additions and division by `b`. Their error contributes
  at most `(1 + 1 + 2 + 3 + 3)(1+u)^6 u² |a/b|`. Replacing the
  denominator contributes less than `4u² |a/b|`.
* For square root the numerator `a − h² + α` is bounded by
  `(3 + u)u a`. Fuse the residual and divide the sum by `2h`.
  The relative change from the exact denominator `sqrt(a + α) + h`
  is below `2u`. This change and the three roundings together cost
  less than `12u² |h|`.

Use a signed allowance of `24u² |h|`. The largest bound above is less
than `15u² |h|`. Rounding the allowance and its addition costs less
than another `6u² |h|`. FastTwoSum then normalises without loss.
Below `2^−900` in the product, quotient,
dividend, radicand or addition magnitude, use directed residual operations
instead. Above this cutoff a subnormal rounding error of at most `2^−1075`
in an intermediate low term is less than `2^−174` of the corresponding
scale. Exact operations on single-limb inputs can bypass the allowance.

## Geodesic kernel

Use the auxiliary sphere in [Karney's *Algorithms for geodesics*, sections 2–6](https://arxiv.org/pdf/1109.4448).
It gives a common parameter for position, distance, derivatives and area.
For this flattening range we can bound simple series in one variable.
Keep [elliptic integral solutions](https://doi.org/10.1007/s00190-023-01813-2)
as an independent way to test the series and revisit them if the supported
flattening range grows.

### Angles and paths

In the general solver reduce degrees by quadrants before converting
to radians. Carry the low part of longitude differences through
reduction, especially near 0° and 180°. Evaluate latitude near a pole
from `90° − |latitude|`. Treat cardinal angles exactly. Use dimensionless
lengths internally and check the final
scaling by `a` or `a²` for overflow and underflow.

On a meridian with one polar endpoint, the longitude supplied at the
pole defines the [bearing frame](src/geodesic/mod.rs). Write the wrapped
longitude difference from start to end as `Δλ = h + l` in degrees.
At the pole the forward azimuth is `Δλ` for northbound travel and
`180° − Δλ` for southbound travel. Evaluate the latter as `(180° − h) − l`
in the working precision so the offset survives when `h = 180°`.
At the other endpoint the azimuth is exactly 0° or 180°, respectively.

On a sphere use unit vectors, the oriented great-circle plane and
`atan2(|p × q|, p · q)` for the central angle. Use angular differences or
half angles near coincidence and antipodes, where subtracting rounded
vectors can erase the direction. For a tiny tangent, [scale both east
and north](src/numeric/interval.rs) by the same power of two before
squaring and undo the scaling after the square root. Otherwise the
squares can underflow even when the angle and distance are representable.
Rotate the start and tangent for a walk.
For angle `σ` the reduced length is `a sin σ` and both scales are `cos σ`.
Use this branch as an analytic check on the general solver at `f = 0`.

For [angles in radians](src/numeric/angle.rs), estimate the quadrant
`q` from the binary64 midpoint and enclose `x − qπ/2` at the working
precision. On very long walks, the quotient can round to a half-integer
on every retry. If the residual falls outside the series domain and has
a definite sign, try `q + 1` for a positive residual or `q − 1` for a
negative one. Recompute from the original `x`. Either choice requires
the entire residual interval to lie strictly inside `(−0.8, 0.8)`.

### One set of integrals for spheroids

Let `φ` be geodetic latitude, `β` reduced latitude, `α` forward azimuth,
`α₀` the azimuth at the northbound equator crossing, and `σ, ω` arc and
longitude on the auxiliary sphere. Integrate in radians along the arc.

```text
β = atan2((1 − f) sin φ, cos φ)         sin α₀ = cos β sin α
k² = f(2 − f) cos²α₀ / (1 − f)²        x = k² sin²σ        D = √(1 + x)

ΔI₁ = ∫ D dσ           ΔJ = ∫ (x / D) dσ         ΔI₃ = ∫ (2 − f) / (1 + (1 − f)D) dσ
s = b ΔI₁              Δλ = Δω − f sin α₀ ΔI₃
```

Here `k²` can be negative on a prolate body. Form `ΔJ` directly to avoid
subtracting two nearly equal integrals. Use it for the reduced length
`m₁₂` and the scales in Karney's equations for differential quantities.
Compute only what the caller needs.

For the first bounded implementation expand each integrand through
degree `N` in `x` and integrate the powers. Cache coefficients per spheroid.
For `q ≥ |k²|`, `q < 1`, each integral's truncation error is at most

```text
|Δσ| q^(N+1) / (1 − q).
```

To see this, the binomial coefficients of `D` and `1/D` have magnitude
at most one. For `I₃` put `y = −x` and `d = (1 − f)/(2 − f)`. The series
of `1 / (1 − d(1 − √(1 − y)))` has nonnegative coefficients bounded
term by term by those at `d = 1`, which gives `1/√(1 − y)`. Sum the
geometric tail and multiply by the arc length in radians. Round the
bound outwards. On this domain `|k²| < 0.041233`.
If the full interval for `|k²|` is below `1/128`, the
[moment recurrence](src/geodesic/series.rs) takes `N+1 = ceil((bits+4)/7)`.
This reduces the WGS84 binary64 degree from 12 to 8. Evaluate the tail
using the actual bound on `|k²|` even here. A uniform upper bound can
obscure the sign of the cut test on a nearly spherical body.

For `a = 6,378,137 m` and `|Δσ| ≤ π`, degree 8 contributes at most
7.35 µm to distance and degree 12 at most 0.022 nm, using the worst
`b` and `q`. These bounds cover truncation alone at a given arc. Add
roundoff and uncertainty in the arc, parameters and solve separately.

Use the recurrence below to prototype integration by parts. Evaluate
endpoint differences together for short arcs to control cancellation.

```text
M₀ = Δσ
2j Mⱼ = (2j − 1) k² Mⱼ₋₁ − (k²)^j Δ(sin^(2j−1)σ cos σ)
```

Benchmark against differenced Clenshaw evaluation of
[Karney's Fourier series](https://geographiclib.sourceforge.io/geod.html).
Their order uses a different expansion variable. The
[addenda, items 3 and 6](https://geographiclib.sourceforge.io/geod-addenda.html)
describe a direct Newton correction and a safeguarded inverse solve.
Test both endpoints `f = ±0.02` explicitly. Any faster series needs its
own remainder bound.

### Direct and inverse solves

* **Direct.** Cache a line's starting frame and constants. Invert
  `s/b = ΔI₁` using Newton steps within a bracket obtained from bounds on
  the positive derivative `D`. Fall back to bisection. Bound the arc error
  by the bracket or the residual divided by a lower bound on `D`.
  For very long walks separate full periods from the remaining arc and
  accumulate the longitude drift of those periods. Retain the exact turn
  count or refine. Reducing distance modulo the equatorial circumference
  would change the endpoint on general spheroids.
* **Inverse.** The [Rust solver](src/geodesic/inverse.rs) reflects the
  longitude difference into the eastern half and restores the sign of
  both azimuths. It keeps the input order. Handle poles, meridians,
  equatorial paths and coincidence separately. For the general branch,
  solve for auxiliary longitude `ω` at fixed endpoint latitudes.
  The [branch analysis](#why-the-inverse-root-is-shortest) below
  defines the residual `F`.

  Use a local estimate, a spherical starting guess or a first-order astroid
  approximation near antipodes. Safeguard Newton steps with a sign bracket and bisect
  if a step escapes or the slope is unsafe. To certify a root near `x`,
  bound the derivative over a window `W` around `x`. Require a positive
  derivative and `x − F(x)/F′(W) ⊆ W`, then evaluate the outputs over
  that enclosed root. Retry or report insufficient precision if the
  enclosure or the requested outputs cannot be established.
* **Shortest path.** Classify [multiple shortest geodesics](https://geographiclib.sourceforge.io/html/python/geodesics.html#multiple-shortest-geodesics)
  using exact input symmetries and bounded comparisons on the canonical
  solution. Represent `Coincident`, `Unique(line)` and `Multiple(distance)`
  as separate outcomes. A proven tie gives a shortest distance but no
  unique bearing. A distance-only query can stop as soon as it has bounded
  the shortest distance to the requested accuracy.
  Only a proven unique, nonzero solution can construct a segment. Preserve
  its line and oriented parameter interval through reversal and splitting.
  An unresolved choice is a precision error.

  A distance-only query can try a [nearby symmetric pair](#distance-near-a-tie)
  in binary64. At the last precision limit it may also bound a difficult
  inverse by moving the second latitude by about 2⁻⁴⁴ degrees. Widen the
  resulting length by `1.05 a |δφ|` with the actual shift in radians.
  The meridional radius of curvature is at most
  `a max((1 − f)², 1/(1 − f)) < 1.05 a` in this domain. The triangle
  inequality then bounds the requested distance. This bound supplies
  no information about uniqueness or heading.

### Why the inverse root is shortest

Interval Newton certifies a root in a small window. How do we know
there is no shorter path outside it? A minimiser exists because the
spheroid is compact and connected
([Lang, Theorem 1.23](https://people.math.ethz.ch/~lang/RG.pdf#page=18)).
Once the symmetry and cut tests exclude the limiting paths, every
minimiser must solve the same interior equation up to reflection.
That equation has at most one root.

#### Limits on a shortest path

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
  is equatorial with `k² = 0`. Either way the [reduced length](src/geodesic/line.rs)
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

[`Shortest::route`](src/geodesic/inverse.rs) selects the far side when
the magnitude of the leading longitude difference exceeds 90°. It keeps
the low part in the target. `Pair::trial` uses the corresponding residual.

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
Use the [exact chord integral](experiments/identities/chord.md) over
the fraction `v` of the chord between the auxiliary endpoints.

```text
λ = ω + |E| B sin ω A(g)                  dg/dω = B sin ω / 2
A(g) = ∫₀¹ h(z)/H dv                      h(z) = 1/(1 + √(c² + E z))
U = 4v(1−v)       H = 1−gU                z = ((1−v) sin β₁ + v sin β₂)²/H.
```

For every interior arc `H ≥ 1−g > 0`. The squared height `z` of the
normalised chord lies in `[0,1]`, so `c² + E z ≥ 1`. The integrand is
smooth locally in `g` over the whole chord. Since `h` and `h′` are
positive, `A > 0` and `A′ = ∫₀¹ U (h + z h′)/H² dv > 0`. Thus
`dλ/dω ≥ 1` for `ω ≤ π/2`. For `ω > π/2` put `q = π−ω`. Wherever
`λ ≤ π`, we have `|E| B A ≤ q/sin q` and therefore

```text
dλ/dω ≥ 1 − |E| B A cos q ≥ 1 − q cot q > 0.
```

The last inequality uses `tan q > q`. The prolate slope can change
sign beyond `λ = π`. For either shape every interior zero for `L ≤ π`
has positive slope. A second zero would require the continuous residual
to return to zero from above, which that slope excludes. This justifies
the sign updates in `Pair::solve`. Either its [short-arc bound](#shortening-the-solves)
or interval Newton inclusion suffices to certify the unique interior root.

#### Symmetries and cut tests

[`Shortest::route`](src/geodesic/inverse.rs) uses the sign of the
original flattening even if a fixed-point enclosure includes zero.
[`Shortest::solve`](src/geodesic/mod.rs) handles coincidence and spheres
separately. For distinct positions a pole or `L = 0` requires a meridian.
Opposite poles admit every meridian. For exact antipodes, central
inversion followed by reversal gives a second shortest path. The two
paths differ because inversion fixes no midpoint. `Shortest::directed`
can therefore reject an antipodal heading before solving for the distance.

**Oblate spheroids.** As `ω → π`, `u → 0` and `λ → π` unless
`β₂ = −β₁`. For opposite latitudes `cos θ = −1 + B(1 + cos ω)`,
so `u → uₘ = cos β₁`. Write `K(u) = f u ΔI₃` for the half-turn
correction. It increases strictly on `[0,uₘ]` because increasing `u`
decreases `k²` and increases `ΔI₃`. Thus the interior branch ends at
`L = π − K(uₘ)`. For opposite latitudes and `0 < L < π` the solver
compares the remaining longitude with this maximum correction.

* For `π−L > K(uₘ)` the solution is interior.
* Equality gives a single half-turn with zero initial north component.
  On the equator the solver accepts [exact equality](tests/geodesics.rs)
  at `L = (1−f)π` by comparing in degrees. Away from the equator it
  requires strict separation or retries.
* For `0 < π−L < K(uₘ)`, `oblate_tie` solves `K(u) = π−L`. The two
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
reduced length interval contains zero. For a requested bearing, an
undecided branch after all retries gives `InsufficientPrecision` and
a proven tie gives `AmbiguousGeodesic`. The solver may still certify
the distance in either case.

### Distance near a tie

The [distance query](src/geodesic/mod.rs) can use a shortest path to
nearby endpoints even when selecting a heading for the original pair
would exhaust the precision budget. In binary64, try this when the
latitudes sum to within 2⁻⁴⁴ degrees of zero. This is a cost heuristic.
All displacements below use outward-rounded intervals on the stored
inputs, with angles in radians and lengths in units of `a`.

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
`M₀ = π` and `Mⱼ = k² (2j−1) Mⱼ₋₁ / (2j)`. The [series evaluator](src/geodesic/series.rs)
applies these factors in reverse order with the same geometric tail
bound as the general integral. After scaling and rounding, return a
certified distance or a proven range error immediately. If the projection
is unavailable or its interval is inconclusive, solve the original pair
normally. Bearing, inverse and segment queries still require their own
branch decisions.

### Shortening the solves

The general inverse solver uses Simpson's rule on the auxiliary great
circle to estimate the longitude correction. Iterate this estimate five times
in binary64. For direct walks take two approximate Newton steps using
the same rule on `D`. These candidates must lie in the bracket. All
residuals used for a decision come from the bounded moment recurrence.

In a [walk](src/geodesic/line.rs), a residual `R = ΔI₁ − s/b` bounds
the remaining arc error by `1.04 |R|` since `D > 0.97`. Sum the small
moment corrections before adding the leading arc in both integrals.
This avoids repeatedly widening the leading term, which matters when
the period is multiplied by a large turn count. The derivative
of `I₃` is `1/(1 + d(D−1))`, with `d < 0.51` and `|D−1| < 0.03`.
When the residual encloses zero, widening the computed `ΔI₃` by
`1.08 |R|` covers the remaining drift integral without another evaluation.

For a near-side [inverse](src/geodesic/inverse.rs), put `s = Δσ`.
On `0 < s < π/2` the [longitude derivative](#uniqueness-of-the-interior-root)
exceeds 0.8 for both signs of flattening.
Set `r = 2 max |F(x)|` for a trial at `x`. Require `[x−r,x+r] ⊂ (0,2)`
and `cos s(x) > r`. The latter keeps the arc below a quarter turn
throughout the window since the derivative of `cos s` has magnitude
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

### Short arcs for point queries

[Ordinary point queries](src/geodesic/local.rs) try a shorter calculation
before the general solver. This also applies to edge lengths. Test for
equal positions first, including different longitudes at the same pole.
The point queries return zeros there and a zero-length edge is invalid.
Stored tracks use the general line calculation. Buffer sampling can
reuse the short walk on a retry. A failed check restarts from the
original inputs. Both outputs of a combined inverse must pass together.

#### Several edges at once

For `length` and `perimeter`, the [internal edge solver](src/geodesic/local/batch.rs)
reads up to four edges at a time. On x86-64 with AVX2 and FMA, two eligible
edges use two binary64 lanes. Three or four use four lanes, repeating the
third input at its own output index if needed. Single edges and other CPUs
use the scalar solver. Ring validation still precedes measurement, and every
ring contributes its closing edge.

The scalar and [packed](src/numeric/lanes.rs) calculations use the same
compensated arithmetic. Each lane retains its own angle reduction, series
degree, quadrature order, residual and rounding budget. When orders differ,
evaluate each required order once across the group and select the matching
result for each lane. A failed arithmetic guard marks that lane with NaN.
Conversion to a scalar interval requires finite leading limb, correction
and error radius. For any missing result, run the scalar edge solver from
the original endpoints. The [edge benchmarks](benchmarks/results/edges/README.md)
count accepted edges separately from scalar fallbacks.

#### Total length and perimeter

The [accumulator](src/geodesic/length.rs) encloses `Σᵢ Lᵢ/a` across all
groups and ring boundaries. Keep each geodesic length in units of the
equatorial radius `a`. Scaling and rounding each edge to binary64 in the
output unit can lose small contributions or move the sum across the
overflow midpoint.

In the first pass, try for a relative radius of 12ε on each edge so
there is room for rounding during summation and scaling. This threshold
guides refinement only. A wider interval can suffice for a small edge.
For a wider arithmetic type, project each endpoint to binary64 and step
one float outwards to enclose the rounding error. Accumulate lower and
upper bounds separately in input order. The [binary64 sum](src/numeric/interval.rs)
uses TwoSum to recover each addition residual and rounds the running
correction outwards. This needs constant storage for any number of edges.

Apply the [scale](src/numeric/mod.rs) once. Check the range of the
rounded endpoints, then include output rounding in the error test
against the whole interval. A positive total that rounds to zero
or infinity gives `LengthOverflow`. If the range or the accuracy test remains
undecided, replay the original edges, keeping both endpoints in the
working precision throughout the sum. Exhausting the retries gives
`InsufficientPrecision`. A single edge uses the scalar solver directly.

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
can still grow. A perimeter with no edges is exactly zero.

#### Arithmetic and angles

A [ball](src/numeric/ball.rs) stores a normalised double-double centre
and one absolute error radius. It avoids computing the same correction
at two endpoints. Use the [rounding analysis](#rounding-the-double-double-correction)
above for the centre. TwoSum normalises it without loss. In addition,
the sum of the low terms and the tail costs at most
`4u (|tail| + |α| + |β|) < 12u² (|a| + |b|)` for normal inputs.
The other corrections cost less than `15u² |h|`. Add `10⁻³⁰` times
the respective scale, over `64u²`, to the propagated uncertainty.

For centres `A, B` with radii `r, s`, propagate

```text
sum or difference   r + s
product             |A| s + |B| r + rs
quotient            (r + |A/B| s) / (B − s)
square root         r / √A
```

Require the leading denominator or radicand to exceed twice its radius
plus `10⁻⁶⁰`. This also keeps subtraction in the quotient bound well
conditioned. Use leading limbs in these estimates and inflate the
result by `1 + 32 ε`, where `ε = 2u`. Each leading limb differs from
its centre by at most one unit roundoff relative to that limb. Even in
the quotient the denominator loses at most twice that, and the formula
uses fewer than ten rounded operations on nonnegative terms. Include
an absolute `10⁻²⁰⁰` before inflation to cover subnormal rounding, even
after division by `10⁻⁶⁰`. Work in dimensionless quantities and pass
finite enclosures to the usual interval rounding and range checks.

Reduce rotations by a multiple of π/2, keeping the low part of π.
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
Allow `20u` times this sum for coefficient and evaluation rounding and
`y⁶ / 12!` for truncation. The combined allowance is below `2 × 10⁻¹⁵ y`.
Add `0.51` times the radius about the leading limb of `y`. Form the
sine by multiplying `x` by one minus the first polynomial in compensated
arithmetic. Use the second polynomial directly for the north component,
where subtracting a rounded cosine from one would lose tiny steps.

#### Short integrals

Write `c = 1−f`, `e′² = f(2−f)/c²`, `K = |e′²| < 0.042` and
`m = c/(1+c) < 0.51`. At arc offset `v` use

```text
z(v) = z₀ cos v + r₀ sin v      z₀ = sin β₁      r₀ = cos β₁ cos α₁
x = e′² z²      D = √(1+x)      d = D−1 = x/(1+D)
k = I₃′−1 = −c d/(1+cD) = −m d/(1+m d).
```

For `θ ≤ 1/8`, [Gauss–Legendre quadrature](src/geodesic/local/quadrature.rs)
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
A 256-bit interval test recomputes the coefficients from
`2A = K cosh² y + A²` and `B = m (A + AB)` and checks at least 1% slack
for the few rounded products in the runtime bound `K Cₙ θ^(2n)`.

| Nodes | Upper arc limit in radians | Cₙ |
| ---: | ---: | ---: |
| 1 | 0.000000024 | 0.044 |
| 2 | 0.0004 | 0.001 |
| 3 | 0.0115 | 0.00001 |
| 4 | 0.065 | 0.00000007 |
| 5 | 0.125 inclusive | 0.00000000051 |

Choose the order using an upper bound on the arc. All these remainders
are below `0.01u`. At the arc cap the five-node bound is at most
`2.0 × 10⁻²⁰` in the mean, about 25 times tighter than the radius-two
[Cauchy estimate](experiments/bounds/README.md#a-tighter-integration-remainder).

Enclose tabulated nodes and weights to `10⁻¹⁶` absolute. At each node
the leading argument has magnitude below 0.126. Degree 11 sine and
degree 10 cosine have remainders below `4 × 10⁻²⁰`. The nonconstant
terms inside cosine and sinc sum in absolute value to less than 0.009.
Allow 20 unit roundoffs times this sum for coefficients, squaring and
Horner evaluation, then two roundings for the final sum and product.
Use `5 × 10⁻¹⁶` per component plus the argument uncertainty for the
inverse. For walks retain the dependence of the sine error on the arc.

#### Rounding the inverse integrals

Inverses evaluate both correction means in binary64. Write `δv` for the
absolute error about the leading limb of an input `v`, including its
low limb. Use an upper bound for `K` throughout. Require
`R = δz₀ + 0.126 δr₀ + δθ ≤ 10⁻⁶`. Add the quadrature remainder and the
following common radius to each computed mean before combining with
the compensated arc.

```text
K (32u + 2R + δc) + δ(e′²)
```

* At a node the exact sinusoid has slope at most one. Node rounding
  and multiplying by the arc cost less than `0.25u` in the argument.
  At the rounded argument the coefficient of the rate has magnitude
  below 0.126. By the unit amplitude, the two rotation errors contribute
  less than `6.4u` together and the rounded dot product less than `2.1u`.
  Thus the height error is at most `R + 9u`.
* The height has magnitude at most `1 + R + 9u` after rounding. Squaring,
  including both rounded products in `e′² z²`, gives an error bounded by
  `K (2.001 R + 21u) + 1.001 δ(e′²)`. Over this range
  `|∂d/∂x| < 0.512`, `|∂k/∂d| < 0.55` and `|∂k/∂c| < 0.14 K`.
* The magnitudes of `d, k` are below `0.51 K, 0.27 K` respectively.
  With positive denominators above 1.9, forming `1+x`, the root, the
  sum and the quotient costs below `4u |d|` in the rational expression
  for `d`. Allow `8u |k|` for the extra products, sums and division in
  `k`. The positive exact weights sum to one. Their combined absolute
  error is at most `5 × 10⁻¹⁶`. A rounded weight product and at most
  four additions bring the weight and summation cost below `6u K`.
  The common radius covers these contributions with room for rounding
  the bound. The ball's absolute allowance covers subnormal errors.

#### Accepting an inverse solution

For an inverse, screen out poles and differences above 7° latitude or
40° longitude. Form `sin(β₂−β₁)` from the exact geodetic latitude
difference and the two normalisation factors. Reuse the small rotation
for that difference to recover the second latitude by angle addition.

Propose a longitude correction `g` using the
[auxiliary chord](experiments/identities/chord.md). At fraction `v`
along this chord let `H` be its squared norm. The auxiliary arc rate
`sin θ / H` cancels the factor `1/sin θ` in Clairaut's constant.
The resulting integral needs only the interpolated height and `H`.
Use a short series directly for small steps and add one Newton step
for longer trials. A separate residual on the actual arc checks either
proposal. Distance, bearing, combined inverse and edge length all try
the same `t = Δλ + g`. Require `|t| ≤ 0.8` and set

```text
E = cos β₂ sin t       N = sin(β₂−β₁) + sin β₁ cos β₂ (1−cos t)
q = E² + N²           s = √q          p = cos β₁ E / s.
```

The small-step rule applies to the latitude difference and to `|t| ≤ 0.13`.
For larger longitude steps use the full rotation. Since `|dβ/dφ| < 1.021`,
`cos θ = cos(β₂−β₁) − cos β₁ cos β₂ (1−cos t) > 0.68`.
Thus `θ = asin s`. Require `q ≤ 1/64` and evaluate `θ = s (1 + H(q))`,
keeping the leading sine and final product compensated. In binary64 use
the terms of `H` through degree eight, with coefficients
`aⱼ = binom(2j,j)/(4ʲ (2j+1))` starting at `j = 1`. The coefficients
decrease, so `|H′| ≤ a₁/(1−q)² < 0.18` and
`a₉ q⁹/(1−q) < 10⁻¹⁸` bounds the tail. Rounding the coefficients and
Horner operations costs below `20u a₁ q/(1−q) < 10⁻¹⁵ q`.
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

For length use the [first variation of arc length](experiments/bounds/README.md#correcting-a-distance-before-the-longitude-solve-converges).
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
before scaling and checking the requested relative error.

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

#### Normalised walks

For a nonpolar start and `10⁻³⁰ ≤ distance/a ≤ 0.12`, reuse the
reduced-latitude norm `N² = cos² φ₁ + c² sin² φ₁`. Since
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
Require `δz₀ + δr₀ ≤ 4u`, `δE ≤ u`, `δq ≤ 2u` and an upper bound
`L ≤ 0.043` on `|E|`. Widen each mean by

```text
P = |B̂| + t (ẑ₀² + r̂₀²) + 10⁻¹²
M = (|r̂₀| + t) δz₀ + (|ẑ₀| + t) δr₀
width = t [L (8u P + 0.6 M) + 0.4 P δE] + 1.03 K Cₙ t^(2n).
```

The [node error derivation](experiments/bounds/next/walk.md#mean-error)
uses the unit upper bound for the squared amplitude `ρ² = z₀² + r₀²`.
The implementation retains `ρ²`, which can be much smaller near an
equatorial track. Indeed, `|A| ≤ ρ²` and forming `A` from the leading
inputs costs at most `2.01u (ẑ₀² + r̂₀²)`. The error in either `ρ²` or
`B` from replacing the inputs by their leading limbs is below `9u`.
The floor in `P` covers these differences and the rounded products,
so `|F(v)| ≤ v P` and `|F′(v)| ≤ 2P` throughout the trial.

On this interval the sine and cosine errors at a fixed binary64
argument `v` are below `2.06u v` and `1.17u`. The nonconstant sinc and
cosine sums are below 0.00261 and 0.00783 respectively. Apply the
20-unit allowance above, the Taylor tails and the final roundings.
At the nodes, averaging absolute errors with the positive weights
gives at most `t [L (4.9u P + 0.53 M) + 0.27 P δE]` for either
correction before summation. Weight errors, products and additions
cost less than `2.5u L P t`. The original quadrature remainders scale
by `N` and `1/J₀`, both below 1.03. Ball widening covers the rounding
of the bound and additive underflow.

With bars denoting means over the trial, form the compensated residual
`R = (t − G) + t d̄` and set `h = R/(1+d(t))`. At the endpoint the
error in either correction is at most `t (24u L + δE) < 0.26u`.
Since `|F(t)| ≤ t √(A²+B²) ≤ t`, we have `1+d(t) > 0.997`. Allow
`1.02 δR + 6u upper(|R|)` for the binary64 step, including the rounded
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

### Geodesic experiments

A binary64 Python prototype used the power recurrence above, Newton for
distance and bracketed Newton with a spherical starting guess for the
general inverse case. The comparator was GeographicLib C++ 2.5
`GeodSolve -E -e 6378137 f -p 10` (add `-i` for inverse). It uses elliptic
integrals in floating point. The tables give the largest observed
**disagreements**, in nanometres. They cannot establish an accuracy bound.

| Direct series degree | Walk of 0–20,000 km | Walk of 40,000–120,000 km |
| --- | ---: | ---: |
| 6 | 13,525 | 81,343 |
| 8 | 24.0 | 115.6 |
| 12 | 18.1 | 91.7 |

Direct comparisons measure `a` times the chord between unit surface
normals at the two endpoints, a position proxy that remains well behaved
near poles. Higher orders help until other errors dominate.

| Inverse distance, degree 12 | General | Nearly antipodal | Short |
| --- | ---: | ---: | ---: |
| Difference of squared sines of reduced latitude | 27.9 | 469.4 | 406.4 |
| Use the equivalent cosine difference near poles | 27.9 | 339.0 | 7.3 |
| Also iterate in `α₁ − π/2` with a relative bracket stop | 14.9 | 14.9 | 7.3 |

Use `(cos β₂ − cos β₁)(cos β₂ + cos β₁)` for `sin²β₁ − sin²β₂`
when `|sin β₁| > 1/√2`. Preserve small heading corrections near due east
by rotating a sine/cosine pair or changing the angular origin. The
prototype omitted exact symmetries and did not check azimuth accuracy
or uniqueness. Those need dedicated tests.

We also evaluated the recurrence with interval arithmetic, including
its truncation bound. All 432 intervals overlapped the results of
independent numerical quadrature. This checks the three integrals before
the additional uncertainty from solving for their endpoints.

<details>
<summary>Sampling recipe for the geodesic comparison</summary>

Use Python 3.12 `random.Random(2003)` and `a = 6,378,137 m`. For each
`f` in order (0, WGS84, −0.02, +0.02), draw 1,200 starting pairs of
latitude then longitude uniformly in ±89.99° and ±180°. For each start,
draw one distance per column, then a uniform azimuth in ±180° for each
distance. This gives 9,600 walks per degree. Then generate three targets
per start in order, drawing latitude then longitude each time. Use a new
uniform pair, the antipode perturbed by up to ±0.01° in each coordinate
and the start perturbed by up to ±0.0001°. This gives 14,400 inverse
problems per variant. Pass decimal inputs with 32 fractional digits.

For the separate integral check use 160-bit python-flint arithmetic and
`acb.integral` with the analytic square root. For each flattening combine
`sin α₀` in {0, 3/5, 1}, start `σ₁ = 1.3`, spans of 10⁻⁸, 0.923, π
and 15 radians, and degrees 6, 8 and 12. Compare `ΔI₁`, `ΔJ` and `ΔI₃`
individually. The quadrature radii were below 10⁻²⁹.

</details>

## Directed area and issue 002

Before step 4 the legacy area calculation switched at perimeter `0.005 a`.
Below that it integrated reduced length in geodesic polar coordinates
with a fixed 3 × 3 Gauss–Legendre rule. Above it, GeographicLib summed edge
areas relative to the equator and corrected for winding around a pole.
The [`accurate` feature](https://docs.rs/geographiclib-rs/0.2.7/src/geographiclib_rs/polygon_area.rs.html)
improved the edge sum. The edge values, polar correction and returned
ring areas still had finite precision.

`difference(outer, inner)` constructs directed boundaries. In the nested
case we get the outer ring and a reversed inner ring. In the legacy path,
`area` then adds the two signed areas and takes the remainder modulo the surface
area `S`. Two losses of significance can compound. A small polar cap is
the residual of large terms, then the thin band is the residual of two
caps. A tiny negative sum can become almost `S`. Raising the perimeter
cutoff moves the failure.

### Authalic line integral

Map to an [equal-area (authalic) sphere](https://arxiv.org/abs/2212.05818)
and integrate **along the mapped geodesic**. Joining the mapped endpoints
by a great circle would change the curve. Write `z = sin β`, `c = 1 − f`
and `e² = f(2 − f)`. The spheroid area element in these coordinates is
`a² w(z) dλ dz`, with

```text
w(z) = √(c² + e² z²)
H(z) = ∫₀ᶻ w(t) dt
R² = a² H(1)                S = 4π R²
```

The vertical coordinate on the unit authalic sphere is `H(z)/H(1)`.
With unit position `u` and anchor `h`, the
[solid angle line integral, equation 3](https://arxiv.org/pdf/1805.10358)
gives a representative of the directed area modulo the full surface.

```text
B = R² Σ ∫ h · (u × du) / (1 + h · u)
```

Our [reference experiment](#polar-experiment) evaluated the curve at
quadrature nodes. The [Rust implementation](src/geodesic/area.rs) chooses
a polar anchor and integrates powers analytically. This avoids estimating
a quadrature remainder or repeatedly solving for positions. The north
anchor gives `B/a² = Σ ∫ (H(1) − H(z)) dλ`. The south anchor changes
the constant to `−H(1)`. Their difference is a whole surface per winding.
Use one anchor across all rings and count longitude turns as integers.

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

The last equation removes the apparent pole singularity. Both forward
headings of a non-meridional shortest arc lie in the same east or west
half-plane. Form their difference there using the unrounded tangent
components from the inverse solve. On a meridian the only longitude
change is a jump at a pole. Its contribution is `−H(±1) Δλ`. Give a
vertex at a pole a fixed reference meridian for both incident arcs.
The bearing frame supplied by a caller cannot affect the area.

For a non-meridional edge reflect the headings east and write the
common-scale tangent components as `(Eᵢ,Nᵢ)`. The half-angle identity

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
before applying `sin α₀`. All bounds are rounded outwards. The zero-flattening
correction vanishes. On spheres the usual fast path uses signed
[triangle solid angles](src/sphere.rs). A singular triangle fan or an
unresolved half uses the polar integral to keep the sign convention
independent of the first vertex.

### Small rings in geodetic coordinates

If every ring spans at most 0.0004° in both latitude and unrolled
longitude and every latitude lies within ±60°, use a
[direct area rule](experiments/identities/area.md). For each ring
subtract the primitive at its southernmost latitude. This constant
integrates to zero because the longitude winding vanishes. A separate
origin for each ring keeps holes and disconnected components well
conditioned even across the date line.

In units of `a`, let `M` be the meridional radius of curvature and `P`
the radius of the parallel. Parameterise one edge by longitude with
constant rate `L = Δλ` over the unit interval. The geodesic equation
gives `H″ = −sin φ [(P L)² + 3(M φ′)²]`. This yields an endpoint rule
for the mean of the shifted primitive. With `X = Δφ` in radians and
`m = (sin φ₁ + sin φ₂)/2`, the contribution is

```text
−L [(H₁ + H₂)/2 + m (P(m)² L² + 3 M(m)² X²)/12 ± 4(L² + X²)²].
```

Here the radii take latitude sine as their argument. Meridian edges
contribute zero. The [derivation](experiments/identities/area.md#remainder)
also bounds Simpson integration of each shifted primitive. Accumulate
the full interval across all rings. If the mean error or cancellation
leaves too little precision, retry with wider arithmetic and then the
general edge integral. The same side, scaling and rounding checks apply.

### Short edges in larger boundaries

When the centred sum is unavailable or inconclusive on a nonspherical
body, [choose the formula per edge](src/geodesic/area.rs). The same
curvature bound applies whenever both endpoint latitudes are within
±60° and the absolute latitude and wrapped longitude differences are
each at most 0.0004°. The diagonal stays below 10⁻⁵ radians even after
allowing for rounding in these screens. Use both parts of the longitude
difference in the integral. Meridians still contribute zero.

The eligible edges need not form a closed path. Use the same equatorial
origin as the general integral on every edge. With geodetic sine
`u = sin φ`, `c = 1 − f` and `q = f(2 − f) u²`, integrate the density
`c²/(1 − q)²` from zero to u by expanding in powers of the latitude sine.
The [unshifted primitive](src/geodesic/local/area.rs) is

```text
H(u) = c² u Σ_{k≥0} [(k+1)/(2k+1)] qᵏ.
```

Since `|q| < 0.03031`, truncating after degree 14 in q leaves less
than `0.03031¹⁵/(1 − 0.03031) < 10⁻²²` inside the sum. Carry this bound,
the curvature remainder and rounding errors into the common directed
sum. All edge methods share the integer longitude turns and polar anchor.

### Regional edges on spheroids

For longer edges within the same latitude band, allow up to 4° each in
latitude and wrapped longitude. The [regional formula](src/geodesic/local/area/regional.rs)
evaluates the spherical angle directly and shares one sequence of moments
between the two spheroidal corrections. This avoids solving for the
endpoint bearings. Evaluate both directions eastwards and restore the
sign afterwards so reversal uses the same scalar longitude proposal.

Let `L` be the target longitude difference in radians, `t` the trial
auxiliary longitude difference and `θ` the auxiliary arc length. Use the
reduced latitudes `βᵢ`, `z = sin β` and the functions `w, H, G, K` from
[bounded edge integration](#bounded-edge-integration). With `dⱼ` and
`kⱼ` the power coefficients of `D(z²) = (1−w(z))/(1−z²)` and `K(z²)`,
the longitude residual and trial area are

```text
m = (z₁+z₂)/2                         B = cos β₁ cos β₂
g₀ = sin²((β₂−β₁)/2)                  g = g₀ + B sin²(t/2) = sin²(θ/2)
y = B sin t / (1−g)                   Wⱼ = (1−g) ∫ zʲ dσ / sin θ
x = m sin t / [(1−g₀)(1+cos t)]
F = t − L − y Σ dⱼ W₂ⱼ
A = −2 H(1) atan(x) + y Σ kⱼ W₂ⱼ₊₁.
```

The [moment recurrence](experiments/regional/moments.md#stable-shared-recurrence)
starts with `W₀ = (1−g) θ/sin θ` and `W₁ = m`. It uses endpoint power
sums and divided differences, including their equal-latitude limits.
Since it divides by g, compute `1−cos t` as `sin²t/(1+cos t)` to keep
the absolute error small on short arcs.

Cache the suffix sums of the series for w and G per spheroid through
degree `N = 10` for `|p| < 0.007` (including WGS84) and 16 otherwise.
The [omitted terms](experiments/regional/moments.md#rescaling-and-shorter-edges)
contribute at most `0.02 (N+1) |p|^(N+1) < 2 × 10⁻²⁴` to each sum
and to `H(1)`. Require `|t| ≤ 0.075`, `g ≤ 0.004` and `|x| ≤ 0.04`.
Allow `5 × 10⁻²⁷` for the degree-10 series for `θ/sin θ` in g and
`3 × 10⁻²⁴` for the degree-7 series for `atan(x)/x` in x².

For an upper bound `r ≥ |F|` require `r ≤ 10⁻⁶`. The trial longitude
is `L+F`, so `A/(L+F)` is a [weighted mean of −H](experiments/regional/chord.md#rescale-the-trial-area-to-the-known-longitude).
The root lies within `r/0.978` of t and the derivative of this mean
with respect to g has magnitude below 0.532. Use `A L/(L+F)` and
widen by `0.28 |L| B (|t|+1.1r) r` for the remaining change in the mean.
If any check fails, including positivity of the trial longitude, use
the general integral for this edge.

If any direct or regional edge qualifies, go directly to the 100-bit
tier to retain the low parts of the unshifted terms through cancellation.
Require the complete sum including holes to meet the same 12-epsilon
screen as the centred rule. On failure recompute every edge with the
general integral at this tier. All fixed-point retries use the general
integral.

### Selecting the area

The [area decision](src/area.rs) adds every directed edge and hole
before choosing a side. Reduce any extra whole surfaces only when the
entire shifted interval is strictly between adjacent multiples of `S`.
A sum straddling zero or a whole surface triggers a retry. Empty and
full regions are explicit coverage states.

For a selected region check the relative accuracy of the excluded side
too. For a large region and the whole surface, require that the projected
interval endpoints agree at the output scale. This prevents a hole from
increasing the returned area. Apply the same check to either sign when
the signed magnitude can reach half the surface. Range checks also use
both endpoints.
If scaling a rounded endpoint into the subnormal range produces a tie,
use the original endpoint to decide which neighbour is closer.

Orientation uses a band of eight binary64 epsilons relative to `S/2`.
The sign of `signed_area` depends on which side is smaller, even inside
that band. If the directed sum cannot separate the two sides, recompute
the difference `D` between the selected area and `S/2` directly.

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
If `D < 0`, return `D + S/2`.
If `D > 0`, return `D − S/2`.

Use symmetry before evaluating the edge integrals. On a validated
shortest arc with opposite endpoint latitudes a half-turn about the
equatorial midpoint exchanges the endpoints and the integral is zero.
Reflection across the equator and reversing traversal each negate an
edge integral. Swapping the latitudes at fixed longitude difference
preserves it by reflection in the middle meridian followed by reversal.
Group equivalent edges using the exact latitudes and both parts of the
longitude difference. Cancel opposite contributions before evaluating
the remaining terms.

Only a proof of equal areas permits the sign of the common polar integral.
Accept an exact zero interval for `D`. On a sphere the final retry can
also prove that every vertex lies in the same plane through the centre
using [exact great-circle incidence](#incidence-and-coincidence). A
validated simple chain of unique shortest arcs in that plane traces
the full great circle once. If neither equality nor a strict sign can
be established, return `InsufficientPrecision`. The selected area,
orientation and membership queries make their own decisions.

The [area tests](tests/area.rs) include a rectangle from (10°, 30°)
to (21°, 36°) with all four limits inset by 2⁻³⁷ degrees for its hole.
At 245 bits, the independent calculation solved for auxiliary longitude
with incomplete elliptic integrals and integrated `H(z) dλ` directly
with [validated quadrature](https://arxiv.org/abs/1802.07942). For
`a = 6,378,137 m` it gave the following values before rounding.

| Flattening | Band area (m²) |
| --- | ---: |
| WGS84 | 2.562761279198933400516152 |
| −0.02 | 2.61048332708453254777774 |
| +0.02 | 2.52722861734502348905113 |

The [internal tests](src/area.rs) compare intervals for both anchors
and for exact edge subdivision. They also require overlap with the
independent polar integral and spherical triangle fan.

### Polar experiment

Baseline at `0f68fe8` with `accurate` enabled, for the actual binary64
vertices created by this example. Reference values are for polygonal
bands, including their geodesic edges.

```python
from skarn import Point, WGS84 as s

pole = Point(0, 90)
outer = s.buffer(pole, 5150, segments=256)
for width in (1e-5, 8e-7, 2e-7):
    inner = s.buffer(pole, 5150 - width, segments=256)
    band = s.difference(outer, inner)
    print(len(band.rings), s.area(band))
```

| Radius difference | Baseline area (m²) | Binary64 line integral (m²) | Independent polar reference (m²) |
| --- | ---: | ---: | ---: |
| 10 µm | 0.34375 | 0.323544458 | 0.323544452229 |
| 0.8 µm | 510065621724088.4 | 0.025883548 | 0.025883556201 |
| 0.2 µm | 510065621724088.4 | 0.006470930 | 0.006470889051 |

All three differences returned two boundaries. Splitting the first pair
of caps into pole triangles and summing the current local results gave
0.323538322 m². It recovered the sign while missing about 0.000006 m².

The line integral prototype used the current inverse solution per edge,
degree 12 series for position and `H`, six Gauss–Legendre nodes per edge,
a polar anchor and `math.fsum`. Across both poles, all three widths and
the four flattenings above, all 24 signs agreed with the reference.
Evaluating reduced latitude from the angle to the pole reduced the largest
absolute discrepancy from 1.71 × 10⁻⁵ to 4.11 × 10⁻⁸ m². This prototype
has no end-to-end error bound.

For the 0.8 µm case the independent reference produced the following
intervals. A goal of 10⁻⁶ m² is used here to illustrate the decision.

| Working bits | Approximate midpoint (m²) | Radius rounded up (m²) | Decision |
| ---: | ---: | ---: | --- |
| 45 | 0.02354 | 0.0692 | Sign unknown |
| 53 | 0.02584 | 0.000271 | Sign known, refine magnitude |
| 80 | 0.025883556202 | 2.02 × 10⁻¹² | Accept |

The radii refer to the unrounded midpoints in the reference calculation.
They say nothing about the error of the baseline Rust code.

<details>
<summary>Independent check for equal-latitude vertices close to a pole</summary>

This special case avoids an inverse geodesic solver. Let `u` be distance
to the rotation axis and `x = (u/a)²`. The surface metric is
`F(x)² du² + u² dλ²` with `F(x) = √((1 − e²x)/(1 − x))`. For the half
edge from the closest approach `c` to a vertex, set `u = c sec t`.
Clairaut's relation gives `dλ = F(x) dt` in the direction of increasing
longitude. Use the following integrals with `Z < 10⁻⁵`.

```text
Z = cos²φ / (1 − e² sin²φ)        x(t) = Z cos²T sec²t
|Δλ| / 2 = ∫₀ᵀ F(x(t)) dt
wedge area = a² ∫₀ᵀ G(x(t)) dt    G(x) = F(x) ∫₀ˣ F(v) dv
```

The wedge includes both halves of the edge. Apply the longitude sign
at the north pole, reverse it at the south pole and use zero for an edge
through the pole. Sum over edges. Lift the stored floats exactly, form
longitude differences as rationals and evaluate with
[Arb balls](https://python-flint.readthedocs.io/en/latest/arb.html)
(python-flint 0.8.0). Integrate the power series through degree `N = 8`
using moments `Mⱼ = ∫₀ᵀ x(t)^j dt`.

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

The three WGS84 bands agreed at 128 bits and at 192 bits with `N = 10`.
For width 0.8 µm we also checked 5,000, 5,150 and 9,000 m at both poles
and all four flattenings. All 24 reference bands were positive. Reversal
gave compatible negated intervals. The 12 spherical caps agreed with
the great-circle triangle formula.

</details>

## Predicates and constructed geometries

### Finite arcs and issue 003

The [finite-arc classifier](src/segment.rs) distinguishes a proper
crossing, an isolated touch, a shared interval and disjoint arcs.
It uses the unrounded [inverse tangents](src/geodesic/topology.rs).
Lengths in the topology code are in units of the equatorial radius.
Changing that radius alone cannot change which edges meet. A separate
length or area measurement can still fail a range check.

#### Validating and excluding short edges

A `Segment` needs unique endpoints and a length bound. Only a `Track`
for sampling needs measured length and headings. Reject coincident
endpoints first. In units of `a`, both principal radii are between
0.96 and 1.05. A geodesic shorter than 2.9 is before the cut locus.
The conjugate distance is at least `0.96π` by the curvature bound.
The other way to attain the injectivity radius is half the length
of a closed geodesic. Its total curvature is at least `2π`, while
its curvature per unit length is at most `1/0.96`.

Interpolate geodetic latitude and unwrapped longitude linearly. An upper
bound on the shortest length is `0.019 hypot(Δφ, c Δλ)` for angles in
degrees, since `1.05 π/180 < 0.019`. Use `c = 1` across the equator.
In one hemisphere cap it by `0.018 (90 − min |φ|)`, which bounds the
largest cosine. The implementation adds 16 binary64 epsilons. If this
bound reaches 2.9, solve the inverse and check for ambiguity as usual.

For [ring queries](src/ring.rs) bound each component of the surface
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

#### Incidence and coincidence

A shortest non-meridional arc is a graph of latitude over a longitude
interval. Clairaut's constant fixes the sign of the longitude derivative.
The interval spans less than 180° for a unique such arc. Use the low
part of each longitude difference when deciding whether it is exactly
180°. A meridian has one or two monotone latitude intervals, with an
explicit pole between them if necessary.

For two graphs, compare their latitudes at each end of the common
longitude interval. One graph supplies an exact endpoint there.
From the nearer end of the other graph, the query meridian lies at
most 90° away. On this side of the cut locus the initial heading to
the meridian varies monotonically with target latitude. Two distinct
targets could have the same initial direction only if one geodesic
visited that longitude twice. The determinant of the initial tangent
components thus determines the ordering. A vertical interval uses
the same comparisons at its latitude limits.

Two distinct common positions force coincidence between them by
uniqueness of the shortest subarc, and hence continuation along the
same geodesic. A single common position at an interval limit is a
touch. Opposite strict orderings establish one transverse crossing.
Equal strict orderings exclude all crossings. This decides incidence
before solving for any new vertex. The order test on stored endpoints
also permits positive overlaps and gaps shorter than the query tolerance.

Use identities for shared positions, meridians, the equator and
equatorial midpoints fixed by half-turn symmetry. On a sphere there
is also an [exact coplanarity check](src/sphere.rs) when a tangent
determinant straddles zero. Every binary64 angle is an integer multiple
of 2⁻¹⁰⁷⁴ degrees. Expand the Cartesian determinant in powers of the
corresponding root of unity. There are only 48 terms. By the
[cyclotomic polynomial identities in Conrad, §5](https://kconrad.math.uconn.edu/blurbs/galoistheory/cyclotomic.pdf#page=9),
with D = 12 × 2¹⁰⁷⁴ the minimal polynomial is Φ₃₀(xᴰ).
Group exponents by residue modulo D and reduce each group modulo
Φ₃₀. All remainders must vanish to establish coplanarity. Elsewhere
an unresolved determinant requires refinement or a precision error.

#### Comparing short graphs and headings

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

#### Proximity

Only the public segment and boundary membership queries admit a gap
of τ = 64 ε in radius units. For disjoint arcs a minimum positive
separation must involve an endpoint. Otherwise the shortest connector
is perpendicular to both geodesics. Varying it in a parallel normal
direction moves both ends along the two arcs. The second variation is
strictly negative on a positively curved surface, contradicting a
minimum. See [Petersen and Wilhelm, theorem 2](https://doi.org/10.4153/CMB-2003-013-4).

For a point Q and arc of length L starting at A, set
t = min(distance(A,Q), L). By the reverse triangle inequality every
point within τ is at a station in [t − τ, t + τ]. Project Q onto the
Cartesian tangent at t, clamped to this window and the finite arc.
The minimum principal radius exceeds 0.96, so the tangent remainder
is bounded by 0.53 τ². For a chord of length at most τ the shortest
surface arc is shorter than 2τ by mapping through the unit sphere.
The same curvature bound then bounds the arc to chord difference.
Widen the tangent distance by 4τ² and retry if the interval overlaps
the threshold. Never turn a proximity result into a graph vertex.

#### Constructing crossings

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

For general crossings and split ordering, propose auxiliary arc
parameters `σ`. One line evaluation gives the station `s = (1−f) I₁`,
speed `ds/dσ = (1−f) D` and longitude drift together. Advance a trial
by `Δs/(ds/dσ)`, clamped to [0, 1.03 times the edge length]. This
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

Solve the position difference in two coordinates by Newton iteration.
Drop the coordinate with the largest estimated tangent minor. Check that
the omitted coordinates stay on the same side of zero in the search
box, making the projection injective on that part of the ellipsoid.
Over a box of radius r each component of either tangent varies by at
most 1.05 r. Require a nonsingular interval Jacobian and a Newton
image strictly inside the box and both parent arcs. Enclose the new
vertex with the tangent remainder and check coordinate rounding.
A known meridian or exact symmetry fixes its coordinate directly.
Failure to prove a split aborts the operation.

The baseline `segments_intersect` agreed with GeographicLib 2.5
`IntersectTool -i` on 20,000 sampled pairs (seed 10103, 5,000 per shape,
ordinary, clustered and nearly antipodal inputs). Another 12,000 groups
of contacts constructed using `walk` passed (seed 113). Targeted tests
on the same build exposed the following failures. Use longitude first.

| Issue | Input and observation | Required outcome |
| --- | --- | --- |
| 003 | WGS84 arcs from (0, 0) to (179.9, ±10⁻¹³). Ends 22 nm apart, midpoint latitudes ±80.486°, reported overlap. | Only the start is shared. Close the two paths via (90, 0). Intersection must commute and symmetric difference must have positive area. |
| 005 | Unit sphere, (10⁻²⁰, 10) to (180, −10). Reversal changes north-pole membership. | Resolve the tiny residual consistently or report insufficient precision in both directions. |
| 006 | WGS84, (0, 0) to (80, 0) against (60, 7 × 10⁻¹³) to (60, 1). Four of eight orders detect the 77 nm gap as a contact. | All eight orders agree with endpoint membership. Check a gap beyond `τ` too. |
| 007 | WGS84, (0, 0) to (10⁻¹³, 0). An 11 nm line fails to overlap itself. | Self-overlap preserves its full length. |

### Regions, overlay and buffers

[Preparation](src/ring.rs) validates each simple ring and checks the
relationships between rings on the requested spheroid. Reject crossings
and shared intervals within one region. At isolated contacts, both rays
of one ring must remain on the same side of the other. For each ring,
count how many other directed interiors contain its boundary away from
contacts. All counts must be equal to a common background k. Otherwise
some faces have inconsistent coverage, even when no two edges cross.
A point off the boundaries is selected if its count is k + 1 and
excluded if it is k. This admits nested holes, islands, complements
and point contacts. An invalid combination raises `InvalidRegion`.

For a validated simple ring without polar vertices, unroll longitudes
relative to the first vertex. If the span is below 179.999°, the entire
boundary lies in this strip. Every edge is a graph or a meridian.
The side contained there is smaller, since the strip takes up strictly
less than half the surface with ample margin for the hemisphere band.
At a westernmost vertex compare the outgoing direction with the reverse
incoming direction. The smaller side lies to the left if the outgoing
ray comes later clockwise in the eastern half-plane, including its
bounding meridians. This decides orientation without integrating area.

After boundary checks, start at the south pole on the exterior of the
strip. The pole is selected exactly for clockwise rings. Toggle on
each crossing between the pole and the query. Include western endpoints
and exclude eastern ones, taking the limit from the east so meridional
edges contribute no crossings. The normal bounds can decide whether an
edge lies above or below the query. Otherwise compare the graph directly.

For other rings or an inconclusive order, use the area for orientation.
Locate a point by starting a ray at an exact vertex.
The sector clockwise from the reverse incoming tangent to the outgoing
tangent is inside. Toggle at transverse crossings. Retry a ray through
a vertex or along an edge with another starting vertex or an intermediate
waypoint. The computation is independent of the signed area.

The [overlay graph](src/overlay.rs) retains the two parents of a crossing.
Order cuts by monotone longitude or latitude. If rounded values tie,
reconstruct and compare the enclosed stations on the parent. Only merge
fragments whose parents shared a proven interval. Two distinct events
collapsing to one stored point, a change of geodesic branch near the
cut, or an inversion of tangent order requires a precision error.
Check the cyclic order both at new crossings and at original junctions
affected by rounding. A rounded sliver can otherwise select almost
the entire surface. The [regression](tests/topology.rs) exercises all
18 orderings of one such pair of triangles.

Apply the Boolean truth table to the left and right sides of each
fragment, checking membership from both ends. Keep a change of state
with the selected face on the left. Follow exits in clockwise order
from the reverse incoming tangent, preserve empty or full coverage
when no boundary remains, and validate the rounded result.

[Buffers](src/buffer.rs) sample the requested number of azimuths per
circle. Each [offset](src/geodesic/line.rs) must remain shortest along
the requested heading. Preserve the first binary64 direct evaluation.
On its first retry the [short walk](#normalised-walks) can supply a
uniquely rounded position, since no terminal heading is needed.

For radius below `2.9 a`, the exact offset is already the shortest
path by the [cut bound](#validating-and-excluding-short-edges).
Moving both coordinates by at most 10⁻¹³ degrees changes the distance
by at most `1.05 a · 2 · 10⁻¹³ π/180 < 4 × 10⁻¹⁵ a`, well within
`64 ε a`. Reject an offset rounded back onto the origin. This removes
a second inverse per vertex. For longer offsets check the auxiliary
half-turn limit and the distance to each rounded vertex separately.
On prolate bodies also check the opposite meridian or the first
conjugate point for meridional travel. A retraced edge contributes one corridor in a canonical
direction. Combine corridors and wide-offset fallback discs by balanced
unions. Increasing the resolution controls sampling error separately
from arithmetic precision.

## Potentially new analytical results

**Novelty is unconfirmed for all seven candidates.** A preliminary
literature search identified the precedents below. The ranking reflects
which results seem most worth investigating. Mathematical correctness
and publication priority need separate checks.

The area and distance formulas share a research question. How accurately
can we evaluate a geodesic integral before the inverse solve converges?
A trial path can give an acceptable area or distance while leaving too
much uncertainty in the bearing.

### Strongest candidates

1. **Rescaling regional area to the known longitude.** For a trial
   geodesic with area contribution `A` and longitude span `L+F`, estimate
   the contribution at the requested span `L` by `A L/(L+F)`.
   [Karney's rhumb polygon formula](https://arxiv.org/pdf/2303.03219#page=4),
   equations (9)–(12), also factors out the longitude span. Here the
   path changes as the longitude residual vanishes. The candidate result
   is the [bound on the change of the weighted mean](experiments/regional/chord.md#rescale-the-trial-area-to-the-known-longitude)
   `A/(L+F)` along that family of geodesics. Under the
   [regional checks](#regional-edges-on-spheroids) the resulting error
   is at most `0.28 |L| B (|t|+1.1r) r` in units of `a²`, in addition
   to arithmetic and series errors.
2. **Direct area from geodetic endpoints.** [Pędzich and Kuźma](https://www.journals.pan.pl/Content/98330/PDF/art3_PedzichKuzma.pdf#page=3)
   describe summing curvilinear trapezoids relative to a chosen parallel.
   Skarn uses the geodesic equation to [correct the endpoint average](#small-rings-in-geodetic-coordinates)
   by `m (P² L² + 3 M² X²)/12`. The specific correction and the
   [uniform remainder](experiments/identities/area.md#remainder) of at
   most `4(L²+X²)²` in the mean permit evaluation without an inverse
   solve. Multiply the bound by `a² |L|` for this contribution to the
   edge error in the chosen area unit.

### Other promising candidates

3. **Shared moments for longitude and area.** [Deakin and Hunter](https://www.mygeodesy.id.au/documents/Geodesics%20-%20Pittman%20method.pdf)
   describe Pittman's recurrences for geodesic integrals.
   [Nowak and Nowak Da Costa](https://doi.org/10.1007/s00190-022-01606-z)
   give recurrences for longitude, distance and area. The narrower question
   is whether the [normalised recurrence](experiments/regional/moments.md#stable-shared-recurrence)
   has appeared before. It uses endpoint power sums and divided differences
   to avoid cancellation, including at equal latitudes. One pass supplies
   even moments for longitude and odd moments for area.
4. **Distance from a partially solved inverse.** The [first variation of
   arc length](https://people.math.ethz.ch/~lang/RG.pdf#page=14) gives
   the correction `−p F` to distance in units of `a`, with `p = sin α₀`.
   The candidate contribution is the [computable quadratic remainder](#accepting-an-inverse-solution)
   and the resulting stopping test. For `M ≥ |F|` the implementation
   allows `M²/ŝ` on the checked short branch, where `ŝ` approximates
   the sine of the auxiliary arc. Bearing has a separate first-order test.

### More tentative candidates

5. **Longitude proposal from the auxiliary chord.** [Normalising the
   chord](experiments/identities/chord.md) cancels the arc sine in
   Clairaut's constant against the arc differential. Investigate the
   short series and single Newton refinement that share this representation
   and avoid calculating the headings. An independent residual check
   decides whether to accept the proposal.
6. **Floating-point bounds for short arcs.** The [numerical techniques](CITATIONS.md#numerical-methods)
   are established. The possible contribution lies in the operation-specific
   bounds for [inverse quadrature](#rounding-the-inverse-integrals) and
   [normalised walks](#normalised-walks). They account for node evaluation,
   rounding and truncation in the evaluation order used by Skarn.
7. **Exact spherical coplanarity for binary64 degree inputs.** The
   [cyclotomic identities](https://kconrad.math.uconn.edu/blurbs/galoistheory/cyclotomic.pdf#page=9)
   are standard. Skarn's [sparse determinant test](src/sphere.rs)
   groups 48 terms by exponent modulo `12 × 2¹⁰⁷⁴` and reduces each
   group modulo Φ₃₀. The question is whether this application to
   [great-circle incidence](#incidence-and-coincidence) has precedent.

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

As a numerical cross-check, evaluating the series for G through degree
100 and taking its coefficient suffix sums agreed with the divided
difference to within `10⁻¹¹⁰` in absolute value in 512-bit Arb arithmetic.
The 1,048 cases used `x = i/128` for `0 ≤ i ≤ 128` plus `2⁻⁷⁰` and
`1−2⁻⁷⁰`, at binary64 flattenings `±0.02`, `±0.016`, `±10⁻⁸`,
`−0.0034` and WGS84. The [production series](#regional-edges-on-spheroids)
uses lower degrees with its own error budget.

## Implementation plan

**Steps 1–5 are implemented.** The [frozen vertices](tests/fixtures/polar.txt)
exercise both sides of the old cutoff through Rust and Python. The
[polar integral](src/polar.rs) remains an independent test reference.
The [general integral](src/geodesic/area.rs) applies throughout the
supported flattening range. The [spherical kernel](src/sphere.rs)
handles walks, shortest edges, subdivision and signed solid angles.

The initial internal targets are 10⁻¹³ degrees for angles and 16 binary64
epsilons of relative error for scaled lengths and areas. The
[scale calculation](src/numeric/mod.rs) separates mantissa and exponent.
For positive walk distances it currently accepts a difference between
the distance and radius binary exponents of −1021 through 50. This keeps
the scaled mantissa normal and the quadrant count exactly representable.
More extreme ratios raise a precision error.

Point queries and edge lengths use the [native kernel](src/geodesic/mod.rs).
After the [short arc check](#short-arcs-for-point-queries), the general
[integrals](src/geodesic/series.rs) use maximum degrees 12, 21, 25
and 50 at the four arithmetic levels. For `|k²| < 1/128` the corresponding
degrees are 8, 14, 18 and 37. The [line](src/geodesic/line.rs) shares
its frame and constants across the direct solve. Subsegments retain the
original origin, heading and distance offset. GeographicLib is now a
test-only dependency. The [topology regressions](tests/topology.rs) and
[Python tests](python/tests/test_topology.py) cover issues 001, 003,
005, 006 and 007. The public polar bands still cover issue 002.
Area bounds apply to the stored vertices. Sampling and rounding of
constructed geometries remain separate sources of error.

Step 5 repeated the 20,000 segment pairs and 12,000 contact groups
above. The independent review also tested 840 offset cut decisions
against GeographicLib 2.5 and 1,200 pairs of spherical triangles
against Boolean area and membership identities.

Step 3 tests include [20 WGS84 cases](tests/fixtures/geodesics.txt)
and [14 oblate and prolate cases](tests/fixtures/limits.txt). They check
both forward azimuths, endpoint reconstruction, path reversal, reduced
length and scales. Additional tests cover derivative composition,
multi-turn walks, cut thresholds, opposite poles and precision exhaustion.

Each stage should be independently testable. Use GeographicLib for
comparisons in tests. Never use it to resolve an inconclusive native
calculation.

1. **Demonstrate detection first.** Freeze the actual vertices for the
   polar bands as exact binary inputs, independent of future `walk`
   changes. Add the thin triangle at latitude 89.9° with longitudes
   0°, 180°, 180° + 2 × 10⁻⁹° (reference signed area about
   +0.004354804702 m²). Implement the bounded sum and decision procedure
   against the polar reference. Force both a retry and exhaustion. Verify
   rotations, reversal, holes, near-full complements, equal halves and
   both sides of the old cutoff. No uncertain sign may reach a modulo
   operation. This tests the contract before the general solver exists.
2. **Build the numerical primitives and sphere.** Add internal Rust
   modules for bounded arithmetic, angles, scale factors, compensated
   accumulation and precision limits. Implement exact special cases and
   the spherical kernel. Test analytic great circles, octants, hemispheres,
   longitude wrap, polar bearing frames, antipodes and extreme radii.
   Issue 008 (`a = 0.5 m`, walk `10³⁰⁸ m`) must resolve or fail with a
   distance or precision error.
3. **Implement the spheroidal line and inverse.** Add the integrals and
   derivatives, direct solve, then inverse and tie classification. Compare
   distances, both azimuths, positions, reduced lengths and scales with
   [Karney's geodesic test data](https://geographiclib.sourceforge.io/geod.html)
   and held-out cases for prolate and oblate limits. Check endpoint
   reconstruction, path reversal, splitting, multi-turn walks and
   derivative identities. Migrate point queries and length calculations
   and test the [point query API](#api-decisions-before-switching-callers)
   in Rust and Python.
4. **Generalise area.** Implement `H`, total surface area, bounded edge
   integration, orientation and joint accumulation for all boundaries.
   Test invariance under anchor changes and edge subdivision. Require
   agreement with the independent polar and spherical references within
   the reported bounds. Repeat step 1 through both public APIs once
   preparation and topology also use checked predicates.
5. **Migrate topology and buffers.** Share the finite-arc classifier
   across all consumers. Migrate preparation, membership, overlap, graph
   splitting, overlay, then buffers. Run the issue regressions above plus
   operand permutations, Boolean identities, area conservation, nested
   holes, tangent contacts and reversed genuine overlaps. Force precision
   exhaustion inside a split and verify that no partial geometry escapes.
6. **Optimise and verify the distribution.** Benchmark in release
   mode against the current version, then optimise coefficient reuse,
   repeated line positions, fast series and spatial pruning. Track
   latency, throughput, allocations, retry rate and failures for ordinary
   and difficult inputs separately. Include Rust kernels and Python calls,
   varying vertex count and buffer resolution. Require unchanged decision
   tests. Keep `geographiclib-rs` test-only and recheck
   `cargo tree --workspace -e normal,build` and a clean wheel install.
   Update the README with measured accuracy and the new API conventions.

   The [fixed benchmarks](benchmarks/README.md) and
   [initial results](benchmarks/results/README.md) cover the measurement
   part of step 6. The comparison pins the GeographicLib-backed
   implementation at `0f68fe8`. It separates matching results, numerical
   and topological differences, and expected error paths. The
   [first optimisation pass](benchmarks/results/optimised/README.md)
   adds the native baseline at `545b9d6` and records the remaining
   costs. The [point query pass](benchmarks/results/points/README.md)
   compares the short arc solver with the preceding build at `0791212`.
   A clean installation of the measured Linux wheel passed the
   Python suite. The workspace's normal and build dependencies exclude
   GeographicLib. Testing other platforms and further optimisation remain
   open.

   The [single-query study](experiments/bounds/README.md) led to a
   [quadratic distance correction](#accepting-an-inverse-solution) and a tighter
   [quadrature bound](#short-integrals). Scalar and packed inverse queries
   share a longitude trial, compensated tangent, norm and final product.
   That solver used compensated arithmetic at each walk quadrature node.
   The [measurements and accuracy checks](benchmarks/results/bounds/README.md)
   compare these changes against the vectorised solver at `e146574`.

   A [follow-up study](experiments/bounds/next/README.md) compares
   analytical bounds for walk integrals, rotations, output rounding
   and the general inverse solver against `02fa29f`. It also derives
   candidate remainders for longer walks and the short-edge area
   correction. The [normalised walk](#normalised-walks) now uses the
   amplitude of `z(v)` to tighten the study's error bound. The
   [walk benchmarks](benchmarks/results/walks/README.md) compare the
   two solvers, including the cost of retries.

   The [analytical shortcuts](benchmarks/results/identities/README.md)
   compare against `9027a4b`. They cover the chord proposal, direct
   small-ring integration, graph order, strip orientation and membership,
   crossing construction and buffer offsets.

### API decisions before switching callers

* **Fallible point queries.** The public Rust methods now return
  `Result`. Python returns the successful value or raises an exception.
  The bindings map `Error::InsufficientPrecision` to `InsufficientPrecisionError` and
  `Error::AmbiguousGeodesic` to `AmbiguousGeodesicError`, both subclasses
  of `ValueError`.

  > Agreed. We can break API compatibility and switch to `Result`, and make
  > Python calls throwing.

* **Multiple shortest paths.** For distinct positions with a proven tie,
  return the common distance from `distance`. Report ambiguity from
  `bearing` and `inverse`. Keep rejecting ambiguous edges in line strings
  and rings with `Error::AmbiguousSegment`.

  > For the case where the shortest geodesic is ambiguous and we can detect
  > that, raising an ambiguity error sounds good to me.

* **Convention for coincident positions.** Return `0.0` for the
  bearing so callers always receive a number on success. This gives
  `distance` and `bearing` the Rust return type `Result<f64, Error>` and
  `inverse` the type `Result<(f64, f64), Error>`, removing the inner
  `Option`. Keep `Coincident` distinct inside the solver. A zero-length
  path has no direction. Callers that need to distinguish coincidence
  from due north can use `inverse` and check the distance.

| Positions | `distance` | `bearing` | `inverse` |
| --- | --- | --- | --- |
| Same position, including different longitudes at the same pole | `0.0` | `0.0` | `(0.0, 0.0)` |
| Distinct with a unique shortest path, however short | `d` | `α` | `(d, α)` |
| Distinct with multiple shortest paths | `d` | Ambiguity error | Ambiguity error |

Each method reports insufficient precision if it exhausts its work budget
without resolving the requested result. For example, `distance` can succeed
while the solver still cannot tell which of two paths is shorter. In that
case `bearing` and `inverse` report insufficient precision. An ambiguity
error requires proof of a tie.

Determine coincidence from the stored positions after longitude wrapping.
Neither a rounded zero distance nor the segment tolerance establishes
coincidence. The [line tests](tests/lines.rs) preserve resolvable
displacements of 10⁻¹⁹° from the origin. In both languages test those
displacements, exact coincidence, a due-north path, antipodes on a sphere,
the WGS84 tie from (0°, 0°) to (179.8°, 0°) and forced precision exhaustion.

### Verification

The baseline passed 39 Rust integration tests, one doctest and 20 Python
tests. Rebuild the extension when checking a change.

```sh
cargo test --workspace --release --locked
maturin develop --release --locked
python -m unittest discover -s python/tests
```

Use integration tests for public behaviour and small unit tests for
bounds, branch decisions and identities. Compare against higher-precision
independent enclosures where available. A disjoint interval is a failure.
Overlapping estimates, random agreement and round trips alone cannot
prove a bound. Record worst cases with their inputs and keep them as
regressions. Track the fraction of resolved answers too, so a solver that
always declines cannot pass by avoiding errors.
