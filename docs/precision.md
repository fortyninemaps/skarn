# Precision and error

Skarn treats stored coordinates, spheroid parameters and other numeric
inputs as exact. The error bounds cover the calculation through the final
rounding to a Python `float` or Rust `f64`. Every successful measurement
meets the applicable limit. An unresolved accuracy check results in
[insufficient precision](#when-a-calculation-fails).

- [Default limits](#default-limits), [area limits](#choosing-an-area-limit), [absolute limits](#choosing-an-absolute-limit) and [bearing accuracy](#bearing-and-inverse-accuracy)
- [How Skarn checks an answer](#how-skarn-checks-an-answer)
- [Rounding](#tracking-rounding-errors), [corrections](#carrying-corrections-through-a-calculation) and [cancellation](#preserving-small-differences)
- [Approximation errors](#bounding-an-approximation) and [equation solving](#checking-a-proposed-solution)
- [Refinement](#refining-a-calculation) and [a worked example](#a-quarter-turn-at-three-error-limits)
- [Distances and bearings](#distance-without-a-bearing), [walks](#walk-endpoints), [lengths](#lengths-and-perimeters) and [areas](#areas-and-nearly-equal-halves)
- [Contact and boundaries](#contact-and-boundaries) and [constructed geometries](#constructed-geometries)
- [When a calculation fails](#when-a-calculation-fails)

## Default limits

Skarn uses two kinds of error limit. An **absolute** limit allows a fixed
difference in the result's units. A **relative** limit scales with the magnitude
of the exact answer. Skarn returns measurements in binary64, the standard
double-precision format. The symbol $\varepsilon$ stands for the gap between 1
and the next larger binary64 number, $2^{-52} \approx 2.22 \times 10^{-16}$.

The equatorial radius sets the length unit. A radius in miles gives
linear limits in miles and absolute area limits in square miles. WGS84 uses
metres and square metres.

The default linear allowance $d$ is an absolute limit stored on the
spheroid. WGS84 and GRS80 use **1 mm**. Clarke 1866, Bessel 1841 and
Airy 1830 use **10 m**. A [custom surface](api.md#spheroids-and-points)
requires a positive, finite $d$ in the chosen length unit.
An explicit linear limit replaces $d$ for the requested measurement.

Each spheroid stores one positive, finite area limit, independent of $d$.
The built-in models use a relative fraction $r = 16\varepsilon$.
[Custom models](api.md#spheroids-and-points) accept either a relative
fraction $r$ or an absolute allowance $A$ in square units.

| Result | Default maximum numerical error |
| --- | --- |
| `distance` | $d$ in shortest distance |
| `bearing` | $d$ in the position of a destination reached by a shortest route in that direction |
| `inverse` | $d$ in a single destination reached by the rounded distance and bearing together |
| `walk` | $d$ in surface distance to the exact endpoint |
| `length`, `perimeter` | $d$ for the whole sum |
| `area`, `signed_area` | $r$ times the magnitude of the exact result or a fixed $A$ |
| `surface_area` | $r$ times the exact surface area or a fixed $A$, with no per-call override |

Coincident points have zero distance and zero bearing. A full region
has zero perimeter. An empty region has exactly zero area.

## Choosing an area limit

A relative limit preserves the same fractional accuracy across scales
and units. For a target of 10 m² over 10 million km², divide 10 m²
by $10^{13}$ m² to obtain $r = 10^{-12}$.
`WGS84.area(region, max_relative_error=1e-12)` applies this fraction
to one measurement.

| Exact area | Allowance at $r = 10^{-12}$ |
| --- | ---: |
| 1 hectare | $10^{-8}$ m² |
| 1 km² | $10^{-6}$ m² |
| 1 million km² | 1 m² |
| 10 million km² | 10 m² |

For a region with holes, the fraction applies to the remaining area.
A [thin band](#areas-and-nearly-equal-halves) can therefore require much
more precision than either boundary alone.

A looser relative limit can reduce calculation time. At $10^{-6}$,
a compact 3 km ring can often use a tangent plane, while a continental
ring can use fewer terms in the ellipsoidal integral. Shape and proximity
to a pole also affect the [choice of method](algorithms.md#choosing-a-method-for-a-relative-area-limit).
The same final error check applies to every method.

An absolute limit suits a fixed allowance across a set of parcels.
For example, `WGS84.area(parcel, max_absolute_error=0.01)` allows 0.01 m²
in the entire result. Each [override](api.md#accuracy-goals) replaces the
spheroid default. Relative and absolute allowances never add together.
At continental scales, rounding alone can exceed a small absolute limit.

## Choosing an absolute limit

Use the [Python keywords or Rust measurement view](api.md#accuracy-goals) to set
a positive, finite maximum error in place of the default for a given
output. A ten-centimetre limit on `length` applies once to the entire
path. A looser limit can reduce the work required. A stricter limit
can require further calculation or fail even when the default succeeds.

### Bearing and inverse accuracy

Keep the start fixed. A bearing qualifies if a shortest route with
that initial heading ends within $d$ of the target. For `inverse`, the
route must also have the returned length. Ambiguity at the original
target still prevents a bearing.

For ordinary local and regional routes of length $s$, a heading error
of $\eta$ radians moves the endpoint by at most $s\eta$ at the same
distance. With a 1 mm allowance a bearing alone can pass at about
$5.73\times10^{-6}$ degrees over 10 km and $5.73\times10^{-8}$ degrees
over 1,000 km. These are sufficient bounds. Near opposite points,
different headings can converge on the same neighbourhood.

For a rounded distance $r$ and bearing error $\eta$, the
[combined bound](math.md#endpoint-error) is

```math
\sqrt{(r-s)^2 + \bigl(\max(r,s)\eta\bigr)^2}.
```

For instance, 0.8 mm of distance error and 0.8 mm of transverse error
give a bound of 1.13 mm. Separate scalar calls can pass a 1 mm test
while the pair needs refinement. From (−123°, 49°) to (−73°, 40°) on
WGS84 the first [polynomial trial](algorithms.md#polynomial-point-queries)
suffices for distance. Bearing and inverse take a second trial.

Near the far side of the spheroid, even rounding a distance upwards
can extend the path beyond the last point at which the route is
shortest. Skarn can shorten the returned distance within the budget
to preserve this guarantee. A bearing alone needs no representable
length and can succeed even when the distance would underflow.

### Example

On a sphere of radius one metre, a quarter turn along the equator measures $\pi/2$
metres. The nearest binary64 number is about $6.12 \times 10^{-17}$ metres away
from that value.

```python
from skarn import InsufficientPrecisionError, Point, Spheroid

s = Spheroid.sphere(1, default_linear_error=0.001)
a, b = Point(0, 0), Point(90, 0)
print(s.distance(a, b, max_error=7e-17))  # 1.5707963267948966
try:
    s.distance(a, b, max_error=6e-17)
except InsufficientPrecisionError:
    print("No float is close enough.")
```

No binary64 value meets the second limit. The [refinement example](#a-quarter-turn-at-three-error-limits)
traces both calls. The [accuracy tests](../tests/accuracy.rs) cover the
same rounding constraint for distances, path totals and areas.

## How Skarn checks an answer

### Enclosing the result

An **enclosure** is a range $[\mathrm{lo}, \mathrm{hi}]$ known to contain the
mathematical answer. For a proposed rounded result $v$, the largest possible
error over the enclosure is the distance to the farther endpoint.

```math
\text{error} = \max\bigl(\lvert v - \mathrm{lo}\rvert, \lvert\mathrm{hi} - v\rvert\bigr)
```

For an absolute goal, this error must be at most the requested limit.
For a relative goal, Skarn uses the smallest possible magnitude in the
interval. For example, if $0 < \mathrm{lo} \le \mathrm{hi}$, the relative area check
requires $\text{error} \le r \times \mathrm{lo}$. The [interval calculation](../src/numeric/interval.rs)
rounds the possible error upwards and the available allowance downwards.

### Measurements and geometric decisions

A measurement limit controls the error in a reported number. Geometric
decisions such as the order of crossings require a definite answer.

Suppose two crossings, $X$ and $Y$, lie on the same edge. Distances
from the start of the edge could have the following bounds in metres.

| Calculation | Distance to $X$ | Distance to $Y$ | Order |
| --- | --- | --- | --- |
| Initial | 9.99–10.01 | 10.00–10.02 | Unresolved |
| Refined | 9.998–10.001 | 10.006–10.010 | $X$ before $Y$ |

Each initial midpoint lies within one centimetre of every value in
the corresponding interval. The intervals overlap, so either crossing
could come first. After refinement, the upper bound for $X$ lies below
the lower bound for $Y$.

When rounded coordinates leave the order ambiguous during a Boolean
operation, Skarn [compares distances along the original edge](../src/geodesic/topology.rs).
An unresolved comparison triggers a retry at higher precision. Changing
a measurement limit cannot settle the order.

### Tracking rounding errors

Skarn rounds lower bounds down and upper bounds up. This **outward
rounding** keeps the exact result inside the interval, even between
representable numbers.

For example, the exact sum $1 + 2^{-54}$ lies between two consecutive
binary64 numbers, $1$ and $1 + 2^{-52}$. Ordinary addition rounds the
sum to $1$. The [TwoSum algorithm](../CITATIONS.md#numerical-methods)
recovers the exact remainder whenever the sum of two finite operands
does not overflow.

```math
\begin{aligned}
s &= 1, \qquad r = 2^{-54} \\
s + r &= 1 + 2^{-54}.
\end{aligned}
```

The positive remainder places the exact sum above the rounded sum.
Skarn retains $1$ as the lower bound and uses the next binary64 number,
$1 + 2^{-52}$, as the upper bound. A negative remainder would require
moving the lower bound down. A zero remainder proves the addition exact.

For a rounded product $p$ of two numbers $a$ and $b$, a **fused
multiply-add** evaluates $ab-p$ with a single final rounding. The sign
of this residual determines which bound to adjust. Similar checks use
$a-qb$ for a quotient $q$ with positive divisor $b$, and $a-h^2$ for a
square root $h$. An extremely small residual can round to zero. When such
underflow is possible, the [interval operations](../src/numeric/interval.rs)
widen the bounds even for a zero residual.

### Carrying corrections through a calculation

Rounding both endpoints after every operation can widen an interval
considerably. Short-arc calculations also use [ball arithmetic](../src/numeric/ball.rs).
A ball represents an interval with three binary64 numbers.

| Component | Meaning |
| --- | --- |
| Leading value $v$ | The main approximation |
| Correction $c$ | Low-order digits recovered during arithmetic |
| Radius $r$ | An upper bound on the remaining absolute error |

The centre is $v+c$. The exact value lies in

```math
[v+c-r,\;v+c+r].
```

The correction can be positive or negative. Discarding the correction
and using $v$ alone would require an error allowance of at least
$|c|+r$ to cover the same interval.

For `distance` and `walk`, a sufficiently large linear limit permits the
short integral solver to try a [single binary64 centre](math.md#linear-limits-on-short-point-queries).
The radius includes any discarded correction and a larger rounding
allowance at each step. An inconclusive bound triggers a new calculation
with corrections from the original inputs. For `bearing` and `inverse`,
the short integral solver retains corrections throughout.

For two balls with centres $A$ and $B$ and radii $r$ and $s$, the
uncertainty inherited from the operands depends on the operation.
Let $|\delta A| \le r$ and $|\delta B| \le s$ bound the two errors.
The error in the sum is at most $r+s$. For multiplication, each
error also scales with the other operand. Expanding the product gives

```math
\begin{aligned}
(A+\delta A)(B+\delta B)-AB
  &= A\,\delta B + B\,\delta A + \delta A\,\delta B, \\
\lvert (A+\delta A)(B+\delta B)-AB\rvert
  &\le |A|s + |B|r + rs.
\end{aligned}
```

Skarn adds an allowance for rounding the correction and computing the
radius. Division can amplify uncertainty sharply near zero. The short-arc
calculation requires a positive denominator sufficiently far from zero.
A failed check triggers a retry. The
[arithmetic bounds](math.md#arithmetic-and-angles) give the allowances
for each operation.

### Preserving small differences

Subtracting two nearly equal quantities can leave a difference smaller
than the rounding errors in the operands. This loss of significant
digits is called **cancellation**. Retaining small terms or changing
the form of an expression can preserve the difference.

For example, consider a longitude change from $10^{-20}$ degrees east
to 180° west. Ordinary binary64 subtraction gives $-180^\circ$.
The exact difference of the stored values is slightly more negative,
so the shorter span runs eastwards. Skarn [retains the subtraction
remainder](../src/numeric/angle.rs) and wraps the difference to
$180^\circ$ with a correction of $-10^{-20}$ degrees. Only a zero
correction at $180^\circ$ or $-180^\circ$ indicates an exact half turn.

For small angles $x$, the rounded value of $\cos x$ can equal 1 even
when $x$ is nonzero. The [spherical solver](../src/sphere.rs) uses
the following identity near zero to preserve the small difference.

```math
1-\cos x = \frac{\sin^2 x}{1+\cos x}.
```

### Bounding an approximation

Replacing an infinite series with a finite sum can introduce
**approximation error** even in exact arithmetic. Skarn encloses the sum of the retained
terms, then widens the interval by a bound on the omitted terms.

The [geodesic integrals](algorithms.md#on-a-spheroid) share an expansion
variable $x=k^2\sin^2\sigma$. A bound $|k^2|\le q<1$ guarantees
$|x|\le q$ over the entire arc. Each coefficient has magnitude at most
one. For an arc spanning $\Delta\sigma$ radians on the auxiliary sphere,
the [bound after degree $N$](math.md#power-moments-and-truncation) is

```math
|\Delta\sigma|\,\frac{q^{N+1}}{1-q}.
```

Each additional power multiplies this bound by $q$. The [general
solver](../src/geodesic/series.rs) uses a shorter series when the
upper bound on $|k^2|$ lies below $1/128$. At higher precision,
retaining more terms reduces the approximation error as rounding
errors decrease.

For point and length measurements and the inverse problem on area edges,
the first two precisions can evaluate the
[power moments](math.md#compensated-power-moments) with a
compensated centre and an error radius. The radius includes uncertainty
in the inputs, the cached coefficients and the arithmetic. The same
bound on omitted terms applies to both methods. A failed range check
selects the interval calculation at the same precision.

The [angle routines](../src/numeric/angle.rs) first subtract a multiple
of a quarter turn. The remaining angle determines the number of terms
needed for sine and cosine. A shorter series requires a bound on the
whole interval of possible angles, even when the midpoint rounds to zero.

For point, length and area measurements, the first two precisions can use
a [compensated centre and error radius](math.md#compensated-angle-evaluation)
for the reduced angle. A proposed arctangent is checked by rotating
back and bounding the residual. If the check fails, the interval series
evaluates the same input at the same precision. General calculations
for geometric constructions and orientation retain the interval series.
The [area correction](math.md#bounded-edge-integration) uses the full
reduced-latitude intervals and retains the same truncation bound.

For [short arcs](algorithms.md#short-arcs-and-path-lengths) on a
nonspherical surface, the integral solver uses a weighted sum of
samples. One bound covers input uncertainty and rounding during
evaluation and summation. A second bounds the difference between the
exact weighted sum and the integral.
The [quadrature rule](../src/geodesic/local/quadrature.rs) uses an upper
bound on the arc length to select one to five samples per step. When a
walk takes [two steps](math.md#normalised-walks), the second step
includes the uncertainty from the first. An inconclusive bound at
either step requires a fresh calculation from the original starting point.

### Checking a proposed solution

For an equation $F(x)=0$, the **residual** $F(x_0)$ measures the mismatch
at a proposed solution $x_0$. A small residual can correspond to a large
error in $x_0$ where the function changes slowly.

Suppose an interval contains both $x_0$ and the solution $x_*$.
If $|F(x_0)| \le R$ and the slope satisfies $|F'(x)| \ge m > 0$
throughout the interval, the mean value theorem gives

```math
|x_0-x_*| \le \frac{R}{m}.
```

For a residual bounded by $10^{-12}$, a minimum slope of $0.5$ limits
the error to $2\times10^{-12}$. A minimum slope of $0.001$ gives a
much larger bound of $10^{-9}$.

The [longitude solver](../src/geodesic/inverse.rs) can narrow the
search interval when the residual has a definite sign. When the
residual interval contains zero, the sign gives no basis for
discarding either side. The solver can instead bound the slope over a
neighbourhood of the trial value and [verify that the solution lies
inside](algorithms.md#solving-for-longitude). An inconclusive check
can require higher precision. The remaining uncertainty propagates
separately into distance and bearing.

## Refining a calculation

### Sources of uncertainty

| Source | Refinement |
| --- | --- |
| Rounding during arithmetic | Recompute with more precise interval endpoints |
| Omitted terms in a series | Retain more powers |
| Variation between integration samples | Select a rule with more samples for a longer arc |
| Uncertainty in a solution | Narrow the interval containing the root |
| Cancellation | Evaluate an equivalent expression that preserves small differences |
| An inconclusive short-arc calculation | Try the [next eligible solver](algorithms.md#solver-order-for-point-queries) with the original inputs |

Some choices, such as the number of integration samples, precede the
calculation. Other refinements follow a failed check. For example,
a [path length](#lengths-and-perimeters) can require a more precise
calculation for just one edge.

### Increasing working precision

The [general geodesic solver](../src/geodesic/mod.rs) normally starts
with binary64 interval endpoints. [Area measurements](algorithms.md#choosing-the-first-precision)
can start with double-double endpoints and try binary64 on a retry.
An unresolved accuracy or geometric check can trigger another pass.
Each retry evaluates the affected expressions from the original inputs.
Converting a rounded result to a wider representation would preserve
the earlier error.

| Arithmetic | Representation of each endpoint | Maximum degree of the geodesic series |
| --- | --- | ---: |
| Binary64 | 53 significant binary digits | 12 |
| [Double-double](../src/numeric/double.rs) | Two binary64 components, with 100 working bits | 21 |
| [Fixed point](../src/numeric/interval.rs) | Integer multiples of $2^{-128}$ | 25 |
| Fixed point | Integer multiples of $2^{-256}$ | 50 |

Double-double arithmetic keeps a leading value and a correction for
**each endpoint**. Outward rounding of the corrections preserves the
enclosure. Skarn caches series coefficients by spheroid and precision.

Fixed-point addition is exact on a common grid. Multiplication, division
and square roots generally require outward rounding to grid points.
The grid spacing is constant. Binary64 spacing decreases towards zero
until the smallest normal number. A tiny difference can therefore
remain distinct from zero in binary64 but fall below a single step
on the finest fixed-point grid.

If both compensated passes leave a [directed area](../src/area.rs)
unresolved, Skarn repeats the measurement with interval series in
binary64 and then double-double before switching to fixed point.
Each attempt checks the complete boundary sum, the selected side
and the requested error limit.

Iteration counts and working precision are bounded. An unresolved
check after the last available retry gives an
[insufficient precision error](#when-a-calculation-fails).
Invalid inputs and proven ambiguities require no precision retry.

### A quarter turn at three error limits

For the [unit sphere example](#example), the two adjacent binary64
numbers bracketing $\pi/2$ are approximately 1.5707963267948966 and
1.5707963267948968. The gap is about $2.22\times10^{-16}$ metres.
The first number lies about $6.12\times10^{-17}$ metres below the
exact distance.

The initial enclosure suffices for the example's default limit. With a tighter
limit, the gap between binary64 endpoints can exceed the entire error
allowance. A dash indicates a precision level that Skarn skips.

| Error limit | Binary64 | Double-double | 128 fractional bits | 256 fractional bits |
| --- | --- | --- | --- | --- |
| Default (0.001 m) | Accepted | — | — | — |
| $7\times10^{-17}$ m | Retry | Accepted | — | — |
| $6\times10^{-17}$ m | Retry | Retry | Retry | Insufficient precision |

Both successful calls return `1.5707963267948966`. The second call
requires a narrower enclosure to establish the accuracy of the same
rounded value. The third limit falls below the error of the nearest
representable output.

For a sphere of radius $2^{44}$ metres, the rounding error in the
same quarter turn grows to about 0.001077 metres. A limit of 0.001
metres then fails even for the nearest representable distance.

### Converting to output units

Skarn splits the equatorial radius into a multiplier and a power of two,
$a = m \times 2^e$ with $0.5 \le m < 1$. A length interval is multiplied
by $m$ and an area interval by $m^2$. Applying the power of two last
avoids overflow when $a^2$ exceeds the binary64 range but the area fits.

The [conversion](../src/numeric/mod.rs) brings the rounded output back
to the scale of the interval for the error check. Scaling an absolute
limit back to the same units requires rounding down to avoid relaxing
the limit. Very small numbers near zero can have fewer significant
digits than usual. A representable result can still fail a relative
accuracy check.

## Distance without a bearing

Consider two destinations on WGS84 measured from (0°, 0°).

| Destination | `distance` to the nearest metre | `bearing` |
| --- | ---: | --- |
| (179.8°, 0°) | 20,000,239 m | Two equally short routes, so the bearing is ambiguous |
| (179.8°, ${10^{-200}}^\circ$) | 20,000,239 m | The tiny shift breaks the symmetry, but Skarn runs out of precision |

The [distance solver](../src/geodesic/mod.rs) can use a nearby pair of
points whose shortest distance is easier to establish. The triangle
inequality bounds the change in distance by the sum of the distances
the endpoints moved. Skarn checks the widened interval
against the original goal. The displacement gives no comparable bound
on the bearing. A segment still needs a unique shortest route.

## Walk endpoints

Skarn bounds the length of a route from the exact endpoint to the
returned point. The [polynomial walk](math.md#one-integral-evaluation-per-walk)
adds the remaining distance along the line, the longitude correction
error and the displacement of the rounded coordinates measured via the
auxiliary sphere. The other solvers can bound a route along a meridian
to the returned latitude and then along that parallel. The shortest
distance can be no longer than either route.

Let $\delta\varphi$ and $\delta\lambda$ bound the latitude and wrapped longitude differences in
radians, and let $\varphi$ be the returned latitude. Across the supported range
of flattenings, a [conservative upper bound](math.md#requested-accuracy-for-measurements)
in the same unit as the equatorial radius $a$ is

```math
1.05\,a\left(\delta\varphi + \delta\lambda
  \min\left(1,\frac{\pi}{2} - \lvert\varphi\rvert\right)\right).
```

The longitude term shrinks towards either pole, where all longitudes
meet. The bound includes rounding the returned coordinates. Each call
treats the supplied values as exact. Passing a rounded bearing and
distance from `inverse` to `walk` can introduce additional error in
the final position. The two limits add, giving a bound of 2 mm with
the WGS84 defaults.

## Lengths and perimeters

For `length` and `perimeter` the target is the sum of the exact shortest
distances between the stored vertices. A perimeter includes the closing
edge of every ring, including holes.

For a single edge, the chord or polynomial distance calculation can
also establish a unique shortest route. For multiple edges,
the [first pass](../src/geodesic/length.rs)
divides the allowance by the edge count to screen Cartesian chords.
For example, a 1 mm limit across 1,000 edges gives about 1 micrometre
per edge. Edges with larger bounds go to the integral solver, which
targets a relative error of $12\varepsilon$ per edge. These targets
guide refinement. Only the final rounded total must meet the limit.

The [accumulator](../src/numeric/interval.rs) sums lower and upper bounds
separately, in units of the equatorial radius. Each binary64 sum keeps
a running correction for the digits lost during addition. The lower
correction rounds down and the upper correction rounds up.

If the chord intervals leave the total or the range of a prefix
uncertain, Skarn retries with the integral solver for all edges.
If the total remains too uncertain, Skarn can recompute every edge
and retain the higher precision throughout summation. On the finest
fixed-point grid, a tiny edge can still have a tighter bound from the
first pass. Skarn can [recover that bound](math.md#total-length-and-perimeter)
and round the endpoints outwards onto the grid.

Adding separate `distance` results rounds each edge to binary64 in
the chosen unit. The `length` calculation converts the total once.
Even an edge too small to represent individually can contribute to
the total.

## Areas and nearly equal halves

For a narrow band between two boundaries, measure the `difference`
directly. Subtracting two nearly equal rounded areas can lose most
of the significant digits. For example, consider a large rectangle
with a small inset on all four sides.

```python
from skarn import Point, Ring, WGS84

def rectangle(inset):
    west, east = 10 + inset, 21 - inset
    south, north = 30 + inset, 36 - inset
    return Ring([
        Point(west, south), Point(east, south),
        Point(east, north), Point(west, north),
    ])

outer = rectangle(0)
inner = rectangle(2**-37)
band = WGS84.difference(outer, inner)
print(WGS84.area(outer) - WGS84.area(inner))  # 2.562744140625
print(WGS84.area(band))                       # 2.5627612791989334
```

Each rectangle covers about 684 billion square metres. The band covers
less than three square metres. Skarn adds the [directed contributions](algorithms.md#directed-area)
from both boundaries before rounding the band's area. The second result
agrees with the [independent integration](../tests/area.rs#L472-L525)
for these vertices.

An error in the sign of a tiny directed sum could select almost the
whole surface instead of a narrow band. Skarn checks the sign before
selecting a side and checks the accuracy of the excluded area as well.
When the magnitude can reach half the surface, both scaled interval
endpoints must round to the same number.

Near half the total surface area $S$, the required decisions differ.

- `area` measures the selected side, including areas larger than $S/2$.
- `orientation` reports `"hemisphere"` in a band of $8 \varepsilon \times (S/2)$ on either
  side of half, about 0.45 m² on WGS84.
- `signed_area` must determine the smaller side even within that band.
  Skarn can cancel symmetric contributions and compute the difference
  from $S/2$ directly. Only proven equality permits a fixed sign convention
  based on the polar integral. Reversal flips the sign. An unresolved
  comparison can cause a precision error regardless of the area limit.

## Contact and boundaries

The **contact tolerance** defines which points count as touching. For an
equatorial radius $a$, the tolerance is $\tau = 64 \varepsilon a$, about 91 nanometres
on WGS84. The tolerance applies to `point_on_segment`, `segments_intersect`, and the
boundary check in `contains` and `covers`. A point within this distance of
a boundary is covered and fails the strict interior test.

For example, take a segment along the equator from 0° to 80° east. A
second segment runs north along 60° east. The [segment tests](../tests/topology.rs)
show the effect of moving the southern endpoint of the second segment.

| Southern endpoint latitude | Gap on WGS84 | `segments_intersect` |
| --- | ---: | --- |
| $7 \times 10^{-13}$ degrees north | about 77 nm | True |
| $9 \times 10^{-13}$ degrees north | about 100 nm | False |

Skarn must still determine on which side of the threshold the gap lies.
If the distance enclosure straddles the threshold, the test needs more
precision. Changing a measurement limit leaves $\tau$ unchanged.

Two places can be close enough to count as touching and still be distinct
vertices. Path overlap, ring validation and Boolean operations preserve
that distinction. A narrow gap remains a gap and a shared interval shorter
than $\tau$ still counts for `overlaps`.

## Constructed geometries

The measurement limits apply to the geometry defined by the stored vertices.

- A [Boolean operation](algorithms.md#combining-regions) can create new
  vertices. **Rounding the coordinates** must preserve the order
  of crossings and keep distinct intersections separate. For some
  [crossings](math.md#constructing-crossings), both endpoints of each
  coordinate interval must round to the same binary64 value. Skarn
  can reject a construction if two crossings collapse onto one point.
  The area limit covers the polygon with rounded vertices and excludes
  the change in shape caused by rounding.
- A [buffer](algorithms.md#buffers) joins sampled points by geodesic edges.
  The **number of samples** changes the shape. A disc of radius 100 m
  around (−123°, 49°) on WGS84 measures about 20,000 m² with 4 segments,
  31,214 m² with 32 and 31,365 m² with 64. The same numerical accuracy
  goal applies to each polygon. Increase `segments` to refine the shape.

## When a calculation fails

Python raises `skarn.InsufficientPrecisionError` when Rust returns
`Error::InsufficientPrecision { operation, decision }`. The message
identifies the operation and the unresolved check.

- Request only the required outputs. An unresolved bearing need not
  prevent a distance measurement.
- A looser measurement limit may resolve an accuracy failure. No
  measurement limit resolves a genuine tie or selects a side of a boundary.
- If a segment has multiple shortest routes, insert a waypoint along
  the intended path. Skarn reports a proven ambiguity separately.
- A nonzero length or area that rounds to zero or infinity gives
  `LengthOverflow` or `AreaOverflow` in Rust and `ValueError` in Python.
  A looser goal cannot make that value representable.

See [API errors](api.md#errors) for the full mapping and
[the numerical derivations](math.md#numerical-bounds)
for the error bounds.
