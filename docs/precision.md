# Precision and error

Suppose you use two GPS readings to measure a walk. Skarn can put a
tight bound on the error in the distance **between the stored points**.
That bound says nothing about how close the GPS readings were to your
actual positions, or how far you walked between readings.

Skarn treats the stored coordinates, spheroid parameters and other
numeric inputs as exact. It tracks uncertainty introduced by its own
calculations, including the final rounding to a Python `float` or Rust
`f64`. A successful measurement gives you a value that meets the
applicable error limit. If Skarn cannot establish that limit, it can
report [insufficient precision](#when-a-calculation-fails).

- [Default limits](#default-limits) and [choosing an absolute limit](#choosing-an-absolute-limit)
- [How Skarn checks an answer](#how-skarn-checks-an-answer)
- [Distances and bearings](#distance-without-a-bearing), [walks](#walk-endpoints), [lengths](#lengths-and-perimeters) and [areas](#areas-and-nearly-equal-halves)
- [Contact and boundaries](#contact-and-boundaries) and [constructed geometries](#constructed-geometries)

## Default limits

Skarn uses two kinds of error limit. An **absolute** limit allows a
fixed difference in the result's units. A **relative** limit scales with
the magnitude of the exact answer. Skarn returns measurements in binary64,
the standard double-precision format. The symbol `ε` stands for the gap
between 1 and the next larger binary64 number, `2⁻⁵² ≈ 2.22 × 10⁻¹⁶`.

The length unit is the unit of the equatorial radius. If you give the
radius in miles, linear limits use miles and area limits use square miles.
WGS84 uses metres and square metres.

| Result | Default maximum numerical error | What an explicit limit controls |
| --- | --- | --- |
| `distance`, distance from `inverse` | `16 ε` relative | Distance in the chosen length unit |
| `length`, `perimeter` | `16 ε` relative to the whole sum | Total length in the same unit |
| `area`, `signed_area` | `16 ε` relative to the magnitude of the result | Total area in square units |
| `surface_area` | `16 ε` relative | Uses the default only |
| `bearing`, bearing from `inverse` | 10⁻¹³ degrees | Degrees around the compass |
| `walk` | 10⁻¹³ degrees in each coordinate | Surface distance to the exact endpoint in the chosen length unit |

For a 1,000 km path, `16 ε` allows about 3.6 nanometres of error.
For an area of one square kilometre it allows about 3.6 billionths of
a square metre. Exact zeros such as the distance from a point to itself
and the perimeter of a full region stay zero.

Bearings and longitudes wrap. A bearing just below 360° can round to 0°
with a tiny error. Skarn compares angles on a continuous scale across
the wrap.

## Choosing an absolute limit

Use the [Python keywords or Rust measurement view](api.md#accuracy-goals)
to set a positive, finite maximum error. It replaces the default for that
output. For example, a ten-centimetre goal on `length` applies once to the
whole path. It can allow Skarn to finish with less work. A stricter goal
can require more work or fail, even if the default succeeds.

`inverse` checks distance and bearing separately and returns the pair only
if both pass. Ask for `distance` alone if you only need the length. Calls
that request different outputs can finish at different working precisions
and return slightly different last digits.

**Final rounding matters.** On a sphere with a radius of one metre, a
quarter turn along the equator is exactly `π/2` metres. The nearest
binary64 number is about `6.12 × 10⁻¹⁷` metres away from that value.

```python
from skarn import InsufficientPrecisionError, Point, Spheroid

s = Spheroid.sphere(1)
a, b = Point(0, 0), Point(90, 0)
print(s.distance(a, b, max_error=7e-17))  # 1.5707963267948966
try:
    s.distance(a, b, max_error=6e-17)
except InsufficientPrecisionError:
    print("No float is close enough.")
```

Even unlimited internal precision could not make the returned number
meet the second limit. The [accuracy tests](../tests/accuracy.rs) use
this example to check distances, path totals and areas.

## How Skarn checks an answer

### Enclosing the result

An **enclosure** is a range `[lo, hi]` known to contain the mathematical
answer. A fast estimate can suggest where to look. The range around the
estimate determines what Skarn can conclude.

For a proposed rounded result `v`, the largest possible error over the
enclosure is the distance to the farther endpoint.

```text
error = max(|v − lo|, |hi − v|)
```

For an absolute goal, this error must be at most the requested limit.
For a relative goal, Skarn uses the smallest possible magnitude in the
interval. For example, if `0 < lo ≤ hi`, the default distance check
requires `error ≤ 16 ε × lo`. The [interval calculation](../src/numeric/interval.rs)
rounds the possible error upwards and the available allowance downwards.

Some questions require a decision. To establish that one crossing comes
before another, the two ranges of distances along the edge must be
strictly ordered, or another geometric argument must settle the order.
A loose measurement goal never authorises a guess about which side,
direction or crossing to use.

### Bounding an approximation

Skarn tracks several sources of error together.

- In **floating-point arithmetic**, [interval operations](../src/numeric/interval.rs)
  round lower bounds down and upper bounds up. Where possible, they
  recover the part lost in a floating-point sum or product. Short-arc
  calculations use a [value, correction and error radius](../src/numeric/ball.rs)
  to carry an enclosure through many operations.
- For **angles**, Skarn retains the small remainder of a longitude
  subtraction and reduces angles by quadrants. The [angle routines](../src/numeric/angle.rs)
  use series for sine, cosine and arctangent with a bound on the terms
  left out. This preserves small differences near 0°, 180° and the poles.
- When **integrating a series**, Skarn bounds the terms beyond the
  last power it uses. For example, the
  [geodesic integrals](algorithms.md#on-a-spheroid) share a variable `x`
  with `|x| ≤ q < 1`. Their power coefficients have magnitude at most one.
  After degree `N`, summing the remaining geometric series bounds the
  omitted integral by `|Δσ| q^(N+1) / (1 − q)`, where `Δσ` is the angle
  travelled on the auxiliary sphere in radians. Short-arc quadrature has
  separate bounds on variation between samples and arithmetic at the
  samples.
- When **solving an equation**, Skarn accounts for how fast the function
  changes. A small mismatch can still mean a large error if the function
  is nearly flat. The solver uses bounds on the slope to turn a mismatch
  into a range of possible solutions. It then
  carries the remaining uncertainty into the outputs.

These bounds apply to the particular calculation. As a separate check,
Skarn's [point benchmarks](../benchmarks/results/identities/README.md#accuracy)
compared 8,000 walks and inverse queries with 256-bit references. The
largest observed errors were about 2.06 × 10⁻¹⁶ in relative distance,
3.69 × 10⁻¹⁴ degrees in bearing and 1.92 × 10⁻¹⁴ degrees in endpoint
coordinates. Other inputs can give different errors within the limits.

### Retrying at higher precision

Skarn uses exact identities where possible and tries inexpensive bounded
calculations first. If a short-arc calculation cannot establish the result,
the general solver can start again from the original inputs. Its
[precision levels](../src/geodesic/mod.rs) are as follows.

| Arithmetic | How it represents a bound |
| --- | --- |
| Binary64 | An ordinary double-precision number with 53 significant binary digits |
| [Double-double](../src/numeric/double.rs) | Two binary64 numbers holding a leading value and a small correction, with rounding of the correction accounted for |
| [Fixed point](../src/numeric/interval.rs) | An integer on a grid with 128 fractional bits, then 256 fractional bits |

Skarn recomputes the affected expressions. Simply storing an earlier
rounded result in a wider number would preserve its error. Each spheroid
caches coefficients for the arithmetic it needs. Iteration counts and
working precision are bounded, so the process can stop without an answer.
Fixed point has an absolute spacing. Even the finest grid can lose a
sufficiently small difference.

More than one binary64 number can meet a measurement's error limit.
Some operations need a stronger test. For example, when constructing
a crossing, Skarn can require both ends of a coordinate's enclosure
to round to the same binary64 number. The
[numerical references](../CITATIONS.md#numerical-methods) describe these
rounding and verification techniques.

### Converting to output units

Skarn keeps the equatorial radius as a multiplier and a power of two,
`a = m × 2ᵉ` with `0.5 ≤ m < 1`. It multiplies a length interval by `m`
or an area interval by `m²`, applying the power of two at the end. This
avoids overflowing an intermediate `a²` when the area itself might fit.

The [conversion](../src/numeric/mod.rs) brings the rounded output back to
the scale of the interval for the error check. It scales an absolute
limit down conservatively too. Very small numbers near zero can have
fewer significant digits than usual. A result can therefore fit in a
float and still fail a relative accuracy check.

## Distance without a bearing

On WGS84, start at (0°, 0°) and move a destination on the far side of
Earth a tiny distance north of the equator.

| Destination | `distance` to the nearest metre | `bearing` |
| --- | ---: | --- |
| (179.8°, 0°) | 20,000,239 m | Two equally short routes, so the bearing is ambiguous |
| (179.8°, 10⁻²⁰⁰°) | 20,000,239 m | The tiny shift breaks the symmetry, but Skarn runs out of precision |

The [distance solver](../src/geodesic/mod.rs) can use a nearby pair of
points whose shortest distance is easier to establish. The triangle
inequality bounds the change in distance by the sum of the distances
the endpoints moved. Skarn widens the interval by that amount and checks
it against the original goal. The displacement gives no comparable bound
on the bearing. A segment still needs a unique shortest route.

## Walk endpoints

An explicit position goal changes the check from two angular limits to
one surface distance. Skarn bounds a route from the exact endpoint to the
returned point. It follows a meridian to the returned latitude, then
travels east or west along that latitude. The shortest distance can be
no longer than this route.

Let `δφ` and `δλ` bound the latitude and wrapped longitude differences in
radians, and let `φ` be the returned latitude. Across the supported range
of flattenings, a [conservative upper bound](../ALGO.md#requested-accuracy-for-measurements)
in the same unit as the equatorial radius `a` is

```text
1.05 a (δφ + δλ min(1, π/2 − |φ|)).
```

The longitude term shrinks towards either pole, where all longitudes
meet. This check includes rounding the returned coordinates. Each call
starts with its own inputs. If you feed a rounded bearing and distance
from `inverse` into `walk`, their errors can add to the difference from
the original destination.

## Lengths and perimeters

For `length` and `perimeter` the target is the sum of the exact shortest
distances between the stored vertices. A perimeter includes the closing
edge of every ring, including holes.

The [length accumulator](../src/geodesic/length.rs) sums the lower and
upper bounds separately in units of the equatorial radius. It keeps a
correction for digits lost in addition. If the total is too uncertain,
Skarn can recompute every edge and the sum at higher precision. Only
the final total has to be representable in the chosen unit and meet the goal.

This is why adding the results of many calls to `distance` can give
a different answer. Each call rounds an individual length to binary64
in the chosen unit. A tiny edge that would round to zero on its
own can still contribute to `length`.

## Areas and nearly equal halves

To measure a narrow band between two boundaries, measure their
`difference`. Subtracting the two reported areas loses digits when the
areas are nearly equal. For example, inset all four limits of a large
rectangle by a tiny amount.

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

Each rectangle covers about 684 billion square metres. Their difference
is less than three square metres. Skarn adds the [directed contributions](algorithms.md#directed-area)
from both boundaries before rounding the band's area. The second result
agrees with the [independent integration](../ALGO.md#selecting-the-area)
for these vertices.

An error in the sign of a tiny directed sum could select almost the
whole surface instead of a narrow band. Skarn checks the sign before
selecting a side and checks the accuracy of the excluded area as well.
When the magnitude can reach half the surface, it also requires the
scaled interval endpoints to round to the same number.

Near half the total surface area `S`, three queries have different jobs.

- `area` measures the selected side, whether it is smaller or larger.
- `orientation` reports `"hemisphere"` in a band of `8 ε × (S/2)` on either
  side of half, about 0.45 m² on WGS84.
- `signed_area` must determine the smaller side even within that band.
  Skarn can cancel symmetric contributions and compute the difference
  from `S/2` directly. Only proven equality permits a fixed sign convention
  based on the polar integral. Reversal flips the sign. An unresolved
  comparison can cause a precision error regardless of the area limit.

## Contact and boundaries

The **contact tolerance** defines which points count as touching. For an
equatorial radius `a`, the tolerance is `τ = 64 ε a`, about 91 nanometres
on WGS84. It applies to `point_on_segment`, `segments_intersect`, and the
boundary check in `contains` and `covers`. A point within this distance of
a boundary is covered and fails the strict interior test.

For example, take a segment along the equator from 0° to 80° east. A
second segment runs north along 60° east. The [segment tests](../tests/topology.rs)
illustrate the effect of moving its southern endpoint.

| Southern endpoint latitude | Gap on WGS84 | `segments_intersect` |
| --- | ---: | --- |
| 7 × 10⁻¹³ degrees north | about 77 nm | True |
| 9 × 10⁻¹³ degrees north | about 100 nm | False |

Skarn must still determine on which side of the threshold the gap lies.
If the distance enclosure straddles the threshold, the test needs more
precision. Setting `max_error` on a measurement leaves `τ` unchanged.

Two places can be close enough to count as touching and still be distinct
vertices. Path overlap, ring validation and Boolean operations preserve
that distinction. A narrow gap remains a gap and a shared interval shorter
than `τ` still counts for `overlaps`.

## Constructed geometries

Skarn measures the shape described by the stored vertices. Two earlier
steps can affect the result.

- A [Boolean operation](algorithms.md#combining-regions) can create new
  vertices. Skarn checks that **rounding their coordinates** preserves the
  necessary distinctions, including the order of crossings. It can fail
  if two crossings collapse onto one point. The area limit on the result
  covers the polygon with the rounded vertices. It excludes the change
  in shape caused by moving those vertices.
- A [buffer](algorithms.md#buffers) joins sampled points by geodesic edges.
  The **number of samples** changes the shape. A disc of radius 100 m
  around (−123°, 49°) on WGS84 measures about 20,000 m² with 4 segments,
  31,214 m² with 32 and 31,365 m² with 64. The same numerical accuracy
  goal applies to each polygon. Increase `segments` to refine the shape.

## When a calculation fails

Python raises `skarn.InsufficientPrecisionError` when Rust returns
`Error::InsufficientPrecision { operation, decision }`. The message
identifies the operation and the unresolved check.

- If only one output matters, request it directly. An unresolved bearing
  need not prevent a distance measurement.
- If a requested limit is tighter than necessary, relax it or try the
  default. This can help with a numerical bound. It cannot resolve a
  genuine tie or choose which side of a boundary you intended.
- If a segment has multiple shortest routes, insert a waypoint along
  the intended path. Skarn reports a proven ambiguity separately.
- A nonzero length or area that rounds to zero or infinity gives
  `LengthOverflow` or `AreaOverflow` in Rust and `ValueError` in Python.
  A looser goal cannot make that value representable.

See [API errors](api.md#errors) for the full mapping and
[the numerical derivations](../ALGO.md#when-can-skarn-give-an-answer)
for the error bounds.
