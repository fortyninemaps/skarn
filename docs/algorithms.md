# How Skarn works

| Question | Where to start |
| --- | --- |
| Which endpoint follows from a heading and distance? | [Following a geodesic](#following-a-geodesic) |
| Which way is shortest? | [Finding the shortest route](#finding-the-shortest-route) |
| Which calculation runs first? | [Solver order for point queries](#solver-order-for-point-queries) |
| How can a larger error limit save work? | [Polynomial point queries](#polynomial-point-queries) |
| How can one trial suffice over thousands of kilometres? | [Continental point queries](#continental-point-queries) |
| How does Skarn measure a route with many stops? | [Short arcs and path lengths](#short-arcs-and-path-lengths) |
| Do two paths meet or run together? | [Finite segments](#finite-segments) |
| Which side is inside? | [Boundaries and membership](#boundaries-and-membership) |
| How much surface does a boundary enclose? | [Directed area](#directed-area) |
| How does Skarn create new boundaries? | [Combining regions](#combining-regions) and [Buffers](#buffers) |

## The surface model

A spheroid results from rotating an ellipse about the polar axis.
The equatorial radius $a$ and polar radius $b$ determine the flattening
$f = (a - b)/a$.
Earth's WGS84 model is **oblate**, with a shorter polar radius. Negative
flattening gives a **prolate** model with a longer polar radius. Skarn
supports $-0.02 \le f \le 0.02$, including the sphere at $f = 0$.

At fixed flattening, changing $a$ preserves the shape of a path in
longitude and latitude. Lengths scale with $a$ and areas with $a^2$.
Skarn calculates in units of $a$ and $a^2$, then converts the result
to the chosen length or area unit.

Three angles describe travel on the surface.

- Longitude $\lambda$ locates a meridian, a line running from pole to pole.
- Geodetic latitude $\varphi$ is the angle the local surface normal (the direction
  straight up) makes with the equatorial plane.
- Azimuth $\alpha$ is the forward bearing, measured clockwise from local north.
  At a pole the supplied longitude sets the reference meridian. For tests
  of position, all longitudes at that pole describe the same point.

The formulas below use radians. The API uses degrees.

## Following a geodesic

A geodesic is a curve that runs straight ahead on the surface. Each
sufficiently short piece minimises distance between the endpoints. Extend the
same curve far enough and another route can be shorter. `walk` follows the
curve for the full distance. This is the **direct problem**.

### On a sphere

Geodesics are great circles cut out by planes through the centre. Let $p$
be the unit vector from the centre to the starting point and $t$ the unit
tangent in the starting direction. After travelling distance $s$ the new
position is a rotation in that plane.

```math
\begin{aligned}
\theta &= \frac{s}{a} \\
q &= p \cos\theta + t \sin\theta
\end{aligned}
```

Given both positions, the shorter arc has angle
$\operatorname{atan2}(|p \times q|, p \cdot q)$. The two arguments give the sine and cosine of
the angle, so the formula distinguishes points very close together from
points almost opposite each other. The [sphere calculation](../src/sphere.rs)
uses the east and north directions at the start. Small
latitude and longitude differences preserve the direction
when the vectors are almost parallel or opposite.

### On a spheroid

The [auxiliary sphere construction](../CITATIONS.md#geodesics) represents
the geodesic by a great circle. Skarn replaces geodetic latitude
by **reduced latitude** $\beta$. The bearing at a point is the same on both
curves. Distance and longitude need corrections along the curve.

```math
\begin{aligned}
\beta &= \operatorname{atan2}((1-f)\sin\varphi, \cos\varphi) \\
u &= \cos\beta \sin\alpha
\end{aligned}
```

The second equation is Clairaut's relation. The value $u$ stays constant
along a geodesic. Positive $u$ indicates eastward travel even as
the bearing changes.

The angle $\sigma$ measures travel along the great circle from the
northbound equator crossing. Let $\omega$ denote longitude on the
auxiliary sphere and $\Delta$ the change between two points. The
integration limits are the values of $\sigma$ at the two points.

```math
\begin{aligned}
k^2 &= \frac{f(2-f)(1-u^2)}{(1-f)^2} \\
x &= k^2 \sin^2\sigma, \qquad D = \sqrt{1+x} \\[4pt]
I_1 &= \int D\,d\sigma \\
I_3 &= \int \frac{2-f}{1+(1-f)D}\,d\sigma \\
J &= \int \frac{x}{D}\,d\sigma \\[4pt]
s &= b I_1, \qquad \Delta\lambda = \Delta\omega - f u I_3
\end{aligned}
```

Here $k^2$ is a conventional name for a parameter that can be negative
on a prolate body. $I_1$ converts arc angle to distance and $I_3$ accounts
for the longitude drift. $J$ helps measure how the endpoint moves when
the starting bearing changes, which is useful for finding a route to a
given endpoint.

The [general calculation](../src/geodesic/series.rs) expands the three
integrands in powers of the same small quantity $x$. Integrating each
power once gives the **moments** shared by all three sums. Integration by parts gives each moment
from the previous one and the endpoints. Skarn caches the coefficients
on the spheroid and includes a [bound on the omitted terms](precision.md#bounding-an-approximation).

### Turning a distance into an endpoint

Given $s$, Skarn needs the arc angle that makes $I_1 = s/b$. For long
walks, the general solver removes whole turns and retains the accumulated
longitude drift. Rounding the turn count to the nearest integer can
leave a negative remainder.

The derivative of $I_1$ is $D$, which stays positive and close to one.
This gives an [initial range](math.md#direct-and-inverse-solves) for
either sign of the remaining arc. At the first two working precisions,
the solver tries [Karney's reverted distance series](math.md#shortening-the-solves)
to estimate the angle. The estimate must fall inside the range. Skarn
checks the distance at the trial angle using the bounded power moments.

When refinement is necessary, a Newton step divides the distance mismatch
by the derivative to correct the trial angle. If a step leaves the range,
Skarn bisects the range. The remaining mismatch bounds the arc error.

The [direct solver](../src/geodesic/line.rs) then rotates along the great
circle, applies the longitude correction and converts reduced latitude
back to geodetic latitude. A full turn on the auxiliary sphere can
finish at a different longitude on the spheroid.

`walk` checks the surface distance from the exact endpoint to the
returned point. This check requires no final bearing. Internal
calculations that follow a geodesic past a point also compute the
bearing at that point.

## Finding the shortest route

Given two points, `distance`, `bearing` and `inverse` solve the **inverse
problem** for length, initial direction or both. A segment also
requires a unique path between distinct places.

The two endpoint latitudes fix the reduced latitudes. The missing quantity
is the longitude separation on the auxiliary sphere. For each trial
separation the great circle gives a bearing, an arc length and a longitude
correction. Skarn varies the trial until the corrected longitude matches
the target.

### Which paths can be shortest?

The longitude equation admits solutions beyond the shortest route.
Two events limit the length of a shortest non-meridional path.
The path can reach the meridian opposite the start or complete half
a turn on the auxiliary sphere. At either limit, two routes of equal
length can meet. Beyond the meeting point, switching routes and
cutting the corner gives a shorter path. When the two directions
merge, the behaviour of nearby geodesics determines the limit.

The [inverse solver](../src/geodesic/inverse.rs) checks poles, meridians
and equatorial travel separately. Points exactly opposite each other
through the centre are called **antipodes**. Antipodes always admit
multiple shortest routes. Other ties depend on the shape.

- On a **sphere**, antipodes have infinitely many shortest great-circle
  arcs. Every other distinct pair has one.
- On an **oblate spheroid**, two paths can make the same auxiliary
  half-turn with different starting directions. This can happen when the
  latitudes are equal and opposite and the longitudes are nearly 180°
  apart. Skarn compares the longitude still to go before 180° with
  the maximum half-turn correction. On the equator the transition occurs
  at $180^\circ \times (1 - f)$. On WGS84, a separation of 179.8°
  exceeds this threshold. Two equally short routes leave the equator,
  one north and one south.
- On a **prolate spheroid**, a pair of routes reflected east and west
  can reach the opposite meridian sooner than a route through a pole.
  Skarn tests the **reduced length**, the sideways displacement per
  radian of change in starting direction at fixed distance.
  A negative value on the candidate meridian means nearby geodesics
  have already focused and the meridian has ceased to be shortest.

A proven tie supplies a common distance. An unresolved choice can also
leave the distance well determined, since moving an endpoint a few
nanometres can change the preferred bearing drastically but can change
the shortest distance by at most those few nanometres. Skarn uses this
[distance bound near a tie](precision.md#distance-without-a-bearing)
only when the caller needs distance alone.

### Solving for longitude

Skarn reflects westward travel eastward for the solve and restores the
direction afterwards. For a trial auxiliary separation $t$ and target
separation $L$, the remaining error, or **residual**, is

```math
F(t) = t - f u I_3 - L.
```

When the leading part of the longitude separation exceeds 90°, the
solver works with gaps to $\pi$ and reverses the sign of the residual.
This keeps small offsets visible. The [initial trial](math.md#shortening-the-solves)
uses the target separation or gap, with two exceptions. For small
differences in longitude and in $\sin\beta$, the solver can
estimate the correction with Simpson's rule. For small gaps to $\pi$,
the solver uses [Karney's near-antipodal approximation](../CITATIONS.md#geodesics).

The slope for a Newton step is
$m / (a \sin \Delta\sigma)$, where $m$ is the reduced length. As in a walk, the
solver can bisect the interval bracketing the solution.

To verify the result, Skarn uses an [interval Newton test](../CITATIONS.md#numerical-methods).
The test bounds the slope over an interval around the trial value and
checks that the range of corrected values lies inside that interval.
On short arcs a lower bound on the slope gives a simpler check.
After excluding the limiting cases above, every possible
shortest route must solve this equation and every root in the allowed
range crosses zero in the same direction. That leaves at most one root.
The [branch analysis](math.md#why-the-inverse-root-is-shortest) gives
the argument for both signs of flattening.

## Solver order for point queries

Skarn handles coincident points and zero-length walks directly. For
other point queries, Skarn [tries eligible methods](../src/geodesic/mod.rs)
in order. Each method starts from the original inputs. The first result
that passes the geometric and accuracy checks completes the query.

1. For `distance`, `bearing` and `inverse`, use a
   [Cartesian chord](math.md#cartesian-chords). For `walk`, use
   [coordinate increments](math.md#walks-by-coordinate-increments).
2. Integrate [short polynomials](#polynomial-point-queries) on the auxiliary sphere.
3. Try the [short integral solver](#short-arcs-and-path-lengths).
   On a sphere $I_1$ and $I_3$ both equal the arc angle.
4. On nonspherical surfaces, try the [continental solver](#continental-point-queries).
5. Use the general [inverse](#finding-the-shortest-route) or
   [direct](#following-a-geodesic) calculation for the surface, with
   [precision retries](precision.md#increasing-working-precision) as needed.

Path totals and geometric constructions have separate checks.

## Polynomial point queries

The linear limit can permit integration of
[two short polynomials](../src/geodesic/polynomial.rs)
along the great circle. One gives distance, the other the longitude
correction. Both use the same powers of height on the auxiliary sphere.
The spheroid stores the coefficients once. Degree four suffices for
the WGS84 model at millimetre accuracy on ordinary arcs. Larger
flattenings can require degree six.

For a walk, Skarn evaluates both integrals once at a trial arc.
A cubic correction advances the distance and longitude together.
Skarn checks the remaining travel along the line and compares the
rounded endpoint with the predicted position in three dimensions.
This comparison remains useful close to a pole.

For an inverse, each trial longitude must locate a unique shortest
route within a bounded interval before either result can pass.
The distance correction leaves an error proportional to the square
of the longitude mismatch. The direction can remain sensitive to a
much smaller mismatch, especially near opposite points.

- `distance` can finish without computing an angle in degrees.
- `bearing` uses the route length to bound the displacement caused
  by angular uncertainty. The length only needs an upper bound.
- `inverse` checks the rounded distance and direction from one trial
  against a [shared endpoint limit](precision.md#bearing-and-inverse-accuracy).
  A failed check refines both estimates.

If the [error or uniqueness checks](math.md#polynomial-point-queries)
fail, Skarn tries the [next eligible solver](#solver-order-for-point-queries).

## Continental point queries

Skarn can verify a single trial with the
[power moments](math.md#power-moments-and-truncation). The
[continental solver](../src/geodesic/local/continental.rs) keeps a
rounding correction and an error bound through the integral evaluation
and the final coordinate or bearing calculation.

For a walk between 0.17 and 0.8 equatorial radii, the distance residual
gives a correction to both the arc angle and the longitude drift.
For an inverse trial with an auxiliary arc up to 0.9 radians, the
longitude residual gives corrections to distance and both components
of the initial direction. In each case the remaining error from the
correction is [bounded by a multiple of the squared residual](math.md#continental-point-queries).

An unresolved path, a singularity or an insufficient bound sends the
original inputs to the general solver.

## Short arcs and path lengths

Skarn can measure a short arc using the
[Cartesian chord](../src/geodesic/chord.rs), the straight line through
the spheroid joining the two positions. The surface distance exceeds
the chord length. Skarn adds a correction proportional to the cube of
the chord length, using the curvature in the direction of travel.
For a bearing, Skarn corrects the vertical component of the chord and
projects the result onto the local east and north directions.

The [error bounds](math.md#cartesian-chords) depend on the length,
the shape of the spheroid and the requested output. A 1 mm limit on
WGS84 can permit a distance of about 110 km. The bearing alone
can sometimes pass over a longer arc. The [shared endpoint
check](math.md#endpoint-error) uses a length enclosure to convert
angular uncertainty to displacement. Very short arcs still need a
well-resolved direction after subtracting nearly equal coordinates.

On a nonspherical surface, the [short integral solver](../src/geodesic/local.rs)
uses a straight chord on the auxiliary sphere to estimate the longitude
correction for an inverse query. Skarn checks the estimate along the
great circle by evaluating the distance and longitude integrals with
[Gauss–Legendre quadrature](../CITATIONS.md#numerical-methods),
a weighted sum at one to five points chosen according to the arc length.
The trial arc must be at most 0.17 radians, about 1,080 km on Earth.
Even a very short arc can require a [later solver](#solver-order-for-point-queries).

Moving the endpoint east or west at fixed latitude changes the length
at a known rate. In units of $a$, the rate per radian of longitude
is $u$. A trial that overshoots by $F$ radians
therefore gives the corrected estimate $s/a - u F$. The remaining
error is of second order in $F$. Skarn [bounds that remainder](math.md#accepting-an-inverse-solution)
and separately bounds the change in bearing.

For walks up to $0.00016a$ (about 1 km on Earth) starting between
75° south and 75° north, Skarn can compute the
[changes in latitude and longitude](math.md#walks-by-coordinate-increments).
Bounding the small changes keeps the arithmetic error proportional
to the distance travelled. A compensated addition preserves the
rounding error at the endpoint. Both coordinates must round uniquely.
An uncertain result or a crossing of the antimeridian sends the original
inputs to the next calculation.

For a short walk, the starting point and direction are already known.
The compensated solver integrates changes in the distance and longitude
rates relative to the starting values. These corrections get smaller
with the length of the walk. The [quadrature rules](../src/geodesic/local/quadrature.rs)
include allowances for both arithmetic error and variation between samples.
On a nonspherical model, the compensated solver splits walks between
about 0.12 and 0.17 equatorial radii into two equal distances.
The second step continues on the same
auxiliary great circle. Skarn carries the uncertainty in the midpoint
through the calculation and rounds the coordinates only at the destination.

For `distance` and `walk`, the linear limit can permit a
[cheaper first pass](math.md#linear-limits-on-short-point-queries)
through the short integral solver. Each centre uses a single binary64
value and a radius bounds the error. The quadrature rule for checking
a trial uses at most three nodes. For a walk, the distance mismatch
bounds corrections to both the arc angle and the longitude drift.
An inconclusive check triggers a second pass with compensated centres.
For `bearing` and `inverse`, the short integral solver uses compensated
centres from the start.

`length` uses consecutive pairs of vertices. `perimeter` validates the
boundaries first and includes every closing edge and the rims of holes.
The chord calculation reuses the Cartesian coordinates at a shared
vertex. Skarn can evaluate several remaining short edges together on
supported processors. The [accumulator](../src/geodesic/length.rs) sums
the lengths in units of $a$ and converts the [total](precision.md#lengths-and-perimeters)
to the chosen length unit once.

## Finite segments

To decide whether two routes meet, Skarn must distinguish a crossing, a
touch, a shared stretch and a gap. Extending the routes beyond the endpoints
could create an extra intersection. The [segment tests](../src/segment.rs)
use only the finite arcs.

### Ruling out pairs

First Skarn checks that each edge is a unique shortest route. For the
allowed flattenings, a path length below $2.9 a$ guarantees uniqueness of
the shortest route between the endpoints. Skarn can often prove that
bound using a simple path that interpolates latitude and unwrapped
longitude. Longer candidates need the inverse solver's full check.
The [curvature argument](math.md#validating-and-excluding-short-edges)
explains the cutoff.

To skip comparisons between distant edges, Skarn bounds the
three components of the surface normal along each edge. Short polynomials
estimate the endpoint normals. The [box padding](math.md#validating-and-excluding-short-edges)
covers rounding, and the box extends far enough to include the curve
between the endpoints. Two disjoint boxes exclude a meeting.
This test works at the poles and across 180°. Overlapping boxes leave the
question open. Checking all pairs can still take time proportional to
the square of the number of edges.

### Deciding whether two arcs meet

On a unique shortest arc away from a meridian, longitude moves in one
direction. Unwrap the longitude so that a trip from 179° to −179° eastward
runs from 179° to 181°. Each arc now gives one latitude for every longitude
along the arc. Skarn compares the latitudes at both ends of the shared
longitude span.

| Relative positions over a shared longitude span | Relation |
| --- | --- |
| One arc stays strictly above the other at both ends | Disjoint |
| The order changes | One interior crossing |
| Equal latitudes at one end only | Touch |
| Equal latitudes at two distinct positions | Shared stretch |

This works because the portion between any two shared positions must be
the same unique shortest path on each arc. Distinct routes cannot cross
twice. Where the longitude spans meet at just one value, only the positions
there matter. A meridian uses latitude intervals, split at the pole if
necessary.

One of the positions in each comparison is already an endpoint. Skarn
first tries bounds for short arcs. A second test uses
[sine weights](math.md#bounding-the-sine-weights) on the auxiliary sphere.
The spheroid's flattening bounds the change in longitude on that sphere.
If the resulting latitude range lies strictly above or below the
endpoint, the comparison is complete. Uncertain cases use the order
of the outgoing tangents from a common point, avoiding premature
rounding of nearly equal bearings. On a sphere
an [exact plane test](../CITATIONS.md#finite-geodesic-segments) can also
prove that three positions lie on one great circle.

`overlap` sorts shared intervals along each edge in the first path's
direction and joins contiguous pieces in traversal order.
`overlaps` can stop at the first positive-length interval. Neither needs
to construct a new crossing point.

### Testing proximity

`point_on_segment` also accepts a gap within the
[contact tolerance](precision.md#contact-and-boundaries) $\tau$.
For a point at distance $d$ from the start of an edge, any position
on the edge within $\tau$ of the point must lie between distances
$d-\tau$ and $d+\tau$ along the edge. Skarn restricts the search to
this window, projects the point onto the tangent and bounds the
deviation of the curve from the tangent.

For two disjoint geodesic segments on these positively curved surfaces,
a closest pair must include an endpoint. An interior connector perpendicular
to both arcs could be shortened by sliding both ends along the arcs.
This [geometric result](../CITATIONS.md#finite-geodesic-segments) lets
`segments_intersect` check the four endpoints against the opposite arcs.

## Boundaries and membership

The interior of a ring lies to the left along the directed boundary. To
[validate the ring](../src/ring.rs), Skarn checks the closing edge as well
as the consecutive pairs. Neighbours must meet only at the shared vertex.
All other pairs must be disjoint. This excludes crossings, self-touches
and retracing.

A point on the boundary is covered but fails the strict `contains` test.
For a point off the boundary, each crossing of the ring switches between
inside and outside. The challenge on a closed surface is choosing a
starting point whose side is known.

- Skarn first looks for a **narrow longitude strip**. If the unwrapped
  span is below 179.999° and no vertex is a pole, the strip occupies
  less than half the surface. The smaller side lies within the strip.
  The order of the two directions at a westernmost vertex determines
  the orientation and hence the status of the South Pole, outside the
  strip. Skarn counts crossings from the South Pole along the query
  meridian. Each edge includes the western end and excludes the eastern end. Edges along meridians
  contribute no crossings to this count.
- Otherwise Skarn **starts at a vertex**. The incoming and outgoing
  directions tell whether a ray towards the query starts inside.
  Each crossing switches the answer. If the ray hits another vertex
  or runs along an edge, Skarn tries another start or an intermediate waypoint.
  This test works even when the two sides have equal area.

When the strip test cannot establish orientation, `orientation` uses
the [directed area](#directed-area). Membership is independent of that
area calculation.

Rings in a region may touch at a point but cannot cross or share a
stretch. For each ring, Skarn counts how many other directed interiors
contain a boundary point away from contacts. All rings must give the
same count $k$. A query point off every boundary lies outside the region
when covered by $k$ interiors and inside when covered by $k + 1$.

For example, in a park with a pond cut out, the pond's ring selects
everything outside the pond. A point in the park on dry land belongs to
both interiors. Points in the pond or outside the park belong to just
one. This gives $k = 1$ and handles a hole without assuming a particular
order of rings.

## Directed area

An eastward circuit of the equator places the North Pole on the left
and selects half the surface. The area between each edge and the equator
is zero. The total must therefore account for whole turns in longitude.

### From the surface to a boundary integral

Skarn uses an **authalic sphere**, a sphere with the same surface area
and a change of latitude that preserves areas. The image of a geodesic
on the authalic sphere generally differs from the great-circle arc
joining the endpoints. Skarn integrates along the image of the actual
edge.

With $z = \sin \beta$, define the following quantities.

```math
\begin{aligned}
w(z) &= \sqrt{(1-f)^2 + f(2-f)z^2} \\
H(z) &= \int_0^z w(t)\,dt \\
S &= 4\pi a^2 H(1)
\end{aligned}
```

Here $a^2 H(z)$ measures the signed area from the equator to this latitude
per radian of longitude. $S$ is the total surface area. Using the North
Pole as a reference, a thin strip between an edge and that pole has
area $a^2 (H(1) - H(z))\,d\lambda$. Summing the strips around every directed
boundary gives a directed sum $B$. Let $n$ be the number of eastward
turns minus the number of westward turns.

```math
B = n\,\frac{S}{2} - a^2 \sum \int H(z)\,d\lambda.
```

Skarn counts the turns as integers. On the eastward equator circuit the
integral vanishes and the turn contributes $S/2$. A small ring crossing
the 180° line and coming back has zero net turns. Choosing the South Pole
instead changes the total by whole multiples of $S$ and can reduce
cancellation for southern rings. A pole on the boundary gets a common
reference meridian for both incident edges.

### Evaluating the edges

The [general integral](../src/geodesic/area.rs) uses the decomposition
of [Danielsen and Karney](../CITATIONS.md#directed-area). Each non-meridional
edge contributes a term proportional to the change in forward bearing and
a smooth correction for the spheroid. Skarn computes the change from the
two tangents before rounding the bearings. Integrating the correction
uses a series of odd powers of $z$ along the auxiliary arc. This avoids
dividing by a quantity that vanishes at a pole. A meridian contributes
only when longitude jumps at a pole.

For area measurements, the inverse solver and the bearing change can
use [compensated series](math.md#compensated-angle-evaluation) with
explicit error bounds. The correction reuses the sine and cosine
intervals of both reduced latitudes from the inverse solution.
Orientation retains interval series for the general integral.

Several alternatives save work or reduce cancellation.

- On a sphere, Skarn can join the edges to a common point to make a fan
  of triangles. On a unit sphere, the signed area of each triangle
  equals the signed solid angle. A singular fan or an uncertain half-surface comparison
  can use the polar integral.
- For [small rings](math.md#small-rings-in-geodetic-coordinates) within
  60° of the equator and spanning at most 0.0004° in each coordinate,
  Skarn can measure the strips from each ring's southernmost latitude.
  A constant change of origin cancels over the closed ring. An endpoint
  formula with a curvature correction then works with much smaller values.
- In a larger boundary, short edges within the same limits can use the
  curvature correction with a common equatorial origin.
- For [regional edges](math.md#regional-edges-on-spheroids) spanning up
  to 4° in latitude and wrapped longitude, area measurements can share
  moments between the longitude and area corrections. This works at
  high latitudes provided neither endpoint is a pole. Skarn rescales
  the trial area to the known longitude span and bounds the remaining
  change. An uncertain denominator or a wide bound can trigger a return
  to the general formula.

### Choosing a method for a relative area limit

For a relative limit of $10^{-10}$ or larger, Skarn first estimates
the net area in a latitude and longitude chart. The estimate includes
holes. Dividing the allowance by the total longitude variation gives
a [budget per radian](math.md#planning-a-relative-area-calculation).
Narrow shapes and nearly cancelling boundaries get smaller budgets.

- For compact rings, [project the vertices](math.md#tangent-plane-area)
  onto a nearby tangent plane when the estimated distortion and edge
  errors fit. The calculation bounds both the bending of the projected
  geodesics away from their chords and the surface area lost in projection.
- For other eligible rings on a nonspherical body, use
  [adaptive moments](math.md#adaptive-moments-on-longer-arcs). The
  longitude and area corrections share reduced latitudes and a single
  sequence of powers. The budget determines the centre precision, the
  number of terms and the work spent estimating the auxiliary longitude.
  Each edge carries its actual remainder and longitude residual.

Polar winding, pole vertices and wide steps bypass these methods.
The estimates only select a method. The final interval must establish
the side of the surface and the requested accuracy after rounding.
An inconclusive result returns to the ordinary precision sequence.

### Choosing the first precision

At the default relative limit, a ring with oblique edges on one side
of the equator often needs double-double arithmetic. Large edge
contributions can nearly cancel. Starting at double-double precision
avoids repeating the same inverse solutions. Spherical fans and rings
made of meridians and repeated parallel wedges start in binary64.

The [precision order](math.md#area-precision-and-retries) depends on
the requested limit and the edge geometry. Both floating-point
precisions remain available. Every candidate must pass the same checks
on the final rounded result.

### Choosing the result

The [area calculation](../src/area.rs) adds all directed contributions,
including holes. For a region with a boundary, `area` adds or subtracts
whole multiples of $S$ until the result lies between zero and $S$. Empty
and full regions are separate cases. For a single ring, reversal negates
each contribution, exchanging a selected area $A$ with $S - A$.

`signed_area` returns $A$ when $A < S/2$ and
$A - S$ when $A > S/2$. This gives the smaller side with a sign for
direction. [Nearly equal halves](precision.md#areas-and-nearly-equal-halves)
require separate decisions for signed area and orientation.

## Combining regions

The four operations `union`, `intersection`, `difference` and
`symmetric_difference` use the same [boundary construction](../src/overlay.rs),
also called an overlay. Only the rule for choosing which areas to keep
changes.

1. Skarn validates both inputs and **finds contacts** between edges,
   including touches, crossings and both ends of shared stretches.
2. Skarn **computes the crossing coordinates**. The [crossing solver](../src/geodesic/topology.rs)
   varies the distance along each edge until the two positions coincide
   in three-dimensional space. Two coordinates suffice if the pair
   uniquely determines the third throughout the search area. An interval
   Newton test encloses both distances. Symmetries can fix a coordinate
   directly.
3. Skarn orders the contacts and **splits the edges**. If rounded
   coordinates leave the order unclear, Skarn [compares distances](precision.md#measurements-and-geometric-decisions)
   along the original edge. Pieces from different inputs can merge only
   when the original edges shared a stretch.
4. To **choose the boundary**, Skarn applies the operation to the
   coverage on each side of a piece. A piece belongs to the boundary
   only when the results differ. The selected area lies on the left.
   For example, a fence shared by two adjacent parks disappears in
   a union. The fence alone encloses no area in an intersection.
5. Skarn **traces rings** by taking exits at each junction in clockwise
   order from the reverse incoming direction. Validation checks that
   rounded vertices preserve the order of the paths. If all boundaries
   disappear, the coverage rule distinguishes an empty region from the
   whole surface.

## Buffers

For a point, Skarn sets off at evenly spaced bearings, walks the
requested radius in each direction and joins consecutive destinations
by shortest edges. Every offset must remain a shortest route.
This limits how far a buffer can extend.

For a line, Skarn samples offsets at right angles along each edge and
rounds off the ends with semicircles. Long edges get intermediate samples
because the offset of a geodesic generally curves. Near a quarter of the
way around the surface, opposite offsets can meet or fold back. For such
wide buffers Skarn combines sampled discs instead. On a sphere, the two
endpoint discs suffice in this case.

The [buffer construction](../src/buffer.rs) processes a retraced edge
once and merges the parts by unions in balanced pairs. This handles bends,
loops and self-crossings. The result is a polygon whose shape depends
on the [sampling resolution](precision.md#constructed-geometries).
Increasing `segments` adds samples to the curves.

For proofs and detailed remainder estimates, see the
[mathematical foundations](math.md). The [references](../CITATIONS.md)
connect the published methods to the Rust implementation.
