# How Skarn works

Take two points on the equator, 179° east and 179° west. Drawing a line
between their coordinates on a flat map can send you almost all the way
around the world. On the surface, the shortest route goes just 2° east.
Skarn builds paths, boundaries and intersections from these shortest routes
on the chosen surface. It needs no map projection or special split at 180°.

| Question | Where to start |
| --- | --- |
| Where will a given heading and distance take me? | [Following a geodesic](#following-a-geodesic) |
| Which way is shortest? | [Finding the shortest route](#finding-the-shortest-route) |
| How does Skarn measure a route with many stops? | [Short arcs and path lengths](#short-arcs-and-path-lengths) |
| Do two paths meet or run together? | [Finite segments](#finite-segments) |
| Which side is inside? | [Boundaries and membership](#boundaries-and-membership) |
| How much surface does a boundary enclose? | [Directed area](#directed-area) |
| How does Skarn create new boundaries? | [Combining regions](#combining-regions) and [Buffers](#buffers) |

Python and Rust use the same geometry routines. See the [API guide](api.md)
for examples in both languages and [Precision and error](precision.md)
for how Skarn decides when an answer is accurate enough to return.

## The surface model

Rotating an ellipse about its polar axis gives a spheroid. Its equatorial
radius is $a$, its polar radius is $b$ and its flattening is $f = (a - b)/a$.
Earth's WGS84 model is **oblate**, with a shorter polar radius. Negative
flattening gives a **prolate** model with a longer polar radius. Skarn
supports $-0.02 \le f \le 0.02$, including the sphere at $f = 0$.

At a fixed flattening, changing $a$ scales all lengths by the same factor
and all areas by its square. The shape of a path in longitude and latitude
stays the same. Skarn therefore works with lengths in units of $a$ and areas
in units of $a^2$. Scaling the result by $a$ or $a^2$ gives the answer in
the chosen length unit or its square.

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
sufficiently short piece minimises distance between its ends. Extend the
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
works in the starting point's east and north directions. It uses small
latitude and longitude differences directly to preserve the direction
when the vectors are almost parallel or opposite.

### On a spheroid

The [auxiliary sphere construction](../CITATIONS.md#geodesics) represents
the geodesic by a great circle. To use it, Skarn replaces geodetic latitude
by **reduced latitude** $\beta$. The bearing at a point is the same on both
curves. Distance and longitude need corrections along the curve.

```math
\begin{aligned}
\beta &= \operatorname{atan2}((1-f)\sin\varphi, \cos\varphi) \\
u &= \cos\beta \sin\alpha
\end{aligned}
```

The second equation is Clairaut's relation. The value $u$ stays constant
along a geodesic. When $u$ is positive, for example, the path continues
to make eastward progress even as its bearing changes.

Let $\sigma$ measure angle along the great circle from its northbound equator
crossing, and let $\omega$ denote longitude on the auxiliary sphere. Write
$\Delta$ for the change between two points. The following integrals run between
their values of $\sigma$.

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
integrands in powers of the same small quantity $x$. It can therefore
integrate each power once and reuse it in all three sums. These integrals
of powers are called **moments**. Integration by parts gives each moment
from the previous one and the endpoints. Skarn caches the coefficients
on the spheroid and includes a [bound on the omitted terms](precision.md#bounding-an-approximation).

### Turning a distance into an endpoint

Given $s$, Skarn needs the arc angle that makes $I_1 = s/b$. The derivative
of $I_1$ is $D$, which stays positive and close to one. That gives an initial
range for the answer. A Newton step corrects a trial angle by dividing the
distance mismatch by the derivative. If a step leaves the range, Skarn
bisects it. The remaining mismatch bounds the error in the arc angle.

The [direct solver](../src/geodesic/line.rs) then rotates along the great
circle, applies the longitude correction and converts reduced latitude
back to geodetic latitude. For long walks it takes whole turns out of the
distance calculation and keeps their accumulated longitude drift. A full
turn on the auxiliary sphere can finish at a different longitude on the
spheroid.

## Finding the shortest route

Given two points, `distance`, `bearing` and `inverse` solve the **inverse
problem**. They need the length, the initial direction or both. A segment
also requires a unique path between distinct places.

The two endpoint latitudes fix the reduced latitudes. The missing quantity
is the longitude separation on the auxiliary sphere. For each trial
separation the great circle gives a bearing, an arc length and a longitude
correction. Skarn varies the trial until the corrected longitude matches
the target.

### Which paths can be shortest?

A solution of the longitude equation could describe a long way round.
Skarn uses geometry to narrow the search first. Two events limit how
far a non-meridional path can stay shortest. It can reach the meridian
opposite the start, or complete half a turn on the auxiliary sphere.
At such a limit there can be two routes of the same length. Continuing
one past the meeting point would let us switch routes and cut the corner.
In a limiting case the two directions merge, and the spread of nearby
geodesics tells us where the path stops minimising distance.

The [inverse solver](../src/geodesic/inverse.rs) checks poles, meridians
and equatorial travel separately. Points exactly opposite each other
through the centre are called **antipodes**. They always have several
shortest routes. Other ties depend on the shape.

- On a **sphere**, antipodes have infinitely many shortest great-circle
  arcs. Every other distinct pair has one.
- On an **oblate spheroid**, two paths can make the same auxiliary
  half-turn with different starting directions. This can happen when the
  latitudes are equal and opposite and the longitudes are nearly 180°
  apart. Skarn compares the longitude still to go before 180° with
  the maximum half-turn correction. On the equator the transition occurs
  at $180^\circ \times (1 - f)$. On WGS84 a separation of 179.8° is beyond it. Two
  equally short routes leave the equator, one north and one south.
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

Near opposite longitudes the solver works with the gaps to $\pi$ and
reverses the sign of the residual. This keeps small offsets visible.
A spherical estimate or [Karney's near-antipodal approximation](../CITATIONS.md#geodesics)
supplies a starting point. The slope for a Newton step is
$m / (a \sin \Delta\sigma)$, where $m$ is the reduced length. As in a walk, the
solver keeps a bracket and can bisect it.

To verify the result, Skarn uses an [interval Newton test](../CITATIONS.md#numerical-methods).
It bounds the slope over a small interval around the trial and checks that
the implied range of corrected values lies inside that interval.
On short arcs a lower bound on the slope gives a simpler check.
After excluding the limiting cases above, every possible
shortest route must solve this equation and every root in the allowed
range crosses zero in the same direction. That leaves at most one root.
The [branch analysis](math.md#why-the-inverse-root-is-shortest) gives
the argument for both signs of flattening.

## Short arcs and path lengths

A route with thousands of nearby vertices would be expensive to measure
with a full longitude solve at every step. Skarn first tries a
[short-arc calculation](../src/geodesic/local.rs) for eligible point
queries and edge lengths. It uses the same surface equations.

For an inverse query, a straight chord between trial points on the
auxiliary sphere gives a quick estimate of the longitude correction.
Skarn then checks the estimate on the curved path. It evaluates the
distance and longitude integrals with [Gauss–Legendre quadrature](../CITATIONS.md#numerical-methods),
a weighted sum at one to five points chosen according to the arc length.
The trial arc must be at most 0.125 radians, about 800 km on Earth.
Other checks can send even a very short edge to the general solver.

Moving the endpoint east or west at fixed latitude changes the length
at a known rate. In units of $a$, the rate per radian of longitude
is $u$. A trial that overshoots by $F$ radians
therefore gives the corrected estimate $s/a - u F$. The remaining
error is of second order in $F$. Skarn [bounds that remainder](math.md#accepting-an-inverse-solution)
and separately bounds the change in bearing.

For a short walk, the starting point and direction are already known.
Skarn integrates how much the distance and longitude rates change from
their starting values. These corrections get smaller with the length of
the walk. The [quadrature rules](../src/geodesic/local/quadrature.rs)
include allowances for both arithmetic error and variation between samples.

`length` uses consecutive pairs of vertices. `perimeter` includes every
closing edge and the rims of holes. Skarn can evaluate several short edges
together on supported processors. Each gets its own error check and can be
recomputed separately. The [accumulator](../src/geodesic/length.rs) sums
the lengths in units of $a$ and converts the [total](precision.md#lengths-and-perimeters)
to the chosen length unit once.

## Finite segments

To decide whether two routes meet, Skarn must distinguish a crossing, a
touch, a shared stretch and a gap. Extending the routes past their ends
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
three components of the surface normal along each edge, allowing for
curvature between the endpoints. Two disjoint boxes exclude a meeting.
This test works at the poles and across 180°. Overlapping boxes leave the
question open. Checking all pairs can still take time proportional to
the square of the number of edges.

### Deciding whether two arcs meet

On a unique shortest arc away from a meridian, longitude moves in one
direction. Unwrap the longitude so that a trip from 179° to −179° eastward
runs from 179° to 181°. Each arc now gives one latitude for every longitude
in its span. Skarn compares the two latitudes at each end of the span
they have in common.

| Relative positions over a shared longitude span | Relation |
| --- | --- |
| One arc stays strictly above the other at both ends | Disjoint |
| The order changes | One interior crossing |
| They coincide at one end only | Touch |
| They coincide at two distinct positions | Shared stretch |

This works because the portion between any two shared positions must be
the same unique shortest path on each arc. Distinct routes cannot cross
twice. Where the longitude spans meet at just one value, only the positions
there matter. A meridian uses latitude intervals, split at the pole if
necessary.

One of the positions in each comparison is already an endpoint. Skarn
can often determine its side from bounds on the curve. Closer cases use
the order of the outgoing tangents from a common point. This avoids
rounding two almost equal bearings before comparing them. On a sphere
an [exact plane test](../CITATIONS.md#finite-geodesic-segments) can also
prove that three positions lie on one great circle.

`overlap` collects the shared intervals on each edge, sorts them in the
first path's direction, and joins contiguous pieces in traversal order.
`overlaps` can stop at the first positive-length interval. Neither needs
to construct a new crossing point.

### Testing proximity

`point_on_segment` also accepts a gap within the
[contact tolerance](precision.md#contact-and-boundaries) $\tau$.
Suppose a point is distance $d$ from the start of an edge. If it is within
$\tau$ of a place on that edge, the distance along the edge to that place must
lie between $d - \tau$ and $d + \tau$. Skarn restricts the search to this short
window, projects onto the tangent there and bounds how far the curve can
depart from it.

For two disjoint geodesic segments on these positively curved surfaces,
a closest pair must include an endpoint. An interior connector perpendicular
to both arcs could be shortened by sliding its ends along the arcs.
This [geometric result](../CITATIONS.md#finite-geodesic-segments) lets
`segments_intersect` check the four endpoints against the opposite arcs.

## Boundaries and membership

The inside of a ring lies on the left as you follow its edges. To
[validate the ring](../src/ring.rs), Skarn checks the closing edge as well
as the consecutive pairs. Neighbours must meet only at their shared vertex.
All other pairs must be disjoint. This excludes crossings, self-touches
and retracing.

A point on the boundary is covered but fails the strict `contains` test.
For a point off the boundary, each crossing of the ring switches between
inside and outside. The challenge on a closed surface is choosing a
starting point whose side is known.

- Skarn first looks for a **narrow longitude strip**. If the unwrapped
  span is below 179.999° and no vertex is a pole, the strip occupies
  less than half the surface. The smaller side fits inside it. The order
  of the two directions at a westernmost vertex tells which way the ring goes
  around that side. This also gives the status of the South Pole,
  outside the strip. Skarn counts crossings from there to the query
  along its meridian. To handle vertices consistently, each edge includes
  its western end and excludes its eastern end. Edges along meridians
  contribute no crossings to this count.
- Otherwise Skarn **starts at a vertex**. The incoming and outgoing
  directions tell whether a ray towards the query starts inside.
  Each crossing switches the answer. If the ray hits another vertex
  or runs along an edge, Skarn tries another start or an intermediate waypoint.
  This test works even when the two sides have equal area.

When the strip test cannot establish orientation, `orientation` uses
the [directed area](#directed-area). Membership is independent of that
area calculation.

For a region with several rings, Skarn checks how they fit together.
They may touch at a point if neither passes through the other. They
cannot cross or share a stretch. For each ring, Skarn counts how many
other directed interiors contain its boundary away from contacts. These
counts must all agree on a value $k$. A query point off every boundary
is outside if it belongs to $k$ interiors and inside if it belongs to
$k + 1$.

For example, in a park with a pond cut out, the pond's ring selects
everything outside the pond. A point in the park on dry land belongs to
both interiors. Points in the pond or outside the park belong to just
one. This gives $k = 1$ and handles a hole without assuming a particular
order of rings.

## Directed area

Imagine following the equator eastward all the way around. The North Pole
is on your left, so the selected area is half the surface. A calculation
that only added the area *between each edge and the equator* would give
zero. A correct sum also has to count whole turns in longitude.

### From the surface to a boundary integral

Skarn uses an **authalic sphere**, a sphere with the same surface area
and a change of latitude that preserves areas. It serves a different
purpose from the auxiliary sphere used to follow geodesics. The image
of a geodesic on the authalic sphere generally curves away from the great
circle between its endpoints. Skarn integrates along the image of the
actual edge.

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
two tangents before rounding the bearings. It integrates the correction
as a series of odd powers of $z$ along the auxiliary arc. This avoids
dividing by a quantity that vanishes at a pole. A meridian contributes
only when longitude jumps at a pole.

Several alternatives save work or reduce cancellation.

- On a sphere, Skarn can join the edges to a common point to make a fan
  of triangles. Each triangle's signed solid angle gives its area on a
  unit sphere. A singular fan or an uncertain half-surface comparison
  can use the polar integral.
- For [small rings](math.md#small-rings-in-geodetic-coordinates) within
  60° of the equator and spanning at most 0.0004° in each coordinate,
  Skarn can measure the strips from each ring's southernmost latitude.
  A constant change of origin cancels over the closed ring. An endpoint
  formula with a curvature correction then works with much smaller values.
- In a larger boundary, short edges can use the same curvature correction
  with a common equatorial origin. [Regional edges](math.md#regional-edges-on-spheroids)
  spanning up to 4° in each coordinate within the same latitude band
  can share moments between the longitude and area corrections. Skarn
  rescales the trial area to the known longitude span and bounds the
  remaining change. If the bounds are too wide it can return to the
  general formula.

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

1. Skarn validates both inputs and **finds contacts** between their
   edges. It records touches, crossings and both ends of shared stretches.
2. For each new crossing, Skarn **computes its coordinates**.
   The [crossing solver](../src/geodesic/topology.rs) varies the distance
   along each edge until their positions in three-dimensional space
   coincide. It works with two coordinates and checks that they uniquely
   determine the third in the search area. An interval Newton test
   encloses the two distances. Symmetries can fix a coordinate directly.
3. Skarn orders the contacts and **splits the edges**. If a rounded
   coordinate leaves the order unclear, it compares the distances along
   the original edge. Pieces from different inputs can merge only when
   the original edges shared a stretch.
4. To **choose the boundary**, Skarn determines which inputs cover each
   side of a piece and applies the operation on each side. It keeps the
   piece only if the answers differ, with the selected area on the left.
   For example, two parks that share a fence lose the fence in a union.
   In their intersection the fence alone encloses no area.
5. Skarn **traces rings** by taking exits at each junction in clockwise
   order from the reverse incoming direction. It checks that rounded
   vertices preserve the order of the paths and validates the result.
   If all boundaries disappear, the coverage rule distinguishes the empty
   region from the whole surface.

## Buffers

For a point, Skarn sets off at evenly spaced bearings, walks the
requested radius in each direction and joins consecutive destinations
by shortest edges. Every offset must itself still be a shortest route.
This limits how far a buffer can extend.

For a line, Skarn samples offsets at right angles along each edge and
rounds off its ends with semicircles. Long edges get intermediate samples
because the offset of a geodesic generally curves. Near a quarter of the
way around the surface, opposite offsets can meet or fold back. For such
wide buffers Skarn combines sampled discs instead. On a sphere it needs
only the two endpoint discs in this case.

The [buffer construction](../src/buffer.rs) processes a retraced edge
once and merges the parts by unions in balanced pairs. This handles bends,
loops and self-crossings. The result is a polygon whose shape depends
on the [sampling resolution](precision.md#constructed-geometries).
Increasing `segments` adds samples to the curves.

For proofs and detailed remainder estimates, see the
[mathematical foundations](math.md). The [references](../CITATIONS.md)
connect the published methods to the Rust implementation.
