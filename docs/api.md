# Python and Rust API

Skarn measures distances and areas on a spheroid (e.g. Earth). Positions are
defined as (longitude, latitude) pairs in degrees. The equatorial radius sets
the unit for distances, including walk distances and buffer radii. Areas use
the square of that unit. WGS84 uses metres and square metres.

- [Choose a surface and enter points](#spheroids-and-points)
- [Find a distance, direction or destination](#distances-and-directions)
- [Measure a route or compare paths](#line-strings-and-segments)
- [Mark out an area and test which points it includes](#rings-and-regions)
- [Draw a buffer](#buffers) or [combine areas](#combining-areas)
- [Set accuracy goals](#accuracy-goals) or [handle errors](#errors)

See the [README](../README.md) for installation. In the tables, `s` is the
`Spheroid`. Measurements use `float` in Python and `f64` in Rust. A
**finite** number excludes infinity and `NaN`. Tests such as `contains`
return `bool` in both languages.

The tables show calls with default accuracy and describe the value on
success. In Rust, `?` gets that value from `Result<T, skarn::Error>` or
passes the error back to the caller. You can pass a `Point` by value
because Rust copies it. Use `&` to borrow paths and boundaries.

## Spheroids and points

The **spheroid** is the model of the surface for calculation. Skarn includes
predefined spheroids as well as allowing custom spheroids to be defined.

| Python | Rust | Description |
| --- | --- | --- |
| `WGS84` | `Spheroid::wgs84()` | The WGS84 Earth model |
| `Spheroid.sphere(radius)` | `Spheroid::sphere(radius)?` | A perfectly round surface with the radius in your chosen unit |
| `Spheroid(equatorial_radius, flattening)` | `Spheroid::new(equatorial_radius, flattening)?` | A custom surface |
| `s.equatorial_radius` | `s.equatorial_radius()` | Distance from the centre to the equator |
| `s.flattening` | `s.flattening()` | How much shorter the polar radius is, as a fraction of the equatorial radius |
| `s.surface_area` | `s.surface_area()?` | Area of the entire surface in square units |

For example, flattening `0.01` makes the polar radius 1% shorter (and oblate
spheroid), `0` makes a sphere and `-0.01` makes the polar radius 1% longer (a
prolate spheroid). Skarn accepts values from −0.02 to 0.02 inclusive. The radius
must be positive and the distance around the equator must fit in a finite
number.

Spheroids should be reused to share precomputed values.

| Python | Rust | Description |
| --- | --- | --- |
| `Point(longitude, latitude)` | `Point::new(longitude, latitude)?` | An immutable `Point` |
| `p.longitude` | `p.longitude()` | Degrees east of the zero line through Greenwich, negative to the west |
| `p.latitude` | `p.latitude()` | Degrees north of the equator, negative to the south |

Latitude runs from −90° at the South Pole to 90° at the North Pole. Any finite
longitude wraps into the range from −180° up to, but excluding, 180°. For
example, `Point(181, 0)` stores the same coordinates as `Point(-179, 0)`.

Point equality compares both stored coordinates. At either pole, different
longitudes refer to the same place but give different reference directions for
bearings. For example, `Point(0, 90)` and `Point(30, 90)` compare unequal,
but the distance between them is zero.

## Distances and directions

A **bearing** is a direction measured clockwise from true north. North is 0°,
east is 90°, south is 180° and west is 270°. A **geodesic** is the path followed
by setting off in a direction and going straight ahead on the curved surface.
The compass reading can change along the way.

| Python | Rust | Result |
| --- | --- | --- |
| `s.distance(start, end)` | `s.distance(start, end)?` | Length of the shortest route between two points |
| `s.bearing(start, end)` | `s.bearing(start, end)?` | Starting direction of that route in degrees, from 0 up to but excluding 360 |
| `s.inverse(start, end)` | `s.inverse(start, end)?` | Both values as `(distance, bearing)` in one calculation |
| `s.walk(start, bearing, distance)` | `s.walk(start, bearing, distance)?` | The `Point` reached after travelling the given distance |

`walk` accepts any finite bearing, so −90° also means west. The distance must be
finite and non-negative. See [How Skarn
works](algorithms.md#following-a-geodesic) for the details of how these
calculations work.

### Example

From 179° east to 179° west on the equator, the shortest route heads east across
the 180° line. Travelling 250 km in that direction takes a traveller a little
past the destination.

```python
from skarn import Point, WGS84

start, end = Point(179, 0), Point(-179, 0)
distance, bearing = WGS84.inverse(start, end)
print(round(distance, 3), bearing)  # 222638.982 90.0
beyond = WGS84.walk(start, bearing, 250_000)
print(round(beyond.longitude, 6))   # -178.754212
```

```rust
use skarn::{Point, Spheroid};

fn main() -> Result<(), skarn::Error> {
    let s = Spheroid::wgs84();
    let start = Point::new(179.0, 0.0)?;
    let end = Point::new(-179.0, 0.0)?;
    let (distance, bearing) = s.inverse(start, end)?;
    println!("{distance:.3} m at {bearing}°");
    let beyond = s.walk(start, bearing, 250_000.0)?;
    println!("{:.6}", beyond.longitude());
    Ok(())
}
```

If the two points name the same place, both distance and bearing are zero. Check
the distance to distinguish this case from a route heading north.

Two different places can have several equally short routes. For example, on
WGS84 there are two from (0°, 0°) to (179.8°, 0°): one passing near the north
pole and one passing near the south pole. `distance` can return their common
length. `bearing` and `inverse` report `AmbiguousGeodesicError` in Python or
`Error::AmbiguousGeodesic` in Rust.

## Line strings and segments

A **segment** joins two distinct places by the shortest route. A **line string**
is a path made of consecutive segments. Each point in the sequence is called a
vertex. On each segment there must be just one shortest route. If the segment
would otherwise be ambiguous, the ambiguity must be resolved by adding
intermediate points along the intended path.

| Python | Rust | Result |
| --- | --- | --- |
| `LineString(points)` | `LineString::new(points)?` | An immutable path with at least two points |
| `s.length(line)` | `s.length(&line)?` | Total path length, including any retraced steps |
| `s.point_on_segment(point, start, end)` | `s.point_on_segment(point, start, end)?` | Whether the point lies on the segment, including either end |
| `s.segments_intersect(a, b, c, d)` | `s.segments_intersect(a, b, c, d)?` | Whether the segment from `a` to `b` crosses, touches or shares a stretch with the one from `c` to `d` |
| `s.overlaps(a, b)` | `s.overlaps(&a, &b)?` | Whether two line strings share a stretch of positive length |
| `s.overlap(a, b)` | `s.overlap(&a, &b)?` | Those stretches in the order and direction of `a`, as `list[LineString]` or `Vec<LineString>` |

Consecutive points must be in different places. A path may cross itself or
revisit a place. Skarn checks that each segment has a unique route when you use
it on a spheroid.

A crossing counts for `segments_intersect`. For `overlaps` the paths must
travel together for some distance, even if they go in opposite directions.

```python
from skarn import LineString, Point, WGS84

a, b = Point(0, 0), Point(2, 0)
east = LineString([a, b])
north = LineString([Point(1, -1), Point(1, 1)])
west = LineString([Point(3, 0), Point(1, 0)])

assert WGS84.segments_intersect(a, b, north[0], north[1])
assert not WGS84.overlaps(east, north)
assert WGS84.overlap(east, west) == [LineString([Point(1, 0), b])]
```

`point_on_segment` and `segments_intersect` count gaps up to about 91 nanometres
on WGS84 as contact. This [contact
tolerance](precision.md#contact-and-boundaries) never fills gaps in a shared
path. Even a shorter shared stretch counts.

### Reading vertices

These rules apply to both `LineString` and `Ring`.

- Python accepts any iterable of `Point` objects. Use `len(path)`, iterate with
  `for p in path`, or index from either end with `path[0]` and `path[-1]`.
  Slices such as `path[:2]` return tuples of points.
- Rust accepts arrays or vectors of `Point`. The constructor takes `impl
  Into<Box<[Point]>>` for a line string and `impl Into<Vec<Point>>` for a ring.
  Both behave like read-only slices. Iterate over `&path` to borrow points or
  `path` to take ownership of them.
- Equality compares the stored points in order. Two rings can enclose the same
  area and compare unequal if they start at different vertices.

## Rings and regions

A **ring** is a closed boundary. The inside is defined by the right-hand rule:
when traversing the ring clockwise, the area to the right is inside.

| Python | Rust | Result |
| --- | --- | --- |
| `Ring(points)` | `Ring::new(points)?` | An immutable boundary with at least three distinct vertices |
| `ring.reversed()` | `ring.reversed()` | A new `Ring` with the vertices in reverse order |
| `s.validate(ring)` | `s.validate(&ring)?` | `None` or `()` on success, an error if the boundary is invalid on this spheroid |
| `s.orientation(ring)` | `s.orientation(&ring)?` | The direction around the smaller side, or an indication of equal or nearly equal halves |
| `s.signed_area(ring)` | `s.signed_area(&ring)?` | Area of the smaller side, with a sign for direction |

Skarn accepts rings with or without a closing vertex and treats them the same.

A ring's edges must each have one shortest route. They may meet only where
neighbouring edges join. Crossings, doubling back and touching another part of
the ring are invalid. Spheroid operations check these rules automatically.

A **region** can have holes, separate parts, or both. There is no publish Python
constructor for `Region` objects, but Python returns `Region` objects from
operations that [combine areas](#combining-areas) and from some
[buffers](#buffers). Rust allows a ring to be turned into a region with
`Region::from(ring)`.

| Python | Rust | Result |
| --- | --- | --- |
| `region.rings` | `region.rings()` | All boundaries, including holes, as a tuple of rings or a borrowed `&[Ring]` |
| `region.is_empty` | `region.is_empty()` | Whether the region covers nothing |
| `region.is_full` | `region.is_full()` | Whether it covers the entire spheroid |

Both an empty region and a full region have zero rings and zero perimeter. In
Python, `bool(region)` is false only for an empty region.

### Measuring an area and testing membership

Here `geometry` can be a `Ring` or a `Region`. In Rust these methods accept
`impl Into<Surface<'a>>`. A `Surface<'a>` borrows a ring or region. Pass `&ring`
or `&region` directly, or use `Surface::from(&ring)` or `Surface::from(&region)`
when you need a common type.

| Python | Rust | Result |
| --- | --- | --- |
| `s.area(geometry)` | `s.area(&geometry)?` | Selected area, excluding holes |
| `s.perimeter(geometry)` | `s.perimeter(&geometry)?` | Total length around every boundary, including holes and closing edges |
| `s.contains(geometry, point)` | `s.contains(&geometry, point)?` | True only for a point strictly inside |
| `s.covers(geometry, point)` | `s.covers(&geometry, point)?` | True inside or on a boundary, including the rim of a hole |

Both tests treat points within the [contact
tolerance](precision.md#contact-and-boundaries) as being on the boundary. A
point inside a hole fails both tests.

### Example

```python
from skarn import Point, Ring, WGS84

park = Ring([
    Point(-123.12, 49.28), Point(-123.11, 49.28),
    Point(-123.11, 49.29), Point(-123.12, 49.29),
])
centre = Point(-123.115, 49.285)
assert WGS84.contains(park, centre)
assert not WGS84.contains(park, park[0])
assert WGS84.covers(park, park[0])

outside = park.reversed()
assert not WGS84.contains(outside, centre)
assert WGS84.area(outside) > WGS84.surface_area / 2
assert WGS84.signed_area(outside) < 0
```

```rust
use skarn::{Orientation, Point, Ring, Spheroid};

fn main() -> Result<(), skarn::Error> {
    let s = Spheroid::wgs84();
    let park = Ring::new([
        Point::new(-123.12, 49.28)?, Point::new(-123.11, 49.28)?,
        Point::new(-123.11, 49.29)?, Point::new(-123.12, 49.29)?,
    ])?;
    s.validate(&park)?;
    assert_eq!(s.orientation(&park)?, Orientation::CounterClockwise);
    assert!(s.contains(&park, Point::new(-123.115, 49.285)?)?);
    assert!(!s.contains(&park, park[0])?);
    assert!(s.covers(&park, park[0])?);
    assert!(s.signed_area(&park.reversed())? < 0.0);
    Ok(())
}
```

### Interpreting orientation

Use the `area` method for the amount of surface enclosed, even if it exceeds
half the world. Use `signed_area` to measure the smaller side and keep track of
direction.

| Python `orientation` | Rust `Orientation` | Meaning |
| --- | --- | --- |
| `"counterclockwise"` | `Orientation::CounterClockwise` | The smaller side is on the left. Signed area is positive. |
| `"clockwise"` | `Orientation::Clockwise` | The smaller side is on the right. Signed area is negative. |
| `"hemisphere"` | `Orientation::Hemisphere` | The two sides are equal or [very close in area](precision.md#areas-and-nearly-equal-halves). |

Even for `"hemisphere"`, `signed_area` uses the smaller side if it can tell them
apart. For proven equal halves, Skarn uses a fixed convention based on the
poles. Reversing the ring reverses the sign. If Skarn cannot decide whether the
halves are equal or which is smaller, `signed_area` can fail while `area`,
`orientation` and the point tests still work.

## Buffers

A **buffer** draws an approximate disc around a point or a round-ended
corridor along a line string. A buffer with a radius of 500 units extends
about 500 units to each side of the route.

| Python | Rust | Result |
| --- | --- | --- |
| `s.buffer(point, radius, segments=64)` | `s.buffer_point(point, radius, segments)?` | A `Ring` around a point |
| `s.buffer(line, radius, segments=64)` | `s.buffer_line(&line, radius, segments)?` | Python returns a `Ring` for a single boundary and a `Region` otherwise. Rust always returns a `Region`. |

Python calls the first argument `geometry`. The radius must be positive and
finite. Each offset must still be a shortest route from its starting point. Very
large radii can exceed that range. Very small ones can make distinct vertices
round to the same point.

`segments` is the number of samples per circle, an integer of at least 4. It
defaults to 64 in Python. In Rust, supply it explicitly as a `usize`. More
samples follow the curves more closely and cost more time and memory. A tighter
error limit on `area` measures the same sampled shape.

## Combining areas

Areas in the form of rings or regions can be composed in any combination. Every
call returns a `Region`.

| Python | Rust | Area kept |
| --- | --- | --- |
| `s.union(a, b)` | `s.union(&a, &b)?` | Everything in either input or both |
| `s.intersection(a, b)` | `s.intersection(&a, &b)?` | Only the area in both |
| `s.difference(a, b)` | `s.difference(&a, &b)?` | The part of `a` outside `b` |
| `s.symmetric_difference(a, b)` | `s.symmetric_difference(&a, &b)?` | The parts in exactly one input |

If the inputs meet only along an edge or at a point, their intersection is
empty.

### Example

Consider a corridor along a route and cut out a disc of radius 500 around its
starting point. The result has an outer boundary and a hole.

```python
from skarn import LineString, Point, WGS84

start, end = Point(-123, 49), Point(-122.95, 49)
route = LineString([start, end])
corridor = WGS84.buffer(route, radius=1_000)
disc = WGS84.buffer(start, radius=500, segments=32)
zone = WGS84.difference(corridor, disc)
assert len(zone.rings) == 2
assert not WGS84.contains(zone, start)
assert WGS84.contains(zone, end)
assert WGS84.intersection(zone, disc).is_empty
assert WGS84.union(disc, disc.reversed()).is_full
```

```rust
use skarn::{LineString, Point, Spheroid};

fn main() -> Result<(), skarn::Error> {
    let s = Spheroid::wgs84();
    let start = Point::new(-123.0, 49.0)?;
    let end = Point::new(-122.95, 49.0)?;
    let route = LineString::new([start, end])?;
    let corridor = s.buffer_line(&route, 1_000.0, 64)?;
    let disc = s.buffer_point(start, 500.0, 32)?;
    let zone = s.difference(&corridor, &disc)?;
    assert_eq!(zone.rings().len(), 2);
    assert!(!s.contains(&zone, start)?);
    assert!(s.contains(&zone, end)?);
    println!("{:.1} square metres", s.area(&zone)?);
    Ok(())
}
```

## Accuracy goals

Each limit sets the maximum numerical error for one result, including final
rounding. Limits must be finite and greater than zero. Supply them in the
same units as the measurement. Skarn does no unit conversion.

For example, `WGS84.length(route, max_error=0.10)` allows ten centimetres of
error over the whole route. If the radius is in miles, `max_error=0.10`
allows a tenth of a mile on `length` or a tenth of a square mile on `area`.
The position limit on `walk` also uses miles. Bearings always use degrees.

In Python, pass limits by keyword. Omit a keyword or pass `None` to keep
the default. In Rust, call `s.measurements()` to get a `Measurements<'_>`
view that borrows `s`. Each `with_…` method returns a new view and leaves the
original unchanged.

| Result | Python keyword | Rust method on the view |
| --- | --- | --- |
| `distance`, `length`, `perimeter` | `max_error` | `with_linear_error(Metres)` |
| `inverse` distance | `max_distance_error` | `with_linear_error(Metres)` |
| `bearing` | `max_error_deg` | `with_bearing_error(Degrees)` |
| `inverse` bearing | `max_bearing_error_deg` | `with_bearing_error(Degrees)` |
| `walk` destination on the surface | `max_position_error` | `with_position_error(Metres)` |
| `area`, `signed_area` | `max_error` | `with_area_error(SquareMetres)` |

The Rust view supports the eight measurement methods in the table with
the same arguments and return types as on `Spheroid`. Create limits with
`Metres::new(value)?`, `Degrees::new(value)?` or `SquareMetres::new(value)?`.
All three take an `f64` and expose it through `.get()`. The names `Metres`
and `SquareMetres` reflect WGS84's units. For a custom spheroid, pass
values in the unit of its radius and the square of that unit respectively.

```python
from skarn import Point, WGS84

a, b = Point(-123, 49), Point(-73, 40)
distance, bearing = WGS84.inverse(
    a, b, max_distance_error=0.10, max_bearing_error_deg=0.001
)
end = WGS84.walk(a, bearing, distance, max_position_error=0.10)
```

```rust
use skarn::{Degrees, Metres, Point, Spheroid};

fn main() -> Result<(), skarn::Error> {
    let s = Spheroid::wgs84();
    let survey = s.measurements()
        .with_linear_error(Metres::new(0.10)?)
        .with_bearing_error(Degrees::new(0.001)?)
        .with_position_error(Metres::new(0.10)?);
    let a = Point::new(-123.0, 49.0)?;
    let b = Point::new(-73.0, 40.0)?;
    let (distance, bearing) = survey.inverse(a, b)?;
    let end = survey.walk(a, bearing, distance)?;
    println!("{end:?}");
    Ok(())
}
```

Here `walk` checks the destination for the **supplied** bearing and
distance. Those numbers have already been rounded, so `end` could be more
than ten centimetres from `b`. See [Precision and error](precision.md)
for the defaults, how Skarn checks a limit and which errors it covers.

## Errors

In Python, catch `skarn.AmbiguousGeodesicError` or
`skarn.InsufficientPrecisionError` before `ValueError` if you want to
handle them separately. Both are subclasses of `ValueError`. Wrong
argument types can raise `TypeError` and an out-of-range vertex index
raises `IndexError`.

| Python | Rust | What happened and what to try |
| --- | --- | --- |
| `AmbiguousGeodesicError` | `Error::AmbiguousGeodesic` | Several shortest routes have different bearings. Ask for `distance` alone if that is all you need. |
| `ValueError` | `Error::AmbiguousSegment` | An edge has several shortest routes. Add a waypoint to choose one. |
| `InsufficientPrecisionError` | `Error::InsufficientPrecision { operation, decision }` | Skarn could not establish the answer. The message names the operation and the check that failed. For a measurement, consider a less demanding limit or request just the output you need. |
| `ValueError` | `Error::IndeterminateTopology` | Skarn could not assemble a consistent boundary. Check for very close crossings or edges. |

The remaining Rust errors also map to Python `ValueError`. The
`skarn::Error` enum is non-exhaustive, so include a fallback arm when
matching it in Rust.

| Rust `Error` variant | Meaning |
| --- | --- |
| `InvalidLongitude`, `InvalidLatitude` | Longitude must be finite and latitude must be between −90° and 90°. |
| `InvalidRadius`, `UnsupportedFlattening` | Check the [spheroid parameters](#spheroids-and-points). |
| `InvalidBearing`, `InvalidDistance` | Check that the heading and distance are finite and the distance is at least zero. |
| `InvalidTolerance` | A requested maximum error must be positive and finite. |
| `TooFewPoints`, `CoincidentEndpoints` | A line needs at least two vertices. Each segment must join different places. |
| `TooFewRingPoints`, `RepeatedVertex` | A ring needs at least three distinct positions. Only the optional closing copy is allowed. |
| `SelfIntersection` | A ring crosses itself, touches itself or doubles back. |
| `InvalidRegion` | Boundaries cross, share a stretch or have inconsistent nesting on this spheroid. |
| `InvalidBufferRadius`, `InvalidResolution` | Check the offset distance and the number of samples in the [buffer](#buffers). |
| `LengthOverflow`, `AreaOverflow` | A nonzero measurement would round to zero or infinity. |

In a source checkout, `python/skarn/_skarn.pyi` lists the Python parameter
names, types and defaults. Run `cargo doc --open -p skarn` for the Rust
signatures.
