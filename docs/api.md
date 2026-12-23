# Python and Rust API

Skarn measures distances and areas on a spheroid (e.g. Earth). Positions are
defined as (longitude, latitude) pairs in degrees. The equatorial radius sets
the unit for distances, including walk distances and buffer radii. Areas use
the square of that unit. All built-in Earth models use metres and square metres.

- [Choose a surface and enter points](#spheroids-and-points)
- [Find a distance, direction or destination](#distances-and-directions)
- [Measure a route or compare paths](#line-strings-and-segments)
- [Define boundaries and test membership](#rings-and-regions)
- [Draw a buffer](#buffers) or [combine areas](#combining-areas)
- [Set accuracy goals](#accuracy-goals) or [handle errors](#errors)

See the [README](../README.md) for installation. In the tables, `s` is the
`Spheroid`. Measurements use `float` in Python and `f64` in Rust. A
**finite** number excludes infinity and `NaN`. Tests such as `contains`
return `bool` in both languages.

The tables show calls with default accuracy and describe the value on
success. In Rust, `?` gets that value from `Result<T, skarn::Error>` or
passes the error back to the caller. Rust copies `Point` values.
Use `&` to borrow paths and boundaries.

## Spheroids and points

A **spheroid** models the curved surface. Choose the Earth model specified
by the source data. Changing the spheroid changes the surface used for
measurements and leaves the longitude and latitude values unchanged.

| Python | Rust | Description |
| --- | --- | --- |
| `WGS84` | `Spheroid::wgs84()` | WGS 84 ([EPSG:7030](https://epsg.io/7030-ellipsoid)) |
| `GRS80` | `Spheroid::grs80()` | GRS 1980 ([EPSG:7019](https://epsg.io/7019-ellipsoid)) |
| `CLARKE1866` | `Spheroid::clarke1866()` | Clarke 1866 ([EPSG:7008](https://epsg.io/7008-ellipsoid)) |
| `BESSEL1841` | `Spheroid::bessel1841()` | Bessel 1841 ([EPSG:7004](https://epsg.io/7004-ellipsoid)) |
| `AIRY1830` | `Spheroid::airy1830()` | Airy 1830 ([EPSG:7001](https://epsg.io/7001-ellipsoid)) |
| `Spheroid.sphere(radius, default_linear_error)` | `Spheroid::sphere(radius, default_linear_error, default_area_error)?` | A perfectly round surface |
| `Spheroid(equatorial_radius, flattening, default_linear_error)` | `Spheroid::new(equatorial_radius, flattening, default_linear_error, default_area_error)?` | A custom surface |
| `s.equatorial_radius` | `s.equatorial_radius()` | Distance from the centre to the equator |
| `s.flattening` | `s.flattening()` | How much shorter the polar radius is, as a fraction of the equatorial radius |
| `s.default_linear_error` | `s.default_linear_error()` | The [linear error limit](#accuracy-goals) as a Python `float` or Rust `LinearUnits` |
| `s.default_relative_area_error` or `s.default_absolute_area_error` | `s.default_area_error()` | The [area limit](#area-limits) as a Python `float` or Rust `AreaError`. The unused Python property is `None`. |
| `s.surface_area` | `s.surface_area()?` | Area of the entire surface in square units |

A flattening of `0.01` makes the polar radius 1% shorter than the
equatorial radius (an oblate spheroid). A flattening of `-0.01` makes
the polar radius 1% longer (a prolate spheroid). Zero gives a sphere.
Skarn accepts flattenings from −0.02 to 0.02 inclusive. The equatorial
radius must be positive and the distance around the equator must be finite.

Custom spheroids and spheres require a default linear error in the
radius unit. The area limit is independent. All limits must be positive
and finite.

- In Rust, pass `AreaError::Relative(fraction)` or
  `AreaError::Absolute(AreaUnits::new(limit)?)` as the final argument.
  `AreaError::default()` selects the built-in relative limit.
  `Spheroid::new_with_errors` accepts the same arguments as `Spheroid::new`.
- In Python, set either `default_relative_area_error` or
  `default_absolute_area_error` by keyword. Omitting both selects the
  built-in relative limit.

The following calls define a sphere with a radius of 6,371 km, a linear
limit of 1 m and an absolute area limit of 1 m² (0.000001 km²).

```python
from skarn import Spheroid

s = Spheroid.sphere(
    6371, default_linear_error=0.001, default_absolute_area_error=1e-6
)
assert s.default_absolute_area_error == 1e-6
assert s.default_relative_area_error is None
```

```rust
use skarn::{AreaError, AreaUnits, LinearUnits, Spheroid};

fn main() -> Result<(), skarn::Error> {
    let area = AreaError::Absolute(AreaUnits::new(1e-6)?);
    let s = Spheroid::sphere(6371., LinearUnits::new(0.001)?, area)?;
    assert_eq!(s.default_linear_error().get(), 0.001);
    assert_eq!(s.default_area_error(), area);
    Ok(())
}
```

Reuse a spheroid across calls to share precomputed values.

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
but the distance between the two points is zero.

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
finite and non-negative. See [Following a geodesic](algorithms.md#following-a-geodesic).

### Example

From 179° east to 179° west on the equator, the shortest route heads east across
the 180° line. A walk of 250 km east continues past the destination.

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

On WGS84, two equally short routes connect (0°, 0°) and (179.8°, 0°).
One passes near the North Pole and the other near the South Pole.
`distance` can return the common length. `bearing` and `inverse` report
`AmbiguousGeodesicError` in Python or `Error::AmbiguousGeodesic` in Rust.

## Line strings and segments

A **segment** joins two distinct places by a unique shortest route.
A **line string** consists of consecutive segments. Each point in the
sequence is a vertex. If several routes tie for shortest, add intermediate
vertices along the intended path.

| Python | Rust | Result |
| --- | --- | --- |
| `LineString(points)` | `LineString::new(points)?` | An immutable path with at least two points |
| `s.length(line)` | `s.length(&line)?` | Total path length, including any retraced steps |
| `s.point_on_segment(point, start, end)` | `s.point_on_segment(point, start, end)?` | Whether the point lies on the segment, including either end |
| `s.segments_intersect(a, b, c, d)` | `s.segments_intersect(a, b, c, d)?` | Whether the segment from `a` to `b` crosses, touches or shares a stretch with the one from `c` to `d` |
| `s.overlaps(a, b)` | `s.overlaps(&a, &b)?` | Whether two line strings share a stretch of positive length |
| `s.overlap(a, b)` | `s.overlap(&a, &b)?` | Those stretches in the order and direction of `a`, as `list[LineString]` or `Vec<LineString>` |

Consecutive vertices must occupy distinct positions. Paths can have
crossings and repeated visits to a point. Skarn checks for a unique
shortest route on each segment during operations on a spheroid.

A single crossing counts for `segments_intersect`. The `overlaps` test
requires a shared stretch of positive length, in either direction.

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
  `path` to take ownership of the points.
- Equality compares the stored points in order. Two rings can enclose the same
  area and compare unequal because of different starting vertices.

## Rings and regions

A **ring** is a closed boundary. The interior lies to the left in the
direction of travel through the vertices.

| Python | Rust | Result |
| --- | --- | --- |
| `Ring(points)` | `Ring::new(points)?` | An immutable boundary with at least three distinct vertices |
| `ring.reversed()` | `ring.reversed()` | A new `Ring` with the vertices in reverse order |
| `s.validate(ring)` | `s.validate(&ring)?` | `None` or `()` on success, an error if the boundary is invalid on this spheroid |
| `s.orientation(ring)` | `s.orientation(&ring)?` | The direction around the smaller side, or an indication of equal or nearly equal halves |
| `s.signed_area(ring)` | `s.signed_area(&ring)?` | Area of the smaller side, with a sign for direction |

Repeating the first vertex at the end is optional. Each edge must
follow a unique shortest route. Neighbouring edges may meet only at
the shared vertex. All other pairs must be disjoint. Spheroid operations
check these rules automatically.

A **region** can have holes, separate parts, or both. Python provides
no public `Region` constructor. Operations that [combine areas](#combining-areas)
and some [buffers](#buffers) return a `Region`. Rust also supports
conversion from a ring with `Region::from(ring)`.

| Python | Rust | Result |
| --- | --- | --- |
| `region.rings` | `region.rings()` | All boundaries, including holes, as a tuple of rings or a borrowed `&[Ring]` |
| `region.is_empty` | `region.is_empty()` | Whether the region covers nothing |
| `region.is_full` | `region.is_full()` | Whether the region covers the entire spheroid |

Both an empty region and a full region have zero rings and zero perimeter. In
Python, `bool(region)` is false only for an empty region.

### Measuring an area and testing membership

Here `geometry` can be a `Ring` or a `Region`. In Rust these methods accept
`impl Into<Surface<'a>>`. A `Surface<'a>` borrows a ring or region. Pass `&ring`
or `&region` directly, or use `Surface::from(&ring)` or `Surface::from(&region)`
for a common type.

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

`area` measures the selected side, even for more than half the surface.
`signed_area` measures the smaller side and records direction with a sign.

| Python `orientation` | Rust `Orientation` | Meaning |
| --- | --- | --- |
| `"counterclockwise"` | `Orientation::CounterClockwise` | The smaller side is on the left. Signed area is positive. |
| `"clockwise"` | `Orientation::Clockwise` | The smaller side is on the right. Signed area is negative. |
| `"hemisphere"` | `Orientation::Hemisphere` | The two sides are equal or [very close in area](precision.md#areas-and-nearly-equal-halves). |

Even for `"hemisphere"`, `signed_area` requires a comparison of the two
areas. For proven equal halves, Skarn uses a fixed convention based on the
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
finite. Each offset must follow a shortest route from the starting point.
Large radii can exceed that range. Small radii can make distinct vertices
round to the same point.

`segments` sets the number of samples per circle. The minimum is 4.
Python defaults to 64. Rust requires an explicit `usize`. More samples
follow the curves more closely and cost more time and memory. A tighter
error limit on `area` measures the same sampled shape.

## Combining areas

Each operation accepts any combination of rings and regions and returns a `Region`.

| Python | Rust | Area kept |
| --- | --- | --- |
| `s.union(a, b)` | `s.union(&a, &b)?` | Everything in either input or both |
| `s.intersection(a, b)` | `s.intersection(&a, &b)?` | Only the area in both |
| `s.difference(a, b)` | `s.difference(&a, &b)?` | The part of `a` outside `b` |
| `s.symmetric_difference(a, b)` | `s.symmetric_difference(&a, &b)?` | The parts in exactly one input |

An intersection consisting only of shared edges or points has no area
and gives an empty region.

### Example

Removing a disc of radius 500 m around the start of a route leaves a
corridor with an outer boundary and a hole.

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

Each spheroid has a read-only `default_linear_error`. WGS84 and GRS80
use **1 mm** (`0.001` metres). Clarke 1866, Bessel 1841 and Airy 1830
use **10 m**. For a custom surface, the [constructor](#spheroids-and-points)
sets the default. With a radius in kilometres, use `0.000001` for 1 mm.

The read-only area limit applies to `area`, `signed_area` and
`surface_area`. All built-in models use `DEFAULT_RELATIVE_AREA_ERROR`,
a fraction of $16\varepsilon$ (about $3.55 \times 10^{-15}$).
Custom models can use a different fraction or a fixed allowance in
square units. See [choosing an area limit](precision.md#choosing-an-area-limit).

An explicit limit must be positive and finite. For example,
`WGS84.length(route, max_error=0.10)` allows ten centimetres of error
over the whole route.

In Python, pass limits by keyword. Omit a keyword or pass `None`
to leave a limit unspecified. In Rust, `s.measurements()` returns a
`Measurements<'_>` view that borrows `s`. Each setter returns a new view
and leaves the original unchanged.

| Methods | Python keyword | Rust method on the view |
| --- | --- | --- |
| `distance`, `bearing`, `inverse`, `walk`, `length`, `perimeter` | `max_error` | `with_linear_error(LinearUnits)` |
| `area`, `signed_area` | `max_relative_error` | `with_area_error(AreaError::Relative(fraction))?` |
| `area`, `signed_area` | `max_absolute_error` | `with_area_error(AreaError::Absolute(limit))?` |

### Area limits

For `area` and `signed_area`, choose at most one limit. The limit applies
to the entire rounded result after subtracting holes. A relative limit
is a fraction of the magnitude of the exact result. For example, `0.001`
allows 0.1% error. An absolute limit uses the square of the radius unit.
With a radius in kilometres,
`AreaUnits::new(0.1)?` allows 0.1 km² of error.

Python raises `ValueError` if both area keywords have numeric values
on the same constructor or measurement. Rust validates the relative
fraction at construction and in `with_area_error`. Each override replaces
the previous area limit, even when changing between relative and absolute
limits. The spheroid default applies when no override is supplied.

```python
from skarn import Point, Ring, WGS84

ring = Ring([Point(0, 0), Point(1, 0), Point(0, 1)])
area = WGS84.area(ring, max_relative_error=1e-12)
signed = WGS84.signed_area(ring, max_absolute_error=0.01)
```

```rust
use skarn::{AreaError, AreaUnits, Point, Ring, Spheroid};

fn main() -> Result<(), skarn::Error> {
    let s = Spheroid::wgs84();
    let ring = Ring::new([Point::new(0., 0.)?, Point::new(1., 0.)?, Point::new(0., 1.)?])?;
    let relative = s.measurements().with_area_error(AreaError::Relative(1e-12))?;
    let limit = AreaUnits::new(0.01)?;
    let absolute = s.measurements().with_area_error(AreaError::Absolute(limit))?;
    let area = relative.area(&ring)?;
    let signed = absolute.signed_area(&ring)?;
    println!("{area} {signed}");
    Ok(())
}
```

### Endpoint limits

Bearings use degrees. The error limit measures how closely the
route reaches the target from the supplied start.

- `bearing` gives a direction for a shortest route to a point within
  the limit of the target. A longer route generally requires a more
  precise direction.
- `inverse` gives a distance and bearing that reach **one such point
  together**. Separate `distance` and `bearing` calls can choose
  different nearby points.
- `walk` bounds the surface distance between the returned point and
  the exact endpoint for the supplied inputs.

### Examples

```python
from skarn import Point, WGS84

a, b = Point(-123, 49), Point(-73, 40)
distance, bearing = WGS84.inverse(a, b, max_error=0.10)
end = WGS84.walk(a, bearing, distance, max_error=0.10)
```

```rust
use skarn::{LinearUnits, Point, Spheroid};

fn main() -> Result<(), skarn::Error> {
    let s = Spheroid::wgs84();
    let survey = s.measurements()
        .with_linear_error(LinearUnits::new(0.10)?);
    let a = Point::new(-123.0, 49.0)?;
    let b = Point::new(-73.0, 40.0)?;
    let (distance, bearing) = survey.inverse(a, b)?;
    let end = survey.walk(a, bearing, distance)?;
    println!("{end:?}");
    Ok(())
}
```

Each call has a separate ten-centimetre allowance. The final point
`end` can be up to twenty centimetres from `b` by the triangle
inequality. See [Precision and error](precision.md) for details.

## Errors

Python will raise `skarn.AmbiguousGeodesicError` or
`skarn.InsufficientPrecisionError` as subclasses of `ValueError`. Wrong argument
types can raise `TypeError` and an out-of-range vertex index raises
`IndexError`.

| Python | Rust | What happened and what to try |
| --- | --- | --- |
| `AmbiguousGeodesicError` | `Error::AmbiguousGeodesic` | Several shortest routes have different bearings. Request `distance` for the common length. |
| `ValueError` | `Error::AmbiguousSegment` | An edge has several shortest routes. Add a waypoint to choose one. |
| `InsufficientPrecisionError` | `Error::InsufficientPrecision { operation, decision }` | Skarn could not establish the answer. The message names the operation and the check that failed. For a measurement, consider a looser limit or request only the required output. |
| `ValueError` | `Error::IndeterminateTopology` | Skarn could not assemble a consistent boundary. Check for very close crossings or edges. |

The remaining Rust errors also map to Python `ValueError`. The
`skarn::Error` enum is non-exhaustive, so Rust matches require a
fallback arm.

| Rust `Error` variant | Meaning |
| --- | --- |
| `InvalidLongitude`, `InvalidLatitude` | Longitude must be finite and latitude must be between −90° and 90°. |
| `InvalidRadius`, `UnsupportedFlattening` | Check the [spheroid parameters](#spheroids-and-points). |
| `InvalidBearing`, `InvalidDistance` | Check that the heading and distance are finite and the distance is at least zero. |
| `InvalidTolerance` | A default or override must be positive and finite. |
| `TooFewPoints`, `CoincidentEndpoints` | A line needs at least two vertices. Each segment must join different places. |
| `TooFewRingPoints`, `RepeatedVertex` | A ring needs at least three distinct positions. Only the optional closing copy is allowed. |
| `SelfIntersection` | A ring has a crossing, a self-contact or a retraced edge. |
| `InvalidRegion` | Boundaries cross, share a stretch or have inconsistent nesting on this spheroid. |
| `InvalidBufferRadius`, `InvalidResolution` | Check the offset distance and the number of samples in the [buffer](#buffers). |
| `LengthOverflow`, `AreaOverflow` | A nonzero measurement would round to zero or infinity. |

In a source checkout, `python/skarn/_skarn.pyi` lists the Python parameter
names, types and defaults. Run `cargo doc --open -p skarn` for the Rust
signatures.
