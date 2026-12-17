# Skarn

Skarn is a Rust library with Python bindings for working directly with
geographical coordinates on a spheroid. Its goal is to make these operations
fast enough to use from Python without projecting coordinates onto a plane.

Skarn solves direct and inverse geodesic problems, measures paths and areas,
tests point membership, buffers points and paths, and combines regions.
Geometries store coordinates. The spheroid you choose supplies the geodesics.

## Python

Install from a checkout with Rust 1.85+ and Python 3.10+.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
```

```python
from skarn import WGS84, Point, Spheroid

start = Point(179, 0)
end = Point(-179, 0)

distance, bearing = WGS84.inverse(start, end)
print(round(distance, 3), bearing)  # 222638.982 90.0
print(WGS84.bearing(end, start))  # 270.0

east = WGS84.walk(start, bearing=90, distance=250_000)
print(round(east.longitude, 6), east.latitude)  # -178.754212 0.0

sphere = Spheroid.sphere(6_371_000)
print(round(sphere.distance(start, end), 3))  # 222389.853
```

Reuse a spheroid across calls to reuse its precomputed coefficients. Use
`inverse` when you need both results so the solver runs only once.
You can [request an absolute error limit](#optional-accuracy-goals) for
either result independently.

## Line strings and segments

```python
from skarn import WGS84, LineString, Point

path = LineString([Point(179, 0), Point(-179, 0), Point(-179, 1)])
print(round(WGS84.length(path), 3))  # 333213.37

a, b = path[:2]
assert WGS84.point_on_segment(Point(180, 0), a, b)
assert WGS84.segments_intersect(a, b, Point(180, -1), Point(180, 1))

other = LineString([Point(-178, 0), Point(180, 0)])
assert WGS84.overlaps(path, other)
assert WGS84.overlap(path, other) == [LineString([Point(180, 0), b])]
```

`LineString` accepts an iterable of at least two points and stores the vertices
in one immutable Rust allocation. Indexing and iteration follow vertex order.
Python slices return tuples of points. Equality compares the ordered coordinates.
Consecutive vertices must occupy distinct positions, including at the poles.
Paths may cross themselves or revisit vertices. Repeat the first point at the
end to include a closing edge.

A line string is independent of the spheroid. Each edge follows the shortest
geodesic on the chosen spheroid. `length` sums those edges in metres in Rust.
If an edge admits multiple shortest paths, length and segment predicates
return `Error::AmbiguousSegment` in Rust or raise `ValueError` in Python.
Insert a waypoint on the intended path to resolve the ambiguity.

`point_on_segment(point, start, end)` includes both endpoints.
`segments_intersect(a, b, c, d)` tests the finite segments AB and CD.
Crossings, shared endpoints and overlaps count. Both predicates reject
zero-length segments. To account for roundoff, they use a tolerance of
64 times double-precision machine epsilon times the equatorial radius
(about 90 nanometres on WGS84).

`overlaps(a, b)` requires a shared stretch of positive length. A crossing or
single shared endpoint is insufficient. `overlap(a, b)` returns those stretches
as a list of line strings, following the order and direction of `a`.
The contact tolerance never joins distinct vertices or fills gaps between
overlaps. A shared stretch shorter than that tolerance still counts.

## Rings

```python
from skarn import WGS84, Point, Ring

# Cross the antimeridian twice, enclosing a small patch of the Pacific.
ring = Ring([Point(179, -1), Point(-179, -1), Point(-179, 1), Point(179, 1)])
WGS84.validate(ring)
assert WGS84.orientation(ring) == "counterclockwise"
assert WGS84.contains(ring, Point(180, 0))
assert WGS84.contains(ring.reversed(), Point(0, 0))
assert not WGS84.contains(ring, ring[0])
assert WGS84.covers(ring, ring[0])
print(WGS84.perimeter(ring), WGS84.area(ring))
```

`Ring` stores at least three distinct positions in an immutable sequence.
The last vertex connects to the first. You can repeat the first point at the
end of the input and Skarn removes that copy. Any other repeated position
raises `ValueError`. Iteration, indexing, slicing and equality work as for
`LineString`.

`validate(ring)` checks the shortest geodesics on the chosen spheroid,
including the closing edge. It rejects ambiguous edges, backtracking,
self-crossings and non-adjacent touches. Ring operations perform this check
automatically.

Under the **right-hand rule**, the interior lies to your left as you follow
the vertices. `ring.reversed()` selects the other side of the same boundary.

- `contains(geometry, point)` tests the strict interior. `covers` includes the
  boundary. Both use the segment tolerance for point-to-boundary distance.
- `perimeter(geometry)` measures the boundary in metres. `area(geometry)`
  measures the selected interior in square metres, which can exceed half of
  `WGS84.surface_area` on Earth.
- `signed_area(ring)` measures the smaller side, positive for
  `"counterclockwise"` and negative for `"clockwise"`. If the sides have equal
  area within eight times binary64 machine epsilon relative to half the
  surface, `orientation(ring)` returns `"hemisphere"`. The signed area still
  uses the smaller side when it can be distinguished. At a proven exact
  half the sign follows a fixed pole convention and flips on reversal.
  If Skarn cannot establish either equality or which side is smaller,
  `signed_area` raises `InsufficientPrecisionError`. You can still query
  area, orientation and membership independently.

## Buffers and Boolean operations

```python
from skarn import WGS84, LineString, Point

origin = Point(179, 0)
disc = WGS84.buffer(origin, radius=500, segments=32)
route = LineString([origin, Point(-179, 0)])
corridor = WGS84.buffer(route, radius=1_000)
with_hole = WGS84.difference(corridor, disc)
assert len(with_hole.rings) == 2
assert not WGS84.contains(with_hole, origin)
assert WGS84.contains(with_hole, Point(180, 0))
assert WGS84.intersection(with_hole, disc).is_empty
assert WGS84.union(disc, disc.reversed()).is_full
```

`buffer(geometry, radius, segments=64)` approximates a disc or a round-ended
corridor using geodesic edges. The radius must be positive and finite, in
metres. `segments` sets the number of samples per circle (minimum 4).
Increasing it refines the approximation at a cost in time and memory.
Offsets beyond the shortest geodesic range or with a degenerate boundary
can raise `ValueError`. Python returns a `Ring` for a disc or single-boundary
corridor and a `Region` for more complex corridors.

`union`, `intersection`, `difference` and `symmetric_difference` each accept
two rings or regions in any combination and return a `Region`. These operations
keep area only. Two regions touching along an edge or at a single point have
an empty intersection.

`region.rings` holds the directed boundaries, including holes and disjoint
components. Both an empty region and the whole spheroid have no boundaries.
Use `region.is_empty` and `region.is_full` to distinguish them. You can pass
a region directly to `area`, `perimeter`, `contains`, `covers` and subsequent
Boolean operations. Reuse the same spheroid for a chain of operations since
changing it can change how boundaries meet. Skarn checks the entire region
on each spheroid. If a change in flattening causes component crossings,
shared stretches or incompatible nesting, Rust returns `Error::InvalidRegion`
and Python raises `ValueError`. Changing only the radius preserves topology.

## Rust

The root crate builds independently of Python. The PyO3 bindings live in the
`python/` workspace member.

```rust
use skarn::{LineString, Point, Ring, Spheroid};

fn main() -> Result<(), skarn::Error> {
    let earth = Spheroid::wgs84();
    let start = Point::new(179.0, 0.0)?;
    let end = earth.walk(start, 90.0, 250_000.0)?;
    let (distance, bearing) = earth.inverse(start, end)?;
    assert_eq!(bearing, 90.0);
    let path = LineString::new([start, end])?;
    assert_eq!(earth.length(&path)?, distance);
    assert!(earth.point_on_segment(Point::new(180.0, 0.0)?, start, end)?);
    let ring = Ring::new([start, end, Point::new(180.0, 1.0)?])?;
    let disc = earth.buffer_point(start, 500.0, 64)?;
    let corridor = earth.buffer_line(&path, 1_000.0, 64)?;
    let clipped = earth.intersection(&ring, &corridor)?;
    assert!(earth.area(&clipped)? > earth.area(&disc)?);
    println!("{distance:.3} m");
    Ok(())
}
```

## Coordinates and bearings

- Points take **longitude, latitude** in degrees. Finite longitudes wrap to
  `[-180, 180)`. Geodetic latitude must be in `[-90, 90]`.
- Distances and radii use metres. Bearings run clockwise from true north.
  At a pole, the supplied longitude sets the reference meridian.
- `walk(start, bearing, distance)` returns a `Point`. Any finite bearing
  wraps through 360°. The distance must be finite and non-negative. Zero
  preserves the starting coordinates. The geodesic continues for the full
  distance even when a shorter route to the endpoint exists.
- `bearing` and `inverse` return initial bearings in `[0, 360)`.
- Coincident positions give zero distance and zero bearing, including
  points with different longitudes at the same pole. Use the distance
  from `inverse` to distinguish coincidence from a path due north.
- Distinct positions can have several shortest paths. For example, WGS84
  has two from (0°, 0°) to (179.8°, 0°). `distance` returns their common
  length. Both `bearing` and `inverse` raise `skarn.AmbiguousGeodesicError`
  in Python or return `Error::AmbiguousGeodesic` in Rust.

**API change.** In Rust, `distance` and `bearing` now return
`Result<f64, Error>` and `inverse` returns `Result<(f64, f64), Error>`.
Python returns a number or a pair on success. Both languages use the
zero convention above in place of the previous optional bearing.

## Spheroids and accuracy

Use `WGS84`, `Spheroid.sphere(radius)`, or `Spheroid(equatorial_radius, flattening)`
in Python. For equatorial radius `a` and polar radius `b`, flattening is
`(a - b) / a`. Positive values describe oblate spheroids and negative values
describe prolate spheroids. The radius must be positive with a finite
equatorial circumference.

Skarn accepts flattening from −0.02 through 0.02. Point queries, walks,
lengths, perimeters and areas use [Skarn's Rust kernel](src/geodesic/mod.rs).
It bounds the error for the stored coordinates and retries with wider
arithmetic when necessary. The default targets are 10⁻¹³ degrees for angles and
16 times binary64 machine epsilon in relative error for distances, lengths,
perimeters and areas. An uncertain direction can still permit a reliable
distance.

For `length` and `perimeter`, the bound applies to the exact sum of
the geodesic lengths between stored vertices, including every closing
edge and hole in a perimeter. The default allows about 3.6 nanometres of error
for a 1,000 km path, regardless of the number of edges. Skarn converts
the total to metres once. An edge too small to measure on its own can
still contribute to the total, and summing separate `distance` calls
can give a different result.

If a positive total rounds to zero or infinity, Rust returns
`Error::LengthOverflow` and Python raises `ValueError`. A finite positive
result can still have too few significant bits to meet the relative
bound. Skarn reports insufficient precision in that case. A region
without a boundary has perimeter zero.

In [independent checks](benchmarks/results/identities/README.md#accuracy)
on 8,000 walks and the corresponding inverse queries from 1 µm to
740 km, the largest differences from 256-bit references were below
2.06 × 10⁻¹⁶ in relative distance, 3.69 × 10⁻¹⁴ degrees in bearing
and 1.92 × 10⁻¹⁴ degrees in destination coordinates. Separate queries
can finish at different precisions and differ in the last bit from
the corresponding part of `inverse`.

If the solver cannot establish an answer within its precision limits,
Rust returns `Error::InsufficientPrecision` and Python raises
`skarn.InsufficientPrecisionError`. This can happen near a change of
shortest path or on walks with extreme distance-to-radius ratios.
Both `InsufficientPrecisionError` and `AmbiguousGeodesicError` subclass
`ValueError` in Python.

The [area calculation](ALGO.md#bounded-edge-integration) integrates
along the geodesic edges and accumulates all directed boundaries before
rounding, including holes. For example, measure a thin band with
`s.area(s.difference(outer, inner))` on the same spheroid `s`.
Subtracting two rounded areas can lose most of the significant digits.

[Topology and buffers](ALGO.md#predicates-and-constructed-geometries)
also use Skarn's Rust kernel. GeographicLib is a test-only dependency.
If Skarn cannot resolve a contact, order two crossings, or preserve the
direction of a narrow region after rounding its vertices, it can report
insufficient precision. Area accuracy applies to the stored boundaries.
It excludes changes introduced by rounding intersection coordinates and
the sampling error of a buffer. Ring validation and boundary intersection
checks can take quadratic time in the vertex count.

### Optional accuracy goals

You can set a maximum absolute numerical error for each output. For
example, a 0.10 m goal for `length` applies once to the rounded total,
however many edges the path contains. A looser goal can avoid a precision
retry. A tighter goal can fail even when the default succeeds.

In Python the goals are keyword-only. Omit a keyword or pass `None` to
keep the default for that output.

```python
from skarn import WGS84, LineString, Point

a, b = Point(-123, 49), Point(-73, 40)
route = LineString([a, b, Point(-71, 42)])
length = WGS84.length(route, max_error_m=0.10)
distance, bearing = WGS84.inverse(
    a, b, max_distance_error_m=0.10, max_bearing_error_deg=0.001
)
end = WGS84.walk(a, bearing, distance, max_position_error_m=0.10)
```

In Rust, a measurement view borrows the spheroid and shares its cached
coefficients. Each builder method returns a new view.

```rust
use skarn::{Degrees, Metres, Point, Spheroid, SquareMetres};

fn main() -> Result<(), skarn::Error> {
    let earth = Spheroid::wgs84();
    let survey = earth.measurements()
        .with_linear_error(Metres::new(0.10)?)
        .with_bearing_error(Degrees::new(0.001)?)
        .with_position_error(Metres::new(0.10)?)
        .with_area_error(SquareMetres::new(1.0)?);
    let a = Point::new(-123., 49.)?;
    let b = Point::new(-73., 40.)?;
    let (distance, bearing) = survey.inverse(a, b)?;
    let end = survey.walk(a, bearing, distance)?;
    println!("{end:?}");
    Ok(())
}
```

| Output | Python keyword | Rust setting | Unit |
| --- | --- | --- | --- |
| `distance`, `length`, `perimeter` | `max_error_m` | `with_linear_error` | m |
| `bearing` | `max_error_deg` | `with_bearing_error` | degrees modulo 360° |
| `inverse` distance | `max_distance_error_m` | `with_linear_error` | m |
| `inverse` bearing | `max_bearing_error_deg` | `with_bearing_error` | degrees modulo 360° |
| `walk` endpoint | `max_position_error_m` | `with_position_error` | m along the surface |
| `area`, `signed_area` | `max_error_m2` | `with_area_error` | m² |

Each limit replaces the corresponding default and includes final rounding.
It must be finite and strictly positive, or you get `Error::InvalidTolerance`
in Rust or `ValueError` in Python. If Skarn cannot prove the bound within
its precision limit, it reports `Error::InsufficientPrecision` or
`skarn.InsufficientPrecisionError`. Ambiguity, validation, topology and
buffer sampling rules stay the same.

Choose goals based on your application's needs. Skarn treats the supplied
inputs as exact. In the examples, the position limit bounds the surface
distance from `end` to the exact endpoint for the supplied bearing and
distance. Errors in those inputs can add to the separation from `b`.

## Development

Run `cargo test` for the Rust core. To rebuild the Python extension in an
active virtual environment and test both workspace members, run

```sh
python -m pip install 'maturin>=1.9.4,<2'
maturin develop --release
cargo test --workspace
python -m unittest discover -s python/tests
```

Use `maturin build --release` to create a wheel in `target/wheels/`.
Run `python benchmarks/run.py` for the
[fixed Rust and Python benchmarks](benchmarks/README.md).
The [first comparison](benchmarks/results/README.md) uses Skarn's
GeographicLib-backed implementation at `0f68fe8` as the baseline.
The [first optimisation pass](benchmarks/results/optimised/README.md)
compares both implementations with the original native solver at
`545b9d6`. Use `--with-initial` to repeat this comparison.
The [point query benchmarks](benchmarks/results/points/README.md) use
`--with-previous` to measure the gain over the first pass at `0791212`.
The [analytical bounds benchmarks](benchmarks/results/bounds/README.md)
use `--with-vector` to compare against the vectorised solver at `e146574`.
The [walk benchmarks](benchmarks/results/walks/README.md) use `--with-bounds`
to compare against the solver before walk normalisation at `02fa29f`.
The [analytical shortcuts](benchmarks/results/identities/README.md) use
`--with-walk` to compare point, ring and buffer operations against `9027a4b`.

## Planned operations

- Compute a convex hull from points or line strings
- [Optimise](ALGO.md#implementation-plan) the Rust kernel and Python calls
  while preserving the precision checks.
