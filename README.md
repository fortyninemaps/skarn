# Skarn

Skarn is a Rust library with Python bindings for working with longitude
and latitude directly on a curved surface. It finds shortest routes,
measures paths and areas, tests whether points lie inside boundaries,
builds buffers and combines regions.

Supply **longitude first, then latitude** in degrees. For Earth, start
with WGS84, which uses metres and square metres. On a custom spheroid,
the radius sets the unit of distance. Areas use the square of that unit.

## Documentation

The [documentation index](docs/index.md) links the four guides.

- The [Python and Rust API](docs/api.md) puts the two languages side by
  side, with examples, return types and guidance on handling errors.
- [How Skarn works](docs/algorithms.md) explains how Skarn follows
  geodesics, finds crossings and measures the area inside a boundary.
- [Precision and error](docs/precision.md) describes the accuracy of
  each result, how to set an error limit and what happens near a tie.
- [Mathematical foundations](docs/math.md) derives the geodesic and
  area formulas, proves the shortest-path tests and bounds numerical error.

See also the [experiments and implementation notes](ALGO.md)
and [published algorithms and references](CITATIONS.md).

## Python

Install from a checkout with Rust 1.85+ and Python 3.10+.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
```

The shortest route from 179° east to 179° west on the equator crosses
the 180° line. The initial bearing is 90° (due east).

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

Use `inverse` when you need both distance and bearing. Reuse the same
spheroid across calls to share its precomputed coefficients.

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

[Points](docs/api.md#spheroids-and-points) store coordinates independently
of the spheroid. Longitudes wrap to `[-180, 180)`. Latitudes run from
−90° to 90°. A [bearing](docs/api.md#distances-and-directions) is the
initial direction clockwise from true north.

Coincident positions give zero distance and zero bearing. When several
routes tie for shortest, `distance` can still give their common length.
`bearing` and `inverse` report `skarn.AmbiguousGeodesicError` in Python
or `Error::AmbiguousGeodesic` in Rust.

**API change.** In Rust, `distance` and `bearing` now return
`Result<f64, Error>` and `inverse` returns `Result<(f64, f64), Error>`.
Python returns a number or a pair on success. Both languages use the
zero convention above in place of the previous optional bearing.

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

Each [line string](docs/api.md#line-strings-and-segments) follows the
shortest route between successive points. If several routes tie, insert
a waypoint along the intended path. A crossing counts as an intersection.
An overlap requires a shared stretch of positive length.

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

A [ring](docs/api.md#rings-and-regions) closes automatically. Its interior
is on your left as you follow the vertices. Reversing the ring selects
the other side. `contains` excludes the boundary and `covers` includes it.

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

[Buffers](docs/api.md#buffers) approximate discs and corridors with
shortest-path edges. Increase `segments` for finer sampling.
[Combining areas](docs/api.md#combining-areas) returns a `Region` that
can include holes and separate parts. Keep the same spheroid throughout
a series of operations.

## Spheroids and accuracy

Skarn accepts spheres and spheroids with flattening from −0.02 to 0.02.
The [Rust implementation](docs/algorithms.md) checks numerical error for
the stored inputs and retries with wider arithmetic when necessary.
GeographicLib is a test-only dependency.

The [default limits](docs/precision.md#default-limits) allow about
3.6 nanometres of error on a 1,000 km path, however many edges it has.
If Skarn cannot establish an answer, it can report
`skarn.InsufficientPrecisionError` in Python or
`Error::InsufficientPrecision` in Rust.

### Optional accuracy goals

Set a maximum error on a measurement using [Python keywords or a Rust
measurement view](docs/api.md#accuracy-goals). For example,
`WGS84.length(path, max_error=0.10)` sets a ten-centimetre limit on
the entire path. With a radius in miles, the same limit means a tenth of
a mile. Limits include rounding of the returned number.
[Input uncertainty](docs/precision.md) and
[buffer sampling](docs/precision.md#constructed-geometries) are separate
sources of error.

When updating Python calls, drop the `_m` and `_m2` suffixes from error
keywords. Use `max_error` for lengths and areas, `max_distance_error` for
`inverse` and `max_position_error` for `walk`. Bearing limits still use
`max_error_deg` and `max_bearing_error_deg`.

## Development

To build the documentation, use Python 3.10 or later and Node.js 22.12
or later with npm. Install the dependencies once from the repository root.

```sh
python3 -m pip install 'markdown-it-py>=3,<5'
npm ci --prefix docs
```

Run `python3 docs/build.py` after editing the Markdown, stylesheet or
illustration in `docs/`. Write inline equations as `$a^2$` and display
equations in fenced code blocks labelled `math`. The generator renders
them with KaTeX and copies its fonts and stylesheet into `docs/site/`.
Open `docs/site/index.html` directly or serve the directory as a static
site. Both work offline.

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
