# Skarn

Skarn is a Rust library with Python bindings for working with longitude
and latitude on a curved surface. Skarn finds shortest routes,
measures paths and areas, tests whether points lie inside boundaries,
builds buffers and combines regions.

The default linear error is 0.001 in the unit of the equatorial radius.
This equals 1 mm for any radius in metres, including WGS84.
A single [linear limit](docs/api.md#accuracy-goals) controls
distances, bearings, inverse results, walks, lengths and perimeters.
Area limits are independent.

## Documentation

The [documentation index](docs/index.md) links the four guides.

- [Python and Rust API Guide](docs/api.md) provides a quick overview to the
  types and operations in Skarn.
- [Algorithms](docs/algorithms.md) serves as a reference to the underlying
  algorithms Skarn implements.
- [Precision and error](docs/precision.md) describes how Skarn thinks about
  numerical errors and result precision.
- [Mathematical foundations](docs/math.md) derives the geodesic and area
  formulae, proves the shortest-path tests and bounds numerical error.

See also the [experiments and implementation notes](ALGO.md)
and [published algorithms and references](CITATIONS.md).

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
equations with KaTeX and copies the fonts and stylesheet into `docs/site/`.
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

### LLM Use

Skarn has been developed from the outset with heavy assistance from automated
programming tools (i.e. AI agents). I understand how this is may be
objectionable to some users, which I why I document this explicitly. My
perspective on this is that Skarn is a tool not art, and I've used methods
currently available to make Skarn work correctly and efficiently.
