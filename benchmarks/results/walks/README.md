# Normalised short walks

The [short walk solver](../../../docs/math.md#normalised-walks) integrates
changes from the initial speeds. The smaller corrections allow binary64
arithmetic at the quadrature nodes. The solver still requires each
coordinate interval to round to one value. A failed check restarts
the general solver with the original inputs.

## Timings

The [repeated measurements](repeats.csv) compare `02fa29f` with this
build on logical CPU 1 of an Intel Core i7-8550U. Values are median
microseconds per call, including fallbacks. Each fixed case ran eight
times per build, alternating which ran first. Each pass used the median
of seven batches with a 6 ms calibration target. Speedup divides the
earlier median by the new median.

| WGS84 walk | Rust before → after | Speedup | Python before → after | Speedup |
| --- | ---: | ---: | ---: | ---: |
| 121 nm | 2.113 → 1.785 | 1.18× | 2.346 → 1.949 | 1.20× |
| 12.7 cm | 2.019 → 1.576 | 1.28× | 2.134 → 1.884 | 1.13× |
| 16 m | 2.076 → 1.593 | 1.30× | 2.238 → 1.818 | 1.23× |
| 265 km | 2.545 → 1.668 | 1.53× | 3.006 → 2.041 | 1.47× |

Both ordinary cases improved on all eight passes in both APIs. The
[Rust sweep](../../../experiments/bounds/sweep.rs) also measured 2,000
different walks per band, interleaving the sphere, WGS84 and both
flattening limits. The median over 16 alternating passes includes the
benefit of fewer general solves.

| Band in repeats.csv | Distance | Rust before → after | Speedup |
| --- | --- | ---: | ---: |
| band0 | 1 µm–1 m | 2.217 → 1.846 | 1.20× |
| band1 | 1 m–10 km | 2.355 → 1.961 | 1.20× |
| band2 | 10–500 km | 4.395 → 2.084 | 2.11× |
| band3 | 500–740 km | 6.716 → 2.711 | 2.48× |

The near-antipodal inputs bypass the short solver. The repeated
Python measurements suggested slowdowns for the oblate and spherical
cases. A [further 16 passes](long.csv) of nine batches at a 9 ms target
gave 0.99× and 1.03× respectively, with samples on both sides of 1×.
The evidence for a change on those paths is inconclusive.

The [standard suite](results.csv) ran separately with 11 batches at
12 ms. It includes [run metadata](run.json), a [native comparison](speedups.md)
and a [historical comparison](tables.md) against the GeographicLib-backed
version. All ten fixed walks retained their outputs and retry counts
relative to `02fa29f`. In the full 187-case check both native versions
returned 182 successes and five expected errors through each API.

## Accuracy

The [seeded checks](checks.json) compare the same 8,000 walks and
inverse queries against 256-bit Arb elliptic integrals. All 7,853
previous local walks stayed local and 121 more passed. Each of the
7,974 accepted walks matched the nearest binary64 reference coordinates.
Twelve walks changed their output. The largest observed coordinate
error across all 8,000 calls fell from 2.31 × 10⁻¹⁴ to 1.92 × 10⁻¹⁴
degrees. Distances and bearings were unchanged, with errors below
2.10 × 10⁻¹⁶ relative and 4.89 × 10⁻¹⁴ degrees respectively.

The [prototype](../../../experiments/bounds/next/walk.md) used a unit
upper bound on the squared height amplitude. Retaining the amplitude
recovered one more near-equatorial case in the seeded sample. Acceptance
can still change in either direction. A separate review of 56,000
stress cases gained 4,389 local successes and lost five. All five
fallbacks were within 6.87 × 10⁻¹⁵ degrees of 512-bit references.
The review also checked 3,868 arc and drift enclosures against 390-bit
numerical integration. These observations supplement the analytical
bounds.

## Reproduce

Use the [benchmark setup](../../README.md) and python-flint 0.8.0.
The first two commands check the matrix and generate the standard
tables. The last two regenerate the seeded inputs and check the
current release probe. The original counters in `current.py` refer
to the earlier study at `e146574`. For the [paired checks](checks.json)
the [study checker](../../../experiments/bounds/next/study.py) compared
the `02fa29f` and current probes on those same inputs.

```sh
python benchmarks/run.py --with-bounds --check --cpu 1
python benchmarks/run.py --with-bounds --cpu 1 --samples 11 --target-ms 12 --filter '^walk/'
python experiments/bounds/run.py --out target/bounds --check-only
python experiments/bounds/current.py target/bounds
```
