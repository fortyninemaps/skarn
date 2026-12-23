# Fixed geodesic benchmarks

[Python results for all three versions](results/progress/README.md) · [Comparison CSV](results/progress/python.csv)

[Vectorised edges](results/edges/README.md) · [Point queries](results/points/README.md) · [First optimisation pass](results/optimised/README.md) · [Original run](results/README.md)

The suite runs the same cases through Skarn's public Rust API and through
release Python wheels. The comparison uses Skarn at `0f68fe8`, which depends
on `geographiclib-rs` 0.2.7 with `accurate`. That revision provides a
working implementation of every operation here, including Skarn's own
local area quadrature, predicates, overlays and buffers. Ratios measure the
complete implementations. Changes to validation, topology, numerical
guarantees and bindings all contribute.

## Run

Use a checkout with the baseline commit, Rust, Python 3.10+ and Maturin 1.x
as in the [development instructions](../README.md#development). From the
repository root, run

```sh
python benchmarks/run.py --check
python benchmarks/run.py
```

The first command runs all checks without timing. The second builds, checks
and measures both revisions. To reproduce the recorded run on Linux, use

```sh
python benchmarks/run.py --cpu 1 --samples 9 --target-ms 8
```

Add `--with-initial` to include the original native solver at `545b9d6`
in the same run. This requires both commits locally. To repeat the
measurements for the [three-way Python comparison](results/progress/README.md), run

```sh
python benchmarks/run.py --with-initial --cpu 1 --samples 9 --target-ms 8
```

For the [point query comparison](results/points/README.md) use
`--with-previous` to select the native solver at `0791212` instead.
Both options keep the GeographicLib-backed baseline in the same run.

```sh
python benchmarks/run.py --with-previous --cpu 1 --samples 9 --target-ms 8
```

To measure [vectorised edges](results/edges/README.md), `--with-scalar`
adds the last scalar implementation at `673697d`. The optional `--edges`
suite selects the original length and perimeter cases, extends the
vertex sweep through 1,024 vertices for both operations, and includes
a single edge and a path with mixed eligibility. The fixed matrix remains
unchanged.

```sh
python benchmarks/run.py --edges --with-scalar --cpu 1 --samples 11 --target-ms 12
```

For the [analytical bounds comparison](results/bounds/README.md),
`--with-vector` adds the preceding vectorised solver at `e146574`. Both
native builds report counts of accepted short arcs and SIMD edges.

```sh
python benchmarks/run.py --with-vector --cpu 1 --samples 11 --target-ms 12 \
  --filter '^(distance|bearing|inverse|walk|length|perimeter)/'
```

For the [walk normalisation comparison](results/walks/README.md),
`--with-bounds` adds the solver at `02fa29f`, which used compensated
arithmetic at each walk quadrature node.

```sh
python benchmarks/run.py --with-bounds --cpu 1 --samples 11 --target-ms 12 --filter '^walk/'
```

For the [analytical shortcuts](results/identities/README.md),
`--with-walk` adds the solver at `9027a4b`, after walk normalisation.

```sh
python benchmarks/run.py --with-walk --cpu 1 --samples 9 --target-ms 8
```

Select an available logical CPU or omit `--cpu` to let the OS schedule
workers. For a short run without historical revisions, use

```sh
python benchmarks/run.py --filter '^(inverse|walk)/(metres|antipodal)$' --current-only
python -m unittest discover -s benchmarks
```

Outputs default to `benchmarks/results/` inside the Cargo target directory,
normally `target/benchmarks/results/`. Set `--output PATH` to write the CSV,
timing tables and run metadata elsewhere.
The driver builds the working tree and Git archives of the baselines with
their locked dependencies in separate target directories. It extracts each
wheel to a temporary directory and starts a fresh Python interpreter with
site packages disabled. The active environment and checkout stay in place.

## Inputs

[The corpus](cases.py) fixes 187 cases across 28 operations. Each layer
receives identical round-trippable binary64 coordinates and parameters.
These are deliberately selected examples. Their frequencies say nothing
about how often users will encounter each case.

| Profile | WGS84 distance | Workload |
| --- | ---: | --- |
| floor | 121 nm | At the scale of the 91 nm contact tolerance |
| cm | 12.7 cm | Sub-metre distances away from the coordinate origin |
| metres | 16.25 m | Short local edges |
| regional | 264.64 km | Regional geometry |
| antipodal | 19,944.13 km | From (0°, 0°) to (179.7°, 0.5°) |

The four local pairs are opposite corners of a box starting at (−123°, 49°).
A second box translated by half the width in each axis gives two crossings.
The long pair forms one edge of a triangle, crossed by a second polygon.
Predicates use interior, boundary, crossing and shared-segment queries.
The standard buffers sample 16 segments per circle. The large disc radius
is 19,900 km and the corridor along the near-antipodal arc is 50 km wide
on each side. Spheroid construction and surface area vary the equatorial
radius instead of point separation.

Extra cases include a sphere, flattenings of ±0.02, the antimeridian,
ambiguous and almost ambiguous geodesics, multi-turn walks, an 11 nm shared
edge, contacts either side of the tolerance, an almost coincident polar
band from issue 002 and opposite paths from issue 003. Resolved and
exhausted cases probe arithmetic limits independently of the contact
tolerance. Geometry sweeps use 4, 16 and 64 vertices over a fixed extent,
bent lines with 3 and 5 vertices, and 4, 16 and 64 buffer segments per circle.

## What is measured

* Each worker prepares the spheroid and input geometries before timing,
  including the difference that constructs the polar band. Constructor
  cases time ingestion from scalars or prebuilt points. Operations include
  public validation, output construction and dropping the result.
* Workers run one at a time. The first revision rotates by case. Each
  worker warms the call, then doubles its batch until the calibration takes
  at least the target duration or reaches 2²² calls. Slow operations use
  one call per batch. The clock excludes process startup, input decoding,
  calibration, diagnostics and output checks.
* Rust uses `Instant` and `black_box`. Python times a loop calling a bound
  callable with prebuilt arguments using `perf_counter_ns`. The loop
  includes Python dispatch, reference counting and, on error paths,
  catching the exception. Cyclic GC is disabled. Small operations include
  measurable loop overhead. Throughput is the reciprocal of the serial
  per-call time.
* A separate Rust executable counts allocation and reallocation requests
  and the sum of bytes requested during one warmed call. This excludes
  Python allocations and does not measure peak memory. Only the diagnostic
  build enables `bench-counters`. It counts initial adaptive solves and
  retries by precision, including solves inside geometry
  operations. A solve with several retries contributes once to `retried`.
  The original native spherical walk skipped double-double. The current
  implementation tries it before fixed point. An empty retry rate means no
  adaptive solve ran. Results must agree with the uninstrumented worker.

## Result checks and columns

The reference distance, bearing and perimeter values for the five main
profiles come from 350-bit elliptic integral calculations on the exact
stored inputs. For area the same independent calculation integrated the
ellipsoidal area primitive against longitude along each edge using FLINT
quadrature. Walks use the rounded distance and bearing to return to the
other endpoint. Additional cases reuse the project's analytic and
regression fixtures. No solver generates timing inputs during a run.

Each case specifies a default linear error for the benchmark spheroid.
The current corpus uses 0.001 in the unit of the equatorial radius.
The checks allow another 32 binary64 epsilons of the radius for reference
and input rounding. A bearing difference in radians is weighted
by the reference distance. Inverse pairs use the Euclidean norm of the
distance difference and the angular difference weighted by the larger
distance. Walks use the meridian and parallel bound. Positive references
still require positive lengths. Areas and historical native results
retain the relative check of 16 binary64 epsilons and historical angles
retain the absolute check of 10⁻¹³ degrees. These comparisons screen
benchmark pairs. The [precision guide](../docs/precision.md) describes
the numerical guarantees. Booleans, orientation, expected errors and component
counts are checked explicitly. For geometries the summary records ring
count, vertex count and area, or line count and total length for overlaps.
The untimed overlap summary remeasures each line with an allowance of
12 binary64 epsilons times the first length estimate. This keeps the
geometry comparison sensitive to changes below 1 mm.
These checks detect many differences without proving geometric equality.
The integration tests remain essential.

The driver fails for unexpected Skarn results, disagreement between its
two APIs or changed Rust results under instrumentation. Historical
failures and numerical differences remain visible. Only successful,
matching pairs receive a `ratio`, calculated as Skarn time divided by
historical time. Values above one mean Skarn took longer.

The selected native baseline must also pass Skarn's reference checks.
The same tight numerical limits apply between the two native builds,
including geometry summaries. An unexpected
difference fails the run. `initial_comparison` records the outcome. For matching
successes, `speedup` is **native baseline time divided by current time**. Values
above one mean an improvement. The driver writes these comparisons to
`speedups.md` alongside the historical comparison in `tables.md`.
Expected errors have neither timing ratio.

One input has a different expected result across revisions. The
`area/exhausted` WGS84 triangle still has two sides of 10⁻¹⁵ degrees.
Older native solvers can report insufficient precision. Current Skarn
must return the positive [384-bit reference](../experiments/identities/check_area.py)
within the usual relative limit. A transition from the expected error
to the verified value has no native speedup.

Each CSV row identifies an operation, case, scale and API. The `current_`
and `legacy_` fields (and `initial_` for the optional native baseline)
give result summaries, statuses, median nanoseconds per call, calls per
second, median absolute deviation as a percentage of
the median, calls per batch and space-separated raw batch times in
nanoseconds. Rust rows also contain allocation counts and bytes.

In the current [Rust diagnostics](probe.rs), `solves` counts first
attempts, including successful shortcuts. The `local` subset counts
accepted Cartesian chords, walks by coordinate increments and short
integral solves with either binary64 or compensated centres.
Within that subset, `vector` counts edges resolved by the packed solver,
excluding padding and edges returned to scalar evaluation.

Polynomial and continental successes increment `solves` without
incrementing `local`. Consequently, `solves − local` includes calls
that finish before the general solver runs.

`double`, `wide` and `extended` count retries with double-double, 128-bit
and 256-bit interval endpoints. A directed area starting in double-double
counts once in `solves`. A subsequent binary64 attempt counts in
`retried` only. Repeating the floating-point passes with interval series
leaves these counters unchanged.
