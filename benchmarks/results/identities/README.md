# Analytical shortcuts in the geodesic kernel

The comparison starts at `9027a4b`, which already contains the
normalised walk and vectorised edge solver. All timings include
validation and any retries. The [standard matrix](results.csv) covers
187 fixed inputs through both APIs with the same input hash as the
[first run](../run.json). It includes a [native comparison](speedups.md),
a [historical comparison](tables.md) against the GeographicLib-backed
implementation and [build metadata](run.json).

## Normal scales

The full run showed variable batch times on this host. For the tables
below, the [repeat driver](../../../experiments/identities/repeat.py)
alternated the two native versions on logical CPU 1 of an Intel Core
i7-8550U. Each entry uses the median of eight passes per build. Each
pass used seven timed batches with a 5 ms calibration target. The
[pass medians](repeats.csv) are in nanoseconds. Speedup divides the
earlier median by the current one. Small differences near 1× are
sensitive to machine load.

| Operation | Rust 16 m | Rust 265 km | Python 16 m | Python 265 km |
| --- | ---: | ---: | ---: | ---: |
| `distance` | 1.52× | 1.45× | 1.47× | 1.40× |
| `bearing` | 1.37× | 1.36× | 1.39× | 1.34× |
| `inverse` | 1.40× | 1.36× | 1.32× | 1.31× |
| `length` | 1.61× | 1.55× | 1.55× | 1.49× |
| `perimeter` | 1.08× | 1.07× | 1.09× | 1.04× |
| `orientation` | 3.99× | 5.61× | 3.91× | 5.29× |
| `contains` | 3.04× | 4.54× | 3.00× | 4.04× |
| `area` | 6.04× | 1.00× | 5.87× | 1.01× |
| `union` | 12.83× | 18.09× | 12.53× | 17.98× |
| `intersection` | 13.96× | 19.33× | 13.67× | 18.48× |
| `difference` | 13.55× | 18.32× | 13.15× | 17.44× |
| `symmetric_difference` | 13.39× | 18.03× | 13.22× | 17.51× |
| `buffer_point` | 3.74× | 3.89× | 3.72× | 3.66× |
| `buffer_line` | 3.00× | 3.07× | 2.90× | 2.99× |

The [chord proposal](../../../experiments/identities/chord.md) removes
the repeated longitude solve on short arcs. More of the cost of a
four-vertex perimeter is in ring validation, which this change leaves
in place. For a 64-vertex line the measured speedup was 2.00× in Rust and 2.03×
in Python.

[Graph order and longitude strips](../../../docs/math.md#comparing-short-graphs-and-headings)
allow both normal orientation and interior queries to finish without
a geodesic solve. For a 16-segment point buffer the number of solves
fell from 34 to 16. Each short offset already has the requested
length before rounding. Preserving the initial binary64 samples
matters here. A prototype that used the short walk for every sample
changed the centimetre corridor area by about 4.3 × 10⁻¹¹ m². Skarn
now uses that walk only on a retry of the direct solve.

## Crossings

The regular boxes have a reflection symmetry through the meridian of
each crossing. Skarn uses the latitude extremum there. For both normal
intersections the number of solves fell from 21 to two. Most remaining
time in the first prototype went into trying to prove unique coordinate
rounding at binary64 precision. Starting the projection with extra digits
when either edge lies strictly in one hemisphere removed that pass.

For a separate check, intersect two skew quadrilaterals with no
meridian edges. The [general algorithm](../../../docs/math.md#constructing-crossings)
advances both trial positions in auxiliary radians and certifies
the result in physical distance. The last row uses the original
near-antipodal pair in the fixed suite.

| Intersection case | Rust µs before → after | Python µs before → after |
| --- | ---: | ---: |
| `skew_small` | 2,769.19 → 326.58 (8.48×) | 2,788.39 → 334.78 (8.33×) |
| `skew_regional` | 3,031.12 → 418.79 (7.24×) | 3,466.59 → 485.90 (7.13×) |
| `skew_long` | 4,856.26 → 1,300.70 (3.73×) | 4,667.20 → 1,281.14 (3.64×) |
| `antipodal` | 2,587.73 → 1,232.31 (2.10×) | 2,668.32 → 1,273.32 (2.10×) |

A review comparing trial parameters found seven shallow or near-endpoint
crossings where auxiliary arc iteration alone failed. Raising the limit
from 18 to 60 iterations did not recover them. Retrying with the original
distance parameter recovered all seven with unchanged station intervals.
All 56 direction and operand permutations passed. The
[regression test](../../../src/geodesic/topology.rs) retains one such pair.

## Limits and slower controls

The repeated regional area and near-antipodal WGS84 inverse were within
2% of the earlier solver in both APIs. Three controls showed slower
medians. Regional validation and the near-antipodal sphere inverse
both took about 7% longer in Rust. The Python differences for those
cases were 2% and 4%. The centimetre walk took about 5% longer in
Python, with essentially unchanged Rust time. The timings alone do
not establish why. The [full matrix](speedups.md) includes all slower
cases, including some larger differences that did not repeat.

## Accuracy

Both APIs returned 183 successes and four expected errors. The 182
previous successes matched under the [native checks](../../README.md#result-checks-and-columns).
On the fixed `area/exhausted` triangle Skarn now resolves about
6.154536039647434 × 10⁻²¹ m². There is no ratio for an error becoming
a success. The change uses a [local area integral](../../../experiments/identities/area.md)
with a bounded curvature correction. Its 0.0004° width and height limits
exclude the regional box, and its latitude limit excludes polar bands.
The 121 nm box avoided the 256-bit retry, giving
290.56× in Rust and 308.74× in Python. This ratio reflects the cost of
the old precision retry and is specific to this near-limit input.

The [point checks](checks.json) use 8,000 seeded walks and inverse
queries against 256-bit Arb elliptic integrals. All 8,000 combined
inverse results agreed with their separate distance and bearing calls.
The largest observed relative distance error fell from 2.10 × 10⁻¹⁶
to 2.06 × 10⁻¹⁶. The largest bearing error fell from 4.89 × 10⁻¹⁴
to 3.69 × 10⁻¹⁴ degrees. Rounding changed 492 distances and 257 bearings.
The walk coordinates were unchanged, with maximum observed error
below 1.92 × 10⁻¹⁴ degrees.

The [area checks](areas.json) compare 502 rings against a separate
384-bit integration on the auxiliary sphere. Eight- and twelve-node
Gauss rules agreed within 10⁻⁵⁰ relative. The largest observed relative
difference from the Rust area was 5.93 × 10⁻¹⁶. The largest observed
mean error in the unrounded curvature rule used less than 1% of its
remainder allowance. These numerical checks supplement the derivation.

## Reproduce

Use the [benchmark setup](../../README.md), with python-flint 0.8.0 for
the reference checks. The commands assume the default Cargo target
directory and logical CPU 1. The reference point checker also reports
historical fields relative to `e146574`. For the paired point results
the [study checker](../../../experiments/bounds/next/study.py) used
the `9027a4b` and current probes with the same seeded inputs.

```sh
python benchmarks/run.py --with-walk --cpu 1 --samples 9 --target-ms 8
python experiments/identities/repeat.py --cpu 1 > target/benchmarks/repeats.csv
python experiments/identities/check_area.py target/benchmarks/current/timer
python experiments/bounds/run.py --out target/bounds --check-only
python experiments/bounds/current.py target/bounds
```
