# First optimisation pass

[Speedups by operation](speedups.md) · [GeographicLib comparison](tables.md) · [Raw batches and diagnostics](results.csv) · [Run metadata](run.json) · [Method](../../README.md)

This run compares the working tree with the original native implementation
at `545b9d6` and the GeographicLib-backed Skarn at `0f68fe8`. Each build
uses the same inputs and release settings. The historical figures include
Skarn's own geometry code. The three implementations ran in rotation on
one logical CPU.

## Speedup over the native implementation

| Scale | Successful geometry cases | Rust faster | Rust median | Python faster | Python median |
| --- | ---: | ---: | ---: | ---: | ---: |
| Normal | 68 | 68 | 21.2× | 68 | 21.7× |
| Small | 54 | 53 | 13.6× | 53 | 13.6× |
| Large | 34 | 34 | 2.58× | 34 | 2.69× |

Each speedup is the original time divided by the new time. The medians
give every matching case equal weight. Geometry cases exclude the four
constructors, ring reversal and the cached surface area lookup. All six
remain in the [full tables](speedups.md). Including them, the median
normal-scale speedups across all 78 cases were 18.7× in Rust and 19.2×
in Python. These medians describe this corpus. Applications with many
more point queries than ring operations should use the individual timings.

The one slower geometry case was the coincident-point inverse, up by
less than 1 ns in both APIs. Several construction and reversal times
also increased in this run. The largest increase was the 16 m Python
`LineString`, from 403 to 469 ns. Four repeat comparisons alternating
the two wheels gave median times of 411 and 400 ns respectively. The
constructor slowdown did not reproduce.

## Median microseconds per call

Each pair shows the original native time and the optimised time. The last
column gives the time for the GeographicLib-backed Python implementation.
A dash indicates that the results failed the comparison check.

| Case | Rust before → after | Speedup | Python before → after | Speedup | Historical Python |
| --- | ---: | ---: | ---: | ---: | ---: |
| `inverse/metres` | 320 → 23.2 | 13.8× | 323 → 23.3 | 13.9× | 0.558 |
| `inverse/regional` | 387 → 29.8 | 13.0× | 392 → 29.6 | 13.3× | 0.915 |
| `walk/metres` | 245 → 22.0 | 11.1× | 247 → 22.0 | 11.2× | 0.474 |
| `walk/regional` | 289 → 31.3 | 9.25× | 289 → 31.5 | 9.19× | 0.469 |
| `length/n64` | 23,399 → 1,523 | 15.4× | 23,531 → 1,426 | 16.5× | 35.8 |
| `validate/regional` | 973 → 5.35 | 182× | 980 → 5.52 | 178× | 7.99 |
| `contains/regional` | 2,103 → 31.4 | 67.0× | 2,119 → 31.4 | 67.5× | 20.3 |
| `area/metres` | 1,785 → 76.6 | 23.3× | 1,876 → 76.1 | 24.7× | 17.6 |
| `area/regional` | 2,056 → 96.1 | 21.4× | 2,065 → 92.5 | 22.3× | 9.79 |
| `union/regional` | 13,924 → 1,300 | 10.7× | 13,883 → 1,304 | 10.6× | 114 |
| `buffer_line/regional` | 14,343 → 994 | 14.4× | 14,076 → 996 | 14.1× | 39.2 |
| `buffer_line/bend5` | 433,259 → 17,971 | 24.1× | 433,698 → 17,769 | 24.4× | 2,134 |
| `inverse/floor` | 300 → 22.8 | 13.2× | 307 → 22.9 | 13.4× | — |
| `area/floor` | 11,840 → 3,976 | 2.98× | 11,412 → 4,018 | 2.84× | — |
| `area/polar_band` | 226,952 → 24,143 | 9.40× | 228,894 → 25,954 | 8.82× | — |
| `inverse/antipodal` | 34.3 → 19.6 | 1.75× | 36.4 → 19.6 | 1.85× | 0.998 |
| `walk/antipodal` | 230 → 33.5 | 6.88× | 233 → 33.8 | 6.91× | 0.413 |
| `walk/multi_turn` | 295 → 43.5 | 6.78× | 296 → 43.2 | 6.85× | — |

The `metres` and `regional` profiles span 16.25 m and 264.64 km.
The `floor` diagonal is 121 nm. The five-vertex bent line is `bend5`.

## Where the time still goes

All 68 normal-scale geometry cases matched the historical implementation.
Current Skarn was faster on 12 in Rust and 13 in Python, including
validation of the 64-vertex ring and containment on the 16- and
64-vertex rings. The median time ratio to historical Skarn was 10.4×
in Rust and 10.2× in Python. Across all scales 152 cases per API had
matching historical results. The other 35 have no historical ratio.

* **Point queries come first.** The two normal Python inverses still
  take 32–42× the time of historical Skarn. The walks take 46–67×.
  Their Rust times are close to the Python times and all four still
  retry in double-double. The 64-vertex length query retries on all
  63 edges. The next experiment should target tighter binary64 error
  bounds and reuse of endpoint calculations between adjacent edges.
* **Geometry benefits from fewer solves.** The regional containment
  query went from 11 adaptive solves to one. Regional union went from
  79 to 21, with double-double retries falling from 26 to two. The
  five-vertex line buffer still takes about 18 ms with 534 solves
  and 100 retries, down from 1,715 and 864. Reusing line frames across
  samples is worth testing here.
* **Precision limits still cost more.** The smallest rectangle's
  area needed 256-bit arithmetic and 52,233 allocation requests, down
  from 135,128. The issue 002 polar band still gives
  0.3235444522288977 m² and requests 310,005 allocations. This area
  calculation and the wide line buffer were the two longest calls.
  The spherical walk now succeeds in double-double, eliminating 5,401
  allocations.

## What made a difference

During development I timed pairs of intermediate Rust builds on the
same CPU, changing one technique or related group at a time. The
figures below are approximate ratios of medians from those shorter
experiments. They depend on which other changes were already present.
Use the full run above for combined gains.

| Change | Effect in the focused runs |
| --- | --- |
| Bound the roundoff of a whole double-double correction at once | 2.9–3.0× on the 16 m and 265 km inverses |
| Choose sine, cosine and arctangent orders from the reduced argument | 2.0× on the 16 m inverse and 1.3× at 265 km |
| Choose shorter moment series where the eccentricity permits it and select interval product endpoints directly | 1.2–1.4× on those inverses |
| Start the solver with an approximate Simpson integral | 1.3–1.8× on those inverses and 1.3–1.7× on the walks |
| Bound a short inverse from the residual and a lower bound on the derivative | 1.7–1.9× on those inverses |
| Prove a short edge unique before computing any measurements | 18× and 25× on rectangle validation, 28× on the 64-vertex ring |
| Reuse endpoint normals and tighten the per-axis bounds on curved edges | 5–6× on containment in the two rectangles |
| Compute heading change by a half-angle identity | 15× for the 12.7 cm rectangle in an intermediate build with slow area evaluation. Little change on the larger rectangles |

Ordering outgoing edges now compares unrounded tangent components
directly. A meridian or equatorial incidence can also be exact. In the
two local profiles the point-on-segment query lies exactly on a meridian
and the two diagonals cross by endpoint ordering alone. Both can now
skip all geodesic solves. Their very large gains are specific to those
inputs. The surface area case measures a warmed lookup on the same
spheroid. Its first call still needs the calculation.

See [the mathematical derivations](../../../docs/math.md) for the error bounds. Simpson estimates
choose trial points only. Interval residuals, branch tests and the same
output accuracy goals still decide whether to return a result.

### Experiments that changed the design

* The first roundoff allowance amplified the uncertainty of a complete
  turn enough to trigger a 128-bit retry on the longest benchmark walk.
  Summing small corrections before adding the leading arc and using a
  tighter proved allowance restored the allocation-free result. In a
  focused retest that walk took 293 µs originally, 805 µs with the first
  attempt and 43 µs with the fix.
* A uniform series remainder lost the sign of a cut test at extremely
  small flattening. The implementation keeps the actual power of
  eccentricity in the remainder even when it can shorten the series.
* Caching reciprocal Taylor coefficients sometimes helped validation
  but caused an unresolved intersection in the wide-corridor test.
  That change was dropped. Extra arctangent range reduction gave
  inconsistent timings and was dropped too.
* Requiring hardware fused multiply-add gave about 6–19% higher
  throughput on the local inverse cases here. The build retains the
  portable target so the wheel can run on CPUs without that feature.

## Accuracy checks

Each API returned 182 successes, four expected precision errors and
one expected ambiguity in both native builds. Six successful result
summaries differed by one to three binary64 steps in a single value.
All passed the strict comparison, including the multi-turn longitude.
The benchmark checks include error paths and geometric summaries.
Agreement of summaries alone cannot establish geometric equality.
The [integration tests](../../../tests) also exercise tiny and nearly
meridional rings, bowed edges near the poles and date line, opposite
orientations, ties and both sides of the contact tolerance.

Additional checks on the release wheel used the following inputs.

* 400 local inverse problems across a sphere, WGS84 and both flattening
  limits were compared with rounded 280-bit elliptic integral references.
  The largest relative distance discrepancy was 2.28 × 10⁻¹⁶ and the
  largest bearing discrepancy was 5.69 × 10⁻¹⁴ degrees.
* Independent 350-bit quadrature over 80 quadrilaterals on the same
  four shapes, in both directions, found a largest relative signed area
  discrepancy of 1.01 × 10⁻¹⁶.
* A separate comparison with GeographicLib's `GeodSolve -E` covered
  5,000 inverses and 5,000 walks, including near-antipodal inputs and
  walks up to 180,000 km. All distance differences, endpoint separations
  and inverse round trips were below 1 µm. This is a floating-point
  cross-check. The high-precision comparisons above test tighter goals.

These maxima describe samples only. The arithmetic bounds and the
precision failure paths remain necessary.

## Run conditions

The run used a Core i7-8550U pinned to logical CPU 1 with nine batches per
measurement and an 8 ms calibration target. The median relative deviation
across cases, measured by median absolute deviation divided by the median,
was 0.60% in Rust and 0.70% in Python. Six of 374 optimised measurements
had a relative deviation above 10%.
Small changes need repeat runs. The metadata records the base commit
of the checkout in `revision` and identifies the measured working sources
by `source_sha256`.
