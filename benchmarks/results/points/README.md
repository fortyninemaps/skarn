# Ordinary point queries

[All native comparisons](speedups.md) · [GeographicLib comparison](tables.md) · [Raw batches and diagnostics](results.csv) · [Run metadata](run.json) · [Method](../../README.md)

The eight WGS84 point queries at 16.25 m and 264.64 km sped up by a
median **10.8× in Rust and 10.7× in Python** over the previous native
solver at `0791212`. Each operation and distance has equal weight.
The median time relative to GeographicLib-backed Skarn at `0f68fe8`
is still 5.2× in Rust and 4.4× in Python. The historical build includes
Skarn's own code and bindings. Both comparisons use the same frozen
inputs, with the three release builds taking turns on one logical CPU.

## Median microseconds per call

The arrows show the previous native solver and this build. The last
two columns give the historical times when the outputs matched.

| Case | Rust before → after | Speedup | Python before → after | Speedup | Historical Rust | Historical Python |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `distance/metres` | 21.6 → 2.04 | 10.6× | 32.6 → 2.71 | 12.1× | 0.385 | 0.596 |
| `bearing/metres` | 23.5 → 2.21 | 10.7× | 25.3 → 2.3 | 11× | 0.426 | 0.521 |
| `inverse/metres` | 23.3 → 2.52 | 9.22× | 31.1 → 2.87 | 10.8× | 0.439 | 0.671 |
| `walk/metres` | 26.2 → 2.3 | 11.4× | 25.4 → 2.69 | 9.45× | 0.377 | 0.525 |
| `distance/regional` | 28.8 → 2.72 | 10.6× | 29.6 → 2.9 | 10.2× | 0.782 | 0.855 |
| `bearing/regional` | 36.3 → 3.33 | 10.9× | 31.5 → 2.96 | 10.6× | 0.949 | 0.883 |
| `inverse/regional` | 41.7 → 3.68 | 11.3× | 32.1 → 3.41 | 9.42× | 0.94 | 1.56 |
| `walk/regional` | 36.2 → 2.79 | 13× | 56.8 → 2.76 | 20.6× | 0.357 | 0.469 |
| `inverse/floor` | 22.9 → 2.29 | 9.98× | 23.2 → 2.58 | 8.98× | — | — |
| `walk/floor` | 24.1 → 2.01 | 12× | 28.8 → 2.33 | 12.4× | 0.321 | 0.579 |
| `inverse/cm` | 25.5 → 2.65 | 9.61× | 22.9 → 2.45 | 9.35× | 0.305 | 0.454 |
| `walk/cm` | 26.6 → 2.19 | 12.2× | 21.6 → 2.27 | 9.54× | 0.369 | 0.517 |
| `inverse/dateline` | 29.3 → 3.12 | 9.38× | 27.6 → 3.12 | 8.86× | 0.648 | 0.821 |
| `length/n64` | 1,589 → 198 | 8.04× | 1,881 → 182 | 10.3× | 36.7 | 40.4 |
| `inverse/antipodal` | 23.4 → 24.9 | 0.941× | 22.1 → 23.1 | 0.953× | 0.995 | 1.24 |
| `walk/antipodal` | 42.6 → 50.2 | 0.849× | 39 → 38.9 | 1× | 0.359 | 0.41 |

The 121 nm and 12.7 cm profiles together gave a median speedup of
10.4× in Rust and 10.0× in Python across the same four operations.
All 16 small and ordinary point cases finished on the short arc path
without a Rust heap allocation. Previously each needed a double-double
interval retry. The 64-vertex length calculation eliminated 63 such retries.
The four near-antipodal queries still use the general solver.

## How much to expect

The full run used a Core i7-8550U pinned to logical CPU 1 with nine
batches and an 8 ms calibration target. For each case divide the median
absolute deviation by the median time. The median of these percentages
across the 187 cases was 3.37% in Rust and 4.08% in Python.
The metadata records the checkout's base commit in `revision`
and the measured sources in `source_sha256`.

For a check on timing variation, I alternated the two native builds
six times, using five batches and a 4 ms target each time. Taking
the median time per build across those repeats gave the following
median speedups over the point cases.

| Point queries | Rust | Python |
| --- | ---: | ---: |
| 16 m and 265 km | 10.8× | 10.2× |
| Near antipodes | 1.02× | 0.99× |

The Python regional walk repeated at **31.9 → 2.98 µs**, or 10.7×.
The unusually slow baseline in the full run makes its 20.6× figure
a poor prediction for this case. Similarly, the slower Rust antipodal
walk in that run did not reproduce. Repeated timings for the eight
near-antipodal measurements were within 4% of the previous build.
The additional long spherical inverse and walk varied more, with Rust
times up 10–12% in the repeats and within 4% of the previous build
in the full run. In 16 further alternations the two long spherical
times were within 5% of the previous build in both APIs. The near-tie
distance and inverse were within 7%. These cases still spend almost
all their time in the general solver.

A separate sample used 2,000 random bearings and starting points per
shape and distance range. All 32,000 inverses used the short arc
calculation. Walks have a tighter acceptance check because a rounded
coordinate becomes the input to subsequent queries. The following
counts are for the original walk of each round trip.

| Distance | Short walks accepted out of 8,000 | WGS84 only, out of 2,000 |
| --- | ---: | ---: |
| 1 µm to 1 m | 8,000 | 2,000 |
| 1 m to 10 km | 7,999 | 2,000 |
| 10 to 500 km | 7,837 | 1,980 |
| 550 to 740 km | 7,020 | 1,766 |

These counts depend on the inputs. Starting latitudes were uniform
between −80° and 80°. The first two ranges used logarithmically
distributed distances, the other two uniform distances. The four
shapes were a sphere, WGS84 and both flattening limits, all with
equatorial radius 6,378,137 m.

## Which changes helped

The [short arc calculation](../../../docs/math.md#short-arcs-for-point-queries)
evaluates the same auxiliary-sphere integrals as the general solver.
It uses a scalar estimate, then checks the residual, the shortest-path
branch for an inverse and the error bounds on the requested outputs.
A failed check restarts the general solver. The API, precision limits,
geometry tolerance and benchmark input set are unchanged.

I tried the following approaches in shorter Rust runs. Their timing
ratios are approximate and each used a different starting point.

* **Skipping the binary64 interval attempt** sped up typical inverses
  by about 1.2–1.5×, but the near-antipodal inverse took 2.5× as
  long and the 64-vertex length took 1.6× as long. I discarded this
  change.
* **Bounding a short arc directly** gave the largest gain. Two or five
  Gauss–Legendre nodes suffice for the corrections to distance and
  longitude. A compensated centre and a single absolute error radius
  track each calculation. Even with fully compensated polynomials,
  the 16 m inverse and walk were about 5–6× faster than the previous
  native solver.
* **Reusing reciprocal factorials** sped up the two ordinary inverses
  by about 1.3–1.4×. A small-angle polynomial at the integration
  nodes, fewer estimates for tiny arcs and stopping when a proposal
  repeats gave another 1.05–1.25× on ordinary inverses and walks.
* **Evaluating only the high-order terms in binary64** helped when
  their rounding errors were bounded at the scale of those terms.
  A coarser bound triggered general solves on both ordinary walks.
  The tighter version improved the regional inverse by about 1.3×
  and the walk by 1.2× in the shorter runs.
* **Testing for identical positions before solver setup** brought the
  Rust coincident inverse down from 22 ns to 7 ns. Different longitudes
  at the same pole still count as one position.

The general solver still supplies the tangent for stored tracks and
samples buffer vertices. Using the faster walk for a 12.7 cm line
buffer moved one vertex by one binary64 step in each coordinate.
A 280-bit calculation confirmed the new coordinates, but the resulting
area differed by about 4.3 × 10⁻¹¹ m². Keeping the original sampler
preserved the constructed geometry and the benchmark comparison limits.

## Accuracy checks

Both native builds gave 182 successes, four expected precision errors
and one expected ambiguity per API. All matched under the existing
comparison rules. The only changed summary was the length of the 11 nm
overlap. It moved by one binary64 step to the nearest value of
`a π × longitude_difference / 180` on the equator, checked at 320 bits.
The reported overlap still has one component. For 152 cases per API
the GeographicLib-backed implementation also gave comparable successful
results.

The [integration tests](../../../tests/geodesics.rs) include independent
values on either side of the quadrature switch and for the limiting
flattenings. The arithmetic tests compare the propagated error radii,
trigonometric enclosures and quadrature constants against fixed-point
intervals. Additional experiments on the measured Linux wheel used
the sphere, WGS84, and flattenings of ±0.02.

* On the same 400 local inverses as the first pass, the largest
  differences from rounded 280-bit elliptic integral references were
  below 2.18 × 10⁻¹⁶ relative distance and 5.69 × 10⁻¹⁴ degrees bearing.
* A separate 280-bit calculation checked 2,000 walks with distances
  drawn from four ranges spanning 1 µm to 800 km. The largest coordinate
  error was below 1.96 × 10⁻¹⁴ degrees. For the 1,960 endpoints within
  40° longitude of the start, inverse errors were below 1.97 × 10⁻¹⁶
  relative distance and 3.39 × 10⁻¹⁴ degrees bearing. This includes
  checking distance and bearing independently. In a 789 km oblate
  example outside the short arc filters, the separate bearing and the
  combined inverse differed by one step, as in the previous solver.
  Each request checks the precision needed for its own outputs.
* Across 32,000 round trips with starting latitudes between −80° and
  80°, every inverse succeeded. The largest latitude error plus
  longitude error weighted by the cosine of the destination latitude
  was below 3 × 10⁻¹⁴ degrees. These round trips measure consistency.
  The independent references test accuracy.
* A separate comparison with GeographicLib's `GeodSolve -E` covered
  5,000 inverses and 5,000 walks on WGS84, both flattening limits and
  two nearly spherical bodies. These include near-antipodal routes and
  walks up to 180,000 km. All distance differences, endpoint separations
  and inverse round trips were below 1 µm.

An independent review found a cancellation across the pole. On a unit
sphere, walking 0.04 from (−180°, 89°) with bearing −10⁻¹⁴° rounded
the longitude to zero. Measuring from the opposite meridian before
rounding preserves the +1.7737721814186065 × 10⁻¹⁴° offset. Both
directions are regression tests. After the fix all 7,291 short walks
in the reviewer's high-precision checks matched the rounded references.
The 5,693 inverse checks stayed within the accuracy goals. These samples
supplement the [error bounds](../../../docs/math.md#short-arcs-for-point-queries).
