# Analytical bounds for short geodesics

[Speedups](speedups.md) · [Historical comparison](tables.md) · [Raw timings](results.csv) · [Run metadata](run.json) · [Accuracy checks](checks.json)

The [short-arc solver](../../../docs/math.md#short-arcs-for-point-queries)
reduced Python distance, bearing and inverse times by 18–31% at 16 m
and 39–43% at 265 km. The comparison uses the same vectorised Skarn
build at `e146574` as the starting point for both APIs. The earlier
GeographicLib-backed version remains faster on these inputs.

## Median microseconds per call

Each arrow shows `e146574` → this build. Speedup divides the earlier
median by the new one. The [fixed cases](../../cases.py) ran on logical
CPU 1 of an Intel Core i7-8550U with 11 timed batches and a 12 ms
calibration target. Python timings include the binding overhead.

| Case | Rust before → after | Speedup | Python before → after | Speedup |
| --- | ---: | ---: | ---: | ---: |
| `distance/metres` | 2.16 → 1.51 | 1.43× | 2.06 → 1.43 | 1.44× |
| `bearing/metres` | 2.22 → 1.60 | 1.39× | 2.42 → 1.99 | 1.22× |
| `inverse/metres` | 2.30 → 1.71 | 1.34× | 3.02 → 2.19 | 1.38× |
| `walk/metres` | 2.09 → 1.99 | 1.05× | 2.21 → 2.20 | 1.01× |
| `length/metres` | 2.40 → 1.79 | 1.35× | 2.58 → 1.92 | 1.34× |
| `perimeter/metres` | 8.31 → 7.51 | 1.11× | 9.07 → 8.40 | 1.08× |
| `distance/regional` | 2.94 → 1.67 | 1.76× | 2.77 → 1.58 | 1.75× |
| `bearing/regional` | 3.38 → 1.68 | 2.01× | 3.32 → 2.01 | 1.65× |
| `inverse/regional` | 2.95 → 1.82 | 1.62× | 3.58 → 2.15 | 1.66× |
| `walk/regional` | 2.87 → 2.47 | 1.16× | 2.79 → 2.65 | 1.05× |
| `length/regional` | 3.23 → 2.03 | 1.59× | 3.32 → 2.19 | 1.51× |
| `perimeter/regional` | 9.35 → 8.53 | 1.10× | 9.48 → 7.94 | 1.19× |
| `length/n64` | 68.70 → 47.36 | 1.45× | 71.37 → 43.55 | 1.64× |

The timed subset covers 48 cases. On both APIs 44 returned results
within tolerance and four raised expected errors. The full matrix
also passed with 182 successes and five expected errors per API.
The counts of allocations, retries, short-arc successes and accepted
SIMD edges were unchanged across the timed subset. The 64-vertex
length changed by one binary64 step.

The first Rust timings suggested slowdowns for near-antipodal and
multi-turn walks. Both skip the short-arc calculation. A [repeat
check](controls.csv) alternated the order of the same two Rust binaries
over ten passes, using five timed batches at a 4 ms calibration target
per case per build. Median paired speedups for the two walks were
1.04× and 1.02×, with samples on both sides of 1×. There is no clear
change on those paths. In contrast, the regional distance, bearing and
inverse queries improved in all ten passes, with median paired speedups
of 1.77×, 1.69× and 1.65×.

## Accuracy

The [production check](../../../experiments/bounds/current.py) used
the same 8,000 seeded samples as the [prototype study](../../../experiments/bounds/README.md#reproduce).
These span 1 µm to 740 km on a sphere, WGS84 and both flattening limits
at an equatorial radius of 6,378,137 m. The reference uses 256-bit Arb
elliptic integrals, solving each inverse for the rounded input coordinates
from a walk. These are observed errors. The [derivation](../../../docs/math.md#short-integrals)
provides the bounds used for acceptance.

| Largest measured error | `e146574` | This build | Target |
| --- | ---: | ---: | ---: |
| Relative distance | 2.85 × 10⁻¹⁶ | 2.10 × 10⁻¹⁶ | 16 ε ≈ 3.55 × 10⁻¹⁵ |
| Bearing in degrees | 4.47 × 10⁻¹⁴ | 4.88 × 10⁻¹⁴ | 10⁻¹³ |
| Walk coordinate in degrees | 2.31 × 10⁻¹⁴ | 2.31 × 10⁻¹⁴ | 10⁻¹³ |

All 8,000 inverse queries passed on the short path. Of these, 1,177
distances and 386 bearings changed. Separate distance and bearing
queries agreed exactly with the combined result on this sample. The
shared trial ensures this when all three pass locally. Elsewhere the
general solver can finish at different precisions for the three queries.

Walks retained all 7,747 original short-path successes and gained 106.
The remaining 147 used the general solver. The returned coordinates
were identical to the earlier build on every sample. All 7,853 local
walks matched the nearest binary64 reference coordinates. Thirteen
general solves differed from nearest rounding within the angular target.

## Reproduce

Use the [benchmark setup](../../README.md) with both baseline revisions
available. The last two commands reuse the research scripts and require
python-flint 0.8.0 for the reference calculation. The probe comes from
the benchmark build under the same Cargo target directory.

```sh
python benchmarks/run.py --with-vector --check --cpu 1
python benchmarks/run.py --with-vector --cpu 1 --samples 11 --target-ms 12 \
  --filter '^(distance|bearing|inverse|walk|length|perimeter)/'
python experiments/bounds/run.py --out target/bounds --check-only
python experiments/bounds/current.py target/bounds
```
