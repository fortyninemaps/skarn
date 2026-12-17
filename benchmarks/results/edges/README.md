# Vectorised length and perimeter

[All scalar comparisons](speedups.md) · [Historical comparison](tables.md) · [Raw batches and counters](results.csv) · [Run metadata](run.json) · [Method](../../README.md)

On an Intel Core i7-8550U, the two-edge Python `length` calls ran **1.57×
faster at 16 m and 1.65× faster at 265 km** than scalar Skarn at `673697d`.
The corresponding four-edge `perimeter` calls improved by **1.49× and
1.58×**. The largest gains in Python came on lines with 16 to 1,024
vertices, at 2.19–2.26×. These measurements use the existing public
APIs on constructed geometries. They include Python binding costs and
all ring validation.

## Median microseconds per call

Each arrow goes from scalar Skarn to this build. Speedup divides the
scalar time by the new time. The edge counts come from a separate Rust
pass and exclude padding. A line with `n` vertices has `n − 1` edges,
while a ring with `n` vertices includes the closing edge.

| Case | SIMD edges / total | Rust before → after | Speedup | Python before → after | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| `length/metres` | 2 / 2 | 3.96 → 2.43 | 1.63× | 4.11 → 2.62 | 1.57× |
| `length/regional` | 2 / 2 | 5.25 → 3.09 | 1.70× | 5.40 → 3.28 | 1.65× |
| `perimeter/metres` | 4 / 4 | 12.57 → 8.53 | 1.47× | 12.94 → 8.71 | 1.49× |
| `perimeter/regional` | 4 / 4 | 15.09 → 9.66 | 1.56× | 15.27 → 9.65 | 1.58× |
| `length/n64` | 63 / 63 | 160.0 → 68.17 | 2.35× | 157.8 → 69.85 | 2.26× |
| `perimeter/n64` | 64 / 64 | 276.8 → 181.4 | 1.53× | 271.1 → 175.7 | 1.54× |
| `length/n1024` | 1023 / 1023 | 2,000.5 → 869.1 | 2.30× | 1,987.8 → 878.2 | 2.26× |
| `perimeter/n1024` | 1024 / 1024 | 4,723.9 → 3,590.8 | 1.32× | 4,661.9 → 3,291.8 | 1.42× |
| `length/mixed` | 5 / 6 | 26.70 → 23.20 | 1.15× | 27.17 → 24.00 | 1.13× |
| `length/single` | 0 / 1 | 2.54 → 2.53 | 1.00× | 2.68 → 2.74 | 0.98× |
| `length/antipodal` | 0 / 2 | 44.18 → 44.11 | 1.00× | 45.09 → 43.97 | 1.03× |
| `perimeter/antipodal` | 0 / 4 | 96.68 → 94.20 | 1.03× | 97.21 → 97.18 | 1.00× |

## What changed

The [edge solver](../../../src/geodesic/local/batch.rs) packs two or
four eligible edges on x86-64 CPUs with AVX2 and FMA. Inspection of the
release binary confirmed packed double-precision adds, products, divisions
and fused operations. The initial four-lane version wasted work on pairs.
The two-lane kernel handles these and two-edge tails. Other targets
keep the scalar path. See the [numerical checks](../../../docs/math.md#several-edges-at-once).

- All 22 cases returned identical values to the scalar revision in both
  APIs. Allocation counts, allocated bytes, local solver successes and
  precision retries were unchanged. The mixed path resolved five short
  edges in SIMD and used the scalar solver for its 90° longitude step.
- The near-antipodal cases and the single edge used the scalar solver.
  Their small timing changes are within a few percent. Ring validation,
  including pairwise boundary checks, still runs before measuring the
  perimeter and limits the gain on larger rings.
- The scalar Rust `length/n256` batches had 12.9% median absolute deviation.
  Use the other vertex counts alongside that result. Both runs used
  11 timed batches per case and a 12 ms calibration target on logical CPU 1.
- The historical GeographicLib-backed revision at `0f68fe8` was still
  faster on both normal profiles. It gave a different length and rejected
  the ring on the 121 nm profile, so the historical table omits those ratios.

## Control with the same CPU features

The standard build enables AVX2 and fused multiply-add (FMA) inside the
packed kernel at runtime. For a second comparison, both Rust libraries
and the Python extensions were compiled with those features enabled
throughout. This lets the scalar solver use hardware FMA too.

| Python case | Standard build speedup | Both builds with AVX2 and FMA |
| --- | ---: | ---: |
| `length/metres` | 1.57× | 1.40× |
| `length/regional` | 1.65× | 1.44× |
| `perimeter/metres` | 1.49× | 1.47× |
| `perimeter/regional` | 1.58× | 1.54× |
| `length/n64` | 2.26× | 2.03× |
| `length/n1024` | 2.26× | 2.01× |

Processing several edges together still roughly halved the time for the
two longer lines. These ratios cover the whole call, including sharing
spheroid constants across groups. All measured outputs matched between
the two runs. The control requires a CPU that supports both features.

```sh
RUSTFLAGS='-C target-feature=+avx2,+fma' python benchmarks/run.py \
  --edges --with-scalar --cpu 1 --samples 11 --target-ms 12
```

[Control timings](avx2/speedups.md) · [Raw batches](avx2/results.csv) · [Run metadata](avx2/run.json)
