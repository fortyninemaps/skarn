# Median microseconds per call

Parentheses show Skarn time divided by historical time for matching successes.
A value above 1× means Skarn took longer.
See [results.csv](results.csv) for results, raw batches, allocations and retries.

## Rust

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `walk` | 1.74 (5.12×) | 1.71 (4.17×) | 1.54 (4.52×) | 1.64 (4.70×) | 34.9 (122×) |

## Python

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `walk` | 1.83 (3.99×) | 1.93 (3.90×) | 2.29 (4.00×) | 2.17 (4.10×) | 39.1 (72.1×) |

## Additional cases

| Case | Rust | Python |
| --- | ---: | ---: |
| `walk/prolate` | 43.5 | 45.8 |
| `walk/oblate` | 45.0 (93.6×) | 46.4 (83.0×) |
| `walk/sphere` | 11.6 (26.3×) | 14.0 (26.0×) |
| `walk/multi_turn` | 43.6 | 52.7 |
| `walk/exhausted` | 0.0600 (precision) | 0.616 (precision) |
