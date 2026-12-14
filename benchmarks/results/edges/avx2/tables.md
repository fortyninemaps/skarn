# Median microseconds per call

Parentheses show Skarn time divided by historical time for matching successes.
A value above 1× means Skarn took longer.
See [results.csv](results.csv) for results, raw batches, allocations and retries.

## Rust

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `length` | 2.30 | 2.35 (5.07×) | 2.35 (3.19×) | 3.06 (2.12×) | 24.8 (15.5×) |
| `perimeter` | 7.02 | 6.78 (1.77×) | 6.92 (1.39×) | 7.90 (1.10×) | 52.5 (8.23×) |

## Python

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `length` | 2.39 | 2.54 (4.25×) | 2.56 (2.88×) | 3.25 (2.04×) | 24.9 (14.2×) |
| `perimeter` | 7.09 | 7.08 (1.79×) | 7.06 (1.38×) | 8.03 (1.10×) | 52.8 (8.02×) |

## Additional cases

| Case | Rust | Python |
| --- | ---: | ---: |
| `length/n4` | 4.28 (2.65×) | 4.48 (2.52×) |
| `length/n16` | 17.0 (2.13×) | 17.3 (2.09×) |
| `length/n64` | 67.1 (2.00×) | 68.1 (1.98×) |
| `perimeter/n4` | 7.86 (1.12×) | 8.02 (1.12×) |
| `perimeter/n16` | 42.1 (1.00×) | 33.7 (0.801×) |
| `perimeter/n64` | 140 (0.931×) | 140 (0.923×) |
| `length/n256` | 215 (2.31×) | 222 (2.29×) |
| `perimeter/n256` | 643 (1.06×) | 634 (1.05×) |
| `length/n1024` | 867 (2.32×) | 869 (2.29×) |
| `perimeter/n1024` | 3,163 (1.12×) | 3,001 (1.07×) |
| `length/single` | 2.21 (4.08×) | 2.36 (3.45×) |
| `length/mixed` | 16.4 (8.21×) | 16.7 (6.99×) |
