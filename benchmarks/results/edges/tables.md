# Median microseconds per call

Parentheses show Skarn time divided by historical time for matching successes.
A value above 1× means Skarn took longer.
See [results.csv](results.csv) for results, raw batches, allocations and retries.

## Rust

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `length` | 2.36 | 2.43 (4.96×) | 2.43 (3.16×) | 3.09 (2.08×) | 44.1 (26.5×) |
| `perimeter` | 8.70 | 8.33 (2.11×) | 8.53 (1.61×) | 9.66 (1.25×) | 94.2 (14.2×) |

## Python

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `length` | 2.54 | 2.62 (4.15×) | 2.62 (2.84×) | 3.28 (2.01×) | 44.0 (23.8×) |
| `perimeter` | 8.85 | 8.64 (2.13×) | 8.71 (1.60×) | 9.65 (1.26×) | 97.2 (14.4×) |

## Additional cases

| Case | Rust | Python |
| --- | ---: | ---: |
| `length/n4` | 4.42 (2.62×) | 4.68 (2.57×) |
| `length/n16` | 17.2 (2.06×) | 17.8 (2.05×) |
| `length/n64` | 68.2 (1.93×) | 69.8 (1.93×) |
| `perimeter/n4` | 9.73 (1.29×) | 9.38 (1.27×) |
| `perimeter/n16` | 41.1 (0.924×) | 40.7 (0.922×) |
| `perimeter/n64` | 181 (1.13×) | 176 (1.12×) |
| `length/n256` | 220 (2.25×) | 224 (2.27×) |
| `perimeter/n256` | 777 (1.23×) | 734 (1.18×) |
| `length/n1024` | 869 (2.22×) | 878 (2.24×) |
| `perimeter/n1024` | 3,591 (1.30×) | 3,292 (1.23×) |
| `length/single` | 2.53 (4.52×) | 2.74 (3.91×) |
| `length/mixed` | 23.2 (11.1×) | 24.0 (10.5×) |
