# Median microseconds per call

Parentheses show native baseline time divided by current time for matching successes.
A value above 1× means the optimisation reduced latency.
See [results.csv](results.csv) for results, raw batches, allocations and retries.

## Rust

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `length` | 2.30 (1.47×) | 2.35 (1.46×) | 2.35 (1.46×) | 3.06 (1.49×) | 24.8 (1.07×) |
| `perimeter` | 7.02 (1.46×) | 6.78 (1.50×) | 6.92 (1.48×) | 7.90 (1.72×) | 52.5 (1.10×) |

## Python

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `length` | 2.39 (1.46×) | 2.54 (1.40×) | 2.56 (1.40×) | 3.25 (1.44×) | 24.9 (1.01×) |
| `perimeter` | 7.09 (1.47×) | 7.08 (1.46×) | 7.06 (1.47×) | 8.03 (1.54×) | 52.8 (1.01×) |

## Additional cases

| Case | Rust | Python |
| --- | ---: | ---: |
| `length/n4` | 4.28 (1.59×) | 4.48 (1.55×) |
| `length/n16` | 17.0 (1.96×) | 17.3 (1.94×) |
| `length/n64` | 67.1 (2.07×) | 68.1 (2.03×) |
| `perimeter/n4` | 7.86 (1.55×) | 8.02 (1.54×) |
| `perimeter/n16` | 42.1 (1.73×) | 33.7 (1.54×) |
| `perimeter/n64` | 140 (1.50×) | 140 (1.52×) |
| `length/n256` | 215 (2.04×) | 222 (2.42×) |
| `perimeter/n256` | 643 (1.33×) | 634 (1.35×) |
| `length/n1024` | 867 (2.02×) | 869 (2.01×) |
| `perimeter/n1024` | 3,163 (1.24×) | 3,001 (1.30×) |
| `length/single` | 2.21 (0.997×) | 2.36 (0.985×) |
| `length/mixed` | 16.4 (1.10×) | 16.7 (1.08×) |
