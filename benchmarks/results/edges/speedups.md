# Median microseconds per call

Parentheses show native baseline time divided by current time for matching successes.
A value above 1× means the optimisation reduced latency.
See [results.csv](results.csv) for results, raw batches, allocations and retries.

## Rust

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `length` | 2.36 (1.65×) | 2.43 (1.61×) | 2.43 (1.63×) | 3.09 (1.70×) | 44.1 (1.00×) |
| `perimeter` | 8.70 (1.45×) | 8.33 (1.51×) | 8.53 (1.47×) | 9.66 (1.56×) | 94.2 (1.03×) |

## Python

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `length` | 2.54 (1.56×) | 2.62 (1.55×) | 2.62 (1.57×) | 3.28 (1.65×) | 44.0 (1.03×) |
| `perimeter` | 8.85 (1.45×) | 8.64 (1.48×) | 8.71 (1.49×) | 9.65 (1.58×) | 97.2 (1.00×) |

## Additional cases

| Case | Rust | Python |
| --- | ---: | ---: |
| `length/n4` | 4.42 (2.50×) | 4.68 (1.69×) |
| `length/n16` | 17.2 (2.22×) | 17.8 (2.19×) |
| `length/n64` | 68.2 (2.35×) | 69.8 (2.26×) |
| `perimeter/n4` | 9.73 (1.55×) | 9.38 (1.62×) |
| `perimeter/n16` | 41.1 (1.55×) | 40.7 (1.56×) |
| `perimeter/n64` | 181 (1.53×) | 176 (1.54×) |
| `length/n256` | 220 (2.66×) | 224 (2.22×) |
| `perimeter/n256` | 777 (1.31×) | 734 (1.39×) |
| `length/n1024` | 869 (2.30×) | 878 (2.26×) |
| `perimeter/n1024` | 3,591 (1.32×) | 3,292 (1.42×) |
| `length/single` | 2.53 (1.00×) | 2.74 (0.979×) |
| `length/mixed` | 23.2 (1.15×) | 24.0 (1.13×) |
