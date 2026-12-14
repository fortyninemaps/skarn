# Median microseconds per call

Parentheses show native baseline time divided by current time for matching successes.
A value above 1× means the optimisation reduced latency.
See [results.csv](results.csv) for results, raw batches, allocations and retries.

## Rust

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `distance` | 1.58 (1.45×) | 1.63 (1.38×) | 1.51 (1.43×) | 1.67 (1.76×) | 19.2 (1.13×) |
| `bearing` | 1.56 (1.40×) | 1.62 (1.39×) | 1.60 (1.39×) | 1.68 (2.01×) | 21.6 (1.12×) |
| `inverse` | 1.66 (1.37×) | 1.78 (1.30×) | 1.71 (1.34×) | 1.82 (1.62×) | 20.5 (0.973×) |
| `walk` | 2.00 (1.01×) | 2.02 (0.992×) | 1.99 (1.05×) | 2.47 (1.16×) | 47.1 (0.778×) |
| `length` | 1.73 (1.40×) | 1.79 (1.37×) | 1.79 (1.35×) | 2.03 (1.59×) | 44.5 (1.06×) |
| `perimeter` | 7.48 (1.18×) | 7.68 (1.10×) | 7.51 (1.11×) | 8.53 (1.10×) | 95.4 (1.07×) |

## Python

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `distance` | 1.44 (1.45×) | 1.60 (1.30×) | 1.43 (1.44×) | 1.58 (1.75×) | 19.3 (1.00×) |
| `bearing` | 1.71 (1.35×) | 1.79 (1.45×) | 1.99 (1.22×) | 2.01 (1.65×) | 22.0 (0.986×) |
| `inverse` | 2.05 (1.28×) | 2.14 (1.31×) | 2.19 (1.38×) | 2.15 (1.66×) | 20.3 (1.12×) |
| `walk` | 2.39 (0.958×) | 2.07 (1.26×) | 2.20 (1.01×) | 2.65 (1.05×) | 33.8 (0.988×) |
| `length` | 1.87 (1.37×) | 1.94 (1.35×) | 1.92 (1.34×) | 2.19 (1.51×) | 44.5 (1.06×) |
| `perimeter` | 8.21 (1.06×) | 7.97 (1.07×) | 8.40 (1.08×) | 7.94 (1.19×) | 95.7 (1.07×) |

## Additional cases

| Case | Rust | Python |
| --- | ---: | ---: |
| `inverse/prolate` | 23.4 (1.14×) | 23.5 (0.996×) |
| `walk/prolate` | 43.4 (1.13×) | 50.0 (0.990×) |
| `inverse/oblate` | 22.0 (0.930×) | 20.7 (1.10×) |
| `walk/oblate` | 43.4 (1.21×) | 44.7 (0.949×) |
| `inverse/sphere` | 2.35 (1.09×) | 2.64 (0.951×) |
| `walk/sphere` | 10.4 (0.977×) | 11.0 (0.962×) |
| `inverse/coincident` | 0.00653 (1.06×) | 0.115 (1.03×) |
| `inverse/sub_nm` | 1.41 (1.44×) | 1.50 (1.59×) |
| `inverse/exhausted` | 206 (precision) | 220 (precision) |
| `bearing/tie` | 18.7 (ambiguous) | 19.2 (ambiguous) |
| `inverse/near_tie` | 207 (precision) | 220 (precision) |
| `distance/near_tie` | 1,344 (0.988×) | 1,404 (1.00×) |
| `walk/multi_turn` | 56.2 (0.822×) | 46.6 (1.01×) |
| `walk/exhausted` | 0.0560 (precision) | 0.549 (precision) |
| `inverse/dateline` | 1.84 (1.64×) | 1.95 (1.61×) |
| `length/n4` | 3.19 (1.61×) | 2.95 (1.63×) |
| `length/n16` | 11.0 (1.58×) | 11.3 (1.62×) |
| `length/n64` | 47.4 (1.45×) | 43.5 (1.64×) |
