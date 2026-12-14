# Median microseconds per call

Parentheses show Skarn time divided by historical time for matching successes.
A value above 1× means Skarn took longer.
See [results.csv](results.csv) for results, raw batches, allocations and retries.

## Rust

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `distance` | 1.58 | 1.63 (6.15×) | 1.51 (3.53×) | 1.67 (1.93×) | 19.2 (23.4×) |
| `bearing` | 1.56 | 1.62 (5.87×) | 1.60 (3.27×) | 1.68 (1.96×) | 21.6 (22.9×) |
| `inverse` | 1.66 | 1.78 (6.41×) | 1.71 (3.88×) | 1.82 (2.32×) | 20.5 (23.8×) |
| `walk` | 2.00 (6.24×) | 2.02 (5.81×) | 1.99 (5.50×) | 2.47 (7.42×) | 47.1 (168×) |
| `length` | 1.73 | 1.79 (3.57×) | 1.79 (2.31×) | 2.03 (1.24×) | 44.5 (26.7×) |
| `perimeter` | 7.48 | 7.68 (1.96×) | 7.51 (1.43×) | 8.53 (1.14×) | 95.4 (14.4×) |

## Python

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `distance` | 1.44 | 1.60 (5.09×) | 1.43 (3.09×) | 1.58 (1.71×) | 19.3 (21.4×) |
| `bearing` | 1.71 | 1.79 (5.08×) | 1.99 (3.99×) | 2.01 (2.29×) | 22.0 (22.1×) |
| `inverse` | 2.05 | 2.14 (4.69×) | 2.19 (3.61×) | 2.15 (2.34×) | 20.3 (17.9×) |
| `walk` | 2.39 (5.22×) | 2.07 (4.34×) | 2.20 (4.14×) | 2.65 (5.71×) | 33.8 (82.8×) |
| `length` | 1.87 | 1.94 (3.07×) | 1.92 (2.10×) | 2.19 (1.35×) | 44.5 (24.0×) |
| `perimeter` | 8.21 | 7.97 (1.98×) | 8.40 (1.53×) | 7.94 (1.02×) | 95.7 (14.1×) |

## Additional cases

| Case | Rust | Python |
| --- | ---: | ---: |
| `inverse/prolate` | 23.4 (19.0×) | 23.5 (18.0×) |
| `walk/prolate` | 43.4 | 50.0 |
| `inverse/oblate` | 22.0 (24.1×) | 20.7 (19.5×) |
| `walk/oblate` | 43.4 (107×) | 44.7 (81.8×) |
| `inverse/sphere` | 2.35 (5.33×) | 2.64 (4.78×) |
| `walk/sphere` | 10.4 (29.3×) | 11.0 (23.4×) |
| `inverse/coincident` | 0.00653 | 0.115 |
| `inverse/sub_nm` | 1.41 | 1.50 |
| `inverse/exhausted` | 206 (precision) | 220 (precision) |
| `bearing/tie` | 18.7 (ambiguous) | 19.2 (ambiguous) |
| `inverse/near_tie` | 207 (precision) | 220 (precision) |
| `distance/near_tie` | 1,344 (2,117×) | 1,404 (1,887×) |
| `walk/multi_turn` | 56.2 | 46.6 |
| `walk/exhausted` | 0.0560 (precision) | 0.549 (precision) |
| `inverse/dateline` | 1.84 (2.98×) | 1.95 (2.54×) |
| `length/n4` | 3.19 (1.71×) | 2.95 (1.58×) |
| `length/n16` | 11.0 (1.25×) | 11.3 (1.28×) |
| `length/n64` | 47.4 (1.30×) | 43.5 (1.23×) |
