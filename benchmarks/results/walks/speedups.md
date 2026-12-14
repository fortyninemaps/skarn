# Median microseconds per call

Parentheses show native baseline time divided by current time for matching successes.
A value above 1× means the optimisation reduced latency.
See [results.csv](results.csv) for results, raw batches, allocations and retries.

## Rust

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `walk` | 1.74 (1.19×) | 1.71 (1.34×) | 1.54 (1.33×) | 1.64 (1.65×) | 34.9 (1.00×) |

## Python

| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| `walk` | 1.83 (1.17×) | 1.93 (1.11×) | 2.29 (1.09×) | 2.17 (1.23×) | 39.1 (0.981×) |

## Additional cases

| Case | Rust | Python |
| --- | ---: | ---: |
| `walk/prolate` | 43.5 (1.02×) | 45.8 (0.972×) |
| `walk/oblate` | 45.0 (1.18×) | 46.4 (1.05×) |
| `walk/sphere` | 11.6 (1.03×) | 14.0 (1.02×) |
| `walk/multi_turn` | 43.6 (1.01×) | 52.7 (0.975×) |
| `walk/exhausted` | 0.0600 (precision) | 0.616 (precision) |
