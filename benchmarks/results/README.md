# First benchmark comparison

[Every operation](tables.md) · [Raw samples and diagnostics](results.csv) · [Run metadata](run.json) · [Method and reproduction](../README.md)

Both APIs passed all 187 Skarn checks, with 182 successes, four expected
precision errors and one expected ambiguity. There were **152 comparable
pairs per API**, including every normal-scale case. The largest absolute
cost among the matched cases was buffering a five-vertex bent line. The
largest relative gap was the distance calculation near a geodesic tie.

The baseline is the complete GeographicLib-backed Skarn implementation
at `0f68fe8`. The current implementation is based on `2b1b712`, with the
benchmark counters disabled for timing. Both builds used the same host,
release settings and inputs. The implementation differences include the
cost of the new precision guarantees.

## Selected median times

Each pair of columns gives microseconds per call. The Python measurements
include the Python loop and binding overhead. All rows below passed the
[comparison checks](../README.md#result-checks-and-columns).

| Operation and input | Rust | Baseline Rust | Python | Baseline Python |
| --- | ---: | ---: | ---: | ---: |
| Inverse, 12.7 cm | 308 | 0.271 | 310 | 0.404 |
| Inverse, 16 m | 315 | 0.423 | 325 | 0.552 |
| Inverse, 265 km | 387 | 0.784 | 393 | 0.917 |
| Inverse, near antipodes | 35.0 | 0.865 | 36.6 | 0.989 |
| Walk, 16 m | 243 | 0.337 | 246 | 0.470 |
| Area, 16 m diagonal | 1,804 | 17.0 | 1,817 | 17.2 |
| Union, 265 km diagonal | 13,753 | 110 | 13,881 | 111 |
| Line buffer, 265 km | 14,204 | 38.9 | 14,105 | 38.6 |
| Line buffer, five vertices | 436,540 | 2,090 | 430,106 | 2,110 |

## Precision and input size

* All four local inverse cases retried in double-double precision. The
  near-antipodal pair finished in binary64. None of these warmed calls
  allocated. The 16 m inverse handled about 3,180 calls/s in Rust and
  3,070 calls/s in Python. The gap to the baseline was already present
  in the Rust measurements.
* The near-tie distance reached 256 bits, made 39,456 allocation requests
  and took 3.02 ms in Rust, about 4,829 times the historical duration.
  The inverse on the same endpoints reported insufficient precision
  because the bearing was unresolved.
* Increasing the path from 4 to 64 vertices raised Rust length time from
  1.11 to 23.37 ms. All 63 edges of the longer path needed a retry.
  Increasing the circle resolution from 4 to 64 raised point buffer time
  from 2.65 to 43.33 ms. The five-vertex bent line buffer involved 1,715
  adaptive solves, of which 864 retried.
* The 121 nm rectangle needed 256-bit arithmetic for its area. The
  warmed call requested 5.59 MB across 135,128 allocations and
  reallocations. The 16 m rectangle needed five allocation requests and
  2,344 bytes. These totals measure allocation traffic during a call.

## Cases excluded from ratios

| Scale | Cases per API | Matched | Excluded |
| --- | ---: | ---: | ---: |
| Small | 66 | 39 | 27 |
| Normal | 78 | 78 | 0 |
| Large | 43 | 35 | 8 |

Of the 35 exclusions, five were expected Skarn errors, 14 were errors in
the baseline on successful Skarn cases, and 16 had differing results or
API conventions. For example, the baseline rejected the smallest ring
and reported about twice the shared length for its partial edge overlap.
It returned 0.34375 m² for the polar band. Skarn returned the reference
0.3235444522288977 m². All timings remain in the CSV.

## Variability

This is one run on a Core i7-8550U pinned to logical CPU 1, with nine
batches per measurement and an 8 ms calibration target. The median
relative median absolute deviation across Skarn cases was 0.53% in Rust
and 0.50% in Python. Five of the 748 measurements across both revisions
and APIs had a relative deviation above 10%. Small timing differences
and comparisons across hosts warrant repeat runs. The cases are
deliberately varied and have no application-specific weights.
