# Regional geodesic area experiments

**Recommendation.** Keep the existing centred formula for very small rings.
Choose the method for each remaining edge independently. Use the short
endpoint formula on tiny edges and the [spherical term plus polynomial
moments](moments.md) on regional edges, including the
[longitude rescaling](chord.md#rescale-the-trial-area-to-the-known-longitude)
and the short-edge refinements in the `stable` build. Keep the general
integral for other edges and for retries. This is an experiment against
Skarn `9c33831`. The library and public API are unchanged.

The main gain comes from avoiding a full inverse solution and the two
endpoint headings on each eligible edge. A scalar proposal for longitude
on the auxiliary sphere is enough. Integrate the area and the implied
longitude together, then use the known longitude difference to correct
the area and bound what remains. This preserves the shortest spheroidal
geodesic and uses no planar approximation.

## Python timings

Median microseconds per complete `Spheroid.area` call on prebuilt inputs.
The speedup compares current Skarn with the proposed moment method.
The [raw measurements](results/api.csv) include every pass and both
flattening extremes. Scale labels for the tilted quadrilaterals are
approximate edge sizes. The regional box starts at 123° W, 49° N.

| WGS84 input | Current | Nine-point chord | Moments | Speedup |
|---|---:|---:|---:|---:|
| Tilted, 10 m | 16.85 | 16.51 | 16.23 | 1.04× |
| Tilted, 100 m | 197.64 | 28.59 | 19.57 | 10.10× |
| Tilted, 1 km | 203.47 | 30.86 | 21.72 | 9.37× |
| Tilted, 10 km | 180.11 | 29.64 | 19.86 | 9.07× |
| Tilted, 100 km | 185.78 | 30.54 | 20.25 | 9.17× |
| Regional, 2° box | 104.23 | 14.14 | 15.30 | 6.81× |
| Regional, four tilted edges | 213.84 | 31.51 | 22.29 | 9.59× |
| Fixed 64-vertex box with repeated steps | 281.02 | 129.88 | 125.58 | 2.24× |
| Dense 64-vertex ring with tiny edges | 2,872.81 | 254.33 | 253.99 | 11.31× |
| Dense ring crossing the date line | 2,843.89 | 181.49 | 188.87 | 15.06× |
| Dense exterior and hole | 5,010.78 | 394.41 | 448.16 | 11.18× |
| 32 regional edges and two longer ones | 1,661.10 | 393.04 | 299.22 | 5.55× |
| 70° N box | 80.20 | 86.64 | 80.67 | 0.99× |
| Near-antipodal triangle | 139.45 | 141.63 | 137.69 | 1.01× |

The 10 m input already takes the centred shortcut. The 64-vertex box
already benefits from reuse of repeated equal-latitude steps, leaving
only four distinct nonmeridional evaluations. The mixed long ring
demonstrates how two long edges can use the general integral while the
others stay fast. On the four box and tilted cases at f = ±0.02 the
moment speedups ranged from 6.43× to 9.00×.

[Three retry-sensitive cases](results/retries.csv) deserve separate
treatment. The 256-vertex dense ring took 210 ms versus 1.06 ms, and
the 64-vertex smooth regional ring took 57.9 ms versus 0.379 ms.
Current Skarn escalated to 128-bit arithmetic in both cases. Avoiding
that retry explains the unusually large gains. A nearly cancelling
0.102 m² annulus still needed 256 bits and took about 275 ms in both
versions. These are poor predictors of typical throughput.

## What each approach buys

* **Per-edge selection** can ship independently. In the [Rust controls](results/timings.csv)
  the short rule alone sped up the dense 64-vertex ring by 11.65×.
  It had little effect on the 2° box. Simply skipping the initial
  binary64 attempt for regional candidates gave 1.63× on the box and
  1.79× on the skewed ring. The combined speedups include that saving.
* **[Higher-order geodetic series](geodetic.md)** works analytically.
  Degree six on the box and eight on the tilted ring gave useful
  high-precision truncation bounds across WGS84 and both extreme
  flattenings. The binary64 prototype was fastest, but its bounds omit
  the midpoint solve, series evaluation rounding and truncation.
  On 250 additional edges, the largest binary64 error was 6.49e−7 m²,
  larger than the largest degree-14 analytic bound of 2.12e−7 m².
  Revisit only after including the cost of those checks.
* **[Chord quadrature](chord.md)** has a compact derivation, no endpoint
  headings and a single nine-point rule over the full proposed domain.
  Equal latitudes need only five evaluations. It won the box comparisons
  in Python. Adaptive quadrature sometimes helps, at the cost of
  multiple tables and more branching.
* **[Spherical term and moments](moments.md)** uses the exact spherical
  identity plus a series in flattening. One recurrence supplies the even
  moments for longitude and the odd moments for area. It needs 18
  recurrence steps on WGS84 and 30 at the flattening limits. This was
  the fastest version with error tracking on typical tilted WGS84
  rings, and accepted the most skinny rings in our sample. Prefer
  one regional implementation initially. Keep the chord calculation
  for cross-checks and potential later work on equal-latitude edges.

[Common Rust measurements](results/comparison.csv) on WGS84, in µs,
show the extent of the remaining uncertainty about the fastest method.

| Method | 2° box | Tilted | Error tracking |
|---|---:|---:|---|
| Current | 105.14 | 215.34 | Existing |
| Adaptive chord | 17.19 | 26.45 | Draft bounds |
| Nine-point chord with rescaling | 13.87 | 30.20 | Draft bounds |
| Moments with rescaling and tighter bounds | 14.28 | 20.36 | Draft bounds |
| Higher-order endpoint series | 10.35 | 15.69 | Incomplete |

## Correctness and fallback

The archived build keeps the existing small-ring and sphere paths.
For other spheroidal rings, an edge can use a shortcut when both endpoint
latitudes are within ±60° and the absolute differences in latitude and
wrapped longitude are each at most 4°. We chose 4° for testing and left
the optimal cutoff open. The endpoint series used for timing only
has a narrower 2.8° limit. Each method can also reject the proposal or
an unsafe denominator. The shape and size of the whole ring are unrestricted
by these per-edge tests.

For both differences ≤ 0.0004°, [edges.rs](edges.rs) uses the existing
[local curvature bound](../identities/area.md) on the edge. It returns
the same unshifted integral as every other edge. In geodetic sine u the
primitive is c² u Σ (k+1)(E u²)ᵏ/(2k+1), with c = 1−f and E = 1−c².
Through k = 14 its series tail before multiplying by c² u is below
.03031¹⁵/(1−.03031) < 1e−22. A per-edge shift of the primitive would
lose area on mixed boundaries. The existing centred whole-ring rule can
use a shift because the constant integrates to zero around that ring.

The hybrid uses compensated arithmetic and the existing 100-bit interval
tier. It retains meridian handling, repeated parallel steps, integer
longitude turns, the polar anchor, and accumulation of every ring and
hole **before** selecting a side. It requires the raw sum to pass the
existing 12-epsilon screen. Failure reruns the general integral. The
128- and 256-bit tiers always use the general method. The public
16-epsilon accuracy test, small-side check and precision errors remain
in force. No new geographical tolerance is involved.

* The recommended prototype returned identical results on all 187
  fixed Rust benchmark inputs, including four expected errors. The
  archived build passed 123 Rust unit and integration tests and
  38 Python tests.
* [Numerical checks](results/checks.json) used a separate 384-bit
  calculation with numerical inverse and auxiliary arc integration.
  All 3,200 directed edge results enclosed the reference. This covers
  1,600 pairs in both directions, 1,002 tiny and 2,198 regional
  evaluations, including flattening extremes and date-line crossings.
  The largest regional discrepancy used 48.8% of the reported radius.
  The integration orders 12 and 20 had to agree within 1e−25 times
  the longitude change in radians. This is numerical evidence.
  The reference has no rigorous quadrature tail certificate.
* In the [six main rings](results/stable.csv), the largest summed
  radius before final rounding was 8.20e−9 m². For the WGS84 box it
  was 7.23e−10 m² against an allowance of 1.13e−4 m². The final
  binary64 rounding is separate.
* [Coverage checks](results/coverage.json) included 12 winding caps and
  complements, and 240 tilted rings across three flattenings. All
  answers, including retries, met the accuracy target. The largest
  relative error in this sweep for the proposed variant was 4.50e−16.
  The table counts cases accepted without general recomputation, out
  of 24 per cell. Aspect ratios describe the input longitude/latitude
  chart. The step is the upper limit for the leading component of
  the large side.

| Method | 0.002° square | 0.002° at 100:1 | 2° at 10,000:1 | 2° at 1,000,000:1 |
|---|---:|---:|---:|---:|
| Initial nine-point chord | 14 | 0 | 1 | 0 |
| Chord with a slope correction | 24 | 0 | 4 | 0 |
| Chord rescaled to known longitude | 24 | 0 | 21 | 0 |
| Initial moments | 0 | 0 | 0 | 0 |
| Rescaled moments | 11 | 0 | 21 | 0 |
| Rescaled moments with stable half chord and tighter tails | 24 | 15 | 24 | 2 |

For implementation, first land the per-edge sum with tests for mixing,
winding, holes, reversal, rotation and cancellation. Then review the
moment, rescaling and rounding bounds independently and add the regional
method. Test both sides of each eligibility boundary, tiny longitude
changes and the low-precision retry policy. Possible later improvements
include sharing coefficients per spheroid and reusing endpoint frames.

## Reproduction

Run from the repository root with Rust, Cargo, maturin and python-flint.
The measurements used a Core i7-8550U, CPU 1, rustc 1.92.0, CPython
3.12.3, python-flint 0.8.0, release builds and no target-specific flags.
Use an available CPU on another machine. Each timed comparison rotates
the worker order. Entries are medians of pass medians with five timed
batches per pass unless overridden. Input construction, Boolean difference
to create regions, process startup and output formatting are outside
the timer. Results are from one machine and can vary with clock speed.

[build.py](build.py) extracts a pinned Git archive and applies the
snippets to that scratch tree only. Run the builds sequentially in a
fresh temporary directory. The final tree contains the stable variant.
The separate audit workers add diagnostic output excluded from timing.
The geodetic worker deliberately omits error checks and is only for
timing and raw centre comparisons.

```sh
d=experiments/regional
work=$(mktemp -d)
python "$d/build.py" "$work" guard short regional refined moments scaled geodetic trace
python "$d/build.py" "$work" audit audit_fixed audit_refined audit_moments audit_scaled audit_geodetic audit_projected audit_stable
python "$d/build.py" --wheel "$work" base uniform projected stable
(cd "$work/archive" && CARGO_TARGET_DIR="$work/target" cargo test --release -p skarn --locked --lib --tests)
PYTHONPATH="$work/stable/python" python -m unittest discover -s python/tests -q
python "$d/check.py" "$work"
python "$d/coverage.py" "$work"
python "$d/moments.py" "$work/audit_moments/inspect"
python "$d/moments.py" "$work/audit_stable/inspect"
python "$d/series.py" 250
python "$d/check_rust.py" "$work/audit_geodetic/inspect"
python "$d/check_extra.py" "$work/audit_geodetic/inspect"
```

The following runs correspond to timings.csv, comparison.csv, python.csv,
api.csv and retries.csv, in that order. The `regional` worker uses
adaptive quadrature. The `uniform`, `refined` and `projected` workers
use the nine-point rule with the initial, slope and longitude corrections,
respectively. The `moments`, `scaled` and `stable` workers correspond to
the three moment rows of the coverage table.

```sh
python "$d/measure.py" "$work" base guard short regional --cpu 1 --passes 4 --select '^(?!span_)'
python "$d/measure.py" "$work" base regional uniform refined projected moments scaled stable geodetic --cpu 1 --passes 9 --select '^(regional|skew)(_oblate|_prolate)?$'
python "$d/measure.py" "$work" base uniform --cpu 1 --python --passes 6 --ms 4 --select '^(metres|regional|skew|skew_oblate|skew_prolate|n64|dense64|mixed|mixed_long|thin|dateline|hole|antipodal|polar)$'
python "$d/measure.py" "$work" base projected stable --cpu 1 --python --passes 9 --ms 4 --select '^(?!narrow$|smooth64$|dense256$)'
python "$d/measure.py" "$work" base stable --cpu 1 --python --passes 4 --samples 3 --ms 4 --select '^(narrow|smooth64|dense256)$'
```
