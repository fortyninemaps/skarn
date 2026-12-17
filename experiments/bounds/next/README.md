# Where analytical error bounds could help next

**Research snapshot against `02fa29f`.** The following experiments run
in temporary copies. The subsequent [production walk](../../../docs/math.md#normalised-walks)
uses a tighter amplitude bound. See the [production results](../../../benchmarks/results/walks/README.md)
for the effect on both APIs.
Timings cover release Rust calls on one Intel Core i7-8550U, including
the cost of fallbacks. Python binding overhead is excluded.

## What to try first

1. **[Normalize the walk integrals](walk.md).** Divide each integrand
   by its value at the start of the walk. The terms evaluated in
   binary64 now vanish at the start, so their errors shrink with
   distance. This gives the best isolated gain on normal-scale walks.
2. **[Check output error directly and reduce rotations](local.md).**
   A ball often already proves the requested accuracy. Returning its
   leading limb avoids constructing two double-double endpoints.
   A small table lets us bound the nonlinear part of each rotation
   analytically. Keep the quadratic term compensated for walks. Try
   the cheaper linear version for inverses, with identical arithmetic
   in scalar and packed queries.
3. **[Bound longitude curvature for general inverses](inverse.md).**
   One verified trial can certify both the root and the length. A
   cheap scalar proposal makes that trial decisive more often. This
   gave the largest gain near antipodes.
4. **Test two further derivations.** A [cubic remainder for longer walks](walk.md#a-separate-opportunity-for-longer-walks)
   could save another moment evaluation. A [half-angle series for the
   area correction](area.md) factors out the sum of endpoint heights
   and has a geometric tail. Neither has an end-to-end timing yet.

## Timings

The combined build uses the output checks, **quadratic** rotations,
normalized walks, the slope bound and scalar proposals. The fixed
times below are medians in microseconds. Speedup is the baseline time
divided by the experimental time.

| Fixed case | Baseline | Combined | Speedup |
| --- | ---: | ---: | ---: |
| `distance/metres` | 1.44 | 1.27 | 1.13× |
| `bearing/metres` | 1.66 | 1.51 | 1.10× |
| `inverse/metres` | 1.77 | 1.37 | 1.29× |
| `walk/metres` | 2.03 | 1.25 | 1.62× |
| `length/metres` | 1.94 | 1.54 | 1.26× |
| `perimeter/metres` | 7.72 | 6.90 | 1.12× |
| `distance/regional` | 1.50 | 1.30 | 1.16× |
| `bearing/regional` | 1.74 | 1.46 | 1.19× |
| `inverse/regional` | 1.82 | 1.42 | 1.28× |
| `walk/regional` | 2.56 | 1.32 | 1.94× |
| `length/regional` | 2.05 | 1.71 | 1.20× |
| `perimeter/regional` | 8.74 | 8.45 | 1.03× |
| `distance/antipodal` | 19.75 | 6.06 | 3.26× |
| `bearing/antipodal` | 20.60 | 6.92 | 2.97× |
| `inverse/antipodal` | 20.38 | 6.98 | 2.92× |
| `inverse/prolate` | 24.46 | 8.27 | 2.96× |
| `inverse/oblate` | 20.46 | 7.61 | 2.69× |
| `length/n64` | 45.65 | 37.49 | 1.22× |

On the near-antipodal inverse, the slope bound alone took 15.08 µs
(1.35×). Adding the scalar proposal reduced this to 6.78 µs (3.01×).
The changes to the local solver in the combined build do not run on
that input. Small differences between those builds reflect timing
variation and code layout.

The [seeded sweep](results/sweep.csv) measures 2,000 distinct calls
per band and includes sphere, WGS84 and both flattening limits.
The first four columns show speedups for the combined build. The last
two isolate the normalization of the walk integrals and the risk of
using a looser rotation bound for walks.

| Band | Distance | Bearing | Inverse | Walk | Walk normalization alone | Walk with linear rotations and output checks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 µm–1 m | 1.29× | 1.27× | 1.37× | 1.65× | 1.23× | 1.12× |
| 1 m–10 km | 1.19× | 1.21× | 1.26× | 1.74× | 1.32× | 1.08× |
| 10–500 km | 1.16× | 1.18× | 1.22× | 2.58× | 2.05× | 0.91× |
| 500–740 km | 1.21× | 1.15× | 1.23× | 2.72× | 2.41× | 0.81× |

The linear rotation with output checks sped up isolated inverse calls
by 1.35–1.57× across these bands. The output checks alone gave
1.09–1.17×. Wider rotation errors sent 230 additional walks to the
general solver, enough to make the longest two walk bands slower.
This is why the fixed metre and regional walks alone would give the
wrong recommendation.

## Numerical checks

The [short-query checks](results/checks.json) use 256-bit Arb elliptic
integrals on the stored coordinates. All 8,000 inverses passed locally
and the individual calls agreed with the combined result. The table
gives the largest observed errors. Every walk accepted locally matched
the rounded reference coordinates.

| Build | Relative distance | Bearing in degrees | Walk in degrees | Local walks |
| --- | ---: | ---: | ---: | ---: |
| Baseline | 2.10 × 10⁻¹⁶ | 4.88 × 10⁻¹⁴ | 2.31 × 10⁻¹⁴ | 7,853 |
| Output checks | 1.11 × 10⁻¹⁶ | 2.87 × 10⁻¹⁴ | 2.31 × 10⁻¹⁴ | 7,853 |
| Linear rotations and outputs | 1.11 × 10⁻¹⁶ | 2.87 × 10⁻¹⁴ | 2.90 × 10⁻¹⁴ | 7,623 |
| Quadratic rotations and outputs | 1.11 × 10⁻¹⁶ | 2.87 × 10⁻¹⁴ | 2.31 × 10⁻¹⁴ | 7,854 |
| Normalized walk alone | 2.10 × 10⁻¹⁶ | 4.88 × 10⁻¹⁴ | 1.91 × 10⁻¹⁴ | 7,973 |
| Combined | 1.11 × 10⁻¹⁶ | 2.87 × 10⁻¹⁴ | 1.91 × 10⁻¹⁴ | 7,972 |

The combined build gained 121 local walks and lost two. Compared with
baseline it changed 1,487 distances, 561 bearings and 13 destinations.
All observed results met the existing targets of 16 binary64 epsilons
relative for distance and 10⁻¹³ degrees for angles. Preserving accuracy
can still change rounded outputs.

A [separate test](results/far.json) covers 6,000 longer inverses with
random far-side pairs, near antipodes and cases around the cut. For
each general-solver variant, 5,913 successful binary64 enclosures
passed the 380-bit checks. The other 87 cases had the same ambiguity
classification as the baseline. See [what the trace checks](inverse.md#propose-a-better-trial)
for the distinction between numerical verification and branch selection.

All eight Rust builds passed the 187 fixed result checks, including
five expected errors. The combined build also passed the 117 release
Rust checks. These experiments still need an independent audit of the
exact operation order, especially the input-dependent rounding budgets,
and more targeted tests of subnormal outputs and near-pole cases.

## Reproduce

Use a checkout containing both `02fa29f` and `e146574`, Python 3.10+,
python-flint 0.8.0, the project's Rust toolchain and GNU patch.
Run from the repository root. The first command regenerates the
[seeded corpus](../README.md#reproduce). Choose an available CPU on
Linux or omit `--cpu`.

```sh
python experiments/bounds/run.py --check-only --out target/bounds
python experiments/bounds/next/study.py target/bounds/trials.csv --cpu 1 --out target/next
python experiments/bounds/next/area.py
python experiments/bounds/next/advance.py
```

The [build script](build.py) applies the listed patches to archived
source. The [study](study.py) checks all variants, rotates timing order
and instruments the general solver only after timing. Each entry in
[fixed timings](results/timings.csv) is the median per-call time from
five batches with a 5 ms calibration target. The sweep records total
elapsed time per group divided by call count. Both use the median of
eight passes per build. See the [run metadata](results/run.json),
[area checks](results/area.json) and [long-walk checks](results/advance.json).
