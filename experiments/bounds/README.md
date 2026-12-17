# Analytical error bounds for single geodesics

**Research snapshot against `e146574`.** The most promising inverse method
keeps Skarn's compensated input reduction and trial longitude. It then
evaluates the short arc in binary64 with one error budget for each output.
For walks, keep compensated arithmetic and tighten the integration bound.
The [prototype](filter.rs) runs in a temporary copy. The subsequent
[production solver](../../docs/math.md#short-arcs-for-point-queries) keeps
more compensated arithmetic and uses a tighter Fourier estimate for
quadrature. See the [production results](../../benchmarks/results/bounds/README.md)
for the measured effects. Throughout this snapshot, “current” means `e146574`.

## Measurements

The columns give Rust microseconds per call on one logical CPU of an
Intel Core i7-8550U. A speedup divides current Skarn time by prototype
time. These are the [fixed WGS84 inputs](../../benchmarks/cases.py).
`shared` uses the same proposal for all three inverse queries and the
tighter compensated walk. `quick` uses a cheaper one-shot proposal
for distance or binary64 integration for walks.

| Query | Current | Shared | Speedup | Quick | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| Distance, 16 m | 2.02 | 1.30 | 1.55× | 1.03 | 1.96× |
| Bearing, 16 m | 2.48 | 1.72 | 1.44× | | |
| Inverse, 16 m | 2.33 | 1.73 | 1.35× | | |
| Walk, 16 m | 2.00 | 2.01 | 0.99× | 1.71 | 1.17× |
| Distance, 265 km | 2.91 | 1.46 | 2.00× | 1.05 | 2.76× |
| Bearing, 265 km | 2.91 | 1.78 | 1.63× | | |
| Inverse, 265 km | 3.26 | 2.00 | 1.63× | | |
| Walk, 265 km | 2.62 | 2.51 | 1.04× | 1.90 | 1.38× |

The following speedups include all fallback costs on 2,000 different
queries per row. Each row mixes equal numbers of sphere, WGS84 and
flattenings ±0.02 at radius 6,378,137 m.

| Distance band | Shared distance | Bearing | Inverse | Compensated walk | Quick distance | Quick walk |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 µm–1 m | 1.66× | 1.58× | 1.54× | 1.14× | 1.98× | 1.24× |
| 1 m–10 km | 1.68× | 1.57× | 1.50× | 1.10× | 2.15× | 1.18× |
| 10–500 km | 1.56× | 1.64× | 1.57× | 0.95× | 1.56× | 0.40× |
| 500–740 km | 1.30× | 1.35× | 1.43× | 1.51× | 1.12× | 0.49× |

The last column explains why the two fixed walks alone would lead to
a poor choice. A walk must place the entire coordinate interval inside
one rounding cell. Wider radii sent 969 walks to the general solver,
compared with 253 today. The tighter compensated rule sent 148. It
retained all 7,747 original local successes. Of the 105 additional
successes, 104 were in the longest band. The 10–500 km compensated
walk timings overlap substantially across repetitions.

| Distance band | Quick distance accepted | Shared inverse accepted | Current walk | Compensated walk | Quick walk |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 µm–1 m | 2,000 | 2,000 | 2,000 | 2,000 | 2,000 |
| 1 m–10 km | 2,000 | 2,000 | 2,000 | 2,000 | 1,999 |
| 10–500 km | 1,632 | 1,844 | 1,956 | 1,957 | 1,662 |
| 500–740 km | 898 | 1,365 | 1,791 | 1,895 | 1,370 |

When the inverse filter declines, the prototype tries Skarn's current
local solver and then its general solver. The proposed longitude screen
is narrower than today's. Near-antipodal calls still use the general
solver. Their timings varied in both directions, including an 11% slower
combined inverse in the fixed run. No speedup is established there.
These runs measure scalar Rust calls only. They do not estimate Python
binding overhead or the effect of changing a packed edge kernel.

## Prior art and scope

* [Karney, *Algorithms for geodesics*, §§2–4](https://arxiv.org/pdf/1109.4448)
  gives the auxiliary sphere, Clairaut's constant, the integrals and
  differential quantities. [GeographicLib's short-line implementation](https://geographiclib.sourceforge.io/html/python/_modules/geographiclib/geodesic.html)
  uses a midpoint factor to start the inverse and an empirically motivated
  threshold for very short lines. Here a midpoint estimate can propose
  a solution at any eligible scale. The measured residual controls acceptance.
* The [first variation of arc length, Lang, theorem 1.15](https://people.math.ethz.ch/~lang/RG.pdf#page=14)
  determines how distance changes with a moving endpoint. Below we combine
  it with Skarn's longitude slope bound to control the second-order remainder.
* [Bartels, Fisikopoulos and Weiser](https://link.springer.com/article/10.1007/s10543-023-00975-x)
  describe semi-static error filters for polynomial predicates. The same
  design principle applies here. Derive constants offline and evaluate only
  a few scale and residual tests per call. Geodesics also require bounds
  for root selection, integration and functions of angles.
* [Ziv's rounding test](https://research.ibm.com/publications/fast-evaluation-of-elementary-mathematical-functions-with-correctly-rounded-last-bit)
  explains the stricter demand on walks. A small error in a real value
  can still leave two possible floating-point coordinates.

The following constants and admission tests are specific to this experiment.
They depend on the exact expressions and evaluation order in the prototype.

## Correcting a distance before the longitude solve converges

Use radians and divide distances by equatorial radius `a`. Fix the endpoint
latitudes. Let `λ` be the requested longitude difference, `t = λ + g` a
trial auxiliary longitude and `θ` the corresponding great-circle arc.
Write `s = sin θ`, `B = cos β₁ cos β₂` and `p = B sin(t) / s`. Here `p`
is Clairaut's constant, also `sin α₀`. Let `L(t)` be the trial length
divided by `a`, and `F(t) = g − f p ΔI₃` the longitude mismatch. The
trial therefore ends at longitude difference `λ + F`.

Moving the terminal point along its parallel by one radian has tangent
length `a cos β₂`. Projecting it onto the terminal heading and applying
first variation gives

```text
dL/dλ_end = cos β₂ sin α₂ = p.
```

Thus a computable estimate at the desired longitude is **L − p F**.
To bound its error, differentiate the spherical cosine rule at fixed
reduced latitudes. With primes denoting differentiation by `t`,

```text
θ′ = p,      s′ = p cos θ,      p′ = (B cos t − p² cos θ) / s.
```

On this short branch both terms in the numerator of `p′` are in [0, 1].
The [near-side proof](../../docs/math.md#shortening-the-solves) gives
`dλ_end/dt > 0.8` throughout the root window. Hence the root lies
within `1.25 |F|` of the trial and the sine along that interval is at
least `s − 1.25 |F|`. Integrate the resulting bound on `|dp/dλ_end|`
over the triangular first-order remainder to get

```text
|L(root) − (L − p F)| ≤ F² / [1.6 (s − 1.25 |F|)].
```

This needs a positive denominator and a certified short, unique branch.
The prototype screens the same input poles and latitude differences as
Skarn, reduces the longitude screen to 6.5°, and requires the computed
`|t| ≤ 0.12` and `10⁻²² ≤ s ≤ 0.12`. The input screens imply a positive
spherical dot product even before the sine test. The root window is tiny
compared with `cos θ`. On an exact meridian the root is known. Otherwise
require `2 (|F̂| + u ŝ) < |t̂|` to stay on one side of zero. Reflect westward
paths in the near-side proof. The small correction and this window also
keep the trial on the same side of zero as the requested longitude.

For bearing, the unnormalised vector `(E,N)` has length `s`. Its derivative
by `t` has norm at most `cos β₂ ≤ 1`. The heading can therefore change by
as much as the first-order bound `1.25 |F| / (s − 1.25 |F|)`. It cannot
use the distance allowance. With `u = 2⁻⁵³`, the quick proposal accepts
`|F̂| ≤ 2 × 10⁻⁸ ŝ` for distance only. The shared proposal requires
`|F̂| ≤ u ŝ`. The hats denote computed values. For either proposal the
rounding analysis below allows another `0.5 u s` for the residual.

## A tighter integration remainder

Put `c = 1 − f`, `K = |e′²| < 0.042`, and
`z(v) = sin β₁ cos v + cos β₁ cos α₁ sin v`. Its amplitude is at most one.
With `x = e′² z²`, the two corrections to integrate are

```text
d = D − 1 = x / (1 + √(1 + x))
k = I₃′ − 1 = −c d / (1 + c (1 + d)).
```

On a complex disc of radius **two** about any real node,
`|z|² ≤ cosh²(2) < 14.16`. Consequently `|x| < 0.595`. The principal
square root has real part at least `√(1 − 0.595)`, so
`|d| ≤ 14.16 K / (1 + √0.405) < 9 K`. The denominator in `k` has
real part greater than `c`, giving the same bound for `k`. Cauchy's
derivative estimate contributes a factor `2⁻²ⁿ`. Applying the
[Gaussian quadrature error formula](https://dlmf.nist.gov/3.5#v)
on the unit interval bounds the error of either **mean** by

```text
9 K (θ/2)^(2n) / [(2n+1) binom(2n,n)²].
```

The denominator is the squared-norm factor for monic shifted Legendre
polynomials. Multiply by the arc for the integral. The original
[radius-one bound](../../docs/math.md#short-integrals) uses a uniform
`0.06 θ^(2n)` numerator. At `θ = 0.125` the old five-node allowance
is about 9.31 × 10⁻¹⁷. The new worst-case bound is below 4.93 × 10⁻¹⁹.

| Nodes | Upper arc in radians | Worst mean truncation in units of u |
| ---: | ---: | ---: |
| 1 | 0.00000001 | 0.00710 |
| 2 | 0.00025 | 0.00462 |
| 3 | 0.008 | 0.00499 |
| 4 | 0.047 | 0.00719 |
| 5 | 0.125 | 0.00444 |

The prototype chooses the larger order at internal boundaries. The
[checker](check.py) allows a 16u relative margin on each threshold
and compares the Rust node and weight literals with 256-bit Legendre
roots and weights. The compensated walk uses `9.01` in place of `9`
and rounds conservatively using upper bounds on `K` and `θ`. The
binary64 filter charges a uniform `0.01u` for quadrature truncation.

## Binary64 error budget

Assume IEEE binary64 round-to-nearest with gradual underflow, ordinary
Rust operation order and no reassociation. The following is a hand
analysis of [filter.rs](filter.rs). The compensated input operations,
`atan2` check, final metre scaling and output tests retain their
[existing error analysis](../../docs/math.md#short-arcs-for-point-queries).
No accuracy assumption about a library trigonometric function is needed
for a trial proposal.

### Direction and arc

Use `P = sin β₁`, `C = cos β₁`, `Q = cos β₂`, `M = sin(β₂ − β₁)`.
Keep the original calculation of `M` from the exact geodetic difference.
Test the existing radii around the leading values before discarding the
low limbs. The checks with 1.24u leave room to use 1.25u relative error
for `C,Q,M,t` and 1.25u absolute for `P`. Exact zero differences bypass
the relative check. Require the nonzero leading magnitudes in the
relative checks to be at least 10⁻²⁵. Use the general path for nonzero
`|f| < 10⁻¹²`. The absolute input allowances on `e′²` and `c` are
0.06u and 1.3u.

Compute the small sine and cosine, the unnormalised tangent and the arc
as follows.

```text
E = Q sin t
N = M + P Q sin²(t) / (1 + cos t)
s = √(E² + N²)
H(s) = asin(s) / s
θ = s H(s)                  rate = C N / s
```

1. For the [small rotation](../../src/geodesic/local.rs) at `|t̂| ≤ 0.12`,
   the absolute sums of nonconstant terms inside sinc and cosine are
   below 0.0025 and 0.0073. Charge 20u times each sum for coefficient,
   square and Horner errors. This covers rounding each coefficient once,
   up to five powers of the rounded square and the multiply/add pairs.
   Add the first omitted Taylor terms, one final rounding for cosine
   and two for sine. Including the argument error gives less than 3.35u
   relative for sine and 1.2u absolute for cosine. For sine the relative
   condition number `|t cot t|` is at most one here.
2. Combining those errors gives
   `|δE| ≤ 5.61u |E|`. For the second term of `N`, use
   `Q sin²(t)/(1+cos t) ≤ 0.061 |E|`.
   Its error is below 15.3u times this latter magnitude before multiplying
   by `P`. This covers the two input factors `P,Q` (2.5u), two sine
   errors (6.7u), the denominator (1.61u) and four products or divisions.
   Include `|M| ≤ |N| + 0.061 |E|` and the final addition to obtain
   `|δN| ≤ u (2.26 |N| + 1.05 |E|)`. This absolute bound survives
   cancellation in the north component. The matrix with rows
   `(5.61,0)` and `(1.05,2.26)` has spectral norm below 5.8.
   Thus the vector error is at most `5.8u s`. The two squares, positive
   sum and square root bring the relative sine error below 8u.
3. Evaluate the series of `H` through `s^16`, with coefficients
   `binom(2j,j) / (4^j (2j+1))`. At `s ≤ 0.121`, the tail is below
   0.004u by bounding the first omitted term times `1/(1−s²)`.
   The nonconstant sum is below 0.0025. Allow 28u times that sum plus
   the final rounding. Input sensitivity adds at most
   `8u (1/√(1−s²) − 1)`. Use 1.25u relative for `H` and 10.5u
   relative for `θ` after the multiplication. For `rate`, the absolute
   error is below 15u by the bounds on `N,C,s` and two roundings.

The screens keep the squared norm and the divisors in the normal range.
Very small additive terms can still underflow. An absolute rounding
allowance of 2⁻¹⁰⁷⁵ per such operation, even divided by 10⁻²², is
negligible compared with the margins in these inequalities. A formal
check should explicitly carry this term and products of rounding errors,
for example using `γₙ = n u / (1 − n u)`.

### Means and outputs

For the arc integral write `μ = mean(d)` and `ν = mean(k)`.
The useful property is that absolute error in each correction scales
with `K`. Never compute `√(1+x) − 1` by direct subtraction.

* Each rounded quadrature argument differs by less than 1.6u absolute,
  including the arc, the tabulated node and the product. The derivative
  of `z` has magnitude at most one. The existing 5 × 10⁻¹⁶ component
  error for node rotations adds at most `√2 × 5 × 10⁻¹⁶` to `z`.
  Add 1.25u for `P`, `0.126 × 15u` for the rate and 2.1u for two
  products and a sum using the unit amplitude. This gives 14u absolute
  for `z`. For the walk experiment, `P` and the rate each have radius
  at most 2u and the trial arc is exact, so the same budget suffices.
* Thus `x` has absolute error at most `(30.1 K + 0.061)u`.
  On this range `|d′(x)| < 0.512`. At fixed input, the rounded
  addition inside the root, root, denominator and division contribute
  less than `2u K` because `|d| < 0.51 K` and the root is close to one.
  Use `(18 K + 0.032)u` for `d`. The absolute derivatives of `k`
  with respect to `d,c` are below 0.55 and `0.14 K` respectively.
  Even allowing 6u relative for evaluating its rational expression,
  the same absolute budget covers `k`.
* The weights are positive and sum to one. Five weight errors of at
  most 10⁻¹⁶, one weighted product per term and at most four nontrivial
  additions cost less than `6u K`. With the quadrature remainder, use
  **`(32 K + 0.05)u` absolute for each mean**. The quick walk passes
  that radius back to the compensated solver. The inverse can use
  the uniform bound 1.4u. The sphere uses zero corrections.

Evaluate `F̂ = fl(g − f (C E) H (1+ν))`. The subtracted term has
magnitude below `0.021 s` because `|C E| ≤ s`. Its relative error is
below 16u from `C,E,H,ν`, the addition and four products. The final
subtraction costs at most `u |F̂|/(1−u)` in the normal range. For either
accepted threshold, `|F̂ − F| < 0.5u s`.

The trial length `c θ (1+μ)` costs less than 17u relative, including
the final three operations. The computed `p = C E/s` has absolute error
below 17u. Correcting the length adds less than `0.51u s` from the
residual and spin errors, one final rounding and at most `2.3u s` from
the quadratic remainder. Since the target length exceeds `0.97 s`,
a radius of **25u times the computed corrected length** leaves margin
before Skarn's 32u output test. The existing metre scaler still checks
the final rounding, range and subnormals.

For a heading, the vector error changes its angle by at most
`asin(5.8u)`. The accepted shared residual contributes under 1.9u
radians by the first-order bound. Widen the verified angle by **8.5u
radians** before degree conversion, wrapping and the 10⁻¹³ degree test.
The quick result type exposes no heading operation.

## Accuracy and limitations

[Independent checks](check.py) use 256-bit Arb arithmetic through
[python-flint](https://python-flint.readthedocs.io/en/latest/). They
evaluate length with the incomplete elliptic integral of the second
kind. For longitude they integrate `c D / (1−z²)` using the first and
third kinds. This avoids the prototype's quadrature and polynomial.
The inverse reference iterates until its longitude residual is below
`10⁻³⁵ sin θ`. The walk reference solves for an arc to a normalised
distance residual below 10⁻⁵⁰. Inputs are the exact stored binary64
coordinates, including the rounded destination of a walk.
The seeded cases avoid exactly meridional and equatorial paths where
this elliptic representation is singular. The [Rust integration tests](../../tests/geodesics.rs)
use separate reference formulas for those symmetries.

| Maximum observed error | Current | Shared | Quick | Public target |
| --- | ---: | ---: | ---: | ---: |
| Relative distance | 2.25 × 10⁻¹⁶ | 5.74 × 10⁻¹⁶ | 6.15 × 10⁻¹⁶ | 3.55 × 10⁻¹⁵ |
| Bearing in degrees | 3.10 × 10⁻¹⁴ | 3.80 × 10⁻¹⁴ | | 10⁻¹³ |

Current and shared maxima are over the same 7,209 accepted inverses.
The quick distance maximum is over 6,530 acceptances. The shared filter
changed 4,011 returned distances and 1,203 bearings relative to current
Skarn. Its accuracy met the targets on this sample with less margin.
All accepted walk coordinates in both experimental variants matched the
rounded references. The largest absolute coordinate error was
1.43 × 10⁻¹⁴ degrees or less.

The one-shot proposal uses a midpoint value for `D` and the first
nonconstant terms of `sinc(t) H(s)` in the longitude equation. Before
the `−p F` correction, the high-precision trial lengths missed the public
target in **2,201 of 6,530** accepted cases. Their worst relative error was
1.95 × 10⁻⁸. After correction every returned distance passed. The largest
observed residual evaluation error was `0.089u s` or less, against the
proposed `0.5u s` allowance.

The quick and shared distances differed on 1,334 of those 6,530 cases.
Using the quick trial only for `distance` failed the existing
[query agreement test](../../tests/geodesics.rs) at about 487 m by
one binary64 step. The shared version passed the full Rust core suite
with all features and no changes to test assertions.

**Recommendation.** Try the tighter compensated walk rule first, including
a separate benchmark for the time spent falling back. For inverse queries,
audit the shared filter and try restoring compensation just for the norm,
arc and final product to recover some of the lost rounding accuracy.
Retain the one-shot proposal for experiments until there is a consistent
way to return the pair of outputs. Keep the current scalar and packed edge
solvers together. A change only to point queries could make the length of
a single edge differ from the distance between its endpoints.

Before integrating any of these methods, independently check the
floating-point inequalities against the exact operation sequence.
[Melquiond and Pion](https://guillaume.melquiond.fr/doc/05-imacs17_2-article.pdf)
give an example of certifying a filter with Gappa. In particular, test
threshold neighbours, underflow, near-zero north or east components,
poles, wraparound and extreme radii. The sample below covers ordinary
radii and latitudes and cannot substitute for that work.

## Reproduce

Use a checkout containing `e146574`, the project's Rust toolchain,
Python 3.10+ and python-flint 0.8.0 for the independent checks.
From the repository root with logical CPU 1 available on Linux, run

```sh
python experiments/bounds/run.py --out target/bounds --cpu 1
python experiments/bounds/check.py target/bounds
```

Omit `--cpu 1` for unpinned execution, or use `--check-only` to skip
timing. [run.py](run.py) builds temporary copies from a Git archive,
runs the shared version's tests and writes the seeded inputs and trial
diagnostics to `trials.csv`. The large intermediate CSV is regenerated
by the command. No research dependencies enter the Rust or Python build.

* [Fixed cases](results/timings.csv) use Skarn's Rust benchmark worker,
  five timed batches with a 6 ms calibration target per repetition.
  Reported times are the medians of six repetition medians. The runner
  rotates which version goes first.
* [Mixed queries](results/sweep.csv) time six passes over each band
  in [sweep.rs](sweep.rs). Each entry gives total nanoseconds and call
  count. Reported times use the median per-call cost. Bands 0–3 are the
  four rows above. The seed is 20261214. Each band has 500 queries per
  shape. Starts are uniform in longitude and in latitude from −80° to
  80°, with uniform headings. The first two distance bands are uniform
  in log distance, the last two in metres. Construction and input parsing
  are excluded from both timings.
* [Check results](results/checks.json) include all acceptance counts,
  extrema and quadrature checks. Suffixes 0 and 1 mean quick and shared
  inverse trials respectively. For walks, `fast` denotes the wider
  binary64 bound and `tight` the compensated version. See also the
  [build metadata](results/run.json).
