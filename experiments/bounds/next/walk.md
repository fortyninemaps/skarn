# Normalized short walk

The [walk experiment](walk.patch) applies to `02fa29f`. The bounds below are a hand
derivation for the exact evaluation order in the patch. They assume
round-to-nearest binary64, gradual underflow, the current checked ball
operations and the existing quadrature table and rotation bounds.
The [production implementation](../../../docs/math.md#normalised-walks)
tightens the amplitude bound below. It received an independent code
review and [numerical checks](../../../benchmarks/results/walks/README.md#accuracy).
The derivation has no formal verification.
The isolated walk experiment keeps the original angle recovery. Every
variant requires each coordinate interval to round to a single value.

## Remove the initial slope

Let `c = 1−f`, `N² = cos²φ + c² sin²φ`, `z = sinβ` and
`r = cosβ cosα` for the starting geodetic latitude, reduced latitude
and heading. The existing latitude calculation already supplies `N`.
With `H(v) = z cos v + r sin v` and `D(v) = √(1+e′² H(v)²)`,
the identity `N D(0) = 1` follows from `z = c sinφ/N`. It holds for
both signs of flattening. Put

```text
E = e′² N²                  q = c/(N+c)
A = r² − z²                 B = 2zr
F(v) = H(v)² − z² = sin v (A sin v + B cos v)
d(v) = N D(v) − 1 = E F(v) / (1 + √(1 + E F(v)))
J₀ = I₃′(0) = (1+c)(1−q)
k(v) = I₃′(v)/J₀ − 1 = −q d(v)/(1+q d(v)).
```

The terms to integrate vanish at the start even near a pole. For a trial
arc `t`, with bars denoting means on `[0,t]`, the normalized residual
and drift integral are

```text
R = (t − N distance/(a c)) + t d̄
I₃(t) = J₀ t (1 + k̄).
```

The goal and the difference against the trial arc keep their low limbs.
A midpoint estimate on the shortest arcs or two Gauss nodes otherwise
propose the trial. Accuracy of the proposal is immaterial. The sphere
uses the distance divided by its radius for both integrals directly.

## Mean error

Write `u = 2⁻⁵³`. Hats denote leading values, and `δz,δr,δE,δq`
denote existing ball radii about them. The checks require
`δz+δr ≤ 4u`, `δE ≤ u`, `δq ≤ 2u`, and `K = upper(E) ≤ .043`.
The real `|E|` is below .042 and `q < .51` for all supported shapes.
Use the following conservative factors, with `B̂` the rounded product.

```text
P = |B̂| + t + 10⁻¹²
M = (|r̂| + t) δz + (|ẑ| + t) δr
bound = t [K (8u P + .6 M) + .4 P δE] + 1.03 tail
```

Here `tail` is the existing Fourier bound evaluated at `t` and
`upper(e′²)`. The normalized corrections are affine transformations
of the old ones with multipliers `N` and `1/J₀`, each below 1.03.
The trial is an exact binary64 value in `[0,.125)`, so use that
value for order selection.

For the arithmetic part, the estimates below average absolute node
errors using the exact positive Gauss weights. For exact unit nodes
`sᵢ` these satisfy `Σwᵢ=1`, `Σwᵢsᵢ=1/2`, and symmetry gives
`Σsᵢ=n/2`. Write `v = t sᵢ`. All rounded arguments are at most `t`.

1. Since `z²+r²≤1`, one has `A²+B²≤1`, `|F(v)|≤v P` and
   `|F′(v)|≤|B|+2t≤2P`. The tabulated node allowance and multiplication
   give `|v̂−v| ≤ (.91+sᵢ)u t`, costing at most `2.82u P t` on
   average. At fixed `v̂`, the linear input error of `F` is bounded by
   `2v̂ M` up to products of small errors. Indeed, its partial derivatives
   are `2 sin v̂ (r cos v̂−z sin v̂)` and `2 sin v̂ H(v̂)`.
   The quadratic term has magnitude at most `v̂ (δz²+δr²)`.
   The floor in `P` gives `(4u)² < .002u P`. Allow
   `t (1.01 M + .003u P)` for this input change on average.

2. At fixed leading inputs, evaluating `A` and `B` costs respectively
   at most `2.01u` absolute and `1.01u` relative, with the separate
   underflow allowance below. In `A sin v̂ + B cos v̂` this costs at most
   `2.02u P`. For `v̂≤.125`, the small rotation has errors at most
   `2.06u v̂` and `1.17u` in sine and cosine. These follow from 20u
   times the nonconstant sinc and cosine sums, bounded by .00261 and
   .00783, plus two final roundings for sine, one for cosine, and the
   omitted Taylor terms. The inner rotation error costs at most
   `2.07u P`, and the inner products and addition cost `2.01u P`.
   The outer sine, multiplication and multiplication by `Ê` bring
   the total to less than `10.2u K P v̂`. The coefficient error costs
   at most `1.01 δE P v̂` separately. Including item 1 bounds the
   average error of `E F` by
   `t [K (8.01u P + 1.02 M) + .51 P δE]`.

3. Throughout this range the derivative of the square-root correction
   in its argument is below .512. Evaluating its stable quotient at a
   fixed argument adds less than `1.5u K P v̂`. The rounded addition
   under the root and the root itself cost at most 1.51u relative, the
   denominator absorbs less than .51 of this before rounding, and the
   final division costs one more rounding. The correction magnitude
   is bounded by `.51 K P v̂`. Thus the average error of `d` is below
   `t [K (4.9u P + .53 M) + .27 P δE]`. The same bound covers `k`.
   Its partial derivatives in `d,q` are below .52 and `.52 K P v̂`,
   and even six roundings cost less than `6u × .27 K P v̂`.

4. At most five weight errors below `.91u` absolute, one weighted
   product per term and four nontrivial additions cost less than
   `.51 K P t (.91 × 2.5 + 5 × .5)u` with a small rounding margin,
   bounded by `2.5u K P t`. Adding this to item 3 leaves margin in the
   stated bound. For `k` the same allowance suffices.

These estimates use conservative rounding margins, for example
`γₙ = n u/(1−n u)` for products of factors close to one. The existing
`Ball::widen` inflates the final widths by 64u and includes an absolute
`10⁻²⁰⁰` allowance. This covers underflow of additive terms, including
subnormal flattenings, since all divisions inside the kernel are by
quantities near one or two. A formal proof would explicitly carry
these terms and outward rounding for each displayed inequality.

## Final Newton step and drift

At the endpoint there is no node or weight error. Use `P < 1.126`,
`δz+δr≤4u`, and the norm of the gradient of `F` in the inputs, at most
`2t`. Combining the `10.2u` bound of item 2 with the input contribution
of at most `8.01u t` bounds the argument error by `t (20u K + 1.14 δE)`.
The same rational evaluation bounds give
`t (24u K + δE)` for each of `d(t),k(t)`. This is less than .26u
apart from underflow. With `1+d(t)>.997`, the binary64 proposal
`h = R̂/(1+d̂(t))` therefore has error covered by
`1.02 δR + 6u upper(R)` including the rounded sum and quotient.

Globally `|F′|≤1`, `|F|≤1`, `1+d>.97`, `|d′|<.023`,
`|k′|<.013` and `|1+k|<1.03`. The exact root lies within
`|R|/.97` of the trial. Taylor's theorem bounds the error after one
exact Newton step by `.023 R²/(2 × .97³) < .015 R²`. Multiplying
that bound by 1.03 and adding `.013 R²/(2 × .97²)` costs less than
`.025 R²` for the normalized drift. The patch widens both results
before multiplying the drift by `J₀` and using the existing coordinate
calculation.

## A separate opportunity for longer walks

The [general direct solver](../../../src/geodesic/line.rs) still
re-evaluates all the moments after a Newton update. After reducing full
turns, let `v` be the auxiliary arc, `D = I₁′(v)`,
`k = I₃′(v) = 1/(1+m(D−1))` and `m = c/(1+c)`. This section uses
the original unnormalised integrands. At the trial, let
`R = I₁(v) − target` and `h = −R/D`.

Taylor-expand the *inverse* function `A = I₁⁻¹` and its composition
`B = I₃ ∘ A` at `I₁(v)`. The signed corrections to the arc and drift
integral, with primes denoting arc derivatives on the right, are

```text
Δv  = h − (D′/D) h²/2          ± 0.009 |R|³
ΔI₃ = k h + (k′−k D′/D) h²/2  ± 0.014 |R|³.
```

For all arcs, `D² = 1 + k₂ sin² σ` with `|k₂| < 0.042` and `σ`
the absolute auxiliary phase. The existing trial supplies its sine,
cosine and `D`. Differentiate to get `D′ = k₂ sin σ cos σ / D`,
`D″ = (k₂ cos(2σ) − D′²)/D` and `k′ = −m k² D′`. Thus
`D ≥ 0.978`, `|D′| ≤ 0.022`, `|D″| ≤ 0.044`, `k ≤ 1.012`,
`|k′| ≤ 0.0114` and `|k″| ≤ 0.0231`. A further application of
`d/dI₁ = (1/D) d/dv` gives

```text
A‴ = 3 D′²/D⁵ − D″/D⁴
B‴ = k″/D³ − 3 k′ D′/D⁴ − k D″/D⁴ + 3 k D′²/D⁵.
```

Inserting the bounds and dividing by six gives the two allowances.
They hold for either sign of the reduced distance. At `|R| ≤ 2⁻¹⁶`
the larger remainder is below `5 × 10⁻¹⁷` radians, and at
`|R| ≤ 2⁻³²` below `1.8 × 10⁻³¹`. The input and rounding widths still
need to be propagated. Preserve the original turn count, accumulated
drift uncertainty and final angle and coordinate checks.

A [320-bit integration check](advance.py) specifies a true signed arc
change and integrates both speeds to obtain the corresponding length
residual and drift change independently. All [480 cases](results/advance.json)
satisfied the bounds. This has no timed Rust prototype yet. Measure the
number of saved moment evaluations and precision retries, especially
on multi-turn walks where the period uncertainty may already dominate.
