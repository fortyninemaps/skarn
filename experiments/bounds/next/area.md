# A short-edge expansion for the area correction

This is a truncation result. It still needs a bound on floating-point
evaluation and a cost comparison. The opportunity is to calculate the
small nonspherical correction with a few terms in the arc length and
to preserve its sign when endpoints nearly reflect across the equator.

The [area formula](../../../docs/math.md#bounded-edge-integration) contains
the correction `p ∫ z K(z²) dσ` with `p = sin α₀`. Here `K` is the
divided difference of the authalic series `G`. Write `E = |e²|` and
`q = |e′²| < 0.042`. Let `θ ≤ 0.125`, `b = sin(θ/2)`, `B = b²`.
Measuring the auxiliary parameter `v` from the midpoint gives

```text
z(v) = Z cos v + R sin v        Z² + R² ≤ 1
Z = (z₁+z₂)/(2 cos(θ/2))       W = B R² = (z₂−z₁)²/4.
```

Pair the values at `±v` and put `sin v = b x`. Only even powers of
`sin v` survive. The factor `cos v` cancels against the differential.
For the odd moments in the current implementation the result is

```text
Pⱼ = P₀ ∫₀¹ Sⱼ(B x²) dx
P₀ = 2 b Z = (z₁+z₂) tan(θ/2)
Sⱼ(y) = Σᵢ binom(2j+1, 2i) Z^(2j−2i) R^(2i) (1−y)^(j−i) y^i
```

The sum runs from zero to `j`. Never divide by `Z` or `B`. Use `W`
for the product of `B` and `R²` and `B = sin²θ / (2(1+cos θ))`.
For an auxiliary longitude difference `t` the prefactor simplifies to

```text
p P₀ = cos β₁ cos β₂ sin t (z₁ + z₂)/(1 + cos θ).
```

This retains the exact zero for symmetric heights. An accurate sum
of the heights is still essential. A companion expression for the
heading change follows directly from the two endpoint tangent vectors.

```text
tan((α₂−α₁)/2) = sin(β₁+β₂) tan(t/2)/(cos β₁+cos β₂).
```

This identity applies for a nonpolar, nonmeridional short arc with
signed `t` and consistently unwrapped headings. It avoids subtracting
two near-equal north components. The general branch rules still apply.

## A geometric bound on omitted powers of B

Let `kⱼ = Σ_{l>j} gₗ` be the coefficient of `xʲ` in `K(x)`. For
`j ≥ 1`, the [coefficient recurrence](../../../src/geodesic/area.rs)
gives `|kⱼ| ≤ E qʲ / (15 (1−q))`. The exceptional constant `k₀`
only affects the term of degree zero in `B`. For a coefficient of
positive degree, bound the absolute values in `Sⱼ` by replacing
`1−y` with `1+y` and both `Z²,R²` with one. Put `a = √(1+y)`,
`d = √y`. Summing these polynomials over all powers of `q` gives

```text
Σⱼ qʲ ((a+d)^(2j+1) + (a−d)^(2j+1)) / (2a)
  = (1−q) / ((1−q)² − 4 q y).
```

For the equality, sum the two geometric series separately and use
`a²−d² = 1`. Each term of degree `ℓ` in `y` integrates to
`B^ℓ/(2ℓ+1)` after substituting `y = B x²`. Therefore, retaining
degrees zero through `m−1`, with `m ≥ 1`, costs at most

```text
ρ = 4 q B/(1−q)²
|error| ≤ |p P₀| E ρᵐ / (15 (1−q)² (2m+1) (1−ρ)).
```

The same bound applies to any finite truncation of `G`. In that case
also carry the original tail of `G` once. For `|z| ≤ 1` it contributes
at most `|p| θ` times the uniform tail of the divided difference.
The first term of the new expansion is just `p P₀ K(Z²)`. Including
the second requires the additional factor

```text
[(3W − B Z²) K′(Z²) + 2 W Z² K″(Z²)] / 3
```

inside the same prefactor. These expressions permit simultaneous
Horner evaluation of the value and derivatives.

For WGS84 the following entries are upper bounds after factoring out
`|p P₀|`. They exclude arithmetic, coefficient truncation, the root
solve and the heading term.

| Auxiliary arc | Retained terms | Bound |
| ---: | ---: | ---: |
| 0.0000026 rad | 2 | 1.94 × 10⁻³¹ |
| 0.042 rad | 3 | 1.14 × 10⁻¹⁹ |
| 0.042 rad | 4 | 1.07 × 10⁻²⁴ |
| 0.125 rad | 5 | 5.67 × 10⁻²⁵ |

The [768-bit check](area.py) compares each truncation against the
endpoint recurrence with the same degree-32 polynomial. It covers
[800 cases](results/area.json) including near-zero and zero midpoints,
both extremal flattenings, nearly spherical shapes and turns at a
latitude vertex. The largest observed error with three terms used
4.17% of the bound or less.

A small per-edge remainder cannot by itself guarantee relative accuracy
after summing nearly cancelling boundaries. In particular, retain the
shared anchor, directed sum, retries and polar handling for issue 002.
The next test should compare total error enclosures and work per ring,
including the cost of computing `K` and its derivatives.
