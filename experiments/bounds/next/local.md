# Short queries and output rounding

## Reuse the error radius at the API boundary

A [ball](../../../src/numeric/ball.rs) has a two-limb centre and an
absolute error bound. Its `radius()` includes the low limb, so the exact
value is in `[h−r, h+r]` about the leading binary64 value `h`. The
[output experiment](outputs.patch) tests this interval directly before
constructing two double-double endpoints. Any inconclusive test falls
through to the original code. The same length check runs on individual
queries and on each accepted SIMD lane.

* **Length.** Multiply the dimensionless length ball by the radius
  mantissa. Require a positive normal `h` and `r ≤ 15 ε h`, with
  `ε = 2⁻⁵²`. Even allowing one rounding of the right side,
  `r/(h−r) ≤ 15 ε (1+ε)/(1−15 ε (1+ε)) < 16 ε`.
  Apply the remaining power of two only if the result lies strictly
  between the smallest positive normal and half the largest finite
  number. In this range it scales exactly. Preserve the original
  rescaling and subnormal checks elsewhere.
* **Bearing.** After degree conversion and wrapping, accept finite
  `h` if `r < 9.99 × 10⁻¹⁴` degrees. Map 360 to zero as before.
* **Walk.** For `10⁻¹⁸⁰ ≤ |h| ≤ 181` take half the gap from `|h|` to
  its predecessor. The difference is exact and halving stays normal.
  This is the smaller distance to a rounding midpoint, including at
  powers of two. If `r` is strictly below it the entire interval rounds
  to `h` and the angular tolerance also holds. Ties and tiny or zero
  outputs still use the original endpoint test.

For lengths and bearings the leading limb is already the rounded centre.
The original midpoint averages two separately rounded endpoints. This
explains why returning the leading limb can change the last bit even
when both methods prove the target. This change needs a policy decision
if bitwise compatibility with a particular release is desired.

## Replace most compensated rotation terms

The [rotation experiment](rotation.patch) splits the angle as
`k π/128 + d`, with integer `|k| ≤ 300` and a checked upper bound
`L ≥ |d|` at most 0.0125. The table uses `k mod 256`. Its 256 pairs
of sine and cosine balls occupy 12 KiB. [Generation](build.py) checks
each sum of two binary64 values against a 256-bit Arb enclosure. Use
radius `10⁻³²` or zero for exactly representable values. This table is
created only in temporary Rust source. No Python call runs during a query.

Write `h = d.value`, `r = d.radius()`, `q = fl(h²)`. For the offset,
keep the constant and linear terms in ball arithmetic. The
[quadratic variant](quadratic.patch) also keeps `−d²/2` compensated.
Evaluate the remaining Taylor terms through sine degree nine and
cosine degree eight in binary64. Rotate these small corrections using
the leading limbs of the tabulated values and add the following
absolute allowances to each component.

| Compensated through | Nonlinear vector at offset x | Allowance |
| --- | --- | --- |
| Linear | `(sin x − x, cos x − 1)` | `L r + 2 × 10⁻¹⁵ q` |
| Quadratic | `(sin x − x, cos x − 1 + x²/2)` | `0.51 L² r + 6 × 10⁻¹⁶ q abs(h)` |

For the linear case the derivative norm is `2 |sin(x/2)| ≤ |x|`.
Integrating this bound gives `x²/2` for the derivative norm in the
quadratic case. Rotation by the exact table angle preserves the norm.
These bounds account for replacing `d` with `h` in the small terms.

With `u = ε/2`, each monomial in the expanded Horner calculation has
at most 24 rounding factors, counting each reuse of rounded `q`, the
coefficient, the tabulated leading value, the products and the additions.
The sum of absolute monomials in either component is below
`0.503 h²` or `0.168 |h|³`, respectively. Multiply by
`γ₂₄ = 24u/(1−24u)` to bound evaluation error. The sum of both
truncation tails is at most `1.002 |h|¹⁰/10!`. Together these cost
less than `1.4 × 10⁻¹⁵ h²` or `4.6 × 10⁻¹⁶ |h|³`. The stated allowances
have room for rounding `q` in the bound. The existing ball inflation
and absolute floor cover arithmetic on the widths and subnormal terms.

An earlier constant `10⁻²⁵` allowance prevented rounding a
tiny offset from the opposite meridian. The local walk declined, and
the general calculation lost part of that offset. Keeping the tail
proportional to the angle and storing exact axis rotations restored
the [regression case](../../../tests/geodesics.rs). The quadratic
version costs a few extra multiplications but has much better walk
acceptance. A production implementation should measure table access
under cache pressure and on SIMD targets with different gather costs.
