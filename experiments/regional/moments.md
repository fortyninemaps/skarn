# Spherical term and polynomial moments

This draft is for the regional-area experiment on base 9c33831. The
experimental build substitutes `moments.rs` for `regional.rs`. It
defines the same `regional_edge` and needs no Gauss table. The caller
still selects the tiny-edge series and handles winding, total area,
precision escalation and the full solver on any failed check.

The model supports |f| ≤ 0.02. The experiment screens |φ| ≤ 60°,
|Δφ| and |Δλ| ≤ 4° and skips meridians. It uses Skarn's existing scalar
proposal for the auxiliary longitude. This proposal can itself use one
low-order Newton step. The area method needs neither bearings nor the
full iterative inverse.

## Identities

Use unit equatorial radius. Write c = 1 − f, E = 1 − c² and p = E / c².
On the auxiliary great circle, z = sin β and w = c√(1 + p z²) is the
speed per unit auxiliary arc. Define H(z) = ∫₀ᶻ w(s) ds and

    G(z²) = w(z) H(z) / z,    h = H(1) = G(1)
    K(x)  = (h − G(x)) / (1 − x)
    D(x)  = (1 − c√(1 + p x)) / (1 − x) = E / (1 + c√(1 + p x)).

The longitude differential is w dω with dω = sin α₀ dσ / (1 − z²).
The unshifted edge area −∫H dλ splits into −h ∫z dω and
sin α₀ ∫z K(z²) dσ. In the first term ∫z dω is the spherical
azimuth difference. Its half-angle tangent is
sin((β₁+β₂)/2) tan(t/2) / cos((β₂−β₁)/2) for auxiliary longitude
difference t. This follows directly from the spherical triangle at
the pole and selects the small branch.

Let P,Q be the endpoint sines of β, C,L the cosines. Define

    m = (P + Q)/2,   n = (Q − P)/2,   g₀ = n² + (C − L)²/4
    B = g₀ + C L (1 − cos t)/2 = sin²(θ/2),   l = 1 − B
    y = C L sin t / l = sin α₀ sin θ / l
    Wⱼ = (l / sin θ) ∫₀ᶿ z(σ)ʲ dσ.

Writing dⱼ and kⱼ for the power coefficients of D and K gives

    J = Σ dⱼ W₂ⱼ,    R = Σ kⱼ W₂ⱼ₊₁
    F(t) = t − Δλ − y J
    area(t) = −2h atan[m tan(t/2)/(1−g₀)] + y R.

The true endpoint longitude is reached at F(t) = 0. The second
line uses 1−g₀ = cos²((β₂−β₁)/2).

### Stable shared recurrence

The midpoint z and its derivative are m/√l and n/√B, respectively,
so A = z² + z'² = m²/l + n²/B is constant. Integrate
(zʲ⁻¹ z')' = (j−1) A zʲ⁻² − j zʲ. The two endpoint derivatives are
(Q − P cos θ)/sin θ and (Q cos θ − P)/sin θ. Combining their
contribution analytically gives

    W₀ = √(l/B) asin √B,   W₁ = m
    j Wⱼ = (j−1) A Wⱼ₋₂ + Sⱼ − (n²/B) Tⱼ₋₁
    Sⱼ = (Pʲ + Qʲ)/2,   Tⱼ = (Qʲ − Pʲ)/(Q − P)
    S₁ = m,   T₁ = 1
    Sⱼ = m Sⱼ₋₁ + n² Tⱼ₋₁,   Tⱼ = Sⱼ₋₁ + m Tⱼ₋₁.

This form avoids subtracting endpoint derivatives on tiny segments
and handles equal latitudes directly. B must pass the positive
denominator check. Even moments drive the longitude correction,
odd ones drive the regular area.

### Coefficients and tails

Write w = Σ wᵢ z²ⁱ and G = Σ gᵢ xⁱ. From the binomial expansion and
2x(1+px) G' + G = c²(1+px)²,

    w₀ = c, wᵢ = wᵢ₋₁ p (3−2i)/(2i)
    g₀ = c², g₁ = 2E/3, g₂ = −Ep/15
    gᵢ = −gᵢ₋₁ p (2i−2)/(2i+1), i ≥ 3.

Here gᵢ indexes G and is separate from the endpoint g₀ above. Compute
dⱼ = Σ wᵢ and kⱼ = Σ gᵢ over i > j by descending sums.
At degree N the implementation also uses h ≈ c² + k₀. Since
|wᵢ|, |gᵢ| ≤ 1.05 qⁱ for q = |p| < 0.042 and |Wⱼ| ≤ 1, the tail
of each weighted sum is at most Σ 1.05 i qⁱ over i > N,
below 2(N+1) qᴺ⁺¹. N = 10 for q ≤ 0.007 and N = 16 otherwise
give < 1.34e−22. Use 1e−21 for h, J and R separately. The power
series for W₀ / l has a₀ = 1 and aⱼ = aⱼ₋₁ 2j/(2j+1).
At B ≤ 0.004 the error after degree 10 is below 4.3e−27.
For |x| ≤ 0.04 the atan error through x¹⁵ is ≤ |x|¹⁷/17 < 1.1e−25.
The prototype widens by 1e−23 and 1e−22 respectively.

### Residual and branch bounds for the first version

With |t| ≤ 0.075, B ≤ 0.004, throughout |δt| ≤ 2e−6 one has
|t+δt| < 0.076, B < 0.005, |B'| ≤ 0.038, |y| < 0.077 and
|y'| ≤ 1.01. The chord fraction u in [0,1] gives Z = P + u(Q−P),
U = 4u(1−u), and

    Wⱼ = ∫₀¹ (1−B) Zʲ / (1−U B)^(1+j/2) du.

Here Z is the vertical component of a vector of norm √(1−UB),
giving |Wⱼ| ≤ 1. Differentiating under the integral gives
|∂Wⱼ/∂B| ≤ max(1, j/2)/(1−B). Indeed, the numerator multiplier
−1 + (1+j/2) U(1−B)/(1−UB) is in [−1,j/2].

Use |d₀| ≤ .02, |k₀| ≤ 2·.0404/3 + 1.05 q²/(1−q) < .029,
and |dⱼ|,|kⱼ| ≤ 1.05 qʲ⁺¹/(1−q) for j ≥ 1. The geometric
sums with those derivative weights give |J|, |∂J/∂B| < .023,
|R|, |∂R/∂B| < .033. Hence |1−F'| < .024 and |(yR)'| < .034.
For r ≥ |F(t)|, r ≤ 1e−6 the signs at t ± 2r bracket the root
(including r = 0). The root t* satisfies |t*−t| ≤ 1.025r and
|t*−(t−F)| < .025r for r > 0. Its arc is below 0.142 rad,
length below 0.15 in units of a, well inside Skarn's injectivity
bound 2.9. There is no pole or chart seam on this auxiliary arc.

Evaluate tan((t−F)/2) to first order as (sin t−F)/(1+cos t).
The omitted term is below .02r² for r > 0 since the second
derivative is below .04. The spherical area derivative is below
1.04 in magnitude using h ≤ 1.02 and |m|/(1−g₀) ≤ 1/.995.
Combining this correction and the change in yR at the true root
costs at most (1.04·.025 + .034·1.025)r + .05r² < .07r for
r > 0. This is the final widening. The prototype uses existing
Ball arithmetic for all calculations except the proposal, whose
quality is checked by the residual. These are draft bounds.

## Rescaling and shorter edges

The `scaled` and `stable` variants evaluate the two terms at the same
trial t, using x = m sin t/[(1−g₀)(1+cos t)]. They rescale the sum by
the ratio of target longitude to trial longitude and enclose the
remaining change in the [weighted mean](chord.md#rescale-the-trial-area-to-the-known-longitude).
This replaces the first-order atan correction and .07r padding.
Both use the atan polynomial times x, adding 3e−24 to the polynomial
radius before multiplying. The omitted part after dividing by x
is bounded by .04¹⁶/17 < 3e−24, so small longitudes stay cheap.

The `stable` version makes two more changes.

* Compute 1−cos t as sin²t/(1+cos t). Near zero the cosine routine has
  a fixed absolute allowance. The ratio n²/B amplifies that allowance
  when B is small. The alternative preserves the scale of t².
* After removing qⁱ, the absolute coefficient bounds for both wᵢ and
  gᵢ decrease with i. Substitution in the recurrence at i = 11
  gives bounds .00817 and .00612, so use .01 for all i ≥ 11.
  The tail for h, J and R is bounded separately by
  .02(N+1) qᴺ⁺¹. This is at most 4.36e−25 for N = 10 with q < .007
  and 1.34e−24 for N = 16 with q < .042. Use 2e−24. The W₀/l
  tail uses .004¹¹/(1−.004) < 5e−27.

## Reproduction and scope

From the checkout root with python-flint, run
`python -B experiments/regional/moments.py [path/to/inspect] > moments.csv`.
The optional inspector must use this moment implementation. The
script uses 384-bit Arb with binary64 inputs. It checks independent
16- and 22-point integrations of the actual longitude and area
against each other to < 1e−37 m² per edge, a numerical convergence
check. The unprefixed errors isolate truncation, with the truncated
longitude equation solved near machine precision at 384 bits.
The Rust columns sum compensated edge centres before rounding the
final area, and also give the absolute edge error sum and radius sum.

The exact spherical term avoids increasing the spatial Taylor order
just to follow an ordinary spherical arc. Only flattening sets the
moment count. The price is a longitude proposal, reduced latitudes,
a short-arc branch check and 18 or 30 moment steps. Tiny geodetic
endpoint series avoid most of these costs where their remainder
fits. The common coefficients depend only on f and could be shared
per query.
