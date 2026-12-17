# Two integrals along the auxiliary chord

The spherical and chord methods use the same trial longitude and the same
bound for rescaling its area. The integration rules differ. This note uses
radians and unit equatorial radius. All bounds are proposals for review.

## Parameterisation

Write c = 1−f, E = 1−c² and β = atan(c tan φ). Write sᵢ = sin βᵢ and
bᵢ = cos βᵢ for the reduced latitude of each endpoint. The target geodetic
longitude difference L includes the low part of the wrapped subtraction.
For an auxiliary longitude difference t define

    m = (s₁+s₂)/2,  n = (s₂−s₁)/2,  h = (β₂−β₁)/2
    B = b₁ b₂,      Y = B sin t,     g = sin²h + B sin²(t/2) = sin²(θ/2).

Here θ is the auxiliary arc length. Interpolate linearly between the two
unit vectors with fraction v = (1+x)/2, −1 ≤ x ≤ 1. Normalise the chord
to trace the short great circle. Its squared length D, vertical coordinate
Z before normalising, reduced sine z and squared horizontal length P are

    D = 1−g(1−x²),   Z = m+n x,   z = Z/√D,   P = D−Z².

The cross product of the chord and its derivative in v is the endpoint
cross product. Its magnitude is sin θ and vertical component is Y.
Consequently dσ/dv = sin θ/D and dω/dv = Y/P, where σ and ω are
auxiliary arc and longitude. As in [Skarn's area derivation](../../docs/math.md#authalic-line-integral),
w(z) = √(c²+E z²), dλ = w dω and H(z) = ∫₀ᶻ w(u) du.

Use ⟨·⟩ for the uniform mean in x. Since 1−w = E P/[D(1+w)],

    A(g) = ⟨1/[D(1+w)]⟩,   C(g) = ⟨w/P⟩,   J(g) = ⟨w H/P⟩
    F(t) = t−L−E Y A(g) = Y C(g)−L
    trial area = −Y J(g).

Solve F(t*) = 0 locally. The proposal from Skarn's longitude_guess may
include a scalar Newton update. The following test uses only its residual.
Neither method needs the endpoint headings.

## Neighbourhood of the proposal

Screen |φᵢ| ≤ 60°, both degree differences ≤ 4°, |f| ≤ 0.02 and
|t| ≤ 0.075. On |t| ≤ 0.08 use |dβ/dφ| < 1.021, |sᵢ| < .871 and
|Δφ| < .070. These give

    |h| < .03575,   g ≤ [(1.021·.070)² + .08²]/4 < .003
    D > .997,   P > .237,   |z| < .874,   .979 < w < 1.021.

Writing Q = w H gives |Q| ≤ 1.043 |z| and |Q′| < 1.09. Differentiation
at fixed endpoints, with U = 1−x², gives

    A_g = ⟨U/[D²(1+w)] · (1−E z²/[2w(1+w)])⟩
    J_g = ⟨U · (Q/P² + z Q′/[2D P])⟩.

Thus |A| < .52, |A_g| < .54, |J_g| < 32 and
|F′−1| ≤ .041(.52 + .08²·.54/2) < .022. Require an upper bound
r ≥ |F(t)| with r ≤ 1e−6. The slope brackets a unique root within
r/.978 of t. The arc has length at most 1.021·2 asin √.003 < .12,
inside Skarn's [2.9 bound](../../docs/math.md#validating-and-excluding-short-edges) for the shortest path.
The positive horizontal length excludes a pole. The longitude lift is
unambiguous on this short arc.

### Rescale the trial area to the known longitude

The trial longitude is L+F. Multiply the trial area by L/(L+F).
The result is −L R(g) with R = J/C, a weighted mean of H with positive
weights proportional to w/P. The true result is −L R(g*). Dependence
on the common factor Y disappears. Reverse signs in the division if
L is negative and fall back if the denominator cannot be proved positive.

For the normalised weights μ, differentiation gives

    R_g = E_μ[w z_g] + Cov_μ(H, ∂g log(w/P))
    z_g = U z/(2D)
    ∂g log(w/P) = U [1/P + E z²/(2D w²)].

The first integrand is smaller than .449 in magnitude. The logarithmic
derivative is in [0,4.25]. Since |z−Z| < .00176 and |n| ≤ |h| < .03575,
the range of H is below .077. A bounded variable has variance at most
one quarter of its squared range, by taking the midpoint as centre.
Cauchy–Schwarz bounds the covariance by .077·4.25/4. Thus |R_g| < .532.
With q = |t|+1.1r, |g*−g| ≤ B q r/(2·.978), so widen the rescaled area by

    .28 |L| B q r.

This term is additional to the arithmetic and integration enclosures.
It works for both [moments](moments.md) and quadrature. The experiment
calls the former variants scaled and stable, and the latter projected.
There is no planar projection.

### Two comparison corrections

The original chord experiment used Δ = t*−t, |Δ+F| ≤ .022 r/.978.
It replaced Y by Y−B cos(t) F and widened by .025 r for that error
and the second order sine term. The width for J was 1.5 r, which
covers 32·.04 r/.978.

The refined experiment uses S = 1−E B cos(t) A(g) and Δ₀ = −F/S.
Expanding sin and bounding |A(g*)−A(g)| gives

    |Δ−Δ₀| ≤ .041/.978 · (.26 Δ² + .27 q² |Δ|).

Use Y+B cos(t) Δ₀ with width .65 r² + .015 q² r, including the sine
remainder. The width for J becomes 17 q r.

## Chord integration error

The chord variant integrates A and J in one Gauss–Legendre pass.
At real nodes use Q = z G(z²) and the [recurrence](moments.md) for G
through degree 16. The coefficient ratios for the tail are bounded
by |E/c²| < .042. With the factor c² outside the series the omitted
part is below .042¹⁷/(1−.042) < 5e−24. Nodes and normalised weights
are generated at 224 bits with split binary64 centres and checked
absolute error below 1e−31. Equal endpoint latitudes give n = 0 and
even integrands, so the nine-point rule needs five evaluations.

If a function is analytic and bounded by M on and within the Bernstein
ellipse of parameter ρ, its Chebyshev coefficients of degree k ≥ 1 are
bounded by 2M ρ⁻ᵏ. Apply the Laurent coefficient bound after substituting
x = (u+1/u)/2 on |u| = ρ. Truncate at degree 2N−1. Positive Gauss
weights summing to one and exactness through that degree give a mean
error bounded by twice the polynomial approximation error, hence

    4 M ρ^(−2N)/(1−1/ρ).

For the fixed rule take ρ = 23, |x| ≤ (ρ+1/ρ)/2 < 11.522. At the
proposal, g < .002685 and |D| > .640. To bound P use the horizontal
components of the chord. Set a = (b₁+b₂ exp(it))/2 and
b = (b₂ exp(it)−b₁)/2. Then for complex x,

    P = (a+b x)(conj(a)+conj(b) x)
    |a|² = 1−g−m² > .237
    |b|² = sin²((β₁+β₂)/2) sin²h + B sin²(t/2) ≤ .0375².

The last inequality uses B ≤ cos²((β₁+β₂)/2) and |t| ≤ .075.
Consequently |P| ≥ (√.237−11.522·.0375)² > .0029,
|z| < 1.605 and |w²−1| < .15. The square roots are analytic and
|Q| ≤ 1.605·1.15 < 1.85 by integrating w along the segment to z.
Use M = 640 for J and 1 for A. With N = 9 the errors are below
8.26e−22 and 1.30e−24.

The adaptive comparison instead tries the (ρ,N) pairs in build.py
with ρ ≥ 4 and ρ^(2N) ≥ 2⁸⁰. For R = (ρ+1/ρ)/2 it requires
g(1+R²) < .4 and (|m|+R|n|)² + g(1+R²) < .98 with extra margin
in the code. This implies |D| > .6, |P| > .02 and |z| < 1. Take
M = 80 and 1 respectively. Both implementations use the common
absolute allowances 1e−21 for J and 8e−24 for A.
