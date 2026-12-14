# A higher-order geodetic area series

This extends the [integration by parts](../identities/area.md) for short edges.
The independent variable is longitude. The only nonlinear solve is for
two midpoint values of a weakly forced oscillator. The input and output
use geodetic coordinates throughout.

Use radians and set the equatorial radius to one. Write c = 1−f, E = 1−c²,
q = E/c². Restrict |f| ≤ 0.02, endpoint |φ| ≤ 60° and both latitude and
unrolled longitude differences to ≤ 0.05 radians. A meridian contributes
zero. Otherwise λ increases by ℓ per unit t on [−1,1], with ℓ = Δλ/2.
Negative ℓ works without any change of signs in the recurrence.

## A scalar equation and a curvature identity

Let y = tan φ, X = 1+y², D = 1+c²y². On the auxiliary great circle
tan β = c y is sinusoidal in auxiliary longitude ω. Thus y_ωω = −y.
The longitude relation (dλ/dω)² = c² X / D gives the first integral

    R(y) = D/(c²X) = 1 + q/X
    C = ℓ² m² + n²/R(m),       m = y(0),   n = y′(0)
    y′² = R(y)(C − ℓ² y²)
    y″ = −ℓ² y − q(C + ℓ²)y/X².

Primes denote t derivatives. The last equation follows by differentiating
the first integral, with continuous extension over a latitude turning
point. The primitive H of geodetic sine has dH/du = c²/(1−E u²)².
As above, K = −d²H/dt² = sin φ (P²ℓ² + 3M²φ′²), where P² = 1/D,
M² = c⁴X³/D³, φ′ = y′/X. Eliminating y′ yields

    K = y (ℓ² + 3c² C − 2c²ℓ² y²) J,     J = 1/(√X D²)
    mean H = (H₁+H₂)/2 + ∫₋₁¹ (1−t²) K(t) dt / 4
           = (H₁+H₂)/2 + Σ_{j even} Kⱼ / [(j+1)(j+3)]
    edge = −2ℓ mean H.

Subscripts on series denote Taylor coefficients, with factorials included.
The endpoint primitive is evaluated only once per distinct endpoint.
The curvature correction remains small even for nearly meridional edges.
In particular there is no division by Δλ.

## Recurrence

Use ordinary truncated polynomial products. At degree j take Xⱼ from
1+y² and Zⱼ from X². Solve Z h = y for hⱼ, then append

    yⱼ₊₂ = −[ℓ² yⱼ + q(C + ℓ²) hⱼ]/[(j+1)(j+2)].

Set a = (y₁ᵉⁿᵈ + y₂ᵉⁿᵈ)/2 and b = (y₂ᵉⁿᵈ − y₁ᵉⁿᵈ)/2.
Start m = a, n = b. Each pass sets m to a minus the sum of even
coefficients from degree 2, and n to b minus the odd sum from degree 3.
This iteration is a convenient proposal. Only the measured endpoint
residual enters the proof.

After the final pass compute V = c²Z + E X and B = 5c²Z/4 + E X/2.
Logarithmic differentiation gives V J′ = −B′ J, hence

    J₀ = 1/(√X₀ D₀²)
    Jⱼ = −Σ_{i=1}^j [i Bᵢ + (j−i) Vᵢ] Jⱼ₋ᵢ / (j V₀).

A final polynomial multiplication gives K. Equal endpoint latitudes
permit n = 0 and the entire recurrence can use just even degrees.
The experimental Rust code currently computes the odd zeros too.

## Analytic tails

Choose any trial m,n satisfying |m| ≤ 1.75, |n| ≤ 0.11. Denote its
exact solution by Y. For 0 < η ≤ 0.8 and h = √(1+m²) let

    U = |m| + η h
    A = (1−η)² h²
    Dmin = c² (√(1/c² + m²) − η h)²
    Fmax = U [ℓ² + |q| (C + ℓ²)/A²]
    Kmax = U (ℓ² + 3c² C + 2c²ℓ² U²)/(√A Dmin²).

On the complex disk |Y−m| ≤ η h, distances to ±i and ±i/c give
|X| ≥ A and |D| ≥ Dmin. Consequently |Y″| ≤ Fmax and |K| ≤ Kmax
there. Choose ρ > 1 satisfying

    ρ |n| + ρ² Fmax / 2 < η h.

Integrating along every radius rules out a first exit from the disk.
Both Y and Y′ stay bounded away from singularities, so the analytic
solution continues throughout |t| ≤ ρ. Take the positive branch of √X
at t = 0. Cauchy's coefficient estimates now bound the two tails.
For even N, retain K through N and Y through N+2. Then

    T_K = Kmax ρ^(−N−2) / [(N+3)(N+5)(1−ρ⁻²)]
    T_Y = Fmax ρ^(−N−1) / [(N+2)(N+3)(1−ρ⁻¹)].

T_K bounds the omitted weighted mean terms. T_Y bounds the endpoint
tail of Y, from the series of Y″ integrated twice. Put

    δ = |Σeven Yⱼ − a| + |Σodd Yⱼ − b| + T_Y

using the finite coefficients. Both endpoint discrepancies are at most δ.
The total analytic edge error is at most 2|ℓ|(T_K + δ/2).

## Why the endpoint discrepancy costs at most δ/2 in the mean

The true shortest geodesic has length ≤ 1.05 hypot(Δλ, Δφ) < 0.075
by comparison with linear interpolation. Since M > 0.96, every point
is within 0.04 rad latitude of its nearer endpoint along the arc, so
cos φ > 0.46 and P > 0.45. This excludes winding and permits longitude
as parameter by Clairaut's relation. With |dP/ds| ≤ 1 and ds/dt
proportional to P², the speed is at most 0.0375(1+0.075/0.45)² < 0.052.
Thus |y| < 2 and |y′| < 0.052/(0.96·0.46²) < 0.26. First C < 0.074.
Using |q| < 0.042, |y/X²| ≤ 0.325 gives |y″| < 0.0024.
The mean derivative b satisfies |b| ≤ 0.1 by the endpoint latitude
limit. On [−1,1] a derivative differs from its average by at most
the supremum of the second derivative, so |y′| < 0.11 and C < 0.016.
For the trial, C < 0.016 follows immediately. The same force bound
and |m| + |n| ≤ 1.86 ensure |Y| < 2 by continuation on the real interval.

Set d = max(‖y−Y‖∞, ‖y′−Y′‖∞). Since 1/R ≤ 1.05 and |(1/R)′| < 0.05
with respect to y, the energy difference is at most 0.25 d. The derivative
of y/X² has magnitude at most 1. Thus

    ‖y″−Y″‖∞ ≤ [0.025² + 0.042(0.016+0.025²+0.325·0.25)] d < 0.005 d.

Linear interpolation and the derivative estimate above give
d ≤ δ + 0.005 d, hence d < 1.006 δ for positive δ. From the formula
for K, |∂K/∂C| < 3.13 and |∂K/∂y| < 0.25 on these ranges. Indeed,
|d(yJ)/dy| ≤ 1+2c and the bracket multiplying yJ has magnitude < 0.057.
The integral weight has mass 1/3, so the mean changes by at most
(3.13·0.25 + 0.25)·1.006 δ/3 < δ/2 for positive δ.

## A tighter residual bound for binary64 proposals

The preceding estimate suffices for the high-precision sweep. A trial m
rounded to binary64 can have an endpoint residual around 1e−16 even after
the iteration converges. The following sharper alternative matters because
the physical scale factor can exceed 10¹² m². Split the actual endpoint
residual into the absolute error in its mean, δ₀, and the absolute error
in its half difference, δ₁. Write D₀ = ‖y−Y‖∞, D₁ = ‖y′−Y′‖∞
and G = ‖y″−Y″‖∞. The same first integral and force bounds give

    |ΔC| ≤ 0.0032 D₀ + 0.231 D₁
    G ≤ 0.00137 D₀ + 0.00316 D₁
    D₀ ≤ δ₀ + δ₁ + G/2,       D₁ ≤ δ₁ + G
    G ≤ 0.0014 δ₀ + 0.0046 δ₁.

Here |∂C/∂m| ≤ 4ℓ² + 0.05 n², |∂C/∂n| ≤ 2.1 |n|. The force
derivative in y is bounded by ℓ² + 0.042(C+ℓ²) and that in C by
0.042·0.325. Also |y J| ≤ 0.325/c < 0.332 and |d(yJ)/dy| ≤ 1.
For the latter, the derivative is the difference of two nonnegative terms
bounded respectively by 1 and 4r/(1+r)³ with r = c² y². Hence
|∂K/∂C| < 1.04, |∂K/∂y| < 0.057+0.006·0.332 < 0.059. The weighted
mean changes by at most

    (0.059 D₀ + 1.04 |ΔC|)/3 ≤ 0.021 δ₀ + 0.102 δ₁.

Use these two weights on the finite even and odd residuals, adding
0.102 T_Y because T_Y bounds the sum of the absolute omitted coefficients.
This improvement is optional and the reported sweep retains δ/2.

## Checks and cost

All figures use binary64 inputs and a = 6,378,137 m. Errors are in m².
The first three numerical columns compare the arbitrary-precision series
with auxiliary-arc integration and the analytical bound. The last two
compare raw Rust centres before conversion of the final ring to binary64.

| Ring | f | N | Signed | Σ absolute | Bound | Rust signed | Rust Σ absolute |
|---|---|---:|---:|---:|---:|---:|---:|
| Box | WGS84 | 6 | −3.01e−10 | 6.36e−9 | 3.33e−5 | 2.65e−8 | 4.71e−8 |
| Box | −0.02 | 6 | −3.08e−10 | 5.70e−9 | 5.15e−5 | 4.45e−8 | 4.45e−8 |
| Box | +0.02 | 6 | −2.95e−10 | 6.88e−9 | 5.26e−5 | 3.69e−8 | 3.69e−8 |
| Skew | WGS84 | 8 | 6.69e−10 | 1.24e−9 | 4.97e−6 | 8.97e−8 | 8.97e−8 |
| Skew | −0.02 | 8 | 7.49e−10 | 1.41e−9 | 1.65e−5 | 7.02e−9 | 4.21e−8 |
| Skew | +0.02 | 8 | 6.17e−10 | 1.13e−9 | 1.36e−5 | −6.18e−8 | 1.11e−7 |

On 250 further seeded edges up to 2.8° per coordinate, including ±60°,
near meridians and extreme flattenings, degree 14 had maximum observed
absolute error 4.23e−13 m² or less and maximum analytic bound 2.12e−7 m².
These measurements are sample maxima.

The Rust code is a **timing prototype only**. It propagates the endpoint
primitive and longitude in compensated arithmetic, while the midpoint
solve and curvature series run in binary64 without any enclosure.
Its returned radius omits those errors and the analytic truncation.
A production implementation must enclose the trial residual and finite
series evaluation, include the two tails, propagate through the full
signed ring sum, and retry on any failure or insufficient accuracy.
Thin regions and nearly cancelling rings need that last check especially.
The analytic bound does not assume any cancellation.

In the [common Rust timing run](results/comparison.csv) on CPU 1,
median WGS84 calls took 10.35 µs for the box and 15.69 µs for skew,
against 105.14 and 215.34 µs for the base archive. On the same 250
seeded edges the Rust centres reversed exactly in both components.
Their maximum absolute error was 6.49e−7 m² on a degree-14 edge
from 60° to 57.2° latitude on WGS84. This is above the largest
high-precision truncation bound. This demonstrates the need to include
finite arithmetic even on well-conditioned, ordinary-sized edges.

See the [reproduction steps](README.md#reproduction) for the commands.
The independent quadrature orders 22 and 32 are required to agree within
1e−46 normalised units. This is a numerical cross-check.
