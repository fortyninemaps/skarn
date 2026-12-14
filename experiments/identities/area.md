# A direct area rule in geodetic coordinates

Work in radians and units of the equatorial radius. Let φ be geodetic
latitude, u = sin φ, c = 1 − f, e² = f(2−f), W = 1 − e² u². Write
M = c²/W^(3/2) and P = cos φ/√W for the meridional radius of curvature
and the radius of the parallel. The area primitive as a function of
geodetic sine is H(u) = ∫₀ᵘ c²/(1 − e² v²)² dv. This is the same
primitive that Skarn normally evaluates as a function of reduced sine.
In particular dH/dφ = MP and dP/dφ = −u M.

Restrict every vertex to |φ| ≤ 60° and each ring to a chart spanning
at most 0.0004° in latitude and unrolled longitude. Check the width
using the westernmost and easternmost vertices, so cycling a ring or
reversing it gives the same screen. Every ring has zero longitude
winding and each edge satisfies
r = hypot(L, X) < 10⁻⁵, with L = Δλ and X = Δφ in radians. The margin
covers the discarded low parts in screening. Use the exact differences in
the calculation. Subtract H at each ring's minimum latitude throughout
that ring. This leaves its integral unchanged since Σ L = 0. Sum all rings
before selecting a side. Meridian edges have zero contribution.

For L ≠ 0 use t ∈ [0,1] with λ = λ₁ + t L on the shortest geodesic.
A nonmeridional edge in this chart is a graph over longitude. Set
U = M φ′, V = P L, a = u/P and b = cos φ/M. The metric is
M² dφ² + P² dλ². For arclength s the cyclic coordinate λ gives
P² dλ/ds constant. Thus ds/dt is proportional to P². In this parameter
the geodesic equation gives

    U′ = −a(V² + 2U²)       V′ = −a U V        u′ = b U
    H′ = P U               H″ = −u (V² + 3U²) = −K.

For example, the meridional equation in arclength is
d(M dφ/ds)/ds = P_φ P (dλ/ds)². Changing variables adds
2(P′/P) U to U′. Two integrations by parts now give

    mean H = (H₁ + H₂)/2 + ∫₀¹ t(1−t) K(t) dt / 2.

For m = (u₁+u₂)/2, the rule uses

    edge = −L [(H₁+H₂)/2 + m(P(m)² L² + 3M(m)² X²)/12 ± 4r⁴].

This eliminates the inverse solve, both headings and the odd-moment
recurrence. The area contribution approaches the shifted trapezoid
without subtracting two O(1) primitives.

## Remainder

Over the supported flattening range, |e²| < 0.041, 0.96 < M < 1.05
and P ≤ 1. Linear interpolation of the coordinates bounds the length
of the geodesic by 1.05r. Its latitude therefore stays within 1.1r
of either vertex, so P > 0.47. Since |dP/ds| ≤ 1, the maximum P
on the edge divided by its minimum is at most 1 + 1.05r/0.47.
Consequently the speed √(U²+V²), proportional to P², is at most 1.06r.

Use |a| < 2, |b| ≤ 1.05, |d log M/dφ| < 0.065, |M_φφ| < 0.2,
|M_u| < 0.14, |(P²)_u| < 2.3. These follow by differentiating M and P
above with W ≥ 0.959. In particular |a′| ≤ (1.05/0.47 + 1/0.47²)1.06r
< 7.3r and |b′| ≤ (1+0.065)1.06r/0.96² < 1.3r. The preceding system,
using |UV| ≤ (U²+V²)/2, then gives

    |U′| < 4.5r²            |V′| < 1.13r²          |u′| < 1.12r
    |U″| < 61r³             |V″| < 17r³            |u″| < 6.2r².

For A = V² + 3U², product differentiation yields |A| < 3.38r²,
|A′| < 31.1r³, |A″| < 549r⁴ and |K″| < 650r⁴. Symmetry of the
weight makes the linear term of K vanish, so the error from replacing
K by K(1/2) in the integral is at most 650r⁴/480.

At t = 1/2, the midpoint value satisfies |uₘ − m| ≤ 6.2r²/8.
Write an asterisk for evaluation at the midpoint.

    |U* − M(m) X| ≤ (61/24 + 0.2/24 + 0.14/8) r³ < 2.59r³.

The first term compares the midpoint value of U with ∫₀¹ U dt.
The latter integral equals ∫φ₁^φ₂ M dφ even for a latitude turn.
The second term is the midpoint error on that integral. The last
uses |sin((φ₁+φ₂)/2) − m| ≤ X²/8. Therefore

    |K* − m(P(m)² L² + 3M(m)² X²)|
       ≤ [0.775·3.38 + 2.3·0.775 + 3·2.11·2.59] r⁴ < 21r⁴.

The total error in the mean is below (650/480 + 21/12) r⁴ < 4r⁴.

For the centred primitive, compute du with
sin(Δφ) [cos φ₀ − sin φ₀ sin(Δφ)/(1 + cos(Δφ))]. For g(u) = c²/W²,

    g⁽⁴⁾(u) = c² [72(e²)²/W⁴ + 1152(e²)³ u²/W⁵ + 1920(e²)⁴ u⁴/W⁶].

Its magnitude is below 0.27. Simpson's rule for the mean density
therefore costs at most 0.27 |du|⁴ / 2880 < |du|⁴ / 1000. Multiply by
du and propagate the complete interval through the directed sum.
This rule makes no relative error claim for nearly cancelling regions.
