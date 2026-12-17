# Certifying a general inverse with one checked trial

The [general solver](../../../src/geodesic/inverse.rs) switches to
interval Newton when the inexpensive near-side derivative test does
not apply. In the final iteration it can evaluate the whole geodesic
once at a point, once over a window to bound the slope, then again
over the narrowed root interval. The [slope experiment](general.patch)
reuses the first result and recalculates only the tangent components
at the root. It leaves all exact ties, symmetry branches and the
128-bit and 256-bit fallbacks in place.

## Bound the change in longitude slope

Use the existing chart variable `t` measured from the closer meridian.
Let `ε = +1` on the near side and `−1` in the reflected chart. Work
in radians, with lengths in units of the equatorial radius. Hold the
two reduced latitudes fixed. Write `P = sin β₁`, `C = cos β₁`, and

```text
V = (E,N)        unnormalised east and north tangent components
s = |V| = sin θ  for auxiliary span 0 < θ < π
h = V/s          p = C h_E             w = C h_N
z(v) = P cos v + w sin v               z(θ) = sin β₂
D² = 1 + e′² z²  m = (1−f)/(2−f)       k(z) = 1/(1+m(D−1))
H = ∫₀^θ k(z(v)) dv
F = t − target − ε f p H.
```

In both charts, differentiating the explicit `sin t` and `1−cos t`
terms gives `|V′|, |V″| ≤ 1`. The cosine rule gives `θ′ = ε p`.
The unit tangent has derivatives

```text
h′ = (I−h hᵀ) V′/s
h″ = (I−h hᵀ) V″/s − 2(s′/s) h′ − |h′|² h.
```

Thus `|s′| ≤ 1`, `|h′| ≤ 1/s` and `|h″| ≤ 1/s + 3/s²`.
The same bounds apply separately to `p,w`. Throughout the supported
range, `m < 0.505`, `|e′²| < 0.042`, `D ≥ 0.978` and `k ≤ 1.012`.
From `D_z = e′² z/D` and `D_zz = e′²/D³`,

```text
|k_z|  ≤ m k² |D_z| < 0.023
|k_zz| ≤ 2 m² k³ D_z² + m k² |D_zz| < 0.025.
```

Put `A = ∫₀^θ k_z sin v dv`, `B = ∫₀^θ k_zz sin² v dv`. The endpoint
height stays fixed as `t` changes. With `k₂ = k(sin β₂)` this yields

```text
H′ = k₂ θ′ + w′ A
H″ = k₂ θ″ + w″ A + (w′)² B + w′ k_z(sin β₂) s θ′.
```

Since `H ≤ 3.18`, `|A| ≤ 0.046`, `|B| ≤ 0.040`, expand `(pH)″`
and use the bounds above.

```text
|(pH)″| ≤ (3.18 + 0.046)(1/s + 3/s²)
           + 3 × 1.012/s + (0.092 + 0.040)/s² + 0.023
         < 17/s²
|F″|    ≤ 17 |f|/s².
```

## Enclose the root and length

At a point trial `x`, take outward bounds `M ≥ |F(x)|`, `ℓ ≤ F′(x)`
with `ℓ > 0`, and `r ≥ 2M/ℓ`. The patch obtains the radius as the
upper endpoint of the positive interval quotient. Require

```text
[x−r,x+r] ⊂ (0,2)      σ = lower(s(x)) − r > 0
Δ = 17 |f| r / σ²      2Δ < ℓ.
```

The sine is 1-Lipschitz. On this window the slope therefore exceeds
`ℓ/2`. The residual at the centre and the window width bracket a unique
increasing zero. An exact zero needs no displacement. The mean value
theorem puts the root in `x − F(x)/(F′(x) ± Δ)`. Test containment using
outward enclosures. The exact radius argument establishes the bracket
even if computing its endpoints adds rounding width.

At fixed endpoint latitude, first variation gives `dL/dλ_end = p`.
The physical longitude discrepancy is `ε F`. Because `|p′| ≤ 1/σ`,
integrating its variation over this monotone interval gives

```text
|L(root) − (L(x) − ε p F)| ≤ M r/σ.
```

Re-evaluate the tangents over the narrowed root box. Widening each
by the whole `r` in an earlier experiment triggered extra precision
retries on some far-side cases. The slope test proves a local root.
The [existing branch argument](../../../docs/math.md#direct-and-inverse-solves) is still needed to
identify the shortest path. If any condition fails, retain the
original interval Newton calculation.

## Propose a better trial

The [proposal experiment](proposal.patch) adds at most five scalar
Newton updates before the checked calculation, for reflected queries or
targets above 0.12 radians and precision up to double-double. Evaluate
the existing moment recurrence with ordinary floating-point coefficients.
A nonpositive slope, stationary iterate or invalid new trial terminates
the proposal. A relative step threshold of `10⁻¹³` schedules an early
attempt at the certificate. Neither the step threshold nor the quality
of the scalar estimates is used as an accuracy guarantee. Measuring
the two patches separately isolates the benefit of a better trial.

The [diagnostic patch](trace.patch) records actual binary64 enclosures.
The [checker](validate_general.py) uses 380-bit elliptic integrals, a
centred difference of step `2⁻¹²⁵` for the slope and a reference solve
to residual below `10⁻⁴⁰ sin θ`. It checks trial residual, slope,
sine, spin, length, root, corrected length and both endpoint vectors.
This checks the chosen branch numerically. Ambiguities are compared
with the baseline.
