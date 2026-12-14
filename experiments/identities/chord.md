# A direct longitude proposal from the auxiliary chord

Skarn proposes the short inverse longitude on the auxiliary chord and
recovers the second latitude frame by angle addition. The existing longitude
residual, branch window, first-variation length correction, angular bounds
and final precision checks still decide acceptance. The trial itself needs
no accuracy or convergence assumption.

Let λ be the requested longitude difference, t the trial auxiliary
longitude and θ the corresponding auxiliary great-circle arc. For
reduced latitudes β₁, β₂ put

```text
pᵢ = sin βᵢ                      qᵢ = cos βᵢ
m = (p₁+p₂)/2                    n = (p₂−p₁)/2
B = q₁ q₂                        c = 1−f                 E = f(2−f)
g₀ = n² + ((q₂−q₁)/2)²           g = g₀ + B sin²(t/2) = sin²(θ/2).
```

At fraction v of the straight chord between the auxiliary unit vectors,
let w = 2v−1, U = 1−w² and H = 1−gU. The interpolated vector has squared
length H and height m+nw. Normalizing it traces the great-circle arc.
The norm of the cross product of the interpolant and its derivative is
sin θ, so dσ/dv = sin θ/H. The height squared on the arc is
x = (m+nw)²/H. With h(x) = 1/(1+√(c²+E x)), one has f I₃′ = E h(x).
The factor sin θ cancels the denominator of Clairaut’s constant
B sin t / sin θ. Hence the exact longitude correction is

```text
t − λ = E B sin t A(g)            A(g) = ∫₀¹ h(x)/H dv.
```

There is no need to compute θ, either endpoint bearing or a node
rotation when proposing t.

## A direct short series

Write d = √(c²+E m²), h₀ = h(m²), j = h′(m²)/h₀ = −E/[2d(1+d)]
and k = h″(m²)/h₀ = j²(1+3d)/d. Treat n as first order and g as
second order. Expanding x and H⁻¹, using mean(w²) = 1/3 and
mean(U) = 2/3, and dropping odd terms gives

```text
A(g)/h₀ = 1 + [2g(1+j m²) + n²(j+2k m²)]/3 + O((g+n²)²).
```

Use t₀ = λ/(1−E B h₀) in this expansion. The proposal also retains
the pure geometric term 8g²/15 from mean(U²), and the fourth-degree
terms in sin²(t₀/2) and sinc(t₀). It is a partial fourth-order
approximation. In particular, the omitted terms involving flattening
still start at fourth order. With a = E B sinc(t₀) A(g), propose
the correction directly as λ a/(1−a). Skarn uses this alone
when |t| < 0.0016 and g₀ < 6.4 × 10⁻⁷.

## A single refinement

Outside that window, use the same series to initialize one Newton
step. For D = √(c²+E x), differentiation under the integral gives

```text
A′(g) = ∫₀¹ h(x) U/H² [1 − E x/(2D(1+D))] dv
F(t)  = t − λ − E B sin t A(g)
F′(t) = 1 − E B [cos t A(g) + B sin²(t) A′(g)/2].
```

The two integrals share every node. Approximate them with three,
four or five Gauss points and subtract F/F′ from the proposed
correction. This quadrature is only for the proposal. Never apply
the production arc-parameter quadrature tail to this chord integral.

## Reuse one latitude rotation

The existing inverse already needs sin Δφ for the meridional term
and obtains 1−cos Δφ in the same calculation. The ordinary angle
addition identities therefore recover the second geodetic latitude
frame with four products and four sums. The existing 7° latitude
screen gives |Δφ| < .13 radians for the small rotation routine. Keep
both recovered components compensated when computing the second
normalization and reduced cosine. Only the proposal needs the second
reduced sine, which is an ordinary quotient of leading values.
