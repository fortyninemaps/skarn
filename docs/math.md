# Mathematical foundations of Skarn

A numerical solution of the geodesic equations raises two questions.
Does the path minimise distance between the endpoints? How far can
the reported distance lie from the exact minimum? The first question
requires a geometric argument about all possible paths. The second
requires a bound on numerical error.

This chapter assumes calculus, vector algebra and familiarity with
floating-point arithmetic.

- [How do rounding and truncation affect a decision?](#numerical-bounds)
- [How does a geodesic on a spheroid reduce to integrals on a sphere?](#geodesic-kernel)
- [Why is the inverse root shortest?](#why-the-inverse-root-is-shortest)
- [How accurate is a distance near a tie?](#distance-near-a-tie)
- [When do short polynomials suffice for a walk or inverse?](#polynomial-point-queries)
- [When does one trial suffice on a continental arc?](#continental-point-queries)
- [What bounds the errors on short arcs?](#short-arcs-for-point-queries)
- [When does a Cartesian chord suffice?](#cartesian-chords)
- [How do edge contributions give a directed area?](#directed-area)
- [How can finite arcs, crossings and offsets be certified?](#predicates-and-constructed-geometries)

## Surface model and notation

Rotate an ellipse with equatorial radius $a > 0$ and polar radius $b$
about the polar axis. The flattening $f = 1 - b/a$ lies in
$[-0.02, 0.02]$. Positive flattening gives an oblate spheroid, negative
flattening a prolate spheroid, and zero a sphere. Write

```math
\begin{aligned}
c &= \frac{b}{a} = 1-f \\
e^2 &= 1-c^2 = f(2-f) \\
{e'}^2 &= \frac{e^2}{c^2}.
\end{aligned}
```

Both squared eccentricities are negative on a prolate body.
Unless a factor of $a$ is shown, lengths and areas
are in units of $a$ and $a^2$ respectively. The geodesic formulas use
$s$ for physical distance and $\ell = s/a$ for normalised distance.
Angles in equations are in radians unless marked in degrees.
A subscript 1 or 2 refers to the start
or end of an oriented arc. The symbol $\Delta$ takes the end value minus the
start value, following the arc continuously for periodic quantities.

Longitude $\lambda$ measures rotation eastwards about the axis. Geodetic
latitude $\varphi$ is the elevation of the outward normal above the equatorial
plane. Reduced latitude $\beta$ instead parametrises the meridian ellipse.
In Cartesian coordinates the position divided by $a$ is

```math
p = (\cos\beta \cos\lambda, \cos\beta \sin\lambda, c\sin\beta).
```

The normal is parallel to $(p_x, p_y, p_z/c^2)$. Comparing the vertical and
horizontal components gives $\beta = \operatorname{atan2}(c \sin \varphi, \cos \varphi)$. The azimuth
$\alpha$ is the angle of the forward tangent clockwise from local north. At
a pole the supplied longitude fixes this frame.

### Metric and curvature

Differentiating $p$ gives orthogonal coordinate vectors. Put
$z = \sin \beta$, $w(z) = \sqrt{c^2 + e^2 z^2}$ and $W = 1 - e^2 \sin^2\varphi$. In terms
of physical arc length $s$, the same metric in the two latitudes is

```math
\begin{aligned}
\left(\frac{ds}{a}\right)^2
  &= w(z)^2\,d\beta^2 + \cos^2\beta\,d\lambda^2 \\
  &= M^2\,d\varphi^2 + P^2\,d\lambda^2 \\[4pt]
M &= \frac{c^2}{W^{3/2}}, \qquad N = \frac{1}{\sqrt{W}} \\
P &= N \cos\varphi = \cos\beta.
\end{aligned}
```

Here $M$ and $N$ are the meridional and prime vertical radii of
curvature divided by $a$. The parallel has radius $a P$. For example,
$d\beta/d\varphi = c/W$ and $w = c/\sqrt{W}$ give $M$ directly. Relative to the unit
normal, a change $d\lambda$ at fixed $\varphi$ subtends $\cos \varphi\,d\lambda$, giving $N$.

Both principal radii in these units lie strictly between 0.96 and 1.05.
Indeed, the extrema of $M$ are $c^2$ and $1/c$, and those of $N$ are 1
and $1/c$. In particular the Gaussian curvature $1/(a^2 M N)$ is positive.
These bounds will control endpoint errors, how early two geodesics can
meet again, and the error of the tangent approximation to an arc.

## Numerical bounds

### Decision procedure

The stored binary coordinates and parameters are the exact inputs to
the mathematical problem. An enclosure $[l,h]$ must contain the result
for those inputs. A trial value can suggest where to search. Only a
bound on the whole enclosure, or an exact identity, settles a decision.

For example, a gap is within a tolerance $\tau$ if $h \le \tau$ and exceeds the tolerance
if $l > \tau$. A straddling interval leaves the question open. For a
measurement returned as the binary64 number $v$, put

```math
\begin{aligned}
r &= \max(\lvert v-l\rvert, \lvert h-v\rvert) \\
m &= \min\{\lvert x\rvert : l \le x \le h\}.
\end{aligned}
```

Then $r \le A + R m$ suffices for absolute allowance $A$ and relative
allowance $R$. Round the error upwards and the allowance downwards.
Use $m = 0$ if the interval contains zero. This test includes the final
rounding. A stricter test, needed for some constructed coordinates,
requires both endpoints to round to the same number. Monotonicity of
rounding then determines the rounded value throughout the interval.

Each spheroid stores a positive, finite binary64 linear allowance in
the unit of the equatorial radius. The allowance is an absolute limit
independent of distance. The [reference spheroids](precision.md#default-limits)
specify the allowance in metres.

Each spheroid stores an independent positive, finite area limit.
A relative limit supplies the fraction $R$ and sets $A=0$. An absolute
limit supplies $A$ in square units and sets $R=0$. A per-call override
replaces both parameters. The built-in models use $R=16\varepsilon$,
where $\varepsilon=2^{-52}$ is the spacing above 1 in binary64. No error
allowance resolves an uncertain sign, branch or ordering.
Internal tracks used in geometric constructions retain the relative
length check of $16\varepsilon$ and angular check of $10^{-13}$ degrees.

Skarn uses outward rounding for interval operations. If uncertainty
prevents a decision, Skarn can narrow a root bracket, include more series
terms or recompute from the inputs at higher precision. The general
geodesic calculation uses binary64, two binary64 components, then
fixed-point endpoints on grids with 128 and 256 fractional bits. Fixed
point gives exact addition on the grid but has finite absolute resolution.
In series bounds, $\mathrm{bits}$ denotes the working precision, respectively
53, 100, 128 or 256 at these four levels.
An unresolved comparison after the available retries gives insufficient
precision. See [Shewchuk](https://www.cs.cmu.edu/~quake/robust.html) for
the adaptive approach to predicates.

### Requested accuracy for measurements

Separate the radius into $a = m 2^e$ with $1/2 \le m < 1$. Include $m$
in a length interval and $m^2$ in an area interval. The remaining scale
is $2^k$ with $k = e$ or $k = 2e$ respectively. This avoids forming
a possibly unrepresentable $a^2$. Scale the rounded output back by
$2^{-k}$ before the error test. For an absolute limit, the
[scale calculation](../src/numeric/mod.rs) rounds $\mathrm{limit} \times 2^{-k}$ down,
saturating overflow at the largest finite value. If the result is
subnormal or the smallest normal number, reverse the shift and step
down one float if rounding enlarged the allowance.

The default linear limit follows the same calculation as an explicit
absolute limit, with $k=e$. The limit applies to a distance, the whole
length or perimeter, a walk or an [inverse endpoint](#endpoint-error).

For a walk, compare the exact endpoint with the
rounded one on the surface. Let $\delta\varphi$ and $\delta\lambda$ bound the absolute latitude
error and wrapped longitude error in radians. Travel on a meridian to
the returned latitude $\varphi$ and then along that parallel. The shortest
distance cannot exceed the length of this route. By the
[principal radius bounds](#metric-and-curvature) and
$\cos \varphi \le \min(1, \pi/2 - |\varphi|)$, the distance is at most

```math
1.05\,a\left(\delta\varphi + \delta\lambda
  \min\left(1,\frac{\pi}{2} - \lvert\varphi\rvert\right)\right).
```

The longitude term vanishes at a pole. The bounds on the individual
coordinates must include conversion back to stored degrees.

### Rounding the double-double correction

Assume round-to-nearest binary64 with gradual underflow. In the
arithmetic estimates below, $\mu = \varepsilon/2 = 2^{-53}$ is the unit roundoff.
A double-double number represents the sum of two binary64 values, a
leading part and a correction. TwoSum returns a rounded sum
and the exact residual. For instance, given $h = \operatorname{round}(x+y)$ and
$v = \operatorname{round}(h-x)$, the residual is $(x-(h-v)) + (y-v)$ with each
operation rounded. FastTwoSum uses $y-(h-x)$ when $|x| \ge |y|$.
The bounds here exclude overflow. See
[Ogita, Rump and Oishi, algorithms 3.1 and 3.5](https://doi.org/10.1137/030601818)
and [Rump, algorithm 3.3](https://doi.org/10.1017/S096249291000005X).

In this subsection $a$ and $b$ denote leading parts of operands.
Write the inputs as $a + \alpha$ and $b + \beta$, with $|\alpha| \le \mu |a|$,
$|\beta| \le \mu |b|$. Renormalise with an error-free sum.
For addition, TwoSum gives the exact sum of the leading parts as a head
and a tail. If the low parts cancel, this is the result. Otherwise let
$M = |\mathrm{tail}| + |\alpha| + |\beta|$. Rounding the two additions of the low terms
and adding a signed allowance costs less than $4\mu M$ in total. Use
$8\mu$ times the computed sum of magnitudes to cover this and rounding
in the estimate of $M$. This bound also applies when the heads cancel.

For the other operations let $h$ be the rounded leading result. Each
correction has magnitude below $5\mu |h|$. The following bounds include
the error of computing the correction before outward rounding.

* For multiplication a fused multiply-add gives $ab - h$ exactly.
  The cross products each have magnitude at most $\mu |ab|$. Rounding
  both products, the sum and the addition to the residual costs at most
  $(2 + 2 + 3)(1+\mu)^3 \mu^2 |ab|$. The omitted $\alpha\beta$ costs at most
  another $\mu^2 |ab|$.
* For division the exact correction is
  $(a - hb + \alpha - h\beta)/(b + \beta)$. Each of the three numerator terms
  has magnitude at most $(1+\mu)\mu |a|$. Fuse the residual, round the
  product, two additions and division by $b$. These operations contribute
  at most $(1 + 1 + 2 + 3 + 3)(1+\mu)^6 \mu^2 |a/b|$. Replacing the
  denominator contributes less than $4\mu^2 |a/b|$.
* For square root the numerator $a - h^2 + \alpha$ is bounded by
  $(3 + \mu)\mu a$. Fuse the residual and divide the sum by $2h$.
  The relative change from the exact denominator $\sqrt{a + \alpha} + h$
  is below $2\mu$. This change and the three roundings together cost
  less than $12\mu^2 |h|$.

Use a signed allowance of $24\mu^2 |h|$. The largest bound above is less
than $15\mu^2 |h|$. Rounding the allowance and the final sum costs less
than another $6\mu^2 |h|$. FastTwoSum then normalises without loss.
Below $2^{-900}$ in the product, quotient,
dividend, radicand or addition magnitude, use directed residual operations
instead. Above this cutoff a subnormal rounding error of at most $2^{-1075}$
in an intermediate low term is less than $2^{-174}$ of the corresponding
scale. Exact operations on single-limb inputs can bypass the allowance.

### Arithmetic and angles

A second way to represent uncertainty is a ball $[A-r,A+r]$ about a
double-double centre $A$ with a single nonnegative radius $r$. This
avoids computing the same correction at both endpoints.

TwoSum normalises the centre without loss. In addition,
the sum of the low terms and the tail costs at most
$4\mu (|\mathrm{tail}| + |\alpha| + |\beta|) < 12\mu^2 (|a| + |b|)$ for normal inputs.
The other corrections cost less than $15\mu^2 |h|$. Add $10^{-30}$ times
the respective scale, a factor greater than $64\mu^2$, to the propagated uncertainty.

For centres $A, B$ with radii $r, s$, the propagated radii before
rounding are

```math
\begin{array}{ll}
\text{sum or difference} & r+s \\
\text{product} & |A|s + |B|r + rs \\
\text{quotient} & \dfrac{r + |A/B|s}{B-s} \\[6pt]
\text{square root} & \dfrac{r}{\sqrt{A}}
\end{array}
```

For example, perturbing $A$ and $B$ by $\delta A$ and $\delta B$ changes the quotient by
$(\delta A - (A/B) \delta B)/(B + \delta B)$. Bounding the numerator from above and the
positive denominator from below gives the third row. Rationalising the
difference of square roots gives the fourth.

Require the leading denominator or radicand to exceed twice the corresponding radius
plus $10^{-60}$. This also keeps subtraction in the quotient bound well
conditioned. Use leading limbs in these estimates and inflate the
result by $1 + 32 \varepsilon$, where $\varepsilon = 2\mu$. Each leading limb differs from
the exact centre by at most one unit roundoff relative to that limb. Even in
the quotient the denominator loses at most twice that, and the formula
uses fewer than ten rounded operations on nonnegative terms. Include
an absolute $10^{-200}$ before inflation to cover subnormal rounding, even
after division by $10^{-60}$. Work in dimensionless quantities and pass
finite enclosures to the usual interval rounding and range checks.

For a [binary64 centre](#linear-limits-on-short-point-queries), include
the absolute value of any discarded low limb in the input radius.
Use the same propagation formulas and replace $10^{-30}$ by $2\mu$.
The scale for addition or subtraction is $|A|+|B|$. For multiplication,
division and square root use the absolute value of the rounded result.
In the normal range the rounding error relative to the rounded result
is at most $\mu/(1-\mu) < 2\mu$. The same factor covers rounding the sum
of magnitudes down. The $1+32\varepsilon$ inflation covers the rounded
quotient and square root in the propagation formulas as above. Retain
the same absolute allowance for underflow.

#### Trigonometric series

Write $\operatorname{sinc} x = \sin(x)/x$ with $\operatorname{sinc} 0 = 1$. Reduce rotations by a
multiple of $\pi/2$. Retain the low limb of $\pi$ in a compensated centre
or include its magnitude in the radius of a binary64 centre.
The [shared polynomial](../src/numeric/rotation.rs) uses a bound on the
whole reduced angle. The table gives the number of nonconstant terms
of cosine and sinc, with the number evaluated at centre precision in
parentheses. Select the first applicable row.

| Upper bound on $\lvert x\rvert$ | Short arcs and binary64 intervals | Double-double intervals |
| --- | ---: | ---: |
| $< 0.001$ | 3 (1) | 4 (2) |
| $< 0.13$ | 7 (2) | 8 (5) |
| $< 0.8$ | 11 (4) | 13 (8) |

After $n$ terms the first omitted cosine term $|x|^{2n+2}/(2n+2)!$
bounds both alternating tails. The respective allowances are $10^{-24}$
and $10^{-31}$. The first eleven signed reciprocal factorials for
cosine use exact integer denominators through $22!$. Divide the last
enclosure by $-23\cdot24$ and then $-25\cdot26$ for the final two.
Dividing each cosine coefficient by the next odd integer gives the
corresponding sinc coefficient.

Evaluate the remaining polynomial in $y = x^2$ in binary64. If $A$ is the
magnitude of the leading (lowest order) cosine coefficient, successive
coefficients decrease by at least a factor of ten. The derivative of
either polynomial on $|y| \le 1$ is bounded by
$A \sum j 0.1^j < A$. Allow $A$ times the uncertainty in the leading limb
of $y$, plus $10^{-14} A$ for coefficient rounding and up to seven Horner
steps on terms of total magnitude below $1.12 A$.

For the angle of a vector, use the platform atan2 only as a proposal.
Rotate back, require a positive dot product and divide the cross product
by the dot product. For the resulting tangent $|t| \le 10^{-9}$, add $t$
with error at most $|t|^3$. The result is an angle modulo a full turn.

#### Compensated angle evaluation

For point, length and area measurements, the binary64 and double-double
passes can evaluate a sine and cosine pair or an arctangent with a
compensated centre after [range reduction](../src/numeric/angle.rs).
Geometric constructions and orientation retain interval series
throughout the general solve. A different rounding
within the angular tolerance can move a sampled vertex and change an
intersection. Fixed-point retries always use interval series.

For a reduced interval $X$, take a binary64 midpoint $h$ and, for
double-double endpoints, a second binary64 midpoint $l$ of $X-h$.
Use $l=0$ for binary64 endpoints. Both subtractions in $X-h-l$ round
outwards at working precision. Widen the compensated sum of $h$ and $l$
by an upper bound on $|X-h-l|$. The bound for double-double endpoints
includes one outward binary64 step after conversion. The enclosure
holds for any finite choices of $h$ and $l$ in this range.

For a resulting centre $a+b$ with radius $r$, form the binary64
interval as $a+([b,b]+[-r,r])$ with outward rounding. This avoids
rounding the centre to binary64 before adding the radius. At
double-double precision the sum $a+b$ is exact before widening.

The octant reduction for arctangent requires $|x| < 1/2$ throughout
the input interval. For a finite platform proposal $a$ with $|a| < 1/2$,
both $a$ and $\arctan x$ lie in $(-1/2,1/2)$. Hence their difference
has magnitude less than $1 < \pi/2$. With a positive denominator,

```math
t = \frac{x\cos a-\sin a}{\cos a+x\sin a}
  = \tan(\arctan x-a), \qquad
\arctan x = a+\arctan t.
```

For a bound $R \ge |t|$ with $R \le 10^{-11}$, the alternating series
gives $|\arctan t-t| \le R^3/3$. Widen the computed tangent by $R^3$
before adding $a$. The factor of three covers rounding of the two
products in the normal range. The absolute allowance in the radius
covers underflow. The bound requires no accuracy assumption on the
platform proposal.

An inconclusive check returns to the interval series at the same
precision. A midpoint below $2^{-16}$ in magnitude selects that series
directly. This avoids the extra absolute allowance of $10^{-200}$ from
ball arithmetic. Endpoint underflow can still limit relative accuracy.
The midpoint selects the method only. Series orders and domain checks
use the full enclosure.

#### Small steps and interval series

For small steps use the degree-five polynomials for $1-\operatorname{sinc} x$ and
$1-\cos x$ in $y = x^2$. On $|x| \le 0.13$ each derivative in $y$ has
magnitude below 0.51 and the absolute terms sum to less than $0.501 y$.
Allow $20\mu$ times this sum for coefficient and evaluation rounding and
$y^6 / 12!$ for truncation. The combined allowance is below $2 \times 10^{-15} y$.
Add $0.51$ times the radius about the leading limb of $y$. Form the
sine by multiplying $x$ by one minus the first polynomial at the selected
centre precision. Use the second polynomial directly for the north component,
where subtracting a rounded cosine from one would lose tiny steps.

For the interval series, given a reduced argument with $|x| < 2^{-k}$, choose
cosine and sinc order $n$ with $(2n+2)! 2^{k(2n+2)} \ge 2^{\mathrm{bits}+4}$.
The first omitted cosine term bounds both alternating tails. After
$n$ terms of $\arctan(t)/t$ the tail is at most $2^{-2kn}$ for
$|t| < 2^{-k}$.

For [angles in radians](../src/numeric/angle.rs), estimate the quadrant
$q$ from the binary64 midpoint and enclose $x - q\pi/2$ at the working
precision. On very long walks, the quotient can round to a half-integer
on every retry. If the residual falls outside the series domain and has
a definite sign, try $q + 1$ for a positive residual or $q - 1$ for a
negative one. Recompute from the original $x$. Either choice requires
the entire residual interval to lie strictly inside $(-0.8, 0.8)$.

## Geodesic kernel

A geodesic has zero tangential acceleration when traversed at constant
speed. Geodesics minimise length locally. The **direct problem** follows such
a curve from a point and an initial azimuth for a specified distance.
The **inverse problem** finds the shortest path between two points.
Several initial azimuths can give the same minimum length.

### Angles and paths

On a unit sphere a geodesic is a great circle. A unit start vector $p$
and unit tangent $t$ determine the position $p \cos \theta + t \sin \theta$ after
arc angle $\theta$. For endpoint $q$, the shorter arc has angle
$\operatorname{atan2}(|p \times q|, p \cdot q)$. Coincident endpoints have zero distance.
Antipodal endpoints admit every initial tangent. Otherwise the projection
of $q$ onto the tangent plane at $p$ determines the initial direction.

Near coincidence or antipodes, compute the east and north components
from angular differences. Subtracting rounded position vectors can
erase those components. For a tiny tangent,
[scale both east and north](../src/numeric/interval.rs) by the same power
of two before squaring and undo the scaling after the square root.
Otherwise the squares can underflow even when the angle and distance
are representable.

On a meridian with one polar endpoint, the longitude supplied at the
pole defines the [bearing frame](../src/geodesic/mod.rs). Write the wrapped
longitude difference from start to end as $\Delta\lambda = h + l$ in degrees.
At the pole the forward azimuth is $\Delta\lambda$ for northbound travel and
$180^\circ - \Delta\lambda$ for southbound travel. Evaluate the latter as $(180^\circ - h) - l$
in the working precision so the offset survives when $h = 180^\circ$.
At the other endpoint the azimuth is exactly 0° or 180°, respectively.

### One set of integrals for spheroids

Because the metric is independent of longitude, the momentum conjugate
to $\lambda$ is constant along a geodesic. With $\ell = s/a$ the unit-speed
equations give Clairaut's relation and the meridional velocity,

```math
\begin{aligned}
u &= \cos^2\beta\,\frac{d\lambda}{d\ell} = \cos\beta \sin\alpha = \sin\alpha_0 \\
w\,\frac{d\beta}{d\ell} &= \cos\alpha.
\end{aligned}
```

Here $\alpha_0$ is the azimuth at a northbound equator crossing. On the
auxiliary unit sphere, keep $\beta$ and $\alpha$ but use arc parameter $\sigma$ and
longitude $\omega$ with $d\ell = w\,d\sigma$ and $d\lambda = w d\omega$. Then $d\beta/d\sigma = \cos \alpha$
and $\cos^2\beta d\omega/d\sigma = u$, exactly the great-circle equations. Measuring
$\sigma$ from the crossing gives

```math
\begin{gathered}
z = \sin\beta = \cos\alpha_0 \sin\sigma \\
\frac{dz}{d\sigma} = \cos\beta \cos\alpha = \cos\alpha_0 \cos\sigma \\
k^2 = {e'}^2 \cos^2\alpha_0, \qquad x = k^2 \sin^2\sigma \\
D = \sqrt{1+x} = \frac{w}{c}.
\end{gathered}
```

An equatorial line has $z = 0$ throughout, so the origin of $\sigma$ is
arbitrary. To integrate longitude, use $1-w = e^2(1-z^2)/(1+w)$.
This cancels the denominator in $d\omega/d\sigma$. The resulting integrals,
taken from $\sigma_1$ to $\sigma_2$, are those of
[Karney (2013), equations (7)–(9) and (40)](https://arxiv.org/pdf/1109.4448).

```math
\begin{aligned}
\Delta I_1 &= \int D\,d\sigma \\
\Delta I_3 &= \int \frac{2-f}{1+cD}\,d\sigma \\
\Delta J &= \int \frac{x}{D}\,d\sigma \\[4pt]
s &= b\,\Delta I_1 \\
\Delta\lambda &= \Delta\omega - f u\,\Delta I_3.
\end{aligned}
```

The **reduced length** $m_{12}$ measures how far the endpoint moves
sideways per radian of variation in the initial azimuth at fixed
distance. The **geodesic scales** $M_{12}$ and $M_{21}$ measure how an
initial transverse separation of parallel geodesics changes on
travelling in each direction. Put $\theta = \sigma_2-\sigma_1$ and $\delta D = D_2-D_1$.
[Karney's equations (38)–(39)](https://arxiv.org/pdf/1109.4448#page=4)
give

```math
\begin{aligned}
\frac{m_{12}}{b} &= D_1\sin\theta + \delta D\cos\sigma_1\sin\sigma_2
  - \cos\sigma_1\cos\sigma_2\,\Delta J \\
M_{12} &= \cos\theta + (\delta D\sin\sigma_2 - \cos\sigma_2\,\Delta J)
  \frac{\sin\sigma_1}{D_1} \\
M_{21} &= \cos\theta - (\delta D\sin\sigma_1 - \cos\sigma_1\,\Delta J)
  \frac{\sin\sigma_2}{D_2}.
\end{aligned}
```

On a sphere these reduce to $a \sin \theta$ and $\cos \theta$ respectively.
Integrating $x/D = D - 1/D$ directly avoids subtracting two nearly
equal integrals.

### Power moments and truncation

Expand all three integrands in powers of $x$. Integrate each power
once and combine the results with the three sets of coefficients.

For the moments $M_j = \int x^j\,d\sigma$, integration by parts gives the
following recurrence. Evaluate endpoint differences together for short
arcs to control cancellation.

```math
\begin{aligned}
M_0 &= \Delta\sigma \\
2j M_j &= (2j-1)k^2 M_{j-1} - (k^2)^j \Delta(\sin^{2j-1}\sigma \cos\sigma)
\end{aligned}
```

If $|k^2| \le q < 1$ and the coefficient magnitudes are at most one,
the error after degree $N$ in any integral is at most

```math
|\Delta\sigma| \sum_{j>N} q^j = |\Delta\sigma| \frac{q^{N+1}}{1-q}.
```

Indeed, $|x| \le q$ everywhere on the arc. To verify the coefficient
bound for $D$ and $x/D$, expand the square root and reciprocal square root by
the binomial theorem. For $I_3$ put $y = -x$ and $d = (1-f)/(2-f)$.
The series of $1/(1-d(1-\sqrt{1-y}))$ has nonnegative coefficients
bounded term by term by those at $d = 1$, which gives $1/\sqrt{1-y}$.

For the supported flattenings, $|k^2| < 0.041233$. Use an outward-rounded
upper bound $q \ge |k^2|$ with $q < 1$. The maximum degrees at the four
[working precisions](#decision-procedure) are 12, 21, 25 and 50.
If the full interval for $|k^2|$ is below $1/128$, the
[moment recurrence](../src/geodesic/series.rs) takes $N+1 = \lceil(\mathrm{bits}+4)/7\rceil$.
This gives degrees 8, 14, 18 and 37 respectively and applies throughout
WGS84. Evaluate the tail
using the actual bound on $|k^2|$ even here. A uniform upper bound can
obscure the sign of the cut test on a nearly spherical body.

For $|\Delta\sigma| \le \pi$, the distance truncation error is at most
$b\pi q^{N+1}/(1-q)$. With $a = 6{,}378{,}137\,\mathrm{m}$ and $b \le 1.02a$,
the degree 8 cutoff $q < 1/128$ gives a bound of 2.24 pm. At degree 12,
the global bound $q = 0.041233$ gives 0.022 nm. Account for roundoff
and uncertainty in the arc, parameters and solve separately.

#### Compensated power moments

Write $t=\sigma_2-\sigma_1$, $x_i=k^2\sin^2\sigma_i$ and
$P_{j,i}=(k^2)^j\sin^{2j-1}\sigma_i\cos\sigma_i$. The boundary term
in the recurrence is $\Delta P_j=P_{j,2}-P_{j,1}$. Compute the differences
directly to avoid subtracting nearly equal endpoint values.

```math
\begin{aligned}
\Delta x &= k^2\sin t\sin(\sigma_1+\sigma_2) \\
\Delta P_1 &= k^2\sin t\cos(\sigma_1+\sigma_2) \\
P_{j+1,1} &= x_1 P_{j,1} \\
\Delta P_{j+1} &= x_2\Delta P_j + P_{j,1}\Delta x.
\end{aligned}
```

The last line follows by expanding $x_2 P_{j,2}-x_1 P_{j,1}$.
These identities hold for either sign of $k^2$ and either direction
along the arc. Both forms of the [recurrence](../src/geodesic/series.rs)
share the same interval calculation of the degree and tail.

For point and length measurements and the inverse problem on area edges,
the general solver's binary64 and double-double passes can use
[ball arithmetic](#arithmetic-and-angles). Convert the
complete input intervals and coefficient intervals by the
[same centering rule as for angles](#compensated-angle-evaluation).
Cache the converted coefficients and a ball enclosing $1/(2j)$ at each
index. The integer factors are exactly representable. Each step encloses

```math
M_j = \big((2j-1) k^2 M_{j-1} - \Delta P_j\big)\frac{1}{2j}.
```

Accumulate the three weighted sums independently. Add $t$ last for
$\Delta I_1$ and $\Delta I_3$. Widen each radius by an upper bound on
the magnitude of the interval tail, including outward conversion to
binary64. The general solver projects the resulting balls to intervals
at working precision before any root, cut or accuracy test.
The [continental solver](#continental-point-queries) retains the balls
through the residual correction.

The general solver requires upper bounds below $0.05$ for $|k^2|$, $8$ for $|t|$ and $2$
for the magnitudes of the sine and cosine inputs. In particular,
$|x_i| < 0.2$. If either midpoint magnitude for $k^2$ or $t$ is below
$10^{-75}$, use interval arithmetic directly. This screen keeps the
nominal product scale $|k^2 t|$ away from the absolute $10^{-200}$
rounding allowance. Midpoints select the method only.

A failed range or conversion check selects the interval recurrence at
the same precision. Fixed-point passes, general geometry construction
and the separate half-turn calculation retain interval arithmetic.

### Direct and inverse solves

For a prescribed distance $s$, the [direct solver](../src/geodesic/line.rs)
seeks the auxiliary arc satisfying $\Delta I_1 = s/b$. All three
integrands have period $\pi$. Let $H_1$ and $H_3$ denote the half-turn
values of $\Delta I_1$ and $\Delta I_3$. When the midpoint of $s/b$ exceeds
$2\pi$, divide that midpoint by twice the midpoint of $H_1$ and round
to the nearest integer $n$. Otherwise set $n=0$. Retain $2nH_3$ in the
longitude integral and solve $\Delta I_1(\theta)=T$ for the remaining
arc, where $T=s/b-2nH_1$ can be negative.

Since $0.97 < D < 1.03$, the derivative of the remaining arc satisfies
$0.96 < d\theta/dT = 1/D < 1.04$. Integrating from zero to $T$ gives
$|\theta-T| \le 0.04|T|$ for either sign of the remainder. Start with
the bracket $[T-0.04|T|, T+0.04|T|]$. Take a Newton step within the
bracket or bisect.

The [scaling step](../src/numeric/mod.rs) requires the binary exponent
of distance minus the exponent of the radius to lie between −1021 and 50.
This keeps the scaled mantissa normal and the quadrant count exactly
representable.

For the inverse problem the reduced latitudes are known. Vary the
auxiliary longitude separation until the computed geodetic separation
agrees with the target. Call the difference $F$, with the choice of sign
specified [below](#uniqueness-of-the-interior-root). A numerical estimate
supplies a trial $x$. A sign bracket safeguards Newton steps.

To verify a trial, enclose the derivative over a window $W$ containing
$x$. If $F'(W) > 0$, the interval Newton test is

```math
x - \frac{F(x)}{F'(W)} \subseteq W.
```

For instance, if $F(x) > 0$ and the lower derivative bound is $d > 0$,
the left endpoint of $W$ lies at or to the left of $x - F(x)/d$.
Integrating the slope shows that the residual there is nonpositive.
The other sign is symmetric. A zero exists, strict monotonicity gives
uniqueness within $W$, and the mean value theorem places the zero in the
Newton interval. Evaluate the outputs over that interval.

### Why the inverse root is shortest

Interval Newton certifies a root locally. Global minimality requires
excluding shorter paths outside the window. A minimiser exists because the
spheroid is compact and connected
([Lang, Theorem 1.23](https://people.math.ethz.ch/~lang/RG.pdf#page=18)).
Once the symmetry and cut tests exclude the limiting paths, every
minimiser must solve the same interior equation up to reflection.
That equation has at most one root.

#### Limits on a shortest path

The cut point is the last point along a geodesic up to which the path
minimises distance from the start. The cut locus is the set of such
points over all initial directions. A path can stop minimising when
two distinct shortest routes meet, or when neighbouring geodesics
focus to first order. In the latter case the reduced length vanishes.

Fix nonpolar reduced latitudes $\beta_1, \beta_2$ and let $L = |\Delta\lambda| \le \pi$ be the
wrapped target separation. Reflect westgoing paths eastwards. Along a
nonmeridional geodesic, Clairaut's constant $u = \sin \alpha_0$ is then positive
and both physical and auxiliary longitude increase. Two events limit
how far a minimising path can continue.

* **Opposite meridian.** Reflection in the starting meridian gives a
  second path of equal length to the same point with the opposite east
  component. Joining the reflected path to the original continuation leaves a
  corner that could be shortened.
* **Auxiliary half-turn.** At $\theta = \sigma_2 - \sigma_1 = \pi$ the auxiliary endpoint
  is antipodal, so $\beta_2 = -\beta_1$ and $\omega = \pi$. Reversing the initial north
  component preserves $u$ and $k^2$. The integrands for distance and
  longitude correction are $\pi$-periodic, so the endpoint and length agree.
  If the north component is nonzero the two terminal tangents differ,
  giving the same corner argument. Otherwise $\cos \sigma_1 = 0$ or the line
  is equatorial with $k^2 = 0$. Either way the [reduced length](../src/geodesic/line.rs)
  $m_{12} = b \cos^2\sigma_1 \Delta J$ at the half-turn vanishes. Varying the initial
  heading at fixed distance gives a normal Jacobi field with scalar
  component $m_{12}$ ([Karney, section 3](https://arxiv.org/pdf/1109.4448#page=4)).
  The scalar starts at zero with unit derivative and vanishes at the half-turn.
  A minimiser cannot extend past this conjugate point
  ([Lang, Theorem 3.16](https://people.math.ethz.ch/~lang/RG.pdf#page=45)).

Before the half-turn the auxiliary path is the unique shorter great-circle
arc for some $0 < \omega < \pi$. With $B = \cos \beta_1 \cos \beta_2 > 0$ the arc satisfies

```math
\begin{gathered}
\cos\theta = \sin\beta_1\sin\beta_2 + B \cos\omega, \qquad 0 < \theta < \pi \\
u = \frac{B\sin\omega}{\sin\theta} \\
\lambda(\omega) = \omega-C, \qquad C = f u\,\Delta I_3.
\end{gathered}
```

Any minimiser must have $\lambda \le \pi$. For $0 < L < \pi$ the wrapped difference
determines the direction of travel. At $L = \pi$ a nonmeridional
solution has the same length as the westgoing reflection.

#### Uniqueness of the interior root

The [inverse solver](../src/geodesic/inverse.rs) uses the far side when
the leading part of the absolute longitude difference exceeds 90°.
The target retains the low part. Working with gaps to $\pi$ on the
far side preserves differences too small to survive a subtraction
of rounded angles.

| Side | Variable | Residual $F(t)$ |
| --- | --- | --- |
| Near | $t = \omega$ | $t - L - C = \lambda - L$ |
| Far | $t = \pi - \omega$ | $t - (\pi - L) + C = L - \lambda$ |

Reversing both signs preserves $F'(t) =\,d\lambda/d\omega$. The target in either
coordinate is below 1.58 radians, even allowing for rounding at 90°.
Since $|C| < 0.021 \pi \times 2.021/(1 + 0.979 \times 0.97) < 0.07$, every interior
root lies in the solver's $0 < t < 2$.

Divide [Karney's equation (46)](https://arxiv.org/pdf/1109.4448#page=6)
for $d\lambda/d\alpha_1$ by the spherical counterpart for $d\omega/d\alpha_1$. The common
factor $1/(\cos \alpha_2 \cos \beta_2)$ cancels, with the result extending by
continuity through a due east or west terminal heading. Write $c = 1-f$.

```math
\begin{aligned}
F' &= \frac{m_{12}}{a\sin\theta} \\
   &= c\left[D_1 + \frac{(D_2-D_1)\cos\sigma_1\sin\sigma_2}{\sin\theta}
         - \frac{\cos\sigma_1\cos\sigma_2\,\Delta J}{\sin\theta}\right].
\end{aligned}
```

For $|f| \le 0.02$, $c > 0.979$, $|k^2| < 0.042$ and $D > 0.97$.
Since $\sin^2\sigma_2 - \sin^2\sigma_1 = \sin(\sigma_1 + \sigma_2) \sin \theta$, rationalising $D_2-D_1$
gives $|D_2-D_1|/\sin \theta \le 0.042/(2 \times 0.97)$. Also $|\Delta J| \le 0.042 \theta/0.97$.
For $\theta \le \pi/2$, $\theta/\sin \theta \le \pi/2$, so $F' > 0.8$ for either sign of $f$.

**Oblate spheroids.** For $\pi/2 \le \theta < \pi$, $\Delta J \ge 0$ and

```math
\begin{gathered}
\cos\sigma_1\cos\sigma_2 = \frac{\cos(\sigma_1+\sigma_2)+\cos\theta}{2}
  \le \frac{1+\cos\theta}{2} \le \frac{\sin\theta}{2}. \\
F' \ge 0.979\left(0.97 - \frac{0.042}{2 \times 0.97}
  - \frac{0.042\,\pi}{2 \times 0.97}\right) > 0.861.
\end{gathered}
```

Hence $\lambda$ increases strictly throughout the interior.

**Prolate spheroids.** Put $E = f(2-f) < 0$ and $g = \sin^2(\theta/2)$.

Parametrise the auxiliary arc by normalising the straight chord
$p(v) = (1-v)p_1 + v p_2$, $0 \le v \le 1$, between the endpoint unit vectors.
The squared chord norm is $H = 1-4g v(1-v)$. Since $p \times p' = p_1 \times p_2$,
the angular speed is $d\sigma/dv = \sin \theta/H$. This cancels the factor $1/\sin \theta$
in $u$. Substituting in $C = f u \Delta I_3$ gives the following exact
formula. Here $Z$ denotes the **squared** vertical coordinate.

```math
\begin{gathered}
\lambda = \omega + |E| B \sin\omega\, A(g), \qquad
\frac{dg}{d\omega} = \frac{B\sin\omega}{2} \\
A(g) = \int_0^1 \frac{h(Z)}{H}\,dv, \qquad h(Z) = \frac{1}{1+\sqrt{c^2 + E Z}} \\
U = 4v(1-v), \qquad H = 1-gU \\
Z = \frac{((1-v)\sin\beta_1 + v\sin\beta_2)^2}{H}.
\end{gathered}
```

For every interior arc $H \ge 1-g > 0$. The squared height $Z$ of the
normalised chord lies in $[0,1]$, so $c^2 + E Z \ge 1$. The integrand is
smooth locally in $g$ over the whole chord. Since $h$ and $h'$ are
positive, $A > 0$ and $A' = \int_0^1 U (h + Z h')/H^2 dv > 0$. Thus
$d\lambda/d\omega \ge 1$ for $\omega \le \pi/2$. For $\omega > \pi/2$ put $q = \pi-\omega$. Wherever
$\lambda \le \pi$, $|E| B A \le q/\sin q$ and therefore

```math
\frac{d\lambda}{d\omega} \ge 1 - |E| B A \cos q \ge 1 - q \cot q > 0.
```

The last inequality uses $\tan q > q$. The prolate slope can change
sign beyond $\lambda = \pi$. For either shape every interior zero for $L \le \pi$
has positive slope. A second zero would require the continuous residual
to return to zero from above, which that slope excludes. This justifies
the sign updates in the bracketed solve. Either the [short-arc bound](#shortening-the-solves)
or interval Newton inclusion suffices to certify the unique interior root.

#### Symmetries and cut tests

Use the sign of the original flattening even when the fixed-point
enclosure contains zero. For distinct positions a pole or $L = 0$
requires a meridian. Opposite poles admit every meridian. For exact
antipodes, central inversion followed by reversal gives a second shortest
path. The paths differ because inversion fixes no midpoint.

**Oblate spheroids.** As $\omega \to \pi$, $u \to 0$ and $\lambda \to \pi$ unless
$\beta_2 = -\beta_1$. For opposite latitudes $\cos \theta = -1 + B(1 + \cos \omega)$,
so $u \to u_m = \cos \beta_1$. Write $K(u) = f u \Delta I_3$ for the half-turn
correction. The function increases strictly on $[0,u_m]$ because increasing $u$
decreases $k^2$ and increases $\Delta I_3$. Thus the interior branch ends at
$L = \pi - K(u_m)$. For opposite latitudes and $0 < L < \pi$ the solver
compares the remaining longitude with this maximum correction.

* For $\pi-L > K(u_m)$ the solution is interior.
* Equality gives a single half-turn with zero initial north component.
  On the equator the solver accepts [exact equality](../tests/geodesics.rs)
  at $L = (1-f)\pi$ by comparing in degrees. Away from the equator the solver
  requires strict separation or retries.
* For $0 < \pi-L < K(u_m)$, solve $K(u) = \pi-L$. The two
  signs of the initial north component give equal shortest lengths.

At $L = \pi$ only meridians can minimise on an oblate body since $C > 0$
for a nonmeridional path. Choose the shorter pole crossing, with a tie
at opposite latitudes.

**Prolate spheroids.** A nonmeridional half-turn would give $\lambda > \pi$.
On the equator $\lambda = c \omega$ directly, with a tie only at $L = \pi$.
At $L = \pi$ consider the shorter meridian through a pole. For
$\beta_2 \ne -\beta_1$ the meridian arc $\theta_m = \pi - |\beta_1+\beta_2|$ is below $\pi$, so $\lambda(\pi) = \pi$
by continuity and the limiting slope is $m_{12}/(a \sin \theta_m)$.

* If $m_{12} > 0$, then $\lambda < \pi$ just inside the endpoint. An earlier
  interior crossing is impossible, so this meridian is shortest.
* If $m_{12} < 0$, the reduced length, initially positive, has already
  vanished. The meridian has passed a conjugate point. The interior
  solution and the reflected solution must both minimise. This also covers opposite
  latitudes, where both meridians have $\theta = \pi$ and $b \cos^2\sigma_1 \Delta J < 0$.

Retry if the cut comparison is unresolved or the prolate meridian's
reduced length interval contains zero.

### Endpoint error

Fix the start and a shortest route to the target. Write $\ell$ for
the length divided by $a$, $\alpha$ for the initial bearing and
$C(\alpha)$ for the last minimising length in that direction, also
divided by $a$. A rounded pair $(aq,\hat\alpha)$ must describe a shortest
route to a single point within the linear limit of the target.
Coincidences and ties at the supplied coordinates are resolved first.

Let $\eta$ bound $|\hat\alpha-\alpha|$ in radians on a common unwrapped
branch. Include conversion and rounding in degrees before mapping a
full turn to zero. Require $\eta<1$. The
[endpoint test](../src/numeric/mod.rs) uses the upper bound

```math
a\operatorname{hypot}\bigl(q-\ell,\; \max(q,\ell)\eta\bigr).
```

**Displacement.** Interpolate length and direction linearly between
the two pairs. The radial velocity has unit scale and is orthogonal
to the angular velocity by [Gauss' lemma](https://people.math.ethz.ch/~lang/RG.pdf#page=16).
The angular scale at radius $t$ is the absolute reduced length $|m(t)|$
in units of $a$. The [Jacobi equation, Karney (2013), equation (27)](https://arxiv.org/pdf/1109.4448#page=4)
gives $m''=-Km$, $m(0)=0$, $m'(0)=1$, where
$0<K=1/(MN)<1.1$ by the [curvature bounds](#metric-and-curvature).

Any shortest route has length at most $\pi\max(1,c)<3.21$ by applying
the axial scaling to a great-circle arc. On this whole interval
$|m(t)|\le t$, even if an intermediate route passes a conjugate point.
Until the first positive zero $z$, concavity gives $m(t)\le t$ and
integration twice gives $m(t)\ge t-1.1t^3/6$. Thus $z>2.33$.
Restarting at $z$ with unit derivative excludes another zero before
$4.66$. After $z$, concavity of $-m$ and integration up to $z$ give

```math
|m(t)|\le |m'(z)|(t-z)
\le \frac{1.1}{2}z^2(t-z)
\le \frac{1.1}{2}\frac{4t^3}{27}<t
\qquad (z<t\le3.21).
```

Integrating the speed of the interpolated endpoint gives the stated
finite bound. No first-order approximation to the displacement is needed.

**Rounding.** Subtract the proposed bearing from the degree enclosure
at working precision. Project the absolute error upwards to binary64.
The next binary64 number above the stored quotient $\pi/180$ exceeds
the exact ratio. An upward product therefore bounds $\eta$. Round the
transverse component upwards using an upper bound on the length.
For binary64 and a scaled allowance in $[10^{-150},10^{150}]$, round
the squared components and the sum upwards and the squared allowance
downwards. This range keeps the squared allowance normal and finite.
Other cases use the rescaled interval norm.

**Keeping the route shortest.** The [injectivity radius](#validating-and-excluding-short-edges)
exceeds $2.9$. A second bound, proved below, is
$|C(\hat\alpha)-C(\alpha)|\le0.2\eta$.

- For a bearing alone take $q=\min(\ell,C(\hat\alpha))$. Below
  $\ell=2.9$ the radius stays fixed. Otherwise $\ell-q\le0.2\eta$,
  so $1.01a\ell\eta$ bounds the displacement. No output length needs
  to be representable.
- For a joint result use the actual rounded distance divided by $a$.
  Below $2.89$ the route minimises in every direction. The gap to
  $2.9$ covers rounding in this comparison. Otherwise cap the distance
  at a lower bound for $a(\ell-0.2\eta)$, rounding down and checking
  again after scaling. Since $\ell\le C(\alpha)$, the corrected
  $q$ cannot exceed $C(\hat\alpha)$. Test the displacement with this
  final distance.
- For distance alone set $\eta=0$ and use any minimising direction,
  including at a tie. The displacement bound reduces to the absolute
  distance error.

**Change in cut distance.** At a pole rotational symmetry gives a
constant cut distance. Elsewhere put $z=\sin\beta_1$, $b_1=\cos\beta_1$,
$E=e^2$ and measure auxiliary arc $t$ from the start. Define

```math
\begin{aligned}
Z(v)&=z\cos v+b_1\cos\alpha\sin v, &
P(t,\alpha)&=\int_0^t w(Z(v))\,dv,\\
x(t)&=b_1\cos t-z\cos\alpha\sin t, &
w(Z)&=\sqrt{c^2+E Z^2}.
\end{aligned}
```

For nonmeridional directions the [inverse branch argument](#why-the-inverse-root-is-shortest)
makes every arc before the first limiting event uniquely shortest.
On oblate bodies and spheres the cut is at $t=\pi$. On a prolate
body the opposite meridian occurs first. To bound the motion of
this crossing, put

```math
G=\int_0^t\frac{|E|}{1+w(Z(v))}\,dv,\qquad
D=b_1\sin\alpha\,G,\qquad
H=\sin t\cos D+x(t)b_1G\operatorname{sinc}D.
```

The [longitude drift](#one-set-of-integrals-for-spheroids) rotates
the equatorial projection $(x(t),\sin\alpha\sin t)$ by $D$.
The second component becomes $\sin\alpha\,H$, with
$\operatorname{sinc}D=\sin D/D$ extended continuously at zero.
Since $w\ge1$, $|E|<0.0405$ and $|Z|,|Z_\alpha|\le1$,

```math
0<G\le0.02025t<0.064,\quad
|G_t|\le0.02025,\quad |G_\alpha|\le\pi(0.0405)^2/4<0.0013
\qquad (0<t\le\pi).
```

Thus $|D|<0.064$, $|D_t|\le0.02025$, $|D_\alpha|<0.066$ and
$\cos D>0.9979$. Integrating $\cos(vD)$ for $0\le v\le1$ gives
$|\operatorname{sinc}D|\le1$ and $|\operatorname{sinc}'D|\le |D|/3<0.022$.
Up to $\pi-0.1$, $\sin t/t>0.032$ gives $H>0$. At $\pi$,
$H=-b_1^2G\operatorname{sinc}D<0$. Throughout the last $0.1$ radians,
$|x|,|x_t|\le1$ and $|x_\alpha|\le0.1$. Differentiating gives

```math
\begin{aligned}
H_t &\le -0.995\cdot0.9979+0.1\cdot0.064\cdot0.02025
       +0.064+0.02025+0.064\cdot0.022\cdot0.02025<-0.9,\\
|H_\alpha| &\le 0.1\cdot0.064\cdot0.066+0.1\cdot0.064
          +0.0013+0.064\cdot0.022\cdot0.066<0.009.
\end{aligned}
```

The crossing is unique and $|dt_{\rm cut}/d\alpha|<0.01$.
For either sign of flattening, $|P_t|\le1.021$ and
$|P_\alpha|\le 2\cdot0.0405/0.979<0.083$ since
$|Z_\alpha(v)|\le\sin v$ on $[0,\pi]$. Hence
$C(\alpha)=P(t_{\rm cut},\alpha)$ has $|C'|<0.094$ away from
meridians. [Continuity of cut distance, Lang, Proposition 6.5(1)](https://people.math.ethz.ch/~lang/RG.pdf#page=84)
extends the bound across the meridians. The implementation uses
the looser coefficient $0.2$.

### Distance near a tie

Write $d(P,Q)$ for the shortest distance. Applying the triangle
inequality in both directions gives

```math
|d(P,Q) - d(P',Q')| \le d(P,P') + d(Q,Q').
```

Thus a nearby symmetric pair with a known shortest path gives a
distance bound even when a tiny perturbation changes the preferred
heading. This argument gives no information about the original bearing
or uniqueness.

In binary64, try the symmetric pair when the latitudes sum to within
$2^{-44}$ degrees of zero. This threshold only controls cost. Enclose actual
displacements by outward rounding in radians and units of $a$.

If $|\varphi_1| + |\varphi_2|$ is also within that threshold, move both endpoints to
the equator. Otherwise keep the endpoint nearer the equator and move
the other to the opposite latitude. The total meridian displacement
is bounded by $r = 1.05 (|\varphi_1| + |\varphi_2|)$ or $r = 1.05 |\varphi_1 + \varphi_2|$,
respectively. For an equatorial pair on a prolate body, or on an oblate
body with $\pi-L > \pi f$, the shortest length is simply $L$. Widen by $r$.

For an oblate half-turn, use the [cut argument](#symmetries-and-cut-tests)
above. Propose $u$ by iterating $u \gets (\pi-L)/(f \Delta I_3(u))$ up to eight times
with ordinary floating-point arithmetic. Require $0 \le u \le \cos \beta$ for
the chosen latitude. For colatitude $t = 1 - 2|\varphi|/\pi$, concavity of sine
and the reduced latitude formula give
$t \le \sin(\pi t/2) = \cos \varphi \le \cos \beta \le \pi t/(2(1-f)) \le 2t$. Only proposals
between those bounds need the full reduced latitude calculation.

An admissible half-turn minimises distance for the corresponding
endpoints at longitude separation $\pi-K(u)$. The case $u = 0$ is a meridian. The parallel has
radius $a \cos \beta \le a$, so the triangle inequality bounds the error in
the requested distance.

```math
\left|\frac{s}{a} - (1-f)\,\Delta I_1(u)\right|
  \le r + \left|(\pi-L) - f u\,\Delta I_3(u)\right|.
```

Evaluate both integrals with intervals. Over a half-turn the
boundary terms vanish, so the moments satisfy
$M_0 = \pi$ and $M_j = k^2 (2j-1) M_{j-1} / (2j)$. The [series evaluator](../src/geodesic/series.rs)
applies these factors in reverse order with the same geometric tail
bound as the general integral. If the interval is inconclusive, solve
the original pair.

If the inverse still fails at 256 fractional bits, shift the second
latitude by about $2^{-44}$ degrees. Widen the resulting length by
$1.05 a |\delta\varphi|$ using the actual shift in radians and the
[meridional radius bound](#requested-accuracy-for-measurements).

### Shortening the solves

The [general inverse solver](../src/geodesic/inverse.rs) selects an
initial trial in binary64. Let $h$ be the midpoint of the
[longitude target](#uniqueness-of-the-interior-root), $L$ on the near
side and $\pi-L$ on the far side. Let $z_i$ be the midpoint of the
enclosure for $\sin\beta_i$.

- On the near side at 53 or 100 working bits, if $h < 0.5$ and
  $|z_1-z_2| < 0.5$, start at $h$ and update the longitude correction
  five times using Simpson's rule on the auxiliary great circle.
  Fall back to $h$ if the estimate is nonfinite.
- On the far side with $h \le 0.12$, use
  [Karney's antipodal astroid](../CITATIONS.md#geodesics) at every precision.
- In all other cases, start at $h$.

Replace an initial trial outside $0 < t < 2$ by the bracket midpoint $1$.
The solver verifies the root and branch independently of the estimate.

For a general walk, let $s$ be the signed distance remaining after
removing any complete turns. The first two working precisions estimate
the arc in binary64 using [Karney (2013), equations (15)–(21)](https://arxiv.org/pdf/1109.4448#page=3).
Write $\eta = k^2/(1+\sqrt{1+k^2})^2$ for the expansion parameter.
Through degree six in $\eta$, the distance series maps $\sigma$ to
$\tau = \sigma + B(\sigma)$ and the reverted series maps $\tau$ back
to $\sigma \approx \tau + B_{\mathrm{rev}}(\tau)$. Thus

```math
\begin{aligned}
B(t) &= \sum_{j=1}^6 C_{1j}\sin(2jt), \qquad
B_{\mathrm{rev}}(t) = \sum_{j=1}^6 C'_{1j}\sin(2jt) \\
\Delta\tau &= s/(b A_1), \qquad
\tau_2 = \sigma_1 + B(\sigma_1) + \Delta\tau \\
\Delta\sigma &\approx \Delta\tau + B(\sigma_1) + B_{\mathrm{rev}}(\tau_2).
\end{aligned}
```

Clenshaw summation evaluates each sine series. Rotating the starting
frame through $B(\sigma_1)+\Delta\tau$ supplies the sine and cosine of
$\tau_2$ without recovering $\sigma_1$ as an angle. Both direct and
inverse estimates must lie inside the bracket. All residuals used for a
decision come from the bounded moment recurrence.

In a [walk](../src/geodesic/line.rs), a residual $R = \Delta I_1 - s/b$ bounds
the remaining arc error by $1.04 |R|$ since $D > 0.97$. Sum the small
moment corrections before adding the leading arc in both integrals.
This avoids repeatedly widening the leading term, which matters when
the period is multiplied by a large turn count. The derivative
of $I_3$ is $1/(1 + d(D-1))$, with $d < 0.51$ and $|D-1| < 0.03$.
When the residual encloses zero, widening the computed $\Delta I_3$ by
$1.08 |R|$ covers the remaining drift integral without another evaluation.

For a near-side [inverse](../src/geodesic/inverse.rs), put $\theta = \Delta\sigma$.
On $0 < \theta < \pi/2$ the [longitude derivative](#uniqueness-of-the-interior-root)
exceeds 0.8 for both signs of flattening.
Set $r = 2 \max |F(x)|$ for a trial at $x$. Require $[x-r,x+r] \subset (0,2)$
and $\cos \theta(x) > r$. The latter keeps the arc below a quarter turn
throughout the window since the derivative of $\cos \theta$ has magnitude
at most one. The slope bound then brackets a unique zero in the window.

Both paths are shorter than the cut distance. The endpoints differ
only in longitude, so the parallel gives a distance error bound of
$1.05 a |F(x)| \le a r$. The unnormalised east components change by
at most $r$. The north components depend on $1-\cos t$ with coefficients
$\sin \beta_1 \cos \beta_2$ and $-\cos \beta_1 \sin \beta_2$. Since $|\sin t| \le \min(1,x+r)$
on the window, widen north component $i$ by $r \min(1,x+r) |\sin \beta_i|$.
Keeping this factor matters when comparing areas near the equator.
If the window test fails, use the general interval Newton test. The
fixed-point retries always use the general test.

## Polynomial point queries

The [polynomial solver](../src/geodesic/polynomial.rs) works in units of
$a$. The linear limit selects eligible measurements. An inconclusive
result passes the original inputs to the [next eligible solver](algorithms.md#solver-order-for-point-queries).

### Short polynomials in squared height

Put $c=1-f$, $E=f(2-f)$, $z=\sin\beta_1$, $b_1=\cos\beta_1$,
$r=b_1\cos\alpha_1$ and $u=b_1\sin\alpha_1$. Along an auxiliary arc
$v$, the height and its rate are $z(v)=z\cos v+r\sin v$ and
$r(v)=r\cos v-z\sin v$. For $y=z(v)^2$ the
[geodesic integrals](#geodesic-kernel) take the form

```math
\begin{aligned}
 w(y)&=\sqrt{c^2+Ey}, &g(y)&=\frac{E}{1+w(y)},\\
 P(t)&=\int_0^t w(y)\,dv=c\Delta I_1, &
 G(t)&=\int_0^t g(y)\,dv=f\Delta I_3.
\end{aligned}
```

Distance is $aP$ and geographic longitude changes by $\Delta\omega-uG$.
Expand at $y=0$. The identity $(1-y)g=1-w$ gives the drift coefficients
without division by $1-y$ at a pole.

```math
 w_0=c,\qquad g_0=f,\qquad
 w_j=w_{j-1}\frac{E}{c^2}\frac{3/2-j}{j},\qquad
 g_j=g_{j-1}-w_j.
```

Write $w_*=\min(c,1)$. On $[0,1]$ the absolute $j$th derivative of
$w$ divided by $j!$ is at most
$B_j=|\binom{1/2}{j}|\,|E|^j w_*^{1-2j}$ for $j\ge1$.
Since $g(y)=\int_0^1 w'(y+p(1-y))\,dp$, the corresponding bound
for $g$ is $B_{j+1}$. Differentiation contributes $(1-p)^j$,
with integral $1/(j+1)$. Taylor's theorem therefore gives the following
upper bounds $D_w,D_g$ on the two omitted tails. The bounds include
rounding of the flattening cutoffs, using $0.004001$ and $0.020001$
as upper bounds on $|f|$.

| Stored $\lvert f\rvert$ | Degree $n$ | $D_w\ge B_{n+1}$ | $D_g\ge B_{n+2}$ |
| --- | ---: | ---: | ---: |
| Up to 0.004 | 4 | $10^{-12}$ | $6\times10^{-15}$ |
| Above 0.004 | 6 | $3.8\times10^{-12}$ | $1.4\times10^{-13}$ |

Multiply these errors by the full trial arc $t$. The two polynomials
share the moments $M_j=\int_0^t z(v)^{2j}\,dv$. Differentiating
$z(v)^{2j-1}r(v)$ gives a recurrence with $Q=z^2+r^2$,
$z_2=z(t)$ and $r_2=r(t)$.

```math
 M_0=t,\qquad 2j M_j=(2j-1)Q M_{j-1}+z^{2j-1}r-z_2^{2j-1}r_2.
```

This form also covers the equator with $Q=0$. The weighted sum
$\sum 2j w_j M_j$ estimates the integral of $2yw'(y)=Ey/w$ in
[Karney's reduced length](#uniqueness-of-the-interior-root).
Only the proposal for the next longitude uses this estimate.

### One integral evaluation per walk

For a requested distance $a\ell$, try $t=\ell/\sqrt{c^2+EQ/2}$
and form $R=P(t)-\ell$. Dots denote derivatives along the arc at $t$.

```math
\begin{aligned}
 \dot w&=Ez_2r_2/w,&
 \ddot w&=(E(r_2^2-z_2^2)-\dot w^2)/w,\\
 \dot g&=-g\dot w/(1+w),&
 \ddot g&=-(2\dot g\dot w+g\ddot w)/(1+w).
\end{aligned}
```

For $p=w,g$ put $T_p(h)=h(p+h(\dot p/2+h\ddot p/6))$.
Take one Newton step from $-R/w$ on $R+T_w(h)=0$. Treat the rounded
shift $h$ as a proposal and require $t\le20$, $|h|\le0.012$.
Since $|zr|\le1/2$ along the arc, $|\dot w|<0.021$ and
$|\ddot w|<0.042$. Differentiating again gives

```math
 w\dddot w=-4Ez_2r_2-3\dot w\ddot w,\qquad
 (1+w)\dddot g=-g\dddot w-3\dot g\ddot w-3\ddot g\dot w.
```

Thus $|\dddot w|<0.09$ and $|\dddot g|<0.002$. The two integrated
remainders together cost less than $0.004 h^4$. The distance residual
bounds travel along the line to the desired station, even after complete
turns. The drift error costs at most the same angle along the final
parallel since its radius is at most $a$.

Rotate the initial frame through $t+h$, giving an auxiliary unit vector
in the initial meridian frame. Convert the proposed **stored** endpoint
back to a unit vector using reduced latitude and longitude relative
to the start plus the estimated drift $u(G+T_g)$. Let $d$ be the
sum of absolute component differences. This bounds the Euclidean chord.
Mapping the shorter spherical arc by $\operatorname{diag}(1,1,c)$
costs at most $2\max(1,c)\arcsin(d/2)\le1.03d$ for $d\le0.001$.
This check includes longitude wrapping and stays finite at either pole.

The resulting acceptance test uses the computed values with a roundoff
allowance. The factor 0.999 covers rounding of the normalised limit and
the comparison. An overflowed quotient permits every bounded candidate.
An underflowed quotient cannot pass the arithmetic allowance.

```math
 |R+T_w(h)|+t(D_w+D_g)+0.004h^4+1.03d+3\times10^{-12}
 \ \le\ 0.999\,\mathrm{limit}/a .
```

### Separate inverse checks

Reflect westward travel eastward and take $L=|\Delta\lambda|$.
Leave poles and differences rounding to zero or a half-turn to the
existing solvers. At a trial auxiliary longitude $0<\omega<\pi$, put
$b_2=\cos\beta_2$ and $z_2=\sin\beta_2$. The unnormalised initial
tangent $V$ and arc $t$ give the longitude residual $F$.

```math
\begin{aligned}
 V&=(b_2\sin\omega,\ b_1z_2-zb_2\cos\omega),&
 S&=\|V\|=\sin t,\\
 K&=zz_2+b_1b_2\cos\omega,&t&=\operatorname{atan2}(S,K),\\
 (u,r)&=b_1V/S,&r_2&=rK-zS,\\
 F&=\omega-L-uG(t).
\end{aligned}
```

For $L<1.6$ the [short solver's longitude estimate](../src/geodesic/local.rs)
supplies the initial proposal. Else start at $L$. Try at most five
longitudes using the [reduced-length derivative](#uniqueness-of-the-interior-root)
to propose Newton steps. The following test stands independently at
each trial.

Write hats for computed quantities, $\tau=10^{-13}$ and $s=\widehat S$.
Require $s\ge0.005$ to limit amplification near coincidence and antipodes.
Use the bounds

```math
 M=|\widehat F|+\widehat t D_g+\tau(1+0.15/s),\qquad
 R=2M,\qquad S_-=s-R-10^{-12}.
```

Require $R<0.1s$ and $[\omega-R,\omega+R]\subset(0,\pi)$.
Both $t$ and $S$ are 1-Lipschitz in $\omega$ because the second point
moves along a parallel at speed at most one. Hence $S\ge S_->0$
throughout this window. For $f\ge0$ the
[interior slope](#uniqueness-of-the-interior-root) exceeds 0.8.
For $f<0$, rationalise the difference of endpoint speeds in the same
derivative. Writing $z(v)=\sqrt Q\sin\sigma$ gives

```math
 F'=w_1+\frac{E r z_2\sin(\sigma_1+\sigma_2)}{w_1+w_2}
 -\frac{E r r_2}{S}\int_{\sigma_1}^{\sigma_2}
       \frac{\sin^2\sigma}{w}\,d\sigma .
```

Here $w_1,w_2$ denote endpoint speeds. Since $w\ge1$ on a prolate
spheroid, the integral is at most $(t+S)/2$ by integration of
$\sin^2\sigma$. Thus $F'\ge1-0.021(2+t/S)$. Requiring
$0.021(\widehat t+R+\tau)<0.45 S_-$ gives $F'>1/2$ with margin.
This includes the equatorial limit by continuity.

Since $|F|\le M$, integrating the slope to both ends brackets a zero.
The [shortest path argument](#why-the-inverse-root-is-shortest) gives
a unique minimiser. In particular an oblate half-turn tie on opposite
latitudes precludes an interior root. The same test proves uniqueness
for a single edge.

**Distance.** The [first variation of length](../CITATIONS.md#geodesics)
along the terminal parallel gives $dP/d\lambda=u$. Normalising
$V$ shows $|du/d\omega|\le1/S_-$, since $\|V'\|\le1$. Thus
$|du/d\lambda|\le2/S_-$. Integrating the change in $u$ to the root
bounds the error of $P-uF$ by $M^2/S_-$. Widen the computed result by

```math
 \widehat t(D_w+D_g)+\tau(4+1/s)+M^2/S_- .
```

Check the [scaled, rounded length](#requested-accuracy-for-measurements).
No conversion of the tangent to degrees is necessary.

**Bearing.** The direction of $V$ changes by at most $R/S_-$ radians
between the trial and the root. A linearised Newton correction to $V$
proposes a heading. Restore the original east sign. Form the unit
direction $A$ from the proposed wrapped degrees and require a computed
dot product with $V$ of at least $0.99 S_-$. The exact dot product
exceeds $0.98 S_-$. The angle to $V$ is bounded by the absolute cross
product divided by that dot product. Since $180/(0.98\pi)<60$, widen
the proposal by $60(|\widehat{V\times A}|+\tau+R)/S_-$ degrees.
Check the final rounded angle on the same branch before mapping a
full turn to zero.

A bearing alone needs a length upper bound for the
[endpoint test](#endpoint-error). A joint solve checks the rounded
distance and bearing from the same trial together. If the pair fails,
refine both estimates or return the original inputs to the other solvers.

### Binary64 allowances for the polynomials

Use $\mu=2^{-53}$, so $\tau>900\mu$. The following are absolute
bounds. Products use the sum of the input errors weighted by the
opposite magnitudes, the product of errors and one rounding. Terms
below the normal range contribute less than $10^{-300}$ in total
to these bounded expressions. Proposed steps and library angles
have no assumed accuracy.

* The [degree rotation](#distance-and-drift) costs $7\mu$ per
  component. Converting radians to degrees adds at most $3\mu$
  times the magnitude in radians. Reduction modulo 360 is exact
  for a binary64 input. Allow $20\mu$ per component through $\pi$,
  $70\mu$ through 20 and $100\mu$ after adding the walk shift.
  For reduced latitude the input vector $(c\sin\varphi,\cos\varphi)$
  has perturbation below $13\mu$ in norm. Its norm exceeds 0.979.
  Normalisation amplifies perturbations by at most $1/0.979$
  and costs less than $8\mu$ for the squares, sum, square root,
  reciprocal and final products. Allow $32\mu$ per component.
* The coefficient ratio $E/c^2$ costs at most $7\mu$ relative
  plus underflow. Each new $w_j$ adds at most $11\mu$ relative
  including this ratio. With $|w_j|\le B_j$ and $|g_j|\le B_{j+1}$
  for $j\ge1$, summing the errors through degree six, including
  the subtractions for $g_j$, costs less than $5\mu$ per polynomial
  in the sum of absolute coefficient errors. The same majorants give
  $\sum j|w_j|<0.022$ and $\sum j|g_j|<0.00024$.
* For an inverse trial the two tangent components cost at most
  $55\mu$ and $160\mu$ respectively. Allow $200\mu$ each for
  $V$ in norm, $s$ and $\widehat K$. Require $0\le\widehat t\le\pi$
  and verify its sine and cosine against $(s,\widehat K)$ with a
  summed discrepancy of at most $10^{-14}$. The chord of the two
  angle directions is then below $540\mu$, giving arc error below
  $\tau$. Normalising the tangent costs at most $210\mu/s$ before
  multiplication by $b_1$. Allow $\tau/s$ for each of $r,u$,
  $2\tau/s$ for $r_2$ and $3\tau/s$ for $Q$.
* In the recurrence the previous error has multiplier at most
  $1+3\tau/s$. The $Q$ error adds at most $3\pi\tau/s$ per step.
  Each endpoint power product costs less than $3\tau/s$ including
  up to eleven factors of height and the rate. Including the division
  by $2j$ and less than $0.1\tau$ of operation rounding per step
  gives a moment error below $20j\tau/s$ for $1\le j\le6$.
  The coefficient sums above bound the arithmetic errors of $P,G$
  by $(1.1+0.45/s)\tau$ and $(0.09+0.005/s)\tau$ respectively.
  With $|G|<0.067$, less than $16\mu$ for the longitude difference
  including its discarded low part, and $|\widehat F|<0.051s$
  on accepted trials, the allowances in $M$ and the distance
  check cover the remaining products, subtractions and evaluation
  of the bounds. Tangent, rotation and product errors in the final
  dot and cross products are below $\tau$ each.
* On a walk the rounded trial $t$ is fixed. The initial $r,u$
  cost less than $42\mu$ each, $Q$ costs less than $0.2\tau$,
  and the rotated height and rate cost less than $0.3\tau$ each.
  The same recurrence with $M_j\le20$ adds at most $4\tau$ from
  $Q$ and less than $\tau$ from the divided boundary terms and
  rounding per step. The moment errors are below $6j\tau$ and
  the two integral errors below $\tau$ each before truncation.
  In the derivative formulas $w>0.979$, $1+w>1.979$ and
  $|E|<0.0405$. Substituting the height and rate errors bounds
  each value and each of the first two derivatives by less than
  $\tau$ of arithmetic error. Each cubic increment then costs
  less than $0.02\tau$. Allow $2\tau$ more for $\ell$, both
  residuals and the drift product. The two Cartesian vectors
  cost less than $3\tau$ each in summed component error, including
  addition of the estimated drift to the wrapped longitude difference.
  The $30\tau$ walk allowance covers these contributions, the
  factor 1.03 and rounding the final bound.

## Continental point queries

The [continental solver](../src/geodesic/local/continental.rs) carries
[balls](#arithmetic-and-angles) through the reduced latitudes, rotations,
[power moments](#compensated-power-moments) and output calculations.
The computed integral and its target can agree to nearly all binary64
digits. Keeping both parts of each centre through the subtraction
preserves the small residual. Only the degree selection and tail
bound require interval conversion during integration.

The following bounds cover the change from a trial to the solution.
The ball arithmetic separately includes rounding, parameter uncertainty
and truncation. Unresolved divisions, branch checks or output bounds
return control to the general solver.

### Correcting the arc and longitude drift

For $0.17 < s/a \le 0.8$, two scalar Newton steps using three Gauss
nodes propose a trial arc $t$ in $[0.1,0.9)$. At that arc evaluate
$R=\Delta I_1(t)-s/b$ with the moment recurrence and take $M\ge |R|$.
Write $D=\Delta I_1'$ and $V=\Delta I_3'=(1+c)/(1+cD)$. For all phases,

```math
D>0.97,\qquad |D'|\le |k^2|/(2D)<0.022,\qquad
V<1.016,\qquad |V'|=\frac{c}{1+c}|D'|V^2<0.012.
```

Thus $|\theta-t|\le M/0.97$ at the true arc $\theta$.
For $h=R/D(t)$, Taylor's theorem gives

```math
\begin{aligned}
|\theta-(t-h)| &\le \frac{0.022}{2(0.97)^3} M^2 < 0.015 M^2,\\
|\Delta I_3(\theta)-(\Delta I_3(t)-V(t)h)|
&\le \left(1.016\cdot 0.015+\frac{0.012}{2(0.97)^2}\right) M^2
<0.025 M^2.
\end{aligned}
```

Apply both allowances before rotating to the endpoint and subtracting
the longitude drift $f u \Delta I_3$.

### Correcting the inverse tangent and length

Let $L$ be the signed target longitude difference. A chord calculation
proposes $t=L+g$. Evaluate $F(t)=g-f u\Delta I_3$ on the auxiliary
great circle. Require $M\ge |F(t)|$, $M\le 10^{-6}$, $\theta(t)\le 0.9$
and $0<|\omega|<\pi$ on the entire window $|\omega-t|\le 2M$.
The auxiliary endpoint moves at speed at most one along its parallel.
Hence $\theta<0.901$ throughout the window, even at large longitude
differences near a pole.

To bound the second derivative, use the [normalised chord](#uniqueness-of-the-interior-root)
for either sign of $E=e^2$. With $B=\cos\beta_1\cos\beta_2$ and
$G=(1-\cos\theta)/2$, write

```math
\begin{aligned}
F(\omega)&=\omega-L-E B\sin\omega\, A(G),&
A(G)&=\int_0^1 \frac{h(Z)}{H}\,dv,\\
U&=4v(1-v),& H&=1-GU,\\
Z&=\frac{((1-v)\sin\beta_1+v\sin\beta_2)^2}{H},&
h(Z)&=\frac{1}{1+\sqrt{c^2+E Z}} .
\end{aligned}
```

Here $H>0.75$, $0\le Z\le 1$, $|E|<0.0405$ and $d=\sqrt{c^2+E Z}>0.979$.
Thus $h<0.506$, $|h'|=|E|/(2d(1+d)^2)<0.006$ and
$h''=E^2(1+3d)/(4d^3(1+d)^3)<0.0003$.
Differentiating under the integral gives

```math
\begin{aligned}
|A|&<0.675,\\
|A_G|&=\left|\int_0^1 \frac{U(h+Zh')}{H^2}\,dv\right|<0.92,\\
|A_{GG}|&=\left|\int_0^1 \frac{U^2(2h+4Zh'+Z^2h'')}{H^3}\,dv\right|<2.46.
\end{aligned}
```

Both $|G'|$ and $|G''|$ are at most $1/2$ by the spherical cosine
rule. Consequently $|F'-1|\le |E|(|A|+|A_G|/2)<0.1$ and
$|F''|\le |E|(|A|+1.5|A_G|+|A_{GG}|/4)<0.2$.
The window brackets a root $t+\delta$ with $|\delta|\le M/0.9$.
The corresponding path has length below $1.021\cdot0.901a$,
inside the [injectivity radius](#validating-and-excluding-short-edges).
The path is uniquely shortest.

Evaluate $F'(t)=m_{12}/(a\sin\theta)$ from the
[reduced length](#uniqueness-of-the-interior-root) and put $h_t=F(t)/F'(t)$.
Taylor's theorem gives $|\delta+h_t|\le 0.2 M^2/(2\cdot 0.9^3)$.
The initial tangent before normalisation is

```math
v(t)=\big(\cos\beta_2\sin t,\,
\cos\beta_1\sin\beta_2-\sin\beta_1\cos\beta_2\cos t\big).
```

Both $\|v'\|$ and $\|v''\|$ are at most one. Each component of
$v(t)-v'(t)h_t$ therefore has error at most
$(0.2/(2\cdot0.9^3)+1/(2\cdot0.9^2))M^2<0.755 M^2$.
Widen by $M^2$ before computing the bearing.

For length put $S=\|v\|=\sin\theta$. Require its leading value
$\hat S\ge 0.1$ and radius about that value at most $\hat S/8$.
Throughout the window $S\ge 7\hat S/8-2M>0.874\hat S$.
The derivative of $v/S$ is the projection of $v'$ perpendicular to
$v$, divided by $S$. Thus $|du/dt|\le 1/S$ for Clairaut's constant
$u=\cos\beta_1\,v_1/S$. By [first variation](#accepting-an-inverse-solution)
$d\ell/d\lambda=u$, so $|d^2\ell/d\lambda^2|\le 1/(0.9 S)$.
The estimate $c\Delta I_1-uF(t)$ has remainder bounded by
$M^2/(2\cdot0.9\cdot0.874\hat S)<0.636 M^2/\hat S$.
Widen by $M^2/\hat S$ before scaling. All four quadratic allowances
have slack for rounding the products and quotient, with the absolute
underflow allowance of the ball arithmetic.

## Short arcs for point queries

The linear limit can permit a
[Cartesian chord](#cartesian-chords) before any integration.
For short arcs, bounding a small correction can be more accurate than
enclosing a large leading term repeatedly. On a sphere both integrals
equal the arc angle. Otherwise the inverse and direct integral solvers
use Gauss–Legendre quadrature for the corrections.
A successful bound covers three distinct effects.

1. The integrand varies between the quadrature nodes.
2. Each node, weight and function value is rounded.
3. The trial longitude or trial arc can still differ from the exact
   solution after integration.

If a check fails, the [next eligible solver](algorithms.md#solver-order-for-point-queries)
starts from the stored inputs.

In these sections $\mu = 2^{-53}$ denotes unit roundoff. A leading limb
is the larger component of a double-double number. A hat marks that
limb and $\delta x$ bounds $|x - \hat{x}|$, including the low limb.

### Short integrals

Write $c = 1-f$, ${e'}^2 = f(2-f)/c^2$, $K = |{e'}^2| < 0.042$ and
$m = c/(1+c) < 0.51$. At arc offset $v$ use

```math
\begin{gathered}
z(v) = z_0\cos v + r_0\sin v \\
z_0 = \sin\beta_1, \qquad r_0 = \cos\beta_1\cos\alpha_1 \\
x = {e'}^2 z^2, \qquad D = \sqrt{1+x} \\
d = D-1 = \frac{x}{1+D} \\
k = I_3'-1 = -\frac{c d}{1+cD} = -\frac{m d}{1+m d}.
\end{gathered}
```

For $\theta \le 0.17$, [Gauss–Legendre quadrature](../src/geodesic/local/quadrature.rs)
integrates the two corrections $d, k$ for the inverse and for
[walks with binary64 centres](#linear-limits-on-short-point-queries).
Add one to each mean and multiply by $\theta$.
[Compensated walks](#normalised-walks) first divide each integrand by the
corresponding initial value. Spheres need neither correction.
For an $n$-node rule, Hermite interpolation at the nodes, each used
twice, bounds the mean error of a function $g$ by

```math
\frac{\theta^{2n}\max |g^{(2n)}|}{(2n)!\,N_n}, \qquad
N_n = (2n+1)\binom{2n}{n}^2.
```

Here $1/N_n$ is the squared integral norm of the monic shifted Legendre
polynomial. To bound the derivatives, write $z(v) = \rho \cos(v-\delta)$ with
$\rho \le 1$. The Fourier coefficients of $\cos^{2j} v$ are nonnegative by
the binomial expansion of $((\exp(iv)+\exp(-iv))/2)^{2j}$. Differentiating
each frequency $2n$ times and taking absolute values gives

```math
\frac{\left|\left(\frac{d}{dv}\right)^{2n} z(v)^{2j}\right|}{(2n)!}
  \le [y^{2n}]\,\cosh(y)^{2j}.
```

The brackets select a power series coefficient. Sum this inequality
over the powers of $x$ in each correction. The absolute coefficients
of the square root series after the constant give the first bound below.
Expanding the reciprocal in powers of $m d$ gives the second.

```math
\begin{aligned}
A(y) &= 1 - \sqrt{1 - K \cosh^2 y} \\
B(y) &= \frac{m A(y)}{1-m A(y)}.
\end{aligned}
```

Both series converge around zero. The coefficients divided by $K$
are nondecreasing in positive $K, m$. At $K = 0.042$, $m = 0.51$,
bound the larger coefficient of $y^{2n}$ divided by $K N_n$ by $C_n$.

To reproduce the constants, equate coefficients successively in
$2A = K \cosh^2 y + A^2$ and $B = m (A + AB)$, starting with the smaller
root for $A(0)$. The constants in the table allow at least 1% slack
for rounding the products in the bound $K C_n \theta^{2n}$. The norm factor
above is the [Gaussian quadrature remainder](https://dlmf.nist.gov/3.5#v)
on the unit interval.

| Nodes | Upper arc limit in radians | $C_n$ |
| ---: | ---: | ---: |
| 1 | 0.000000024 | 0.044 |
| 2 | 0.0004 | 0.001 |
| 3 | 0.0115 | 0.00001 |
| 4 | 0.065 | 0.00000007 |
| 5 | 0.17 inclusive | 0.00000000051 |

Choose the order using an upper bound on the arc. All remainders in
the table are below $0.01\mu$. For five nodes the mean error is at most
$4.32 \times 10^{-19}$ at the inverse cap of 0.17 and $2.0 \times 10^{-20}$
at the walk step limit of 0.125.

Enclose tabulated nodes and weights to $10^{-16}$ absolute. At each node
the leading argument has magnitude below 0.171. Degree 11 sine and
degree 10 cosine have remainders below $0.171^{13}/13!$ and
$0.171^{12}/12!$, both below $1.31 \times 10^{-18}$. The nonconstant
terms inside cosine and sinc sum in absolute value to less than 0.015.
Allow 20 unit roundoffs times this sum for coefficients, squaring and
Horner evaluation, then two roundings for the final sum and product.
Use $5 \times 10^{-16}$ per component plus the argument uncertainty for
inverses and walks with binary64 centres. For compensated walks retain
the dependence of the sine error on the arc.

### Rounding the inverse integrals

Inverses evaluate both correction means in binary64. Write $\delta v$ for the
absolute error about the leading limb of an input $v$, including the
low limb. Use an upper bound for $K$ throughout. For an upper bound
$a_\theta \le 0.17$ on the arc, set $h = \max(0.126,a_\theta)$.
Require $R = \delta z_0 + h \delta r_0 + \delta\theta \le 10^{-6}$.
Add the quadrature remainder and the following common radius to each
computed mean before combining with the arc at the selected centre precision.

```math
K (32\mu + 2R + \delta c) + \delta({e'}^2)
```

* At a node the exact sinusoid has slope at most one. The largest
  node is below 0.954. Node rounding and multiplying by the arc cost
  less than $(0.91+0.954)\mu \times 0.17 < 0.32\mu$ in the argument.
  The rounded argument has magnitude below $a_\theta$, so the coefficient
  of the rate has magnitude below $h$. By the unit amplitude, the two
  rotation errors contribute less than $6.4\mu$ together and the
  rounded dot product less than $2.1\mu$.
  Thus the height error is at most $R + 9\mu$.
* The height has magnitude at most $1 + R + 9\mu$ after rounding. Squaring,
  including both rounded products in ${e'}^2 z^2$, gives an error bounded by
  $K (2.001 R + 21\mu) + 1.001 \delta({e'}^2)$. Over this range
  $|\partial d/\partial x| < 0.512$, $|\partial k/\partial d| < 0.55$ and $|\partial k/\partial c| < 0.14 K$.
* The magnitudes of $d, k$ are below $0.51 K, 0.27 K$ respectively.
  With positive denominators above 1.9, forming $1+x$, the root, the
  sum and the quotient costs below $4\mu |d|$ in the rational expression
  for $d$. Allow $8\mu |k|$ for the extra products, sums and division in
  $k$. The positive exact weights sum to one. The combined absolute
  error in the stored weights is at most $5 \times 10^{-16}$. A rounded weight product and at most
  four additions bring the weight and summation cost below $6\mu K$.
  The common radius covers these contributions with room for rounding
  the bound. The ball's absolute allowance covers subnormal errors.

### Accepting an inverse solution

For an inverse, exclude poles. Limit the magnitudes of the leading
limbs of the latitude and longitude differences to 10° and 40° respectively.
Put $W_i = 1 - e^2 \sin^2\varphi_i$. The reduced-latitude formula
gives $\sin(\beta_2-\beta_1) = c \sin(\varphi_2-\varphi_1)/\sqrt{W_1 W_2}$. This preserves the exact
geodetic latitude difference before evaluating the sine. Reuse the rotation
for that difference to recover the second latitude by angle addition.

The [normalised chord](#uniqueness-of-the-interior-root) gives a
proposal for the longitude correction $g$. The interpolated height
and squared chord norm suffice because the angular speed cancels the
sine in the denominator of Clairaut's constant. A short series and,
for longer trials, one Newton step give a trial $t = \Delta\lambda + g$. Only
the residual on the actual arc determines whether the proposal is
adequate. Require $|t| \le 0.8$. In this subsection $s$ denotes the sine
of the auxiliary arc and $p$ is Clairaut's constant for the trial.

```math
\begin{gathered}
E = \cos\beta_2\sin t \\
N = \sin(\beta_2-\beta_1) + \sin\beta_1\cos\beta_2 (1-\cos t) \\
q = E^2 + N^2, \qquad s = \sqrt q, \qquad p = \frac{\cos\beta_1\, E}{s}.
\end{gathered}
```

Here $E,N$ are the east and north components of the endpoint projected
onto the starting tangent plane. For both the latitude difference and
the trial longitude, use the [small-step polynomials](#small-steps-and-interval-series)
when the upper bound on the magnitude is at most 0.13 radians. Use the
full rotation above that limit.
Since $|d\beta/d\varphi| < 1.021$, $|\beta_2-\beta_1| < 0.179$ including
the low limb of the latitude difference. Thus
$\cos \theta = \cos(\beta_2-\beta_1) - \cos \beta_1 \cos \beta_2 (1-\cos t) > 0.68$.
The principal branch $\theta = \arcsin s$ applies.

Require $q \le 1/32$ and evaluate $\theta = s (1 + H(q))$, using the
selected centre precision for the leading sine and final product. Use the binary64 polynomial
with coefficients $a_j = \binom{2j}{j}/(4^j (2j+1))$ from $j = 1$
through $n = 8$ for $q \le 1/64$ and $n = 10$ otherwise. Select the
degree from the upper bound on $q$. The coefficients decrease, so
$|H'| \le a_1/(1-q)^2 < 0.18$. At the respective limits the tail
$a_{n+1} q^{n+1}/(1-q)$ is below $5.51 \times 10^{-19}$ and
$2.10 \times 10^{-19}$. Allow $10^{-18}$ in both cases. Rounding the
coefficients and Horner operations costs below
$24\mu a_1 q/(1-q) < 10^{-15} q$. The integral check requires
$\theta \le 0.17$.

The trial ends at longitude difference $\Delta\lambda + F$, where
$F = g - f p \Delta I_3$. Forming the residual directly from the correction
$g$ avoids subtracting two nearly equal longitudes.
Let $M = \max |F|$ over the residual interval.
Apply the [near-side derivative bound](#shortening-the-solves) after
reflecting westward paths. Require $2M \le 0.01$ and a window of radius
$2M$ around the trial that excludes zero, except for an exact meridian
where the root is known. Throughout this window $|t| \le 0.81$
and $\theta \le 0.18$ since the endpoint moves at speed at most one
on the auxiliary sphere. Thus $\cos\theta > 0$ and $\cos t > 0$.
The slope exceeds 0.8, so the root is within $1.25 M$ of the trial.
The vector $(E,N)$ changes at speed at most one. Widen each component
by $2M$ for the bearing calculation.

For length use the [first variation of arc length](https://people.math.ethz.ch/~lang/RG.pdf#page=14).
Write $L = c \Delta I_1$ for length divided by the equatorial radius. Moving
the endpoint at constant latitude gives $dL/d\lambda_{\mathrm{end}} = \cos \beta_2 \sin \alpha_2 = p$.
Differentiating the spherical cosine rule gives

```math
\frac{d\theta}{dt} = p, \qquad
\frac{dp}{dt} = \frac{\cos\beta_1\cos\beta_2\cos t - p^2\cos\theta}{s}.
```

The numerator is a difference of two values in [0, 1]. Require
$\delta s + 2M \le \hat{s}/8$ with leading limb $\hat{s}$. Then $s \ge 7\hat{s}/8$ throughout the
window since $|ds/dt| \le 1$. The bound on $|dp/d\lambda_{\mathrm{end}}|$ is therefore
$1/(0.8 \times 7\hat{s}/8)$. Integrating once more gives the corrected length
$L - p F$ with a remainder at most $M^2/(1.4 \hat{s})$. Widen by $M^2/\hat{s}$
before scaling and checking the requested accuracy.

Since $cD = \sqrt{c^2 + e^2 z^2} < 1.021$ and $\theta \le 0.18$ throughout
the window, the geodesic at the root has length below
$1.021 \times 0.18a < 0.19a$. The [injectivity radius](#validating-and-excluding-short-edges)
is at least $0.96\pi a$, so the geodesic is uniquely shortest.

### Walks by coordinate increments

The [increment calculation](../src/geodesic/short_walk.rs) applies when
$|\varphi_1|\le75^\circ$ and the rounded ratio $L=\operatorname{distance}/a$ lies in
$[10^{-30},0.00016]$. The target $L$ in the equations below is exact.
The initial division costs at most $\mu$ relative even for subnormal
operands since the accepted quotient is normal. The following bounds
use $0.979<c<1.021$ and $|e^2|=|f(2-f)|<0.0405$.

#### Distance and drift

Put $z=\sin\beta_1$, $r=\cos\beta_1$, $E=\sin\alpha_1$, $P=\cos\alpha_1$ and
$Z(v)=z\cos v+rP\sin v$. Absorb the factor $c$ into the
[distance integrand](#short-integrals). Define two means over a trial arc $t$.

```math
\begin{aligned}
D_*(v)&=cD(v)=\sqrt{c^2+e^2 Z(v)^2}\\
M(t)&=\int_0^1 D_*(st)\,ds &
B(t)&=\int_0^1 \frac{ds}{1+D_*(st)}\\
F(t)&=L/M(t) &
\theta&=F(\theta)\\
G&=f r E\,\Delta I_3=e^2 r E\,\theta B(\theta).
\end{aligned}
```

The amplitude of $Z$ is at most one. Thus $|Z Z'|\le1/2$,
$0.979<D_*<1.021$ and $|D_*'|<0.0207$. Integration gives
$|M'|\le0.01035$ and $|B'|<0.003$. Since $L<0.000161$,
$|F'|<2\times10^{-6}$.

A midpoint speed estimate supplies the trial $t$. Require
$0\le t\le0.00017$ and use two Gauss nodes on $[0,t]$ to estimate
both means. The [quadrature bound](#short-integrals) for the mean of
$D$ scales by $c$ for $M$. The bound for the mean of $I_3'$ scales
by $1/(1+c)$ for $B$. Both remainders are below
$1.021\times0.042\times0.001\,t^4<0.001\mu$ for positive $t$.

The following allowances include rounding to nearest in binary64.
Additive underflow is negligible in the stated margins. After the initial
division and quadrant reduction, fewer than 100 successive operations
precede conversion to degrees. With denominators above 0.25 the maximum
input error grows by a factor below 32 per operation, including the
reciprocal. Even $100\times10^{-323}\times32^{100}\times58$ is below
$10^{-160}$.

1. Reduce the bearing modulo $360^\circ$ and both input directions to
   the nearest quadrant in degrees. The residual in radians has magnitude
   below 0.79. Subtraction, the stored $\pi$, division by 180 and
   multiplication cost less than $3.17\mu$ absolute. Use sine through
   degree 17 and cosine through degree 16. Each Taylor tail is below
   $0.03\mu$. In the cosine and sinc polynomials in $x^2$, a term of
   index $j\ge1$ incurs at most $3j+2$ roundings including the coefficient,
   $j$ uses of the rounded square and the Horner operations.
   The sum $\sum_{j\ge1}(3j+2)0.8^{2j}/(2j)!<1.75$ leaves room for
   products of roundoffs. One rounding for the constant term and one
   for the final sine product give errors below $7\mu$ per component.
2. Form $(c\sin\varphi_1,\cos\varphi_1)$ with component errors below
   $(10,7)\mu$. The Euclidean norm changes by at most the norm of the
   errors. Squaring, adding and taking the root cost less than $3\mu$
   more. Thus the norm error is below $16\mu$. Division by the norm,
   above 0.979, gives errors in $z,r,rP$ below $(28,25,34)\mu$.
3. For $0\le v\le0.00017$, use $v(1-v^2/6)$ and $1-v^2/2$. Including
   the Taylor tails $v^5/120$ and $v^4/24$ and the final roundings,
   the errors are at most $2.2\mu v$ and $1.4\mu$. At a quadrature node
   the argument error is below $2\mu t$. Since $|Z'|\le1$, combining
   these bounds with step 2 and $3\mu$ for the dot product gives a height
   error below $34\mu$.
4. The errors in $c^2$ and $e^2$ are below $3.2\mu$ and $0.082\mu$.
   The error in $e^2 Z^2$ is below $(0.082+0.0405\times71)\mu<3\mu$.
   Allow $1.05\mu$ for addition. Dividing by the sum of the roots and
   rounding gives a speed error below $6\mu$. The reciprocal of one
   plus the speed costs at most $[(6+2.03)/1.97^2+0.51]\mu$ including
   the speed error. Averaging and quadrature give errors in $M(t),B(t)$
   below $8\mu,4\mu$ respectively.

Write $q$ for the computed ratio of the rounded $L$ to the estimated
$M(t)$. Then $|q-F(t)|<11\mu q$, allowing $8\mu/0.979$ relative for
the denominator and two rounded divisions. Require the computed
$|q-t|\le2\times10^{-10} q$. The contraction bound gives

```math
|q-\theta|
\le\frac{11\mu q+2\times10^{-6}|q-t|}{1-2\times10^{-6}}
<15\mu q.
```

The last inequality allows rounding of the residual test. In particular,
$9\times10^{-31}<q<0.00017$. Replacing $B(\theta)$ with the estimate
at $t$ costs at most $4\mu+0.003(|t-q|+15\mu q)<5\mu$. In $G$ use
$B<0.506$ and allow four product roundings. The resulting drift error
is below $[0.082\times0.506+0.0405(52\times0.506+5)]\mu q<2\mu q$.

#### Endpoint changes

Use $S=\sin\theta$, $C=\cos\theta$, $n=P S$ and the auxiliary endpoint
$(x,y,z_2)=(rC-zn, E S,zC+rn)$ in the starting meridian frame. Put
$h=\sqrt{x^2+y^2}$. Since $r\ge\cos(75^\circ)/1.021$, $x>0.253$
along the entire arc. Compute $w=h-x=y^2/(h+x)$ to preserve this
small change in horizontal radius. The cross and dot products of
$(cr,z)$ and $(ch,z_2)$ give the latitude change.

```math
\begin{aligned}
V&=c(r z_2-z h)=c(n-z w)\\
H&=c^2 r h+z z_2=C+r w-e^2 r h\\
\Delta\varphi&=\arctan(V/H) &
\Delta\lambda&=\arctan(y/x)-G.
\end{aligned}
```

Here $0\le w<2q^2$, $H>0.95$, $|V|<1.022q$. Both arctangents lie
on the principal branch. The following table bounds absolute errors,
including the arc error. The last column gives the contributions before
rounding up the bound.

| Result | Error bound | Contributions |
| --- | ---: | --- |
| $S,C$ | $17.2\mu q,1.5\mu$ | Step polynomial and $15\mu q$ arc error, scaled by at most $0.00017$ for cosine |
| $n,y$ | $26\mu q$ | $17.2+7$ and one product |
| $x$ | $29\mu$ | $25+1.5+(28+26)q$ and three roundings costing below $2.1\mu$ |
| $h$ | $33\mu$ | $29+26q$ and the norm calculation |
| $w$ | $400\mu q^2$ | $(2\times26+2(33+29))/0.506$ and three roundings on a result below $2q^2$ |
| $V$ | $31\mu q$ | $1.021[26+(400+2\times28)q]$ and below $4\mu q$ for $c$ and rounding |
| $H$ | $7\mu$ | $1.5+(400+2\times25)q^2+0.0405(25+33+2.1)+0.082$ and below $2.1\mu$ for the remaining operations |

Write $X$ for the stored $x$. Dividing $V$ by $H$ costs less than
$(31/0.95+1.022\times7/0.95^2+1.08)\mu q<43\mu q$ including input
errors. Multiplying $y$ by a rounded reciprocal gives an error below
$(29+30/X)\mu q/X$, using $|y|\le(1+15\mu)q$ and allowing two roundings.
Both stored ratios have magnitude below $0.0007$. Arctangent has slope
at most one. At such a ratio $v$, the degree-five series has remainder
at most $|v|^7/7$. Rounding and truncation together cost below
$2.1\mu |v|$ since the nonconstant terms in $\arctan(v)/v$ sum in absolute
value to less than $2\times10^{-7}$.

The ratios are below $1.08q$ and $1.001q/X$ in magnitude respectively.
The drift subtraction costs below $1.03\mu q/X$ in addition to the
drift error. Allow $3.1\mu$ relative for conversion to degrees.
With $U=180\mu q/\pi$, bounds of $56U$ for latitude and
$(40+32/X)U/X$ for longitude cover these errors and rounding of the
bounds.

Add each increment to the stored coordinate with compensation.
Apply [Ziv's test](../CITATIONS.md#numerical-methods) by requiring
the absolute error about the rounded sum, including the residual, to
be strictly less than half the smaller adjacent spacing. Reject zero,
subnormal results and $|\lambda_2|\ge180^\circ$ before wrapping. The
maximum errors in longitude and latitude are $2^{-46}$ and $2^{-47}$
degrees respectively. The [position bound](#requested-accuracy-for-measurements)
is therefore at most $1.05a(\pi/180)(2^{-46}+2^{-47})<3.91\times10^{-16}a$.
A position goal requires a rounded limit divided by $a$ of at least
$4\times10^{-16}$, leaving room for the division error. Any failed
check passes the original inputs to the next solver.

### Normalised walks

For a nonpolar start, screen the binary64 ratio $\operatorname{distance}/a$
against $[10^{-30},0.17]$. On a nonspherical body, take one step for
an estimated ratio up to 0.12 and two equal distance steps above 0.12.
The step count affects accuracy and cost only. Each trial must satisfy
the same arc and error bounds.

For each step let $N$ denote the norm used to convert the starting
latitude to reduced latitude.
Then $N^2 = \cos^2 \varphi_1 + c^2 \sin^2 \varphi_1$. Since
$z_0 = c \sin \varphi_1/N$, $N D(0) = 1$ for either sign of flattening.
Normalise both integrands by the respective initial values. Both corrections now
vanish there, so the error of the binary64 node calculations shrinks
with the arc. Factoring the height difference avoids cancellation.

```math
\begin{gathered}
E = {e'}^2 N^2, \qquad q = \frac{c}{N+c} \\
J_0 = I_3'(0) = (1+c)(1-q) \\
A = r_0^2 - z_0^2, \qquad B = 2z_0r_0 \\
F(v) = z(v)^2 - z_0^2 = \sin v\,(A\sin v + B\cos v) \\
d(v) = N D(v)-1 = \frac{E F(v)}{1+\sqrt{1+E F(v)}} \\
k(v) = \frac{I_3'(v)}{J_0}-1 = -\frac{q d(v)}{1+q d(v)}.
\end{gathered}
```

For physical step length $s_{\mathrm{step}}$, retain the compensated goal
$G = N s_{\mathrm{step}}/(ac)$. Use the midpoint for a first estimate
when the leading limb of $G$ is below 0.0005 and two
Gauss nodes otherwise. Treat the resulting trial arc $t$ as an exact
binary64 number. Require $0 \le t < 0.125$ and choose the quadrature order
at $t$. Only the residual controls the error of the proposal. On a
sphere both the arc and $\Delta I_3$ equal $\operatorname{distance}/a$ directly.

Hats denote leading limbs and $\delta$ denotes absolute error bounds.
Require $\delta z_0 + \delta r_0 \le 4\mu$, $\delta E \le \mu$, $\delta q \le 2\mu$ and an upper bound
$L \le 0.043$ on $|E|$. Widen each mean by

```math
\begin{aligned}
P &= |\hat B| + t\,(\hat z_0^2 + \hat r_0^2) + 10^{-12} \\
M &= (|\hat r_0| + t)\,\delta z_0 + (|\hat z_0| + t)\,\delta r_0 \\
\text{width} &= t\,[L\,(8\mu P + 0.6 M) + 0.4 P\,\delta E] + 1.03 K C_n\,t^{2n}.
\end{aligned}
```

Retain the squared amplitude $\rho^2 = z_0^2 + r_0^2 \le 1$, which can be small
near an equatorial track. Since $|A| \le \rho^2$, forming $A$ from the leading
inputs costs at most $2.01\mu (\hat{z}_0^2 + \hat{r}_0^2)$. The error in either $\rho^2$ or
$B$ from using only the leading input limbs is below $9\mu$.
The floor in $P$ covers these differences and the rounded products,
so $|F(v)| \le v P$ and $|F'(v)| \le 2P$ throughout the trial.

On this interval the sine and cosine errors at a fixed binary64
argument $v$ are below $2.06\mu v$ and $1.17\mu$. The nonconstant sinc and
cosine sums are below 0.00261 and 0.00783 respectively. Apply the
20-unit allowance above, the Taylor tails and the final roundings.

To see how these bounds enter the mean, write the quadrature nodes as
$v_i = t s_i$ with weights $w_i$. Exactness for linear functions gives
$\sum w_i s_i = 1/2$. Positive weights allow averaging absolute errors.
Symmetry also gives $\sum s_i = n/2$ without weights.

1. Node rounding and multiplication cost at most $(.91 + s_i) \mu t$ in
   $v_i$. The bound on $F'$ gives mean error at most $2.82 \mu P t$.
   At a fixed rounded argument $v$, the two partial derivatives of $F$
   in $z_0,r_0$ are $2 \sin v (r_0 \cos v-z_0 \sin v)$ and $2 \sin v z(v)$.
   The linear input error is bounded by $2v M$. The quadratic term
   costs at most $v (\delta z_0^2+\delta r_0^2)$. With the floor in $P$, allow
   $t (1.01 M + .003 \mu P)$ on average.
2. In $A \sin v + B \cos v$, forming the coefficients, rotating and
   summing the two products cost at most $2.02 \mu P$, $2.07 \mu P$ and
   $2.01 \mu P$ respectively. Including the outer sine, multiplication
   and scaling by $\hat{E}$ gives less than $10.2 \mu L P v$. The coefficient
   error adds $1.01 \delta E P v$. Combining with step 1 gives a mean error
   in $E F$ at most $t [L (8.01 \mu P + 1.02 M) + .51 P \delta E]$.
3. The derivative of the square-root correction is below .512.
   Evaluating the quotient for $d$ adds less than $1.5 \mu L P v$,
   since $|d| \le .51 L P v$ and the denominator absorbs less than .51
   of the relative error of the root. For $k$ the partial derivatives
   in $d,q$ are bounded by .52 and $.52 L P v$. Six roundings cost
   less than $6 \mu \times .27 L P v$.

At the nodes, averaging absolute errors with the positive weights
gives at most $t [L (4.9\mu P + 0.53 M) + 0.27 P \delta E]$ for either
correction before summation. Weight errors, products and additions
cost less than $2.5\mu L P t$. The original quadrature remainders scale
by $N$ and $1/J_0$, both below 1.03. Ball widening covers the rounding
of the bound and additive underflow.

With bars denoting means over the trial, form the compensated residual
$R = (t - G) + t \bar d$ and set $h = R/(1+d(t))$. At the endpoint the
error in either correction is at most $t (24\mu L + \delta E) < 0.26\mu$.
Since $|F(t)| \le t \sqrt{A^2+B^2} \le t$, $1+d(t) > 0.997$. Allow
$1.02 \delta R + 6\mu \operatorname{upper}(|R|)$ for the binary64 step, including the rounded
sum and quotient.

Globally $|F'| \le 1$, $1+d > 0.97$, $|d'| < 0.023$, $|k'| < 0.013$
and $|1+k| < 1.03$. The true arc lies within $|R|/0.97$ of the trial.
Taylor's theorem gives an arc remainder below
$0.023 R^2/(2 \times 0.97^3) < 0.015 R^2$. For the normalised drift multiply
this allowance by 1.03 and add $0.013 R^2/(2 \times 0.97^2)$. Thus enclose

```math
\begin{aligned}
\theta &= t - h \pm 0.015 R^2 \\
\Delta I_3 &= J_0\,[t\,(1+\bar k) - h\,(1+k(t)) \pm 0.025 R^2].
\end{aligned}
```

For two steps, let $\theta_1$ be the auxiliary arc at half the requested
distance. Rotate the initial height and rate by the enclosed first arc.
The second step starts with

```math
\begin{gathered}
z_1 = z_0 \cos\theta_1 + r_0 \sin\theta_1, \qquad
r_1 = r_0 \cos\theta_1 - z_0 \sin\theta_1, \\
N_1 = 1 / D(\theta_1) = (1 + {e'}^2 z_1^2)^{-1/2}.
\end{gathered}
```

This rotation preserves $z_1^2+r_1^2 \le 1$ and gives the same height
function with origin shifted by $\theta_1$. The formulas remain valid
at a pole. Carry the first arc's uncertainty through the rotation and
normalisation with [ball arithmetic](#arithmetic-and-angles). Check
the bounds on the new inputs before the second solve. Integrals over
consecutive arcs add, so sum the two angles and the two $\Delta I_3$
enclosures before computing the destination. The initial Clairaut
constant applies to the full drift. No rounded midpoint enters the solve.

For a destination across a pole, measure longitude from
the opposite meridian. Wrap before rounding. For local buffer
construction, require both ends of each coordinate enclosure to round to the
same binary64 value. This protects small offsets from Greenwich that could
otherwise vanish in an addition of 180° or 360°.
For public walks, [test the rounded endpoint](#requested-accuracy-for-measurements)
against the full coordinate enclosures.

### Cartesian chords

Work in Cartesian coordinates scaled by $a$. Put $\nu={e'}^2=c^{-2}-1$
and $D=\operatorname{diag}(1,1,1+\nu)$. The constraint is
$p^\mathsf{T}Dp=1$. With the [prime vertical radius](#metric-and-curvature)
$N$, the position is

```math
p=N(\cos\varphi\cos\lambda,\cos\varphi\sin\lambda,c^2\sin\varphi).
```

For a pair $p,q$ set $\Delta=q-p$, $C=\|\Delta\|$,
$Z=(p_z+q_z)/2$ and $J=\Delta_z/C$. For $0<C\le0.05$ form

```math
A_0=1+\nu J^2,\qquad B_0=1+\nu(1+\nu)Z^2,\qquad
\rho_0=A_0/B_0,\qquad K_0=A_0\rho_0.
```

The [chord calculation](../src/geodesic/chord.rs) uses the following
real-arithmetic estimates. The numerical allowances appear below.

```math
\begin{aligned}
\widehat d &= C+K_0 C^3/24,\\
|d-\widehat d| &\le C^3(4.5|\nu|C+0.7C^2)/24,\\
v &= \Delta+(\rho_0\nu C^2/6)\,\Delta_z\,e_z,\\
\widehat\alpha&=\operatorname{atan2}(v\cdot E_p,v\cdot N_p),\\
|\operatorname{wrap}(\widehat\alpha-\alpha)| &\le 0.1|\nu|C^3
\quad\text{radians}.
\end{aligned}
```

Here $d$ is the shortest distance divided by $a$, $e_z$ is the polar
axis and $E_p,N_p$ are the local unit east and north vectors. The angle
requires both a sufficiently large tangent projection and allowance
for numerical error. A single pair can use a frame with the first
longitude set to zero. A path uses one common frame for all vertices.
An inexpensive screen estimates the squared chord from latitude and
longitude differences before the Cartesian rotations. A rejection
only changes the choice of solver. All domain and accuracy checks
use the Cartesian calculation itself.

#### Distance from curvature

Let $x(s)$ be the unit-speed shortest geodesic from $p$ to $q$,
$T=x'$, and $n$ its outward unit surface normal. The principal radii
$M=c^2N^3$ and $N$ exceed $R=0.96$ for $|f|\le0.02$.
Thus $\|T'\|,\|n'\|\le1/R$. Mapping the short great-circle arc
through $\operatorname{diag}(1,1,c)$ gives
$d\le2\max(1,c)\arcsin(C/(2\min(1,c)))\le1.03C$.
The [injectivity bound](#validating-and-excluding-short-edges)
of $0.96\pi$ guarantees uniqueness here.

Differentiating the surface constraint twice and using normal
acceleration gives

```math
x''=-\rho Dx,\qquad
\rho=\frac{1+\nu T_z^2}{1+\nu(1+\nu)x_z^2},\qquad
K=\|x''\|^2=(1+\nu T_z^2)\rho .
```

Let $K_-,K_+$ be the minimum and maximum squared curvature along
the arc. The identity

```math
d^2-C^2=\frac12\int_0^d\int_0^d
             \|T(s)-T(t)\|^2\,ds\,dt
```

gives upper bound $K_+d^4/12$. For the lower bound, integrate
$T'=-\sqrt K\,n$ between $s$ and $t$ and use
$n(u)\cdot n(v)\ge1-d^2/(2R^2)$. The lower bound is
$K_-(1-d^2/(2R^2))d^4/12$. In particular

```math
1\le d/C\le 1+\frac{1.03^4 C^2}{24R^2}
          \le1+0.052 C^2.
```

Since $\Delta_z/d$ is the mean of $T_z$,
$|T_z-\Delta_z/d|\le d/(2R)$. Therefore
$|T_z^2-J^2|\le d/R+d^2/(12R^2)$. Also
$|x_z-Z|\le d/2$ and $|x_z^2-Z^2|\le1.02d$.
Both denominators in $\rho,\rho_0$ are at least 0.961, and the
numerators are at most 1.042. Substitution gives
$|\rho-\rho_0|\le2.5|\nu|d$ and $|K-K_0|\le4.5|\nu|C$.

For $r=d/C$ the factor converting the bounds on $d^2-C^2$ to
$24(d-C)/C^3$ is $2r^4/(1+r)$. The upper factor is at most
$1+0.21C^2$. The lower factor including normal variation is at least
$1-0.61C^2$. Multiplication by $K_\pm\le1/R^2$ costs less than
$0.7C^2$ in the coefficient. This yields the stated interval.

#### Initial tangent from the chord

Let $b$ be the unit tangent-plane vector perpendicular to the
initial tangent $T(0)$ and $h(s)=b\cdot(x(s)-p)$. As $b\cdot Dp=0$,

```math
h''=-\rho(s)\big(h+\nu b_z(x_z-p_z)\big),\qquad h(0)=h'(0)=0.
```

Put $L=1.09$, an upper bound for $\rho,\rho_0$.
Integrating twice with $|x_z(s)-p_z|\le s$ gives
$\max_{0\le u\le s}|h(u)|\le L|\nu|s^3/(6(1-Ls^2/2))$.
Replace $x_z(s)-p_z$ by $s\Delta_z/d$ and $\rho$ by $\rho_0$.
The resulting leading term in $h(d)$ is
$-\rho_0\nu b_z\Delta_z d^2/6$. The added vertical component in $v$
cancels that term up to the use of $C^2$ for $d^2$.

The scalar linear interpolation error is at most $s(d-s)/(2R)$.
Integrate with weight $d-s$, using the preceding bounds on
$\rho-\rho_0$, $h$, and $d^2-C^2$. The four contributions give

```math
|b\cdot v|\le |\nu|\left[
  \left(\frac{2.5|\nu|}{6}+\frac{L}{24R}\right)d^4+
  \left(\frac{L^2}{120(1-Ld^2/2)}+\frac{L}{72R^2}\right)d^5
\right].
```

The forward component satisfies
$T(0)\cdot v\ge d(1-d^2/(6R^2)-L|\nu|d^2/6)>0.999d$.
The absolute angle error is at most the ratio of the transverse
to the forward component. Using $|\nu|<0.042$ and
$d\le1.00014C$ gives the stated bound. Errors in Cartesian coordinates
contribute a further term inversely proportional to $C$. Very short
directions need the existing cancellation-resistant algorithm.

#### Rounding the chord estimate

Write $\mu=2^{-53}$ for binary64 unit roundoff. The following absolute
bounds allow rounding to nearest. For a single pair rotate the first
meridian to zero, using the high part of the exact longitude difference
at the second point. A path uses a common Cartesian frame.

1. The [degree reduction and polynomials](#distance-and-drift) cost
   at most $7\mu$ per sine or cosine. The low part of the longitude
   difference has magnitude at most $180\mu$ degrees, so the longitude
   functions cost below $11\mu$ including that omission.
2. Form $e^2=f(2-f)$, $c^2=1-e^2$, $\nu=e^2/c^2$. The absolute
   errors are below $(0.082,1.14,0.2)\mu$. For $W=1-e^2\sin^2\varphi$
   the sine errors and two products contribute less than
   $(0.082+0.041(14+2))\mu$ before the subtraction. Thus the
   error in $W$ is below $1.8\mu$. Since $W>0.96$, rounding the
   square root and reciprocal gives error below $5\mu$ in $N$.
3. The horizontal radius costs less than $14\mu$ including its
   product. Each horizontal coordinate then costs less than $28\mu$,
   and the vertical coordinate less than $18\mu$. Subtracting the
   two endpoints costs below $60\mu$ per component including input
   errors, or $105\mu$ in norm. The computed mean height costs
   below $20\mu$.
4. Let $C_*$ be the exact norm of the stored differences. Squaring
   and adding three terms costs at most $4\mu C_*^2$ plus
   $10^{-320}$. Including the square root, the computed norm
   $\widehat C$ differs from $C$ by less than $120\mu$ even
   before screening, since the norm is below 2.1. Require
   $10^{-10}\le\widehat C\le0.05-256\mu$. This places the true
   norm in $(9.99\cdot10^{-11},0.05)$ and gives
   $0.999<C_*/C<1.001$. Additive underflow in the other
   operations fits inside the displayed margins. Even multiplication
   of $10^{-320}$ by $10^{22}$ for a squared chord denominator
   leaves less than $10^{-297}$.
5. Normalising the difference changes its unit vector by at most
   $2(105\mu)/C$. Squaring the vertical component and including
   the rounded squares, sum and division therefore costs below
   $430\mu/C$ for $J^2$. With $|\nu|<0.042$, errors in $A_0$ and
   $B_0$ are below $20\mu/C$ and $6\mu$ respectively. The latter
   includes at most $2(1.02)(20)(0.042)(1.042)\mu$ from mean
   height. Using $B_0>0.961$, $A_0<1.042$ gives bounds
   $24\mu/C$ on $\rho_0$ and $50\mu/C$ on $K_0$.
6. The product of the stored square and norm differs from $C^3$
   by less than $380\mu C^2$. Since $K_0<1.14$, the error in the
   cubic correction including division and multiplication is below
   $22\mu C^2$. The computed centre therefore costs less than
   $122\mu$. Replacing $C,\nu$ in the geometric distance bound
   by the stored quantities costs less than $\mu$ in total.
   The derivatives with respect to $C,|\nu|$ are below $10^{-5}$
   on this range, and the expression has fewer than 16 roundings
   on nonnegative terms with final magnitude below $10^{-7}$.
   Adding $256\mu$ to the computed bound covers all these errors.
   Widen the centre outwards and apply the
   [scaled output test](#requested-accuracy-for-measurements).

#### Checking the proposed bearing

In the initial meridian frame the corrected vector has east component
$\Delta_y$ and north component
$\cos\varphi_1\Delta_z(1+\rho_0\nu C^2/6)-\sin\varphi_1\Delta_x$.
The error in $\rho_0\nu C^2/6$ is below $3\mu$. Indeed the squared
norm costs at most $220\mu C$, the error in $\rho_0$ contributes
less than $24(0.042)\mu C/6$, and the remaining factors and roundings
cost below $\mu$. The east and north components therefore cost less
than $60\mu$ and $130\mu$ respectively.

Use library arctangent only to propose a wrapped bearing $b$ in
degrees. Form the dot and signed cross products of the projected
vector with $(\sin b,\cos b)$ in east and north order. Each product
sum costs below $200\mu$ including the component errors, two
$7\mu$ trigonometric errors on components below 0.051 and three
roundings. A computed dot product at least $0.995\widehat C$
implies a true dot product above $0.99\widehat C$. Hence the
absolute angular discrepancy from the corrected vector is at most
the absolute cross product divided by that lower bound, in radians.

With computed cross product $X$, bound the total angular error
in degrees by

```math
6|\widehat\nu|\,\widehat{C^2}\,\widehat C
+60(|X|+512\mu)/\widehat C.
```

Here $60>(180/\pi)/0.99$ and $6>0.1(180/\pi)$.
The norm and square errors give a relative change below 0.001 in
the cubic factor. An absolute $0.2\mu$ error in $\nu$ costs below
$\mu$ degrees, even on a nearly spherical body. The extra margins
cover rounding the bound. Widen the proposed degrees on the same
unwrapped branch. Apply the [endpoint test](#endpoint-error) with
the chord length enclosure, including the distance correction.
A failed check leaves the original inputs for the
[next eligible solver](algorithms.md#solver-order-for-point-queries).

### Linear limits on short point queries

For `distance` and `walk`, the [short integral solver](../src/geodesic/local.rs)
first tries [binary64 centres](#arithmetic-and-angles) when the
[scaled linear limit](#requested-accuracy-for-measurements) is at least
$10^{-11}$ times the radius mantissa. This screen only selects a
calculation. Distance still requires the same [root, branch and length
bounds](#accepting-an-inverse-solution). For `bearing` and `inverse`,
the short integral solver always uses compensated centres.

To check the trial with binary64 centres, use the
[inverse integral bounds](#rounding-the-inverse-integrals)
with one node below 0.001 radians, two below 0.03 and three otherwise,
using an upper bound on the arc. The coefficient bounds $C_n$ hold
independently of the order selection. Each quadrature remainder in the
integral is bounded by $K C_n\theta^{2n+1}$, below $2\times10^{-12}$
throughout the short-arc range. Include the actual bound for each trial.

For a walk, set $T = \operatorname{distance}/(ac)$. On a sphere the exact
arc and $\Delta I_3$ both equal $T$. Otherwise propose a trial arc $t$
from $NT$ using a midpoint estimate or one Newton step with two Gauss
nodes. Require the initial estimate and trial to lie in $[0, 0.17)$ radians.
Bound the proposal error using the integrals at $t$. Set

```math
R = \Delta I_1(t)-T,\qquad M = \max |R|.
```

Over the whole geodesic $D$ lies between $1$ and $1/c$ since
$D^2=1+(c^{-2}-1)z^2$ and $|z|\le 1$. Thus $1/D$ lies between $1$ and
$c$, and $I_3'=(1+c)/(1+cD)$ lies between $1$ and $(1+c)/2$.
Using $I_1$ as the independent variable gives

```math
\left|\frac{d\theta}{d I_1}-1\right|\le |f| < 0.021,\qquad
\left|\frac{d I_3}{d I_1}-1\right|\le
  \frac{3|f|+f^2}{2}<0.031.
```

Integrating over the mismatch $-R$ encloses the required arc in
$t-R\pm 0.021M$ and the longitude integral in
$\Delta I_3(t)-R\pm 0.031M$. Use both enclosures for the endpoint
rotation and drift. Apply the [final error test](#requested-accuracy-for-measurements)
after scaling, wrapping and rounding. An inconclusive first pass leaves
the original inputs and limit available for the compensated solver.

### Several edges at once

The same estimates apply independently to each edge in a vectorised
calculation. Each lane has a separate angle reduction, series degree,
quadrature order, residual and rounding budget. Converting a ball to
an interval requires finite leading limb, correction and radius. An
inconclusive lane can be recomputed from the original endpoints.

The [regional area integral](../src/geodesic/local/area/regional.rs)
also uses the longitude proposal from the inverse solve. The 4°
coordinate limits and the bounds on trial longitude and squared
half-chord for area remain independent of the limits for length.

### Total length and perimeter

Enclose $\sum_i L_i/a$ across all edges, including closing edges of rings.
This postpones scaling and output rounding until the end. An edge too
small to represent individually can still contribute to the total.

For linear limit $b$ and $n$ edges, use $b/(an)$ to screen
[Cartesian chords](#cartesian-chords). This estimate may round either
way. Only the [scaled output test](#requested-accuracy-for-measurements)
accepts a total. Each chord supplies an interval in units of $a$.
Leave the other edges to the packed or scalar solver. If the mixed
intervals leave a range or accuracy decision open, repeat the pass
with the integral solver for every edge.

For integral estimates the [length accumulator](../src/geodesic/length.rs)
targets a relative radius of $12\varepsilon$ per edge on the first pass.
This leaves room for rounding during summation and scaling.
The target guides refinement only. A small edge can tolerate a wider interval.
For a wider arithmetic type, project each endpoint to binary64 and step
one float outwards to enclose the rounding error. Accumulate lower and
upper bounds separately in input order. The [binary64 sum](../src/numeric/interval.rs)
uses TwoSum to recover each addition residual and rounds the running
correction outwards. This needs constant storage for any number of edges.

If the range or accuracy of the total remains undecided, replay the
edges with both endpoints of each interval in the working precision
throughout the sum. A single edge uses the scalar solver directly.

Squaring the tangent components of a tiny edge can lose some or all of
the significant bits on the fixed-point grid. If the final inverse
fails or yields a loose interval, recompute that edge with the first
pass solver and round the bounds outwards onto the grid. Keep the
tighter enclosure. If no inverse succeeds, a meridian and a parallel
give an upper bound $1.05 (|\Delta\varphi| + |\Delta\lambda|)$ for angles in radians.
If the bound is below 2.9, [uniqueness follows](#validating-and-excluding-short-edges)
and the interval from zero to this bound can stand in for the unresolved
length. The same aggregate test must still pass. Even with a lower
bound of zero, distinct endpoints prove a positive length, so an upper
bound rounding to zero proves underflow.

Before reporting an edge error, check the sum of the preceding edges
for overflow. Lengths are positive, so a proven overflow takes precedence
and an uncertain overflow requires a retry. A prefix that rounds to zero
can still grow.

## Directed area

A simple directed ring selects the surface to the left along the boundary.
Reversing the ring exchanges the two sides. Write $S$ for the total
surface area. A line integral around the boundary determines the selected area
modulo $S$. A reliable sign is essential because a tiny negative value
can select nearly the whole surface.

### Authalic line integral

The [surface metric](#metric-and-curvature) gives the area element
$a^2 w(z) \cos \beta\,d\lambda d\beta = a^2 w(z)\,d\lambda dz$, with $z = \sin \beta$. Integrating
from the equator defines the primitive $H$,

```math
\begin{gathered}
H(z) = \int_0^z \sqrt{c^2 + e^2 t^2}\,dt \\
R^2 = a^2 H(1), \qquad S = 4\pi R^2.
\end{gathered}
```

Keep longitude fixed and map the point to a sphere of radius $R$ at
height $H(z)/H(1)$ in units of $R$. Differentiating this height shows
that the map preserves area. The image of a geodesic need not be a
great circle. Integrate along the actual image. With $u$ now the unit
position on this sphere and $h$ a unit anchor whose antipode avoids the
boundary, the [solid angle formula of Binysh and Alexander](https://arxiv.org/pdf/1805.10358#page=4)
gives the directed sum

```math
B = R^2 \sum \int \frac{h \cdot (u \times du)}{1+h\cdot u}
```

For a north polar anchor the numerator is
$(1-(H(z)/H(1))^2)\,d\lambda$. Cancel the denominator to obtain

```math
\begin{aligned}
B &= a^2 \sum \int (H(1)-H(z))\,d\lambda \\
  &= n\,\frac{S}{2} - a^2 \sum \int H(z)\,d\lambda,
\end{aligned}
```

where $n$ counts net eastward longitude turns as an integer. A south
polar anchor replaces $H(1)$ in the strip integrand by $-H(1)$, changing
the sum by $-n S$. At a polar vertex take a common reference meridian for
both incident edges and include the longitude jump. Use the same anchor
for every ring. For example, an eastward circuit of the equator has
$H(z) = 0$ along every edge. The single longitude turn supplies the entire
northern hemisphere area $S/2$.

For $f = 0$ a triangle fan gives an alternative. For unit vectors
$p,q,r$ the signed solid angle of a triangle is
$2 \operatorname{atan2}(\det(p,q,r), 1+p\cdot q+q\cdot r+r\cdot p)$
([van Oosterom and Strackee](https://doi.org/10.1109/TBME.1983.325207)).
Joining every edge to a common vertex makes the internal edges cancel.
A singular fan or unresolved comparison with half the surface can use
the polar integral.

### Bounded edge integration

Following the separation of angle and correction in
[Karney, section 6](https://arxiv.org/pdf/1109.4448), use the auxiliary
sphere relations $d\alpha = z d\omega$, $d\lambda = w d\omega$ and
$d\omega/d\sigma = \sin \alpha_0 / (1 - z^2)$. Define

```math
\begin{gathered}
x = z^2, \qquad p = \frac{e^2}{c^2} \\
G(x) = \frac{w(z)\,H(z)}{z}, \qquad G(0) = c^2, \qquad G(1) = H(1) \\
K(x) = \frac{G(1)-G(x)}{1-x} \\
-\int H(z)\,d\lambda = -H(1)\,\Delta\alpha + \sin\alpha_0 \int z\,K(z^2)\,d\sigma
\end{gathered}
```

The last equation removes the apparent pole singularity. A longitude
jump on a meridian contributes $-H(\pm1) \Delta\lambda$ at the pole.

Both forward headings of a non-meridional shortest arc lie in the same
east or west half-plane. Reflect both headings east and write the
unrounded tangent components at a common scale as $(E_i,N_i)$. The half-angle identity

```math
\tan\left(\frac{\alpha_1-\alpha_2}{2}\right)
  = \frac{N_2-N_1}{E_1+E_2} = \frac{E_1-E_2}{N_1+N_2}
```

lets one arctangent resolve a small heading change directly. The
first denominator is positive. Use the second form only when the
second denominator has provably larger magnitude. Normalise the sign
of the denominator before division.
Restore the longitude sign after doubling the angle.

For area measurements, the [inverse solver](../src/geodesic/inverse.rs)
and the half-angle arctangent can use [compensated angle evaluation](#compensated-angle-evaluation).
If both floating-point passes are inconclusive, repeat the full
measurement with interval series in binary64 and then double-double.
The interval series can produce a tighter enclosure. A longitude root
can be certified at one precision and remain unresolved at another.
Fixed-point retries can lose a tiny residual from $180^\circ$ longitude
or a small difference between nearly equatorial latitudes.

Differentiate $G$ to obtain $G + 2x(1 + p x) G' = c^2(1 + p x)^2$.
For $G(x) = \sum g_j x^j$ this yields

```math
\begin{gathered}
g_0 = c^2, \qquad g_1 = \frac{2e^2}{3}, \qquad g_2 = -\frac{e^2 p}{15} \\
g_j = -\frac{2(j-1)p\,g_{j-1}}{2j+1}, \qquad j \ge 3
\end{gathered}
```

Recover the primitive as $H(z) = z G(z^2)/w(z)$. For the correction,
each retained $g_j$ with $j \ge 1$ contributes $g_j (1 + x + \cdots + x^{j-1})$ to
$K$. Truncating $G$ at degree $N$ gives the coefficient
$k_j = \sum_{i=j+1}^N g_i$ of $x^j$ in $K$ for $0 \le j < N$.

Since $z = \cos \alpha_0 \sin \sigma$, integration by parts gives the odd moments

```math
\begin{gathered}
P_j = \int z^{2j+1}\,d\sigma, \qquad z' = \cos\beta\cos\alpha \\
(2j+1)P_j = 2j \cos^2\alpha_0\,P_{j-1} + x_1^j z'_1 - x_2^j z'_2
\end{gathered}
```

The term with $P_{j-1}$ vanishes for $j = 0$. Reuse the inverse solver's
enclosures of $\sin\beta_i$ and $\cos\beta_i$ in endpoint order.
Reflection about the far meridian changes the latitude difference
used in the solve but leaves these enclosures unchanged. Evaluate the
odd moments with interval arithmetic. Use degree $N = \lfloor\mathrm{bits}/4\rfloor + 1$.
After degree two the coefficient ratio in magnitude is bounded by
$q = 0.042$ over the whole flattening range. On $0 \le x \le 1$, the tail
of $G$ is at most $|g_N| q/(1-q) < |g_N|$ for nonzero flattening.
For $K$ the omitted terms have bound

```math
|g_N| \sum_{k\ge 1} (N+k)\,q^k \le (N+1)\,|g_N|.
```

The correction integrates $z K(z^2)$. Since
$z(\sigma_1+t) = z_1 \cos t + z'_1 \sin t$, multiply the tail bound by
$\min(1, |z_1| + |z'_1|)$ and by $\pi$ for the maximum auxiliary arc span
before applying $\sin \alpha_0$. All bounds are rounded outwards. The correction
vanishes at zero flattening.

### An established area identity

The divided-difference form of the [area correction](#bounded-edge-integration)
$K$ follows [Karney (2024a), equations (21)–(24)](https://doi.org/10.1007/s00190-023-01813-2).

### Tangent plane area

For a compact validated ring, [project](../src/geodesic/local/area/projection.rs)
orthogonally onto the east and north axes at a nearby point. Work in
units of $a$ and $a^2$. Write $s_0,c_0$ for the sine and cosine of the
centre latitude, $h,L$ for the latitude and wrapped longitude offsets,
and $V(x)=1-\cos x$. With $u=\sin\varphi$, $v=\cos\varphi$ and
$d=\sqrt{1-e^2u^2}$, use

```math
\begin{gathered}
\delta = c_0\sin h - s_0 V(h), \qquad u = s_0+\delta,\qquad
v = c_0\cos h - s_0\sin h \\
X = \frac{v\sin L}{d}, \qquad
Y = \frac{\sin h+s_0 v V(L) - e^2 c_0 \delta
  \left(1+\frac{e^2s_0(u+s_0)}{d_0(d+d_0)}\right)}{d}.
\end{gathered}
```

These follow from the [Cartesian position](#cartesian-chords) by
factoring $u-s_0 d/d_0$ before subtraction. The small differences remain
accurate even on metre-scale rings. Require $|h|,|L|\le0.13$ and use the
[bounded sine and versine](#small-steps-and-interval-series). The two centre
components carry absolute errors of $10^{-15}$ each, covering $7\mu$.
The chosen centre is an exact binary64 point, independent of the
accuracy of the estimated bounding box.

#### Bounding the normal variation

With $n_0$ the centre normal, enclose the largest vertex distance
$Q$ on the unit normal sphere using

```math
|n-n_0|^2 = 2\big(V(h)+c_0 v V(L)\big),\qquad Q^2\le 0.0004.
```

The inverse Gauss map has derivative norm at most the larger
[principal radius](#metric-and-curvature), below $1.05$. Two endpoint
normals are at most $2Q$ apart, so the geodesic length satisfies
$D\le2(1.05)\arcsin Q\le2.11Q$. Along that edge the
[normal acceleration bound](#validating-and-excluding-short-edges)
$|n''|<8$ gives a linear interpolation error at most $D^2$.
Hence $|n-n_0|\le Q+D^2\le R=1.1Q$ on the entire boundary.

The complement of the normal cap is connected. A simple ring therefore
bounds one side inside the cap, of area at most $1.05^2\pi R^2$, less
than half the surface. The cap has $n\cdot n_0\ge1-R^2/2>0$.
Convexity makes projection injective there, since each parallel line
can have only one outward crossing with positive dot product.
The oriented small side gives a representative modulo the surface area,
also for holes.

#### Bounding chord and surface errors

Let $C$ and $\ell$ be the spatial and projected chord lengths.
The endpoint support planes give opposite weak signs for the dot
products of the chord with the endpoint normals. Its component along
$n_0$ therefore has magnitude at most $RC$, so
$C\le\ell/\sqrt{1-R^2}\le1.001\ell$.
Since $C\le D<0.05$, the [chord bound](#distance-from-curvature)
gives $D\le1.03C$.

In arc length $w$, write the projected edge as $q=b+E$, with $b$ the
linear interpolant. Geodesic acceleration is normal and has magnitude
below $1.05$. Thus $|q''|\le1.05R$, giving
$|E(w)|\le1.05R\,w(D-w)/2$. Integration by parts with zero endpoint
errors gives the difference from the oriented chord contribution,

```math
\left|\frac12\int_0^D E\times(q'+b')\,dw\right|
\le\int_0^D |E|\,dw\le\frac{1.05R D^3}{12}<0.10 R\ell^3.
```

Widen the signed shoelace sum by $0.10 R\sum_i\ell_i^3$. The reciprocal
projection Jacobian lies between $1$ and
$(1-R^2/2)^{-1}\le1+0.502 R^2$. Multiply the entire enclosure by this
one-sided interval, centred at $1+0.251 R^2$. Both signs are covered.
Coordinate evaluation, determinants and accumulation carry
[rounding radii](#numerical-bounds). The chord coefficient before
rounding is below $0.097$ and the Jacobian coefficient below $0.501$.
The margins cover rounding of the scalar bounds, including square roots
and cubing. The additive arithmetic allowance covers underflow.

### Small rings in geodetic coordinates

A ring whose vertices satisfy $|\varphi| \le 60^\circ$ and whose spans in latitude
and unwrapped longitude are each at most 0.0004° has zero winding.
Subtract the value of $H$ at the southernmost vertex throughout that
ring. This changes the integral by a constant times $\sum \Delta\lambda = 0$.
The origin may differ between rings.

In this section let $u = \sin \varphi$. Express the same primitive in the
geodetic coordinate as $H(\sin \beta(\varphi))$, abbreviated to $H$ below.
From the metric, $dH/d\varphi = M P$ and $dP/d\varphi = -u M$. Hence
$dH/du = c^2/(1-e^2 u^2)^2$.

Put $L = \Delta\lambda$, $X = \Delta\varphi$ and $r = \operatorname{hypot}(L,X) < 10^{-5}$ in radians.
A meridian contributes zero. Otherwise set $\lambda(t) = \lambda_1+t L$ for
$0 \le t \le 1$. In the following local calculation use $a_1 = u/P$,
$b_1 = \cos \varphi/M$, $U = M \varphi'$ and $V = P L$. Primes denote derivatives in
$t$. By Clairaut's relation, the speed is proportional to $P^2$.
Changing the meridional geodesic equation from arc length to $t$ thus
adds $2(P'/P) U$ to the acceleration. This gives

```math
\begin{gathered}
U' = -a_1(V^2 + 2U^2), \qquad V' = -a_1 U V, \qquad u' = b_1 U \\
H' = P U, \qquad H'' = -u\,(V^2 + 3U^2) = -K.
\end{gathered}
```

Twice integrating by parts gives the mean of $H$ as
$(H_1+H_2)/2 + \int_0^1 t(1-t) K(t)\,dt / 2$. The weight integrates to
$1/12$. Approximate $K$ at the midpoint using $m = (u_1+u_2)/2$,
evaluating $M$ and $P$ as functions of latitude sine. The resulting
edge contribution in units of $a^2$ is

```math
-L\left[\frac{H_1+H_2}{2} + m\,\frac{P(m)^2 L^2 + 3 M(m)^2 X^2}{12}
  \pm 4(L^2 + X^2)^2\right].
```

#### Remainder of the endpoint rule

Linear interpolation in the two angles bounds the shortest length in
units of $a$ by $1.05r$. The latitude stays within $1.1r$ of either
endpoint and $P > 0.47$. The derivative of $P$ in normalised arc length
has magnitude at most one. The ratio of maximum to minimum $P$ is
therefore at most $1 + 1.05r/0.47$. Since speed is proportional to $P^2$,
the maximum speed is at most $1.06r$.

Use $|a_1| < 2$, $|b_1| \le 1.05$, $|d \log M/d\varphi| < 0.065$, $|M_{\varphi\varphi}| < 0.2$,
$|M_u| < 0.14$, $|(P^2)_u| < 2.3$. These follow by differentiating $M$ and $P$
above with $W \ge 0.959$. In particular $|a_1'| \le (1.05/0.47 + 1/0.47^2)1.06r < 7.3r$
and $|b_1'| \le (1+0.065)1.06r/0.96^2 < 1.3r$. The preceding system,
using $|UV| \le (U^2+V^2)/2$, then gives

```math
\begin{aligned}
|U'| &< 4.5r^2 & |V'| &< 1.13r^2 & |u'| &< 1.12r \\
|U''| &< 61r^3 & |V''| &< 17r^3 & |u''| &< 6.2r^2.
\end{aligned}
```

For $A = V^2 + 3U^2$, product differentiation yields $|A| < 3.38r^2$,
$|A'| < 31.1r^3$, $|A''| < 549r^4$ and $|K''| < 650r^4$. Symmetry of the
weight makes the linear term of $K$ vanish, so the error from replacing
$K$ by $K(1/2)$ in the integral is at most $650r^4/480$.

At $t = 1/2$, the midpoint value satisfies $|u_m - m| \le 6.2r^2/8$.
Write an asterisk for evaluation at the midpoint.

```math
|U^* - M(m)\,X| \le \left(\frac{61}{24} + \frac{0.2}{24}
  + \frac{0.14}{8}\right) r^3 < 2.59r^3.
```

The first term compares the midpoint value of $U$ with $\int_0^1 U\,dt$.
The latter integral equals $\int_{\varphi_1}^{\varphi_2} M\,d\varphi$ even for a latitude turn.
The second term is the midpoint error on that integral. The last
uses $|\sin((\varphi_1+\varphi_2)/2) - m| \le X^2/8$. Therefore

```math
\begin{aligned}
&\left|K^* - m\left(P(m)^2 L^2 + 3 M(m)^2 X^2\right)\right| \\
&\quad \le [0.775\cdot3.38 + 2.3\cdot0.775 + 3\cdot2.11\cdot2.59]\,r^4 < 21r^4.
\end{aligned}
```

The total error in the mean is below $(650/480 + 21/12) r^4 < 4r^4$.

For a centred primitive, let $\varphi_0$ be the latitude of the origin and
$\Delta\varphi = \varphi - \varphi_0$. Compute the difference in latitude sines as
$du = \sin(\Delta\varphi) [\cos \varphi_0 - \sin \varphi_0 \sin(\Delta\varphi)/(1 + \cos(\Delta\varphi))]$.
The density $g(u) = c^2/W^2$ has fourth derivative

```math
g^{(4)}(u) = c^2\left[\frac{72(e^2)^2}{W^4}
  + \frac{1152(e^2)^3 u^2}{W^5} + \frac{1920(e^2)^4 u^4}{W^6}\right].
```

The fourth derivative has magnitude below 0.27. Simpson's rule for the mean density
therefore costs at most $0.27 |du|^4 / 2880 < |du|^4 / 1000$. Multiply
by $du$ and propagate the complete interval through the directed sum.

### Short edges in larger boundaries

When the centred sum is unavailable or inconclusive on a nonspherical
body, [choose the formula per edge](../src/geodesic/area.rs). The same
curvature bound applies whenever both endpoint latitudes are within
±60° and the absolute latitude and wrapped longitude differences are
each at most 0.0004°. The diagonal stays below $10^{-5}$ radians even after
allowing for rounding in these screens. Use both parts of the longitude
difference in the integral. Meridians still contribute zero.

The eligible edges need not form a closed path. Use the same equatorial
origin as the general integral on every edge. With geodetic sine
$u = \sin \varphi$, $c = 1 - f$ and $q = f(2 - f) u^2$, integrate the density
$c^2/(1 - q)^2$ from zero to $u$ by expanding in powers of the latitude sine.
The [unshifted primitive](../src/geodesic/local/area.rs) is

```math
H(u) = c^2 u \sum_{k\ge0} \frac{k+1}{2k+1}\,q^k.
```

Since $|q| < 0.03031$, truncating after degree 14 in $q$ leaves less
than $0.03031^{15}/(1 - 0.03031) < 10^{-22}$ inside the sum. Carry this bound,
the curvature remainder and rounding errors into the common directed
sum. All edge methods share the integer longitude turns and polar anchor.

### Regional edges on spheroids

For nonpolar endpoints with spans up to 4° in latitude and wrapped
longitude, the [regional formula](../src/geodesic/local/area/regional.rs)
evaluates the spherical angle directly, avoiding a solve for the
endpoint bearings.
Evaluate both directions eastwards and restore the sign afterwards so
reversal uses the same scalar longitude proposal.

In a mixed boundary above 60° absolute latitude, only compensated area
measurements use this formula. The curvature formula retains
its 60° limit. Orientation and interval series retries retain the
60° limit on both formulas. In particular, a new regional edge must
not suppress a binary64 interval solve needed by another edge near
the opposite meridian. Exact poles use the general polar convention.

For $|\varphi| > 60^\circ$, compute the angular distance to the nearer
pole as $\delta = 90^\circ-|\varphi|$. The subtraction is exact in
binary64 since the operands differ by a factor below two. Evaluate
$\cos\varphi=\sin\delta$ and $\sin\varphi=\operatorname{sign}(\varphi)\cos\delta$
with the [double-double rotation orders](#trigonometric-series). Tighter
endpoint enclosures limit the error in differences of nearly equal
reduced latitude sines on metre-scale rings.

Let $L$ be the target longitude difference in radians, $t$ the trial
auxiliary longitude difference and $\theta$ the auxiliary arc length. Use the
reduced latitudes $\beta_i$, $z = \sin \beta$ and the functions $w, H, G, K$ from
[bounded edge integration](#bounded-edge-integration). With $d_j$ and
$k_j$ the power coefficients of $D_a(z^2) = (1-w(z))/(1-z^2)$ and $K(z^2)$,
the longitude residual and trial area are

```math
\begin{gathered}
m = \frac{z_1+z_2}{2}, \qquad B = \cos\beta_1\cos\beta_2 \\
g_0 = \sin^2\left(\frac{\beta_2-\beta_1}{2}\right), \qquad
g = g_0 + B \sin^2(t/2) = \sin^2(\theta/2) \\
y = \frac{B\sin t}{1-g}, \qquad W_j = \frac{1-g}{\sin\theta}\int z^j\,d\sigma \\
x = \frac{m\sin t}{(1-g_0)(1+\cos t)} \\
F = t - L - y\sum d_j W_{2j} \\
A = -2 H(1) \arctan(x) + y\sum k_j W_{2j+1}.
\end{gathered}
```

The spherical term follows from the [half-angle identity](https://arxiv.org/pdf/1109.4448)
in Karney's equation (64). In fact $x = \tan(\Delta\alpha/2)$ because
$m/(1-g_0) = \sin((\beta_1+\beta_2)/2)/\cos((\beta_2-\beta_1)/2)$.
For nonpolar endpoints and $|t| < \pi$, the horizontal chord avoids the
axis and auxiliary longitude $\omega$ is monotone. Hence
$|\Delta\alpha| = |\int z\,d\omega| \le |t|$, fixing the small branch
even arbitrarily close to a pole. Also
$y W_j = \sin \alpha_0 \int z^j\,d\sigma$. The longitude correction therefore uses the
even moments and the regular area correction the odd moments.

#### Shared moment recurrence

Write $P = z_1$, $Q = z_2$, $n = (Q-P)/2$, $l = 1-g$. At the midpoint
of the arc the height and the derivative with respect to $\sigma$ are $m/\sqrt{l}$ and $n/\sqrt{g}$.
Since $z'' = -z$, the squared amplitude $C = z^2 + {z'}^2 = m^2/l + n^2/g$
is constant. Integrate $(z^{j-1} z')' = (j-1) C z^{j-2} - j z^j$ using the
endpoint derivatives $(Q-P \cos \theta)/\sin \theta$ and $(Q \cos \theta-P)/\sin \theta$.
Combining the boundary terms gives

```math
\begin{gathered}
W_0 = \frac{l\,\theta}{\sin\theta}, \qquad W_1 = m \\
j W_j = (j-1) C W_{j-2} + S_j - \frac{n^2}{g} T_{j-1}, \qquad j \ge 2 \\
S_j = \frac{P^j+Q^j}{2}, \qquad T_j = \frac{Q^j-P^j}{Q-P} \\
S_1 = m, \qquad T_1 = 1 \\
S_j = m S_{j-1} + n^2 T_{j-1}, \qquad T_j = S_{j-1} + m T_{j-1}.
\end{gathered}
```

The last recurrence gives the continuous limit $T_j = j P^{j-1}$ even at
$Q = P$. Require $g > 0$ and form $1-\cos t = \sin^2t/(1+\cos t)$ so
division by a small $g$ does not amplify an absolute cosine error.

#### Regional series bounds

Let $w_i$ and $g_i$ be coefficients of $w$ and $G$ in powers of $z^2$.
Here $g_i$ is a coefficient, independent of the angle variable $g$.
The binomial recurrence is $w_0 = c$, $w_i = w_{i-1} p (3-2i)/(2i)$,
where $p = e^2/c^2$. Each $d_j$ is the sum of $w_i$ for $i > j$ since
$w(1) = 1$. The same suffix sum of $g_i$ gives $k_j$.

After factoring out $p^i$, both coefficient magnitudes decrease for
$i \ge 11$. The recurrences at 11 give upper bounds 0.00817 and 0.00612,
respectively. Also $|W_j| \le (1-g) \theta/\sin \theta = (\theta/2) \cot(\theta/2) \le 1$.
Thus truncating at $N \ge 10$ costs at most
$\sum_{i>N} 0.01 i |p|^i \le 0.02 (N+1) |p|^{N+1}$ for either moment sum
or $H(1)$. Use $N = 10$ for $|p| < 0.007$ and 16 otherwise. The
bound is then below $2 \times 10^{-24}$.

Require $|t| \le 0.075$, $g \le 0.004$ and $|x| \le 0.04$. The series of
$\theta/\sin \theta$ in $g$ starts at one with coefficient ratio $2j/(2j+1)$.
The tail after degree 10 is below $0.004^{11}/(1-0.004) < 5 \times 10^{-27}$.
For $\arctan(x)/x$ through degree seven in $x^2$ the alternating tail
is at most $0.04^{16}/17 < 3 \times 10^{-24}$.

#### Rescaling the trial area

If the trial longitude $L+F$ is positive, the ratio $A/(L+F)$ is
a weighted mean of $-H$. Factoring out the known span $L$ removes
the leading effect of the longitude error. The remaining task is to
bound how much the mean changes with the shape of the arc.

Use the [normalised chord](#uniqueness-of-the-interior-root) with
$v \in [0,1]$, $U = 4v(1-v)$, squared norm $D = 1-g U$ and unnormalised
height $Z = (1-v) z_1+v z_2$. Then $z = Z/\sqrt{D}$ and $P = D-Z^2$ is the
squared horizontal component. Write $\langle\cdot\rangle$ for the mean in $v$.
From $d\omega/dv = B \sin t / P$,

```math
\begin{gathered}
F(t) = t - L - e^2 B\sin t\, C(g) \\
C(g) = \left\langle\frac{1}{D(1+w)}\right\rangle \\
\frac{A}{L+F} = -R(g), \qquad
R(g) = \frac{\langle w H/P\rangle}{\langle w/P\rangle}.
\end{gathered}
```

Write $b_i = \cos\beta_i > 0$, so $B = b_1 b_2$. The horizontal
component can be arbitrarily small near a pole. Its exact square gives

```math
P = ((1-v)b_1-vb_2)^2 + U B\cos^2(t/2) > 0, \qquad
\frac{B U}{P} \le \sec^2(t/2).
```

On $|t| \le 0.08$ the 4° latitude span gives
$|\beta_2-\beta_1| < 1.021 \times .070$ and $g < .003$. Thus $D > .997$,
$|z| < 1$ and $.979 < w < 1.021$. Differentiating the integrand in $C$ gives

```math
C'(g) = \left\langle\frac{U}{D^2(1+w)}
  \left(1-\frac{e^2 z^2}{2w(1+w)}\right)\right\rangle.
```

Consequently $|C| < .52$, $|C'| < .54$, and
$|F'(t)-1| \le .041(.52 + .08^2 \times .54/2) < .022$. For a residual
bound $|F| \le r \le 10^{-6}$ the exact root $t^*$ lies within $r/.978$ of
$t$, inside the interval just analysed. The corresponding arc length is below
$1.021 \times 2 \arcsin \sqrt{.003} < .12$, so the arc is [uniquely shortest](#validating-and-excluding-short-edges).

Let $\nu$ be the probability measure proportional to $w/P$ on the chord.
Differentiating the quotient for $R$ gives

```math
\begin{gathered}
\frac{dR}{dg} = \mathrm{E}_\nu\left[w\,\frac{\partial z}{\partial g}\right]
  + \operatorname{Cov}_\nu\left(H, \frac{\partial \log(w/P)}{\partial g}\right) \\
\frac{\partial z}{\partial g} = \frac{U z}{2D}, \qquad
\frac{\partial \log(w/P)}{\partial g} = U\left[\frac{1}{P} + \frac{e^2 z^2}{2D w^2}\right].
\end{gathered}
```

Bound $B\,dR/dg$ directly. The first integrand times $B$ has magnitude
at most $1.021/(2\times .997) < .513$. The logarithmic derivative is
nonnegative since $P\le D$ and $|e^2|/(2w^2)<1$. After multiplication
by $B$ the derivative is below
$\sec^2(.04) + .041/(2\times .997\times .979^2) < 1.024$.

Since $|z-Z| = |z|(1-\sqrt D) < 1-\sqrt{.997}$ and $H'(z)=w$, the
range of $H$ is below $1.021(1.021\times .070 + 2(1-\sqrt{.997})) < .077$.
The standard deviation is at most half the range, by centring at the
midpoint. Cauchy–Schwarz gives $B|dR/dg| < .513 + .077\times 1.024/4 < .533$.
Finally $dg/dt = B \sin t/2$ and $.533/(2\times .978)<.28$, so

```math
\begin{aligned}
|g(t^*)-g(t)| &\le \frac{B\,(|t|+1.1r)\,r}{2\times 0.978} \\
\left|-L\,R(g(t^*)) - \frac{A L}{L+F}\right| &\le 0.28\,|L|\,(|t|+1.1r)\,r.
\end{aligned}
```

Add this bound to arithmetic and series errors. If a denominator or
other condition cannot be established, use the general integral.

### Adaptive moments on longer arcs

For a whole ring with zero longitude winding the same
[moment recurrence](#shared-moment-recurrence) can cover longer edges.
Compute the reduced latitude once per vertex. Orient each nonmeridional
edge eastwards and require $0<t\le1.599$, $g\le0.199$ and $|F|\le r\le10^{-6}$.
Meridians contribute zero. When the upper bound on $|x|$ exceeds
$0.04$, use the
[verified angle](#trigonometric-series) of $(1,x)$ in the spherical
term. The monotone longitude argument still applies since $t<\pi$.

#### Truncating the shared moments

Keep the full precomputed suffix coefficients through degree $N$,
including $H(1)$. After retaining $k<N$ moment pairs, each original
coefficient of index $i>k$ occurs at most $i-k$ times in the unused
suffixes. For $i\ge2$, the absolute coefficients after removing $p^i$
decrease. The first four bounds for $w_i$ start at $1.02/8$ and have
successive ratios $1/2,5/8,7/10$. For $g_i$ the initial bound is
$1.02^2/15$ with ratios $4/7,6/9,8/11$. Combining these bounds with
$|W_j|\le1$ and $\sum_{j\ge1} j |p|^{j-1}\le(1-.042)^{-2}$ gives a
remainder for each sum of

```math
2\times10^{-24} + b_k |p|^{k+1},\qquad
b_1=.14,\quad b_2=.071,\quad b_3=.044,\quad b_{k\ge4}=.033.
```

The first term is the [full table bound](#regional-series-bounds) and
suffices alone at $k=N$. Four pairs at $|p|\le0.007$ therefore cost
less than $5.55\times10^{-13}$ per sum. Bound $W_0$ separately. Its
series before multiplication by $1-g$ has coefficients at most one.
The remainder in $W_0$ after $n$ terms is at most $g^n$. Stop at the
target or at 26 terms and charge the computed bound in either case.
At most 25 rounded multiplications form the power. The $32\varepsilon$
margin in the upper bound and radius increase covers this rounding.

#### Longitude and area bounds

Use the [rescaling identity](#rescaling-the-trial-area) on the enlarged
domain $|t|\le1.6$, $g\le.2$. Here $D\ge.8$ and $.979<w<1.021$, so

```math
\begin{gathered}
|C| \le \frac{1}{.8(1+.979)} < .632,\qquad
|C'| \le \frac{1+.041/(2\times.979\times1.979)}{.8^2(1+.979)} < .798 \\
F' \ge 1-.041(.632+.798/2)>.957.
\end{gathered}
```

Since $|dg/dt|\le B/2$, a step of $1.05r$ stays in this domain.
The derivative bound brackets the root within $r/.957$ of the trial.
The length is at most $1.021\times2\arcsin\sqrt{.2}<.947$,
well inside the [injectivity radius](#validating-and-excluding-short-edges).

The first term in $B\,dR/dg$ is bounded by $1.021/(2\times.8)<.639$.
The logarithmic derivative multiplied by $B$ is nonnegative and at most
$\sec^2(.8)+.041/(2\times.8\times.979^2)<2.087$.
Since $|dz/d\sigma|\le1$ and $H'=w$, the range of $H$ is below $.947$.
The covariance bound gives $B|dR/dg|<.639+.947\times2.087/4<1.134$.
With $|\sin t|\le\min(1,|t|)$ and $1.134/(2\times.957)<.60$,

```math
\left|-L\,R(g(t^*)) - \frac{A L}{L+F}\right|
\le .60\, |L|\min(1,|t|+1.1r)\,r .
```

Require positive denominators, including $L+F$. The residual includes
all series and arithmetic errors. The scalar longitude proposal can use
an extra Newton step with up to five Gauss nodes on each of four equal chord
intervals. The residual check is independent of this proposal.

### Planning a relative area calculation

For a relative limit $\rho\ge10^{-10}$, [estimate the cost](../src/geodesic/local/area.rs)
before integrating any ring. Exclude poles, nonzero winding, longitude
steps above 89° and latitude steps above 54°. Compute a signed planar
area $A_i$ in radians with unwrapped longitude scaled by the cosine of
the middle latitude. Use the estimated net allowance
$\rho|\sum_i A_i|$ in units of $a^2$. For selected area, skip nonpositive
estimates and cap the allowance at $1.5\times10^{-14}$ to leave room
for the fixed check on the excluded side. Divide by the total absolute
longitude variation to obtain an allowance $b$ per radian.

For each ring compare its share $b\sum |L|$ with the estimated
[projection error](#tangent-plane-area). Use the half-diagonal $q$ of
the estimated box and planar edge lengths $l_j$ to predict
$0.30q^2|A_i|+0.11q\sum_j l_j^3$. Scale longitude by the cosine of the
first vertex latitude for the edge lengths and by the cosine of the
middle latitude for the box. Try projection when this fits,
$q<.025$ and the longitude span is below 14°. Otherwise use the adaptive
moments on nonspherical bodies. Use binary64 centres for $b\ge10^{-13}$
and compensated centres below that threshold. Use the first moment
order meeting the target $.04b$ clipped to $[10^{-22},3\times10^{-7}]$,
or the full order. The same target controls $W_0$ and the additional
Newton step, triggered when $10^{-4}g^5$ exceeds the target.

All estimates affect only the choice of calculation. Sum the actual
enclosures before [selecting the result](#selecting-the-area). Require
a definite sign, magnitude below half the surface and, for selected
area, a positive representative and the excluded-side check. Include
scale conversion and output rounding in the requested limit. Failure
at any stage returns to the existing precision sequence.

### Area precision and retries

The [initial precision](../src/area.rs) is a cost estimate. For a
relative limit $r$, treat $r \le 16\varepsilon$ as strict. For an
absolute limit $b$ and radius $a=m2^e$, compare the scaled allowance
$b2^{-2e}$ with $16\varepsilon m^2$. This avoids overflow in $a^2$.

Start in double-double precision for a strict request on a nonspherical
body if any edge has unequal latitudes in the same open hemisphere,
neither endpoint is a pole and the meridians are neither equal nor
opposite. For an absolute limit, retain binary64 first if every ring
admits the [centred formula](#small-rings-in-geodetic-coordinates).
All other cases start in binary64. An inconclusive first pass tries
the other floating-point precision before the interval series retries.

For a short edge with centre $h+l$ and error radius $d$, form the
binary64 enclosure as $[h,h]+([l,l]+[-d,d])$ with outward rounding.
Accumulate all boundaries before [selecting the area](#selecting-the-area).
Test the selected or signed interval after scaling and output rounding.
A relative bound on the raw sum alone cannot account for cancellation
with a whole surface or for an absolute limit.

An inconclusive centred sum in double-double precision can use the
per-edge formulas. If the mixed sum remains inconclusive, recompute
the boundary with the general integral at the same precision. Fixed-point
passes omit both short formulas to remove the geometric remainder.
Orientation retains the separate $12\varepsilon$ relative screen for
short sums and the double-double accumulation of uncentred short edges.

### Selecting the area

Sum all directed contributions first, including the boundaries of
holes. For a region with boundary, the selected area $A$ is the
representative of the sum modulo $S$ in $(0,S)$. Empty and full
coverage are separate cases. Reduce only when the whole enclosure
lies strictly between adjacent multiples of $S$. Check the excluded
side separately at a fixed relative limit of $16\varepsilon$,
independent of the requested result accuracy. When the magnitude can reach $S/2$, require
both endpoints to round to the same number at the output scale.

Requiring unique rounding for large areas prevents a hole from
increasing the returned area. If scaling a rounded endpoint into the
subnormal range produces a tie, use the original endpoint to decide
which neighbour is closer.

The smaller signed area is $A$ below half and $A-S$ above half. The
orientation test treats values within $8 \varepsilon (S/2)$ of half as a
hemisphere, but the signed area still requires the actual sign of
$D = A-S/2$. If direct comparison is inconclusive, compute $D$
without first rounding either large term.

Let $w$ count signed longitude turns. Sum the nonpolar terms
$-a^2 \int H(z)\,d\lambda$ into $R$. For changes of longitude at a pole, add
$-\operatorname{sign}(\varphi_{\mathrm{pole}}) \Delta\lambda$ in degrees to $J$. A full 360° turn at either pole
contributes half a surface in magnitude. The north anchor therefore gives

```math
D = R + S\,\frac{360(w-1) + J - 720 k}{720}.
```

Remove even multiples of 360° before scaling. A midpoint estimate
proposes the remaining integer $k$. Require the entire interval for
$D$ to lie strictly inside $(-S/2, S/2)$, which proves the representative
is unique. For one eastward circuit with no pole crossings, the
bracket vanishes exactly and the comparison uses the unshifted $R$.

Use symmetry before evaluating the edge integrals. On a validated
shortest arc with opposite endpoint latitudes a half-turn about the
equatorial midpoint exchanges the endpoints and the integral is zero.
Reflection across the equator and reversing traversal each negate an
edge integral. Swapping the latitudes at fixed longitude difference
preserves the integral by reflection in the middle meridian followed by reversal.
Group equivalent edges using the exact latitudes and both parts of the
longitude difference. Cancel opposite contributions before evaluating
the remaining terms.

An exact zero interval for $D$ proves equality. On a sphere the final
retry can also prove that every vertex lies in the same plane through
the centre using [exact great-circle incidence](#incidence-and-coincidence).
A validated simple chain of unique shortest arcs in that plane traces
the full great circle once.

Only at proven equality does the sign of the polar sum choose between
$+S/2$ and $-S/2$. Use the North Pole as anchor unless every vertex
lies strictly south of the equator. Reversal negates the sum. If neither
equality nor a strict sign is established, the comparison is unresolved.

### Equal-latitude edges near a pole

An independent formula is available for a short edge between two
vertices at the same latitude close to one pole. Write $u$ for
physical distance from the rotation axis and $x = (u/a)^2$. The
vertical coordinate is $\pm b \sqrt{1-x}$, so the surface metric is
$F(x)^2 du^2 + u^2\,d\lambda^2$ with $F(x) = \sqrt{(1-e^2 x)/(1-x)}$.
Let $u_0$ be the closest approach to the axis. Set $u = u_0 \sec t$,
where $t$ runs from 0 to $T$ at the vertex. By Clairaut's relation
$u \sin \alpha = u_0$ for increasing longitude, giving $d\lambda = F(x)\,dt$.
The area element is $u F(x) du\,d\lambda$. Integrating from the pole to
the edge and including both halves gives, for $Z < 10^{-5}$,

```math
\begin{gathered}
Z = \frac{\cos^2\varphi}{1 - e^2\sin^2\varphi}, \qquad x(t) = Z \cos^2 T \sec^2 t \\
\frac{|\Delta\lambda|}{2} = \int_0^T F(x(t))\,dt \\
\text{wedge area} = a^2\int_0^T G(x(t))\,dt \\
G(x) = F(x) \int_0^x F(v)\,dv
\end{gathered}
```

Use the longitude sign at the North Pole and the opposite sign at the
South Pole. Assign zero to a meridian through the pole. Integrate the
series through degree $N$ with moments $M_j = \int_0^T x(t)^j\,dt$.
Integration by parts for even powers of the secant gives

```math
\begin{aligned}
M_0 &= T \\
(2j-1)M_j &= Z^j\sin T\cos T + (2j-2)Z\cos^2 T\,M_{j-1}
\end{aligned}
```

Coefficient bounds $|F_j| \le 2$ and $|G_j| \le 4j$ follow by expanding
$F = (1 - e^2 x)(1 - e^2 x)^{-1/2}(1 - x)^{-1/2}$ and multiplying series.
Add tails $2T Z^{N+1}/(1 - Z)$ and $4T (N+1) Z^{N+1}/(1 - Z)^2$
respectively before scaling. Bound the error in $T$ by the angular
residual including the series tail, divided by $1 - 4Z/(1 - Z)^2$. This lower
slope bound follows from $M_j' = Z^j - 2j \tan(T) M_j$ and
$\tan(T) M_j \le Z^{j-1} \tan(T) M_1 \le Z^j$ for $j \ge 1$. Evaluate the area
over the resulting interval for $T$.

## Predicates and constructed geometries

A segment is the finite, unique shortest path between distinct
endpoints. A predicate can decide whether two arcs meet without
constructing the intersection. This distinction matters when the
intersection is extremely close to an endpoint or when a length in
the output unit would overflow.

### Validating and excluding short edges

The injectivity radius is the distance up to which every geodesic
from any point is uniquely shortest. The [principal radius bounds](#metric-and-curvature)
give Gaussian curvature at most $1/0.96^2$ in units of $a$.
On this compact, even-dimensional, positively curved surface,
[Klingenberg's estimate, Abresch and Meyer, theorem 1.5](https://library.slmath.org/books/Book30/files/abresch.pdf#page=5)
gives an injectivity radius of at least $0.96\pi > 2.9$. Thus any path
of length below $2.9$ proves uniqueness of the shortest route between
the endpoints. The path used for the upper bound can be much simpler
than the geodesic.

Interpolate geodetic latitude and unwrapped longitude linearly. An upper
bound on the shortest length is $0.019 \operatorname{hypot}(\Delta\varphi, h \Delta\lambda)$ for angles in
degrees, since $1.05 \pi/180 < 0.019$. Use $h = 1$ across the equator.
In one hemisphere cap $h$ by $0.018 (90 - \min |\varphi|)$, which bounds the
largest cosine. The implementation adds 16 binary64 epsilons. If this
bound reaches 2.9, solve the inverse and check for ambiguity as usual.

For [ring queries](../src/ring.rs) bound each component of the surface
normal along the entire arc. Let $p(s)$ be the unit-speed geodesic,
$v = \operatorname{diag}(1,1,(1-f)^{-2}) p$ and $n = v/|v|$. Then $|p''| < 1.05$,
$|v| \ge 1/1.02$, $|v'| < 1.05$ and $|v''| < 1.05^2$. Differentiating
the normalisation gives

```math
|n''| \le \frac{|v''|}{|v|} + 3\left(\frac{|v'|}{|v|}\right)^2 < 8.
```

Linear interpolation of each component has error at most $8 L^2/8$ for
length bound $L$. Around the midpoint of the endpoint normals take the
smaller of half the component difference plus $L^2$ and $L/1.92$ from
the principal radius bound. Only disjoint boxes can exclude a pair.

Form $(\cos\varphi\cos\lambda,\cos\varphi\sin\lambda,\sin\varphi)$ with
the [direction polynomials](#distance-and-drift). Each sine and cosine
has absolute error at most $7\mu$. Including multiplication, the error
in each product is at most $(1+7\mu)^2(1+\mu)-1 < 16\mu = 8\varepsilon$.
The centre and half difference each cost less than $9\varepsilon$.

The short length bound is below 2.9. For longer candidates a path via
the nearer pole has length at most $1.05\pi$, so $L<3.3$ even after
the track allowance and rounding. Squaring $L$ and adding the half
difference each cost less than $6\varepsilon$. The alternative $L/1.92$
costs less than $2\varepsilon$ including the stored divisor. Taking the
minimum and adding the padding leaves less than $31\varepsilon$ of
combined centre and radius error. A query point adds $8\varepsilon$,
and [public proximity](#proximity) can shift a normal by at most
$64\varepsilon/0.96 < 67\varepsilon$. Computing the gap between
boxes costs less than $5\varepsilon$ in rounding. Padding each radius by
$192\varepsilon$ covers both point and box comparisons.

Near a box face, a change in rounding can expose or hide a precision
failure in the subsequent inverse solve. For gaps within $128\varepsilon$
of zero, repeat the comparison with the original interval midpoints.
Require each interval to lie within $16\varepsilon$ of its midpoint
or disable exclusion. The two estimates then differ by at most
$24\varepsilon$ per endpoint and less than $26\varepsilon$ in the
centre and half difference. The squared length and radius cap are
unchanged. Rounding the chord sum before taking the minimum costs
less than $\varepsilon$ since the cap is below 1.72 and rounding is
monotone. Including both padding additions, the radii differ by less
than $30\varepsilon$. The gap can therefore change by less than
$2(26+30+5)\varepsilon < 128\varepsilon$. The same margin covers
point queries and comparisons against the vertical limits.

### Incidence and coincidence

By Clairaut's relation a non-meridional arc is a graph of latitude
over unwrapped longitude. A unique shortest such arc spans less than
180° by the [opposite-meridian argument](#limits-on-a-shortest-path).
Keep both parts of the longitude difference to detect equality with
180°. For a meridian use latitude intervals, split at a pole if needed.

Compare two graphs at the ends of the common longitude interval.
At each limit one graph supplies a stored endpoint. To compare this
endpoint to the second arc, start at the nearer end in longitude.
The query meridian lies at most 90° away. On this side of the cut
locus the initial heading varies monotonically with target latitude.
Two distinct targets could share a heading only if one geodesic
visited that longitude twice. Thus the sign of the determinant of the
two initial tangent vectors gives the ordering.

Between two distinct common points both arcs must follow the same
unique shortest path. The geodesic equation then forces the same
continuation. Hence a change in strict order gives one crossing and
the same strict order excludes a crossing. Equality at one limit only
gives a touch, and equality at both ends of a positive span gives a
shared interval. If the common interval is a singleton, compare the
positions there directly.

Use identities for shared positions, meridians, the equator and
equatorial midpoints fixed by half-turn symmetry. On a sphere there
is also an [exact coplanarity check](../src/sphere.rs) when a tangent
determinant straddles zero. Every binary64 angle is an integer multiple
of $2^{-1074}$ degrees. Expand the Cartesian determinant in powers of the
corresponding root of unity. There are only 48 terms. By the
[cyclotomic polynomial identities in Conrad, §5](https://kconrad.math.uconn.edu/blurbs/galoistheory/cyclotomic.pdf#page=9),
with $D = 12 \times 2^{1074}$ the minimal polynomial is $\Phi_{30}(x^D)$.
Group exponents by residue modulo $D$ and reduce each group modulo
$\Phi_{30}$. All remainders must vanish to establish coplanarity. Elsewhere
an unresolved determinant requires refinement or a precision error.

### Comparing short graphs and headings

For adjacent geodetic longitude spans $L, R$ around a query and
corresponding auxiliary spans $l, r$, the derivative
$d\lambda/d\omega = \sqrt{1 - e^2 \cos^2\beta}$ lies between 0.9799 and 1.0201. On the auxiliary
great circle, $\tan \beta$ interpolates with sine weights. Since
$\tan \beta = (1-f) \tan \varphi$, the same holds for geodetic latitude. Let
$p$ be the query latitude, $a, b$ the west and east endpoint latitudes.
The sign of the following expression compares the query with the arc.

```math
\begin{aligned}
&\cos^2 p\,[\tan p \sin(l+r) - \tan a \sin r - \tan b \sin l] \\
&\quad = \frac{\sin(p-a)\cos p}{\cos a}\sin r
  + \frac{\sin(p-b)\cos p}{\cos b}\sin l \\
&\qquad - 4\sin p \cos p \sin(l/2)\sin(r/2)\sin((l+r)/2).
\end{aligned}
```

For a span of at most 20° and both latitude differences at most 20°,
bound each term in square degrees. For the first term multiply
$(p-a) R$ by $\cos p / \cos a$ and by
$\operatorname{sinc}(p-a) \operatorname{sinc}(r) r/R$. The latter factor lies between 0.94 and
1.021. The cosine ratio lies between 1 and $(90-|p|)/(90-|a|)$ by
monotonicity of sinc on the polar distances. Apply the same bounds
to the second term. The subtracted term has the sign of $p$, with
magnitude at most $\pi L R (L+R)/(720 \cdot 0.9799^3)$.

Use the wider factors 0.92 and 1.03, and 0.005 for the last coefficient.
The slack exceeds 0.8% of each nonzero term's bound. Rounding in the
products, differences, ratio and final additions costs less than 32
binary64 epsilons times the sum of the magnitudes for normal results.
No nonpolar stored latitude is within $2^{-46}$ degrees of a pole, so even
amplified subnormal errors are below the additional $10^{-200}$ guard.
Only strict separation decides the sign.

#### Bounding the sine weights

For an unresolved comparison, including longer spans, put $T=L+R$ and
$\kappa=|f|/(1-|f|)$. The derivative $d\lambda/d\omega$ lies between
$1$ and $1-f$ in either order. Integrating gives $|l-L|\le\kappa L$,
with the same bound for $r,R$ and $l+r,T$. Require the computed total
span to be at most 176°. Even allowing for rounding,
$l+r < 176.001^\circ/0.9799 < 180^\circ$. The query lies strictly
between the endpoint meridians. Thus $\sin(l+r)>0$.

Multiply the tangent interpolation difference by the positive product
$\cos p\cos a\cos b$ to avoid division near the poles. Define

```math
u = \sin p\cos a\cos b,\qquad
v = \cos p\sin a\cos b,\qquad
w = \cos p\cos a\sin b.
```

The sign sought is that of $u\sin(l+r)-v\sin r-w\sin l$.
Evaluate instead $D=u\sin T-v\sin R-w\sin L$. Since sine is
1-Lipschitz, the absolute change is at most

```math
B=\kappa\bigl(|u|T+|v|R+|w|L\bigr)
```

in radians. Use the leading parts of the exact longitude differences
in degrees for the [direction polynomials](#distance-and-drift).
Discarding the low parts costs at most $\pi\mu$ radians in total.
Adding the leading parts costs less than $4\mu$ more, so each span
sine has absolute error below $15\mu$ including polynomial evaluation.
Each latitude product costs less than
$(1+7\mu)^3(1+\mu)^2-1 < 24\mu$. Each term of $D$ therefore costs
less than $41\mu$, and the two subtractions together less than $6\mu$.

For $B$, the spans have relative error below $3\mu$. Each coefficient
has magnitude at most one and absolute error below $24\mu$. The
nonnegative sum, conversion factor $\pi/180$, computation of $\kappa$
and final products incur fewer than 12 further roundings per term.
Even charging $40\mu$ against the unweighted bound
$2\pi\kappa < 0.129$ costs less than $6\mu$ absolute. Subnormal
rounding contributes less than $10^{-300}$ since no small divisor
occurs. The added $128\varepsilon=256\mu$ covers both calculations
and the rounding of the addition.

Accept only $D>B+128\varepsilon$ or $D<-B-128\varepsilon$.
All other cases use the unrounded tangent test. To preserve precision
errors in the longitude solve and nearly equatorial line frame, also
retain that test for nonzero latitudes or subspans below $10^{-150}$
degrees in magnitude, where conversion or squaring can underflow.

#### Ordering headings

At a nonpolar vertex order outgoing directions clockwise in four groups
starting at north, then eastgoing, south and westgoing. Within one
half-plane compare heights at the far end of the common longitude
interval, reversing the order for westgoing arcs. Two unique shortest
geodesics with a common start cannot meet again without coinciding.
Three distinct directions are in clockwise cyclic order exactly when
there is one descent around the cycle. An unresolved order, tie or polar
vertex goes back to the determinant of the three unit tangents.

### Proximity

Use $\tau = 64 \varepsilon$ in radius units for segment contact and boundary
membership. Proximity does not identify graph vertices. Two points
closer than $\tau$ can still delimit a positive-length shared interval.

Suppose a shortest connector between two disjoint closed arcs meets
both interiors. The connector is perpendicular to both arcs. A parallel
unit normal field along the connector is tangent to the arcs at the endpoints.
Move the ends along those arcs. The geodesic boundary terms in the
second variation vanish, as does the derivative of the parallel field.
What remains is the negative integral of Gaussian curvature, strictly
negative here. This contradicts minimality. Checking
each endpoint against the opposite arc therefore suffices. See
[Petersen and Wilhelm, theorem 2](https://doi.org/10.4153/CMB-2003-013-4).

For a point $Q$ and an arc of length $L$ starting at $A$, set
$t = \min(\operatorname{distance}(A,Q), L)$. By the reverse triangle inequality any
station within $\tau$ of $Q$ lies in $[t-\tau,t+\tau] \cap [0,L]$. Project onto
the Cartesian tangent at $t$ and clamp to this interval. The curvature
is at most $1/0.96$, so the tangent remainder is at most $0.53 \tau^2$.
For a chord of length $d \le \tau$, dividing the vertical coordinate by
$c$ gives a chord on the unit sphere of length at most $d/0.98$.
Mapping the corresponding great-circle arc back gives a surface path
of length at most $1.02 \times 2 \arcsin(d/1.96) < 2\tau$. The same curvature
bound now limits the arc-to-chord difference by $0.53 (2\tau)^2$.
Widen the tangent distance by $4\tau^2$ and refine if the comparison with
$\tau$ remains unresolved.

### Constructing crossings

Once an interior crossing is proved, consider how the two coordinates
can be certified. A binary64 interval has to collapse to a singleton
to round uniquely to binary64. If either edge has both endpoints in
the same open hemisphere, the crossing latitude cannot be fixed to
zero. A shortest arc cannot leave and re-enter that hemisphere, since
reflecting the excursion across the equator would violate uniqueness.
Request the double-double pass immediately in this case. Otherwise
allow the exact equatorial identities to succeed on the first pass.
The required coordinate accuracy is the same in both cases.

For a proven crossing of an equal-latitude arc and the meridian
bisecting the longitude span, reflection swaps the endpoints. The
unique shortest arc therefore meets the meridian at the arc vertex. Check
equality of both parts of the longitude differences and require each
half to be at most 89°. Clairaut gives
$\cos \beta_v = \cos \beta_1 |\sin \alpha_1|$ and
$|\sin \beta_v| = \operatorname{hypot}(\sin \beta_1, \cos \beta_1 \cos \alpha_1)$. Preserve the hemisphere
and require unique rounding. The directions of the meridian and the
graph determine which side the second edge enters.

For a general crossing, seek stations (distances from the respective
starts) where the two Cartesian positions coincide. Propose auxiliary
arc parameters $\sigma$. One line evaluation gives the station $\ell = c \Delta I_1$,
speed $d\ell/d\sigma = c D$ and longitude drift together. Advance a trial
by $\Delta\ell/(d\ell/d\sigma)$, clamped to [0, 1.03 times the normalised edge length]. This
avoids inverting distance at every trial. Keep the Newton inclusion,
projection and ordering in the original physical stations. If the
iteration fails, retry with distance as the trial parameter. Shallow
crossings and intersections close to an endpoint can converge from
only one of the two sequences of trials.

Evaluate Cartesian positions and unit tangents by rotating the auxiliary
great circle, subtracting the longitude drift and multiplying the vertical
coordinate by $1 - f$. This works at the poles. As in
[Karney's geodesic intersections](https://arxiv.org/pdf/2308.00495),
a great-circle approximation helps generate candidates on long arcs.

The derivative of the difference in positions has two columns, the
first tangent and the negative of the second. To obtain a square
system, the [crossing solver](../src/geodesic/topology.rs) keeps the
two rows with the largest estimated absolute determinant. The omitted
coordinates must stay on the same side of zero in the search box,
making the projection injective on that part of the ellipsoid.
Over a box of radius $r$ each component of either tangent varies by at
most $1.05 r$ by the curvature bound. For the projected difference $F$,
trial pair $x$ and box $W$, enclose the Jacobian in $J(W)$. Require
every matrix in that interval to be nonsingular and the Newton image
$x - J(W)^{-1} F(x)$ strictly inside the box and both parent arcs.
The [interval Newton theorem](https://doi.org/10.1137/1.9780898717716.ch8)
then gives a unique zero there. Enclose the new
vertex with the tangent remainder and check coordinate rounding.

### Regions, overlay and buffers

The interior of a simple directed ring lies on the left. For a point off
the boundary, each transverse crossing toggles membership. To determine
the starting side, suppose there are no polar vertices and the unwrapped
longitude span is below 179.999°. Each edge is a graph or meridian and
lies within the strip. The complement of the strip is connected
and occupies more than half the surface, so the side confined to the
strip must be smaller.

Unroll longitudes relative to the first vertex. At a westernmost vertex
compare the outgoing direction with the reverse incoming direction.
The smaller side lies to the left if the outgoing ray comes later
clockwise in the eastern half-plane, including the bounding meridians.
The South Pole is selected exactly for clockwise rings. The
[normal bounds](#validating-and-excluding-short-edges) can place an
edge above or below the query before a direct graph comparison.

From that pole count crossings along the query meridian. Taking a
limit from the east includes each edge's western end, excludes the
eastern end and ignores meridian edges. Outside this case, start
at a vertex. The sector clockwise from the reverse incoming
tangent to the outgoing tangent is inside. A ray hitting another
vertex or following an edge needs a different start or a waypoint.

For several rings, reject crossings and shared arcs. At isolated
contacts both rays of one ring must remain on the same side of the
other. Choose a point on each boundary away from contacts and count
the other directed interiors containing the point. A consistent region requires a common
count $k$. Crossing any edge from right to left increases coverage
from $k$ to $k+1$. Since every face meets a boundary, these two levels
classify every face when there are edges.

An overlay splits edges at all contacts and applies the Boolean
operation on both sides of each fragment. Keep only changes of state,
oriented with the selected side on the left. Compare split stations on
the original arcs when rounded coordinates do not determine the order.
Check membership from both ends, preserve the geodesic branch near the
cut and verify cyclic tangent order at new and affected old junctions.
Changing that order by rounding can exchange a sliver with nearly the
whole surface.

For a buffer, each radial offset has to be a shortest path along the
requested initial heading. This check is independent of how closely
the sampled polygon approximates a circle or corridor.

For radius below $2.9 a$, the exact offset is already the shortest
path by the [cut bound](#validating-and-excluding-short-edges).
Moving both coordinates by at most $10^{-13}$ degrees changes the distance
by at most $1.05 a \cdot 2 \cdot 10^{-13} \pi/180 < 4 \times 10^{-15} a$, well within
$64 \varepsilon a$. Reject an offset rounded back onto the origin. This removes
a second inverse per vertex. For longer offsets check the auxiliary
half-turn limit and the distance to each rounded vertex separately.
On prolate bodies also check the opposite meridian or the first
conjugate point for meridional travel.
