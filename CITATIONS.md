# Algorithms and references

The [algorithms guide](docs/algorithms.md) explains how Skarn uses these
methods. [Precision and error](docs/precision.md) describes the numerical
checks. [Mathematical foundations](docs/math.md) gives the derivations
and proofs. [ALGO.md](ALGO.md) records experiments and reference calculations.
Each entry below links the relevant step to the Rust implementation.
Rust comments cite sources by author and year where available.
GeographicLib serves as a test reference.

## Geodesics

**Karney (2013).** Charles F. F. Karney, [Algorithms for geodesics](https://doi.org/10.1007/s00190-012-0578-z),
*Journal of Geodesy* 87, 43–55. [Open text](https://arxiv.org/pdf/1109.4448)
and [author's addenda](https://geographiclib.sourceforge.io/geod-addenda.html).

- Equations (5)–(14) define the [line frame](src/geodesic/line.rs)
  and the distance and longitude integrals. Equations (38)–(40) give
  reduced length, geodesic scale and the integral J. The general solver
  evaluates the integrals together using [power moments](src/geodesic/series.rs).
  The [short-arc solver](src/geodesic/local/quadrature.rs) uses I₁ and
  I₃ to bound the arc and longitude drift of a walk.
  [Two-step walks](src/geodesic/local/quadrature.rs) advance height and
  slope in the same auxiliary frame and add the two sets of integrals.
- Equation (27) gives the Jacobi equation for the
  [endpoint error bound](docs/math.md#endpoint-error) used to check
  [rounded bearings and inverse results](src/numeric/mod.rs).
- Equations (15)–(21) supply the sixth-order distance series and its
  reversion for the [initial arc estimate](src/geodesic/line.rs).
  The bounded power moments independently check the distance residual.
- The [inverse solver](src/geodesic/inverse.rs) uses the derivative in
  equation (46), the near-antipodal astroid in §5 and the bracket
  safeguard in addendum 6. Skarn solves for auxiliary longitude.
  Dividing the ellipsoidal derivative by the corresponding spherical derivative
  gives the slope in this variable.
- [Walks by coordinate increments](src/geodesic/short_walk.rs) use the
  line frame and integrands from equations (5)–(14) with two Gauss nodes.
- [Polynomial point queries](src/geodesic/polynomial.rs) integrate the
  same distance and longitude rates in squared auxiliary height. The
  inverse uses equations (38)–(40) and (46) to propose longitude steps.
  The [residual bounds](docs/math.md#polynomial-point-queries) cover
  the walk correction, inverse distance and initial direction.
- Section 6 supplies the area decomposition and pole correction discussed
  below. Skarn uses a separate series expansion and truncation bounds.

**Karney (2024a).** Charles F. F. Karney, [Geodesics on an arbitrary
ellipsoid of revolution](https://doi.org/10.1007/s00190-023-01813-2),
*Journal of Geodesy* 98, article 4. Appendix A.1 lists cases with multiple
shortest geodesics. The [inverse solver](src/geodesic/inverse.rs) checks
these symmetries before returning a unique path. Equations (21)–(24)
give the [divided difference for the area correction](docs/math.md#an-established-area-identity).
The paper's elliptic
integral solver is outside the production implementation.

**Lang.** Urs Lang, [Riemannian and Metric Geometry](https://people.math.ethz.ch/~lang/RG.pdf#page=14),
ETH Zürich lecture notes. The first variation of arc length (Theorem 1.15)
gives the distance correction for the [short](src/geodesic/local.rs)
and [polynomial](src/geodesic/polynomial.rs) inverse calculations
when the trial endpoint moves along a parallel. [Theorem 1.23](https://people.math.ethz.ch/~lang/RG.pdf#page=18)
guarantees a shortest path on a compact connected spheroid.
[Theorem 3.16](https://people.math.ethz.ch/~lang/RG.pdf#page=45) excludes
a conjugate point strictly inside a shortest path. The [inverse branch
argument](docs/math.md#why-the-inverse-root-is-shortest) uses both results.
[Proposition 1.20](https://people.math.ethz.ch/~lang/RG.pdf#page=16)
gives radial and transverse orthogonality and
[Proposition 6.5(1)](https://people.math.ethz.ch/~lang/RG.pdf#page=84)
gives continuity of the cut distance for the
[inverse endpoint test](docs/math.md#endpoint-error).

## Directed area

**Danielsen (1989).** J. Danielsen, [The area under the geodesic](https://doi.org/10.1179/003962689791474267),
*Survey Review* 30, 61–66. The [general](src/geodesic/area.rs) and
[regional](src/geodesic/local/area/regional.rs) formulas use the split
into a spherical excess and an ellipsoidal correction as presented by
Karney (2013), equations (58)–(61). Skarn integrates the correction with
polynomial moments. Regional edges reuse the moments for longitude and
rescale the trial area to the known longitude difference.

**Bessel (1825).** F. W. Bessel, [The calculation of longitude and
latitude from geodesic measurements](https://arxiv.org/pdf/0908.1824#page=7),
§11, translated by C. F. F. Karney and R. E. Deakin.
The [regional formula](src/geodesic/local/area/regional.rs) uses the
half-angle identity in Karney (2013), equation (64), to evaluate the
azimuth difference directly from reduced latitudes and auxiliary longitude.

**Karney (2024b).** Charles F. F. Karney, [On auxiliary latitudes](https://doi.org/10.1080/00396265.2023.2217604),
*Survey Review* 56, 165–180. [Equations (13)–(14)](https://arxiv.org/pdf/2212.05818#page=3)
define the equal-area latitude. In [Skarn's notation](src/geodesic/area.rs)
the sine of this latitude is `H(z)/H(1)`.

**Binysh and Alexander (2018).** Jack Binysh and Gareth P. Alexander,
[Maxwell's theory of solid angle and the construction of knotted fields](https://doi.org/10.1088/1751-8121/aad8c6),
*Journal of Physics A* 51, 385202. Choosing a pole as the direction in
[equation (3)](https://arxiv.org/pdf/1805.10358#page=4) gives the
[anchored area integral](src/geodesic/area.rs). Each full longitude
turn contributes half the surface area with the sign of that pole.

**Van Oosterom and Strackee (1983).** A. van Oosterom and J. Strackee,
[The solid angle of a plane triangle](https://doi.org/10.1109/TBME.1983.325207),
*IEEE Transactions on Biomedical Engineering* 30, 125–126.
The [spherical polygon fan](src/sphere.rs) evaluates the signed solid
angle of each triangle using the determinant and pairwise dot products
of three unit vectors.

## Finite geodesic segments

**Abresch and Meyer (1997).** Uwe Abresch and Wolfgang T. Meyer,
[Injectivity radius estimates and sphere theorems](https://library.slmath.org/books/Book30/files/abresch.pdf#page=5),
*Comparison Geometry*, MSRI Publications 30, Theorem 1.5.
Klingenberg's estimate gives an injectivity radius of at least
`π/√max K` on these spheroids. The curvature bound for Skarn's
flattening range places the cutoff of `2.9 a` used for
[segments](src/segment.rs), [short edge bounds](src/geodesic/length.rs)
and [buffer offsets](src/geodesic/line.rs) inside that radius.
The [Cartesian chord calculation](src/geodesic/chord.rs) uses the
same estimate for uniqueness. The [curvature and tangent bounds](docs/math.md#cartesian-chords)
follow from the ellipsoid constraint and the geodesic equation.

**Petersen and Wilhelm (2003).** Peter Petersen and Frederick Wilhelm,
[On Frankel's theorem](https://doi.org/10.4153/CMB-2003-013-4),
*Canadian Mathematical Bulletin* 46, 130–139. Theorem 2 gives Synge's
second variation formula. Application to a shortest connector
on a positively curved surface justifies checking [endpoint distances](src/segment.rs)
for disjoint segments.

**Karney (2024c), related work.** Charles F. F. Karney, [Geodesic intersections](https://doi.org/10.1061/JSUED2.SUENG-1483),
*Journal of Surveying Engineering* 150, 04024005.
[Appendix A](https://arxiv.org/pdf/2308.00495#page=8) describes a
spherical approximation to an intersection. Skarn intersects tangent
great circles only to initialise the
[crossing solver](src/geodesic/topology.rs). A Cartesian interval Newton
test certifies the crossing.

**Conrad.** Keith Conrad, [Cyclotomic extensions](https://kconrad.math.uconn.edu/blurbs/galoistheory/cyclotomic.pdf#page=9),
§5, especially identity (6). Irreducibility and the substitution rule
for cyclotomic polynomials justify the reduction to Φ₃₀ in Skarn's
[exact great-circle coplanarity test](src/sphere.rs).

## Numerical methods

**Clenshaw (1955).** C. W. Clenshaw, [A note on the summation of Chebyshev
series](https://www.jstor.org/stable/2002068), *Mathematical Tables and
Other Aids to Computation* 9, 118–120. The [direct solver](src/geodesic/line.rs)
uses the backward recurrence to sum both sine series in the arc estimate.

**Ogita et al. (2005).** Takeshi Ogita, Siegfried M. Rump and Shin'ichi
Oishi, [Accurate sum and dot product](https://doi.org/10.1137/030601818),
*SIAM Journal on Scientific Computing* 26, 1955–1988.
Algorithms 3.1 and 3.5 give Knuth's TwoSum and TwoProductFMA.
Skarn uses the residuals in [interval arithmetic](src/numeric/interval.rs),
[total lengths and perimeters](src/geodesic/length.rs),
[double-double arithmetic](src/numeric/double.rs),
[walk endpoints](src/geodesic/short_walk.rs) and
[error propagation](src/numeric/ball.rs).

**Rump (2010).** Siegfried M. Rump, [Verification methods: Rigorous
results using floating-point arithmetic](https://doi.org/10.1017/S096249291000005X),
*Acta Numerica* 19, 287–449. Algorithm 3.3 gives Dekker's FastTwoSum.
FastTwoSum renormalises the [double-double result](src/numeric/double.rs)
when the leading term dominates the correction.

**Shewchuk (1997).** Jonathan Richard Shewchuk, [Adaptive precision
floating-point arithmetic and fast robust geometric predicates](https://www.cs.cmu.edu/~quake/robust.html),
*Discrete & Computational Geometry* 18, 305–363. The adaptive strategy
informs [precision retries](src/numeric/mod.rs). Skarn uses interval
enclosures and can report an unresolved decision.

**Moore et al. (2009).** Ramon E. Moore, R. Baker Kearfott and Michael J.
Cloud, *Introduction to Interval Analysis*, SIAM,
[chapter 8, Interval Newton methods](https://doi.org/10.1137/1.9780898717716.ch8).
The [inverse solver](src/geodesic/inverse.rs) encloses a scalar root.
The [crossing solver](src/geodesic/topology.rs) tests inclusion in a
box of two distance parameters.

**Ziv (1991).** Abraham Ziv, [Fast evaluation of elementary mathematical
functions with correctly rounded last bit](https://doi.org/10.1145/114697.116813),
*ACM Transactions on Mathematical Software* 17, 410–423.
[Walks by increments](src/geodesic/short_walk.rs),
[short walks](src/geodesic/local.rs) and [constructed crossings](src/geodesic/topology.rs)
test whether both ends of an enclosure round to the same coordinate.
Accuracy criteria vary by output.

**DLMF.** NIST, [Digital Library of Mathematical Functions, §3.5(v)](https://dlmf.nist.gov/3.5#v),
equations (3.5.19)–(3.5.21). The [short-arc quadrature](src/geodesic/local/quadrature.rs)
uses Gauss–Legendre rules on the unit interval.
[Walks by increments](src/geodesic/short_walk.rs) use two nodes.
The remainder formula supplies the polynomial norm factor. Skarn bounds
derivatives and rounding separately for each integrand.
