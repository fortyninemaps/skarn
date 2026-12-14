"""Check the proposed short-edge series against the existing odd moments."""

import json
import math
import random

from flint import arb, ctx

ctx.prec = 768
T = 32
ORDERS = 6


def coefficients(f):
    e = arb(f) * (2 - arb(f))
    p = e / (1 - arb(f))**2
    g = [arb(0), e*2/3, -e*p/15]
    for j in range(3, T+1):
        g.append(-g[-1]*p*(2*j-2)/(2*j+1))
    return [sum(g[j+1:]) for j in range(T)], abs(e), abs(p)


def check(shape, arc, phase, spin):
    k, e, q = shape
    h = arb(arc) / 2
    b, c = h.sin_cos()
    amp2 = 1 - arb(spin)**2
    z, r = [v * amp2.sqrt() for v in arb(phase).sin_cos()]
    z1, z2 = z*c - r*b, z*c + r*b
    dz1, dz2 = r*c + z*b, r*c - z*b

    # Reference path. Use the endpoint recurrence in geodesic/area.rs
    # with exactly the same finite G and no series in the arc length.
    moment = reference = arb(0)
    for j, coeff in enumerate(k):
        moment = (2*j*amp2*moment + dz1 - dz2) / (2*j + 1)
        reference += coeff * moment
        dz1 *= z1**2
        dz2 *= z2**2

    # Proposed expansion in B = sin²(arc/2). Absorb the powers of B
    # before forming R² so the endpoint difference never divides by B.
    zmid = (z1+z2)/(2*c)
    z2mid = zmid*zmid
    scale = (z1+z2)*b/c
    w = ((z2-z1)/2)**2
    powers = [arb(1)]
    for _ in range(T):
        powers.append(powers[-1]*z2mid)
    x = 4*q*b*b/(1-q)**2
    partial = arb(0)
    for ell in range(ORDERS):
        terms = arb(0)
        for i in range(ell+1):
            weight = w**i * (-b*b)**(ell-i)
            terms += weight * sum(
                k[j]*powers[j-i] * (math.comb(2*j+1, 2*i)*math.comb(j-i, ell-i))
                for j in range(ell, T)
            )
        partial += scale * terms / (2*ell+1)
        m = ell + 1
        error = abs(reference - partial)
        bound = abs(scale)*e*x**m/(15*(1-q)**2*(2*m+1)*(1-x))
        if z.is_zero():
            assert partial.contains(0) and reference.contains(0)
            yield 0.
        else:
            assert error < bound, (arc, phase, spin, m, error, bound)
            yield float(error/bound)


def main():
    rng = random.Random(7240)
    maxima = [0.] * ORDERS
    count = 0
    for f in [1/298.257223563, -.02, .02, -1e-10, 1e-10]:
        shape = coefficients(f)
        for theta in [2.6e-6, 0.0004, 0.0115, 0.042, 0.125]:
            for i in range(32):
                phase = [0., 1e-12, math.pi/2, -math.pi/2][i] if i < 4 else rng.uniform(-math.pi, math.pi)
                spin = rng.uniform(-1., 1.)
                maxima = list(map(max, maxima, check(shape, theta, phase, spin)))
                count += 1
    print(json.dumps(dict(cases=count, degree=T, max_fraction_of_bound=maxima), indent=2))


if __name__ == "__main__":
    main()
