"""Check short geodesic areas using a separate 384-bit integration.

Run from the repository root with the Rust benchmark timer as the first
argument. Requires python-flint. Quadrature error is checked numerically.
"""

import json
from pathlib import Path
import random
import subprocess
import sys

from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "benchmarks"))
from cases import Case

ctx.prec = 384
RAD = arb.pi() / 180
A = 6_378_137


def nodes(n):
    for j in range(n):
        x, w = arb.legendre_p_root(n, j, weight=True)
        yield (1 + x) / 2, w / 2


def samples(n):
    rng = random.Random(9027)
    flattenings = (1 / 298.257223563, -.02, 0., .02, 1e-11, -1e-11)
    for name, d in [("exhausted", 1e-15), ("resolved", 1e-14)]:
        yield Case("small", name, "area", ((0., 0.), (d, 0.), (0., d)))
    for i in range(n):
        x = rng.choice((179.99999999, -179.99999999, 0., 74.))
        y = rng.choice((-59.999, -.001, 0., 49., 59.999, rng.uniform(-59, 59)))
        d = rng.choice((1.95e-4, 2**-13, 2**-40, 10**rng.uniform(-11, -4)))
        shape = (A, flattenings[i % len(flattenings)])
        if i % 4 == 0:
            poly = [(x, y), (x+d, y), (x+d, y+d), (x, y+d)]
        elif i % 4 == 1:
            poly = [(x, y), (x+d, y+d), (x-d, y+.5*d)]
        elif i % 4 == 2:
            poly = [(x, y), (x+d, y), (x-d, y+d)]
        else:
            poly = [(x, y), (x+d, y+rng.uniform(-.3, .3)*d),
                    (x+.8*d, y+d), (x-.1*d, y+.9*d)]
        if i % 3 == 1:
            poly = poly[:1] + poly[:0:-1]
        yield Case("small", str(i), "signed_area", tuple(poly), shape=shape)


def edge(f, a, b, rule):
    """Integrate the authalic primitive against longitude on the auxiliary arc."""
    c = 1 - arb(f)
    e = 1 - c*c
    # Keep the input lift across the date line, before normalisation by Skarn.
    lon = (arb(b[0]) - a[0]) * RAD
    if lon == 0:
        return arb(0), 0.
    lat = (arb(b[1]) - a[1]) * RAD

    def frame(latitude):
        sn, co = (arb(latitude) * RAD).sin_cos()
        norm = (co*co + c*c*sn*sn).sqrt()
        return sn, c*sn/norm, co/norm

    u, p, h = frame(a[1])
    v, q, k = frame(b[1])

    def primitive(z):
        if not f:
            return z
        speed = (c*c + e*z*z).sqrt()
        root = abs(e).sqrt()
        y = root*z/c
        angle = y.asinh() if f > 0 else y.asin()
        return (z*speed + c*c*angle/root) / 2

    def step(t):
        sn, co = t.sin_cos()
        east, north = k*sn, h*q - p*k*co
        sine = (east*east + north*north).sqrt()
        theta = arb.atan2(sine, p*q + h*k*co)
        spin = h*east/sine
        rate = h*north/sine
        terms = []
        for node, weight in rule:
            s1, c1 = (theta*node).sin_cos()
            z = p*c1 + rate*s1
            speed = (c*c + e*z*z).sqrt()
            terms.append((z, weight*speed/(1-z*z)))
        actual = spin*theta * sum(w for _, w in terms)
        return actual - lon, spin*theta, terms

    # Solve for auxiliary longitude using a numerical derivative.
    t = lon
    dh = lon * arb(2)**-100
    for _ in range(9):
        residual, factor, terms = step(t)
        if abs(residual) < abs(lon)*arb("1e-88"):
            break
        t = (t - residual*dh/(step(t+dh)[0] - residual)).mid()
    else:
        raise ArithmeticError((f, a, b, t, residual))
    area = -factor * sum(w*primitive(z) for z, w in terms)

    # Separately compare the local formula in area.md at high precision.
    m = (u+v)/2
    w = 1 - e*m*m
    bend = m*((1-m*m)/w * lon**2 + 3*c**4/w**3 * lat**2)/12
    approx = (primitive(p) + primitive(q))/2 + bend
    ratio = abs(-area/lon - approx) / (4*(lat**2 + lon**2)**2)
    assert ratio < 1, (f, a, b, ratio)
    return area, float(ratio)


def check(binary, n):
    cases = list(samples(n))
    out = subprocess.run([binary, "0", "0"], text=True, capture_output=True, check=True,
                         input="".join(c.wire() + "\n" for c in cases))
    results = [line.split("\t")[0] for line in out.stdout.splitlines()]
    assert len(results) == len(cases)
    rules = [list(nodes(order)) for order in (8, 12)]
    max_error = max_ratio = 0.
    for case, value in zip(cases, results):
        areas = []
        for rule in rules:
            total = arb(0)
            for a, b in zip(case.a, case.a[1:] + case.a[:1]):
                term, ratio = edge(case.shape[1], a, b, rule)
                max_ratio = max(max_ratio, ratio)
                total += term
            areas.append(total * A*A)
        ref = areas[-1]
        assert abs(areas[0]/ref - 1) < arb("1e-50"), (case, areas)
        error = abs(float(value)/ref - 1)
        assert error < 16*arb(2)**-52, (case, value, ref, error)
        max_error = max(max_error, float(error))
        if case.name == "exhausted":
            tiny = ref.str(32)
    return dict(rings=len(results), max_relative=max_error,
                max_mean_bound_fraction=max_ratio, tiny=tiny)


if __name__ == "__main__":
    print(json.dumps(check(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 500),
                     indent=2))
