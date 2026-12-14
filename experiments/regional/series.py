"""Taylor area in geodetic longitude, checked against auxiliary arc integration.

Run from the repository root with python-flint 0.8.0. Optional integer N
adds N seeded skewed edges to the six main rings.
"""
import json
import sys
from pathlib import Path
import random

sys.path.insert(0, str(Path.cwd()/"experiments/identities"))
from check_area import A, RAD, arb, edge, nodes

BOX = ((-123., 49.), (-121., 49.), (-121., 51.), (-123., 51.))
SKEW = ((10., 21.2), (12., 22.2), (12.8, 24.4), (10.3, 23.4))
SHAPES = (1/298.257223563, -.02, .02)
ORDER = 22
RULES = [list(nodes(n)) for n in (22, 32)]


def convolve(a, b, i):
    return sum((a[j]*b[i-j] for j in range(i+1)), arb(0))


def force(c2, ell2, m, n, N):
    """Compute Taylor coefficients of tan(phi), 1+y^2, (1+y^2)^2."""
    e = 1-c2
    q = e/c2
    C = ell2*m*m+n*n*c2*(1+m*m)/(1+c2*m*m)
    b = q*(C+ell2)
    y = [m, n]
    x = []
    xx = []
    h = []
    for j in range(N+1):
        x.append(convolve(y, y, j)+int(j == 0))
        xx.append(convolve(x, x, j))
        h.append((y[j]-sum((h[j-i]*xx[i] for i in range(1, j+1)), arb(0)))/xx[0])
        y.append(-(ell2*y[j]+b*h[j])/((j+1)*(j+2)))
    return C, y, x, xx


def curvature(c2, ell2, C, y, x, xx, N):
    """K=-H_tt. V J'=-B' J for J=1/sqrt(x)/(e+c^2 x)^2."""
    e = 1-c2
    v = [c2*b+e*a for a, b in zip(x, xx)]
    B = [5*c2*b/4+e*a/2 for a, b in zip(x, xx)]
    J = [1/(x[0].sqrt()*(e+c2*x[0])**2)]
    for j in range(1, N+1):
        J.append(-sum(((i*B[i]+(j-i)*v[i])*J[j-i] for i in range(1, j+1)), arb(0))/(j*v[0]))
    num = [(ell2+3*c2*C+2*c2*ell2)*y[j]-2*c2*ell2*convolve(y, x, j) for j in range(N+1)]
    return [convolve(num, J, j)/((j+1)*(j+3)) for j in range(0, N+1, 2)]


def majorants(c2, ell2, C, m, n, N):
    """Simple bounds for the ODE tails, no floating-point evaluation allowance."""
    h = (1+m*m).sqrt()
    q = abs((1-c2)/c2)
    best = None
    for hundredths in range(20, 81, 5):
        B = arb(hundredths)/100
        Y = abs(m)+h*B
        X = (1-B)**2*h*h
        D = c2*((1/c2+m*m).sqrt()-B*h)**2
        M = Y*(ell2+q*(C+ell2)/X**2)
        K = Y*(ell2+3*c2*C+2*c2*ell2*Y**2)/(X.sqrt()*D**2)
        R = 2*h*B/(abs(n)+(n*n+2*M*h*B).sqrt())
        R = arb(int(float(R)*100-1))/100
        if not (R > 1 and R*abs(n)+R*R*M/2 < B*h):
            continue
        tail = K/R**(N+2)/((N+3)*(N+5))/(1-1/R**2)
        end = M/R**(N+1)/((N+2)*(N+3))/(1-1/R)
        full = tail+end/2
        if best is None or full < best[0]:
            best = (full, tail, end, R)
    if best is None:
        raise ArithmeticError('No radius')
    return best


def evaluate(f, p1, p2, orders):
    assert abs(f) <= .02 and max(abs(p1[1]), abs(p2[1])) <= 60
    assert abs(arb(p2[1])-p1[1])*RAD <= arb('0.05')
    l = (arb(p2[0])-p1[0])*RAD/2
    assert 2*abs(l) <= arb('0.05')
    if l == 0:
        return [(arb(0), arb(0), arb(0), arb(0), arb(0)) for _ in orders], arb(0)
    c = 1-arb(f)
    c2 = c*c
    e = 1-c2

    def endpoint(phi):
        a = (arb(phi)*RAD)
        u = a.sin()
        if not f:
            return a.tan(), u
        k = abs(e).sqrt()
        z = k*u
        h = (z.atanh() if f > 0 else z.atan())/k
        return a.tan(), c2*(u/(1-e*u*u)+h)/2

    y0, H0 = endpoint(p1[1])
    y1, H1 = endpoint(p2[1])
    a = (y0+y1)/2
    b = (y1-y0)/2
    m, n = a, b
    for _ in range(15):
        C, y, x, xx = force(c2, l*l, m, n, ORDER)
        m = (a-sum(y[2::2])).mid()
        n = (b-sum(y[3::2])).mid()
    C, y, x, xx = force(c2, l*l, m, n, ORDER)
    assert abs(m) <= arb('1.75') and abs(n) <= arb('0.11')
    K = curvature(c2, l*l, C, y, x, xx, ORDER)
    low, ref = [edge(f, p1, p2, rule)[0] for rule in RULES]
    assert abs(low-ref) < arb('1e-46'), (f, p1, p2, abs(low-ref))
    results = []
    for N in orders:
        approx = -2*l*((H0+H1)/2+sum(K[:1+N//2]))
        err = (approx-ref)*A*A
        bound, tail, end, R = majorants(c2, l*l, C, m, n, N)
        # The tail for y starts after degree N+2. Compare those
        # finite Taylor endpoints to the supplied boundary data.
        E = abs(sum(y[:N+3:2])-a)+abs(sum(y[1:N+3:2])-b)
        certified = 2*abs(l)*(bound+E/2)*A*A
        assert abs(err) < certified, (f, p1, p2, N, err, certified)
        results.append((err, certified, tail, end, R))
    return results, ref*A*A


def samples(extra):
    g = random.Random(13570)
    for i in range(extra):
        lat = g.uniform(-60., 60.)
        lat2 = g.uniform(max(-60., lat-2.8), min(60., lat+2.8))
        if i % 6 == 0:
            lat = g.choice([-60., 60.])
            lat2 = lat*(1-2.8/60.)
        lon = g.choice([2.8, -2.8, g.uniform(-2.8, 2.8), 1e-8])
        f = g.choice((*SHAPES, 0., g.uniform(-.02, .02)))
        yield f, (0., lat), (lon, lat2)


def main(extra=0):
    orders = [2, 4, 6, 8, 10, 12, 14, 16, 18, 20]
    data = []
    for name, points in [('box', BOX), ('skew', SKEW)]:
        for f in SHAPES:
            values = [evaluate(f, p, q, orders) for p, q in zip(points, points[1:]+points[:1])]
            ref = sum(v for _, v in values)
            x = dict(name=name, f=f, reference=float(ref),
                     goal=float(16*arb(2)**-52*abs(ref)), orders=[])
            for j, N in enumerate(orders):
                errs = [v[j][0] for v, _ in values]
                bound = sum(v[j][1] for v, _ in values)
                x['orders'].append(dict(order=N, signed=float(sum(errs)),
                                        unsigned=float(sum(map(abs, errs))), bound=float(bound)))
            data.append(x)
    if extra:
        ranges = {n: dict(max_error=0., max_bound=0., max_fraction=0., min_R=1e9) for n in orders}
        for f, a, b in samples(extra):
            r, _ = evaluate(f, a, b, orders)
            for n, (err, bound, _, _, R) in zip(orders, r):
                d = ranges[n]
                d["max_error"] = max(d["max_error"], float(abs(err)))
                d["max_bound"] = max(d["max_bound"], float(bound))
                d["max_fraction"] = max(d["max_fraction"], float(abs(err)/bound))
                d["min_R"] = min(d["min_R"], float(R))
    print(json.dumps(dict(rings=data, additional_edges=extra,
                          extremes=ranges if extra else None), indent=2))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
