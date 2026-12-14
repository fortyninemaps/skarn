"""Compare spherical-plus-moments area to independent 384-bit integration.

Run from the Skarn root with python-flint. Pass an optional inspector path
to include the Rust centres and radii in the same comparison.
"""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

from flint import arb, ctx

sys.path.insert(0, str(Path.cwd() / "experiments/identities"))
from check_area import edge, nodes

ctx.prec = 384
RAD = arb.pi() / 180
A = 6_378_137
RINGS = {
    "regional": ((-123., 49.), (-121., 49.), (-121., 51.), (-123., 51.)),
    "skew": ((10., 21.2), (12., 22.2), (12.8, 24.4), (10.3, 23.4)),
}
SHAPES = {"wgs84": 1 / 298.257223563, "oblate": .02, "prolate": -.02}


def constants(f, degree):
    c = 1 - arb(f)
    e = 1 - c*c
    p = e / (c*c)
    g = [c*c, 2*e/3, -e*p/15]
    w = [c, c*p/2]
    for j in range(2, degree + 1):
        w.append(w[-1] * (3 - 2*j) * p / (2*j))
        if j > 2:
            g.append(-g[-1] * 2*(j-1) * p / (2*j+1))
    drift = [sum(w[j+1:]) for j in range(degree)]
    area = [sum(g[j+1:]) for j in range(degree)]
    return c, sum(g), drift, area


def frame(lat, c):
    p, q = (arb(lat) * RAD).sin_cos()
    r = (q*q + c*c*p*p).sqrt()
    return c*p/r, q/r


def trial(f, u, v, degree):
    c, h, dk, ak = constants(f, degree)
    p, ch = frame(u[1], c)
    q, ck = frame(v[1], c)
    m = (p+q)/2
    n = (q-p)/2
    g0 = n*n + (ch-ck)*(ch-ck)/4
    lam = (arb(v[0]) - u[0]) * RAD
    if lam == 0:
        return arb(0), arb(0), arb(0)

    def evaluate(t):
        st, ct = t.sin_cos()
        y = ch*ck*st
        b = g0 + ch*ck*(1-ct)/2
        k = 1-b
        r = n*n/b
        amp = m*m/k + r
        w = [(k/b).sqrt() * b.sqrt().asin(), m]
        avg, diff = m, arb(1)
        for j in range(2, 2*degree):
            last = avg
            avg = m*avg + n*n*diff
            w.append(((j-1)*amp*w[-2] + avg - r*diff)/j)
            diff = last + m*diff
        drift = sum(d*term for d, term in zip(dk, w[::2], strict=True))
        coeff = sum(a*term for a, term in zip(ak, w[1::2], strict=True))
        sph = -2*h * (m*st / ((1-g0)*(1+ct))).atan()
        return t - lam - y*drift/k, sph, y*coeff/k

    t = lam
    for _ in range(9):
        res, sph, reg = evaluate(t)
        if abs(res) < arb("1e-86"):
            return sph + reg, sph, reg
        step = arb(2)**-100
        t = (t - res*step / (evaluate(t+step)[0] - res)).mid()
    raise ArithmeticError((f, u, v, t, res))


def inspect(worker, f, edges, refs):
    request = "".join(" ".join(map(str, (f, *a, *b))) + "\n" for a, b in edges)
    data = subprocess.run([worker], text=True, input=request, check=True,
                          capture_output=True).stdout.splitlines()
    errors, widths = [], []
    for (a, b), line, ref in zip(edges, data, refs, strict=True):
        if a[0] == b[0]:
            assert ref == 0
            continue
        hi, lo, radius = map(float, line.split())
        err = (arb(hi) + lo) * A*A - ref
        width = arb(radius) * A*A
        assert abs(err) < width
        errors.append(err)
        widths.append(width)
    return sum(errors), sum(map(abs, errors)), sum(widths)


def measurements(worker):
    high, low = [list(nodes(k)) for k in (22, 16)]
    for label, poly in RINGS.items():
        for shape, f in SHAPES.items():
            edges = list(zip(poly, poly[1:]+poly[:1]))
            refs = [edge(f, u, v, high)[0]*A*A for u, v in edges]
            alt = [edge(f, u, v, low)[0]*A*A for u, v in edges]
            assert all(abs(a-b) < arb("1e-37") for a, b in zip(refs, alt))
            for degree in (4, 6, 8, 10, 12, 14, 16):
                data = [trial(f, u, v, degree) for u, v in edges]
                diffs = [x[0]*A*A-r for x, r in zip(data, refs)]
                target = sum(refs)
                row = dict(ring=label, shape=shape, degree=degree, reference_m2=float(target),
                           signed_error_m2=float(sum(diffs)),
                           absolute_edge_error_sum_m2=float(sum(map(abs, diffs))),
                           relative_error=float(sum(diffs)/target),
                           spherical_part_m2=float(sum(x[1] for x in data)*A*A),
                           regular_part_m2=float(sum(x[2] for x in data)*A*A),
                           tolerance_m2=float(2**-48*target))
                if worker:
                    rust = {"rust_signed_error_m2": "", "rust_edge_l1_m2": "", "rust_radius_m2": ""}
                    if degree == (10 if shape == "wgs84" else 16):
                        rust = dict(zip(rust, map(float, inspect(worker, f, edges, refs)), strict=True))
                    row.update(rust)
                yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("worker", nargs="?", type=Path)
    args = parser.parse_args()
    rows = list(measurements(args.worker))
    writer = csv.DictWriter(sys.stdout, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
