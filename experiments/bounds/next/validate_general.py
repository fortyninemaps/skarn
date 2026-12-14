"""Check binary64 slope certificates against 380-bit elliptic integrals.

Run from the repository root with python-flint 0.8.0 and a worker built
after applying general.patch, optionally proposal.patch, then trace.patch.
The elliptic Newton iteration and slope differences are numerical checks.
They do not establish branch uniqueness or replace the analytical proof.
"""
import json
import math
from pathlib import Path
import random
import subprocess
import sys

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[2] / "benchmarks"), str(HERE.parent)]
from cases import Case
import check as ref

ctx.prec = 380
ref.RAD = arb.pi() / 180
A = 6_378_137


def far_pairs(n=6000):
    rng = random.Random(4096)
    shapes = [1 / 298.257223563, -0.02, 0.02, 1e-11, -1e-11]
    for i in range(n):
        x = rng.uniform(-89.9, 89.9)
        f = shapes[i % len(shapes)]
        if i % 4 == 0:
            z = rng.uniform(-89.9, 89.9)
            lon = rng.uniform(90, 180)
        elif i % 4 == 1:
            lon = 180 - 10 ** rng.uniform(-10, 0.7)
            z = -x + 10 ** rng.uniform(-11, -1)
        elif i % 4 == 2:
            gap = abs(180 * f * math.cos(math.radians(x)))
            lon = 180 - max(1e-11, gap * (1 + rng.uniform(-0.1, 0.1)))
            z = -x - 10 ** rng.uniform(-11, -1)
        else:
            z = -x
            lon = 180 - rng.uniform(1e-11, 10)
        yield Case("large", str(i), "inverse", ((0., x), (lon, z)), shape=(A, f))


def verify(pair, trace, result):
    (_, y), (lon, end_y) = pair.a
    c = 1 - arb(pair.shape[1])
    p, u = start = ref.frame(y, c)
    q, v = ref.frame(end_y, c)
    _, at = ref.inverse_problem(dict(x=0., y=y, end_x=lon, end_y=end_y), c, start)
    _, x, reflected, *values = trace.split()
    assert reflected == "true"
    ends = list(map(float, values))
    boxes = list(zip(ends[::2], ends[1::2]))

    def check(index, value):
        a, b = boxes[index]
        assert a <= value <= b, (pair.name, index, a, value, b)

    h = arb(2)**-125
    def slope(t):
        return (at(t+h)[0] - at(t-h)[0]) / (2*h)

    # The reflected chart measures x from the opposite meridian.
    t = (arb.pi() - arb(float(x))).mid()
    f, length, _, s, spin = at(t)
    derivative = slope(t)
    for i, value in enumerate((-f, derivative, s, spin, length), 6):
        check(i, value)

    for _ in range(10):
        t = (t - f / derivative).mid()
        f, length, alpha, s, _ = at(t)
        if abs(f) < s * arb("1e-40"):
            break
        derivative = slope(t)
    else:
        raise ArithmeticError(pair.name)
    sn, cs = t.sin_cos()
    for i, value in enumerate((arb.pi()-t, length, v*sn, u*q-p*v*cs, u*sn, u*q*cs-p*v)):
        check(i, value)
    dist, ang = map(float, result.split(","))
    de = abs(dist / (A*length) - 1)
    ae = abs(ang - alpha/ref.RAD)
    assert de < 32 * arb(2)**-53 and ae < 1e-13, (pair.name, de, ae)
    return float(de), float(ae)


def validate(binary, baseline, n=6000):
    pairs = list(far_pairs(n))
    out = subprocess.run([binary, "0", "0"], text=True, check=True, capture_output=True,
                         input="".join(pair.wire() + "\n" for pair in pairs))
    results = [line.split("\t")[0] for line in out.stdout.splitlines()]
    base = subprocess.run([baseline, "0", "0"], text=True, check=True, capture_output=True,
                          input="".join(pair.wire() + "\n" for pair in pairs))
    control = [line.split("\t")[0] for line in base.stdout.splitlines()]
    assert len(results) == len(control) == n
    assert all((a == "ambiguous") == (b == "ambiguous") for a, b in zip(results, control))
    checked = set()
    max_distance = max_bearing = 0.
    for line in out.stderr.splitlines():
        if line.startswith("idx "):
            idx = int(line.split()[1])
        elif line.startswith("cert "):
            assert idx not in checked
            de, ae = verify(pairs[idx], line, results[idx])
            checked.add(idx)
            max_distance, max_bearing = max(max_distance, de), max(max_bearing, ae)
    assert all(i in checked or s == "ambiguous" for i, s in enumerate(results))
    return dict(pairs=n, checked=len(checked), ambiguous=results.count("ambiguous"),
                changed=sum(a != b for a, b in zip(results, control)),
                max_distance_relative=max_distance, max_bearing_deg=max_bearing)


if __name__ == "__main__":
    print(json.dumps(validate(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 6000)))
