"""Inspect raw Rust bounds and compare full calls to independent quadrature."""
import argparse
from collections import Counter
import json
from functools import lru_cache
from pathlib import Path
import random
import subprocess
import sys

from measure import inputs
from cases import EARTH, cases
from report import equivalent, numbers, status
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "identities"))
from check_area import RAD, arb, edge, nodes

RULES = [list(nodes(n)) for n in (12, 20)]
VARIANTS = {
    "regional": "audit",
    "uniform": "audit_fixed",
    "refined": "audit_refined",
    "moments": "audit_moments",
    "projected": "audit_projected",
    "scaled": "audit_scaled",
    "stable": "audit_stable",
}


@lru_cache(maxsize=16000)
def reference(f, a, b):
    # Different parameter, numerical inverse and independent authalic primitive.
    first, second = (edge(f, a, b, rule)[0] for rule in RULES)
    assert abs(first - second) < abs(arb(b[0]) - a[0]) * RAD * arb("1e-25") or a[0] == b[0]
    return second


def samples(count):
    rng = random.Random(9319)
    shapes = (EARTH[1], .02, -.02, 1e-11, -1e-11)
    for i in range(count):
        f = shapes[i % 5] if i % 3 else rng.uniform(-.02, .02)
        x = rng.choice([-179.999, 0., 179.999, 30.])
        y = rng.choice([-60., 60., 0., -49., 49., rng.uniform(-60., 60.)])
        if i % 4 == 0:
            size = rng.choice([.000399999, 2.**-35, 1e-6, .0004])
        else:
            size = rng.choice([4., .00040001, 2., 10**rng.uniform(-3, .6)])
        dx = size * rng.choice([1., -1., .5, -.1, .001])
        dy = size * rng.choice([1., -1., 0., 0., rng.uniform(-1., 1.)])
        if abs(y + dy) > 60.:
            dy = -dy
        a, b = (x, y), (x + dx, y + dy)
        yield f, a, b
        yield f, b, a


def bounds(path, count, audit):
    data = list(samples(count))
    request = "".join(" ".join(map(str, (f, *a, *b))) + "\n" for f, a, b in data)
    result = subprocess.run([path / audit / "inspect"], text=True, capture_output=True,
                            check=True, input=request)
    stats = {"direct": Counter(), "regional": Counter()}
    skipped = 0
    for (f, a, b), s in zip(data, result.stdout.splitlines(), strict=True):
        if s == "skip":
            assert a[0] == b[0] or abs(a[0]-b[0]) > 4. or abs(a[1]-b[1]) > 4., (f, a, b)
            skipped += 1
            continue
        kind = "direct" if max(abs(b[0]-a[0]), abs(b[1]-a[1])) <= .0004 else "regional"
        hi, lo, radius = map(float, s.split())
        ref = reference(f, a, b)
        diff = abs(arb(hi) + lo - ref)
        assert diff < radius, (f, a, b, s, ref, diff / radius)
        st = stats[kind]
        st["edges"] += 1
        st["max_radius_used"] = max(st["max_radius_used"], float(diff / radius))
        st["max_centre_error_m2"] = max(st["max_centre_error_m2"], float(diff * EARTH[0]**2))
    return dict(stats, skipped=skipped)


def run(path, worker, queries):
    result = subprocess.run([path / worker / "timer", "0", "0"], capture_output=True, text=True,
                            check=True, input="".join(c.wire() + "\n" for c in queries))
    return [s.split("\t")[0] for s in result.stdout.splitlines()], result.stderr.splitlines()


def fixed(path):
    corpus = list(cases())
    old = run(path, "base", corpus)[0]
    report = {}
    for name in ("guard", "short", *VARIANTS):
        stats = Counter()
        for case, a, b in zip(corpus, old, run(path, name, corpus)[0], strict=True):
            outcome = status(case, b, True)
            assert outcome in ("ok", "expected_error"), (case.key, a, b)
            assert a == b or equivalent(case.op, numbers(a), numbers(b), reference=True), (case.key, a, b)
            stats[outcome] += 1
            stats["different_rounding"] += a != b
        report[name] = stats
    return report


def rings(path, audit):
    records = {}
    for case in inputs():
        result, lines = run(path, audit, [case])
        record = dict(area=float(result[0]), fast_evaluations=lines.count("edge"),
                      passes=[p for p in lines if p != "edge"])
        if case.name != "antipodal":
            def integrate(ring):
                return sum(reference(case.shape[1], a, b)
                           for a, b in zip(ring, ring[1:] + ring[:1]))
            expected = (integrate(case.a) - integrate(case.b)) * case.shape[0]**2
            error = abs(record["area"] / expected - 1)
            assert error < 16 * arb(2)**-52, (case.name, record, expected, error)
            record.update(relative_error=float(error), reference=expected.str(25))
        records[case.name] = record
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--pairs", type=int, default=1600)
    args = parser.parse_args()
    data = {"fixed": fixed(args.path)}
    data["base_precision"] = {
        case.name: [int(bits) for bits in run(args.path, "trace", [case])[1]]
        for case in inputs()
    }
    for name, audit in VARIANTS.items():
        data[name] = dict(rings=rings(args.path, audit), bounds=bounds(args.path, args.pairs, audit))
    print(json.dumps(data, indent=2))
