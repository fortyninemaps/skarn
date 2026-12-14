"""Test skinny regions, full longitude turns and the summed accuracy decision."""
import argparse
import json
from pathlib import Path
import random
from check import RAD, VARIANTS, arb, reference, run
from cases import Case, EARTH


def sweep(path, n, variant):
    rng = random.Random(22415)
    rows = []
    max_error = 0.
    for size in (.002, 2.):
        for ratio in (1., 1e-2, 1e-4, 1e-6, 1e-8):
            accepted = 0
            for i in range(n):
                x = rng.choice([-123., 179.99, 30.])
                y = rng.uniform(-55., 55.)
                # A pair of perpendicular directions in the input chart.
                a = size * rng.uniform(.5, 1.)
                b = a * rng.uniform(-.85, .85)
                ring = ((x, y), (x+a, y+b), (x+a-ratio*b, y+b+ratio*a),
                        (x-ratio*b, y+ratio*a))
                f = (EARTH[1], -.02, .02)[i % 3]
                c = Case("sweep", "skew", "area", ring, shape=(EARTH[0], f))
                value, log = run(path, variant, [c])
                accepted += "accepted" in log
                assert "100 true" in log and log.count("edge") == 4, (c, log)
                ref = sum(reference(f, a, b) for a, b in zip(ring, ring[1:]+ring[:1])) * EARTH[0]**2
                err = abs(float(value[0])/ref - 1)
                assert err < 16 * arb(2)**-52, (c, log, value, err)
                max_error = max(max_error, float(err))
            rows.append(dict(max_step_deg=size, aspect=ratio, accepted=accepted, count=n))
    return dict(samples=rows, max_relative=max_error)


def winding(path, variant):
    # One full turn along 128 equal shortest edges. Integrate the first
    # edge and restore the polar anchor constant independently.
    results = []
    for f in (EARTH[1], -.02, .02):
        c = 1 - arb(f)
        e = 1 - c*c
        s = abs(e).sqrt()
        k = (s/c).asinh() if f > 0 else (s/c).asin()
        h = (1+c*c*k/s)/2
        for latitude in (-49., 49.):
            ring = tuple((-180+i*360/128, latitude) for i in range(128))
            if latitude < 0:
                ring = ring[::-1]
            cap = 128*reference(f, *ring[:2]) + 360*RAD*h
            for reverse in (False, True):
                selected = 720*RAD*h-cap if reverse else cap
                shape = Case("winding", "cap", "area", ring[::-1] if reverse else ring,
                             shape=(EARTH[0], f))
                value, log = run(path, variant, [shape])
                assert "accepted" in log and log.count("edge") == 1, (shape, log)
                diff = abs(float(value[0])/(selected*EARTH[0]**2)-1)
                assert diff < 16*arb(2)**-52, (shape, diff)
                results.append(float(diff))
    return dict(count=len(results), max_relative=max(results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--rings", type=int, default=24)
    args = parser.parse_args()
    results = {}
    for name, variant in VARIANTS.items():
        results[name] = dict(winding=winding(args.path, variant),
                             sweep=sweep(args.path, args.rings, variant))
    print(json.dumps(results, indent=2))
