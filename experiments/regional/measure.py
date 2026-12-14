"""Compare full Rust area queries in the isolated variants."""
import argparse
from contextlib import ExitStack
import csv
import math
import os
import re
from pathlib import Path
from statistics import median
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "benchmarks"))
from cases import Case, EARTH, box, cases
from report import equivalent, numbers
from run import worker


def circle(n, radius, x=-123., y=49.):
    return tuple((x + radius * math.cos(i * math.tau/n),
                  y + radius * math.sin(i * math.tau/n)) for i in range(n))


def inputs():
    for case in cases():
        if case.op == "area" and case.name in ("metres", "regional", "antipodal", "n64"):
            yield case
    skew = ((10., 21.2), (12., 22.2), (12.8, 24.4), (10.3, 23.4))
    for shape, label in ((EARTH, ""), ((6378137., .02), "_oblate"),
                         ((6378137., -.02), "_prolate")):
        if label:
            yield Case("regional", "regional"+label, "area", box(-123., 49., 2.), shape=shape)
        yield Case("regional", "skew"+label, "area", skew, shape=shape)
    for label, factor in (("10m", 5e-5), ("100m", 5e-4), ("1km", .005),
                          ("10km", .05), ("100km", .5)):
        x, y = skew[0]
        pts = tuple((x + (lon-x)*factor, y + (lat-y)*factor) for lon, lat in skew)
        yield Case("regional", "span_" + label, "area", pts)
    for n, r in [(64, .002), (256, .012)]:
        yield Case("dense", f"dense{n}", "area", circle(n, r))
    yield Case("dense", "mixed", "area", circle(128, .005)[:65] + ((-123., 48.97),))
    yield Case("dense", "dateline", "area", circle(64, .002, 179.999, -37.))
    yield Case("dense", "hole", "area", circle(64, .002), circle(40, .001))
    yield Case("dense", "narrow", "area", circle(64, .002), circle(64, .001999999))
    yield Case("regional", "smooth64", "area", circle(64, 1.))
    yield Case("regional", "mixed_long", "area", circle(64, 1.)[:33] + ((-123., 42.),))
    yield Case("regional", "thin", "area", box(10., 30., 2.), box(10.+2**-35, 30.+2**-35, 2.-2**-34))
    yield Case("regional", "polar", "area", box(10., 70., 2.))


def command(args, variant):
    path = (args.path / variant).resolve()
    if args.python:
        driver = Path(__file__).resolve().parents[2] / "benchmarks/python_worker.py"
        return ([sys.executable, "-S", driver], dict(os.environ, PYTHONPATH=str(path / "python")))
    return ([path / "timer"], os.environ)


def run(args):
    if args.cpu is not None:
        os.sched_setaffinity(0, {args.cpu})
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "worker", "area", "ns", "speedup", "passes_ns"])
    with ExitStack() as stack:
        commands = {v: stack.enter_context(worker(command(args, v), args.samples,
                                                   args.ms * 1_000_000))
                    for v in args.variants}
        for case in inputs():
            if not re.search(args.select, case.name):
                continue
            data = {v: [] for v in commands}
            result = {}
            for i in range(args.passes):
                for v in args.variants[i % len(commands):] + args.variants[:i % len(commands)]:
                    m = commands[v](case)
                    data[v].append(m.metrics()["ns"])
                    result[v] = m.signature
            ref = numbers(result["base"])
            for v, passes in data.items():
                assert equivalent("area", ref, numbers(result[v]), reference=True), (case.name, result)
                writer.writerow([case.name, v, result[v], round(median(passes), 3),
                                 round(median(data["base"]) / median(passes), 4),
                                 " ".join(map(str, passes))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("variants", nargs="+")
    parser.add_argument("--cpu", type=int)
    parser.add_argument("--python", action="store_true")
    parser.add_argument("--select", default="")
    parser.add_argument("--samples", type=int, default=5)
    parser.add_argument("--passes", type=int, default=6)
    parser.add_argument("--ms", type=int, default=3)
    run(parser.parse_args())
