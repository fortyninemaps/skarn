"""Repeat normal queries, controls and asymmetric overlays in Rust and Python."""

import argparse
import contextlib
import csv
import os
from pathlib import Path
from statistics import median
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "benchmarks"))
from cases import Case, cases
from report import equivalent, numbers, status
from run import WALK, build, worker


def inputs():
    # The fixed overlay boxes have a reflection axis through each crossing.
    # Exercise general crossing construction at three additional scales.
    for d, name in [(2**-13, "skew_small"), (2., "skew_regional"), (24., "skew_long")]:
        def points(vertices):
            return tuple((10 + d*x, 22 + d*y) for x, y in vertices)
        a = points([(0, -.4), (1, .1), (1.4, 1.2), (.15, .7)])
        b = points([(-.1, .2), (.78, -.1), (.76, 1.4), (-.45, 1)])
        yield Case("extra", name, "intersection", a, b, expected=1)
    normal = {"distance", "bearing", "inverse", "length", "perimeter", "area",
              "orientation", "contains", "intersection", "union", "difference",
              "symmetric_difference", "buffer_point", "buffer_line"}
    controls = {"length/n64", "area/floor", "area/polar_band", "point/metres",
                "intersection/antipodal", "signed_area/regional", "signed_area/antipodal",
                "inverse/antipodal", "inverse/oblate", "inverse/sphere", "perimeter/antipodal",
                "area/n4", "validate/regional", "walk/cm", "overlap/regional"}
    for case in cases():
        if case.key in controls or (case.name in ("metres", "regional") and case.op in normal):
            yield case


def measure(commands, out, layer):
    with contextlib.ExitStack() as stack:
        workers = [stack.enter_context(worker(cmd[layer], 7, 5_000_000)) for cmd in commands]
        for case in inputs():
            times = [[], []]
            for repeat in range(8):
                results = []
                for i in (repeat % 2, 1 - repeat % 2):
                    m = workers[i](case)
                    assert status(case, m.signature, True) == "ok", (case.key, m.signature)
                    results.append(numbers(m.signature))
                    times[i].append(m.metrics()["ns"])
                first, second = results
                if first or second:
                    assert equivalent(case.op, first, second, reference=True), (case.key, results)
            before, after = map(median, times)
            out.writerow([layer, case.key, round(before, 3), round(after, 3),
                          round(before / after, 4),
                          *(" ".join(map(str, values)) for values in times)])


def run(cpu):
    with tempfile.TemporaryDirectory() as tmp:
        commands = [build(side, Path(tmp), WALK) for side in ("initial", "current")]
        if cpu is not None:
            os.sched_setaffinity(0, {cpu})
        out = csv.writer(sys.stdout, lineterminator="\n")
        out.writerow(["layer", "case", "before_ns", "after_ns", "speedup",
                      "before_passes_ns", "after_passes_ns"])
        for layer in ("rust", "python"):
            measure(commands, out, layer)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", type=int)
    run(parser.parse_args().cpu)
