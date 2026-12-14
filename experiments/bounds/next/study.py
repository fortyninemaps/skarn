"""Reproduce the analytical-bound experiments without changing the library."""

import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import json
import os
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys
import tempfile

from build import BASE, HERE, PATCHES, ROOT, build, trace
from flint import arb

sys.path[:0] = [str(ROOT / "benchmarks"), str(HERE.parent)]
from cases import Case, cases
from check import A, RAD, U, frame, inverse_problem, reference_walk, solve, wrap
from report import diagnostics, numbers, status
from run import worker

SHORT = ("base", "outputs", "linear", "quadratic", "walk", "combined")
LONG = ("base", "slope", "proposal", "combined")


def trials(path):
    with path.open() as f:
        for row in csv.DictReader(f):
            yield {k: float(v) for k, v in row.items()}


def check_short(row, workers, stats):
    a = row["x"], row["y"]
    b = row["end_x"], row["end_y"]
    c = 1 - arb(row["f"])
    origin = frame(a[1], c)
    target, at = inverse_problem(row, c, origin)
    length, angle = solve(at, target.mid())
    x, y = reference_walk(row, c, origin)

    def call(op):
        case = Case("short", "sample", op, (a, b), params=(row["az"], row["d"]),
                    shape=(A, row["f"]))
        return {name: workers[name](case) for name in SHORT}

    results = {op: call(op) for op in ("inverse", "distance", "bearing", "walk")}
    for name in SHORT:
        counts = stats[name]
        (d, az), (dist,), (heading,), (lon, lat) = (
            numbers(rows[name].signature) for rows in results.values()
        )
        local = {op: diagnostics(rows[name].data, True)["local"]
                 for op, rows in results.items()}
        if local["inverse"] and local["distance"] and local["bearing"]:
            assert (d, az) == (dist, heading), (row, name)
        errors = {
            "relative_distance": max(abs(v/(length*A)-1) for v in (d, dist)),
            "bearing_deg": max(abs(wrap(angle/RAD-v)) for v in (az, heading)),
            "coordinate_deg": max(abs(wrap(lon-x)), abs(lat-y)),
        }
        for key, error in errors.items():
            assert error < (32*U if key == "relative_distance" else 1e-13), (row, name, key)
            counts[key] = max(counts[key], float(error))
        if local["walk"]:
            assert (lon, lat) == (float(x), float(y)), (row, name)
        if name == "base":
            original = (d, az, lon, lat, local["walk"])
        counts.update(local)
        counts["lost_walk"] += original[4] and not local["walk"]
        counts["gained_walk"] += local["walk"] and not original[4]
        counts["changed_walk"] += (lon, lat) != original[2:4]
        counts["changed_distance"] += d != original[0]
        counts["changed_bearing"] += az != original[1]


def verify(work, sample, out):
    stats = {name: Counter() for name in SHORT}
    with ExitStack() as stack:
        probes = {name: stack.enter_context(worker(([work/name/"probe"], os.environ), 0, 0))
                  for name in PATCHES}
        outcomes = {name: Counter() for name in probes}
        for case in cases():
            for name, query in probes.items():
                answer = query(case)
                outcome = status(case, answer.signature, True, previous=True)
                assert outcome in ("ok", "expected_error"), (name, case.key, answer.signature)
                outcomes[name][outcome] += 1
        print("Checked fixed cases", flush=True)
        for row in trials(sample):
            check_short(row, probes, stats)
    (out/"checks.json").write_text(json.dumps(dict(fixed=outcomes, short=stats), indent=2)+"\n")


def variants(case):
    if case.op in ("inverse", "distance", "bearing"):
        if case.name in ("antipodal", "oblate", "prolate"):
            return LONG
    if case.name in ("metres", "regional") or case.key == "length/n64":
        if case.op in ("inverse", "distance", "bearing", "length", "perimeter"):
            return tuple(name for name in SHORT if name != "walk")
        if case.op == "walk":
            return SHORT
    return ()


def measure(work, sample, out):
    with ExitStack() as stack, (out/"timings.csv").open("w", newline="") as f:
        timer = {name: stack.enter_context(worker(([work/name/"timer"], os.environ), 5, 5_000_000))
                 for name in PATCHES}
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("case", "pass", "variant", "ns"))
        for case in cases():
            order = variants(case)
            if not order:
                continue
            times = {name: [] for name in order}
            for i in range(8):
                for name in order:
                    answer = timer[name](case)
                    assert status(case, answer.signature, True) == "ok", (name, case.key)
                    ns = answer.metrics()["ns"]
                    times[name].append(ns)
                    writer.writerow((case.key, i, name, ns))
                order = order[1:] + order[:1]
            print(case.key, {k: round(median(v)) for k, v in times.items()}, flush=True)
    n = sum(1 for _ in trials(sample)) // 4
    order = SHORT
    with (out/"sweep.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("band", "operation", "pass", "variant", "ns"))
        for i in range(8):
            for name in order:
                rows = subprocess.check_output([work/name/"sweep", sample], text=True)
                for line in rows.splitlines():
                    band, op, elapsed = line.split(",")
                    writer.writerow((band, op, i, name, int(elapsed)/n))
            order = order[1:] + order[:1]


def validate_long(work, out):
    results = {}
    for name in ("slope", "proposal"):
        binary = trace(work, name)
        results[name] = json.loads(subprocess.check_output([
            sys.executable, HERE/"validate_general.py", binary, work/"base"/"timer",
        ]))
    (out/"far.json").write_text(json.dumps(results, indent=2)+"\n")


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("sample", type=Path, help="trials.csv from experiments/bounds/run.py")
    args.add_argument("--out", type=Path, required=True)
    args.add_argument("--cpu", type=int)
    options = args.parse_args()
    options.out.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        build(work)
        verify(work, options.sample, options.out)
        if options.cpu is not None:
            os.sched_setaffinity(0, {options.cpu})
        measure(work, options.sample, options.out)
        metadata(options.sample, options.out, options.cpu)
        validate_long(work, options.out)


def metadata(sample, out, cpu):
    info = dict(base=BASE, cpu=cpu, platform=platform.platform(), python=platform.python_version(),
                rustc=subprocess.check_output(["rustc", "-V"], text=True).strip(),
                rustflags=os.getenv("RUSTFLAGS", ""), samples=sum(1 for _ in trials(sample)))
    (out/"run.json").write_text(json.dumps(info, indent=2)+"\n")


if __name__ == "__main__":
    main()
