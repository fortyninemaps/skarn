"""Build isolated release workers and run the fixed matrix serially."""

import argparse
import contextlib
from datetime import datetime, timezone
import hashlib
import io
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tempfile
import zipfile

from cases import cases, edge_cases
from report import Measurement, report

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target")).resolve() / "benchmarks"
LEGACY = "0f68fe81c1b577d78ee265010301dce92ba69148"
INITIAL = "545b9d63d1becec23210b35cce014aef6df91fa1"
SCALAR = "673697d2e6bd39b37f4e19e4bfe0c54bb6782705"
VECTOR = "e146574da2d3697970a3184956b8f4259391cf78"
BOUNDS = "02fa29f3b4959f2a9cc79f2c77a73169463c8e0e"
WALK = "9027a4bfd9a24174a171df7a55ceac05d7fc797d"
PREVIOUS = "079121270361185ccc931be4450f6b221acd7e4e"


def build(side, tmp, native):
    """Never change the checkout, install a wheel or share compiled artifacts."""
    base = TARGET / (native[:7] if side == "initial" else side)
    base.mkdir(parents=True, exist_ok=True)
    source = ROOT
    if side != "current":
        source = base
        revision = {"initial": native, "legacy": LEGACY}[side]
        archive = subprocess.check_output([
            "git", "archive", "--format=zip", revision, "--",
            "Cargo.toml", "Cargo.lock", "src", "python", "pyproject.toml", "README.md",
        ], cwd=ROOT)
        with zipfile.ZipFile(io.BytesIO(archive)) as z:
            z.extractall(source)

    target = base / "target"
    env = dict(os.environ, CARGO_TARGET_DIR=str(target))
    cargo = ["cargo", "build", "--release", "--locked", "-p", "skarn", "--lib"]
    rustc = [
        "rustc", "--edition=2024", "-Copt-level=3", HERE / "runner.rs",
        "--extern", f"skarn={target}/release/libskarn.rlib",
        "-L", f"dependency={target}/release/deps",
    ]
    if side == "legacy":
        rustc += ["--cfg", "legacy"]
    if side == "current":
        rustc += ["--cfg", "linear_limits"]

    def run(*cmd):
        subprocess.run(cmd, cwd=source, env=env, check=True)

    run(*cargo)
    run(*rustc, "-o", base / "timer")
    wheel = tmp / side
    run("maturin", "build", "--release", "--locked", "--interpreter", sys.executable,
        "-o", wheel)
    [path] = wheel.glob("*.whl")
    with zipfile.ZipFile(path) as z:
        z.extractall(wheel)
    # Only the untimed pass links the counting allocator and precision counters.
    if side != "legacy":
        run(*cargo, "--features", "bench-counters")
    if side == "current" or (side == "initial" and native in (SCALAR, VECTOR, BOUNDS, WALK)):
        rustc += ["--cfg", "local_counter"]
    if side == "current" or (side == "initial" and native in (VECTOR, BOUNDS, WALK)):
        rustc += ["--cfg", "vector_counter"]
    run(*rustc, "--cfg", "probe", "-o", base / "probe")
    return {
        "rust": ([base / "timer"], env),
        "python": ([sys.executable, "-S", HERE / "python_worker.py"],
                   dict(env, PYTHONPATH=str(wheel), SKARN_BENCH_SIDE=side)),
        "probe": ([base / "probe"], env),
    }


@contextlib.contextmanager
def worker(command, samples, target):
    cmd, env = command
    with subprocess.Popen([*cmd, str(samples), str(target)], env=env, text=True,
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE) as process:
        def query(case):
            print(case.wire(), file=process.stdin, flush=True)
            response = process.stdout.readline()
            if not response:
                raise RuntimeError(f"{cmd} stopped on {case.key}")
            return Measurement.parse(response)

        try:
            yield query
        finally:
            process.stdin.close()
        if process.wait():
            raise RuntimeError(f"{cmd} exited with status {process.returncode}")


def measure(commands, selected, samples, target_ns):
    results = {}
    for layer in ("rust", "python", "probe"):
        print(f"Running {len(selected)} {layer} cases per version", flush=True)
        with contextlib.ExitStack() as stack:
            workers = [
                (side, stack.enter_context(worker(cmd[layer], samples, target_ns)))
                for side, cmd in commands.items()
            ]
            for case in selected:
                for side, query in workers:
                    results[case.key, layer, side] = query(case)
                workers.append(workers.pop(0))  # Rotate which revision runs first.
    return results


def metadata(selected, options):
    def version(*args):
        return subprocess.check_output(args, cwd=ROOT, text=True).strip()

    cpu = platform.processor()
    if Path("/proc/cpuinfo").exists():
        cpu = next((line.partition(":")[2].strip() for line in
                    Path("/proc/cpuinfo").read_text().splitlines()
                    if line.startswith("model name")), cpu)
    inputs = "\n".join(c.key + "\t" + c.wire() for c in selected)
    return {
        "start_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "revision": version("git", "rev-parse", "HEAD"),
        "modified_sources": bool(version("git", "status", "--porcelain", "--",
                                         "Cargo.toml", "Cargo.lock", "src",
                                         "python/Cargo.toml", "python/src")),
        "source_sha256": hashlib.sha256(b"".join(
            p.read_bytes() for p in sorted([
                ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "python/Cargo.toml",
                *ROOT.glob("src/**/*.rs"), *ROOT.glob("python/src/**/*.rs"),
            ]))).hexdigest(),
        "baseline": None if options.current_only else LEGACY,
        "initial": options.native,
        "inputs_sha256": hashlib.sha256(inputs.encode()).hexdigest(),
        "cases": len(selected),
        "cpu": cpu,
        "pinned_cpu": options.cpu,
        "os": platform.platform(),
        "rustc": version("rustc", "-V"),
        **({"rustflags": os.environ["RUSTFLAGS"]} if os.environ.get("RUSTFLAGS") else {}),
        "python": platform.python_version(),
        "maturin": version("maturin", "--version"),
        "samples": options.samples,
        "target_ms": options.target_ms,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="check all results without timing")
    versions = parser.add_mutually_exclusive_group()
    versions.add_argument("--current-only", action="store_true", help="skip historical revisions")
    versions.add_argument("--with-initial", action="store_const", dest="native", const=INITIAL,
                          help="also measure the original native implementation at 545b9d6")
    versions.add_argument("--with-previous", action="store_const", dest="native", const=PREVIOUS,
                          help="also measure the native solver before the short-arc work at 0791212")
    versions.add_argument("--with-scalar", action="store_const", dest="native", const=SCALAR,
                          help="also measure the scalar edge solver at 673697d")
    versions.add_argument("--with-vector", action="store_const", dest="native", const=VECTOR,
                          help="also measure the solver before analytical bounds at e146574")
    versions.add_argument("--with-bounds", action="store_const", dest="native", const=BOUNDS,
                          help="also measure the solver before walk normalisation at 02fa29f")
    versions.add_argument("--with-walk", action="store_const", dest="native", const=WALK,
                          help="also measure the solver before the analytical shortcuts at 9027a4b")
    parser.add_argument("--edges", action="store_true",
                        help="select length and perimeter including the extended vertex sweep")
    parser.add_argument("--filter", default="", help="regular expression on operation/name")
    parser.add_argument("--samples", type=int, default=7, help="timed batches per case")
    parser.add_argument("--target-ms", type=int, default=8, help="minimum calibration time")
    parser.add_argument("--cpu", type=int, help="pin workers to this logical CPU on Linux")
    parser.add_argument("--output", type=Path, default=TARGET / "results")
    options = parser.parse_args()
    if options.samples < 1 or options.target_ms < 1:
        parser.error("samples and target-ms must be positive")
    if options.cpu is not None and (not hasattr(os, "sched_getaffinity")
                                    or options.cpu not in os.sched_getaffinity(0)):
        parser.error("CPU unavailable on this host")
    corpus = edge_cases() if options.edges else cases()
    selected = [c for c in corpus if re.search(options.filter, c.key)]
    if not selected or len({c.key for c in selected}) != len(selected):
        parser.error("no matching inputs or duplicate benchmark keys")
    if options.check:
        options.samples = 0
    info = metadata(selected, options)
    sides = ("current",) if options.current_only else ("current", "legacy")
    if options.native:
        sides += ("initial",)
    with tempfile.TemporaryDirectory() as tmp:
        commands = {side: build(side, Path(tmp), options.native) for side in sides}
        if options.cpu is not None:
            os.sched_setaffinity(0, {options.cpu})
        results = measure(commands, selected, options.samples, options.target_ms * 1_000_000)
    output = None if options.check else options.output
    return report(info, selected, sides, results, output)


if __name__ == "__main__":
    sys.exit(main())
