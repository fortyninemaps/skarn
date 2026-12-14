"""Build research variants from a pinned archive outside the checkout."""

import io
import os
from pathlib import Path
import subprocess
import zipfile

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = "02fa29f3b4959f2a9cc79f2c77a73169463c8e0e"
PATCHES = {
    "base": (),
    "outputs": ("outputs",),
    "linear": ("outputs", "rotation"),
    "quadratic": ("outputs", "rotation", "quadratic"),
    "walk": ("walk",),
    "slope": ("general",),
    "proposal": ("general", "proposal"),
    "combined": ("outputs", "rotation", "quadratic", "walk", "general", "proposal"),
}


def table(tree):
    """Enclose each table entry independently, including the four axes."""
    ctx.prec = 256

    def literal(x):
        high = float(x)
        low = float(x - high)
        if not abs(x - high - low) < arb(1e-32):
            raise ArithmeticError(x)
        radius = 0.0 if x.is_exact() and x == high else 1e-32
        return f"Ball {{ value: {high!r}, low: {low!r}, error: {radius!r} }}"

    with (tree / "src/numeric/ball.rs").open("a") as f:
        print("pub(crate) static ROTATIONS: [(Ball, Ball); 256] = [", file=f)
        for i in range(256):
            x = arb(i) / 128
            print(f"    ({literal(x.sin_pi())}, {literal(x.cos_pi())}),", file=f)
        print("];", file=f)


def build(work):
    source = subprocess.check_output([
        "git", "archive", "--format=zip", BASE, "--", "Cargo.toml", "Cargo.lock",
        "src", "python", "tests", "benchmarks", "experiments/bounds/sweep.rs", "README.md",
    ], cwd=ROOT)
    target = work / "target"
    env = dict(os.environ, CARGO_TARGET_DIR=str(target))
    lib = target / "release"
    rustc = ["rustc", "--edition=2024", "-Copt-level=3",
             "--extern", f"skarn={lib}/libskarn.rlib", "-L", f"dependency={lib}/deps"]
    cargo = ["cargo", "build", "--release", "--locked", "--lib", "-p", "skarn"]
    for name, patches in PATCHES.items():
        print(f"Building {name}", flush=True)
        tree = work / name
        with zipfile.ZipFile(io.BytesIO(source)) as archive:
            archive.extractall(tree)

        def run(*args):
            subprocess.run(args, cwd=tree, env=env, check=True)

        for part in patches:
            run("patch", "--batch", "--fuzz=0", "-p1", "-i", HERE / f"{part}.patch")
        if "rotation" in patches:
            table(tree)
        run(*cargo)
        run(*rustc, "benchmarks/runner.rs", "-o", tree / "timer")
        run(*rustc, "experiments/bounds/sweep.rs", "-o", tree / "sweep")
        run(*cargo, "--features", "bench-counters")
        run(*rustc, "benchmarks/runner.rs", "--cfg", "probe", "--cfg", "local_counter",
            "--cfg", "vector_counter", "-o", tree / "probe")
        if name == "combined":
            run("cargo", "test", "--release", "--locked", "--all-features", "-p", "skarn")


def trace(work, name):
    """Rebuild only after timing. Print the actual slope and root enclosures."""
    tree = work / name
    target = work / "target"
    lib = target / "release"
    subprocess.run(["patch", "--batch", "--fuzz=0", "-p1", "-i", HERE / "trace.patch"],
                   check=True, cwd=tree)
    subprocess.run(["cargo", "build", "--release", "--locked", "--lib", "-p", "skarn"],
                   check=True, cwd=tree, env=dict(os.environ, CARGO_TARGET_DIR=str(target)))
    binary = tree / "trace"
    subprocess.run(["rustc", "--edition=2024", "-Copt-level=3", "--extern",
                    f"skarn={lib}/libskarn.rlib", "-L", f"dependency={lib}/deps",
                    "benchmarks/runner.rs", "-o", binary], check=True, cwd=tree)
    return binary
