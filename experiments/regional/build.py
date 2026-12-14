"""Build research variants from an isolated archive. The checkout is read-only."""
from pathlib import Path
import argparse
import io
import os
import subprocess
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = "9c338319e9d8a5abf47dcec006ddfe0b6e588f17"


def gauss(uniform):
    from flint import arb, ctx
    ctx.prec = 224
    def split(v):
        hi = float(v)
        lo = float(v - hi)
        assert abs(v - hi - lo) < arb("1e-31")
        return f"{hi!r}, {lo!r}"

    rows = []
    rules = ((1024, 4), (256, 5), (64, 7), (32, 8), (16, 10), (8, 14), (4, 20))
    for rho, count in (((23, 9),) if uniform else rules):
        assert uniform or rho ** (2*count) >= 2**80
        nodes = []
        for j in range(count):
            x, w = arb.legendre_p_root(count, j, weight=True)
            nodes.append(f"[{split(x)}, {split(w / 2)}]")
        rows.append(f"({rho}., &[" + ", ".join(nodes) + "])")
    return (f"const UNIFORM: bool = {str(uniform).lower()};\n"
            f"static GAUSS: [(f64, &[[f64; 4]]); {len(rows)}] = [" + ", ".join(rows) + "];\n")


def insert(tree, variant):
    geo = tree / "src/geodesic"
    if variant == "base":
        return
    if variant == "trace":
        path = geo / "area.rs"
        original = path.read_text()
        marker = "        let series = self.authalic();"
        assert original.count(marker) == 1
        path.write_text(original.replace(marker, '        eprintln!("{}", T::BITS);\n' + marker))
        return
    if variant == "guard":
        path = geo / "area.rs"
        path.write_text(path.read_text().replace("        let series = self.authalic();", """
        if T::BITS == 53 && self.flattening != 0. && rings.iter().flat_map(Ring::pairs).any(|(a,b)| {
            let l = longitude_delta(a.longitude, b.longitude).high;
            l != 0. && l.abs() <= 4. && (a.latitude-b.latitude).abs() <= 4.
                && a.latitude.abs().max(b.latitude.abs()) <= 60.
        }) {
            return Err(Failure::Retry("precision control"));
        }
        let series = self.authalic();"""))
        return
    with (geo / "local.rs").open("a") as out:
        out.write((HERE / "edges.rs").read_text())
        method = variant.removeprefix("audit_")
        out.write(f"const PROJECT: bool = {str(method in ('scaled','projected','stable')).lower()};\n")
        if method in ("moments", "scaled", "stable"):
            out.write(f"const STABLE: bool = {str(method == 'stable').lower()};\n")
        if method in ("scaled", "stable"):
            method = "moments"
        if method in ("moments", "geodetic"):
            out.write((HERE / (method + ".rs")).read_text())
        elif variant != "short":
            out.write(f"const REFINE: bool = {str(method == 'refined').lower()};\n")
            out.write(gauss(method in ("uniform", "fixed", "refined", "projected")))
            out.write((HERE / "regional.rs").read_text())
        out.write("""
pub(super) fn candidate(a: Point, b: Point, dl: Degrees) -> bool {
    dl.high != 0. && a.latitude.abs().max(b.latitude.abs()) <= 60.
        && dl.high.abs() <= LIMIT && (a.latitude - b.latitude).abs() <= LIMIT
}

pub(super) fn fast_edge(f: f64, a: Point, b: Point, dl: Degrees) -> Option<Ball> {
    if dl.high.abs() <= 0.0004 && (a.latitude - b.latitude).abs() <= 0.0004 {
        return direct_edge(f, a.latitude, b.latitude, dl);
    }
    REGIONAL
}
""".replace("LIMIT", "0.0004" if variant == "short" else "4.")
           .replace("REGIONAL", "None" if variant == "short" else
                    "regional_edge(f, a.latitude, b.latitude, dl)"))
    path = geo / "area.rs"
    source = path.read_text().replace("    h1: I<T>,", "    h1: I<T>,\n    fast: bool,")
    source = source.replace("        let series = self.authalic();", """
        let candidate = |(a, b): (Point, Point)| {
            super::local::candidate(a, b, longitude_delta(a.longitude, b.longitude))
        };
        if T::BITS <= 100 && self.flattening != 0. && rings.iter().flat_map(Ring::pairs).any(candidate) {
            if T::BITS == 53 {
                return Err(Failure::Retry("edge experiment"));
            }
            if let Ok((raw, total)) = self.mixed(rings, anchor, true) {
                if raw.accepts(raw.midpoint(), 0., 12. * f64::EPSILON) {
                    return Ok((raw, total));
                }
            }
        }
        self.mixed(rings, anchor, false)
    }

    fn mixed(&self, rings: &[Ring], anchor: Anchor, fast: bool) -> Attempt<(I<T>, I<T>)> {
        let series = self.authalic();""")
    source = source.replace("            h1,\n", "            h1,\n            fast,\n")
    source = source.replace("        let route = Shortest", """
        if self.fast && super::local::candidate(start, end, delta) {
            if let Some(value) = super::local::fast_edge(
                self.model.flattening, start, end, delta
            ).and_then(|v| v.interval()) {
                return Ok(value);
            }
        }
        let route = Shortest""")
    assert source.count("self.mixed(") == 2 and source.count("super::local::fast_edge(") == 1
    if variant.startswith("audit"):
        source = source.replace("return Ok((raw, total));", 'eprintln!("accepted"); return Ok((raw, total));')
        source = source.replace("let series = self.authalic();",
                                'eprintln!("{} {}", T::BITS, fast); let series = self.authalic();')
        source = source.replace("return Ok(value);", 'eprintln!("edge"); return Ok(value);')
        with (tree / "src/numeric/ball.rs").open("a") as out:
            out.write("""
impl Ball {
    pub(crate) fn inspect(self) -> (f64, f64, f64) {
        (self.value, self.low, self.error)
    }
}
""")
        with (geo / "mod.rs").open("a") as out:
            out.write("""
pub fn inspect_edge(f: f64, a: Point, b: Point) -> Option<(f64, f64, f64)> {
    let delta = crate::numeric::longitude_delta(a.longitude, b.longitude);
    if !local::candidate(a, b, delta) {
        return None;
    }
    Some(local::fast_edge(f, a, b, delta)?.inspect())
}
""")
        with (tree / "src/lib.rs").open("a") as out:
            print("pub use geodesic::inspect_edge;", file=out)
    path.write_text(source)


def build(folder, variant, wheel):
    folder = folder.resolve()
    tree = folder / "archive"
    dest = folder / variant
    dest.mkdir(parents=True, exist_ok=True)
    blob = subprocess.check_output(["git", "archive", "--format=zip", BASE, "--", "src",
                                    "Cargo.toml", "Cargo.lock", "python", "README.md",
                                    "pyproject.toml", "tests", "benchmarks"], cwd=ROOT)
    with zipfile.ZipFile(io.BytesIO(blob)) as archive:
        archive.extractall(tree)
    insert(tree, variant)
    target = folder / "target"
    subprocess.run(["cargo", "build", "--locked", "-p", "skarn", "--release", "--lib"],
                   env=dict(os.environ, CARGO_TARGET_DIR=str(target)), cwd=tree, check=True)
    if wheel:
        import sys
        subprocess.run(["maturin", "build", "--release", "--locked", "--interpreter",
                        sys.executable, "-o", dest], cwd=tree,
                       env=dict(os.environ, CARGO_TARGET_DIR=str(target)), check=True)
        package, = dest.glob("*.whl")
        with zipfile.ZipFile(package) as z:
            z.extractall(dest / "python")
    release = target / "release"
    if variant.startswith("audit"):
        subprocess.run(["rustc", "--edition=2024", "-Copt-level=3", "--extern",
                        f"skarn={release}/libskarn.rlib", "-L", f"dependency={release}/deps",
                        HERE / "inspect.rs", "-o", dest / "inspect"], check=True)
    subprocess.run(["rustc", "--edition=2024", "-Copt-level=3", "--extern",
                    f"skarn={release}/libskarn.rlib", "-L", f"dependency={release}/deps",
                    tree / "benchmarks/runner.rs", "-o", dest / "timer"], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--wheel", action="store_true")
    parser.add_argument("variants", nargs="+", choices=(
        "base", "trace", "guard", "short", "regional", "uniform", "audit", "audit_fixed",
        "moments", "geodetic", "refined", "audit_moments", "audit_geodetic", "audit_refined",
        "projected", "scaled", "audit_projected", "audit_scaled", "stable", "audit_stable"))
    args = parser.parse_args()
    for variant in args.variants:
        build(args.path, variant, args.wheel)
