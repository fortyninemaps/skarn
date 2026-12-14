"""Run only in an isolated copy of the solver the derivation refers to."""

import argparse
import contextlib
import csv
import io
import json
import os
from pathlib import Path
import platform
import random
from statistics import median
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REVISION = 'e146574da2d3697970a3184956b8f4259391cf78'
sys.path.insert(0, str(ROOT / 'benchmarks'))
from cases import cases, PROFILES
from report import status
from run import worker


def inject(tree, quick=False):
    geo = tree / 'src/geodesic'
    local = geo / 'local.rs'
    s = local.read_text()
    step = 'm.integrate(p.sin, rate, arc)?'
    assert s.count(step) == 1
    # Keep the existing walk as a control for the rounding test.
    walk = s[s.index('    pub(super) fn local_walk'):s.index('\n}', s.index('    pub(super) fn local_walk'))]
    s = s.replace('mod batch;', 'mod batch;\npub(super) mod filter;')
    loose = walk.replace('local_walk', 'loose_walk').replace(step, 'filter::integrals(&m, p.sin, rate, arc)?')
    s = s.replace(step, 'filter::tight(&m, p.sin, rate, arc)?')
    local.write_text(s + '\n#[cfg(test)]\nimpl Spheroid {\n' + walk.replace('local_walk', 'control_walk') + '\n' + loose + '\n}\n')
    (geo / 'local/filter.rs').write_text((HERE / 'filter.rs').read_text() + '\n' + (HERE / 'probe.rs').read_text())
    queries(geo, quick)


def queries(geo, quick):
    mod = geo / 'mod.rs'
    s = mod.read_text()
    for call, heading, output in [
        ('self.0.local(f)?.length(scale)', not quick, 't.distance(scale)'),
        ('self.0.local(f)?.bearing()', True, 't.bearing()'),
        ('let solution = self.0.local(f)?;', True, 'Some((t.distance(scale)?, t.bearing()?))'),
    ]:
        key = '        ' + call
        assert key in s
        attempt = f'local::filter::trial::<{str(heading).lower()}>(&self.0, f).and_then(|t| {output})'
        s = s.replace(key, f'        if let Some(v) = {attempt} {{ return Some(v); }}\n' + key, 1)
    mod.write_text(s)


def sample(tree, target, out, n):
    rng = random.Random(20261214)
    data = []
    for f in (0., 1 / 298.257223563, -0.02, 0.02):
        for low, high in ((1e-6, 1.), (1., 10000.), (10000., 500000.), (500000., 740000.)):
            for _ in range(n):
                if high <= 10000:
                    distance = 10 ** rng.uniform(*((-6, 0) if high == 1 else (0, 4)))
                else:
                    distance = rng.uniform(low, high)
                data.append((f, rng.uniform(-180, 180), rng.uniform(-80, 80), rng.uniform(-180, 180), distance))
    inputs, results = target / 'inputs.txt', target / 'probe.txt'
    inputs.write_text(''.join(' '.join(map(str, row)) + '\n' for row in data))
    env = dict(os.environ, BOUNDS_INPUT=str(inputs), BOUNDS_RESULT=str(results))
    subprocess.run(['cargo', 'test', '--locked', '--release', '-p', 'skarn', '--all-features'],
                   cwd=tree, env=env, check=True)
    lines = results.read_text().splitlines()
    assert len(lines) == len(data)
    with (out / 'trials.csv').open('w', newline='') as handle:
        writer = csv.writer(handle, lineterminator='\n')
        writer.writerow('f x y az d end_x end_y original fast_x fast_y tight_x tight_y g0 r0 s0 p0 d0 g1 r1 s1 p1 d1 bearing base_d base_bearing'.split())
        for row, line in zip(data, lines):
            writer.writerow([*row, *line.split()])


def build(tree, target, name):
    binary = target / name
    lib = target / 'release'
    subprocess.run(['cargo', 'build', '--release', '--locked', '-p', 'skarn', '--lib'], cwd=tree, check=True)
    subprocess.run(['rustc', '--edition=2024', '-Copt-level=3', tree / 'benchmarks/runner.rs',
                    '--extern', f'skarn={lib}/libskarn.rlib', '-L', f'dependency={lib}/deps',
                    '-o', binary], check=True)
    subprocess.run(['rustc', '--edition=2024', '-Copt-level=3', HERE / 'sweep.rs',
                    '--extern', f'skarn={lib}/libskarn.rlib', '-L', f'dependency={lib}/deps',
                    '-o', binary.with_suffix('.sweep')], check=True)
    return binary


def compare(binaries, out):
    with contextlib.ExitStack() as stack:
        processes = {name: stack.enter_context(worker(([path], os.environ.copy()), 5, 6_000_000))
                     for name, path in binaries.items()}
        rows = []
        for c in cases():
            if c.name not in PROFILES or c.op not in ('distance', 'bearing', 'inverse', 'walk'):
                continue
            order = ['base', 'shared'] + (['quick'] if c.op in ('distance','walk') else [])
            for repeat in range(6):
                for side in order:
                    m = processes[side](c)
                    assert status(c, m.signature, True) == 'ok', (side, c.key, m.signature)
                    rows.append(dict(case=c.key, side=side, repeat=repeat, result=m.signature, **m.metrics()))
                order = order[1:] + order[:1]
            times = [median(r['ns'] for r in rows if r['case'] == c.key and r['side'] == side) for side in order]
            print(c.key, dict(zip(order, times)), flush=True)
        with (out / 'timings.csv').open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)


def throughput(binaries, out, n):
    order = list(binaries)
    with (out/'sweep.csv').open('w', newline='') as file:
        writer = csv.writer(file, lineterminator='\n')
        writer.writerow(['repeat', 'side', 'band', 'operation', 'count', 'total_ns'])
        for repeat in range(6):
            for side in order:
                binary = binaries[side].with_suffix('.sweep')
                result = subprocess.check_output([binary, out/'trials.csv'], text=True)
                for line in result.splitlines():
                    band, op, ns = line.split(',')
                    if side != 'quick' or op in ('distance','walk'):
                        writer.writerow([repeat, side, band, op, 4*n, ns])
            order = order[1:] + order[:1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--cpu', type=int)
    parser.add_argument('--samples', type=int, default=500, help='samples per distance range and shape')
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    if args.samples < 1:
        parser.error('--samples must be positive')
    out = args.out.resolve()
    out.mkdir(exist_ok=True, parents=True)
    source = subprocess.check_output(['git', 'archive', '--format=zip', REVISION, '--', 'Cargo.toml',
                                      'Cargo.lock', 'src', 'tests', 'benchmarks/runner.rs',
                                      'python', 'pyproject.toml', 'README.md'], cwd=ROOT)
    with tempfile.TemporaryDirectory() as tmp:
        target, tree = Path(tmp) / 'target', Path(tmp) / 'skarn'
        target.mkdir()
        os.environ['CARGO_TARGET_DIR'] = str(target)
        with zipfile.ZipFile(io.BytesIO(source)) as archive:
            archive.extractall(tree)
        module = tree / 'src/geodesic/mod.rs'
        original = module.read_text()
        if not args.check_only:
            binaries = {'base': build(tree, target, 'base')}
        inject(tree)
        sample(tree, target, out, args.samples)
        if not args.check_only:
            binaries['shared'] = build(tree, target, 'shared')
            module.write_text(original)
            queries(module.parent, True)
            local = module.parent / 'local.rs'
            local.write_text(local.read_text().replace('filter::tight(', 'filter::integrals('))
            binaries['quick'] = build(tree, target, 'quick')
            if args.cpu is not None:
                os.sched_setaffinity(0, {args.cpu})
            compare(binaries, out)
            throughput(binaries, out, args.samples)
        info = dict(base=REVISION, cpu=args.cpu, platform=platform.platform(), samples=args.samples,
                    rustc=subprocess.check_output(['rustc', '-V'], text=True).strip(),
                    rustflags=os.environ.get('RUSTFLAGS', ''))
        (out / 'run.json').write_text(json.dumps(info, indent=2) + '\n')


if __name__ == '__main__':
    main()
