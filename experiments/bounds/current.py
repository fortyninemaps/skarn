"""Check the release benchmark probe on the same seeded inputs as the study."""

from collections import Counter
import csv
import json
import math
import os
from pathlib import Path
import sys

from flint import arb

from check import A, RAD, U, frame, inverse_problem, reference_walk, solve, wrap

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'benchmarks'))
from cases import Case
from report import diagnostics, numbers
from run import TARGET, worker


def compare(row, query, stats):
    def run(op):
        result = query(Case('study', 'sample', op, a=(start, end),
                            params=(row['az'], row['d']), shape=(A, row['f'])))
        local = diagnostics(result.data, True)['local']
        stats['local_' + op] += local
        return numbers(result.signature), local

    def check(name, error, limit):
        assert error < limit, (name, error, row)
        stats['max_' + name] = max(stats['max_' + name], float(error))

    start = row['x'], row['y']
    end = row['end_x'], row['end_y']
    c = 1 - arb(row['f'])
    origin = frame(row['y'], c)
    target, at = inverse_problem(row, c, origin)
    length, angle = solve(at, target.mid())
    (d, b), combined = run('inverse')
    (distance,), first = run('distance')
    (bearing,), second = run('bearing')
    if combined and first and second:
        assert (distance, bearing) == (d, b)
    for value in (distance, d):
        check('relative_distance', abs(value/(length*A) - 1), 32*U)
    for value in (bearing, b):
        check('bearing_deg', abs(wrap(angle/RAD - value)), 1e-13)
    if math.isfinite(row['base_d']) and math.isfinite(row['base_bearing']):
        check('old_relative_distance', abs(row['base_d']/(length*A) - 1), 32*U)
        check('old_bearing_deg', abs(wrap(angle/RAD - row['base_bearing'])), 1e-13)
        stats['distance_changed'] += d != row['base_d']
        stats['bearing_changed'] += b != row['base_bearing']

    x, y = reference_walk(row, c, origin)
    (lon, lat), local = run('walk')
    check('walk_deg', max(abs(wrap(x-lon)), abs(y-lat)), 1e-13)
    rounded = (lon, lat) == (float(x), float(y))
    if local:
        assert rounded, row
    stats['old_local_walk'] += int(row['original'])
    stats['lost_local_walk'] += bool(row['original']) and not local
    stats['walk_changed'] += (lon, lat) != end
    stats['walk_rounding_differences'] += not rounded
    stats['samples'] += 1


def main(folder):
    stats = Counter()
    probe = TARGET / 'current' / 'probe'
    with worker(([probe], os.environ), 0, 0) as query, (folder/'trials.csv').open() as data:
        for row in csv.DictReader(data):
            compare({k: float(v) for k, v in row.items()}, query, stats)
    print(json.dumps(stats, indent=2))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
