"""Independent high-precision checks for run.py. Requires python-flint 0.8.0."""

from collections import Counter, defaultdict
import csv
import json
import math
import re
import subprocess
from pathlib import Path
import sys

from flint import arb, acb, ctx

ctx.prec = 256
RAD = arb.pi() / 180
A = 6378137
U = 2.**-53


def wrap(x):
    return x - 360 * round(float(x / 360))


def frame(phi, c):
    s, co = (arb(phi) * RAD).sin_cos()
    norm = (co*co + c*c*s*s).sqrt()
    return c*s/norm, co/norm


def reference_line(c, start, alpha):
    # Write c D / (1 - z²) as c [(1 + ep)/(1 - z²) - ep] / D.
    # The elliptic integrals have parameter -ep cos²(alpha_0).
    z, horizontal = start
    sin, cos = alpha.sin_cos()
    p = horizontal * sin
    amplitude2 = 1 - p*p
    ep = 1 / (c*c) - 1
    m = -ep * amplitude2
    origin = arb.atan2(z, horizontal * cos)

    def length(t):
        return c * acb.elliptic_e_inc(t, m).real

    def longitude(t):
        pi = acb.elliptic_pi_inc(amplitude2, t, m).real
        return c * p * ((1+ep)*pi - ep*acb.elliptic_f(t, m).real)

    return origin, p, m, length, longitude


def inverse_problem(row, c, start):
    target = wrap(arb(row['end_x']) - row['x']) * RAD
    z, co = start
    zz, cc = frame(row['end_y'], c)

    def at(t):
        st, ct = t.sin_cos()
        east, north = cc*st, co*zz - z*cc*ct
        sine = (east*east + north*north).sqrt()
        arc = arb.atan2(sine, z*zz + co*cc*ct)
        alpha = arb.atan2(east, north)
        o, p, _, length, longitude = reference_line(c, start, alpha)
        mismatch = longitude(o+arc) - longitude(o) - target
        return mismatch, length(o+arc) - length(o), alpha, sine, p

    return target, at


def solve(at, t):
    # Only the final residual is used as a stopping test.
    for _ in range(6):
        f, length, alpha, sine, _ = at(t)
        if abs(f) < sine * 1e-35:
            return length, alpha
        h = arb(2)**-74
        t = (t - f*h/(at(t+h)[0]-f)).mid()
    raise ArithmeticError(t)


def inverse(row, c, start, stats):
    target, at = inverse_problem(row, c, start)
    trials = {}
    for k in ('0', '1'):
        if math.isfinite(row['g'+k]):
            t = target + row['g'+k]
            trials[k] = at(t)
    if not trials:
        return
    length, alpha = solve(at, (target + row['g'+max(trials)]).mid())
    for k, (f, distance, _, s, p) in trials.items():
        residual_error = abs(f-row['r'+k])/(U*s)
        assert residual_error < 0.5
        assert abs(row['s'+k] - s) < 8*U*s
        assert abs(row['p'+k] - p) < 17*U
        assert abs(length - (distance-p*f)) < f*f/(1.6*(s-1.25*abs(f))) + s*1e-32
        stats['max_residual_error_u'] = max(stats['max_residual_error_u'], float(residual_error))
        stats['max_uncorrected_relative_'+k] = max(stats['max_uncorrected_relative_'+k], float(abs(distance/length - 1)))
        if k == '0' and abs(distance/length - 1) > 32*U:
            stats['quick_outside_without_correction'] += 1
        if math.isfinite(row['d'+k]):
            err = abs(row['d'+k]/(length*A) - 1)
            assert err < 32*U
            stats['max_distance_relative_'+k] = max(stats['max_distance_relative_'+k], float(err))
    if math.isfinite(row['base_d']) and math.isfinite(row['d1']):
        err = abs(row['base_d']/(length*A) - 1)
        stats['max_original_distance_relative'] = max(stats['max_original_distance_relative'], float(err))
        stats['compared_to_original'] += 1
        stats['shared_distance_changed'] += row['base_d'] != row['d1']
    if math.isfinite(row['base_bearing']) and math.isfinite(row['bearing']):
        err = abs(wrap(alpha/RAD - row['base_bearing']))
        stats['max_original_bearing_deg'] = max(stats['max_original_bearing_deg'], float(err))
        stats['shared_bearing_changed'] += row['base_bearing'] != row['bearing']
    if math.isfinite(row['bearing']):
        err = abs(wrap(alpha/RAD - row['bearing']))
        assert err < 1e-13
        stats['max_bearing_deg'] = max(stats['max_bearing_deg'], float(err))


def reference_walk(row, c, start):
    o, p, m, length, longitude = reference_line(c, start, row['az']*RAD)
    goal = length(o) + arb(row['d']) / A
    t = (o + arb(row['d']) / A).mid()
    for _ in range(8):
        residual = length(t) - goal
        if abs(residual) < 1e-50:
            break
        t = (t - residual/(c*(1-m*t.sin()**2).sqrt())).mid()
    else:
        raise ArithmeticError(row)
    z = (1-p*p).sqrt() * t.sin()
    y = arb.atan2(z, c*(1-z*z).sqrt()) / RAD
    x = wrap(row['x'] + (longitude(t)-longitude(o))/RAD)
    return x, y


def walk(row, c, start, stats):
    if not any(math.isfinite(row[k+'_x']) for k in ('fast','tight')):
        return
    x, y = reference_walk(row, c, start)
    for mode in ('fast', 'tight'):
        a, b = row[mode+'_x'], row[mode+'_y']
        if math.isfinite(a):
            err = max(abs(y-b), abs(wrap(x-a)))
            assert err < 1e-13
            stats['max_walk_deg_'+mode] = max(stats['max_walk_deg_'+mode], float(err))
            stats['rounding_mismatches_'+mode] += int((float(x), float(y)) != (a, b))


def quadrature():
    here = Path(__file__).resolve().parent
    # Check the actual Rust literals, including the two rules in the base revision.
    base = subprocess.check_output(['git', 'show', 'e146574:src/geodesic/local.rs'],
                                   cwd=here, text=True)
    src = base + (here/'filter.rs').read_text()
    def literal(text):
        a, *rest = map(float, text.split('/'))
        return a / rest[0] if rest else a
    limits = [1e-8, 0.00025, 0.008, 0.047, 0.125]
    bounds = []
    for n, name in enumerate(['MID','TWO','THREE','FOUR','FIVE'], start=1):
        body = src.split('const '+name+':')[1].split('= [')[1].split('];')[0]
        pairs = re.findall(r'\(([^,]+), ([^)]+)\)', body)
        assert len(pairs) == n
        for k, (t, w) in enumerate(pairs):
            root, weight = arb.legendre_p_root(n, n-1-k, weight=True)
            assert abs(literal(t) - (1+root)/2) < 1e-16
            assert abs(literal(w) - weight/2) < 1e-16
        # Include a margin for the comparison on the rounded arc.
        upper = arb(limits[n-1])*(1 + 16*U)
        norm = (2*n+1) * math.comb(2*n, n)**2
        bound = 9*arb('0.042')*(upper/2)**(2*n)/norm
        assert bound < U/100
        bounds.append(float(bound/U))
    return bounds


def main(folder):
    tails = quadrature()
    rows = list(csv.DictReader((folder/'trials.csv').open()))
    counts = defaultdict(Counter)
    stats = Counter()
    for r in rows:
        row = {k:float(v) for k,v in r.items()}
        c = 1-arb(row['f'])
        start = frame(row['y'], c)
        inverse(row, c, start, stats)
        walk(row, c, start, stats)
        group = next(d for d in (1,10000,500000,740000) if row['d'] <= d)
        for key in ('all', str(group), 'f='+str(row['f'])):
            q = counts[key]
            q['n'] += 1
            q['walk_original'] += int(row['original'])
            q['walk_fast'] += math.isfinite(row['fast_x'])
            q['walk_tight'] += math.isfinite(row['tight_x'])
            q['quick'] += math.isfinite(row['d0'])
            q['shared'] += math.isfinite(row['d1']) and math.isfinite(row['bearing'])
            if math.isfinite(row['d0']) and math.isfinite(row['d1']):
                q['both'] += 1
                q['different'] += row['d0'] != row['d1']
    result = json.dumps(dict(counts=counts, errors=stats, tails_in_u=tails), indent=2)
    (folder/'checks.json').write_text(result+'\n')
    print(result)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
