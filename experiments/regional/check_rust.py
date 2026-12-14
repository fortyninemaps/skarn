"""Raw geodetic series centres. Pass the audit_geodetic/inspect executable."""
import json
from subprocess import run
from sys import argv

from series import A, BOX, SKEW, SHAPES, RULES, arb, edge


def inspect(points, f):
    pairs = [(a, b) for a, b in zip(points, points[1:]+points[:1]) if a[0] != b[0]]
    request = "".join(" ".join(map(str, (f, *a, *b))) + "\n" for a, b in pairs)
    result = run([argv[1]], text=True, capture_output=True, check=True, input=request)
    errs = []
    for line, (a, b) in zip(result.stdout.splitlines(), pairs, strict=True):
        hi, lo, _ = map(float, line.split())
        ref = edge(f, a, b, RULES[-1])[0]
        errs.append((arb(hi) + lo - ref)*A*A)
    return dict(f=f, signed=float(sum(errs)), unsigned=float(sum(map(abs, errs))),
                edges=list(map(float, errs)))


print(json.dumps({name: [inspect(pts, f) for f in SHAPES]
                  for name, pts in [('box', BOX), ('skew', SKEW)]}, indent=2))
