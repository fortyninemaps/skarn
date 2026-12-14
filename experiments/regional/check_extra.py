"""Check Rust centres on the extra edges in the higher-order series study."""
import json
from subprocess import run
from sys import argv

from series import A, RULES, arb, edge, samples

sample = list(samples(250))
request = "".join(" ".join(map(str, (f, *p, *q))) + "\n"
                  for f, a, b in sample for p, q in [(a, b), (b, a)])
lines = run([argv[1]], text=True, capture_output=True, check=True, input=request).stdout.splitlines()
errors = []
for (f, a, b), forward, reverse in zip(sample, lines[::2], lines[1::2], strict=True):
    if forward == 'skip':
        assert reverse == 'skip'
        continue
    hi, lo, _ = map(float, forward.split())
    rev_hi, rev_lo, _ = map(float, reverse.split())
    assert hi == -rev_hi and lo == -rev_lo
    err = (arb(hi) + lo - edge(f, a, b, RULES[-1])[0])*A*A
    errors.append(float(abs(err)))
print(json.dumps(dict(max_centre_error=max(errors), accepted=len(errors),
                      skipped=len(sample)-len(errors)), indent=2))
