"""Check Taylor remainders independently by integrating a known arc increment."""

import json
import math
import random

from flint import acb, arb, ctx


def trial(f, amplitude, phase, delta):
    c = 1 - arb(f)
    m = c / (1+c)
    k2 = (1/(c*c)-1) * arb(amplitude)**2
    t, step = arb(phase), arb(delta)
    sn, cs = t.sin_cos()
    d = (1+k2*sn*sn).sqrt()
    dp = k2*sn*cs/d
    k = 1/(1+m*(d-1))
    kp = -m*k*k*dp

    def speed(x, analytic):
        y = x.sin()
        return (1+k2*y*y).sqrt(analytic=analytic)

    def drift(x, analytic):
        return 1/(1+m*(speed(x, analytic)-1))

    residual = -acb.integral(speed, t, t+step).real
    drift_step = acb.integral(drift, t, t+step).real
    h = -residual / d
    angle_error = abs(step - (h - dp*h*h/(2*d)))
    drift_error = abs(drift_step - (k*h + (kp-k*dp/d)*h*h/2))
    cube = abs(residual)**3
    assert angle_error < arb("0.009") * cube
    assert drift_error < arb("0.014") * cube
    return float(angle_error / cube), float(drift_error / cube)


def main():
    ctx.prec = 320
    rng = random.Random(117)
    results = []
    for f in [-.02, .02, 1/298.257223563, 0.]:
        for delta in [1e-20, 2.**-32, 2.**-16, .01, .5]:
            for i in range(24):
                amplitude = 1. if i < 4 else rng.random()
                phase = math.pi*i/4 if i < 4 else rng.uniform(-math.tau, math.tau)
                results.append(trial(f, amplitude, phase, delta*(-1)**i))
    angle, drift = map(max, zip(*results))
    print(json.dumps(dict(samples=len(results), max_angle_per_cube=angle,
                          max_drift_per_cube=drift), indent=2))


if __name__ == "__main__":
    main()
