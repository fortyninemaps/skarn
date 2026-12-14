// Experiment included in geodesic/local.rs inside a temporary archive.
// Return the unshifted, dimensionless contribution used by Integral::edge.
fn primitive(e: Ball, b2: Ball, u: Ball) -> Ball {
    use std::sync::LazyLock;
    static COEFF: LazyLock<[Ball; 15]> = LazyLock::new(|| {
        std::array::from_fn(|k| {
            exact((k + 1) as f64)
                .div(exact((2 * k + 1) as f64))
                .unwrap()
        })
    });
    let q = e * u * u;
    let polynomial = COEFF.iter().rev().fold(exact(0.), |p, c| p * q + *c);
    // |e sin²φ| < 0.03031 for |φ| <= 60°. Each coefficient is at most 1.
    b2 * u * polynomial.widen(1e-22)
}

fn direct_edge(f: f64, a: f64, b: f64, dl: Degrees) -> Option<Ball> {
    let f = exact(f);
    let e = f * (exact(2.) - f);
    let b2 = (ONE - f) * (ONE - f);
    let l = radians(exact(dl.high) + exact(dl.low))?;
    let x = radians(exact(b) - exact(a))?;
    let u = rotation(radians(exact(a))?)?.sin;
    let first = primitive(e, b2, u);
    let (z, last) = if a == b {
        (u, first)
    } else {
        let z = rotation(radians(exact(b))?)?.sin;
        (z, primitive(e, b2, z))
    };
    let m = (u + z) * exact(0.5);
    let d = ONE - e * m * m;
    let p2 = (ONE - m * m).div(d)?;
    let m2 = (b2 * b2).div(d * d * d)?;
    let correction = (m * (p2 * l * l + exact(3.) * m2 * x * x)).div(exact(12.))?;
    let r2 = l * l + x * x;
    let mean = (first + last) * exact(0.5) + correction;
    Some(-l * mean.widen((exact(4.) * r2 * r2).upper()))
}

// At a trial auxiliary longitude both area and longitude contain
// the same horizontal factor. Rescale to the target longitude, then
// enclose the change of the weighted mean of H along the chord.
fn project(trial: Ball, target: Ball, residual: Ball, horizontal: Ball, t: Ball) -> Option<Ball> {
    let sign = exact(target.value.signum());
    let ratio = (target * sign).div((target + residual) * sign)?;
    let r = residual.upper();
    let q = t.upper() + 1.1 * r;
    Some((trial * ratio).widen(0.28 * target.upper() * horizontal.upper() * q * r))
}
