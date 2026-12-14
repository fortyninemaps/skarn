// Experimental direct chord integral. Angle and geodesic primitives
// are private to the archived checkout. See README.md for the bounds.
fn chord_rule(g: Ball, m: Ball, n: Ball) -> Option<&'static [[f64; 4]]> {
    if UNIFORM {
        return Some(GAUSS[0].1);
    }
    for &(rho, nodes) in &GAUSS {
        let r = (rho + 1. / rho) * 0.5;
        let width = (1. + r * r) * g.upper();
        let height = m.upper() + r * n.upper();
        if width < 0.399 && height * height + width < 0.979 {
            return Some(nodes);
        }
    }
    None
}

fn authalic_g(b2: Ball, p: Ball, x: Ball) -> Ball {
    use std::sync::LazyLock;
    // G(x) = w(sqrt(x)) H(sqrt(x)) / sqrt(x).
    static COEFF: LazyLock<[Ball; 17]> = LazyLock::new(|| {
        let mut coeff = [ONE; 17];
        coeff[1] = exact(2.).div(exact(3.)).unwrap();
        coeff[2] = exact(-1.).div(exact(15.)).unwrap();
        for j in 3..=16 {
            coeff[j] = (coeff[j - 1] * exact(-2. * (j - 1) as f64))
                .div(exact((2 * j + 1) as f64))
                .unwrap();
        }
        coeff
    });
    let q = p * x;
    let poly = COEFF.iter().rev().fold(exact(0.), |s, c| s * q + *c);
    b2 * poly.widen(5e-24)
}

fn regional_edge(f: f64, a: f64, b: f64, dl: Degrees) -> Option<Ball> {
    let model = Model::new(f)?;
    let frame = |lat| model.reduced_latitude(rotation(radians(exact(lat))?)?);
    let (u, _) = frame(a)?;
    let (v, _) = if a == b { (u, ONE) } else { frame(b)? };
    let target = radians(exact(dl.high) + exact(dl.low))?;
    let guess = model.longitude_guess(
        (u.sin.value, u.cos.value),
        (v.sin.value, v.cos.value),
        target.value,
    );
    let t = target + exact(guess);
    if t.upper() > 0.075 {
        return None;
    }
    let half = exact(0.5);
    let e = model.f * (exact(2.) - model.f);
    let b2 = model.b * model.b;
    let horizontal = u.cos * v.cos;
    let m = (v.sin + u.sin) * half;
    let n = (v.sin - u.sin) * half;
    let dx = (v.cos - u.cos) * half;
    let Rotation { sin, cos } = rotation(t)?;
    let g = n * n + dx * dx + horizontal * (ONE - cos) * half;
    let y = horizontal * sin;
    let mut drift = exact(0.);
    let mut area = exact(0.);
    for &[node, low, weight, wlow] in chord_rule(g, m, n)? {
        // For equal endpoint latitudes, n=0 and both integrands are even.
        let even = UNIFORM && a == b;
        if even && node < 0. {
            continue;
        }
        let x = (exact(node) + exact(low)).widen(1e-31);
        let wt = (exact(weight) + exact(wlow)).widen(1e-31);
        let wt = if even && node > 0. {
            wt * exact(2.)
        } else {
            wt
        };
        let d = ONE - g * (ONE - x * x);
        let z0 = m + x * n;
        let z = z0.div(d.sqrt()?)?;
        let w = (b2 + e * z * z).sqrt()?;
        let poly = authalic_g(b2, model.ep2, z * z);
        drift = drift + wt.div(d * (ONE + w))?;
        area = area + (wt * poly * z).div(d - z0 * z0)?;
    }
    let drift = drift.widen(8e-24);
    let error = exact(guess) - e * y * drift;
    let r = error.upper();
    if r > 1e-6 {
        return None;
    }
    if PROJECT {
        return project(-y * area.widen(1e-21), target, error, horizontal, t);
    }
    if REFINE {
        let slope = ONE - e * horizontal * cos * drift;
        let corrected = y - horizontal * cos * error.div(slope)?;
        let q = t.upper() + 1.1 * r;
        return Some(
            -corrected.widen(r * (0.65 * r + 0.015 * q * q)) * area.widen(1e-21 + 17. * q * r),
        );
    }
    let corrected = y - horizontal * cos * error;
    Some(-corrected.widen(0.025 * r) * area.widen(1e-21 + 1.5 * r))
}
