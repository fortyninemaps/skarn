// Exact spherical area and polynomial moments of the regular remainder.
// Include from geodesic/local.rs after edges.rs in the experiment archive.
fn regional_edge(f: f64, a: f64, b: f64, dl: Degrees) -> Option<Ball> {
    use std::sync::LazyLock;
    static INV: LazyLock<[Ball; 34]> =
        LazyLock::new(|| std::array::from_fn(|i| ONE.div(exact(i.max(1) as f64)).unwrap()));
    static W0: LazyLock<[Ball; 11]> = LazyLock::new(|| {
        let mut c = [ONE; 11];
        for k in 1..=10 {
            c[k] = c[k - 1] * exact((2 * k) as f64) * INV[2 * k + 1];
        }
        c
    });
    let inv = &*INV;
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
    let horizontal = u.cos * v.cos;
    let m = (v.sin + u.sin) * half;
    let n = (v.sin - u.sin) * half;
    let n2 = n * n;
    let dx = (v.cos - u.cos) * half;
    let Rotation { sin, cos } = rotation(t)?;
    let g0 = n2 + dx * dx;
    // Avoid putting the absolute cosine-series width into n² / g.
    let delta = if STABLE {
        (sin * sin).div(ONE + cos)?
    } else {
        ONE - cos
    };
    let g = g0 + horizontal * delta * half;
    if g.upper() > 0.004 || model.ep2.upper() > 0.042 {
        return None;
    }
    let l = ONE - g;
    let y = (horizontal * sin).div(l)?;
    let r = n2.div(g)?;
    let amp = (m * m).div(l)? + r;
    let p = model.ep2;
    let size = if p.upper() < 0.007 { 10 } else { 16 };
    let mut d = [exact(0.); 16];
    let mut k = d;
    let e = model.f * (exact(2.) - model.f);
    d[0] = model.b * p * half;
    k[0] = e * exact(2.) * inv[3];
    k[1] = -e * p * inv[15];
    for j in 2..=size {
        d[j - 1] = d[j - 2] * p * exact(3. - (2 * j) as f64) * inv[2 * j];
        if j >= 3 {
            k[j - 1] = -k[j - 2] * p * exact((2 * j - 2) as f64) * inv[2 * j + 1];
        }
    }
    for j in (1..size).rev() {
        d[j - 1] = d[j - 1] + d[j];
        k[j - 1] = k[j - 1] + k[j];
    }
    let tail = if STABLE { 2e-24 } else { 1e-21 };
    let authalic = (model.b * model.b + k[0]).widen(tail);
    let w0 = l * W0
        .iter()
        .rev()
        .fold(exact(0.), |s, a| s * g + *a)
        .widen(if STABLE { 5e-27 } else { 1e-23 });
    let mut w = [w0, m];
    let mut drift = w0 * d[0];
    let mut area = m * k[0];
    let mut sum = m;
    let mut diff = ONE;
    for j in 2..2 * size {
        let next = m * sum + n2 * diff;
        let index = j & 1;
        let moment = (exact((j - 1) as f64) * amp * w[index] + next - r * diff) * inv[j];
        w[index] = moment;
        if index == 0 {
            drift = drift + d[j / 2] * moment;
        } else {
            area = area + k[j / 2] * moment;
        }
        diff = sum + m * diff;
        sum = next;
    }
    let error = exact(guess) - y * drift.widen(tail);
    let res = error.upper();
    if res > 1e-6 {
        return None;
    }
    let numerator = if PROJECT { sin } else { sin - error };
    let x = (m * numerator).div((ONE - g0) * (ONE + cos))?;
    if x.upper() > 0.04 {
        return None;
    }
    let q = x * x;
    let poly = (0..=7).rev().fold(exact(0.), |s, j| inv[2 * j + 1] - s * q);
    if PROJECT {
        let trial = y * area.widen(tail) - exact(2.) * authalic * x * poly.widen(3e-24);
        return project(trial, target, error, horizontal, t);
    }
    Some((y * area.widen(tail) - exact(2.) * authalic * (x * poly).widen(1e-22)).widen(0.07 * res))
}
