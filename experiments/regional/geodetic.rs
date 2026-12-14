// Timing prototype only. The midpoint solve, Taylor truncation and binary64
// arithmetic of the curvature correction are NOT enclosed by the Ball.
// Insert after edges.rs in the regional benchmark harness.
const MAX_K: usize = 14;

#[derive(Default)]
struct LatitudeSeries {
    y: [f64; MAX_K + 3],
    x: [f64; MAX_K + 1],
    xx: [f64; MAX_K + 1],
}

impl LatitudeSeries {
    #[inline]
    fn expand(&mut self, c2: f64, l2: f64, m: f64, n: f64, degree: usize) -> f64 {
        let energy = l2 * m * m + n * n * c2 * (1. + m * m) / (1. + c2 * m * m);
        let k = (1. - c2) / c2 * (energy + l2);
        self.y[0] = m;
        self.y[1] = n;
        let mut h = [0.; MAX_K + 1];
        let den = 1. / ((1. + m * m) * (1. + m * m));
        for j in 0..=degree {
            let mut x = if j == 0 { 1. } else { 0. };
            for i in 0..=j {
                x += self.y[i] * self.y[j - i];
            }
            self.x[j] = x;
            let mut xx = 0.;
            for i in 0..=j {
                xx += self.x[i] * self.x[j - i];
            }
            self.xx[j] = xx;
            let mut q = self.y[j];
            for i in 1..=j {
                q -= self.xx[i] * h[j - i];
            }
            h[j] = q * den;
            self.y[j + 2] = -(l2 * self.y[j] + k * h[j]) / ((j + 1) * (j + 2)) as f64;
        }
        energy
    }

    #[inline]
    fn mean(&self, c2: f64, l2: f64, energy: f64, degree: usize) -> f64 {
        let e = 1. - c2;
        let mut v = [0.; MAX_K + 1];
        let mut b = [0.; MAX_K + 1];
        let mut jd = [0.; MAX_K + 1];
        let mut num = [0.; MAX_K + 1];
        let d0 = e + c2 * self.x[0];
        jd[0] = 1. / (self.x[0].sqrt() * d0 * d0);
        let mut result = 0.;
        for j in 0..=degree {
            v[j] = c2 * self.xx[j] + e * self.x[j];
            b[j] = j as f64 * (1.25 * c2 * self.xx[j] + 0.5 * e * self.x[j]);
            let mut k = 0.;
            let mut yx = 0.;
            for i in 1..=j {
                k += (b[i] + (j - i) as f64 * v[i]) * jd[j - i];
                yx += self.y[i] * self.x[j - i];
            }
            if j > 0 {
                jd[j] = -k / (j as f64 * v[0]);
            }
            yx += self.y[0] * self.x[j];
            num[j] = (l2 + 3. * c2 * energy + 2. * c2 * l2) * self.y[j] - 2. * c2 * l2 * yx;
            if j % 2 == 0 {
                let mut term = 0.;
                for i in 0..=j {
                    term += num[i] * jd[j - i];
                }
                result += term / ((j + 1) * (j + 3)) as f64;
            }
        }
        result
    }
}

fn regional_edge(f: f64, a: f64, b: f64, dl: Degrees) -> Option<Ball> {
    if dl.high.abs() > 2.8 || (a - b).abs() > 2.8 || a.abs().max(b.abs()) > 60. {
        return None;
    }
    let f = exact(f);
    let c2 = (ONE - f) * (ONE - f);
    let e = f * (exact(2.) - f);
    let endpoint = |lat| {
        let t = rotation(radians(exact(lat))?)?;
        Some((t.sin.div(t.cos)?, primitive(e, c2, t.sin)))
    };
    let (y0, h0) = endpoint(a)?;
    let (y1, h1) = if a == b { (y0, h0) } else { endpoint(b)? };
    let l = radians(exact(dl.high) + exact(dl.low))?;
    let l2 = l.value * l.value * 0.25;
    let p = (y0 + y1).value * 0.5;
    let q = (y1 - y0).value * 0.5;
    let degree = if a == b && dl.high.abs() <= 2. {
        6
    } else if a.abs().max(b.abs()) <= 25. && dl.high.abs() <= 2.5 && (a - b).abs() <= 2.21 {
        8
    } else {
        MAX_K
    };
    let mut m = p;
    let mut n = q;
    let mut s = LatitudeSeries::default();
    for k in 0..7 {
        let order = (2 * k).min(degree);
        s.expand(c2.value, l2, m, n, order);
        let mut u = 0.;
        let mut v = 0.;
        for j in (2..=order + 2).step_by(2) {
            u += s.y[j];
            if j >= 4 {
                v += s.y[j - 1];
            }
        }
        let m2 = p - u;
        let n2 = q - v;
        if m == m2 && n == n2 && order >= 4 {
            break;
        }
        m = m2;
        n = n2;
    }
    let energy = s.expand(c2.value, l2, m, n, degree);
    let mean = s.mean(c2.value, l2, energy, degree);
    Some(-l * ((h0 + h1) * exact(0.5) + exact(mean)))
}
