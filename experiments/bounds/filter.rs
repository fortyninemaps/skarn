// Research prototype for the e146574 short-arc solver. See README.md.
// Compiled only in a temporary copy by run.py.
use super::*;

const U: f64 = f64::EPSILON / 2.;
const MID: [(f64, f64); 1] = [(0.5, 1.)];
const THREE: [(f64, f64); 3] = [
    (0.11270166537925831, 5. / 18.),
    (0.5, 4. / 9.),
    (0.8872983346207417, 5. / 18.),
];
const FOUR: [(f64, f64); 4] = [
    (0.06943184420297371, 0.17392742256872692),
    (0.33000947820757187, 0.32607257743127305),
    (0.6699905217924281, 0.32607257743127305),
    (0.9305681557970262, 0.17392742256872692),
];

fn nodes(arc: f64) -> &'static [(f64, f64)] {
    if arc < 1e-8 {
        &MID
    } else if arc < 0.00025 {
        &TWO
    } else if arc < 0.008 {
        &THREE
    } else if arc < 0.047 {
        &FOUR
    } else {
        &FIVE
    }
}

// Compute only the small corrections to the two means.
fn means(m: &Model, z: f64, rate: f64, arc: f64) -> (f64, f64) {
    if m.f.value == 0. {
        return (0., 0.);
    }
    let rule = nodes(arc);
    let mut mu = 0.;
    let mut nu = 0.;
    let c = m.b.value;
    for &(t, w) in rule {
        let (sin, cos) = small_rotation(t * arc);
        let h = z * cos + rate * sin;
        let x = m.ep2.value * h * h;
        let d = x / (1. + (1. + x).sqrt());
        mu += w * d;
        nu -= w * (c * d) / (1. + c * (1. + d));
    }
    (mu, nu)
}

// H(s) = asin(s)/s. Used only up to 0.12.
fn ratio(s: f64) -> f64 {
    let q = s * s;
    let mut v = 6435. / 557056.;
    for a in [
        143. / 10240.,
        231. / 13312.,
        63. / 2816.,
        35. / 1152.,
        5. / 112.,
        3. / 40.,
        1. / 6.,
    ] {
        v = a + q * v;
    }
    1. + q * v
}

fn precise(x: Ball) -> bool {
    x.value.abs() >= 1e-25 && x.radius() <= 1.24 * U * x.value.abs()
}

pub(crate) struct Trial<const HEADING: bool> {
    #[cfg(test)]
    trace: [f64; 4],
    length: Ball,
    east: f64,
    north: f64,
}

impl<const HEADING: bool> Trial<HEADING> {
    pub(crate) fn distance(&self, scale: Scale) -> Option<f64> {
        scale.length(&self.length.interval::<Double>()?).ok()
    }
}

impl Trial<true> {
    pub(crate) fn bearing(&self) -> Option<f64> {
        let a = atan2(exact(self.east), exact(self.north), rotation)?;
        let mut angle = degrees(a.widen(8.5 * U))?;
        if angle.value < 0. {
            angle = angle + exact(360.);
        }
        let v = rounded_angle(&angle.interval::<Double>()?).ok()?;
        Some(if v == 360. { 0. } else { v })
    }
}

// The trial point need not be a good approximation. Its residual is tested below.
fn proposal(m: &Model, p: Rotation, q: Rotation, meridian: f64, target: f64) -> f64 {
    let a = m.f.value * p.cos.value * q.cos.value;
    let t = target / (1. - a);
    let s2 = meridian * meridian + p.cos.value * q.cos.value * t * t;
    let z = (p.sin.value + q.sin.value) * 0.5;
    let d = (1. + m.ep2.value * z * z).sqrt();
    let k = a * (1. + (s2 - t * t) / 6.) * (1. + m.b.value) / (1. + m.b.value * d);
    target * k / (1. - k)
}

pub(crate) fn trial<const HEADING: bool>(path: &Shortest, f: f64) -> Option<Trial<HEADING>> {
    let i = Input::new(path.start, path.end)?;
    if i.dl.high.abs() > 6.5 || (f != 0. && f.abs() < 1e-12) {
        return None;
    }
    let m = Model::new(f)?;
    let (p, np) = m.latitude(i.start, rotation)?;
    let (q, nq) = m.latitude(i.end, rotation)?;
    let dp = radians(exact(i.dp.high) + exact(i.dp.low))?;
    let mer = (m.b * rotation(dp)?.sin).div(np * nq)?;
    let target = radians(exact(i.dl.high) + exact(i.dl.low))?;
    if !(precise(p.cos)
        && precise(q.cos)
        && p.sin.radius() <= 1.24 * U
        && (precise(mer) || i.dp.high == 0.)
        && m.ep2.radius() < 0.06 * U
        && m.b.radius() < 1.3 * U)
    {
        return None;
    }
    let g = if i.dl.high == 0. {
        0.
    } else if HEADING {
        m.longitude_guess(p, q, mer.value, target.value)
    } else {
        proposal(&m, p, q, mer.value, target.value)
    };
    let angle = target + exact(g);
    let t = angle.value;
    if !(t.abs() <= 0.12 && (precise(angle) || i.dl.high == 0.)) {
        return None;
    }
    let (sin, cos) = small_rotation(t);
    let east = q.cos.value * sin;
    let north = mer.value + p.sin.value * q.cos.value * (sin * sin / (1. + cos));
    let s = (east * east + north * north).sqrt();
    if !(1e-22..=0.12).contains(&s) {
        return None;
    }
    let h = ratio(s);
    let arc = s * h;
    let rate = p.cos.value * north / s;
    let (mu, nu) = means(&m, p.sin.value, rate, arc);
    let residual = g - f * (p.cos.value * east) * h * (1. + nu);
    let cap = if HEADING { U } else { 2e-8 };
    if !(residual.abs() <= cap * s && (i.dl.high == 0. || 2. * (residual.abs() + U * s) < t.abs()))
    {
        return None;
    }
    let spin = p.cos.value * east / s;
    let length = m.b.value * arc * (1. + mu) - spin * residual;
    Some(Trial {
        #[cfg(test)]
        trace: [g, residual, s, spin],
        length: exact(length).widen(25. * U * length),
        east,
        north,
    })
}

pub(super) fn integrals(m: &Model, z: Ball, rate: Ball, arc: Ball) -> Option<(Ball, Ball)> {
    if m.f.value == 0.
        || m.f.value.abs() < 1e-12
        || arc.upper() > 0.125
        || z.radius() > 2. * U
        || rate.radius() > 2. * U
        || m.ep2.radius() > 0.06 * U
        || m.b.radius() > 1.3 * U
    {
        return m.integrate(z, rate, arc);
    }
    // Only the exact binary64 trial arc in local_walk is passed here.
    let (mu, nu) = means(m, z.value, rate.value, arc.value);
    let err = (32. * m.ep2.upper() + 0.05) * U;
    Some((
        arc * (ONE + exact(mu).widen(err)),
        arc * (ONE + exact(nu).widen(err)),
    ))
}

// Walk control. Retain the production arithmetic and change only the rule
// and truncation allowance, with a small margin for evaluating that bound.
pub(super) fn tight(m: &Model, z: Ball, rate: Ball, arc: Ball) -> Option<(Ball, Ball)> {
    let a = arc.upper();
    if a > 0.125 || m.f.value == 0. {
        return m.integrate(z, rate, arc);
    }
    let rule = nodes(a);
    let norm = [12., 180., 2800., 44100., 698544.][rule.len() - 1];
    let q = (0.5 * a) * (0.5 * a);
    let tail = rule.iter().fold(9.01 * m.ep2.upper() / norm, |v, _| v * q) + 1e-200;
    let (mut u, mut v) = (exact(0.), exact(0.));
    for &(t, w) in rule {
        let arg = arc * exact(t).widen(1e-16);
        let (s, c) = small_rotation(arg.value);
        let err = arg.radius() + 5e-16;
        let h = z * exact(c).widen(err) + rate * exact(s).widen(err);
        let x = m.ep2 * h * h;
        let d = x.div(ONE + (ONE + x).sqrt()?)?;
        let weight = exact(w).widen(1e-16);
        u = u + weight * d;
        v = v - weight * (m.b * d).div(ONE + m.b * (ONE + d))?;
    }
    Some((arc * (ONE + u.widen(tail)), arc * (ONE + v.widen(tail))))
}
