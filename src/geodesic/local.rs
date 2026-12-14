//! Short geodesics. A scalar proposal is accepted only after bounding
//! the ellipsoidal residual, the output errors and the branch. See
//! ALGO.md for the quadrature and arithmetic error budgets.
use super::Shortest;
use crate::numeric::{
    Double, Scale,
    ball::{Ball, exact},
    longitude_delta, rounded_angle,
};
use crate::{Point, Spheroid};

const ONE: Ball = exact(1.);

#[derive(Clone, Copy)]
struct Rotation {
    sin: Ball,
    cos: Ball,
}

fn radians(degrees: Ball) -> Option<Ball> {
    (degrees * Ball::PI).div(exact(180.))
}

fn rotation(angle: Ball) -> Option<Rotation> {
    if !(-7.0..7.0).contains(&angle.value) {
        return None;
    }
    let k = (angle.value / std::f64::consts::FRAC_PI_2).round();
    let x = angle - exact(k * 0.5) * Ball::PI;
    let limit = x.upper();
    if limit >= 0.8 {
        return None;
    }
    let n = if limit < 0.001 {
        3
    } else if limit < 0.13 {
        7
    } else {
        11
    };
    let (sin, cos) = series(x, n);
    let (sin, cos) = match (k as i32).rem_euclid(4) {
        0 => (sin, cos),
        1 => (cos, -sin),
        2 => (-sin, -cos),
        _ => (-cos, sin),
    };
    Some(Rotation { sin, cos })
}

// The library angle is a proposal modulo a turn. Verify the quadrant
// with a positive dot product and bound atan(t) − t by |t|³.
fn atan2(y: Ball, x: Ball) -> Option<Ball> {
    let a = exact(y.value.atan2(x.value));
    if a.value.abs() > 3.15 {
        return None;
    }
    let Rotation { sin, cos } = rotation(a)?;
    let t = (y * cos - x * sin).div(x * cos + y * sin)?;
    let bound = t.upper();
    if bound > 1e-9 {
        return None;
    }
    Some(a + t.widen(bound * bound * bound))
}

fn degrees(r: Ball) -> Option<Ball> {
    (r * exact(180.)).div(Ball::PI)
}

// Nodes on [0,1] and weights of the Gauss-Legendre rule.
const TWO: [(f64, f64); 2] = [(0.2113248654051871, 0.5), (0.7886751345948129, 0.5)];
const FIVE: [(f64, f64); 5] = [
    (0.046910077030668, 0.11846344252809454),
    (0.23076534494715845, 0.23931433524968324),
    (0.5, 0.28444444444444444),
    (0.7692346550528415, 0.23931433524968324),
    (0.953089922969332, 0.11846344252809454),
];

struct Model {
    b: Ball,
    ep2: Ball,
    f: Ball,
}

impl Model {
    fn new(f: f64) -> Option<Self> {
        let f = exact(f);
        let b = ONE - f;
        Some(Self {
            b,
            f,
            ep2: (f * (exact(2.) - f)).div(b * b)?,
        })
    }

    fn latitude(&self, phi: f64) -> Option<(Rotation, Ball)> {
        let Rotation { sin, cos } = rotation(radians(exact(phi))?)?;
        let y = self.b * sin;
        let norm = (cos * cos + y * y).sqrt()?;
        Some((
            Rotation {
                sin: y.div(norm)?,
                cos: cos.div(norm)?,
            },
            norm,
        ))
    }

    // On the auxiliary sphere z(s) = z cos s + rate sin s. Integrate
    // D−1 and I₃′−1 separately, retaining the leading arc exactly once.
    fn integrate(&self, z: Ball, rate: Ball, arc: Ball) -> Option<(Ball, Ball)> {
        let a = arc.upper();
        if a > 0.125 {
            return None;
        }
        if self.f.value == 0. {
            return Some((arc, arc));
        }
        let a2 = a * a;
        let a4 = a2 * a2;
        let (rule, tail): (&[_], f64) = if a < 0.0001 {
            (&TWO, 0.0004 * a4)
        } else {
            (&FIVE, 1e-7 * a4 * a4 * a2)
        };
        let (mut u, mut v) = (exact(0.), exact(0.));
        for &(t, w) in rule {
            let arg = arc * exact(t).widen(1e-16);
            let (s, c) = small_rotation(arg.value);
            let err = arg.radius() + 5e-16;
            let (s, c) = (exact(s).widen(err), exact(c).widen(err));
            let h = z * c + rate * s;
            let x = self.ep2 * h * h;
            let d = x.div(ONE + (ONE + x).sqrt()?)?;
            let weight = exact(w).widen(1e-16);
            u = u + weight * d;
            v = v - weight * (self.b * d).div(ONE + self.b * (ONE + d))?;
        }
        Some((arc * (ONE + u.widen(tail)), arc * (ONE + v.widen(tail))))
    }

    // These inexpensive estimates only select trial points. Neither
    // their accuracy nor their convergence is assumed.
    fn estimate(&self, z: f64, rate: f64, arc: f64, correction: impl Fn(f64) -> f64) -> f64 {
        let rule = if arc < 0.0001 { &TWO[..] } else { &FIVE[..] };
        let mut sum = 0.;
        for &(t, w) in rule {
            let (s, c) = small_rotation(t * arc);
            let h = z * c + rate * s;
            sum += w * correction((1. + self.ep2.value * h * h).sqrt());
        }
        arc * (1. + sum)
    }

    fn longitude_guess(&self, p: Rotation, q: Rotation, meridian: f64, target: f64) -> f64 {
        let mut t = target;
        let cc = p.cos.value * q.cos.value;
        let mut guess = 0.;
        for _ in 0..4 {
            let (s, c) = if t.abs() < 0.14 {
                small_rotation(t)
            } else {
                t.sin_cos()
            };
            let east = q.cos.value * s;
            let north = meridian + p.sin.value * q.cos.value * s * s / (1. + c);
            let norm = (east * east + north * north).sqrt();
            let arc = norm.asin();
            let rate = p.cos.value * north / norm;
            let integral = self.estimate(p.sin.value, rate, arc, |d| {
                self.b.value * (1. - d) / (1. + self.b.value * d)
            });
            guess = self.f.value * cc * s * (integral / norm);
            let residual = t - target - guess;
            let next = t - residual / (1. - self.f.value * cc);
            if t == next {
                break;
            }
            t = next;
        }
        guess
    }

    fn arc_guess(&self, z: f64, rate: f64, target: f64) -> f64 {
        let e = self.ep2.value;
        let mut t = target / (1. + e * z * z).sqrt();
        for _ in 0..2 {
            let (s, c) = small_rotation(t);
            let h = z * c + rate * s;
            t -= (self.estimate(z, rate, t, |d| d - 1.) - target) / (1. + e * h * h).sqrt();
        }
        t
    }
}

// Factorials through 22! are exactly representable.
fn series(x: Ball, n: usize) -> (Ball, Ball) {
    use std::sync::LazyLock;
    static TERMS: LazyLock<[(Ball, Ball); 11]> = LazyLock::new(|| {
        let mut factorial: f64 = 1.;
        std::array::from_fn(|i| {
            let j = 2. * (i + 1) as f64;
            factorial *= -(j - 1.) * j;
            let c = exact(factorial.signum())
                .div(exact(factorial.abs()))
                .unwrap();
            (c.div(exact(j + 1.)).unwrap(), c)
        })
    });
    let xx = x * x;
    let terms = &TERMS[..n];
    let full = if n == 11 {
        4
    } else if n == 7 {
        2
    } else {
        1
    };
    // Bound the small high-order polynomial in binary64. Its leading
    // cosine coefficient bounds both derivatives on |xx| ≤ 1.
    let (mut u, mut v) = (0., 0.);
    for &(a, b) in terms[full..].iter().rev() {
        u = a.value + xx.value * u;
        v = b.value + xx.value * v;
    }
    let magnitude = terms[full].1.upper();
    let padding = magnitude * (1e-14 + xx.radius());
    let (mut s, mut c) = (exact(u).widen(padding), exact(v).widen(padding));
    for &(a, b) in terms[..full].iter().rev() {
        s = a + xx * s;
        c = b + xx * c;
    }
    let err = 1e-24;
    (x * (ONE + xx * s).widen(err), (ONE + xx * c).widen(err))
}

// At quadrature nodes |x| < 0.126. Allow 5e-16 per component.
// Scalar proposals may use this polynomial on a wider range.
fn small_rotation(x: f64) -> (f64, f64) {
    let y = x * x;
    let mut s = 1. / 39916800.;
    let mut c = 1. / 3628800.;
    for j in (1..5).rev() {
        s = [0., 1. / 6., 1. / 120., 1. / 5040., 1. / 362880.][j] - y * s;
        c = [0., 1. / 2., 1. / 24., 1. / 720., 1. / 40320.][j] - y * c;
    }
    (x * (1. - y * s), 1. - y * c)
}

pub(super) struct Solution {
    length: Ball,
    east: Ball,
    north: Ball,
}

impl Solution {
    pub fn length(&self, scale: Scale) -> Option<f64> {
        scale.length(&self.length.interval::<Double>()?).ok()
    }

    pub fn bearing(&self) -> Option<f64> {
        let mut angle = degrees(atan2(self.east, self.north)?)?;
        if angle.value < 0. {
            angle = angle + exact(360.);
        }
        let v = rounded_angle(&angle.interval::<Double>()?).ok()?;
        Some(if v == 360. { 0. } else { v })
    }
}

impl Shortest {
    pub(super) fn local(&self, f: f64) -> Option<Solution> {
        let (a, b) = (self.start, self.end);
        if a.latitude.abs() == 90. || b.latitude.abs() == 90. {
            return None;
        }
        let dl = longitude_delta(a.longitude, b.longitude);
        let dp = longitude_delta(a.latitude, b.latitude);
        if dl.high.abs() > 40. || dp.high.abs() > 7. {
            return None;
        }
        let m = Model::new(f)?;
        let (p, np) = m.latitude(a.latitude)?;
        let (q, nq) = m.latitude(b.latitude)?;
        // sin(β₂−β₁) from the exact latitude difference avoids subtracting
        // two nearly equal reduced latitudes.
        let meridian =
            (m.b * rotation(radians(exact(dp.high) + exact(dp.low))?)?.sin).div(np * nq)?;
        let target = radians(exact(dl.high) + exact(dl.low))?;
        // Keep the low part of the target. Only the correction is
        // proposed in binary64, so very short arcs retain their direction.
        let guess = if dl.high == 0. {
            0.
        } else {
            m.longitude_guess(p, q, meridian.value, target.value)
        };
        let t = target + exact(guess);
        if !t.value.is_finite() || t.upper() > 0.8 {
            return None;
        }
        let lon = rotation(t)?;
        let east = q.cos * lon.sin;
        let north = meridian + p.sin * q.cos * (lon.sin * lon.sin).div(ONE + lon.cos)?;
        let s = (east * east + north * north).sqrt()?;
        let arc = atan2(s, p.sin * q.sin + p.cos * q.cos * lon.cos)?;
        if arc.value <= 0. {
            return None;
        }
        let rate = (p.cos * north).div(s)?;
        let (i1, i3) = m.integrate(p.sin, rate, arc)?;
        let correction = m.f * (p.cos * east).div(s)? * i3;
        // The longitude derivative exceeds 0.8 on this short branch.
        // Keep the root window away from zero unless the exact solution
        // is the meridian itself. The arc cap keeps cos(arc) > r.
        let r = 2. * (exact(guess) - correction).upper();
        if r > 0.01 || (dl.high != 0. && t.widen(r).radius() >= t.value.abs()) {
            return None;
        }
        Some(Solution {
            length: (m.b * i1).widen(r),
            east: east.widen(r),
            north: north.widen(r),
        })
    }
}

impl Spheroid {
    pub(super) fn local_walk(&self, start: Point, bearing: f64, distance: f64) -> Option<Point> {
        let radius = self.equatorial_radius();
        if !(1e-30..=0.12).contains(&(distance / radius)) || start.latitude.abs() == 90. {
            return None;
        }
        let (am, ae) = libm::frexp(radius);
        let (dm, de) = libm::frexp(distance);
        let m = Model::new(self.flattening())?;
        let target = exact(libm::scalbn(dm, de - ae)).div(exact(am) * m.b)?;
        let (p, _) = m.latitude(start.latitude)?;
        let heading = rotation(radians(exact(bearing % 360.))?)?;
        let rate = p.cos * heading.cos;
        let t = m.arc_guess(p.sin.value, rate.value, target.value);
        if !(0.0..0.125).contains(&t) {
            return None;
        }
        let arc = exact(t);
        let (i1, i3) = m.integrate(p.sin, rate, arc)?;
        let trial = rotation(arc)?;
        let h = p.sin * trial.cos + rate * trial.sin;
        let d = (ONE + m.ep2 * h * h).sqrt()?;
        let residual = i1 - target;
        let step = residual.div(d)?;
        let r = residual.upper();
        // One bounded Newton step corrects both integrals. The slope of
        // I₁ exceeds 0.97 and both second derivatives are below 0.03.
        let allowance = r * r;
        let a = rotation((arc - step).widen(allowance))?;
        let drift = m.f
            * p.cos
            * heading.sin
            * (i3 - step * (ONE + m.b).div(ONE + m.b * d)?).widen(allowance);
        let north = heading.cos * a.sin;
        let x = p.cos * a.cos - p.sin * north;
        let y = heading.sin * a.sin;
        let z = p.sin * a.cos + p.cos * north;
        // Across a pole, measure from the opposite meridian. Carry the
        // exact offset so a tiny residual survives crossing Greenwich.
        let (meridian, phase) = if x.value < 0. {
            (180., atan2(-y, -x)?)
        } else {
            (0., atan2(y, x)?)
        };
        let base = longitude_delta(meridian, start.longitude);
        let lon = exact(base.high) + exact(base.low) + degrees(phase - drift)?;
        let lon = lon - exact(360. * (lon.value / 360.).round());
        let lat = degrees(atan2(z, (x * x + y * y).sqrt()? * m.b)?)?;
        let output = |value: Ball| {
            let range = value.interval::<Double>()?;
            let (a, b) = range.scaled_endpoints(0);
            if a != b {
                return None;
            }
            rounded_angle(&range).ok()
        };
        Point::new(output(lon)?, output(lat)?).ok()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numeric::{Angle, Fixed, Interval};

    type Reference = Interval<Fixed<256>>;

    #[test]
    fn quadrature_constants_enclose_the_exact_nodes_and_weights() {
        let check = |(t, w), node: Reference, weight: Reference| {
            let pad = Reference::from(1e-16);
            assert!(Reference::from(t).widen(&pad).encloses(&node));
            assert!(Reference::from(w).widen(&pad).encloses(&weight));
        };
        let one = Reference::from(1.);
        let offset = one.over(3).sqrt().unwrap();
        check(TWO[0], one.sub(&offset).over(2), one.over(2));
        check(TWO[1], one.add(&offset).over(2), one.over(2));
        check(FIVE[2], one.over(2), Reference::from(64.).over(225));
        for (i, sign) in [(0, 1.), (1, -1.)] {
            let delta = Reference::from(10.)
                .over(7)
                .sqrt()
                .unwrap()
                .times(2. * sign);
            let offset = Reference::from(5.).add(&delta).sqrt().unwrap().over(3);
            let weight = Reference::from(322.)
                .sub(&Reference::from(70.).sqrt().unwrap().times(13. * sign))
                .over(1800);
            check(FIVE[i], one.sub(&offset).over(2), weight.clone());
            check(FIVE[4 - i], one.add(&offset).over(2), weight);
        }
    }

    #[test]
    fn rotation_enclosures_cover_series_transitions_and_quadrants() {
        for x in [
            0., 0.000999, 0.001, 0.125, 0.12999, 0.13, 0.7855, 1.58, 3.13, 6.27,
        ] {
            for x in [x, -x] {
                let r = rotation(exact(x)).unwrap();
                let angle = Angle::radians(&Reference::from(x)).unwrap();
                assert!(r.sin.interval().unwrap().encloses(&angle.sin));
                assert!(r.cos.interval().unwrap().encloses(&angle.cos));
                if x.abs() <= 0.125 {
                    let (s, c) = small_rotation(x);
                    let pad = Reference::from(5e-16);
                    assert!(Reference::from(s).widen(&pad).encloses(&angle.sin));
                    assert!(Reference::from(c).widen(&pad).encloses(&angle.cos));
                }
            }
        }
    }
}
