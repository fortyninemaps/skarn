//! Short geodesics. A scalar proposal is accepted only after bounding
//! the ellipsoidal residual, the output errors and the branch. See
//! ALGO.md for the quadrature and arithmetic error budgets.
//!
//! Inline the arithmetic into the caller's CPU feature context in release
//! builds. Forcing the same inlining without optimisation creates large
//! stack frames for the intermediate compensated values.
mod batch;

use super::Shortest;
use crate::numeric::{
    Degrees, Double, Scale,
    ball::{Ball, exact},
    lanes::Lanes,
    longitude_delta, rounded_angle,
};
use crate::{Point, Spheroid};

const ONE: Ball = exact(1.);

#[derive(Clone, Copy)]
struct Rotation<T = f64> {
    sin: Ball<T>,
    cos: Ball<T>,
}

// Split only where lanes need different polynomial degrees or quadrature
// rules. A lane always gets the same expression it would evaluate alone.
#[cfg_attr(not(debug_assertions), inline(always))]
fn by_order<T: Lanes>(
    limit: T,
    order: impl Fn(f64) -> usize,
    evaluate: impl Fn(usize) -> Option<(Ball<T>, Ball<T>)>,
) -> Option<(Ball<T>, Ball<T>)> {
    let rule = |i| order(limit.lane(i));
    let mut result = None;
    for i in 0..T::WIDTH {
        let n = rule(i);
        if (0..i).any(|j| rule(j) == n) {
            continue;
        }
        let (a, b) = evaluate(n)?;
        let choose = |x: Ball<T>, y: Ball<T>| {
            Ball::from_fn(|j| if rule(j) == n { x.lane(j) } else { y.lane(j) })
        };
        result = Some(match result {
            None => (a, b),
            Some((c, d)) => (choose(a, c), choose(b, d)),
        });
    }
    result
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn radians<T: Lanes>(degrees: Ball<T>) -> Option<Ball<T>> {
    (degrees * Ball::splat(Ball::PI)).div(Ball::splat(exact(180.)))
}

// Keep a single shared copy of the scalar rotation routine. The packed
// solver supplies its own instantiation of the same calculation.
fn rotation(angle: Ball) -> Option<Rotation> {
    rotate(angle)
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn rotate<T: Lanes>(angle: Ball<T>) -> Option<Rotation<T>> {
    let k = T::from_fn(|i| (angle.value.lane(i) / std::f64::consts::FRAC_PI_2).round());
    let mut x = angle - Ball::exact(k * 0.5) * Ball::splat(Ball::PI);
    let limit = x.upper();
    x.value = x
        .value
        .checked(|i| (-7.0..7.0).contains(&angle.value.lane(i)) && limit.lane(i) < 0.8)?;
    let degree = |x| {
        if x < 0.001 {
            3
        } else if x < 0.13 {
            7
        } else {
            11
        }
    };
    let (sin, cos) = by_order(
        limit,
        degree,
        #[cfg_attr(not(debug_assertions), inline(always))]
        |n| Some(series(x, n)),
    )?;
    let component = |sin: Ball<T>, cos: Ball<T>| {
        Ball::from_fn(
            #[cfg_attr(not(debug_assertions), inline(always))]
            |i| match (k.lane(i) as i32).rem_euclid(4) {
                0 => sin.lane(i),
                1 => cos.lane(i),
                2 => -sin.lane(i),
                _ => -cos.lane(i),
            },
        )
    };
    Some(Rotation {
        sin: component(sin, cos),
        cos: component(cos, -sin),
    })
}

// The library angle is a proposal modulo a turn. Verify the quadrant
// with a positive dot product and bound atan(t) − t by |t|³.
#[cfg_attr(not(debug_assertions), inline(always))]
fn atan2<T: Lanes>(
    y: Ball<T>,
    x: Ball<T>,
    rotate: impl Fn(Ball<T>) -> Option<Rotation<T>>,
) -> Option<Ball<T>> {
    let proposal = T::from_fn(|i| y.value.lane(i).atan2(x.value.lane(i)));
    let a = Ball::exact(proposal.checked(|i| proposal.lane(i).abs() <= 3.15)?);
    let Rotation { sin, cos } = rotate(a)?;
    let mut t = (y * cos - x * sin).div(x * cos + y * sin)?;
    let bound = t.upper();
    t.value = t.value.checked(|i| bound.lane(i) <= 1e-9)?;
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

    #[cfg_attr(not(debug_assertions), inline(always))]
    fn latitude<T: Lanes>(
        &self,
        phi: T,
        rotate: impl Fn(Ball<T>) -> Option<Rotation<T>>,
    ) -> Option<(Rotation<T>, Ball<T>)> {
        let Rotation { sin, cos } = rotate(radians(Ball::exact(phi))?)?;
        let y = Ball::splat(self.b) * sin;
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
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn integrate<T: Lanes>(
        &self,
        z: Ball<T>,
        rate: Ball<T>,
        mut arc: Ball<T>,
    ) -> Option<(Ball<T>, Ball<T>)> {
        let a = arc.upper();
        arc.value = arc.value.checked(|i| a.lane(i) <= 0.125)?;
        if self.f.value == 0. {
            return Some((arc, arc));
        }
        let a2 = a * a;
        let a4 = a2 * a2;
        let one = Ball::splat(ONE);
        let b = Ball::splat(self.b);
        by_order(
            a,
            |v| if v < 0.0001 { 2 } else { 5 },
            #[cfg_attr(not(debug_assertions), inline(always))]
            |n| {
                let (rule, tail): (&[_], T) = if n == 2 {
                    (&TWO, a4 * 0.0004)
                } else {
                    (&FIVE, a4 * 1e-7 * a4 * a2)
                };
                let (mut u, mut v) = (Ball::splat(exact(0.)), Ball::splat(exact(0.)));
                for &(t, w) in rule {
                    let arg = arc * Ball::splat(exact(t).widen(1e-16));
                    let (s, c) = small_rotation(arg.value);
                    let err = arg.radius() + 5e-16;
                    let (s, c) = (Ball::exact(s).widen(err), Ball::exact(c).widen(err));
                    let h = z * c + rate * s;
                    let x = Ball::splat(self.ep2) * h * h;
                    let d = x.div(one + (one + x).sqrt()?)?;
                    let weight = Ball::splat(exact(w).widen(1e-16));
                    u = u + weight * d;
                    v = v - weight * (b * d).div(one + b * (one + d))?;
                }
                Some((arc * (one + u.widen(tail)), arc * (one + v.widen(tail))))
            },
        )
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
#[cfg_attr(not(debug_assertions), inline(always))]
fn series<T: Lanes>(x: Ball<T>, n: usize) -> (Ball<T>, Ball<T>) {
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
    let (mut u, mut v) = (T::splat(0.), T::splat(0.));
    for &(a, b) in terms[full..].iter().rev() {
        u = T::splat(a.value) + xx.value * u;
        v = T::splat(b.value) + xx.value * v;
    }
    let magnitude = terms[full].1.upper();
    let padding = (xx.radius() + 1e-14) * magnitude;
    let (mut s, mut c) = (Ball::exact(u).widen(padding), Ball::exact(v).widen(padding));
    for &(a, b) in terms[..full].iter().rev() {
        s = Ball::splat(a) + xx * s;
        c = Ball::splat(b) + xx * c;
    }
    let err = T::splat(1e-24);
    let one = Ball::splat(ONE);
    (x * (one + xx * s).widen(err), (one + xx * c).widen(err))
}

// At quadrature nodes |x| < 0.126. Allow 5e-16 per component.
// Scalar proposals may use this polynomial on a wider range.
#[cfg_attr(not(debug_assertions), inline(always))]
fn small_rotation<T: Lanes>(x: T) -> (T, T) {
    let y = x * x;
    let mut s = T::splat(1. / 39916800.);
    let mut c = T::splat(1. / 3628800.);
    for j in (1..5).rev() {
        s = T::splat([0., 1. / 6., 1. / 120., 1. / 5040., 1. / 362880.][j]) - y * s;
        c = T::splat([0., 1. / 2., 1. / 24., 1. / 720., 1. / 40320.][j]) - y * c;
    }
    (x * (T::splat(1.) - y * s), T::splat(1.) - y * c)
}

pub(super) struct Solution<T = f64> {
    length: Ball<T>,
    east: Ball<T>,
    north: Ball<T>,
}

impl Solution {
    pub fn length(&self, scale: Scale) -> Option<f64> {
        scale.length(&self.length.interval::<Double>()?).ok()
    }

    pub fn bearing(&self) -> Option<f64> {
        let mut angle = degrees(atan2(self.east, self.north, rotation)?)?;
        if angle.value < 0. {
            angle = angle + exact(360.);
        }
        let v = rounded_angle(&angle.interval::<Double>()?).ok()?;
        Some(if v == 360. { 0. } else { v })
    }
}

#[derive(Clone, Copy)]
struct Input {
    start: f64,
    end: f64,
    dl: Degrees,
    dp: Degrees,
}

impl Input {
    fn new(a: Point, b: Point) -> Option<Self> {
        if a.latitude.abs() == 90. || b.latitude.abs() == 90. {
            return None;
        }
        let dl = longitude_delta(a.longitude, b.longitude);
        let dp = longitude_delta(a.latitude, b.latitude);
        if dl.high.abs() > 40. || dp.high.abs() > 7. {
            return None;
        }
        Some(Self {
            start: a.latitude,
            end: b.latitude,
            dl,
            dp,
        })
    }
}

impl Shortest {
    pub(super) fn local(&self, f: f64) -> Option<Solution> {
        let input = Input::new(self.start, self.end)?;
        Model::new(f)?.solve(|_| input, rotation)
    }
}

impl Model {
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn solve<T: Lanes>(
        &self,
        input: impl Fn(usize) -> Input,
        rotate: impl Fn(Ball<T>) -> Option<Rotation<T>> + Copy,
    ) -> Option<Solution<T>> {
        let (p, np) = self.latitude(T::from_fn(|i| input(i).start), rotate)?;
        let (q, nq) = self.latitude(T::from_fn(|i| input(i).end), rotate)?;
        let b = Ball::splat(self.b);
        let one = Ball::splat(ONE);
        let dp = Ball::exact(T::from_fn(|i| input(i).dp.high))
            + Ball::exact(T::from_fn(|i| input(i).dp.low));
        let dl = Ball::exact(T::from_fn(|i| input(i).dl.high))
            + Ball::exact(T::from_fn(|i| input(i).dl.low));
        // sin(β₂−β₁) from the exact latitude difference avoids subtracting
        // two nearly equal reduced latitudes.
        let meridian = (b * rotate(radians(dp)?)?.sin).div(np * nq)?;
        let target = radians(dl)?;
        // Keep the low part of the target. Only the correction is
        // proposed in binary64, so very short arcs retain their direction.
        let at = |r: Rotation<T>, i| Rotation {
            sin: r.sin.lane(i),
            cos: r.cos.lane(i),
        };
        let guess = T::from_fn(|i| {
            if input(i).dl.high == 0. {
                0.
            } else {
                self.longitude_guess(
                    at(p, i),
                    at(q, i),
                    meridian.value.lane(i),
                    target.value.lane(i),
                )
            }
        });
        let mut t = target + Ball::exact(guess);
        let bound = t.upper();
        t.value = t.value.checked(|i| bound.lane(i) <= 0.8)?;
        let lon = rotate(t)?;
        let east = q.cos * lon.sin;
        let north = meridian + p.sin * q.cos * (lon.sin * lon.sin).div(one + lon.cos)?;
        let s = (east * east + north * north).sqrt()?;
        let mut arc = atan2(s, p.sin * q.sin + p.cos * q.cos * lon.cos, rotate)?;
        arc.value = arc.value.checked(|i| arc.value.lane(i) > 0.)?;
        let rate = (p.cos * north).div(s)?;
        let (i1, i3) = self.integrate(p.sin, rate, arc)?;
        let correction = Ball::splat(self.f) * (p.cos * east).div(s)? * i3;
        // The longitude derivative exceeds 0.8 on this short branch.
        // Keep the root window away from zero unless the exact solution
        // is the meridian itself. The arc cap keeps cos(arc) > r.
        let residual = (Ball::exact(guess) - correction).upper() * 2.;
        let window = t.widen(residual).radius();
        let r = residual.checked(|i| {
            residual.lane(i) <= 0.01
                && (input(i).dl.high == 0. || window.lane(i) < t.value.lane(i).abs())
        })?;
        Some(Solution {
            length: (b * i1).widen(r),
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
        let (p, _) = m.latitude(start.latitude, rotation)?;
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
            (180., atan2(-y, -x, rotation)?)
        } else {
            (0., atan2(y, x, rotation)?)
        };
        let base = longitude_delta(meridian, start.longitude);
        let lon = exact(base.high) + exact(base.low) + degrees(phase - drift)?;
        let lon = lon - exact(360. * (lon.value / 360.).round());
        let lat = degrees(atan2(z, (x * x + y * y).sqrt()? * m.b, rotation)?)?;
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
