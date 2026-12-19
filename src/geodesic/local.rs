//! Short geodesics. A scalar proposal is accepted only after bounding
//! the ellipsoidal residual, the output errors and the branch. See
//! docs/math.md for the quadrature and arithmetic error budgets.
//!
//! Inline the arithmetic into the caller's CPU feature context in release
//! builds. Forcing the same inlining without optimisation creates large
//! stack frames for the intermediate compensated values.
pub(super) mod area;
mod batch;
mod quadrature;
use quadrature::Rule;

use super::{Shortest, length::EDGE_TARGET};
use crate::numeric::{
    Degrees, Double, Interval, Scale,
    ball::{Ball, exact},
    lanes::Lanes,
    longitude_delta, rounded_angle, rounded_bearing,
};
use crate::{Metres, Point, Spheroid};

const ONE: Ball = exact(1.);

// C selects the centre precision throughout a calculation. Only distance
// and walk with explicit limits can try an uncompensated centre.
type Scalar<const C: bool> = Ball<f64, C>;

#[derive(Clone, Copy)]
struct Rotation<T = f64, const C: bool = true> {
    sin: Ball<T, C>,
    cos: Ball<T, C>,
}

// Split only where lanes need different polynomial degrees or quadrature
// rules. A lane always gets the same expression it would evaluate alone.
#[cfg_attr(not(debug_assertions), inline(always))]
fn by_order<T: Lanes, const C: bool, O: Copy + Eq>(
    limit: T,
    order: impl Fn(f64) -> O,
    evaluate: impl Fn(O) -> Option<(Ball<T, C>, Ball<T, C>)>,
) -> Option<(Ball<T, C>, Ball<T, C>)> {
    let rule = |i| order(limit.lane(i));
    let mut result = None;
    for i in 0..T::WIDTH {
        let n = rule(i);
        if (0..i).any(|j| rule(j) == n) {
            continue;
        }
        let (a, b) = evaluate(n)?;
        let choose = |x: Ball<T, C>, y: Ball<T, C>| {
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
fn radians<T: Lanes, const C: bool>(degrees: Ball<T, C>) -> Option<Ball<T, C>> {
    (degrees * Ball::splat(Ball::PI)).div(Ball::splat(exact(180.)))
}

// Share scalar rotations at each precision. The packed solver supplies
// a separate instantiation in the target CPU feature context.
fn rotation<const C: bool>(angle: Scalar<C>) -> Option<Rotation<f64, C>> {
    rotate(angle)
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn rotate<T: Lanes, const C: bool>(angle: Ball<T, C>) -> Option<Rotation<T, C>> {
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
    let component = |sin: Ball<T, C>, cos: Ball<T, C>| {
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
fn atan2<T: Lanes, const C: bool>(
    y: Ball<T, C>,
    x: Ball<T, C>,
    rotate: impl Fn(Ball<T, C>) -> Option<Rotation<T, C>>,
) -> Option<Ball<T, C>> {
    let proposal = T::from_fn(|i| y.value.lane(i).atan2(x.value.lane(i)));
    let a = Ball::exact(proposal.checked(|i| proposal.lane(i).abs() <= 3.15)?);
    let Rotation { sin, cos } = rotate(a)?;
    let mut t = (y * cos - x * sin).div(x * cos + y * sin)?;
    let bound = t.upper();
    t.value = t.value.checked(|i| bound.lane(i) <= 1e-9)?;
    Some(a + t.widen(bound * bound * bound))
}

fn degrees<const C: bool>(r: Scalar<C>) -> Option<Scalar<C>> {
    (r * Ball::exact(180.)).div(Ball::splat(Ball::PI))
}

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
    fn reduced_latitude<T: Lanes, const C: bool>(
        &self,
        Rotation { sin, cos }: Rotation<T, C>,
    ) -> Option<(Rotation<T, C>, Ball<T, C>)> {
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

    // Solve only for a proposal. The residual check below remains
    // independent of the series and this quadrature.
    fn longitude_guess(
        &self,
        (sin1, cos1): (f64, f64),
        (sin2, cos2): (f64, f64),
        target: f64,
    ) -> f64 {
        if self.f.value == 0. || target == 0. {
            return 0.;
        }
        let c = self.b.value;
        let e2 = self.f.value * (2. - self.f.value);
        let b = cos1 * cos2;
        let m = (sin1 + sin2) * 0.5;
        let n = (sin2 - sin1) * 0.5;
        let dc = (cos2 - cos1) * 0.5;
        let g0 = n * n + dc * dc;

        // Expand the longitude integral about the mean endpoint height.
        // g is the squared half chord of the auxiliary arc.
        let d = (c * c + e2 * m * m).sqrt();
        let a = e2 * b / (1. + d);
        let t0 = target / (1. - a);
        let h1 = -e2 / (2. * d * (1. + d));
        let h2 = h1 * h1 * (1. + 3. * d) / d;
        let tt = t0 * t0;
        let g = g0 + b * tt * (0.25 - tt / 48.);
        let avg = 1.
            + (2. * g * (1. + h1 * m * m) + n * n * (h1 + 2. * h2 * m * m)) / 3.
            + (8. / 15.) * g * g;
        let k = a * (1. - tt * (1. / 6. - tt / 120.)) * avg;
        let guess = target * k / (1. - k);
        let t = target + guess;
        if t.abs() < 0.0016 && g0 < 6.4e-7 {
            return guess;
        }

        // One Newton step along the great-circle chord. At chord
        // fraction v, h is the reciprocal squared length of the
        // interpolated vector. No auxiliary arc or bearing is needed.
        let (sin, cos) = if t.abs() <= 0.14 {
            small_rotation(t)
        } else {
            t.sin_cos()
        };
        let g = g0 + b * 0.5 * (1. - cos);
        let rule = if g < 1e-5 {
            Rule::Three
        } else if g < 0.0005 {
            Rule::Four
        } else {
            Rule::Five
        };
        let mut mean = 0.;
        let mut slope = 0.;
        for &(v, w) in rule.nodes() {
            let u = 4. * v * (1. - v);
            let z = m + n * (2. * v - 1.);
            let h = 1. / (1. - g * u);
            let y = e2 * z * z * h;
            let d = (c * c + y).sqrt();
            let weight = w * h / (1. + d);
            mean += weight;
            slope += weight * u * h * (1. - y / (2. * d * (1. + d)));
        }
        let v = e2 * b;
        guess + (v * sin * mean - guess) / (1. - v * (cos * mean + 0.5 * b * sin * sin * slope))
    }
}

// Factorials through 22! are exactly representable.
#[cfg_attr(not(debug_assertions), inline(always))]
fn series<T: Lanes, const C: bool>(x: Ball<T, C>, n: usize) -> (Ball<T, C>, Ball<T, C>) {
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

// At quadrature nodes |x| < 0.171. Walks use the tighter sine error
// proportional to |x| derived in docs/math.md. Scalar proposals may use
// this polynomial on a wider range.
#[cfg_attr(not(debug_assertions), inline(always))]
fn small_rotation<T: Lanes>(x: T) -> (T, T) {
    let (s, c) = corrections(x * x);
    (x * (T::splat(1.) - s), T::splat(1.) - c)
}

// 1 - sinc(x), 1 - cos(x) as polynomials in y = x².
#[cfg_attr(not(debug_assertions), inline(always))]
fn corrections<T: Lanes>(y: T) -> (T, T) {
    let mut s = T::splat(1. / 39916800.);
    let mut c = T::splat(1. / 3628800.);
    for j in (1..5).rev() {
        s = T::splat([0., 1. / 6., 1. / 120., 1. / 5040., 1. / 362880.][j]) - y * s;
        c = T::splat([0., 1. / 2., 1. / 24., 1. / 720., 1. / 40320.][j]) - y * c;
    }
    (y * s, y * c)
}

// For |x| ≤ 0.13 keep the small corrections separate. In particular,
// the north component needs 1 - cos(x) even for tiny longitude differences.
#[cfg_attr(not(debug_assertions), inline(always))]
fn small_steps<T: Lanes, const C: bool>(x: Ball<T, C>) -> (Ball<T, C>, Ball<T, C>) {
    let q = x * x;
    let (s, c) = corrections(q.value);
    let error = q.radius() * 0.51 + q.upper() * 2e-15;
    (
        x * (Ball::splat(ONE) - Ball::exact(s).widen(error)),
        Ball::exact(c).widen(error),
    )
}

// Apply the same step-size choice to the latitude difference and the
// trial longitude. In a batch each angle keeps its own error budget.
#[cfg_attr(not(debug_assertions), inline(always))]
fn steps<T: Lanes, const C: bool>(
    mut angle: Ball<T, C>,
    rotate: impl Fn(Ball<T, C>) -> Option<Rotation<T, C>>,
) -> Option<(Ball<T, C>, Ball<T, C>)> {
    let bound = angle.upper();
    angle.value = angle.value.checked(|i| bound.lane(i) <= 0.8)?;
    by_order(
        bound,
        |x| x <= 0.13,
        #[cfg_attr(not(debug_assertions), inline(always))]
        |small| {
            if small {
                Some(small_steps(angle))
            } else {
                let Rotation { sin, cos } = rotate(angle)?;
                Some((sin, Ball::splat(ONE) - cos))
            }
        },
    )
}

// The latitude difference and trial longitude screens put the auxiliary
// arc in the first quadrant. Evaluate asin(s)/s as one plus a correction,
// retaining the low limb of s in compensated calculations.
#[cfg_attr(not(debug_assertions), inline(always))]
fn short_arc<T: Lanes, const C: bool>(mut q: Ball<T, C>) -> Option<(Ball<T, C>, Ball<T, C>)> {
    let bound = q.upper();
    q.value = q.value.checked(|i| bound.lane(i) <= 1. / 32.)?;
    let s = q.sqrt()?;
    // The first omitted term starts at q⁹ or q¹¹ respectively.
    let mut p = T::from_fn(|i| {
        const A8: f64 = 6435. / 557056.;
        if bound.lane(i) <= 1. / 64. {
            A8
        } else {
            let x = q.value.lane(i);
            A8 + x * (12155. / 1245184. + x * (46189. / 5505024.))
        }
    });
    for a in [
        143. / 10240.,
        231. / 13312.,
        63. / 2816.,
        35. / 1152.,
        5. / 112.,
        3. / 40.,
        1. / 6.,
    ] {
        p = T::splat(a) + q.value * p;
    }
    // Derivative in q, rounding of the nonconstant terms, series tail.
    let error = q.radius() * 0.18 + bound * 1e-15 + 1e-18;
    let ratio = Ball::splat(ONE) + Ball::exact(q.value * p).widen(error);
    Some((s, s * ratio))
}

pub(super) struct Solution<T = f64, const C: bool = true> {
    length: Ball<T, C>,
    east: Ball<T, C>,
    north: Ball<T, C>,
}

fn local_arc(length: Ball) -> Option<Interval<f64>> {
    if length.radius() > EDGE_TARGET * length.value {
        return None;
    }
    length.interval()
}

impl<const C: bool> Solution<f64, C> {
    pub fn length(&self, scale: Scale, limit: Option<Metres>) -> Option<f64> {
        scale.length(&self.length.interval::<Double>()?, limit).ok()
    }
}

impl Solution {
    pub fn arc(&self) -> Option<Interval<f64>> {
        local_arc(self.length)
    }

    pub fn bearing(&self, limit: Option<crate::Degrees>) -> Option<f64> {
        let mut angle = degrees(atan2(self.east, self.north, rotation)?)?;
        if angle.value < 0. {
            angle = angle + exact(360.);
        }
        rounded_bearing(&angle.interval::<Double>()?, limit).ok()
    }
}

#[derive(Clone, Copy)]
struct Input {
    start: f64,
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
        if dl.high.abs() > 40. || dp.high.abs() > 10. {
            return None;
        }
        Some(Self {
            start: a.latitude,
            dl,
            dp,
        })
    }
}

impl Shortest {
    pub(super) fn local_distance(
        &self,
        f: f64,
        scale: Scale,
        limit: Option<Metres>,
    ) -> Option<f64> {
        if limit.is_some_and(|cap| scale.allows_binary64_centre(cap)) {
            let input = Input::new(self.start, self.end)?;
            let model = Model::new(f)?;
            if let Some(result) = model
                .solve(|_| input, rotation::<false>)
                .and_then(|s| s.length(scale, limit))
            {
                return Some(result);
            }
        }
        self.local(f)?.length(scale, limit)
    }

    pub(super) fn local(&self, f: f64) -> Option<Solution> {
        let input = Input::new(self.start, self.end)?;
        Model::new(f)?.solve(|_| input, rotation)
    }
}

impl Model {
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn solve<T: Lanes, const C: bool>(
        &self,
        input: impl Fn(usize) -> Input,
        rotate: impl Fn(Ball<T, C>) -> Option<Rotation<T, C>> + Copy,
    ) -> Option<Solution<T, C>> {
        let b = Ball::splat(self.b);
        let dp = Ball::exact(T::from_fn(|i| input(i).dp.high))
            + Ball::exact(T::from_fn(|i| input(i).dp.low));
        let dl = Ball::exact(T::from_fn(|i| input(i).dl.high))
            + Ball::exact(T::from_fn(|i| input(i).dl.low));

        // Reuse the rotation needed for the exact latitude
        // difference to obtain the second geodetic latitude frame.
        let (sin, versine) = steps(radians(dp)?, rotate)?;
        let first = rotate(radians(Ball::exact(T::from_fn(|i| input(i).start)))?)?;
        let second = Rotation {
            sin: first.sin + (first.cos * sin - first.sin * versine),
            cos: first.cos - (first.sin * sin + first.cos * versine),
        };
        let (p, np) = self.reduced_latitude(first)?;
        let y2 = b * second.sin;
        let nq = (second.cos * second.cos + y2 * y2).sqrt()?;
        let q_cos = second.cos.div(nq)?;
        let meridian = (b * sin).div(np * nq)?;
        let target = radians(dl)?;

        // Only the proposal uses the second endpoint's reduced sine.
        let guess = T::from_fn(|i| {
            self.longitude_guess(
                (p.sin.value.lane(i), p.cos.value.lane(i)),
                (y2.value.lane(i) / nq.value.lane(i), q_cos.value.lane(i)),
                target.value.lane(i),
            )
        });
        let t = target + Ball::exact(guess);
        let (sin, versine) = steps(t, rotate)?;
        let east = q_cos * sin;
        let north = meridian + p.sin * q_cos * versine;
        let (s, arc) = short_arc(east * east + north * north)?;
        let rate = (p.cos * north).div(s)?;
        let (i1, i3) = self.inverse_integrals(p.sin, rate, arc)?;
        let spin = (p.cos * east).div(s)?;
        let residual = Ball::exact(guess) - Ball::splat(self.f) * spin * i3;
        // The longitude slope is > 0.8 throughout the window. Exclude
        // zero unless the exact solution is the meridian itself.
        let mismatch = residual.upper();
        let radius = mismatch * 2.;
        let window = t.widen(radius).radius();
        let sine_error = s.radius() + radius;
        let bound = mismatch.checked(|i| {
            radius.lane(i) <= 0.01
                && sine_error.lane(i) <= s.value.lane(i) * 0.125
                && (input(i).dl.high == 0. || window.lane(i) < t.value.lane(i).abs())
        })?;
        // First variation along the endpoint parallel (Lang, Theorem
        // 1.15) gives d(length/a)/dλ = spin. The check on sin(arc)
        // above bounds the remainder by |residual|² / s.value.
        Some(Solution {
            length: (b * i1 - spin * residual).widen(bound * (bound / s.value)),
            east: east.widen(bound * 2.),
            north: north.widen(bound * 2.),
        })
    }
}

impl Spheroid {
    pub(super) fn local_walk(
        &self,
        start: Point,
        bearing: f64,
        distance: f64,
        limit: Option<Metres>,
    ) -> Option<Point> {
        let radius = self.equatorial_radius();
        if !(1e-30..=0.17).contains(&(distance / radius)) || start.latitude.abs() == 90. {
            return None;
        }
        let (am, ae) = libm::frexp(radius);
        let (dm, de) = libm::frexp(distance);
        let m = Model::new(self.flattening())?;
        let target = exact(libm::scalbn(dm, de - ae)).div(exact(am) * m.b)?;
        if limit.is_some_and(|cap| Scale::new(radius).allows_binary64_centre(cap)) {
            if let Some(point) = m.walk(start, bearing, radius, limit, |z, rate, norm| {
                m.binary_walk_arc(z, rate, norm, Ball::splat(target))
            }) {
                return Some(point);
            }
        }
        m.walk(start, bearing, radius, limit, |z, rate, norm| {
            m.walk_arc(z, rate, norm, target)
        })
    }
}

impl Model {
    fn walk<const C: bool>(
        &self,
        start: Point,
        bearing: f64,
        radius: f64,
        limit: Option<Metres>,
        integrate: impl FnOnce(Scalar<C>, Scalar<C>, Scalar<C>) -> Option<(Scalar<C>, Scalar<C>)>,
    ) -> Option<Point> {
        let (p, norm) = self.reduced_latitude(rotation(radians(Ball::exact(start.latitude))?)?)?;
        let heading = rotation(radians(Ball::exact(bearing % 360.))?)?;
        let rate = p.cos * heading.cos;
        let (angle, i3) = integrate(p.sin, rate, norm)?;
        let a = rotation(angle)?;
        let drift = Ball::splat(self.f) * p.cos * heading.sin * i3;
        let north = heading.cos * a.sin;
        let x = p.cos * a.cos - p.sin * north;
        let y = heading.sin * a.sin;
        let z = p.sin * a.cos + p.cos * north;
        // Across a pole, measure from the opposite meridian. Include
        // both parts of the offset to preserve small changes near Greenwich.
        let (meridian, phase) = if x.value < 0. {
            (180., atan2(-y, -x, rotation)?)
        } else {
            (0., atan2(y, x, rotation)?)
        };
        let base = longitude_delta(meridian, start.longitude);
        let lon = Ball::exact(base.high) + Ball::exact(base.low) + degrees(phase - drift)?;
        let lon = lon - Ball::exact(360. * (lon.value / 360.).round());
        let lat = degrees(atan2(
            z,
            (x * x + y * y).sqrt()? * Ball::splat(self.b),
            rotation,
        )?)?;
        if let Some(limit) = limit {
            return Scale::new(radius)
                .position(
                    &lon.interval::<Double>()?,
                    &lat.interval::<Double>()?,
                    limit,
                )
                .ok();
        }
        // Ziv's rounding test (1991). Both endpoints must give the same
        // binary64 coordinate for this shortcut to succeed.
        let output = |value: Scalar<C>| {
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
    fn binary64_length_encloses_the_general_solver_before_scaling() {
        let point = |x, y| Point::new(x, y).unwrap();
        for f in [-0.02, 0., Spheroid::wgs84().flattening(), 0.02] {
            let model = Model::new(f).unwrap();
            let reference = crate::geodesic::Model::<Fixed<256>>::new(f);
            for (a, b) in [
                (point(-123., 49.), point(-122.999, 49.001)),
                (point(15., -3.), point(15., -3.01)),
                (point(179.1, 0.), point(-179.3, 0.)),
                (point(-179., -81.), point(153., -83.)),
                (point(35., 47.), point(44., 46.65)),
            ] {
                let input = Input::new(a, b).unwrap();
                let result = model.solve(|_| input, rotation::<false>).unwrap();
                let scale = Scale::new(6_378_137.);
                let cap = Metres::new(0.1).unwrap();
                assert!(result.length(scale, Some(cap)).is_some());
                let path = Shortest { start: a, end: b };
                let crate::geodesic::Inverse::Unique { length, .. } =
                    path.solve(&reference).unwrap()
                else {
                    panic!("non-unique short arc");
                };
                assert!(
                    result.length.interval().unwrap().encloses(&length),
                    "f={f} {a:?} {b:?}"
                );
            }
        }
    }

    #[test]
    fn short_arc_encloses_the_principal_angle() {
        for x in [
            1e-22,
            2.4e-8,
            0.0004,
            0.0115,
            0.065,
            0.124999999999,
            0.125,
            0.125000000001,
            0.15,
            0.17,
            0.17677669529663,
        ] {
            let square = exact(x) * exact(x);
            let (sine, arc) = short_arc(square).unwrap();
            let s = Reference::from(x);
            let c = Reference::from(1.).sub(&s.square()).sqrt().unwrap();
            let angle = crate::numeric::atan2(&s, &c).unwrap();
            assert!(sine.interval().unwrap().encloses(&s));
            assert!(arc.interval().unwrap().encloses(&angle));
        }
        assert!(short_arc(exact(0.)).is_none());
        // Select the longer series when the interval crosses 1/64.
        let (_, arc) = short_arc(exact(1. / 64.).widen(1e-12)).unwrap();
        for x in [1. / 64. - 1e-13, 1. / 64. + 1e-13] {
            let q = Reference::from(x);
            let s = q.sqrt().unwrap();
            let c = Reference::from(1.).sub(&q).sqrt().unwrap();
            assert!(
                arc.interval()
                    .unwrap()
                    .encloses(&crate::numeric::atan2(&s, &c).unwrap())
            );
        }
        assert!(short_arc(exact(1. / 32.).widen(1e-12)).is_none());
    }

    #[test]
    fn small_steps_bound_sine_and_one_minus_cosine_without_cancellation() {
        for x in [1e-22, 1e-9, 0.001, 0.125, 0.13] {
            for x in [x, -x] {
                let angle = Angle::radians(&Reference::from(x)).unwrap();
                let (s, v) = small_steps(exact(x));
                assert!(s.interval().unwrap().encloses(&angle.sin));
                assert!(
                    v.interval()
                        .unwrap()
                        .encloses(&Reference::from(1.).sub(&angle.cos))
                );
                assert!(v.value > 0. && v.radius() < 1e-14 * v.value);
            }
        }
    }

    #[test]
    fn rotation_enclosures_cover_series_transitions_and_quadrants() {
        for x in [
            0., 1e-30, 2.4e-8, 0.000999, 0.001, 0.125, 0.12999, 0.13, 0.17, 0.171, 0.7855, 1.58,
            3.13, 6.27,
        ] {
            for x in [x, -x] {
                let r = rotation(exact(x)).unwrap();
                let angle = Angle::radians(&Reference::from(x)).unwrap();
                assert!(r.sin.interval().unwrap().encloses(&angle.sin));
                assert!(r.cos.interval().unwrap().encloses(&angle.cos));
                let binary = rotation::<false>(Ball::exact(x)).unwrap();
                assert!(binary.sin.interval().unwrap().encloses(&angle.sin));
                assert!(binary.cos.interval().unwrap().encloses(&angle.cos));
                if x.abs() <= 0.125 {
                    let (s, c) = small_rotation(x);
                    let u = f64::EPSILON * 0.5;
                    let ds = Reference::from(2.06 * u * x.abs());
                    let dc = Reference::from(1.17 * u);
                    assert!(Reference::from(s).widen(&ds).encloses(&angle.sin));
                    assert!(Reference::from(c).widen(&dc).encloses(&angle.cos));
                } else if x.abs() <= 0.171 {
                    let (s, c) = small_rotation(x);
                    let pad = Reference::from(5e-16);
                    assert!(Reference::from(s).widen(&pad).encloses(&angle.sin));
                    assert!(Reference::from(c).widen(&pad).encloses(&angle.cos));
                }
            }
        }
    }
}
