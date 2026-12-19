//! Compute small changes from the starting meridian and latitude. The
//! error bounds scale with the arc, even for nearly eastward walks.
//! See docs/math.md, “Walks by coordinate increments”.
use crate::numeric::ball::{Ball, exact};
use crate::{Metres, Point, Spheroid};
use std::f64::consts::PI;

const DEG: f64 = 180. / PI;
const U: f64 = f64::EPSILON * 0.5;

// Reduce in degrees before conversion. Sine through degree 17 and
// cosine through degree 16 have absolute errors below 7u on this octant.
fn direction(degrees: f64) -> (f64, f64) {
    let k = (degrees / 90.).round();
    let x = (degrees - 90. * k) * (PI / 180.);
    let q = x * x;
    let (mut s, mut c) = (0., 0.);
    for (a, b) in [
        (1. / 355_687_428_096_000., 1. / 20_922_789_888_000.),
        (1. / 1_307_674_368_000., 1. / 87_178_291_200.),
        (1. / 6_227_020_800., 1. / 479_001_600.),
        (1. / 39_916_800., 1. / 3_628_800.),
        (1. / 362_880., 1. / 40_320.),
        (1. / 5040., 1. / 720.),
        (1. / 120., 1. / 24.),
        (1. / 6., 1. / 2.),
    ] {
        s = a - q * s;
        c = b - q * c;
    }
    let (s, c) = (x * (1. - q * s), 1. - q * c);
    match (k as i32).rem_euclid(4) {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}

fn step(t: f64) -> (f64, f64) {
    let q = t * t;
    (t * (1. - q * (1. / 6.)), 1. - q * 0.5)
}

fn atan(t: f64) -> f64 {
    debug_assert!(t.abs() < 0.0007);
    let q = t * t;
    t * (1. - q * (1. / 3. - q * (1. / 5.)))
}

// Karney (2013), eqs. (5)–(14), with the factor 1−f absorbed
// into the speed so that the distance target is simply distance/a.
fn increments(f: f64, latitude: f64, bearing: f64, length: f64) -> Option<(Ball, Ball)> {
    let b = 1. - f;
    let e2 = f * (2. - f);
    let (sin, cos) = direction(latitude);
    let (east, north) = direction(bearing % 360.);
    let vertical = b * sin;
    let norm = (cos * cos + vertical * vertical).sqrt();
    let z = vertical / norm;
    let r = cos / norm;
    let rate = r * north;
    let speed = |t| {
        let (s, c) = step(t);
        let h = z * c + rate * s;
        (b * b + e2 * (h * h)).sqrt()
    };

    // A midpoint proposal followed by two-node Gauss–Legendre quadrature
    // (DLMF §3.5(v)). The fixed-point residual limits the arc error to 15u.
    let trial = length / speed(0.5 * length * norm / b);
    if !(0. ..=0.00017).contains(&trial) {
        return None;
    }
    let d1 = speed(trial * 0.2113248654051871);
    let d2 = speed(trial * 0.7886751345948129);
    let arc = length / (0.5 * (d1 + d2));
    if (arc - trial).abs() > 2e-10 * arc {
        return None;
    }
    let mean = 0.5 * (1. / (1. + d1) + 1. / (1. + d2));
    let drift = e2 * r * east * arc * mean;

    let (s, c) = step(arc);
    let n = north * s;
    let x = r * c - z * n;
    let y = east * s;
    let h = (x * x + y * y).sqrt();
    // Rationalise h − x before forming the cross and dot products
    // of the two geodetic latitude directions.
    let w = y * y / (h + x);
    let lat_y = b * (n - z * w);
    let lat_x = c + r * w - e2 * r * h;
    debug_assert!(x > 0.25 && lat_x > 0.95);
    let inv_x = 1. / x;
    let lon = (atan(y * inv_x) - drift) * DEG;
    let lat = atan(lat_y / lat_x) * DEG;
    let unit = U * arc * DEG;
    Some((
        exact(lon).widen(unit * (40. + 32. * inv_x) * inv_x),
        exact(lat).widen(unit * 56.),
    ))
}

// Ball addition keeps the TwoSum residual (Ogita et al., 2005).
// Apply Ziv's test (1991) using the smaller spacing at a power of two.
// Leave wrapping, underflow and unresolved rounding to the next solver.
fn rounded(origin: f64, increment: Ball) -> Option<f64> {
    let sum = exact(origin) + increment;
    let x = sum.value.abs();
    if !x.is_normal() || x >= 180. {
        return None;
    }
    let gap = x - f64::from_bits(x.to_bits() - 1);
    (sum.radius() < 0.5 * gap).then_some(sum.value)
}

impl Spheroid {
    pub(super) fn short_walk(
        &self,
        start: Point,
        bearing: f64,
        distance: f64,
        limit: Option<Metres>,
    ) -> Option<Point> {
        let radius = self.equatorial_radius();
        let length = distance / radius;
        // Correct rounding of both coordinates costs less than 4e−16 a
        // in surface distance. Tighter goals need a separate endpoint check.
        if !(1e-30..=0.00016).contains(&length)
            || start.latitude.abs() > 75.
            || limit.is_some_and(|l| l.get() / radius < 4e-16)
        {
            return None;
        }
        let (lon, lat) = increments(self.flattening(), start.latitude, bearing, length)?;
        Point::new(
            rounded(start.longitude, lon)?,
            rounded(start.latitude, lat)?,
        )
        .ok()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geodesic::{Problem, WalkOutput, line::Direct, series::Model};
    use crate::numeric::{Attempt, Endpoint, Fixed, Interval, Scale};

    // Compare the enclosures before rounding with the general solver's
    // moment recurrence. Starting at Greenwich isolates the longitude step.
    struct Check(Ball, Ball);

    impl WalkOutput for Check {
        type Output = ();

        fn finish<T: Endpoint>(
            &self,
            _: Scale,
            lon: Interval<T>,
            lat: Interval<T>,
            _: impl FnOnce() -> Attempt<Interval<T>>,
        ) -> Attempt<()> {
            assert!(self.0.interval().unwrap().encloses(&lon));
            assert!(self.1.interval().unwrap().encloses(&lat));
            Ok(())
        }
    }

    #[test]
    fn increments_enclose_the_general_solution() {
        let radius = 6_378_137.;
        for (latitude, bearing) in [
            (-75., -765.),
            (75., 90.),
            (75., 0.),
            (45., 44.99999999999999),
            (-45., 135.),
            (0., 270.),
            (f64::from_bits(1), -179.),
            (12., f64::MAX),
        ] {
            let start = Point::new(0., latitude).unwrap();
            for f in [-0.02, 0., 0.02] {
                let model = Model::<Fixed<256>>::new(f);
                for distance in [1e-30 * radius, 275., 0.00016 * radius] {
                    let (lon, lat) = increments(f, latitude, bearing, distance / radius).unwrap();
                    Direct {
                        series: crate::numeric::Series::Interval,
                        start,
                        bearing,
                        distance,
                        output: Check(lon, exact(latitude) + lat),
                    }
                    .evaluate(&model, Scale::new(radius))
                    .unwrap();
                }
            }
        }
    }

    #[test]
    fn rounding_keeps_the_residual_and_uses_the_narrower_gap() {
        for sign in [-1., 1.] {
            let half = sign * 2_f64.powi(-54);
            assert_eq!(rounded(sign, exact(-half)), None);
            assert_eq!(rounded(sign, exact(-half * 0.5)), Some(sign));
            assert_eq!(rounded(sign, exact(-half * 0.5).widen(half.abs())), None);
        }
        assert_eq!(rounded(0., exact(f64::from_bits(1))), None);
        assert_eq!(rounded(179., exact(1.)), None);
    }

    #[test]
    fn uncertain_rounding_and_tight_goals_need_the_next_solver() {
        let earth = Spheroid::wgs84();
        let start = Point::new(-123., 49.).unwrap();
        let walk = |d, limit| earth.short_walk(start, 85., d, limit);
        assert!(walk(500., None).is_some());
        assert_eq!(
            walk(500., Some(Metres::new(0.1).unwrap())),
            walk(500., None)
        );
        assert!(walk(500., Some(Metres::new(1e-12).unwrap())).is_none());
        assert!(walk(447., None).is_none());
    }
}
