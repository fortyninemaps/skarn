//! Geodesics with explicit measurement limits. Integrate short Taylor
//! polynomials in squared height on the auxiliary sphere. See docs/math.md,
//! “Polynomial point queries” for truncation, residual and roundoff bounds.
use super::{Shortest, local::longitude_estimate};
use crate::numeric::{Interval, Scale, direction, longitude_delta, rounded_bearing};
use crate::{Degrees, Metres, Point};
use std::f64::consts::PI;

// Absolute arithmetic allowances in units of the equatorial radius
// or radians. Inverse errors also depend on the tangent norm.
const UNIT: f64 = 1e-13;
const WALK_PAD: f64 = 3e-12;
// Keep the conversion in each checked rotation to one multiplication.
const DEG: f64 = 180. / PI;

pub(super) struct Polynomial {
    c: f64,
    e: f64,
    f: f64,
    terms: [(f64, f64); 6],
}

struct Integrals {
    length: f64,
    drift: f64,
    jacobi: f64,
    length_error: f64,
    drift_error: f64,
}

#[derive(Clone, Copy)]
struct Latitude {
    z: f64,
    b: f64,
}

impl Polynomial {
    pub(super) fn new(f: f64) -> Self {
        let c = 1. - f;
        let e = f * (2. - f);
        let ratio = e / (c * c);
        // w = sqrt(c² + E y), (1-y)g = 1-w. Form the small
        // constant g(0) directly from the supplied flattening.
        let (mut w, mut g) = (c, f);
        let terms = std::array::from_fn(|i| {
            let j = (i + 1) as f64;
            w *= ratio * ((1.5 - j) / j);
            g -= w;
            (w, g)
        });
        Self { c, e, f, terms }
    }

    fn latitude(&self, degrees: f64) -> Latitude {
        let (sin, cos) = direction(degrees);
        let v = self.c * sin;
        let n = 1. / (v * v + cos * cos).sqrt();
        Latitude {
            z: v * n,
            b: cos * n,
        }
    }

    fn speed(&self, z: f64) -> f64 {
        (self.c * self.c + self.e * z * z).sqrt()
    }

    // Karney (2013), eqs. (7)–(9) and (40). The derivative of
    // z^(2j-1) r supplies the boundary terms of the moment recurrence.
    // Only the Newton proposal uses the integral of 2y w'(y).
    #[inline]
    fn integrate(&self, t: f64, z: f64, r: f64, z2: f64, r2: f64) -> Integrals {
        let q = z * z + r * r;
        let (mut a, mut b) = (z * r, z2 * r2);
        let mut m = t;
        let (mut length, mut drift, mut jacobi) = (self.c * t, self.f * t, 0.);
        let short = self.f.abs() <= 0.004;
        for (i, &(w, g)) in self.terms.iter().enumerate() {
            if i == 4 && short {
                break;
            }
            let k = (2 * (i + 1)) as f64;
            m = ((k - 1.) * q * m + (a - b)) * (1. / k);
            length += w * m;
            drift += g * m;
            jacobi += k * w * m;
            a *= z * z;
            b *= z2 * z2;
        }
        let (dw, dg) = if short {
            (1e-12, 6e-15)
        } else {
            (3.8e-12, 1.4e-13)
        };
        Integrals {
            length,
            drift,
            jacobi,
            length_error: t * dw,
            drift_error: t * dg,
        }
    }

    pub(super) fn walk(
        &self,
        start: Point,
        bearing: f64,
        length: f64,
        budget: f64,
    ) -> Option<Point> {
        if budget < WALK_PAD || start.latitude.abs() == 90. || !(0. ..=21.).contains(&length) {
            return None;
        }
        let Latitude { z, b } = self.latitude(start.latitude);
        let (east, north) = direction(bearing % 360.);
        let (r, u) = (b * north, b * east);
        let t = length / (self.c * self.c + 0.5 * self.e * (z * z + r * r)).sqrt();
        if t > 20. {
            return None;
        }
        let (s, k) = direction((t * DEG) % 360.);
        let (z2, r2) = (z * k + r * s, r * k - z * s);
        let p = self.integrate(t, z, r, z2, r2);

        // One Newton step on the cubic distance increment. Check the
        // residual at the proposed shift, including both quartic tails.
        let rem = p.length - length;
        let w = self.speed(z2);
        let w1 = self.e * z2 * r2 / w;
        let w2 = (self.e * (r2 * r2 - z2 * z2) - w1 * w1) / w;
        let h0 = -rem / w;
        let h = h0 - h0 * h0 * (0.5 * w1 + h0 * w2 / 6.) / (w + h0 * (w1 + 0.5 * h0 * w2));
        if h.abs() > 0.012 {
            return None;
        }
        let increment = |v, v1, v2| h * (v + h * (0.5 * v1 + h * v2 / 6.));
        let h2 = h * h;
        let error = (rem + increment(w, w1, w2)).abs()
            + p.length_error
            + p.drift_error
            + 0.004 * h2 * h2
            + WALK_PAD;
        if error > budget {
            return None;
        }
        let g = self.e / (1. + w);
        let g1 = -g * w1 / (1. + w);
        let g2 = -(2. * g1 * w1 + g * w2) / (1. + w);
        let drift = u * (p.drift + increment(g, g1, g2));
        let (s, k) = direction(((t + h) * DEG) % 360.);
        let (x, y, z2) = (b * k - z * north * s, east * s, z * k + r * s);
        let lat = z2.atan2(self.c * (x * x + y * y).sqrt());
        let lon = start.longitude + (y.atan2(x) - drift).to_degrees();
        let point = Point::new(lon, lat.to_degrees()).ok()?;

        // Verify the actual rounded coordinates, including wrapping.
        // The reduced-sphere chord stays well conditioned at either pole.
        let end = self.latitude(point.latitude);
        let omega = point.longitude - start.longitude + drift * DEG;
        let (sin, cos) = direction(omega % 360.);
        let chord = (x - end.b * cos).abs() + (y - end.b * sin).abs() + (z2 - end.z).abs();
        if chord > 0.001 || error + 1.03 * chord > 0.999 * budget {
            return None;
        }
        #[cfg(feature = "bench-counters")]
        crate::bench_counters::polynomial(1);
        Some(point)
    }
}

// An interior trial with a verified root within radius of its auxiliary
// longitude. The lower bound on sin(arc) holds throughout that window.
struct Trial {
    radius: f64,
    lower: f64,
    length: f64,
    length_error: f64,
    east: f64,
    north: f64,
    east_step: f64,
    north_step: f64,
}

impl Trial {
    fn distance(&self, scale: Scale, limit: Metres, budget: f64) -> Option<f64> {
        let error = self.length_error + 0.25 * self.radius * self.radius / self.lower;
        if error > budget {
            return None;
        }
        let arc = Interval::<f64>::from(self.length).widen(&Interval::from(error));
        scale.length(&arc, Some(limit)).ok()
    }

    fn bearing(&self, limit: Degrees) -> Option<f64> {
        if 60. * self.radius > self.lower * limit.get() {
            return None;
        }
        // Propose the tangent after a linearised longitude step. Verify
        // the wrapped degrees against the original tangent so neither
        // the step nor the library atan2 needs an accuracy assumption.
        let az = (self.east - self.east_step)
            .atan2(self.north - self.north_step)
            .to_degrees();
        let az = if az < 0. { az + 360. } else { az };
        if !(0. ..=360.).contains(&az) {
            return None;
        }
        let (sin, cos) = direction(az);
        if self.east * sin + self.north * cos < 0.99 * self.lower {
            return None;
        }
        let cross = self.east * cos - self.north * sin;
        let error = 60. * (cross.abs() + UNIT + self.radius) / self.lower;
        let angle = Interval::<f64>::from(az).widen(&Interval::from(error));
        rounded_bearing(&angle, Some(limit)).ok()
    }
}

impl Polynomial {
    fn solve<T>(&self, path: &Shortest, mut accept: impl FnMut(&Trial) -> Option<T>) -> Option<T> {
        let (start, end) = (path.start, path.end);
        let dl = longitude_delta(start.longitude, end.longitude).high;
        if dl == 0. || dl.abs() == 180. || start.latitude.abs() == 90. || end.latitude.abs() == 90.
        {
            return None;
        }
        let target = dl.abs() * (PI / 180.);
        let Latitude { z, b } = self.latitude(start.latitude);
        let Latitude { z: z2, b: b2 } = self.latitude(end.latitude);
        let w1 = self.speed(z);
        let w2 = self.speed(z2);
        let mut omega = if target < 1.6 {
            target + longitude_estimate(self.c, self.e, (z, b), (z2, b2), target).drift
        } else {
            target
        };
        for _iteration in 1..=5 {
            if !(0. ..PI).contains(&omega) {
                return None;
            }
            let (sin, cos) = direction(omega * DEG);
            let east = b2 * sin;
            let north = b * z2 - z * b2 * cos;
            let s = (east * east + north * north).sqrt();
            if s < 0.005 {
                return None;
            }
            let k = z * z2 + b * b2 * cos;
            let arc = s.atan2(k);
            if !(0. ..=PI).contains(&arc) {
                return None;
            }
            let (sa, ca) = direction(arc * DEG);
            if (s - sa).abs() + (k - ca).abs() > 1e-14 {
                return None;
            }
            let inv = 1. / s;
            let r = b * north * inv;
            let r2 = r * k - z * s;
            let u = b * east * inv;
            let p = self.integrate(arc, z, r, z2, r2);
            let residual = omega - target - u * p.drift;

            // Karney (2013), eqs. (38)–(40) and (46). Use the reduced
            // length only for a proposal. The root check below uses
            // the independent lower bound F' > 1/2 on the whole window.
            let q = z * z + r * r;
            let slope = if q > 1e-24 {
                w1 + (self.e * r * z2 * (z * r2 + r * z2) / (w1 + w2) - r * r2 * p.jacobi * inv) / q
            } else {
                self.c
            };
            let step = residual / slope;
            let radius = 2. * (residual.abs() + p.drift_error + UNIT * (1. + 0.15 * inv));
            let lower = s - radius - 1e-12;
            if radius < 0.1 * s
                && radius < omega
                && omega + radius < PI
                && (self.f >= 0. || 0.021 * (arc + radius + UNIT) < 0.45 * lower)
            {
                let sign = dl.signum();
                let trial = Trial {
                    radius,
                    lower,
                    // First variation along the terminal parallel
                    // (Lang, Theorem 1.15). The remainder is quadratic.
                    length: p.length - u * residual,
                    length_error: p.length_error + p.drift_error + UNIT * (4. + inv),
                    east: sign * east,
                    north,
                    east_step: sign * b2 * cos * step,
                    north_step: z * east * step,
                };
                if let Some(value) = accept(&trial) {
                    #[cfg(feature = "bench-counters")]
                    crate::bench_counters::polynomial(_iteration);
                    return Some(value);
                }
            }
            let next = omega - step;
            if next == omega {
                break;
            }
            omega = next;
        }
        None
    }

    pub(super) fn distance(&self, path: &Shortest, scale: Scale, limit: Metres) -> Option<f64> {
        let budget = scale.arc_budget(limit);
        if budget < 5. * UNIT {
            return None;
        }
        self.solve(path, |trial| trial.distance(scale, limit, budget))
    }

    pub(super) fn bearing(&self, path: &Shortest, limit: Degrees) -> Option<f64> {
        if limit.get() < 120. * UNIT {
            return None;
        }
        self.solve(path, |trial| trial.bearing(limit))
    }

    pub(super) fn inverse(
        &self,
        path: &Shortest,
        scale: Scale,
        linear: Metres,
        angular: Degrees,
    ) -> Option<(f64, f64)> {
        let budget = scale.arc_budget(linear);
        if budget < 5. * UNIT || angular.get() < 120. * UNIT {
            return None;
        }
        let (mut distance, mut bearing) = (None, None);
        self.solve(path, |trial| {
            distance = distance.or_else(|| trial.distance(scale, linear, budget));
            bearing = bearing.or_else(|| trial.bearing(angular));
            distance.zip(bearing)
        })
    }
}
