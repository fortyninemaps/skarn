//! Short geodesics from the Cartesian chord of the actual spheroid.
//! All lengths are in units of a. See docs/math.md, “Cartesian chords”
//! for the curvature, projection and binary64 error bounds.
use super::Shortest;
use crate::numeric::{Interval, Scale, direction, longitude_delta};
use crate::{LinearUnits, Point};

// Absolute allowances in the normalised Cartesian frame. The bearing
// test converts the transverse error to an angle using the chord length.
const LENGTH_PAD: f64 = 128. * f64::EPSILON;
const PROJECTION_PAD: f64 = 256. * f64::EPSILON;
const MAX_CHORD: f64 = 0.05;

fn length_error(nu: f64, square: f64, length: f64) -> f64 {
    LENGTH_PAD + square * square * ((4.5 / 24.) * nu.abs() + (0.7 / 24.) * length)
}

struct Shape {
    e2: f64,
    c2: f64,
    nu: f64,
}

#[derive(Clone, Copy)]
struct Cartesian {
    x: f64,
    y: f64,
    z: f64,
}

impl Shape {
    fn new(f: f64) -> Self {
        let e2 = f * (2. - f);
        let c2 = 1. - e2;
        Self {
            e2,
            c2,
            nu: e2 / c2,
        }
    }

    // Dispatch only. Estimate a short separation from angular differences
    // before paying for Cartesian rotations. Approximate cos(latitude)
    // by the cubic sine of the smaller colatitude. Cap longitude at 45°
    // to avoid overestimating a near-polar displacement.
    fn promising(&self, p: Point, q: Point, budget: Option<f64>) -> bool {
        let dy = p.latitude - q.latitude;
        if dy.abs() > 3.2 {
            return false;
        }
        let t = (90. - p.latitude.abs().max(q.latitude.abs())).to_radians();
        let dl = (p.longitude - q.longitude).abs();
        let dx = dl.min(360. - dl).min(45.) * t * (1. - t * t / 6.);
        // Allow for flattening and arc-to-chord contraction in degrees.
        let square = 0.00025 * (dx * dx + dy * dy);
        square < MAX_CHORD * MAX_CHORD
            && budget.is_none_or(|b| length_error(self.nu, square, square.sqrt()) <= b)
    }

    fn vertex(&self, (sin, cos): (f64, f64), (sin_lon, cos_lon): (f64, f64)) -> Cartesian {
        let n = 1. / (1. - self.e2 * sin * sin).sqrt();
        let h = n * cos;
        Cartesian {
            x: h * cos_lon,
            y: h * sin_lon,
            z: self.c2 * n * sin,
        }
    }

    fn cartesian(&self, p: Point) -> Cartesian {
        self.vertex(direction(p.latitude), direction(p.longitude))
    }

    #[inline]
    fn chord(&self, p: Cartesian, q: Cartesian) -> Option<Chord> {
        let dx = q.x - p.x;
        let dy = q.y - p.y;
        let dz = q.z - p.z;
        let square = dx * dx + dy * dy + dz * dz;
        // Avoid tiny denominators and keep the exact chord below 0.05.
        // A spherical preimage gives an arc shorter than 0.052, well
        // inside Klingenberg's injectivity bound (Abresch and Meyer,
        // 1997, Theorem 1.5). This also proves edge uniqueness.
        let length = square.sqrt();
        if !(1e-10..=MAX_CHORD - LENGTH_PAD).contains(&length) {
            return None;
        }
        let z = 0.5 * (p.z + q.z);
        let a = 1. + self.nu * (dz * dz / square);
        let b = 1. + self.nu * (1. + self.nu) * z * z;
        let rho = a / b;
        Some(Chord {
            dx,
            dy,
            dz,
            length,
            square,
            nu: self.nu,
            curvature_squared: a * rho,
            vertical_correction: rho * self.nu * square / 6.,
        })
    }
}

struct Chord {
    dx: f64,
    dy: f64,
    dz: f64,
    length: f64,
    square: f64,
    nu: f64,
    curvature_squared: f64,
    vertical_correction: f64,
}

impl Chord {
    fn arc(&self, budget: f64) -> Option<Interval<f64>> {
        let error = length_error(self.nu, self.square, self.length);
        if error > budget {
            return None;
        }
        let arc = self.length + self.curvature_squared * (self.square * self.length / 24.);
        Some(Interval::from(arc).widen(&Interval::from(error)))
    }

    fn heading(&self, (sin, cos): (f64, f64), budget: f64) -> Option<Interval<f64>> {
        let geometric = 6. * self.nu.abs() * self.square * self.length;
        if geometric * self.length + 60. * PROJECTION_PAD > 60. * budget {
            return None;
        }
        let north = cos * self.dz * (1. + self.vertical_correction) - sin * self.dx;
        let east = self.dy;
        let proposal = east.atan2(north).to_degrees();
        let az = if proposal < 0. {
            proposal + 360.
        } else {
            proposal
        };
        if !(0. ..=360.).contains(&az) {
            return None;
        }

        // Check the proposed degrees after wrapping. A positive dot
        // product chooses the branch. The cross product bounds the
        // angle without any accuracy assumption about library atan2.
        let (s, c) = direction(az);
        if north * c + east * s < 0.995 * self.length {
            return None;
        }
        let cross = east * c - north * s;
        let error = geometric + 60. * (cross.abs() + PROJECTION_PAD) / self.length;
        Some(Interval::from(az).widen(&Interval::from(error)))
    }
}

impl Shortest {
    // Put the first meridian at longitude zero. The latitude rotation
    // also gives the north unit vector for the bearing projection.
    #[inline]
    fn chord(&self, f: f64, budget: Option<f64>) -> Option<(Chord, (f64, f64))> {
        let (a, b) = (self.start.latitude, self.end.latitude);
        let shape = Shape::new(f);
        if a.abs() == 90. || b.abs() == 90. || !shape.promising(self.start, self.end, budget) {
            return None;
        }
        let dl = longitude_delta(self.start.longitude, self.end.longitude).high;
        let frame = direction(a);
        let p = shape.vertex(frame, (0., 1.));
        let q = shape.vertex(direction(b), direction(dl));
        Some((shape.chord(p, q)?, frame))
    }

    pub(super) fn chord_distance(&self, f: f64, scale: Scale, limit: LinearUnits) -> Option<f64> {
        let budget = scale.arc_budget(limit);
        if budget < LENGTH_PAD {
            return None;
        }
        let (chord, _) = self.chord(f, Some(budget))?;
        let distance = scale.length(&chord.arc(budget)?, Some(limit)).ok()?;
        #[cfg(feature = "bench-counters")]
        crate::bench_counters::point_chord();
        Some(distance)
    }

    pub(super) fn chord_bearing(&self, f: f64, scale: Scale, limit: LinearUnits) -> Option<f64> {
        let budget = scale.arc_budget(limit);
        if budget < PROJECTION_PAD {
            return None;
        }
        let (chord, frame) = self.chord(f, None)?;
        let angle = chord.heading(frame, budget)?;
        // The unscaled arc is only a lever arm. Its uncertainty does
        // not have to fit the distance budget for a bearing alone.
        let bearing = scale.bearing(&chord.arc(f64::MAX)?, &angle, limit).ok()?;
        #[cfg(feature = "bench-counters")]
        crate::bench_counters::point_chord();
        Some(bearing)
    }

    pub(super) fn chord_inverse(
        &self,
        f: f64,
        scale: Scale,
        limit: LinearUnits,
    ) -> Option<(f64, f64)> {
        let budget = scale.arc_budget(limit);
        if budget < PROJECTION_PAD {
            return None;
        }
        let (chord, frame) = self.chord(f, Some(budget))?;
        let pair = scale
            .inverse(&chord.arc(budget)?, &chord.heading(frame, budget)?, limit)
            .ok()?;
        #[cfg(feature = "bench-counters")]
        crate::bench_counters::point_chord();
        Some(pair)
    }
}

// Store one vertex across packed groups. Ring boundaries can be
// discontinuous, so check the original point before reusing a vertex.
pub(super) struct Edges {
    shape: Shape,
    budget: f64,
    previous: Option<(Point, Cartesian)>,
}

impl Edges {
    pub(super) fn new(f: f64, scale: Scale, limit: LinearUnits, count: usize) -> Option<Self> {
        let budget = scale.arc_budget(limit) / count as f64;
        (budget >= LENGTH_PAD).then(|| Self {
            shape: Shape::new(f),
            budget,
            previous: None,
        })
    }

    pub(super) fn arc(&mut self, start: Point, end: Point) -> Option<Interval<f64>> {
        if !self.shape.promising(start, end, Some(self.budget)) {
            return None;
        }
        let p = match self.previous {
            Some((last, p)) if last == start => p,
            _ => self.shape.cartesian(start),
        };
        let q = self.shape.cartesian(end);
        self.previous = Some((end, q));
        self.shape.chord(p, q)?.arc(self.budget)
    }
}
