//! One bounded trial on an ordinary arc. Keep the correction limbs
//! through the residual and charge the Taylor remainders derived in
//! docs/math.md. Inconclusive checks leave the general solver in control.
use super::{
    Ball, Metres, Model, ONE, Point, Rotation, Rule, Shortest, Solution, Spheroid, WalkGoal, atan2,
    exact, longitude_delta, radians, rotation,
};
use crate::geodesic::series::{Integrals, Model as SeriesModel, MomentArc};

impl Model {
    // Karney (2013), equations (5)–(14). The height and its derivative
    // give the sine and cosine of the starting phase up to a common scale.
    fn frame(&self, z: Ball, rate: Ball, arc: Ball, turn: Rotation) -> Option<MomentArc> {
        let amplitude2 = z * z + rate * rate;
        let amplitude = amplitude2.sqrt()?;
        let s = z.div(amplitude)?;
        let c = rate.div(amplitude)?;
        Some(MomentArc {
            k2: self.ep2 * amplitude2,
            start: (s, c),
            end: (s * turn.cos + c * turn.sin, c * turn.cos - s * turn.sin),
            arc,
            sin_arc: turn.sin,
        })
    }

    // Two scalar Newton steps propose an arc. No error bound depends
    // on the quadrature or the library rotations used to make the guess.
    fn arc_guess(&self, z: f64, rate: f64, target: f64) -> f64 {
        let speed = |v: f64| {
            let (s, c) = v.sin_cos();
            let h = z * c + rate * s;
            (1. + self.ep2.value * h * h).sqrt()
        };
        let mut t = target;
        for _ in 0..2 {
            let mean: f64 = Rule::Three
                .nodes()
                .iter()
                .map(|&(v, w)| w * speed(t * v))
                .sum();
            t += (target - t * mean) / speed(t);
        }
        t
    }

    fn continental_arc(
        &self,
        series: &SeriesModel<f64>,
        z: Ball,
        rate: Ball,
        target: Ball,
    ) -> Option<(Ball, Ball)> {
        let t = self.arc_guess(z.value, rate.value, target.value);
        if !(0.1..0.9).contains(&t) {
            return None;
        }
        let trial = exact(t);
        let path = self.frame(z, rate, trial, rotation(trial)?)?;
        let Integrals { i1, i3, .. } = series.bounded_moments(&path)?;
        let d2 = (ONE + path.k2 * path.end.0 * path.end.0).sqrt()?;
        let residual = i1 - target;
        let step = residual.div(d2)?;
        let drift_rate = (ONE + self.b).div(ONE + self.b * d2)?;
        let r = residual.upper();
        let r2 = r * r;
        Some((
            (trial - step).widen(0.015 * r2),
            (i3 - drift_rate * step).widen(0.025 * r2),
        ))
    }
}

impl Spheroid {
    pub(in crate::geodesic) fn continental_walk(
        &self,
        start: Point,
        bearing: f64,
        distance: f64,
        limit: Option<Metres>,
    ) -> Option<Point> {
        let radius = self.equatorial_radius();
        let length = distance / radius;
        if length <= 0.17 || length > 0.8 || start.latitude.abs() == 90. || self.flattening() == 0.
        {
            return None;
        }
        let model = Model::new(self.flattening())?;
        let target = model.walk_target(distance, radius)?;
        let goal = limit.map_or(WalkGoal::AngularLimit, WalkGoal::Position);
        model.walk(start, bearing, radius, goal, |z, rate, _| {
            model.continental_arc(&self.0.models.binary, z, rate, target)
        })
    }
}

impl Shortest {
    pub(in crate::geodesic) fn continental_inverse(
        &self,
        series: &SeriesModel<f64>,
    ) -> Option<Solution> {
        let (a, b) = (self.start, self.end);
        let delta = longitude_delta(a.longitude, b.longitude);
        // Avoid building a trial for distant pairs. Large longitude
        // differences remain useful at high latitudes.
        if series.flattening == 0.
            || a.latitude.abs() == 90.
            || b.latitude.abs() == 90.
            || (a.latitude - b.latitude).abs() > 55.
            || (delta.high.abs() > 90. && a.latitude.abs().min(b.latitude.abs()) < 30.)
            || delta.high == 0.
            || delta.opposite()
        {
            return None;
        }
        let model = Model::new(series.flattening)?;
        let latitude = |lat| {
            model
                .reduced_latitude(rotation(radians(exact(lat))?)?)
                .map(|(p, _)| p)
        };
        let (p, q) = (latitude(a.latitude)?, latitude(b.latitude)?);
        let target = radians(exact(delta.high) + exact(delta.low))?;
        // The short-arc proposal only selects a trial. The signed
        // residual below checks it independently, even for |t| > π/2.
        let g = model.longitude_guess(
            (p.sin.value, p.cos.value),
            (q.sin.value, q.cos.value),
            target.value,
        );
        let t = target + exact(g);
        let lon = rotation(t)?;
        let east = q.cos * lon.sin;
        let north = p.cos * q.sin - p.sin * q.cos * lon.cos;
        let s = (east * east + north * north).sqrt()?;
        let cos = p.sin * q.sin + p.cos * q.cos * lon.cos;
        if cos.value < 0.6 || s.value < 0.1 || s.radius() > s.value * 0.125 {
            return None;
        }
        let arc = atan2(s, cos, rotation)?;
        if arc.upper() > 0.9 {
            return None;
        }
        let spin = (p.cos * east).div(s)?;
        let rate = (p.cos * north).div(s)?;
        let path = model.frame(p.sin, rate, arc, Rotation { sin: s, cos })?;
        let Integrals { i1, i3, j } = series.bounded_moments(&path)?;
        let residual = exact(g) - model.f * spin * i3;
        let m = residual.upper();
        let window = t.widen(2. * m);
        if m > 1e-6 || window.radius() >= t.value.abs() || window.upper() >= std::f64::consts::PI {
            return None;
        }

        // F' = m₁₂ / (a sin θ), Karney (2013), equations (38)–(40), (46).
        // On the entire window F' > 0.9 and |F''| < 0.2. After one
        // Newton step the error in each tangent component is below m².
        let (s1, c1) = path.start;
        let (s2, c2) = path.end;
        let d1 = (ONE + path.k2 * s1 * s1).sqrt()?;
        let d2 = (ONE + path.k2 * s2 * s2).sqrt()?;
        let slope = model.b * (d1 + (c1 * ((d2 - d1) * s2 - c2 * j)).div(s)?);
        let step = residual.div(slope)?;
        let remainder = m * m;
        // First variation along the target parallel (Lang, Theorem 1.15).
        // Bound the two tangent components separately after the same step.
        Some(Solution {
            length: (model.b * i1 - spin * residual).widen(remainder / s.value),
            east: (east - q.cos * lon.cos * step).widen(remainder),
            north: (north - p.sin * east * step).widen(remainder),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geodesic::{Azimuth, Inverse, line::Line};
    use crate::numeric::{Angle, Fixed, Interval};

    #[test]
    fn corrected_arc_and_drift_enclose_the_prescribed_arc() {
        // Integrate at a known angle, then invert the enclosed length.
        // Compare the intervals before either output rounds to binary64.
        for (f, lat, az) in [
            (0.02, -47., 17.),
            (-0.02, 68., 131.),
            (Spheroid::wgs84().flattening(), -3., 87.),
        ] {
            let reference = SeriesModel::<Fixed<256>>::new(f);
            let (beta, _) = reference.reduced_latitude(lat).unwrap();
            let line = Line::new(&reference, &beta, &Angle::degrees(az).unwrap()).unwrap();
            let model = Model::new(f).unwrap();
            let series = SeriesModel::new(f);
            let (p, _) = model
                .reduced_latitude(rotation(radians(exact(lat)).unwrap()).unwrap())
                .unwrap();
            let rate = p.cos * rotation(radians(exact(az)).unwrap()).unwrap().cos;
            for theta in [0.17, 0.35, 0.8, 0.82] {
                let arc = Interval::from(theta);
                let path = line.path(&arc, &Angle::radians(&arc).unwrap()).unwrap();
                let target = path.integrals.i1.reduced_ball();
                let (angle, drift) = model.continental_arc(&series, p.sin, rate, target).unwrap();
                assert!(angle.interval().unwrap().encloses(&arc));
                assert!(drift.interval().unwrap().encloses(&path.integrals.i3));
            }
        }
    }

    #[test]
    fn corrected_length_and_tangent_enclose_the_inverse_root() {
        for f in [-0.02, Spheroid::wgs84().flattening(), 0.02] {
            let series = SeriesModel::new(f);
            let reference = SeriesModel::<Fixed<256>>::new(f);
            for ((x, y), (u, v)) in [
                ((-123., 49.), (-73., 40.)),
                ((44., -72.), (-53., -83.)),
                ((165., 8.), (-151., -12.)),
            ] {
                let a = Point::new(x, y).unwrap();
                let b = Point::new(u, v).unwrap();
                for (start, end) in [(a, b), (b, a)] {
                    let pair = Shortest { start, end };
                    let trial = pair.continental_inverse(&series).unwrap();
                    let Inverse::Unique {
                        length,
                        initial: Azimuth::Components { east, north },
                        ..
                    } = pair.solve(&reference).unwrap()
                    else {
                        panic!("expected a unique non-meridional route");
                    };
                    assert!(trial.length.interval().unwrap().encloses(&length));
                    assert!(trial.east.interval().unwrap().encloses(&east));
                    assert!(trial.north.interval().unwrap().encloses(&north));
                }
            }
        }
    }
}
