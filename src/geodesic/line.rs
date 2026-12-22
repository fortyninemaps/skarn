//! Position along a selected geodesic, parametrised by auxiliary arc.
//! The line frame follows Karney (2013), eqs. (5)–(14).
use super::{
    Problem, WalkOutput, WithHeading,
    series::{Integrals, Model},
};
use crate::numeric::{Angle, Attempt, Endpoint, Failure, Interval as I, Scale, Series};
use crate::{Error, Point, Spheroid};

pub(super) struct Line<'a, T> {
    model: &'a Model<T>,
    pub sin_alpha0: I<T>,
    k2: I<T>,
    start: Angle<T>,
    d1: I<T>,
}

pub(super) struct Path<T> {
    pub integrals: Integrals<I<T>>,
    pub end: Angle<T>,
    pub d2: I<T>,
}

impl<'a, T: Endpoint> Line<'a, T> {
    pub fn new(model: &'a Model<T>, beta: &Angle<T>, heading: &Angle<T>) -> Attempt<Self> {
        let sin_alpha0 = beta.cos.mul(&heading.sin);
        let north = beta.cos.mul(&heading.cos);
        let c2 = beta.sin.square().add(&north.square());
        let c = c2.sqrt()?;
        let start = if c.is_zero() {
            // An equatorial line has no distinguished equator crossing.
            Angle {
                sin: I::from(0.),
                cos: I::from(1.),
            }
        } else {
            Angle {
                sin: beta.sin.div(&c)?,
                cos: north.div(&c)?,
            }
        };
        let k2 = model.ep2.mul(&c2);
        let d1 = I::from(1.).add(&model.ep2.mul(&beta.sin.square())).sqrt()?;
        Ok(Self {
            model,
            sin_alpha0,
            k2,
            start,
            d1,
        })
    }

    pub fn path(&self, arc: &I<T>, rotation: &Angle<T>) -> Attempt<Path<T>> {
        self.path_with(arc, rotation, Series::Interval)
    }

    pub(super) fn path_with(
        &self,
        arc: &I<T>,
        rotation: &Angle<T>,
        series: Series,
    ) -> Attempt<Path<T>> {
        let start = &self.start;
        let end = Angle {
            sin: start
                .sin
                .mul(&rotation.cos)
                .add(&start.cos.mul(&rotation.sin)),
            cos: start
                .cos
                .mul(&rotation.cos)
                .sub(&start.sin.mul(&rotation.sin)),
        };
        let d2 = I::from(1.).add(&self.k2.mul(&end.sin.square())).sqrt()?;
        let integrals = self
            .model
            .integrate(&self.k2, start, &end, arc, &rotation.sin, series)?;
        Ok(Path { integrals, end, d2 })
    }

    // Rationalise D2 - D1. Subtraction would erase the whole difference
    // when the endpoints are close or the flattening is small.
    fn delta_d(&self, path: &Path<T>, rotation: &Angle<T>) -> Attempt<I<T>> {
        let a = &self.start;
        let b = &path.end;
        let sin_sum = a.sin.mul(&b.cos).add(&a.cos.mul(&b.sin));
        self.k2
            .mul(&rotation.sin)
            .mul(&sin_sum)
            .div(&self.d1.add(&path.d2))
    }

    // Karney (2013), eqs. (38)–(40). Rewriting the leading difference
    // in terms of sin(sigma12) keeps the transverse displacement relative.
    pub fn reduced_length(&self, path: &Path<T>, rotation: &Angle<T>) -> Attempt<I<T>> {
        let a = &self.start;
        let b = &path.end;
        let j = &path.integrals.j;
        let diff = self.delta_d(path, rotation)?;
        let m = self
            .d1
            .mul(&rotation.sin)
            .add(&diff.mul(&a.cos).mul(&b.sin))
            .sub(&a.cos.mul(&b.cos).mul(j));
        Ok(m.mul(&self.model.b))
    }

    // Geodesic scales from Karney (2013), eq. (39), for testing composition
    // and derivatives. The inverse only needs the reduced length.
    #[cfg(test)]
    pub fn scales(&self, path: &Path<T>, rotation: &Angle<T>) -> Attempt<(I<T>, I<T>)> {
        let a = &self.start;
        let b = &path.end;
        let j = &path.integrals.j;
        let diff = self.delta_d(path, rotation)?;
        let m12 = rotation.cos.add(
            &diff
                .mul(&b.sin)
                .sub(&b.cos.mul(j))
                .mul(&a.sin)
                .div(&self.d1)?,
        );
        let m21 = rotation.cos.sub(
            &diff
                .mul(&a.sin)
                .sub(&a.cos.mul(j))
                .mul(&b.sin)
                .div(&path.d2)?,
        );
        Ok((m12, m21))
    }

    // Karney (2013), eqs. (15)–(21). Revert the distance series through
    // sixth order only to propose an arc. The bounded moments in
    // advance_with check the residual independently of this approximation.
    fn guess(&self, target: f64) -> f64 {
        // Clenshaw (1955) summation of Σ Cⱼ sin(2jσ), j = 1..6.
        fn sine_series(s: f64, c: f64, coefficients: [f64; 6]) -> f64 {
            let twice_cos_2sigma = 2. * (c * c - s * s);
            let (mut b1, mut b2) = (0., 0.);
            for coefficient in coefficients.into_iter().rev() {
                (b1, b2) = (coefficient + twice_cos_2sigma * b1 - b2, b1);
            }
            2. * s * c * b1
        }

        let (s, c) = (self.start.sin.midpoint(), self.start.cos.midpoint());
        let k2 = self.k2.midpoint();
        let eps = k2 / (1. + (1. + k2).sqrt()).powi(2);
        let q = eps * eps;
        // Δτ = (s₁₂/b) / A₁. The starting correction maps σ₁ to τ₁.
        let delta_tau = target * (1. - eps) / (1. + q * (0.25 + q * (1. / 64. + q / 256.)));
        let c1 = [
            eps * (-0.5 + q * (3. / 16. - q / 32.)),
            q * (-1. / 16. + q * (1. / 32. - 9. * q / 2048.)),
            eps * q * (-1. / 48. + 3. * q / 256.),
            q * q * (-5. / 512. + 3. * q / 512.),
            -7. * eps * q * q / 1280.,
            -7. * q * q * q / 2048.,
        ];
        let start = sine_series(s, c, c1);

        // Rotate from σ₁ to τ₂, then revert τ₂ to σ₂. Keep the small
        // corrections together and preserve the signed arc across turns.
        let (sin, cos) = (start + delta_tau).sin_cos();
        let c1_prime = [
            eps * (0.5 + q * (-9. / 32. + 205. * q / 1536.)),
            q * (5. / 16. + q * (-37. / 96. + 1335. * q / 4096.)),
            eps * q * (29. / 96. - 75. * q / 128.),
            q * q * (539. / 1536. - 2391. * q / 2560.),
            3467. * eps * q * q / 7680.,
            38081. * q * q * q / 61440.,
        ];
        let end = sine_series(s * cos + c * sin, c * cos - s * sin, c1_prime);
        delta_tau + (start + end)
    }

    pub(super) fn advance(&self, distance: &I<T>) -> Attempt<(Angle<T>, I<T>)> {
        self.advance_with(distance, Series::Interval)
    }

    fn advance_with(&self, distance: &I<T>, series: Series) -> Attempt<(Angle<T>, I<T>)> {
        let mut target = distance.div(&self.model.b)?;
        let mut secular = I::from(0.);
        if target.midpoint() > std::f64::consts::TAU {
            let half = self.model.half_turn(&self.k2)?;
            let turns = (target.midpoint() / (2.0 * half.i1.midpoint())).round();
            target = target.sub(&half.i1.times(2. * turns));
            secular = half.i3.times(2. * turns);
        }
        // D lies between 0.97 and 1.03. A residual therefore bounds
        // the error in sigma regardless of the quality of a Newton step.
        let mut x = target.center();
        let radius = target.abs().times(0.04);
        let mut lo = target.sub(&radius);
        let mut hi = target.add(&radius);
        if T::BITS <= 100 {
            let seed = self.guess(target.midpoint());
            if seed.is_finite() {
                let guess = I::from(seed);
                if lo.below(&guess) && guess.below(&hi) {
                    x = guess;
                }
            }
        }
        let mut remaining = 12;
        loop {
            let angle = series.radians(&x)?;
            let path = self.path_with(&x, &angle, series)?;
            let residual = path.integrals.i1.sub(&target);
            let above = residual.positive();
            let contains_zero = !above && !residual.negative();
            remaining -= 1;
            if contains_zero || remaining == 0 {
                let error = residual.abs();
                let bracket = x.widen(&error.times(1.04));
                let angle = series.radians(&bracket)?;
                let i3 = if contains_zero {
                    // |dI3/dsigma| < 1.03. Enclose the remaining drift
                    // directly from the certified arc error.
                    path.integrals.i3.widen(&error.times(1.08))
                } else {
                    // At the iteration limit integrate over the entire bracket.
                    self.path_with(&bracket, &angle, series)?.integrals.i3
                };
                let drift = self.model.f.mul(&self.sin_alpha0).mul(&secular.add(&i3));
                return Ok((angle, drift));
            }
            let next = x.sub(&residual.div(&path.d2)?).center();
            if above {
                hi = x;
            } else {
                lo = x;
            }
            x = if lo.below(&next) && next.below(&hi) {
                next
            } else {
                lo.add(&hi).over(2).center()
            };
        }
    }
}

impl Spheroid {
    pub(crate) fn sample_offset(
        &self,
        origin: Point,
        bearing: f64,
        radius: f64,
    ) -> Result<Point, Error> {
        let vertex = if let Some(sphere) = self.spherical() {
            sphere.position(origin, bearing, radius)?.0
        } else {
            self.solve(Sample {
                spheroid: self,
                line: Direct {
                    series: Series::Interval,
                    start: origin,
                    bearing,
                    distance: radius,
                    output: WithHeading,
                },
            })?
        };
        // Before the cut the exact offset is already the shortest path.
        // Moving its endpoint by the two angular rounding allowances
        // changes distance by < 4e-15 a, below the 64ε a tolerance.
        // Klingenberg's bound gives at least 0.96π a, including this
        // margin (Abresch and Meyer, 1997, Theorem 1.5).
        if radius / self.equatorial_radius() < 2.9 {
            if origin.same_position(vertex) {
                return Err(Error::InvalidBufferRadius);
            }
        } else {
            self.solve(Offset {
                origin,
                bearing,
                radius,
                vertex,
            })?;
        }
        Ok(vertex)
    }
}

struct Sample<'a> {
    spheroid: &'a Spheroid,
    line: Direct,
}

impl Problem for Sample<'_> {
    const NAME: &'static str = Direct::<WithHeading>::NAME;
    type Output = Point;

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<Point> {
        // Preserve the original binary64 samples, which can affect
        // the shape of a small buffer. On its first retry the walk
        // solver can often prove unique rounding of both coordinates.
        let line = &self.line;
        if T::BITS == 100 {
            if let Some(p) = self
                .spheroid
                .local_walk(line.start, line.bearing, line.distance, None)
            {
                return Ok(p);
            }
        }
        line.evaluate(model, scale).map(|(p, _)| p)
    }
}

/// A long offset must stop before the cut, even if travelling past it
/// would shorten the return distance by less than the public tolerance.
struct Offset {
    origin: Point,
    bearing: f64,
    radius: f64,
    vertex: Point,
}

impl Problem for Offset {
    const NAME: &'static str = "buffer offset";
    type Output = ();
    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<()> {
        let distance = scale.arc(self.radius)?;
        let invalid = || Failure::Error(Error::InvalidBufferRadius);
        // K <= (0.96a)^-2, so the first cut is farther than 2.9a
        // by Klingenberg's bound (Abresch and Meyer, 1997, Theorem 1.5).
        if !distance.below(&I::from(2.9)) {
            let (beta, _) = model.reduced_latitude(self.origin.latitude)?;
            let az = Angle::degrees(self.bearing)?;
            let line = Line::new(model, &beta, &az)?;
            let half = model.b.mul(&model.half_turn(&line.k2)?.i1);
            if half.below(&distance) {
                return Err(invalid());
            }
            if !distance.below(&half) {
                return Err(Failure::Retry("auxiliary half-turn"));
            }
            // On a prolate spheroid the cut can occur before sigma=pi.
            // For an oblique geodesic it is the opposite meridian. For
            // a meridian use the first zero of the reduced length.
            if model.flattening < 0. && self.origin.latitude.abs() != 90. {
                let (arc, drift) = line.advance(&distance)?;
                let margin = if az.sin.is_zero() {
                    let sigma = crate::numeric::atan2(&arc.sin, &arc.cos)?;
                    line.reduced_length(&line.path(&sigma, &arc)?, &arc)?
                } else {
                    let correction = Angle::radians(&drift.abs())?;
                    let x = beta
                        .cos
                        .mul(&arc.cos)
                        .sub(&beta.sin.mul(&az.cos).mul(&arc.sin));
                    let y = az.sin.abs().mul(&arc.sin);
                    y.mul(&correction.cos).add(&x.mul(&correction.sin))
                };
                if margin.negative() {
                    return Err(invalid());
                }
                if !margin.positive() {
                    return Err(Failure::Retry("prolate cut point"));
                }
            }
        }
        // Check the sampled, rounded vertex as well as the ideal walk.
        let route = super::Shortest {
            start: self.origin,
            end: self.vertex,
        }
        .solve(model)?;
        let length = match route {
            super::Inverse::Unique { length, .. } => length,
            _ => return Err(invalid()),
        };
        let error = length.sub(&distance).abs();
        let tolerance = I::from(64. * f64::EPSILON);
        if error.below(&tolerance) {
            Ok(())
        } else if tolerance.below(&error) {
            Err(invalid())
        } else {
            Err(Failure::Retry("sampled offset distance"))
        }
    }
}

pub(super) struct Direct<O = WithHeading> {
    pub start: Point,
    pub bearing: f64,
    pub distance: f64,
    pub output: O,
    pub series: Series,
}

impl<O: WalkOutput> Problem for Direct<O> {
    const NAME: &'static str = "spheroidal walk";
    type Output = O::Output;
    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<Self::Output> {
        let distance = scale.arc::<T>(self.distance)?;
        let (beta, _) = model.reduce(self.series.degrees(self.start.latitude)?)?;
        let az = self.series.degrees(self.bearing)?;
        let line = Line::new(model, &beta, &az)?;
        let (arc, drift) = line.advance_with(&distance, self.series)?;
        let north = az.cos.mul(&arc.sin);
        let x = beta.cos.mul(&arc.cos).sub(&beta.sin.mul(&north));
        let y = az.sin.mul(&arc.sin);
        let z = beta.sin.mul(&arc.cos).add(&beta.cos.mul(&north));
        let lon = self
            .series
            .atan2_degrees(&y, &x)?
            .add(&I::from(self.start.longitude))
            .sub(&drift.times(180.).div(&I::pi())?);
        let turns = (lon.midpoint() / 360.).round();
        let longitude = lon.sub(&I::from(360. * turns));
        let horizontal = x.square().add(&y.square()).sqrt()?.mul(&model.b);
        let latitude = self.series.atan2_degrees(&z, &horizontal)?;
        self.output.finish(scale, longitude, latitude, || {
            let tangent = beta
                .cos
                .mul(&az.cos)
                .mul(&arc.cos)
                .sub(&beta.sin.mul(&arc.sin));
            self.series.atan2_degrees(&line.sin_alpha0, &tangent)
        })
    }
}

#[cfg(test)]
#[path = "../../tests/support/geodesics.rs"]
mod reference;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numeric::Fixed;

    const RADIUS: f64 = 6_378_137.;

    fn close(a: f64, b: f64, tolerance: f64) {
        assert!((a - b).abs() <= tolerance, "{a} vs {b}");
    }

    #[test]
    fn reverted_series_predicts_signed_reference_arcs_before_refinement() {
        // A whole-turn reduction can leave a negative distance. Reversing
        // the heading and the distance negates the same auxiliary arc.
        for (f, [lat, _, azi, _, _, _, length, arc, ..]) in reference::cases() {
            let model = Model::<f64>::new(f);
            let (beta, _) = model.reduced_latitude(lat).unwrap();
            let target = length / (RADIUS * (1. - f));
            let tolerance = if f.abs() == 0.02 { 5e-14 } else { 2e-15 };
            for (heading, sign) in [(azi, 1.), (azi + 180., -1.)] {
                let line = Line::new(&model, &beta, &Angle::degrees(heading).unwrap()).unwrap();
                close(
                    line.guess(sign * target),
                    sign * arc.to_radians(),
                    tolerance,
                );
            }
        }
    }

    // Use the published auxiliary arc to isolate the integrals and
    // Jacobi field from error in the direct and inverse iterations.
    #[test]
    fn reduced_lengths_and_scales_match_reference_arcs() {
        for (f, [lat, _, azi, _, _, _, length, arc, m, scale12, scale21]) in reference::cases() {
            let model = Model::<Fixed<128>>::new(f);
            let (beta, _) = model.reduced_latitude(lat).unwrap();
            let line = Line::new(&model, &beta, &Angle::degrees(azi).unwrap()).unwrap();
            let rotation = Angle::degrees(arc).unwrap();
            let radians = I::pi().times(arc).over(180);
            let path = line.path(&radians, &rotation).unwrap();
            let reduced = line.reduced_length(&path, &rotation).unwrap();
            let (forward, backward) = line.scales(&path, &rotation).unwrap();
            close(
                model.b.mul(&path.integrals.i1).midpoint() * RADIUS,
                length,
                3e-8,
            );
            close(reduced.midpoint() * RADIUS, m, 3e-8);
            close(forward.midpoint(), scale12, 4e-15);
            close(backward.midpoint(), scale21, 4e-15);
        }
    }

    #[test]
    fn jacobi_fields_compose_across_a_split() {
        for f in [-0.02, 0., 0.02] {
            let model = Model::<Fixed<128>>::new(f);
            let (beta, _) = model.reduced_latitude(-50.).unwrap();
            let line = Line::new(&model, &beta, &Angle::degrees(64.).unwrap()).unwrap();
            let fields = |line: &Line<'_, Fixed<128>>, arc| {
                let rotation = Angle::degrees(arc).unwrap();
                let path = line.path(&I::pi().times(arc).over(180), &rotation).unwrap();
                let m = line.reduced_length(&path, &rotation).unwrap();
                let (forward, backward) = line.scales(&path, &rotation).unwrap();
                (m, forward, backward, path)
            };
            let (m12, _, scale21, middle) = fields(&line, 47.);
            let (m13, scale13, scale31, _) = fields(&line, 152.);
            let rest = Line {
                start: middle.end,
                d1: middle.d2,
                ..line
            };
            let (m23, scale23, _, _) = fields(&rest, 105.);
            let diff = m13.sub(&m12.mul(&scale23).add(&m23.mul(&scale21)));
            assert!(!diff.positive() && !diff.negative());
            assert!(diff.abs().below(&I::from(1e-30)));
            if f == 0. {
                close(m13.midpoint(), 152_f64.to_radians().sin(), 3e-16);
                close(scale13.midpoint(), 152_f64.to_radians().cos(), 3e-16);
                close(scale31.midpoint(), scale13.midpoint(), 1e-16);
            }
        }
    }
}
