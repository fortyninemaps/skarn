//! Solve for auxiliary longitude. The unknown is measured from the
//! nearer meridian so a tiny antipodal residual survives range reduction.
use super::{Azimuth, Inverse, line::Line, series::Model};
use crate::Point;
use crate::numeric::{
    Angle, Attempt, Degrees, Endpoint, Failure, Interval as I, Series, longitude_delta,
};

pub(super) struct Shortest {
    pub start: Point,
    pub end: Point,
}

pub(super) struct Route<T> {
    pub inverse: Inverse<T>,
    // Only the ellipsoidal solver needs reduced latitudes. Keep the
    // original endpoint order even when solving from the far meridian.
    pub reduced: Option<[Angle<T>; 2]>,
}

struct Latitude<T> {
    beta: Angle<T>,
    norm: I<T>,
}

struct Pair<'a, T> {
    model: &'a Model<T>,
    p: Latitude<T>,
    q: Latitude<T>,
    series: Series,
    reflected: bool,
    // sin(beta2 - beta1), or sin(beta2 + beta1) on the far side.
    meridian: I<T>,
    target: I<T>,
}

struct Trial<T> {
    residual: I<T>,
    cos_arc: I<T>,
    slope: I<T>,
    solution: Solution<T>,
}

struct Solution<T> {
    length: I<T>,
    east: I<T>,
    north: I<T>,
    end_east: I<T>,
    end_north: I<T>,
}

impl<T: Endpoint> Trial<T> {
    // For sigma < pi/2, m/(a sin sigma) > 0.8 (docs/math.md).
    // cos(sigma) is 1-Lipschitz in t. Keep the whole window on
    // this branch, then the residual proves the root is inside.
    fn local_solution(&self, x: &I<T>, pair: &Pair<T>) -> Option<Solution<T>> {
        let radius = self.residual.abs().times(2.);
        let window = x.widen(&radius);
        if !window.positive() || !window.below(&I::from(2.)) || !radius.below(&self.cos_arc) {
            return None;
        }
        // Both paths are shorter than the cut distance. Moving the
        // endpoint along its parallel costs at most 1.05 a |F|.
        // The tangent components are 1-Lipschitz. The north components
        // vary only through 1 - cos(t), whose derivative is at most
        // min(t, 1). Keep its respective sin(βᵢ) factors so the area
        // integral can resolve tiny excursions from the equator.
        let cosine_error = radius.mul(&window).min(&radius);
        let s = &self.solution;
        Some(Solution {
            length: s.length.widen(&radius),
            east: s.east.widen(&radius),
            north: s.north.widen(&cosine_error.mul(&pair.p.beta.sin)),
            end_east: s.end_east.widen(&radius),
            end_north: s.end_north.widen(&cosine_error.mul(&pair.q.beta.sin)),
        })
    }
}

impl<T: Endpoint> Pair<'_, T> {
    fn trial(&self, t: &I<T>) -> Attempt<Trial<T>> {
        let p = &self.p.beta;
        let q = &self.q.beta;
        let lon = self.series.radians(t)?;
        let east = q.cos.mul(&lon.sin);
        let end_east = p.cos.mul(&lon.sin);
        let correction = lon.sin.square().div(&I::from(1.).add(&lon.cos))?;
        let u = p.sin.mul(&q.cos).mul(&correction);
        let v = p.cos.mul(&q.sin).mul(&correction);
        let (north, end_north, cosine) = if self.reflected {
            (self.meridian.sub(&u), v.sub(&self.meridian), lon.cos.neg())
        } else {
            (self.meridian.add(&u), self.meridian.sub(&v), lon.cos)
        };
        let rotation = Angle {
            sin: east.square().add(&north.square()).sqrt()?,
            cos: p.sin.mul(&q.sin).add(&p.cos.mul(&q.cos).mul(&cosine)),
        };
        let heading = Angle {
            sin: east.div(&rotation.sin)?,
            cos: north.div(&rotation.sin)?,
        };
        let line = Line::new(self.model, p, &heading)?;
        let arc = self.series.atan2(&rotation.sin, &rotation.cos)?;
        let path = line.path_with(&arc, &rotation, self.series)?;
        let correction = self.model.f.mul(&line.sin_alpha0).mul(&path.integrals.i3);
        let discrepancy = t.sub(&self.target);
        let residual = if self.reflected {
            discrepancy.add(&correction)
        } else {
            discrepancy.sub(&correction)
        };
        // Divide dλ/dα₁ from Karney (2013), eq. (46), by its spherical
        // counterpart dω/dα₁. The common cos(α₂) cos(β₂) factor cancels.
        let slope = line.reduced_length(&path, &rotation)?.div(&rotation.sin)?;
        Ok(Trial {
            residual,
            cos_arc: rotation.cos,
            slope,
            solution: Solution {
                length: self.model.b.mul(&path.integrals.i1),
                east,
                north,
                end_east,
                end_north,
            },
        })
    }

    // Estimate I3 by Simpson's rule on the auxiliary great circle.
    // sin(alpha0) = cos(beta1) cos(beta2) sin(t) / sin(sigma).
    // Pair the denominator with sigma for nearly coincident points.
    // These binary64 iterates never certify a root or a branch.
    fn local_guess(&self, target: f64) -> f64 {
        let (p, q) = (&self.p.beta, &self.q.beta);
        let (z1, z2) = (p.sin.midpoint(), q.sin.midpoint());
        let cc = p.cos.midpoint() * q.cos.midpoint();
        let f = self.model.flattening;
        let ep2 = self.model.ep2.midpoint();
        let integrand = |z: f64| (2. - f) / (1. + (1. - f) * (1. + ep2 * z * z).sqrt());
        let ends = integrand(z1) + integrand(z2);
        let mut t = target;
        for _ in 0..5 {
            let (sin, cos) = t.sin_cos();
            let c = (z1 * z2 + cc * cos).min(1.);
            let s = ((1. - c) * (1. + c)).sqrt();
            let ratio = if s == 0. { 1. } else { s.atan2(c) / s };
            let mid = (z1 + z2) / (2. + 2. * c).sqrt();
            t = target + f * cc * sin * ratio * (ends + 4. * integrand(mid)) / 6.;
        }
        t
    }

    /// First-order antipodal astroid (Karney, 2013, §5), rewritten in
    /// longitude coordinates. Use it only to initialise the iteration.
    fn guess(&self) -> f64 {
        let target = self.target.midpoint();
        if !self.reflected
            && target < 0.5
            && T::BITS <= 100
            && (self.p.beta.sin.midpoint() - self.q.beta.sin.midpoint()).abs() < 0.5
        {
            let t = self.local_guess(target);
            return if t.is_finite() { t } else { target };
        }
        if !self.reflected || target > 0.12 {
            return target;
        }
        let c = self.p.beta.cos.midpoint();
        let separation = self.meridian.midpoint().abs() / c;
        let scale = self.model.f.midpoint() * std::f64::consts::PI * c;
        // t + scale*t / hypot(t,separation) = target. For prolate
        // bodies seek the positive root beyond the stationary point.
        let mut lo = 0.0;
        let mut hi = target + scale.abs();
        if scale > target && separation > 0. {
            hi = hi.min(separation * target / (scale - target));
        }
        for _ in 0..48 {
            let t = 0.5 * (lo + hi);
            if t + scale * t / t.hypot(separation) < target {
                lo = t;
            } else {
                hi = t;
            }
        }
        0.5 * (lo + hi)
    }

    fn solve(&self) -> Attempt<Solution<T>> {
        // Shortest::route has excluded the limiting paths. Every interior
        // zero crosses upwards, even in the reflected coordinate. Either
        // inclusion test therefore identifies the only eastgoing minimiser.
        // See docs/math.md, "Why the inverse root is shortest".
        //
        // Adapt Karney's bracket safeguard (2013, addendum 6) to auxiliary
        // longitude. The reduced target is < 1.58 and |correction| < 0.07.
        let mut lo = I::from(0.);
        let mut hi = I::from(2.);
        let mut x = I::from(self.guess());
        if !x.positive() || !x.below(&hi) {
            x = hi.over(2).center();
        }
        for _ in 0..96 {
            let value = self.trial(&x)?;
            let f = &value.residual;
            let mut next = None;
            if value.slope.positive() {
                let step = f.div(&value.slope)?;
                // Try the local derivative bound before full interval
                // Newton inclusion and re-evaluation over the root box.
                if (!f.positive() && !f.negative()) || step.midpoint().abs() < 1e-18 * x.midpoint()
                {
                    if !self.reflected && T::BITS <= 100 {
                        if let Some(solution) = value.local_solution(&x, self) {
                            return Ok(solution);
                        }
                    }
                    // Scalar interval Newton inclusion (Moore et al.,
                    // 2009, ch. 8). Bound the slope on the entire window.
                    let window = x.widen(&step.abs().times(2.0));
                    if window.positive() && window.below(&I::from(2.)) {
                        let slope = self.trial(&window)?.slope;
                        if slope.positive() {
                            let root = x.sub(&f.div(&slope)?);
                            if window.encloses(&root) {
                                return Ok(self.trial(&root)?.solution);
                            }
                        }
                    }
                }
                next = Some(x.sub(&step).center());
            }
            if f.positive() {
                hi = x;
            } else if f.negative() {
                lo = x;
            } else {
                return Err(Failure::Retry("longitude root enclosure"));
            }
            x = match next {
                Some(t) if lo.below(&t) && t.below(&hi) => t,
                _ => lo.add(&hi).over(2).center(),
            };
        }
        Err(Failure::Retry("longitude iteration limit"))
    }
}

impl Shortest {
    fn meridian<T: Endpoint>(&self, pair: &Pair<T>, delta: Degrees) -> Attempt<Option<Inverse<T>>> {
        let (a, b) = (self.start, self.end);
        let (p, q) = (&pair.p.beta, &pair.q.beta);
        let pole = a.latitude.abs() == 90. || b.latitude.abs() == 90.;
        let across = delta.opposite() && !pole;
        let cos = p.cos.mul(&q.cos);
        let rotation = Angle {
            sin: pair.meridian.abs(),
            cos: p.sin.mul(&q.sin).add(&if across { cos.neg() } else { cos }),
        };
        let arc = pair.series.atan2(&rotation.sin, &rotation.cos)?;
        let north = if across {
            a.latitude > -b.latitude
        } else {
            b.latitude > a.latitude
        };
        let initial = if north { 0. } else { 180. };
        let line = Line::new(pair.model, p, &Angle::degrees(initial)?)?;
        let path = line.path_with(&arc, &rotation, pair.series)?;
        if across && pair.model.flattening < 0.0 {
            // A negative reduced length puts a conjugate point strictly
            // before the endpoint. This excludes the meridian from the
            // shortest paths (Lang, Theorem 3.16).
            let m = line.reduced_length(&path, &rotation)?;
            if m.negative() {
                return Ok(None);
            }
            if !m.positive() {
                return Err(Failure::Retry("meridional cut point"));
            }
        }
        let length = pair.model.b.mul(&path.integrals.i1);
        if a.latitude == -b.latitude && (across || pole) {
            return Ok(Some(Inverse::Multiple { length }));
        }
        if pole {
            return Ok(Some(Inverse::polar(length, a, b, delta)));
        }
        Ok(Some(Inverse::Unique {
            length,
            initial: Azimuth::Known(initial),
            terminal: Azimuth::Known(if across { 180. - initial } else { initial }),
        }))
    }

    /// On the oblate cut locus the auxiliary endpoints are antipodes.
    /// Solve for u = sin(alpha0) instead of dividing by sin(sigma12).
    fn oblate_tie<T: Endpoint>(&self, pair: &Pair<T>) -> Attempt<Inverse<T>> {
        let model = pair.model;
        let target = pair.target.div(&model.f)?;
        let mut u = target.div(&I::pi())?.center();
        let half = |x: &I<T>| model.half_turn(&model.ep2.mul(&I::from(1.).sub(&x.square())));
        for _ in 0..12 {
            let h = half(&u)?;
            u = target.div(&h.i3)?.center();
        }
        let residual = u.mul(&half(&u)?.i3).sub(&target);
        // I3 >= pi*0.98 and increases with u on [0,1] for f > 0.
        let enclosed = u.widen(&residual.abs().over(3));
        let length = model.b.mul(&half(&enclosed)?.i1);
        Ok(Inverse::Multiple { length })
    }

    pub(super) fn route<T: Endpoint>(&self, model: &Model<T>, series: Series) -> Attempt<Route<T>> {
        let (a, b) = (self.start, self.end);
        if a.same_position(b) {
            return Ok(Route {
                inverse: Inverse::Coincident,
                reduced: None,
            });
        }
        if model.flattening == 0. {
            return Ok(Route {
                inverse: crate::sphere::inverse(a, b, series)?,
                reduced: None,
            });
        }
        let delta = longitude_delta(a.longitude, b.longitude);
        let sign = if delta.high < 0. { -1. } else { 1. };
        let pole = a.latitude.abs() == 90. || b.latitude.abs() == 90.;
        let reflected = !pole && delta.high.abs() > 90.;
        let target = if reflected {
            Degrees {
                high: 180. - delta.high.abs(),
                low: -sign * delta.low,
            }
        } else {
            Degrees {
                high: delta.high.abs(),
                low: sign * delta.low,
            }
        };
        let latitude = |lat| -> Attempt<_> {
            let (beta, norm) = model.reduce(series.degrees(lat)?)?;
            Ok(Latitude { beta, norm })
        };
        let p = latitude(a.latitude)?;
        let q = latitude(b.latitude)?;
        let origin = if reflected { -a.latitude } else { a.latitude };
        let meridian = series
            .difference(longitude_delta(origin, b.latitude))?
            .sin
            .mul(&model.b)
            .div(&p.norm.mul(&q.norm))?;
        let pair = Pair {
            series,
            model,
            p,
            q,
            reflected,
            meridian,
            target: target.radians(),
        };
        let inverse = self.ellipsoidal(&pair, delta, target)?;
        Ok(Route {
            inverse,
            reduced: Some([pair.p.beta, pair.q.beta]),
        })
    }

    // Karney (2024a), Appendix A.1, lists the symmetries that can give
    // multiple shortest paths. Test for a tie before rounding azimuths.
    fn ellipsoidal<T: Endpoint>(
        &self,
        pair: &Pair<T>,
        delta: Degrees,
        target: Degrees,
    ) -> Attempt<Inverse<T>> {
        let (a, b) = (self.start, self.end);
        let (model, reflected) = (pair.model, pair.reflected);
        let sign = if delta.high < 0. { -1. } else { 1. };
        let pole = a.latitude.abs() == 90. || b.latitude.abs() == 90.;
        // A prolate equator stays shortest all the way to its antipode.
        // At an oblate antipode, use the pole-crossing meridian instead.
        let equatorial = a.latitude == 0. && b.latitude == 0.;
        if equatorial && (model.flattening < 0. || !delta.opposite()) {
            let length = delta.radians::<T>().abs();
            // Compare in degrees, preserving an exact equatorial cut point.
            let gap = I::from(target.high)
                .add(&I::from(target.low))
                .sub(&model.f.times(180.));
            if reflected && model.flattening > 0. && gap.negative() {
                return self.oblate_tie(pair);
            }
            if reflected && model.flattening > 0. && !gap.positive() && !gap.is_zero() {
                return Err(Failure::Retry("equatorial cut point"));
            }
            if delta.opposite() {
                return Ok(Inverse::Multiple { length });
            }
            return Ok(Inverse::Unique {
                length,
                initial: Azimuth::Known(sign * 90.),
                terminal: Azimuth::Known(sign * 90.),
            });
        }
        if pole || delta.high == 0. || delta.opposite() {
            if let Some(answer) = self.meridian(pair, delta)? {
                return Ok(answer);
            }
        }
        if reflected && a.latitude == -b.latitude && model.flattening > 0. {
            let c = &pair.p.beta.cos;
            let k2 = model.ep2.mul(&pair.p.beta.sin.square());
            let cut = model.f.mul(c).mul(&model.half_turn(&k2)?.i3);
            if pair.target.below(&cut) {
                return self.oblate_tie(pair);
            }
            if !cut.below(&pair.target) {
                return Err(Failure::Retry("oblate cut point"));
            }
        }
        let root = pair.solve()?;
        let length = root.length;
        if delta.opposite() {
            return Ok(Inverse::Multiple { length });
        }
        Ok(Inverse::Unique {
            length,
            initial: Azimuth::Components {
                east: root.east.times(sign),
                north: root.north,
            },
            terminal: Azimuth::Components {
                east: root.end_east.times(sign),
                north: root.end_north,
            },
        })
    }
}
