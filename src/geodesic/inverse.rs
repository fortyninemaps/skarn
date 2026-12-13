//! Solve for auxiliary longitude. The unknown is measured from the
//! nearer meridian so a tiny antipodal residual survives range reduction.
use super::{Azimuth, Inverse, line::Line, series::Model};
use crate::Point;
use crate::numeric::{
    Angle, Attempt, Degrees, Endpoint, Failure, Interval as I, atan2, longitude_delta,
};

pub(super) struct Shortest {
    pub start: Point,
    pub end: Point,
}

struct Latitude<T> {
    beta: Angle<T>,
    norm: I<T>,
}

struct Pair<'a, T> {
    model: &'a Model<T>,
    p: Latitude<T>,
    q: Latitude<T>,
    reflected: bool,
    // sin(beta2 - beta1), or sin(beta2 + beta1) on the far side.
    meridian: I<T>,
    target: I<T>,
}

struct Trial<T> {
    residual: I<T>,
    slope: I<T>,
    length: I<T>,
    east: I<T>,
    north: I<T>,
    end_east: I<T>,
    end_north: I<T>,
}

impl<T: Endpoint> Pair<'_, T> {
    fn trial(&self, t: &I<T>) -> Attempt<Trial<T>> {
        let p = &self.p.beta;
        let q = &self.q.beta;
        let lon = Angle::radians(t)?;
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
        let arc = atan2(&rotation.sin, &rotation.cos)?;
        let path = line.path(&arc, &rotation)?;
        let correction = self.model.f.mul(&line.sin_alpha0).mul(&path.integrals.i3);
        let discrepancy = t.sub(&self.target);
        let residual = if self.reflected {
            discrepancy.add(&correction)
        } else {
            discrepancy.sub(&correction)
        };
        // Divide the ellipsoidal longitude derivative by the spherical
        // one. The common cos(alpha2) cos(beta2) factor cancels.
        let slope = line.reduced_length(&path, &rotation)?.div(&rotation.sin)?;
        Ok(Trial {
            residual,
            slope,
            length: self.model.b.mul(&path.integrals.i1),
            east,
            north,
            end_east,
            end_north,
        })
    }

    /// First-order antipodal astroid in longitude coordinates. This
    /// selects a starting guess only, never a side of the cut locus.
    fn guess(&self) -> f64 {
        let target = self.target.midpoint();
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

    fn solve(&self) -> Attempt<Trial<T>> {
        // In this chart the unique shortest interior solution has an
        // increasing zero. The longitude correction is < 0.07 radians.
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
                // Interval Newton inclusion establishes existence and
                // encloses the root. Evaluate all outputs over that box.
                if (!f.positive() && !f.negative()) || step.midpoint().abs() < 1e-18 * x.midpoint()
                {
                    let window = x.widen(&step.abs().times(2.0));
                    if window.positive() && window.below(&I::from(2.)) {
                        let slope = self.trial(&window)?.slope;
                        if slope.positive() {
                            let root = x.sub(&f.div(&slope)?);
                            if window.encloses(&root) {
                                return self.trial(&root);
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
        let arc = atan2(&rotation.sin, &rotation.cos)?;
        let north = if across {
            a.latitude > -b.latitude
        } else {
            b.latitude > a.latitude
        };
        let initial = if north { 0. } else { 180. };
        let line = Line::new(pair.model, p, &Angle::degrees(initial)?)?;
        let path = line.path(&arc, &rotation)?;
        if across && pair.model.flattening < 0.0 {
            // On a prolate body a meridian past its conjugate point
            // loses to two reflected, non-meridional geodesics.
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
        let mut az1 = initial;
        let mut az2 = if across { 180. - initial } else { initial };
        let d = delta.high + delta.low;
        if a.latitude.abs() == 90. {
            az1 = if a.latitude > 0. { 180. - d } else { d };
        }
        if b.latitude.abs() == 90. {
            az2 = if b.latitude > 0. { d } else { 180. - d };
        }
        Ok(Some(Inverse::Unique {
            length,
            initial: Azimuth::Known(az1),
            terminal: Azimuth::Known(az2),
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

    pub(super) fn route<T: Endpoint>(&self, model: &Model<T>) -> Attempt<Inverse<T>> {
        let (a, b) = (self.start, self.end);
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
            let (beta, norm) = model.reduced_latitude(lat)?;
            Ok(Latitude { beta, norm })
        };
        let p = latitude(a.latitude)?;
        let q = latitude(b.latitude)?;
        let origin = if reflected { -a.latitude } else { a.latitude };
        let meridian = Angle::difference(longitude_delta(origin, b.latitude))?
            .sin
            .mul(&model.b)
            .div(&p.norm.mul(&q.norm))?;
        let pair = Pair {
            model,
            p,
            q,
            reflected,
            meridian,
            target: target.radians(),
        };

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
                return self.oblate_tie(&pair);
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
            if let Some(answer) = self.meridian(&pair, delta)? {
                return Ok(answer);
            }
        }
        if reflected && a.latitude == -b.latitude && model.flattening > 0. {
            let c = &pair.p.beta.cos;
            let k2 = model.ep2.mul(&pair.p.beta.sin.square());
            let cut = model.f.mul(c).mul(&model.half_turn(&k2)?.i3);
            if pair.target.below(&cut) {
                return self.oblate_tie(&pair);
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
