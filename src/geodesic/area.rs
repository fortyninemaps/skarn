//! Integrate the authalic area form along an auxiliary-sphere arc.
//! Lengths are in units of a and areas in units of a². See ALGO.md for
//! the derivation of the regular correction and both remainder bounds.
use super::{Azimuth, Inverse, Model, Shortest};
use crate::numeric::{
    Attempt, Degrees, Endpoint, Failure, Interval as I, Sum, atan2, longitude_delta,
};
use crate::{Error, Point, Ring};
use std::collections::BTreeMap;

/// With z = sin(beta), w² = 1 - e²(1 - z²) and H' = w, expand
/// G(z²) = w H(z)/z. Its divided difference at 1 is regular at both
/// poles, unlike the two individual longitude integrals.
pub(super) struct Authalic<T> {
    e2: I<T>,
    g: Vec<I<T>>,
    correction: Vec<I<T>>,
    tail: I<T>,
}

impl<T: Endpoint> Authalic<T> {
    fn new(model: &Model<T>) -> Self {
        let e2 = model.f.mul(&I::from(2.).sub(&model.f));
        let p = &model.ep2;
        // G + 2x(1+p x) G' = b²(1+p x)², where x = z² and p = e²/b².
        let n = T::BITS / 4 + 1;
        let mut g = vec![
            model.b.square(),
            e2.times(2.).over(3),
            e2.mul(p).neg().over(15),
        ];
        for j in 3..=n {
            g.push(g[j - 1].mul(p).times(-2. * (j - 1) as f64).over(2 * j + 1));
        }
        // (G(1) - G(x))/(1 - x) = sum_j x^j sum_{k>j} g_k.
        let mut correction = g[1..].to_vec();
        for j in (0..n - 1).rev() {
            correction[j] = correction[j].add(&correction[j + 1]);
        }
        // |g_{j+1}/g_j| < 0.042 for j >= 2. For the divided
        // difference each omitted coefficient occurs at most j times.
        let tail = g[n].abs().times((n + 1) as f64);
        Self {
            e2,
            g,
            correction,
            tail,
        }
    }

    /// Authalic primitive on [-1, 1], including the endpoints.
    fn h(&self, z: &I<T>) -> Attempt<I<T>> {
        let x = z.square();
        let w = I::from(1.).sub(&self.e2.mul(&I::from(1.).sub(&x))).sqrt()?;
        let g = self
            .g
            .iter()
            .rev()
            .fold(I::from(0.), |v, c| v.mul(&x).add(c));
        // The geometric tail is smaller than the last retained term
        // for |z| <= 1, including the limiting values at the poles.
        g.widen(self.g.last().unwrap()).mul(z).div(&w)
    }
}

#[derive(Clone, Copy)]
pub(crate) enum Anchor {
    North,
    South,
}

/// One choice of area form for every boundary. Changing the anchor
/// shifts the integral by whole surfaces, including at pole crossings.
struct Integral<'a, T> {
    model: &'a Model<T>,
    series: &'a Authalic<T>,
    h1: I<T>,
}

impl<T: Endpoint> Model<T> {
    fn authalic(&self) -> &Authalic<T> {
        self.authalic.get_or_init(|| Authalic::new(self))
    }

    pub(crate) fn surface(&self) -> Attempt<I<T>> {
        let h1 = self.authalic().h(&I::from(1.))?;
        Ok(h1.mul(&I::pi()).times(4.))
    }

    pub(crate) fn anchored_area(&self, rings: &[Ring], anchor: Anchor) -> Attempt<(I<T>, I<T>)> {
        let series = self.authalic();
        let h1 = series.h(&I::from(1.))?;
        let total = h1.mul(&I::pi()).times(4.);
        let integral = Integral {
            model: self,
            series,
            h1,
        };
        let mut sum = Sum::new();
        let mut turns = 0_i64;
        for ring in rings {
            // Rotation about the axis preserves the edge integral.
            // Polar buffers in particular have many repeated wedges.
            let mut parallel = BTreeMap::new();
            for (a, b) in ring.pairs() {
                let (a, b) = (a.position(), b.position());
                let delta = longitude_delta(a.longitude, b.longitude);
                if delta.high > 0. && b.longitude < a.longitude {
                    turns += 1;
                } else if delta.high < 0. && b.longitude > a.longitude {
                    turns -= 1;
                }
                if a.latitude == b.latitude {
                    let key = (
                        a.latitude.to_bits(),
                        delta.high.to_bits(),
                        delta.low.to_bits(),
                    );
                    let (_, _, _, count) = parallel.entry(key).or_insert((a, b, delta, 0_i64));
                    *count += 1;
                } else {
                    sum.push(&integral.edge(a, b, delta)?);
                }
            }
            for (_, (a, b, delta, count)) in parallel {
                sum.push(&integral.edge(a, b, delta)?.times(count as f64));
            }
        }
        let sign = match anchor {
            Anchor::North => 1.,
            Anchor::South => -1.,
        };
        sum.push(&total.over(2).times(sign * turns as f64));
        Ok((sum.finish(), total))
    }
}

impl<T: Endpoint> Integral<'_, T> {
    /// The anchor's constant longitude term is accumulated as integer
    /// turns. This is the remaining integral -∫ H(z) dλ.
    fn edge(&self, start: Point, end: Point, delta: Degrees) -> Attempt<I<T>> {
        // A validated edge on one meridian has dλ = 0 everywhere.
        if delta.high == 0. {
            return Ok(I::from(0.));
        }
        let route = Shortest { start, end }.solve(self.model)?;
        let (initial, terminal) = match route {
            Inverse::Coincident => return Err(Failure::Error(Error::CoincidentEndpoints)),
            Inverse::Multiple { .. } => return Err(Failure::Error(Error::AmbiguousSegment)),
            Inverse::Unique {
                initial, terminal, ..
            } => (initial, terminal),
        };
        if start.latitude.abs() == 90. || end.latitude.abs() == 90. || delta.opposite() {
            // A unique edge on opposite meridians passes through the
            // nearer pole. Longitude only changes at that pole.
            let pole = if start.latitude > -end.latitude {
                1.
            } else {
                -1.
            };
            return Ok(self.h1.mul(&delta.radians()).times(-pole));
        }
        if start.latitude == 0. && end.latitude == 0. {
            return Ok(I::from(0.));
        }

        let (
            Azimuth::Components { east, north },
            Azimuth::Components {
                east: end_east,
                north: end_north,
            },
        ) = (initial, terminal)
        else {
            return Err(Failure::Retry("area tangent components"));
        };
        // Both headings point east, or both point west. Evaluate their
        // difference in a single half-plane to avoid a branch at ±pi.
        let sign = delta.high.signum();
        // Half the angle difference lies in (-pi/2, pi/2). Use the
        // larger of the sine and cosine sums as the denominator.
        // This avoids subtracting nearly equal rounded azimuths.
        let east_sum = east.abs().add(&end_east.abs());
        let north_sum = north.add(&end_north);
        let half = if east_sum.below(&north_sum.abs()) {
            let s = if north_sum.negative() { -1. } else { 1. };
            atan2(&east.abs().sub(&end_east.abs()).times(s), &north_sum.abs())?
        } else {
            atan2(&end_north.sub(&north), &east_sum)?
        };
        let angle = half.times(2. * sign).mul(&self.h1);
        if self.model.flattening == 0. {
            return Ok(angle);
        }
        let (p, _) = self.model.reduced_latitude(start.latitude)?;
        let (q, _) = self.model.reduced_latitude(end.latitude)?;
        // The common scale of the tangent components is sin(sigma12).
        let norm = east.square().add(&north.square()).sqrt()?;
        let spin = p.cos.mul(&east).div(&norm)?;
        let dz1 = p.cos.mul(&north).div(&norm)?;
        let dz2 = q.cos.mul(&end_north).div(&norm)?;
        let x1 = p.sin.square();
        let x2 = q.sin.square();
        let amplitude2 = x1.add(&dz1.square());

        // z = cos(alpha0) sin(sigma). Integrate z^(2j+1) by parts.
        // The endpoint terms are z^(2j) dz/dsigma.
        let (mut left, mut right) = (dz1, dz2);
        let mut moment = I::from(0.);
        let mut correction = Sum::new();
        for (j, c) in self.series.correction.iter().enumerate() {
            moment = moment
                .mul(&amplitude2)
                .times((2 * j) as f64)
                .add(&left.sub(&right))
                .over(2 * j + 1);
            correction.push(&moment.mul(c));
            left = left.mul(&x1);
            right = right.mul(&x2);
        }
        // A shortest auxiliary arc has span at most pi and |z| <= 1.
        let remainder = I::pi().mul(&self.series.tail);
        Ok(angle.add(&spin.mul(&correction.finish().widen(&remainder))))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numeric::Fixed;

    #[test]
    fn authalic_primitive_matches_the_closed_form_and_is_odd() {
        // 192-bit evaluation of the asinh (oblate) and asin (prolate)
        // primitives with the exact stored flattenings.
        for (f, expected) in [
            (-0.02, 0.762_205_877_095_930_8),
            (0., 0.75),
            (0.02, 0.737_831_395_360_623),
        ] {
            let model = Model::<Fixed<128>>::new(f);
            let series = model.authalic();
            assert!(series.h(&I::from(0.)).unwrap().is_zero());
            for sign in [-1., 1.] {
                let h = series.h(&I::from(sign * 0.75)).unwrap();
                assert!(h.accepts(sign * expected, 1e-16, 0.));
            }
        }
    }
}
