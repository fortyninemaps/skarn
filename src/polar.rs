//! Bounded reference for geodesic polygons with vertices on one parallel
//! near a pole. See docs/math.md for the metric, moment recurrence and tails.
//! Work in units of a² until every directed boundary has been accumulated.
use crate::Ring;
use crate::numeric::{Angle, Attempt, Endpoint, Failure, Interval, Sum, longitude_delta};
use std::collections::BTreeMap;

pub(crate) fn supports(ring: &Ring) -> bool {
    // This latitude keeps Z below 1e-5 even at the flattening limits.
    ring[0].latitude.abs() >= 89.83 && ring.iter().all(|p| p.latitude == ring[0].latitude)
}

/// Combine equal wedges before integration. Preserve both parts of every
/// longitude difference, including the offsets in the frozen fixtures.
pub(crate) fn accumulate<T: Endpoint>(
    sum: &mut Sum<T>,
    ring: &Ring,
    flattening: f64,
) -> Attempt<()> {
    let mut counts = BTreeMap::<_, i64>::new();
    let pole = if ring[0].latitude > 0.0 { 1 } else { -1 };
    for (a, b) in ring.pairs() {
        let delta = longitude_delta(a.longitude, b.longitude);
        if delta.opposite() {
            continue;
        } // both radial edges lie on one meridian
        let sign = if delta.high < 0.0 { -1 } else { 1 };
        let high = delta.high.abs();
        let low = delta.low * sign as f64;
        *counts
            .entry((high.to_bits(), (low + 0.0).to_bits()))
            .or_default() += pole * sign;
    }
    let parallel = Parallel::new(ring[0].latitude, flattening)?;
    for ((high, low), count) in counts {
        if count == 0 {
            continue;
        }
        let half_angle = Interval::from(f64::from_bits(high))
            .add(&Interval::from(f64::from_bits(low)))
            .mul(&Interval::pi())
            .over(360);
        sum.push(&parallel.wedge(&half_angle)?.times(count as f64));
    }
    Ok(())
}

struct Parallel<T> {
    z: Interval<T>,
    f: Vec<Interval<T>>,
    g: Vec<Interval<T>>,
    tail: Interval<T>,
}

impl<T: Endpoint> Parallel<T> {
    fn new(latitude: f64, flattening: f64) -> Attempt<Self> {
        let one = Interval::from(1.0);
        let e2 =
            Interval::from(flattening).mul(&Interval::from(2.0).sub(&Interval::from(flattening)));
        let phi = Angle::<T>::degrees(latitude)?;
        let z = phi.cos.square().div(&one.sub(&e2.mul(&phi.sin.square())))?;
        if !z.positive() || !z.below(&Interval::from(1e-5)) {
            return Err(Failure::Retry("polar series domain"));
        }

        // F = sqrt((1-e²x)/(1-x)), G = F times the integral of F from 0 to x.
        // Differentiating F gives a two-term coefficient recurrence.
        let n = if T::BITS > 128 { 16 } else { 8 };
        let mut f = vec![one.clone()];
        let mut g = vec![Interval::from(0.0)];
        let mut tail = z.clone();
        for j in 1..=n {
            let factor = one.sub(&e2).add(&one.add(&e2).times(2.0 * (j - 1) as f64));
            let mut term = factor.mul(&f[j - 1]);
            if j > 1 {
                term = term.sub(&e2.times(2.0 * (j - 2) as f64).mul(&f[j - 2]));
            }
            f.push(term.over(2 * j));
            let mut product = Sum::new();
            for i in 0..j {
                product.push(&f[i].mul(&f[j - 1 - i]).over(j - i));
            }
            g.push(product.finish());
            tail = tail.mul(&z);
        }
        Ok(Self { z, f, g, tail })
    }

    /// Integrate terms j >= 1 of the supplied series. Keeping the linear
    /// term separate avoids losing the correction in the angular iteration.
    fn integral(&self, t: &Interval<T>, series: &[Interval<T>]) -> Attempt<Interval<T>> {
        let angle = Angle::radians(t)?;
        let product = angle.sin.mul(&angle.cos);
        let factor = self.z.mul(&angle.cos.square());
        let mut power = self.z.clone();
        let mut moment = t.clone();
        let mut sum = Sum::new();
        for (j, c) in series.iter().enumerate().skip(1) {
            moment = power
                .mul(&product)
                .add(&factor.mul(&moment).times((2 * j - 2) as f64))
                .over(2 * j - 1);
            sum.push(&c.mul(&moment));
            power = power.mul(&self.z);
        }
        Ok(sum.finish())
    }

    fn wedge(&self, target: &Interval<T>) -> Attempt<Interval<T>> {
        let mut t = target.clone();
        for _ in 0..self.f.len() {
            t = target.sub(&self.integral(&t, &self.f)?);
        }
        // The iteration only supplies a candidate. Bound its error using
        // the residual, the omitted angular tail and a slope > 0.9999.
        let residual = t.sub(target).add(&self.integral(&t, &self.f)?);
        let error = residual
            .abs()
            .add(&t.abs().mul(&self.tail).times(3.0))
            .times(1.001);
        let t = t.widen(&error);
        if !t.positive() || !t.below(&Interval::pi().over(2)) {
            return Err(Failure::Retry("polar turning angle"));
        }
        // 4/(1-Z)² < 5 throughout the checked domain.
        let remainder = t.mul(&self.tail).times(5.0 * self.g.len() as f64);
        Ok(self.integral(&t, &self.g)?.widen(&remainder))
    }
}
