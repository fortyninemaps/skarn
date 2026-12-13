//! Decide the side before rounding a directed sum. An inconclusive sign
//! requires a replay of all boundaries, including holes.
use crate::numeric::{Attempt, Calculation, Endpoint, Failure, Interval, Scale, Sum};
use crate::{Orientation, Ring, Spheroid, polar};

#[derive(Clone, Copy)]
enum Measure {
    Signed,
    Selected,
}

pub(crate) struct Area<'a> {
    spheroid: &'a Spheroid,
    rings: &'a [Ring],
    measure: Measure,
}

impl<'a> Area<'a> {
    pub(crate) fn signed(spheroid: &'a Spheroid, ring: &'a Ring) -> Option<Self> {
        Self::selected(spheroid, std::slice::from_ref(ring)).map(|area| Self {
            measure: Measure::Signed,
            ..area
        })
    }

    pub(crate) fn selected(spheroid: &'a Spheroid, rings: &'a [Ring]) -> Option<Self> {
        let area = Self {
            spheroid,
            rings,
            measure: Measure::Selected,
        };
        area.supported().then_some(area)
    }

    fn supported(&self) -> bool {
        !self.rings.is_empty()
            && (self.spheroid.flattening() == 0.0 || self.rings.iter().all(polar::supports))
    }

    fn directed<T: Endpoint>(&self) -> Attempt<(Interval<T>, Interval<T>)> {
        debug_assert!(self.supported());
        let f = self.spheroid.flattening();
        let raw = if f == 0.0 {
            crate::sphere::solid_angle::<T>(self.rings)?
        } else {
            let mut terms = Sum::<T>::new();
            for ring in self.rings {
                polar::accumulate(&mut terms, ring, f)?;
            }
            terms.finish()
        };
        Ok((raw, surface(f)))
    }
}

impl Calculation for Area<'_> {
    const NAME: &'static str = "directed area";
    type Output = f64;

    fn evaluate<T: Endpoint>(&self) -> Attempt<f64> {
        let (raw, total) = self.directed::<T>()?;
        let units = select(&raw, &total, self.measure)?;
        Scale::new(self.spheroid.equatorial_radius()).area(&units)
    }
}

pub(crate) struct RingOrientation<'a>(pub(crate) Area<'a>);

impl Calculation for RingOrientation<'_> {
    const NAME: &'static str = "orientation";
    type Output = Orientation;

    fn evaluate<T: Endpoint>(&self) -> Attempt<Orientation> {
        let (raw, total) = self.0.directed::<T>()?;
        let signed = select(&raw, &total, Measure::Signed)?;
        let half = total.over(2);
        let gap = signed.abs().sub(&half).abs();
        let tolerance = half.times(8.0 * f64::EPSILON);
        if gap.below(&tolerance) {
            Ok(Orientation::Hemisphere)
        } else if tolerance.below(&gap) {
            Ok(if signed.positive() {
                Orientation::CounterClockwise
            } else {
                Orientation::Clockwise
            })
        } else {
            Err(Failure::Retry("hemisphere threshold"))
        }
    }
}

/// Surface area divided by a². Integrate the binomial series of
/// sqrt(1 - e²(1 - z²)) from 0 to 1. Successive terms have ratio
/// e²(2j-3)/(2j+1) in magnitude at most 0.041 on the supported domain.
fn surface<T: Endpoint>(flattening: f64) -> Interval<T> {
    let sphere = Interval::pi().times(4.0);
    if flattening == 0.0 {
        return sphere;
    }
    let f = Interval::from(flattening);
    let e2 = f.mul(&Interval::from(2.0).sub(&f));
    let mut term = Interval::from(1.0);
    let mut sum = Sum::new();
    sum.push(&term);
    for j in 1..=T::BITS / 4 + 1 {
        term = term.mul(&e2).times(2.0 * j as f64 - 3.0).over(2 * j + 1);
        sum.push(&term);
    }
    // The entire tail is smaller than the last retained term.
    sphere.mul(&sum.finish().widen(&term))
}

fn select<T: Endpoint>(
    raw: &Interval<T>,
    total: &Interval<T>,
    measure: Measure,
) -> Attempt<Interval<T>> {
    if !raw.positive() && !raw.negative() {
        return Err(Failure::Retry("sign of the directed boundary sum"));
    }
    if !raw.abs().below(total) {
        return Err(Failure::Retry("whole surface boundary"));
    }

    let complement = || {
        if raw.negative() {
            raw.add(total)
        } else {
            raw.sub(total)
        }
    };
    if matches!(measure, Measure::Selected) {
        return Ok(if raw.negative() {
            complement()
        } else {
            raw.clone()
        });
    }
    let half = total.over(2);
    if raw.abs().below(&half) {
        Ok(raw.clone())
    } else if half.below(&raw.abs()) {
        Ok(complement())
    } else if raw
        .abs()
        .sub(&half)
        .abs()
        .below(&half.times(8.0 * f64::EPSILON))
    {
        // Equal sides to the documented precision. Retain the direction
        // of the integral, without choosing a smaller side by its midpoint.
        Ok(raw.clone())
    } else {
        Err(Failure::Retry("smaller side of the boundary"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate as skarn;
    use crate::{Error, numeric::Budget};
    include!("../tests/support/polar.rs");

    #[test]
    fn insufficient_precision_retries_the_whole_band() {
        let s = Spheroid::wgs84();
        let [_, _, outer, _, inner, _] = caps();
        let rings = [outer, inner.reversed()];
        let band = Area {
            spheroid: &s,
            rings: &rings,
            measure: Measure::Selected,
        };
        assert!(matches!(
            band.run(Budget::Binary64),
            Err(Error::InsufficientPrecision {
                operation: "directed area",
                ..
            })
        ));
        let area = band.run(Budget::Wide).unwrap();
        assert!((area - 0.0258835562014306).abs() < 1e-16);
    }

    #[test]
    fn a_sum_straddling_zero_cannot_select_a_complement() {
        let raw = Interval::<f64>::from(0.0).widen(&Interval::from(1e-19));
        let total = surface(0.0);
        for measure in [Measure::Signed, Measure::Selected] {
            assert!(matches!(
                select(&raw, &total, measure),
                Err(Failure::Retry(_))
            ));
        }
    }
}
