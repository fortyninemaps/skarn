//! A calculation is retried from its original inputs. Only precision
//! failures are retryable. Errors in the inputs or output range propagate.
//! The adaptive strategy follows Shewchuk (1997). Skarn tests interval
//! enclosures at each precision, including for transcendental functions.

mod angle;
pub(crate) mod ball;
mod double;
mod interval;
pub(crate) mod lanes;
mod rotation;

use crate::{AreaError, Error, LinearUnits, Point};
pub(crate) use angle::{Angle, Degrees, atan2, atan2_degrees, longitude_delta};
pub(crate) use double::Double;
pub(crate) use interval::{Endpoint, Fixed, Interval, Sum};
pub(crate) use rotation::direction;

// A different valid coordinate rounding can change the shape of a buffer.
// Keep interval series for geometric constructions and predicates.
// Measurements can first try a compensated centre with a bounded radius.
#[derive(Clone, Copy)]
pub(crate) enum Series {
    Interval,
    Compensated,
}

impl Series {
    pub(crate) fn compensated<R>(self, f: impl FnOnce() -> Option<R>) -> Option<R> {
        match self {
            Self::Interval => None,
            Self::Compensated => f(),
        }
    }
}

#[derive(Debug)]
pub(crate) enum Failure {
    Retry(&'static str),
    Error(Error),
}

pub(crate) type Attempt<T> = Result<T, Failure>;

// Internal tracks and constructed vertices retain their angular checks.
pub(crate) fn rounded_angle<T: Endpoint>(degrees: &Interval<T>) -> Attempt<f64> {
    let value = degrees.midpoint();
    if degrees.accepts(value, 1e-13, 0.) {
        Ok(value)
    } else {
        Err(Failure::Retry("angular accuracy"))
    }
}

// Measure the angular uncertainty on the unwrapped branch, including
// output rounding. Only then can a rounded full turn become zero.
fn heading<T: Endpoint>(degrees: &Interval<T>) -> Attempt<(f64, f64)> {
    let value = degrees.midpoint();
    if !(0. ..=360.).contains(&value) {
        return Err(Failure::Retry("bearing range"));
    }
    // Only an upper bound is needed. Subtract at working precision
    // before projecting the rounding error into binary64.
    let error = degrees.sub(&Interval::from(value));
    let radians = interval::adjacent(std::f64::consts::PI / 180., true);
    let error = if error.is_zero() {
        0.
    } else {
        error.abs_upper().mul(&radians, true)
    };
    if !(0. ..1.).contains(&error) {
        return Err(Failure::Retry("bearing enclosure"));
    }
    Ok((if value == 360. { 0. } else { value }, error))
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Budget {
    Binary64,
    Wide,
    Extended,
}

impl Budget {
    // Each precision has a statically dispatched calculation. Defer model
    // initialization until a retry actually needs that precision.
    #[inline]
    pub(crate) fn run<R>(
        self,
        operation: &'static str,
        first: impl FnOnce() -> Attempt<R>,
        second: impl FnOnce() -> Attempt<R>,
        wide: impl FnOnce() -> Attempt<R>,
        extended: impl FnOnce() -> Attempt<R>,
    ) -> Result<R, Error> {
        #[cfg(feature = "bench-counters")]
        crate::bench_counters::start();
        let mut result = first();
        if self > Self::Binary64 && matches!(result, Err(Failure::Retry(_))) {
            result = second();
        }
        if self > Self::Binary64 && matches!(result, Err(Failure::Retry(_))) {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::retry::<Fixed<128>>();
            result = wide();
        }
        if self > Self::Wide && matches!(result, Err(Failure::Retry(_))) {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::retry::<Fixed<256>>();
            result = extended();
        }
        result.map_err(|failure| match failure {
            Failure::Retry(decision) => Error::InsufficientPrecision {
                operation,
                decision,
            },
            Failure::Error(error) => error,
        })
    }
}

/// Split the radius into a mantissa in [0.5, 1) and a power of two.
/// Never square a large (or subnormal) radius in binary64.
#[derive(Clone, Copy)]
pub(crate) struct Scale {
    mantissa: f64,
    exponent: i32,
}

// A positive cap in output units must never round up when carried back
// to the interval's scale. A power-of-two shift is exact in the normal
// range. At or below the smallest normal, reversing the shift detects
// upward rounding, including a tie rounded up to that first normal.
fn scaled_limit(limit: f64, exponent: i32) -> f64 {
    let bound = libm::scalbn(limit, -exponent);
    if bound == f64::INFINITY {
        f64::MAX
    } else if bound <= f64::MIN_POSITIVE && libm::scalbn(bound, exponent) > limit {
        interval::adjacent(bound, false)
    } else {
        bound
    }
}

impl Scale {
    pub(crate) fn new(radius: f64) -> Self {
        let (mantissa, exponent) = libm::frexp(radius);
        Self { mantissa, exponent }
    }

    // Express the absolute limit in the same scale as the length interval.
    fn linear_limit(self, limit: LinearUnits) -> f64 {
        scaled_limit(limit.get(), self.exponent)
    }

    // Screen out requests unlikely to benefit from an uncompensated
    // centre. The complete scaled interval still has to pass the limit.
    pub(crate) fn allows_binary64_centre(self, limit: LinearUnits) -> bool {
        self.linear_limit(limit) >= self.mantissa * 1e-11
    }

    // Dispatch only. Scaling by powers of two avoids forming a².
    pub(crate) fn strict_area(self, limit: AreaError) -> bool {
        let threshold = crate::DEFAULT_RELATIVE_AREA_ERROR;
        match limit {
            AreaError::Relative(fraction) => fraction <= threshold,
            AreaError::Absolute(cap) => {
                scaled_limit(cap.get(), 2 * self.exponent)
                    <= threshold * self.mantissa * self.mantissa
            }
        }
    }

    // Dispatch only. Acceptance uses the rounded result in measure().
    pub(crate) fn arc_budget(self, limit: LinearUnits) -> f64 {
        self.linear_limit(limit) / self.mantissa
    }

    pub(crate) fn arc<T: Endpoint>(self, distance: f64) -> Attempt<Interval<T>> {
        let (mantissa, exponent) = libm::frexp(distance);
        let shift = exponent - self.exponent;
        // Leave room for the quadrant count to be an exact binary64 integer.
        if !(-1021..=50).contains(&shift) {
            return Err(Failure::Retry("distance to radius ratio"));
        }
        Interval::from(libm::scalbn(mantissa, shift)).div(&Interval::from(self.mantissa))
    }

    pub(crate) fn length<T: Endpoint>(
        self,
        arc: &Interval<T>,
        limit: Option<LinearUnits>,
    ) -> Attempt<f64> {
        let scaled = arc.times(self.mantissa);
        if !arc.positive() {
            // Callers exclude coincident points and empty boundaries.
            // Even a loose [0, upper] can prove underflow.
            if scaled.scaled_endpoints(self.exponent).1 == 0. {
                return Err(Failure::Error(Error::LengthOverflow));
            }
            return Err(Failure::Retry("positive length"));
        }
        let (absolute, relative) = match limit {
            Some(cap) => (self.linear_limit(cap), 0.),
            // Internal tracks retain a fixed relative accuracy.
            None => (0., 16. * f64::EPSILON),
        };
        Self::measure(
            scaled,
            self.exponent,
            Error::LengthOverflow,
            false,
            absolute,
            relative,
        )
    }

    // In geodesic polar coordinates the exponential map on this body
    // does not expand tangent vectors out to any shortest distance.
    // At the cut, changing heading by e can shorten the minimising
    // interval by at most 0.2 a e. See docs/math.md, “Endpoint error”,
    // Karney (2013), Eq. (27), and Lang, Propositions 1.20 and 6.5.
    pub(crate) fn bearing<T: Endpoint>(
        self,
        arc: &Interval<T>,
        degrees: &Interval<T>,
        limit: LinearUnits,
    ) -> Attempt<f64> {
        let (value, angle) = heading(degrees)?;
        // A witness may stop short of the cut. Above 2.9, a factor
        // of 1.01 bounds hypot(s, 0.2) / s. No length is rounded.
        let length = arc.abs_upper();
        let mut error = length.mul(&angle, true).mul(&self.mantissa, true);
        if length >= 2.9 {
            error = error.mul(&1.01, true);
        }
        if error <= self.linear_limit(limit) {
            Ok(value)
        } else {
            Err(Failure::Retry("bearing endpoint accuracy"))
        }
    }

    pub(crate) fn inverse<T: Endpoint>(
        self,
        arc: &Interval<T>,
        degrees: &Interval<T>,
        limit: LinearUnits,
    ) -> Attempt<(f64, f64)> {
        let (bearing, angle) = heading(degrees)?;
        let length = self.endpoint_length(arc, angle, limit)?;
        Ok((length, bearing))
    }

    pub(crate) fn distance<T: Endpoint>(
        self,
        arc: &Interval<T>,
        limit: LinearUnits,
    ) -> Attempt<f64> {
        self.endpoint_length(arc, 0., limit)
    }

    fn endpoint_length<T: Endpoint>(
        self,
        arc: &Interval<T>,
        angle: f64,
        limit: LinearUnits,
    ) -> Attempt<f64> {
        let mut distance = self.length(arc, Some(limit))?;
        let mut returned = libm::scalbn(distance, -self.exponent);
        if angle == 0. && returned < 2.89 * self.mantissa {
            return Ok(distance);
        }
        let scaled = arc.times(self.mantissa);

        // Below 2.9 a every direction minimises. Otherwise stop no
        // later than the lower bound on the cut in the rounded heading.
        if returned >= 2.89 * self.mantissa {
            let safe = scaled.sub(&Interval::from(angle).times(0.2).times(self.mantissa));
            if !safe.at_least(returned) {
                distance = safe.scaled_endpoints(self.exponent).0;
                returned = libm::scalbn(distance, -self.exponent);
                if !safe.at_least(returned) {
                    distance = interval::adjacent(distance, false);
                    returned = libm::scalbn(distance, -self.exponent);
                }
                if distance <= 0. || !safe.at_least(returned) {
                    return Err(Failure::Retry("shortest endpoint range"));
                }
            }
        }

        // Simultaneously change radius and heading. The radial and
        // transverse components are orthogonal (Gauss' lemma).
        let radial = scaled.sub(&Interval::from(returned));
        let transverse = scaled.abs_upper().max(returned).mul(&angle, true);
        let cap = self.linear_limit(limit);
        // Compare squares directly for ordinary binary64 tolerances.
        // At tiny scales or on a fixed grid keep the rescaled norm.
        let fits = if T::BITS == 53 && (1e-150..=1e150).contains(&cap) {
            let x = radial.abs_upper();
            let square = x
                .mul(&x, true)
                .add(&transverse.mul(&transverse, true), true);
            square <= cap.mul(&cap, false)
        } else {
            radial
                .hypot(&Interval::from(transverse))?
                .accepts(0., cap, 0.)
        };
        if fits {
            Ok(distance)
        } else {
            Err(Failure::Retry("inverse endpoint accuracy"))
        }
    }

    /// Only overflow of the preceding edges takes priority over a
    /// later edge error. A prefix that rounds to zero can still grow.
    pub(crate) fn check_prefix<T: Endpoint>(self, arc: &Interval<T>) -> Attempt<()> {
        let (lo, hi) = arc.times(self.mantissa).scaled_endpoints(self.exponent);
        if lo == f64::INFINITY {
            Err(Failure::Error(Error::LengthOverflow))
        } else if !hi.is_finite() {
            Err(Failure::Retry("range of the preceding edges"))
        } else {
            Ok(())
        }
    }

    pub(crate) fn area<T: Endpoint>(
        self,
        angle: &Interval<T>,
        total: &Interval<T>,
        limit: AreaError,
    ) -> Attempt<f64> {
        let scaled = angle.times(self.mantissa).times(self.mantissa);
        let (absolute, relative) = match limit {
            AreaError::Relative(fraction) => (0., fraction),
            AreaError::Absolute(cap) => (scaled_limit(cap.get(), 2 * self.exponent), 0.),
        };
        // Require consistent rounding for the large side and the whole
        // surface. Compare magnitudes so reversing an equal half cannot
        // relax this requirement for a negative signed area.
        Self::measure(
            scaled,
            2 * self.exponent,
            Error::AreaOverflow,
            !angle.abs().below(&total.over(2)),
            absolute,
            relative,
        )
    }

    fn measure<T: Endpoint>(
        scaled: Interval<T>,
        exp: i32,
        range: Error,
        single: bool,
        absolute: f64,
        relative: f64,
    ) -> Attempt<f64> {
        let (lo, hi) = scaled.scaled_endpoints(exp);
        let value = if lo == hi {
            lo
        } else if !lo.is_finite() || !hi.is_finite() || lo == 0. || hi == 0. {
            return Err(Failure::Retry("range of the scaled result"));
        } else if single {
            return Err(Failure::Retry("area rounding"));
        } else {
            libm::scalbn(scaled.midpoint(), exp)
        };
        if !value.is_finite() || value == 0.0 {
            return Err(Failure::Error(range));
        }
        // Scaling back includes the rounding of a subnormal output.
        if !scaled.accepts(libm::scalbn(value, -exp), absolute, relative) {
            return Err(Failure::Retry("accuracy of the scaled result"));
        }
        Ok(value)
    }

    /// Bound the distance to the actual stored point, including longitude
    /// wrapping and latitude rounding. The exact endpoint can reach the
    /// returned latitude along a meridian and then follow its parallel.
    /// Both principal radii are below 1.05 a throughout |f| ≤ 0.02.
    pub(crate) fn position<T: Endpoint>(
        self,
        longitude: &Interval<T>,
        latitude: &Interval<T>,
        limit: LinearUnits,
    ) -> Attempt<Point> {
        let point = Point::new(longitude.midpoint(), latitude.midpoint().clamp(-90., 90.))
            .map_err(Failure::Error)?;
        let dx = longitude.sub(&Interval::from(point.longitude()));
        let turns = (dx.midpoint() / 360.).round();
        let dx = dx.sub(&Interval::from(360. * turns)).abs();
        let dy = latitude.sub(&Interval::from(point.latitude())).abs();
        // cos(latitude) ≤ colatitude in radians, including at the poles.
        let parallel = Interval::<T>::from(90.)
            .sub(&Interval::from(point.latitude().abs()))
            .mul(&Interval::pi())
            .over(180)
            .min(&Interval::from(1.));
        let error = dy
            .add(&dx.mul(&parallel))
            .mul(&Interval::pi())
            .over(180)
            .times(1.05)
            .times(self.mantissa);
        if error.accepts(0., self.linear_limit(limit), 0.) {
            Ok(point)
        } else {
            Err(Failure::Retry("endpoint position accuracy"))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::scaled_limit;

    #[test]
    fn area_dispatch_scales_the_absolute_threshold_without_squaring_the_radius() {
        use super::Scale;
        use crate::{AreaError, AreaUnits, DEFAULT_RELATIVE_AREA_ERROR};

        let absolute = |cap| AreaError::Absolute(AreaUnits::new(cap).unwrap());
        for n in [-500, 0, 525] {
            let scale = Scale::new(2_f64.powi(n));
            let cap = libm::scalbn(DEFAULT_RELATIVE_AREA_ERROR, 2 * n);
            let relative = DEFAULT_RELATIVE_AREA_ERROR;
            for (offset, strict) in [(-1, true), (0, true), (1, false)] {
                let adjacent = |x: f64| f64::from_bits(x.to_bits().wrapping_add_signed(offset));
                assert_eq!(scale.strict_area(absolute(adjacent(cap))), strict);
                assert_eq!(
                    scale.strict_area(AreaError::Relative(adjacent(relative))),
                    strict
                );
            }
        }
        assert!(Scale::new(f64::MAX).strict_area(absolute(f64::MAX)));
        assert!(!Scale::new(f64::MIN_POSITIVE).strict_area(absolute(f64::from_bits(1))));
    }

    #[test]
    fn absolute_allowance_rounds_down_even_across_the_normal_boundary() {
        let normal = f64::MIN_POSITIVE.to_bits();
        let just_below_twice = f64::from_bits(2 * normal - 1);
        assert_eq!(scaled_limit(just_below_twice, 1).to_bits(), normal - 1);
        assert_eq!(scaled_limit(f64::MIN_POSITIVE * 2., 1).to_bits(), normal);
        assert_eq!(scaled_limit(f64::from_bits(3), 1).to_bits(), 1);
        assert_eq!(scaled_limit(f64::from_bits(1), 1), 0.);
        assert_eq!(scaled_limit(f64::MAX, -1), f64::MAX);
    }
}
