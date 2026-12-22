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

use crate::{Error, Metres, Point, SquareMetres};
pub(crate) use angle::{Angle, Degrees, atan2, atan2_degrees, longitude_delta};
pub(crate) use double::Double;
pub(crate) use interval::{Endpoint, Fixed, Interval, Sum};
pub(crate) use rotation::direction;

// A different valid coordinate rounding can change the shape of a buffer.
// Keep interval series for geometric constructions. Point and length measurements
// can first try a compensated centre with a bounded radius.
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

const DEFAULT_ANGLE_ERROR: f64 = 1e-13;

pub(crate) fn rounded_angle<T: Endpoint>(degrees: &Interval<T>) -> Attempt<f64> {
    angle_with_limit(degrees, DEFAULT_ANGLE_ERROR)
}

pub(crate) fn rounded_bearing<T: Endpoint>(
    degrees: &Interval<T>,
    limit: Option<crate::Degrees>,
) -> Attempt<f64> {
    // Callers add a turn before rounding a negative heading. Compare on
    // this unwrapped branch so that a rounded full turn can become zero.
    let value = angle_with_limit(
        degrees,
        limit.map_or(DEFAULT_ANGLE_ERROR, crate::Degrees::get),
    )?;
    if !(0.0..=360.0).contains(&value) {
        return Err(Failure::Retry("bearing range"));
    }
    Ok(if value == 360. { 0. } else { value })
}

fn angle_with_limit<T: Endpoint>(degrees: &Interval<T>, limit: f64) -> Attempt<f64> {
    let value = degrees.midpoint();
    if degrees.accepts(value, limit, 0.0) {
        Ok(value)
    } else {
        Err(Failure::Retry("angular accuracy"))
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Budget {
    Binary64,
    Wide,
    Extended,
}

pub(crate) trait Calculation {
    const NAME: &'static str;
    type Output;

    fn evaluate<T: Endpoint>(&self) -> Attempt<Self::Output>;

    fn run(&self, limit: Budget) -> Result<Self::Output, Error> {
        #[cfg(feature = "bench-counters")]
        crate::bench_counters::attempt::<f64>(false);
        let mut result = self.evaluate::<f64>();
        if matches!(result, Err(Failure::Retry(_))) && limit > Budget::Binary64 {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::attempt::<Double>(true);
            result = self.evaluate::<Double>();
        }
        if matches!(result, Err(Failure::Retry(_))) && limit > Budget::Binary64 {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::attempt::<Fixed<128>>(false);
            result = self.evaluate::<Fixed<128>>();
        }
        if matches!(result, Err(Failure::Retry(_))) && limit > Budget::Wide {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::attempt::<Fixed<256>>(false);
            result = self.evaluate::<Fixed<256>>();
        }
        finish(Self::NAME, result)
    }
}

pub(crate) fn finish<T>(operation: &'static str, result: Attempt<T>) -> Result<T, Error> {
    result.map_err(|failure| match failure {
        Failure::Retry(decision) => Error::InsufficientPrecision {
            operation,
            decision,
        },
        Failure::Error(error) => error,
    })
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

    // Screen out requests unlikely to benefit from an uncompensated
    // centre. The complete scaled interval still has to pass the limit.
    pub(crate) fn allows_binary64_centre(self, limit: Metres) -> bool {
        scaled_limit(limit.get(), self.exponent) >= self.mantissa * 1e-11
    }

    // Dispatch only. Acceptance uses the rounded result in measure().
    pub(crate) fn arc_budget(self, limit: Metres) -> f64 {
        scaled_limit(limit.get(), self.exponent) / self.mantissa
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
        limit: Option<Metres>,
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
        Self::measure(
            scaled,
            self.exponent,
            Error::LengthOverflow,
            false,
            limit.map(Metres::get),
        )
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
        limit: Option<SquareMetres>,
    ) -> Attempt<f64> {
        let scaled = angle.times(self.mantissa).times(self.mantissa);
        // Require consistent rounding for the large side and the whole
        // surface. Compare magnitudes so reversing an equal half cannot
        // relax this requirement for a negative signed area.
        Self::measure(
            scaled,
            2 * self.exponent,
            Error::AreaOverflow,
            !angle.abs().below(&total.over(2)),
            limit.map(SquareMetres::get),
        )
    }

    fn measure<T: Endpoint>(
        scaled: Interval<T>,
        exp: i32,
        range: Error,
        single: bool,
        limit: Option<f64>,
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
        let (absolute, relative) = match limit {
            Some(limit) => (scaled_limit(limit, exp), 0.),
            None => (0., 16. * f64::EPSILON),
        };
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
        limit: Metres,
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
        if error.accepts(0., scaled_limit(limit.get(), self.exponent), 0.) {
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
