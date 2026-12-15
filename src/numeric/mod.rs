//! A calculation is retried from its original inputs. Only precision
//! failures are retryable. Errors in the inputs or output range propagate.
//! The adaptive strategy follows Shewchuk (1997). Skarn tests interval
//! enclosures at each precision, including for transcendental functions.

mod angle;
pub(crate) mod ball;
mod double;
mod interval;
pub(crate) mod lanes;

use crate::Error;
pub(crate) use angle::{Angle, Degrees, atan2, atan2_degrees, longitude_delta};
pub(crate) use double::Double;
pub(crate) use interval::{Endpoint, Fixed, Interval, Sum};

#[derive(Debug)]
pub(crate) enum Failure {
    Retry(&'static str),
    Error(Error),
}

pub(crate) type Attempt<T> = Result<T, Failure>;

pub(crate) fn rounded_angle<T: Endpoint>(degrees: &Interval<T>) -> Attempt<f64> {
    let value = degrees.midpoint();
    if degrees.accepts(value, 1e-13, 0.0) {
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

impl Scale {
    pub(crate) fn new(radius: f64) -> Self {
        let (mantissa, exponent) = libm::frexp(radius);
        Self { mantissa, exponent }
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

    pub(crate) fn length<T: Endpoint>(self, arc: &Interval<T>) -> Attempt<f64> {
        let scaled = arc.times(self.mantissa);
        if !arc.positive() {
            // Callers exclude coincident points and empty boundaries.
            // Even a loose [0, upper] can prove underflow.
            if scaled.scaled_endpoints(self.exponent).1 == 0. {
                return Err(Failure::Error(Error::LengthOverflow));
            }
            return Err(Failure::Retry("positive length"));
        }
        Self::measure(scaled, self.exponent, Error::LengthOverflow, false)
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
        )
    }

    fn measure<T: Endpoint>(
        scaled: Interval<T>,
        exp: i32,
        range: Error,
        single: bool,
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
        if !scaled.accepts(libm::scalbn(value, -exp), 0.0, 16.0 * f64::EPSILON) {
            return Err(Failure::Retry("accuracy of the scaled result"));
        }
        Ok(value)
    }
}
