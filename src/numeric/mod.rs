//! A calculation is retried from its original inputs. Only precision
//! failures are retryable. Errors in the inputs or output range propagate.

mod angle;
mod double;
mod interval;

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
        let mut result = self.evaluate::<f64>();
        if matches!(result, Err(Failure::Retry(_))) && limit > Budget::Binary64 {
            result = self.evaluate::<Fixed<128>>();
        }
        if matches!(result, Err(Failure::Retry(_))) && limit > Budget::Wide {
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
        if !arc.positive() {
            return Err(Failure::Retry("positive length"));
        }
        self.measure(arc, false)
    }

    pub(crate) fn area<T: Endpoint>(self, angle: &Interval<T>) -> Attempt<f64> {
        self.measure(angle, true)
    }

    fn measure<T: Endpoint>(self, units: &Interval<T>, squared: bool) -> Attempt<f64> {
        let mut scaled = units.times(self.mantissa);
        let mut exp = self.exponent;
        if squared {
            scaled = scaled.times(self.mantissa);
            exp *= 2;
        }
        let value = libm::scalbn(scaled.midpoint(), exp);
        if !value.is_finite() || value == 0.0 {
            return Err(Failure::Error(if squared {
                Error::AreaOverflow
            } else {
                Error::LengthOverflow
            }));
        }
        // Scaling back includes the rounding of a subnormal output.
        if !scaled.accepts(libm::scalbn(value, -exp), 0.0, 16.0 * f64::EPSILON) {
            return Err(Failure::Retry("accuracy of the scaled result"));
        }
        Ok(value)
    }
}
