//! Numerical error goals for measurements of the stored inputs.
use crate::{DEFAULT_RELATIVE_AREA_ERROR, Error, Spheroid};

fn validate_tolerance(value: f64) -> Result<(), Error> {
    if value > 0. && value.is_finite() {
        Ok(())
    } else {
        Err(Error::InvalidTolerance)
    }
}

macro_rules! tolerance {
    ($name:ident, $unit:literal) => {
        #[doc = concat!("A strictly positive, finite maximum error in ", $unit, ".")]
        #[derive(Clone, Copy, Debug, PartialEq)]
        pub struct $name(f64);

        impl $name {
            /// Reject zero, negative and non-finite allowances.
            pub fn new(value: f64) -> Result<Self, Error> {
                validate_tolerance(value)?;
                Ok(Self(value))
            }

            /// The supplied limit without conversion.
            pub fn get(self) -> f64 {
                self.0
            }
        }
    };
}

tolerance!(
    LinearUnits,
    "the unit of the equatorial radius (metres for WGS84)"
);
tolerance!(
    AreaUnits,
    "the square of the radius unit (square metres for WGS84)"
);

/// One error limit for the final rounded area, including all boundaries.
/// Spheroid constructors and [`Measurements::with_area_error`] validate
/// the relative fraction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AreaError {
    /// A positive, finite fraction of the magnitude of the exact area.
    Relative(f64),
    /// A maximum difference in the square of the radius unit.
    Absolute(AreaUnits),
}

impl Default for AreaError {
    /// A relative limit of [`DEFAULT_RELATIVE_AREA_ERROR`].
    fn default() -> Self {
        Self::Relative(DEFAULT_RELATIVE_AREA_ERROR)
    }
}

impl AreaError {
    pub(crate) fn validated(self) -> Result<Self, Error> {
        if let Self::Relative(fraction) = self {
            validate_tolerance(fraction)?;
        }
        Ok(self)
    }
}

/// An immutable view of a spheroid with linear and area error limits.
/// Each limit applies to the final rounded result for the supplied inputs.
/// The linear limit starts at [`Spheroid::default_linear_error`].
/// The area limit starts at [`Spheroid::default_area_error`].
/// An explicit area limit replaces the previous limit.
/// An unprovable limit can produce [`Error::InsufficientPrecision`].
///
/// ```
/// use skarn::{LinearUnits, Point, Spheroid};
///
/// let earth = Spheroid::wgs84();
/// let survey = earth.measurements()
///     .with_linear_error(LinearUnits::new(0.1)?);
/// let a = Point::new(179., 0.)?;
/// let b = Point::new(-179., 0.)?;
/// let (distance, bearing) = survey.inverse(a, b)?;
/// assert!((distance - 222_638.982).abs() < 0.101);
/// assert_eq!(bearing, 90.);
/// # Ok::<(), skarn::Error>(())
/// ```
#[derive(Clone, Copy, Debug)]
#[must_use]
pub struct Measurements<'a> {
    pub(crate) spheroid: &'a Spheroid,
    pub(crate) linear_error: LinearUnits,
    pub(crate) area_error: AreaError,
}

impl Spheroid {
    /// Borrow this spheroid and configure accuracy with [`Measurements`].
    pub fn measurements(&self) -> Measurements<'_> {
        Measurements {
            spheroid: self,
            linear_error: self.default_linear_error(),
            area_error: self.default_area_error(),
        }
    }
}

impl Measurements<'_> {
    /// Limit distance, total length, perimeter and walk endpoint error.
    /// A bearing must lead to a destination within this distance of the target.
    /// In an inverse, the rounded distance and bearing must reach the same
    /// acceptable destination together.
    pub fn with_linear_error(self, limit: LinearUnits) -> Self {
        Self {
            linear_error: limit,
            ..self
        }
    }

    /// Replace the limit for `area` and `signed_area` across all boundaries.
    /// A non-positive or non-finite fraction gives [`Error::InvalidTolerance`].
    ///
    /// ```
    /// use skarn::{AreaError, AreaUnits, Spheroid};
    ///
    /// let earth = Spheroid::wgs84();
    /// let relative = earth.measurements().with_area_error(AreaError::Relative(1e-12))?;
    /// let absolute = relative.with_area_error(AreaError::Absolute(AreaUnits::new(0.01)?))?;
    /// # Ok::<(), skarn::Error>(())
    /// ```
    pub fn with_area_error(self, limit: AreaError) -> Result<Self, Error> {
        Ok(Self {
            area_error: limit.validated()?,
            ..self
        })
    }
}
