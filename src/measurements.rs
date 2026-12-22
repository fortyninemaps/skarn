//! Absolute numerical error goals for measurements of the stored inputs.
use crate::{Error, Spheroid};

macro_rules! tolerance {
    ($name:ident, $unit:literal) => {
        #[doc = concat!("A strictly positive, finite maximum error in ", $unit, ".")]
        #[derive(Clone, Copy, Debug, PartialEq)]
        pub struct $name(f64);

        impl $name {
            /// Reject zero, negative and non-finite allowances.
            pub fn new(value: f64) -> Result<Self, Error> {
                if value > 0. && value.is_finite() {
                    Ok(Self(value))
                } else {
                    Err(Error::InvalidTolerance)
                }
            }

            /// The maximum absolute error in the indicated unit.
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

// The default is relative to the body, never to the measured length.
// Preserve the ratio even when the limit in output units would underflow.
#[derive(Clone, Copy, Debug)]
pub(crate) enum LinearError {
    Default,
    Absolute(LinearUnits),
}

impl LinearError {
    // 1 / 6_378_137_000 rounds up in binary64. Use its lower neighbour.
    pub(crate) const DEFAULT_ARC: f64 = f64::from_bits((1_f64 / 6_378_137_000.).to_bits() - 1);

    pub(crate) fn arc_budget(self, radius: f64) -> f64 {
        match self {
            Self::Default => Self::DEFAULT_ARC,
            Self::Absolute(limit) => limit.get() / radius,
        }
    }
}

/// An immutable view of a spheroid with linear and area error limits.
/// Each limit applies to the final rounded result for the supplied inputs.
/// The default linear allowance scales with the radius, giving 1 mm on WGS84.
/// Explicit linear limits use the unit of the equatorial radius.
/// Area limits use the square of that unit. No unit conversion takes place.
/// An omitted limit keeps the corresponding [`Spheroid`] default.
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
    pub(crate) linear_error: LinearError,
    pub(crate) area_error: Option<AreaUnits>,
}

impl Spheroid {
    /// Borrow this spheroid and configure accuracy with [`Measurements`].
    pub fn measurements(&self) -> Measurements<'_> {
        Measurements {
            spheroid: self,
            linear_error: LinearError::Default,
            area_error: None,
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
            linear_error: LinearError::Absolute(limit),
            ..self
        }
    }

    /// Limit the error of `area` and `signed_area` across all boundaries.
    pub fn with_area_error(self, limit: AreaUnits) -> Self {
        Self {
            area_error: Some(limit),
            ..self
        }
    }
}
