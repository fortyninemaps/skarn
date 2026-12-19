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
    Metres,
    "the unit of the equatorial radius (metres for WGS84)"
);
tolerance!(
    SquareMetres,
    "the square of the radius unit (square metres for WGS84)"
);
tolerance!(Degrees, "degrees");

/// An immutable view of a spheroid with per-output numerical error limits.
/// Each limit applies to the final rounded result for the supplied inputs.
/// Linear and position limits use the same unit as the spheroid's radius.
/// Area limits use the square of that unit. No unit conversion takes place.
/// An omitted limit keeps the corresponding [`Spheroid`] default.
/// An unprovable limit can produce [`Error::InsufficientPrecision`].
///
/// ```
/// use skarn::{Degrees, Metres, Point, Spheroid};
///
/// let earth = Spheroid::wgs84();
/// let survey = earth.measurements()
///     .with_linear_error(Metres::new(0.1)?)
///     .with_bearing_error(Degrees::new(0.001)?);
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
    pub(crate) linear_error: Option<Metres>,
    pub(crate) bearing_error: Option<Degrees>,
    pub(crate) position_error: Option<Metres>,
    pub(crate) area_error: Option<SquareMetres>,
}

impl Spheroid {
    /// Borrow this spheroid and configure accuracy with [`Measurements`].
    pub fn measurements(&self) -> Measurements<'_> {
        Measurements {
            spheroid: self,
            linear_error: None,
            bearing_error: None,
            position_error: None,
            area_error: None,
        }
    }
}

impl Measurements<'_> {
    /// Limit distance (also in `inverse`), total length and perimeter.
    pub fn with_linear_error(self, limit: Metres) -> Self {
        Self {
            linear_error: Some(limit),
            ..self
        }
    }

    /// Limit the initial bearing error modulo 360°, including in `inverse`.
    pub fn with_bearing_error(self, limit: Degrees) -> Self {
        Self {
            bearing_error: Some(limit),
            ..self
        }
    }

    /// Limit the surface distance from a `walk` result to the exact endpoint.
    pub fn with_position_error(self, limit: Metres) -> Self {
        Self {
            position_error: Some(limit),
            ..self
        }
    }

    /// Limit the error of `area` and `signed_area` across all boundaries.
    pub fn with_area_error(self, limit: SquareMetres) -> Self {
        Self {
            area_error: Some(limit),
            ..self
        }
    }
}
