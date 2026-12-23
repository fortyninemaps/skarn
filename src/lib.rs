//! Geodesic operations on spheroids.
//!
//! ```
//! use skarn::{Point, Spheroid};
//!
//! let start = Point::new(179.0, 0.0)?;
//! let end = Point::new(-179.0, 0.0)?;
//! let (distance, bearing) = Spheroid::wgs84().inverse(start, end)?;
//! assert!((distance - 222_638.982).abs() < 0.001);
//! assert_eq!(bearing, 90.0);
//! # Ok::<(), skarn::Error>(())
//! ```

use std::f64::consts::TAU;
use std::fmt;
use std::sync::{Arc, OnceLock};

mod area;
#[cfg(feature = "bench-counters")]
#[doc(hidden)]
pub mod bench_counters;
mod buffer;
mod geodesic;
mod line_string;
mod measurements;
mod numeric;
mod overlay;
#[cfg(test)]
mod polar;
mod ring;
mod segment;
mod sphere;

pub use line_string::LineString;
pub use measurements::{AreaError, AreaUnits, LinearUnits, Measurements};
pub use ring::{Orientation, Region, Ring, Surface};

/// An invalid input or a calculation that could not be completed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    InvalidLongitude,
    InvalidLatitude,
    InvalidBearing,
    InvalidDistance,
    InvalidTolerance,
    InvalidRadius,
    UnsupportedFlattening,
    TooFewPoints,
    CoincidentEndpoints,
    AmbiguousSegment,
    AmbiguousGeodesic,
    LengthOverflow,
    TooFewRingPoints,
    RepeatedVertex,
    SelfIntersection,
    InvalidRegion,
    IndeterminateTopology,
    AreaOverflow,
    InsufficientPrecision {
        operation: &'static str,
        decision: &'static str,
    },
    InvalidBufferRadius,
    InvalidResolution,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidLongitude => "longitude must be finite",
            Self::InvalidLatitude => "latitude must be between -90 and 90 degrees",
            Self::InvalidBearing => "bearing must be finite",
            Self::InvalidDistance => "distance must be finite and non-negative",
            Self::InvalidTolerance => "maximum error must be positive and finite",
            Self::InvalidRadius => "radius must be positive with a finite circumference",
            Self::UnsupportedFlattening => "flattening must be between -0.02 and 0.02",
            Self::TooFewPoints => "a LineString requires at least two points",
            Self::CoincidentEndpoints => "segment endpoints must be distinct positions",
            Self::AmbiguousSegment => "segment has multiple shortest geodesics on this spheroid",
            Self::AmbiguousGeodesic => "multiple shortest geodesics have different bearings",
            Self::LengthOverflow => "length is outside the range of a finite positive float",
            Self::TooFewRingPoints => "a Ring requires at least three distinct points",
            Self::RepeatedVertex => "a ring cannot revisit a vertex",
            Self::InvalidRegion => {
                "region boundaries cross, overlap or have inconsistent nesting on this spheroid"
            }
            Self::SelfIntersection => "ring edges cross, touch or double back",
            Self::IndeterminateTopology => "cannot resolve the boundary at this precision",
            Self::AreaOverflow => "surface area is outside the range of a finite positive float",
            Self::InsufficientPrecision {
                operation,
                decision,
            } => {
                return write!(f, "insufficient precision for {operation} ({decision})");
            }
            Self::InvalidBufferRadius => {
                "buffer radius must be positive, finite and within the shortest geodesic range"
            }
            Self::InvalidResolution => {
                "buffer resolution must be at least four segments per circle"
            }
        })
    }
}

impl std::error::Error for Error {}

/// Fraction of the exact area magnitude used by [`AreaError::default`]
/// and all built-in spheroids.
pub const DEFAULT_RELATIVE_AREA_ERROR: f64 = 16. * f64::EPSILON;

/// Geodetic coordinates in degrees. The same point can be used on any spheroid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point {
    longitude: f64,
    latitude: f64,
}

impl Point {
    /// Wraps finite longitudes to [-180, 180) and requires latitude in [-90, 90].
    /// At a pole the longitude defines the reference meridian for bearings.
    pub fn new(longitude: f64, latitude: f64) -> Result<Self, Error> {
        if !longitude.is_finite() {
            return Err(Error::InvalidLongitude);
        }
        if !(-90.0..=90.0).contains(&latitude) {
            return Err(Error::InvalidLatitude);
        }

        // Reduce before shifting to preserve small offsets from Greenwich.
        let longitude = longitude % 360.0;
        let longitude = if longitude >= 180.0 {
            longitude - 360.0
        } else if longitude < -180.0 {
            longitude + 360.0
        } else {
            longitude
        };
        Ok(Self {
            longitude,
            latitude,
        })
    }

    pub fn longitude(self) -> f64 {
        self.longitude
    }

    pub fn latitude(self) -> f64 {
        self.latitude
    }

    // Use only for position-based operations that do not need a
    // bearing frame. Normalize signed zeros for exact graph keys.
    fn position(self) -> Self {
        Self {
            longitude: if self.latitude.abs() == 90. {
                0.
            } else {
                self.longitude + 0.
            },
            latitude: self.latitude + 0.,
        }
    }

    fn position_key(self) -> (u64, u64) {
        let p = self.position();
        (p.longitude.to_bits(), p.latitude.to_bits())
    }

    // At a pole different reference meridians still name the same position.
    fn same_position(self, other: Self) -> bool {
        self.latitude == other.latitude
            && (self.longitude == other.longitude || self.latitude.abs() == 90.0)
    }
}

/// A reusable spheroid with precomputed geodesic coefficients.
///
/// The equatorial radius sets the unit for distances, buffer radii and
/// linear error limits. Areas and absolute area limits use its square.
/// For example, with a radius in miles, areas are in square miles.
/// Angles are always in degrees. Each spheroid stores an absolute linear
/// limit and an independent area limit. Use [`Spheroid::measurements`]
/// to override the defaults for individual measurements.
#[derive(Clone)]
pub struct Spheroid(Arc<SpheroidData>);

struct SpheroidData {
    radius: f64,
    default_linear_error: LinearUnits,
    default_area_error: AreaError,
    models: geodesic::Models,
    surface_area: OnceLock<Result<f64, Error>>,
}

impl fmt::Debug for Spheroid {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Spheroid")
            .field("equatorial_radius", &self.equatorial_radius())
            .field("flattening", &self.flattening())
            .field("default_linear_error", &self.default_linear_error())
            .field("default_area_error", &self.default_area_error())
            .finish()
    }
}

impl Spheroid {
    /// Construct a spheroid with flattening (a − b) / a and a default
    /// linear error in the same unit as the equatorial radius.
    /// Pass [`AreaError::default()`] for the built-in relative area limit,
    /// or supply a positive, finite fraction or absolute limit in square units.
    /// The radius must be positive with a finite equatorial circumference.
    /// Negative flattening gives a prolate spheroid. The series solution is
    /// restricted to |flattening| ≤ 0.02 to retain full accuracy.
    pub fn new(
        equatorial_radius: f64,
        flattening: f64,
        default_linear_error: LinearUnits,
        default_area_error: AreaError,
    ) -> Result<Self, Error> {
        Self::new_with_errors(
            equatorial_radius,
            flattening,
            default_linear_error,
            default_area_error,
        )
    }

    /// Equivalent to [`Self::new`] with the same linear and area limits.
    pub fn new_with_errors(
        equatorial_radius: f64,
        flattening: f64,
        default_linear_error: LinearUnits,
        default_area_error: AreaError,
    ) -> Result<Self, Error> {
        if equatorial_radius <= 0.0 || !(TAU * equatorial_radius).is_finite() {
            return Err(Error::InvalidRadius);
        }
        if !(-0.02..=0.02).contains(&flattening) {
            return Err(Error::UnsupportedFlattening);
        }
        Ok(Self(Arc::new(SpheroidData {
            radius: equatorial_radius,
            default_linear_error,
            default_area_error: default_area_error.validated()?,
            models: geodesic::Models::new(flattening),
            surface_area: OnceLock::new(),
        })))
    }

    /// Construct a sphere with the same error limits as [`Self::new`]
    /// and zero flattening.
    pub fn sphere(
        radius: f64,
        default_linear_error: LinearUnits,
        default_area_error: AreaError,
    ) -> Result<Self, Error> {
        Self::new(radius, 0.0, default_linear_error, default_area_error)
    }

    fn reference(
        radius: f64,
        flattening: f64,
        linear_error: LinearUnits,
        area_error: AreaError,
    ) -> Self {
        Self::new(radius, flattening, linear_error, area_error).expect("valid reference ellipsoid")
    }

    /// WGS84 (EPSG:7030), in metres with a default linear error of 1 mm.
    pub fn wgs84() -> Self {
        let linear_error = LinearUnits::new(0.001).expect("valid reference error limit");
        let area_error = AreaError::default();
        Self::reference(6_378_137.0, 1.0 / 298.257_223_563, linear_error, area_error)
    }

    /// GRS80 (EPSG:7019), in metres with a default linear error of 1 mm.
    pub fn grs80() -> Self {
        let linear_error = LinearUnits::new(0.001).expect("valid reference error limit");
        let area_error = AreaError::default();
        Self::reference(6_378_137.0, 1.0 / 298.257_222_101, linear_error, area_error)
    }

    /// Clarke 1866 (EPSG:7008), in metres with a default linear error of 10 m.
    pub fn clarke1866() -> Self {
        // Both axes are exact in decimetres, preserving their difference.
        let a_dm = 63_782_064.0;
        let b_dm = 63_565_838.0;
        let linear_error = LinearUnits::new(10.0).expect("valid reference error limit");
        let area_error = AreaError::default();
        Self::reference(a_dm / 10.0, (a_dm - b_dm) / a_dm, linear_error, area_error)
    }

    /// Bessel 1841 (EPSG:7004), in metres with a default linear error of 10 m.
    pub fn bessel1841() -> Self {
        let linear_error = LinearUnits::new(10.0).expect("valid reference error limit");
        let area_error = AreaError::default();
        Self::reference(
            6_377_397.155,
            1.0 / 299.152_812_800,
            linear_error,
            area_error,
        )
    }

    /// Airy 1830 (EPSG:7001), in metres with a default linear error of 10 m.
    pub fn airy1830() -> Self {
        let linear_error = LinearUnits::new(10.0).expect("valid reference error limit");
        let area_error = AreaError::default();
        Self::reference(
            6_377_563.396,
            1.0 / 299.324_964_600,
            linear_error,
            area_error,
        )
    }

    pub fn equatorial_radius(&self) -> f64 {
        self.0.radius
    }

    pub fn flattening(&self) -> f64 {
        self.0.models.flattening()
    }

    /// The linear error limit in the radius unit used unless overridden.
    pub fn default_linear_error(&self) -> LinearUnits {
        self.0.default_linear_error
    }

    /// The default limit for area, signed area and surface area.
    pub fn default_area_error(&self) -> AreaError {
        self.0.default_area_error
    }
}
