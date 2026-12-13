//! Geodesic operations on spheroids.
//!
//! ```
//! use skarn::{Point, Spheroid};
//!
//! let start = Point::new(179.0, 0.0)?;
//! let end = Point::new(-179.0, 0.0)?;
//! let (distance, bearing) = Spheroid::wgs84().inverse(start, end);
//! assert!((distance - 222_638.982).abs() < 0.001);
//! assert_eq!(bearing, Some(90.0));
//! # Ok::<(), skarn::Error>(())
//! ```

use geographiclib_rs::{DirectGeodesic, Geodesic, InverseGeodesic};
use std::f64::consts::TAU;
use std::fmt;

mod area;
mod buffer;
mod line_string;
mod numeric;
mod overlay;
mod polar;
mod ring;
mod segment;
mod sphere;

pub use line_string::LineString;
pub use ring::{Orientation, Region, Ring, Surface};

/// An invalid input or a calculation that could not be completed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    InvalidLongitude,
    InvalidLatitude,
    InvalidBearing,
    InvalidDistance,
    InvalidRadius,
    UnsupportedFlattening,
    TooFewPoints,
    CoincidentEndpoints,
    AmbiguousSegment,
    LengthOverflow,
    TooFewRingPoints,
    RepeatedVertex,
    SelfIntersection,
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
            Self::InvalidRadius => "radius must be positive with a finite circumference",
            Self::UnsupportedFlattening => "flattening must be between -0.02 and 0.02",
            Self::TooFewPoints => "a LineString requires at least two points",
            Self::CoincidentEndpoints => "segment endpoints must be distinct positions",
            Self::AmbiguousSegment => "segment has multiple shortest geodesics on this spheroid",
            Self::LengthOverflow => "total length exceeds the range of a finite float",
            Self::TooFewRingPoints => "a Ring requires at least three distinct points",
            Self::RepeatedVertex => "a ring cannot revisit a vertex",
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

    // At a pole different reference meridians still name the same position.
    fn same_position(self, other: Self) -> bool {
        self.latitude == other.latitude
            && (self.longitude == other.longitude || self.latitude.abs() == 90.0)
    }
}

/// A spheroid with precomputed geodesic coefficients. Reuse it across points.
#[derive(Debug, Clone)]
pub struct Spheroid(Geodesic);

impl Spheroid {
    /// Takes an equatorial radius in metres and flattening (a − b) / a.
    /// The radius must be positive with a finite equatorial circumference.
    /// Negative flattening gives a prolate spheroid. The series solution is
    /// restricted to |flattening| ≤ 0.02 to retain full accuracy.
    pub fn new(equatorial_radius: f64, flattening: f64) -> Result<Self, Error> {
        if equatorial_radius <= 0.0 || !(TAU * equatorial_radius).is_finite() {
            return Err(Error::InvalidRadius);
        }
        if !(-0.02..=0.02).contains(&flattening) {
            return Err(Error::UnsupportedFlattening);
        }
        Ok(Self(Geodesic::new(equatorial_radius, flattening)))
    }

    /// A sphere with the given radius in metres.
    pub fn sphere(radius: f64) -> Result<Self, Error> {
        Self::new(radius, 0.0)
    }

    /// The WGS84 reference ellipsoid.
    pub fn wgs84() -> Self {
        Self(Geodesic::wgs84())
    }

    pub fn equatorial_radius(&self) -> f64 {
        self.0.equatorial_radius()
    }

    pub fn flattening(&self) -> f64 {
        self.0.flattening()
    }

    /// Length of the shortest geodesic in metres.
    pub fn distance(&self, start: Point, end: Point) -> f64 {
        self.solve(start, end)
    }

    /// Initial bearing in degrees clockwise from north in [0, 360).
    /// Returns `None` for coincident points. If distinct points have multiple
    /// shortest paths, returns the bearing of one chosen by GeographicLib.
    pub fn bearing(&self, start: Point, end: Point) -> Option<f64> {
        self.inverse(start, end).1
    }

    /// Follows a geodesic from `start` for `distance` metres, starting at
    /// `bearing` degrees clockwise from north. Any finite bearing is valid.
    /// The distance must be finite and non-negative and may extend beyond
    /// the shortest path to the destination.
    pub fn walk(&self, start: Point, bearing: f64, distance: f64) -> Result<Point, Error> {
        if !bearing.is_finite() {
            return Err(Error::InvalidBearing);
        }
        if !distance.is_finite() || distance < 0.0 {
            return Err(Error::InvalidDistance);
        }
        if distance == 0.0 {
            return Ok(start);
        }
        if let Some(sphere) = self.spherical() {
            return sphere
                .position(start, bearing, distance)
                .map(|(point, _)| point);
        }

        let (latitude, longitude): (f64, f64) =
            self.0
                .direct(start.latitude, start.longitude, bearing, distance);
        Point::new(longitude, latitude)
    }

    /// Returns (distance, initial bearing) from a single inverse geodesic solve.
    pub fn inverse(&self, start: Point, end: Point) -> (f64, Option<f64>) {
        let (distance, azimuth, _, _): (f64, f64, f64, f64) = self.solve(start, end);
        let bearing = (distance != 0.0).then(|| {
            let degrees = azimuth.rem_euclid(360.0);
            // A tiny negative azimuth can round to exactly 360 degrees.
            if degrees == 360.0 { 0.0 } else { degrees }
        });
        (distance, bearing)
    }

    // GeographicLib takes latitude first. The return type selects which
    // quantities it computes, so distance-only queries skip the azimuths.
    fn solve<T>(&self, start: Point, end: Point) -> T
    where
        Geodesic: InverseGeodesic<T>,
    {
        self.0
            .inverse(start.latitude, start.longitude, end.latitude, end.longitude)
    }
}
