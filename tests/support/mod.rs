use skarn::{AreaError, LinearUnits, Spheroid};

/// Absolute limit in the radius unit for custom test spheroids.
pub fn linear_limit() -> LinearUnits {
    LinearUnits::new(0.001).unwrap()
}

#[track_caller]
pub fn spheroid(radius: f64, flattening: f64) -> Spheroid {
    Spheroid::new(radius, flattening, linear_limit(), AreaError::default()).unwrap()
}

#[track_caller]
pub fn sphere(radius: f64) -> Spheroid {
    spheroid(radius, 0.)
}
