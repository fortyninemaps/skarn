use pyo3::{exceptions::PyValueError, prelude::*};

fn value_error(error: skarn::Error) -> PyErr {
    PyValueError::new_err(error.to_string())
}

/// A longitude and geodetic latitude in degrees.
#[pyclass(frozen, eq, module = "skarn")]
#[derive(PartialEq)]
struct Point(skarn::Point);

#[pymethods]
impl Point {
    #[new]
    fn new(longitude: f64, latitude: f64) -> PyResult<Self> {
        skarn::Point::new(longitude, latitude)
            .map(Self)
            .map_err(value_error)
    }

    #[getter]
    fn longitude(&self) -> f64 {
        self.0.longitude()
    }

    #[getter]
    fn latitude(&self) -> f64 {
        self.0.latitude()
    }

    fn __repr__(&self) -> String {
        format!("Point({:?}, {:?})", self.longitude(), self.latitude())
    }
}

/// A spheroid with equatorial radius in metres and flattening in [-0.02, 0.02].
#[pyclass(frozen, module = "skarn")]
struct Spheroid(skarn::Spheroid);

#[pymethods]
impl Spheroid {
    #[new]
    fn new(equatorial_radius: f64, flattening: f64) -> PyResult<Self> {
        skarn::Spheroid::new(equatorial_radius, flattening)
            .map(Self)
            .map_err(value_error)
    }

    /// Construct a sphere with the given radius in metres.
    #[staticmethod]
    fn sphere(radius: f64) -> PyResult<Self> {
        skarn::Spheroid::sphere(radius)
            .map(Self)
            .map_err(value_error)
    }

    #[getter]
    fn equatorial_radius(&self) -> f64 {
        self.0.equatorial_radius()
    }

    #[getter]
    fn flattening(&self) -> f64 {
        self.0.flattening()
    }

    /// Return the shortest surface distance in metres.
    fn distance(&self, start: &Point, end: &Point) -> f64 {
        self.0.distance(start.0, end.0)
    }

    /// Return the initial bearing clockwise from north in degrees, or None
    /// for coincident points. Ties use one of the shortest paths.
    fn bearing(&self, start: &Point, end: &Point) -> Option<f64> {
        self.0.bearing(start.0, end.0)
    }

    /// Follow a geodesic from start and return the resulting Point.
    /// The initial bearing is in degrees clockwise from north. Distance
    /// is in metres and must be non-negative. Both inputs must be finite.
    fn walk(&self, start: &Point, bearing: f64, distance: f64) -> PyResult<Point> {
        self.0
            .walk(start.0, bearing, distance)
            .map(Point)
            .map_err(value_error)
    }

    /// Return (distance, initial bearing) in a single calculation.
    fn inverse(&self, start: &Point, end: &Point) -> (f64, Option<f64>) {
        self.0.inverse(start.0, end.0)
    }

    fn __repr__(&self) -> String {
        format!(
            "Spheroid({:?}, {:?})",
            self.equatorial_radius(),
            self.flattening()
        )
    }
}

#[pymodule]
fn _skarn(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<Point>()?;
    module.add_class::<Spheroid>()?;
    module.add("WGS84", Spheroid(skarn::Spheroid::wgs84()))
}
