use pyo3::exceptions::{PyIndexError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PySlice, PyTuple};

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

/// An immutable sequence of at least two points with distinct neighbours.
#[pyclass(frozen, eq, module = "skarn")]
#[derive(PartialEq)]
struct LineString(skarn::LineString);

#[pymethods]
impl LineString {
    #[new]
    fn new(points: &Bound<'_, PyAny>) -> PyResult<Self> {
        let vertices = points
            .try_iter()?
            .map(|item| Ok(item?.cast::<Point>()?.get().0))
            .collect::<PyResult<Vec<_>>>()?;
        skarn::LineString::new(vertices)
            .map(Self)
            .map_err(value_error)
    }

    fn __len__(&self) -> usize {
        self.0.len()
    }

    fn __iter__(slf: Py<Self>) -> LineStringIterator {
        LineStringIterator {
            line: slf,
            index: 0,
        }
    }

    fn __getitem__<'py>(&self, index: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
        let len = self.0.len() as isize;
        if let Ok(slice) = index.cast::<PySlice>() {
            let range = slice.indices(len)?;
            let points = (0..range.slicelength).map(|i| {
                let offset = range.start + i as isize * range.step;
                Point(self.0[offset as usize])
            });
            return Ok(PyTuple::new(index.py(), points)?.into_any());
        }
        let i = index.extract::<isize>()?;
        let i = if i < 0 { len + i } else { i };
        let point = self
            .0
            .get(i as usize)
            .ok_or_else(|| PyIndexError::new_err("LineString index out of range"))?;
        Ok(Bound::new(index.py(), Point(*point))?.into_any())
    }
}

/// Keep the Rust allocation alive and create Python points only as requested.
#[pyclass(module = "skarn")]
struct LineStringIterator {
    line: Py<LineString>,
    index: usize,
}

#[pymethods]
impl LineStringIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self) -> Option<Point> {
        let point = *self.line.get().0.get(self.index)?;
        self.index += 1;
        Some(Point(point))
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

    /// Sum the lengths of the shortest geodesic edges in metres.
    fn length(&self, py: Python<'_>, line: &LineString) -> PyResult<f64> {
        py.detach(|| self.0.length(&line.0)).map_err(value_error)
    }

    /// Return whether point lies on the shortest segment, including its endpoints.
    fn point_on_segment(&self, point: &Point, start: &Point, end: &Point) -> PyResult<bool> {
        self.0
            .point_on_segment(point.0, start.0, end.0)
            .map_err(value_error)
    }

    /// Return whether segments AB and CD cross, touch or overlap.
    fn segments_intersect(&self, a: &Point, b: &Point, c: &Point, d: &Point) -> PyResult<bool> {
        self.0
            .segments_intersect(a.0, b.0, c.0, d.0)
            .map_err(value_error)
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
    module.add_class::<LineString>()?;
    module.add_class::<Spheroid>()?;
    module.add("WGS84", Spheroid(skarn::Spheroid::wgs84()))
}
