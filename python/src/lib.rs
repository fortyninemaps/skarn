use pyo3::exceptions::{PyIndexError, PyOverflowError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyInt, PySlice, PyTuple};

pyo3::create_exception!(
    skarn,
    InsufficientPrecisionError,
    PyValueError,
    "Skarn could not resolve the requested result within its precision limit."
);

pyo3::create_exception!(
    skarn,
    AmbiguousGeodesicError,
    PyValueError,
    "The positions have multiple shortest geodesics."
);

fn value_error(error: skarn::Error) -> PyErr {
    match error {
        skarn::Error::AmbiguousGeodesic => AmbiguousGeodesicError::new_err(error.to_string()),
        skarn::Error::InsufficientPrecision { .. } => {
            InsufficientPrecisionError::new_err(error.to_string())
        }
        _ => PyValueError::new_err(error.to_string()),
    }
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

fn extract_points(iterable: &Bound<'_, PyAny>) -> PyResult<Vec<skarn::Point>> {
    iterable
        .try_iter()?
        .map(|item| Ok(item?.cast::<Point>()?.get().0))
        .collect()
}

fn vertex_at<'py>(
    points: &[skarn::Point],
    index: &Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyAny>> {
    let len = points.len() as isize;
    if let Ok(slice) = index.cast::<PySlice>() {
        let range = slice.indices(len)?;
        let points = (0..range.slicelength).map(|i| {
            let offset = range.start + i as isize * range.step;
            Point(points[offset as usize])
        });
        return Ok(PyTuple::new(index.py(), points)?.into_any());
    }
    let out_of_range = || PyIndexError::new_err("vertex index out of range");
    let i = match index.extract::<isize>() {
        // Preserve exceptions raised by a custom __index__ implementation.
        Err(err)
            if index.is_instance_of::<PyInt>()
                && err.is_instance_of::<PyOverflowError>(index.py()) =>
        {
            return Err(out_of_range());
        }
        result => result?,
    };
    let i = if i < 0 { len + i } else { i };
    let point = points.get(i as usize).ok_or_else(out_of_range)?;
    Ok(Bound::new(index.py(), Point(*point))?.into_any())
}

enum Vertices {
    Line(Py<LineString>),
    Ring(Py<Ring>),
}

/// Holds a reference to the immutable geometry, so iteration copies one point at a time.
#[pyclass(module = "skarn")]
struct PointIterator {
    vertices: Vertices,
    index: usize,
}

#[pymethods]
impl PointIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self) -> Option<Point> {
        let vertices: &[skarn::Point] = match &self.vertices {
            Vertices::Line(line) => &line.get().0,
            Vertices::Ring(ring) => &ring.get().0,
        };
        let point = *vertices.get(self.index)?;
        self.index += 1;
        Some(Point(point))
    }
}

/// An immutable sequence of at least two points with distinct neighbours.
#[pyclass(sequence, frozen, eq, module = "skarn")]
#[derive(PartialEq)]
struct LineString(skarn::LineString);

#[pymethods]
impl LineString {
    #[new]
    fn new(points: &Bound<'_, PyAny>) -> PyResult<Self> {
        skarn::LineString::new(extract_points(points)?)
            .map(Self)
            .map_err(value_error)
    }

    fn __len__(&self) -> usize {
        self.0.len()
    }

    fn __iter__(slf: Py<Self>) -> PointIterator {
        PointIterator {
            vertices: Vertices::Line(slf),
            index: 0,
        }
    }

    fn __getitem__<'py>(&self, index: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
        vertex_at(&self.0, index)
    }
}

/// An implicitly closed, directed boundary with the interior on the left.
/// Spheroid operations check for crossings and ambiguous edges.
#[pyclass(sequence, frozen, eq, module = "skarn")]
#[derive(PartialEq)]
struct Ring(skarn::Ring);

#[pymethods]
impl Ring {
    #[new]
    fn new(points: &Bound<'_, PyAny>) -> PyResult<Self> {
        skarn::Ring::new(extract_points(points)?)
            .map(Self)
            .map_err(value_error)
    }

    fn __len__(&self) -> usize {
        self.0.len()
    }

    fn __iter__(slf: Py<Self>) -> PointIterator {
        PointIterator {
            vertices: Vertices::Ring(slf),
            index: 0,
        }
    }

    fn __getitem__<'py>(&self, index: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
        vertex_at(&self.0, index)
    }

    /// Select the complementary interior.
    fn reversed(&self) -> Self {
        Self(self.0.reversed())
    }
}

/// A set of directed boundaries, including any holes and disconnected parts.
#[pyclass(frozen, module = "skarn")]
struct Region(skarn::Region);

#[pymethods]
impl Region {
    #[getter]
    fn rings<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        PyTuple::new(py, self.0.rings().iter().cloned().map(Ring))
    }

    #[getter]
    fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    #[getter]
    fn is_full(&self) -> bool {
        self.0.is_full()
    }

    fn __bool__(&self) -> bool {
        !self.0.is_empty()
    }
}

fn surface<'a>(obj: &'a Bound<'_, PyAny>) -> PyResult<skarn::Surface<'a>> {
    if let Ok(ring) = obj.cast::<Ring>() {
        Ok((&ring.get().0).into())
    } else if let Ok(region) = obj.cast::<Region>() {
        Ok((&region.get().0).into())
    } else {
        Err(pyo3::exceptions::PyTypeError::new_err(
            "expected a Ring or Region",
        ))
    }
}

/// A spheroid with a positive equatorial radius and flattening in [-0.02, 0.02].
///
/// The radius sets the unit for distances and linear error limits. Areas and
/// area limits use the square of that unit. The built-in Earth models use
/// metres. Angles always use degrees. Skarn does no unit conversion.
///
/// Optional measurement limits bound absolute numerical error for the
/// supplied inputs, including final rounding. Omit a limit or pass None
/// to keep that output's default. A limit must be positive and finite.
/// An unprovable bound can raise InsufficientPrecisionError.
#[pyclass(frozen, module = "skarn")]
struct Spheroid(skarn::Spheroid);

impl Spheroid {
    fn measurements(
        &self,
        linear: Option<f64>,
        bearing: Option<f64>,
    ) -> PyResult<skarn::Measurements<'_>> {
        let mut m = self.0.measurements();
        if let Some(limit) = linear {
            m = m.with_linear_error(skarn::Metres::new(limit).map_err(value_error)?);
        }
        if let Some(limit) = bearing {
            m = m.with_bearing_error(skarn::Degrees::new(limit).map_err(value_error)?);
        }
        Ok(m)
    }

    fn area_measurements(&self, limit: Option<f64>) -> PyResult<skarn::Measurements<'_>> {
        let mut m = self.0.measurements();
        if let Some(limit) = limit {
            m = m.with_area_error(skarn::SquareMetres::new(limit).map_err(value_error)?);
        }
        Ok(m)
    }
}

#[pymethods]
impl Spheroid {
    #[new]
    fn new(equatorial_radius: f64, flattening: f64) -> PyResult<Self> {
        skarn::Spheroid::new(equatorial_radius, flattening)
            .map(Self)
            .map_err(value_error)
    }

    /// Construct a sphere with the radius in the chosen length unit.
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

    /// Return the shortest surface distance. The result and max_error
    /// use the same unit as the equatorial radius.
    #[pyo3(signature = (start, end, *, max_error=None))]
    fn distance(&self, start: &Point, end: &Point, max_error: Option<f64>) -> PyResult<f64> {
        self.measurements(max_error, None)?
            .distance(start.0, end.0)
            .map_err(value_error)
    }

    /// Sum the lengths of the shortest geodesic edges. max_error applies
    /// to the total across all edges in the unit of the equatorial radius.
    #[pyo3(signature = (line, *, max_error=None))]
    fn length(&self, py: Python<'_>, line: &LineString, max_error: Option<f64>) -> PyResult<f64> {
        let m = self.measurements(max_error, None)?;
        py.detach(|| m.length(&line.0)).map_err(value_error)
    }

    /// Raise ValueError if the ring is invalid on this spheroid.
    fn validate(&self, py: Python<'_>, ring: &Ring) -> PyResult<()> {
        py.detach(|| self.0.validate(&ring.0)).map_err(value_error)
    }

    /// Total spheroid area in the square of the radius unit.
    #[getter]
    fn surface_area(&self) -> PyResult<f64> {
        self.0.surface_area().map_err(value_error)
    }

    /// Winding relative to the smaller side, or 'hemisphere' within the
    /// numerical tolerance for equal halves.
    fn orientation(&self, py: Python<'_>, ring: &Ring) -> PyResult<&'static str> {
        use skarn::Orientation::*;
        Ok(
            match py
                .detach(|| self.0.orientation(&ring.0))
                .map_err(value_error)?
            {
                CounterClockwise => "counterclockwise",
                Clockwise => "clockwise",
                Hemisphere => "hemisphere",
            },
        )
    }

    /// Return the signed area of the smaller side. The result and max_error
    /// use the square of the radius unit.
    #[pyo3(signature = (ring, *, max_error=None))]
    fn signed_area(&self, py: Python<'_>, ring: &Ring, max_error: Option<f64>) -> PyResult<f64> {
        let m = self.area_measurements(max_error)?;
        py.detach(|| m.signed_area(&ring.0)).map_err(value_error)
    }

    /// Return the selected area, accumulating all boundaries including holes
    /// before rounding. The result and max_error use the square of the radius unit.
    #[pyo3(signature = (geometry, *, max_error=None))]
    fn area(
        &self,
        py: Python<'_>,
        geometry: &Bound<'_, PyAny>,
        max_error: Option<f64>,
    ) -> PyResult<f64> {
        let m = self.area_measurements(max_error)?;
        let geometry = surface(geometry)?;
        py.detach(|| m.area(geometry)).map_err(value_error)
    }

    /// Return the total length of the closed boundaries. max_error applies
    /// to the whole perimeter, including holes, in the unit of the equatorial radius.
    #[pyo3(signature = (geometry, *, max_error=None))]
    fn perimeter(
        &self,
        py: Python<'_>,
        geometry: &Bound<'_, PyAny>,
        max_error: Option<f64>,
    ) -> PyResult<f64> {
        let m = self.measurements(max_error, None)?;
        let geometry = surface(geometry)?;
        py.detach(|| m.perimeter(geometry)).map_err(value_error)
    }

    /// Test strict interior membership, excluding the boundary.
    fn contains(
        &self,
        py: Python<'_>,
        geometry: &Bound<'_, PyAny>,
        point: &Point,
    ) -> PyResult<bool> {
        let geometry = surface(geometry)?;
        py.detach(|| self.0.contains(geometry, point.0))
            .map_err(value_error)
    }

    /// Test membership including the boundary.
    fn covers(&self, py: Python<'_>, geometry: &Bound<'_, PyAny>, point: &Point) -> PyResult<bool> {
        let geometry = surface(geometry)?;
        py.detach(|| self.0.covers(geometry, point.0))
            .map_err(value_error)
    }

    /// Return whether two line strings share a positive-length stretch.
    fn overlaps(&self, py: Python<'_>, a: &LineString, b: &LineString) -> PyResult<bool> {
        py.detach(|| self.0.overlaps(&a.0, &b.0))
            .map_err(value_error)
    }

    /// Return the common stretches in traversal order along the first line.
    fn overlap(&self, py: Python<'_>, a: &LineString, b: &LineString) -> PyResult<Vec<LineString>> {
        let parts = py
            .detach(|| self.0.overlap(&a.0, &b.0))
            .map_err(value_error)?;
        Ok(parts.into_iter().map(LineString).collect())
    }

    /// Approximate a disc or round-ended corridor with geodesic edges.
    /// The buffer radius uses the same unit as the equatorial radius.
    /// segments is the number of samples per circle.
    #[pyo3(signature = (geometry, radius, segments=64))]
    fn buffer<'py>(
        &self,
        py: Python<'py>,
        geometry: &Bound<'py, PyAny>,
        radius: f64,
        segments: isize,
    ) -> PyResult<Bound<'py, PyAny>> {
        let segments =
            usize::try_from(segments).map_err(|_| value_error(skarn::Error::InvalidResolution))?;
        if let Ok(p) = geometry.cast::<Point>() {
            let point = p.get().0;
            let ring = py
                .detach(|| self.0.buffer_point(point, radius, segments))
                .map_err(value_error)?;
            return Ok(Bound::new(py, Ring(ring))?.into_any());
        }
        let line = &geometry.cast::<LineString>()?.get().0;
        let region = py
            .detach(|| self.0.buffer_line(line, radius, segments))
            .map_err(value_error)?;
        if let [ring] = region.rings() {
            Ok(Bound::new(py, Ring(ring.clone()))?.into_any())
        } else {
            Ok(Bound::new(py, Region(region))?.into_any())
        }
    }

    /// Area belonging to either input.
    fn union(
        &self,
        py: Python<'_>,
        a: &Bound<'_, PyAny>,
        b: &Bound<'_, PyAny>,
    ) -> PyResult<Region> {
        let (a, b) = (surface(a)?, surface(b)?);
        py.detach(|| self.0.union(a, b))
            .map(Region)
            .map_err(value_error)
    }

    /// Common area. Isolated point and edge contacts have empty intersection.
    fn intersection(
        &self,
        py: Python<'_>,
        a: &Bound<'_, PyAny>,
        b: &Bound<'_, PyAny>,
    ) -> PyResult<Region> {
        let (a, b) = (surface(a)?, surface(b)?);
        py.detach(|| self.0.intersection(a, b))
            .map(Region)
            .map_err(value_error)
    }

    /// Part of the first input outside the second.
    fn difference(
        &self,
        py: Python<'_>,
        a: &Bound<'_, PyAny>,
        b: &Bound<'_, PyAny>,
    ) -> PyResult<Region> {
        let (a, b) = (surface(a)?, surface(b)?);
        py.detach(|| self.0.difference(a, b))
            .map(Region)
            .map_err(value_error)
    }

    /// Area belonging to exactly one input.
    fn symmetric_difference(
        &self,
        py: Python<'_>,
        a: &Bound<'_, PyAny>,
        b: &Bound<'_, PyAny>,
    ) -> PyResult<Region> {
        let (a, b) = (surface(a)?, surface(b)?);
        py.detach(|| self.0.symmetric_difference(a, b))
            .map(Region)
            .map_err(value_error)
    }

    /// Test whether the point lies on the segment, including either endpoint.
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

    /// Return the initial bearing clockwise from north in degrees.
    /// max_error_deg measures angular error modulo 360 degrees.
    /// Coincident positions give zero. Ties raise AmbiguousGeodesicError.
    #[pyo3(signature = (start, end, *, max_error_deg=None))]
    fn bearing(&self, start: &Point, end: &Point, max_error_deg: Option<f64>) -> PyResult<f64> {
        self.measurements(None, max_error_deg)?
            .bearing(start.0, end.0)
            .map_err(value_error)
    }

    /// Follow a geodesic from start and return the resulting Point.
    /// The initial bearing is in degrees clockwise from north. Distance must
    /// be non-negative. Both inputs must be finite. max_position_error bounds
    /// the surface distance to the exact endpoint. Both distance and
    /// max_position_error use the same unit as the equatorial radius.
    #[pyo3(signature = (start, bearing, distance, *, max_position_error=None))]
    fn walk(
        &self,
        start: &Point,
        bearing: f64,
        distance: f64,
        max_position_error: Option<f64>,
    ) -> PyResult<Point> {
        let mut m = self.0.measurements();
        if let Some(limit) = max_position_error {
            m = m.with_position_error(skarn::Metres::new(limit).map_err(value_error)?);
        }
        m.walk(start.0, bearing, distance)
            .map(Point)
            .map_err(value_error)
    }

    /// Return (distance, initial bearing) in a single calculation.
    /// max_distance_error uses the same unit as the equatorial radius.
    /// max_bearing_error_deg applies independently in degrees.
    /// Coincident positions give (0, 0). Ties raise AmbiguousGeodesicError.
    #[pyo3(signature = (start, end, *, max_distance_error=None, max_bearing_error_deg=None))]
    fn inverse(
        &self,
        start: &Point,
        end: &Point,
        max_distance_error: Option<f64>,
        max_bearing_error_deg: Option<f64>,
    ) -> PyResult<(f64, f64)> {
        self.measurements(max_distance_error, max_bearing_error_deg)?
            .inverse(start.0, end.0)
            .map_err(value_error)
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
    module.add(
        "InsufficientPrecisionError",
        module.py().get_type::<InsufficientPrecisionError>(),
    )?;
    module.add(
        "AmbiguousGeodesicError",
        module.py().get_type::<AmbiguousGeodesicError>(),
    )?;
    module.add_class::<Point>()?;
    module.add_class::<LineString>()?;
    module.add_class::<Ring>()?;
    module.add_class::<Region>()?;
    module.add_class::<Spheroid>()?;
    module.add("WGS84", Spheroid(skarn::Spheroid::wgs84()))?;
    module.add("GRS80", Spheroid(skarn::Spheroid::grs80()))?;
    module.add("CLARKE1866", Spheroid(skarn::Spheroid::clarke1866()))?;
    module.add("BESSEL1841", Spheroid(skarn::Spheroid::bessel1841()))?;
    module.add("AIRY1830", Spheroid(skarn::Spheroid::airy1830()))
}
