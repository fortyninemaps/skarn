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

fn area_error(relative: Option<f64>, absolute: Option<f64>) -> PyResult<Option<skarn::AreaError>> {
    match (relative, absolute) {
        (None, None) => Ok(None),
        (Some(fraction), None) => Ok(Some(skarn::AreaError::Relative(fraction))),
        (None, Some(cap)) => {
            let limit = skarn::AreaUnits::new(cap).map_err(value_error)?;
            Ok(Some(skarn::AreaError::Absolute(limit)))
        }
        (Some(_), Some(_)) => Err(PyValueError::new_err(
            "relative and absolute area errors are mutually exclusive",
        )),
    }
}

/// A spheroid with a positive equatorial radius and flattening in [-0.02, 0.02].
///
/// The radius sets the unit for distances and linear error limits. Areas and
/// absolute area limits use the square of that unit. The built-in Earth models use
/// metres. Angles always use degrees. Skarn does no unit conversion.
///
/// A custom spheroid requires a positive, finite default_linear_error
/// in the radius unit. WGS84 and GRS80 use 1 mm. CLARKE1866, BESSEL1841
/// and AIRY1830 use 10 m. Set either default_relative_area_error as a
/// fraction of the exact area magnitude or default_absolute_area_error
/// in square units. Both require positive, finite values. Omitting both
/// selects DEFAULT_RELATIVE_AREA_ERROR.
///
/// Linear measurements accept max_error. Area measurements
/// accept either max_relative_error or max_absolute_error. Limits include
/// final rounding for the supplied inputs.
/// An unprovable bound can raise InsufficientPrecisionError.
#[pyclass(frozen, module = "skarn")]
struct Spheroid(skarn::Spheroid);

impl Spheroid {
    fn measurements(&self, linear: Option<f64>) -> PyResult<skarn::Measurements<'_>> {
        let mut m = self.0.measurements();
        if let Some(limit) = linear {
            m = m.with_linear_error(skarn::LinearUnits::new(limit).map_err(value_error)?);
        }
        Ok(m)
    }

    fn area_measurements(
        &self,
        max_relative_error: Option<f64>,
        max_absolute_error: Option<f64>,
    ) -> PyResult<skarn::Measurements<'_>> {
        let m = self.0.measurements();
        match area_error(max_relative_error, max_absolute_error)? {
            Some(limit) => m.with_area_error(limit).map_err(value_error),
            None => Ok(m),
        }
    }
}

#[pymethods]
impl Spheroid {
    #[new]
    #[pyo3(signature = (equatorial_radius, flattening, default_linear_error, *,
        default_relative_area_error=None, default_absolute_area_error=None))]
    fn new(
        equatorial_radius: f64,
        flattening: f64,
        default_linear_error: f64,
        default_relative_area_error: Option<f64>,
        default_absolute_area_error: Option<f64>,
    ) -> PyResult<Self> {
        let linear = skarn::LinearUnits::new(default_linear_error).map_err(value_error)?;
        let area = area_error(default_relative_area_error, default_absolute_area_error)?
            .unwrap_or_default();
        skarn::Spheroid::new(equatorial_radius, flattening, linear, area)
            .map(Self)
            .map_err(value_error)
    }

    /// Construct a sphere with the same error options as Spheroid and zero flattening.
    #[staticmethod]
    #[pyo3(signature = (radius, default_linear_error, *,
        default_relative_area_error=None, default_absolute_area_error=None))]
    fn sphere(
        radius: f64,
        default_linear_error: f64,
        default_relative_area_error: Option<f64>,
        default_absolute_area_error: Option<f64>,
    ) -> PyResult<Self> {
        Self::new(
            radius,
            0.0,
            default_linear_error,
            default_relative_area_error,
            default_absolute_area_error,
        )
    }

    #[getter]
    fn equatorial_radius(&self) -> f64 {
        self.0.equatorial_radius()
    }

    #[getter]
    fn flattening(&self) -> f64 {
        self.0.flattening()
    }

    /// The linear error limit in the radius unit used unless overridden.
    #[getter]
    fn default_linear_error(&self) -> f64 {
        self.0.default_linear_error().get()
    }

    /// The area limit as a fraction of the exact magnitude, or None for an absolute limit.
    #[getter]
    fn default_relative_area_error(&self) -> Option<f64> {
        match self.0.default_area_error() {
            skarn::AreaError::Relative(fraction) => Some(fraction),
            skarn::AreaError::Absolute(_) => None,
        }
    }

    /// The area limit in square units, or None for a relative limit.
    #[getter]
    fn default_absolute_area_error(&self) -> Option<f64> {
        match self.0.default_area_error() {
            skarn::AreaError::Absolute(limit) => Some(limit.get()),
            skarn::AreaError::Relative(_) => None,
        }
    }

    /// Return the shortest surface distance. The result and max_error
    /// use the same unit as the equatorial radius.
    #[pyo3(signature = (start, end, *, max_error=None))]
    fn distance(&self, start: &Point, end: &Point, max_error: Option<f64>) -> PyResult<f64> {
        self.measurements(max_error)?
            .distance(start.0, end.0)
            .map_err(value_error)
    }

    /// Sum the lengths of the shortest geodesic edges. max_error applies
    /// to the total across all edges in the unit of the equatorial radius.
    #[pyo3(signature = (line, *, max_error=None))]
    fn length(&self, py: Python<'_>, line: &LineString, max_error: Option<f64>) -> PyResult<f64> {
        let m = self.measurements(max_error)?;
        py.detach(|| m.length(&line.0)).map_err(value_error)
    }

    /// Raise ValueError if the ring is invalid on this spheroid.
    fn validate(&self, py: Python<'_>, ring: &Ring) -> PyResult<()> {
        py.detach(|| self.0.validate(&ring.0)).map_err(value_error)
    }

    /// Total spheroid area in square units, subject to the default area limit.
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

    /// Return the signed area of the smaller side in square units. Set either
    /// max_relative_error as a fraction of the magnitude or max_absolute_error
    /// in square units. Omit both to use the spheroid's area limit.
    #[pyo3(signature = (ring, *, max_relative_error=None, max_absolute_error=None))]
    fn signed_area(
        &self,
        py: Python<'_>,
        ring: &Ring,
        max_relative_error: Option<f64>,
        max_absolute_error: Option<f64>,
    ) -> PyResult<f64> {
        let m = self.area_measurements(max_relative_error, max_absolute_error)?;
        py.detach(|| m.signed_area(&ring.0)).map_err(value_error)
    }

    /// Return the selected area in square units after subtracting holes.
    /// Set either max_relative_error as a fraction of the result or
    /// max_absolute_error in square units. Omit both to use the spheroid's area limit.
    #[pyo3(signature = (geometry, *, max_relative_error=None, max_absolute_error=None))]
    fn area(
        &self,
        py: Python<'_>,
        geometry: &Bound<'_, PyAny>,
        max_relative_error: Option<f64>,
        max_absolute_error: Option<f64>,
    ) -> PyResult<f64> {
        let m = self.area_measurements(max_relative_error, max_absolute_error)?;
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
        let m = self.measurements(max_error)?;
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
    /// The heading must reach a point within max_error of the destination
    /// along a shortest route. max_error uses the radius unit.
    /// Coincident positions give zero. Ties raise AmbiguousGeodesicError.
    #[pyo3(signature = (start, end, *, max_error=None))]
    fn bearing(&self, start: &Point, end: &Point, max_error: Option<f64>) -> PyResult<f64> {
        self.measurements(max_error)?
            .bearing(start.0, end.0)
            .map_err(value_error)
    }

    /// Follow a geodesic from start and return the resulting Point.
    /// The initial bearing is in degrees clockwise from north. Distance must
    /// be non-negative. Both inputs must be finite. max_error bounds
    /// the surface distance to the exact endpoint. Both distance and
    /// max_error use the same unit as the equatorial radius.
    #[pyo3(signature = (start, bearing, distance, *, max_error=None))]
    fn walk(
        &self,
        start: &Point,
        bearing: f64,
        distance: f64,
        max_error: Option<f64>,
    ) -> PyResult<Point> {
        self.measurements(max_error)?
            .walk(start.0, bearing, distance)
            .map(Point)
            .map_err(value_error)
    }

    /// Return (distance, initial bearing) in a single calculation.
    /// Together the results must reach a point within max_error of the
    /// destination along a shortest route. max_error uses the radius unit.
    /// Coincident positions give (0, 0). Ties raise AmbiguousGeodesicError.
    #[pyo3(signature = (start, end, *, max_error=None))]
    fn inverse(&self, start: &Point, end: &Point, max_error: Option<f64>) -> PyResult<(f64, f64)> {
        self.measurements(max_error)?
            .inverse(start.0, end.0)
            .map_err(value_error)
    }

    fn __repr__(&self) -> String {
        let arg = match self.0.default_area_error() {
            skarn::AreaError::Relative(skarn::DEFAULT_RELATIVE_AREA_ERROR) => String::new(),
            skarn::AreaError::Relative(fraction) => {
                format!(", default_relative_area_error={fraction:?}")
            }
            skarn::AreaError::Absolute(limit) => {
                format!(", default_absolute_area_error={:?}", limit.get())
            }
        };
        format!(
            "Spheroid({:?}, {:?}, {:?}{arg})",
            self.equatorial_radius(),
            self.flattening(),
            self.default_linear_error()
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
    module.add(
        "DEFAULT_RELATIVE_AREA_ERROR",
        skarn::DEFAULT_RELATIVE_AREA_ERROR,
    )?;
    module.add("WGS84", Spheroid(skarn::Spheroid::wgs84()))?;
    module.add("GRS80", Spheroid(skarn::Spheroid::grs80()))?;
    module.add("CLARKE1866", Spheroid(skarn::Spheroid::clarke1866()))?;
    module.add("BESSEL1841", Spheroid(skarn::Spheroid::bessel1841()))?;
    module.add("AIRY1830", Spheroid(skarn::Spheroid::airy1830()))
}
