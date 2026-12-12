use crate::segment::Segment;
use crate::{Error, Point, Spheroid};
use geographiclib_rs::{DirectGeodesic, PolygonArea, Winding};
use std::collections::HashSet;
use std::ops::Deref;

/// An implicitly closed boundary. The interior lies to the left of each edge.
/// Simplicity and geodesic uniqueness are checked on the chosen spheroid.
#[derive(Clone, Debug, PartialEq)]
pub struct Ring(Box<[Point]>);

impl Ring {
    /// A final copy of the first position is optional and removed on input.
    pub fn new(points: impl Into<Vec<Point>>) -> Result<Self, Error> {
        let mut points = points.into();
        if points.len() > 1 && points[0].same_position(points[points.len() - 1]) {
            points.pop();
        }
        if points.len() < 3 {
            return Err(Error::TooFewRingPoints);
        }
        let mut seen = HashSet::with_capacity(points.len());
        for p in &points {
            let lon = if p.latitude.abs() == 90.0 {
                0.0
            } else {
                p.longitude
            };
            // Canonicalize signed zero for hashing just as Point equality does.
            if !seen.insert(((lon + 0.0).to_bits(), (p.latitude + 0.0).to_bits())) {
                return Err(Error::RepeatedVertex);
            }
        }
        Ok(Self(points.into_boxed_slice()))
    }

    /// Reverse the boundary, selecting the complementary region.
    pub fn reversed(&self) -> Self {
        Self(self.iter().rev().copied().collect())
    }

    fn pairs(&self) -> impl Iterator<Item = (Point, Point)> + '_ {
        self.iter()
            .copied()
            .zip(self.iter().copied().cycle().skip(1))
    }
}

impl Deref for Ring {
    type Target = [Point];

    fn deref(&self) -> &[Point] {
        &self.0
    }
}

impl<'a> IntoIterator for &'a Ring {
    type Item = &'a Point;
    type IntoIter = std::slice::Iter<'a, Point>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl IntoIterator for Ring {
    type Item = Point;
    type IntoIter = std::vec::IntoIter<Point>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}

/// Winding relative to the smaller side. Equal halves have no smaller side.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Orientation {
    CounterClockwise,
    Clockwise,
    Hemisphere,
}

/// A set of directed boundaries, possibly including holes or disjoint parts.
/// With no boundaries the region can be empty or cover the whole spheroid.
#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    rings: Box<[Ring]>,
    full: bool,
}

impl Region {
    pub(crate) fn from_boundaries(rings: Vec<Ring>, inside: bool) -> Self {
        Self {
            full: rings.is_empty() && inside,
            rings: rings.into_boxed_slice(),
        }
    }

    pub fn rings(&self) -> &[Ring] {
        &self.rings
    }

    pub fn is_empty(&self) -> bool {
        self.rings.is_empty() && !self.full
    }

    pub fn is_full(&self) -> bool {
        self.full
    }
}

impl From<Ring> for Region {
    fn from(ring: Ring) -> Self {
        Self::from_boundaries(vec![ring], false)
    }
}

/// A borrowed ring or Boolean result, accepted by area and set operations.
#[derive(Clone, Copy)]
pub struct Surface<'a> {
    pub(crate) rings: &'a [Ring],
    pub(crate) full: bool,
}

impl<'a> From<&'a Ring> for Surface<'a> {
    fn from(ring: &'a Ring) -> Self {
        Self {
            rings: std::slice::from_ref(ring),
            full: false,
        }
    }
}

impl<'a> From<&'a Region> for Surface<'a> {
    fn from(region: &'a Region) -> Self {
        Self {
            rings: region.rings(),
            full: region.full,
        }
    }
}

// A conservative bound in the space of unit surface normals. For all supported
// flattenings the minimum principal radius exceeds 0.96 * a. By the triangle
// inequality, any normal along the edge is within length / (2 * 0.96 * a)
// of the mean of its endpoint normals. This works across poles and date lines.
#[derive(Clone, Copy)]
pub(crate) struct Edge {
    pub segment: Segment,
    center: [f64; 3],
    radius: f64,
}

pub(crate) fn normal(p: Point) -> [f64; 3] {
    let (sy, cy) = p.latitude.to_radians().sin_cos();
    let (sx, cx) = p.longitude.to_radians().sin_cos();
    [cy * cx, cy * sx, sy]
}

impl Edge {
    pub fn new(s: &Spheroid, segment: Segment) -> Self {
        let a = normal(segment.start);
        let b = normal(segment.end);
        Self {
            segment,
            center: std::array::from_fn(|i| (a[i] + b[i]) * 0.5),
            radius: segment.length / s.equatorial_radius() / 1.92 + 128.0 * f64::EPSILON,
        }
    }

    pub fn may_meet(self, other: Self) -> bool {
        self.near(other.center, self.radius + other.radius)
    }

    fn near(self, p: [f64; 3], radius: f64) -> bool {
        (0..3).all(|i| (self.center[i] - p[i]).abs() <= radius)
    }
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Location {
    Inside,
    Outside,
    Boundary,
}

pub(crate) struct Boundary {
    pub edges: Vec<Edge>,
    pub full: bool,
}

impl Spheroid {
    /// Reject ambiguous edges, backtracking, crossings and non-adjacent touches.
    pub fn validate(&self, ring: &Ring) -> Result<(), Error> {
        self.prepare(ring.into()).map(|_| ())
    }

    pub(crate) fn prepare(&self, surface: Surface<'_>) -> Result<Boundary, Error> {
        let mut edges = Vec::new();
        for ring in surface.rings {
            let base = edges.len();
            for (a, b) in ring.pairs() {
                edges.push(Edge::new(self, self.segment(a, b)?));
            }
            let current = &edges[base..];
            for (i, &edge) in current.iter().enumerate() {
                let ab = edge.segment;
                let bc = current[(i + 1) % current.len()].segment;
                // Adjacent arcs may share their endpoint, never a stretch.
                if (bc.azimuth - ab.final_azimuth).to_radians().cos() < 0.0 {
                    let overlaps = if ab.length < bc.length {
                        self.on_edge(ab.start, bc)?
                    } else {
                        self.on_edge(bc.end, ab)?
                    };
                    if overlaps {
                        return Err(Error::SelfIntersection);
                    }
                }
                for (j, &other) in current.iter().take(i.saturating_sub(1)).enumerate() {
                    if i + 1 == current.len() && j == 0 {
                        continue;
                    }
                    if edge.may_meet(other) && self.intersects(ab, other.segment)? {
                        return Err(Error::SelfIntersection);
                    }
                }
            }
        }
        Ok(Boundary {
            edges,
            full: surface.full,
        })
    }

    /// Total surface area in square metres.
    pub fn surface_area(&self) -> Result<f64, Error> {
        let area = self.0.area();
        if area.is_finite() && area > 0.0 {
            Ok(area)
        } else {
            Err(Error::AreaOverflow)
        }
    }

    /// Signed area of the smaller side in square metres.
    pub fn signed_area(&self, ring: &Ring) -> Result<f64, Error> {
        let boundary = self.prepare(ring.into())?;
        let perimeter: f64 = boundary.edges.iter().map(|e| e.segment.length).sum();
        // For small rings, especially around a pole, subtracting nearly a
        // hemisphere of area can lose most of the significant digits.
        let area = if perimeter < 0.005 * self.equatorial_radius() {
            self.local_area(&boundary.edges)?
        } else {
            let mut polygon = PolygonArea::new(&self.0, Winding::CounterClockwise);
            for p in ring {
                polygon.add_point(p.latitude, p.longitude);
            }
            polygon.compute(true).1
        };
        if !area.is_finite() {
            return Err(Error::AreaOverflow);
        }
        Ok(area)
    }

    // Geodesic polar coordinates about vertex zero have area element
    // m(r,az) dr daz, with m the reduced length. Integrate radially, then
    // around the boundary, with three-point Gauss-Legendre quadrature.
    // The two radial edges contribute zero. Bearings increase clockwise.
    fn local_area(&self, edges: &[Edge]) -> Result<f64, Error> {
        const NODES: [(f64, f64); 3] = [
            (0.1127016653792583, 5.0 / 18.0),
            (0.5, 8.0 / 18.0),
            (0.8872983346207417, 5.0 / 18.0),
        ];
        let origin = edges[0].segment.start;
        let mut area = 0.0;
        for edge in &edges[1..edges.len() - 1] {
            let length = edge.segment.length;
            for (t, weight) in NODES {
                let (p, tangent) = self.position(edge.segment, t * length)?;
                let (r, az, radial, m, _): (f64, f64, f64, f64, f64) = self.solve(origin, p);
                let mut ratio = 0.0;
                for (u, w) in NODES {
                    let (_, _, _, reduced): (f64, f64, f64, f64) =
                        self.0.direct(origin.latitude, origin.longitude, az, u * r);
                    ratio += w * (reduced / m);
                }
                area += weight * length * r * ratio * (radial - tangent).to_radians().sin();
            }
        }
        Ok(area)
    }

    pub fn orientation(&self, ring: &Ring) -> Result<Orientation, Error> {
        let area = self.signed_area(ring)?;
        let half = self.surface_area()? / 2.0;
        if (area.abs() - half).abs() <= 8.0 * f64::EPSILON * half {
            Ok(Orientation::Hemisphere)
        } else if area > 0.0 {
            Ok(Orientation::CounterClockwise)
        } else if area < 0.0 {
            Ok(Orientation::Clockwise)
        } else {
            Err(Error::IndeterminateTopology)
        }
    }

    /// Area of the selected interior in square metres, including complements.
    pub fn area<'a>(&self, surface: impl Into<Surface<'a>>) -> Result<f64, Error> {
        let surface = surface.into();
        let total = self.surface_area()?;
        if surface.full {
            return Ok(total);
        }
        let mut sum = 0.0;
        for ring in surface.rings {
            sum += self.signed_area(ring)?;
        }
        Ok(sum.rem_euclid(total))
    }

    /// Total length of all closed boundaries in metres.
    pub fn perimeter<'a>(&self, surface: impl Into<Surface<'a>>) -> Result<f64, Error> {
        let boundary = self.prepare(surface.into())?;
        let length: f64 = boundary.edges.iter().map(|e| e.segment.length).sum();
        if length.is_finite() {
            Ok(length)
        } else {
            Err(Error::LengthOverflow)
        }
    }

    /// Strict interior membership. Use [Self::covers] to include boundaries.
    pub fn contains<'a>(
        &self,
        surface: impl Into<Surface<'a>>,
        point: Point,
    ) -> Result<bool, Error> {
        let boundary = self.prepare(surface.into())?;
        Ok(self.locate(&boundary, point)? == Location::Inside)
    }

    pub fn covers<'a>(&self, surface: impl Into<Surface<'a>>, point: Point) -> Result<bool, Error> {
        let boundary = self.prepare(surface.into())?;
        Ok(self.locate(&boundary, point)? != Location::Outside)
    }

    pub(crate) fn locate(&self, boundary: &Boundary, point: Point) -> Result<Location, Error> {
        use Location::*;
        if boundary.edges.is_empty() {
            return Ok(if boundary.full { Inside } else { Outside });
        }
        let p = normal(point);
        for &edge in &boundary.edges {
            if edge.near(p, edge.radius) && self.on_edge(point, edge.segment)? {
                return Ok(Boundary);
            }
        }

        // Start inside an edge, so the outgoing ray's turn tells us which
        // side it enters. Each transverse crossing toggles that state. A ray
        // through a vertex or along an edge is retried from another anchor.
        for fraction in [0.5, 0.25, 0.75] {
            'anchor: for (i, edge) in boundary.edges.iter().enumerate() {
                let (origin, tangent) =
                    self.position(edge.segment, edge.segment.length * fraction)?;
                let Ok(ray) = self.segment(origin, point) else {
                    continue;
                };
                let turn = (ray.azimuth - tangent).to_radians().sin();
                if turn.abs() <= 128.0 * f64::EPSILON {
                    continue;
                }
                let mut inside = turn < 0.0;
                let ray = Edge::new(self, ray);
                for (j, &other) in boundary.edges.iter().enumerate() {
                    if i == j || !ray.may_meet(other) {
                        continue;
                    }
                    if self.intersects(ray.segment, other.segment)? {
                        if self.on_edge(other.segment.start, ray.segment)?
                            || self.on_edge(other.segment.end, ray.segment)?
                        {
                            continue 'anchor;
                        }
                        inside = !inside;
                    }
                }
                return Ok(if inside { Inside } else { Outside });
            }
        }
        Err(Error::IndeterminateTopology)
    }
}
