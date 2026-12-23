use crate::area::{Area, RingOrientation, SurfaceArea};
use crate::numeric::{Angle, direction};
use crate::segment::{Contact, Segment};
use crate::{Error, Measurements, Point, Spheroid};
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
            if !seen.insert(p.position_key()) {
                return Err(Error::RepeatedVertex);
            }
        }
        Ok(Self(points.into_boxed_slice()))
    }

    /// Reverse the boundary, selecting the complementary region.
    pub fn reversed(&self) -> Self {
        Self(self.iter().rev().copied().collect())
    }

    pub(crate) fn pairs(&self) -> impl Iterator<Item = (Point, Point)> + '_ {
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

/// A boundaryless surface selects either no points or the entire spheroid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Coverage<T> {
    Empty,
    Full,
    Bounded(T),
}

impl<T> Coverage<T> {
    pub(crate) fn is_full(&self) -> bool {
        matches!(self, Self::Full)
    }
}

// Keep the length check in one place for boxed rings, borrowed rings and
// prepared edges. Only immutable slices can be obtained after construction.
mod non_empty {
    use std::ops::Deref;

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub(crate) struct NonEmpty<C>(C);

    impl<T, C: Deref<Target = [T]>> NonEmpty<C> {
        pub(super) fn new(items: C) -> Option<Self> {
            (!items.is_empty()).then_some(Self(items))
        }

        pub(super) fn as_slice(&self) -> &[T] {
            &self.0
        }

        pub(super) fn as_borrowed(&self) -> NonEmpty<&[T]> {
            NonEmpty(self.as_slice())
        }
    }

    impl<'a, T> NonEmpty<&'a [T]> {
        pub(super) fn singleton(item: &'a T) -> Self {
            Self(std::slice::from_ref(item))
        }
    }
}

use non_empty::NonEmpty;

impl<T, C: Deref<Target = [T]>> Coverage<NonEmpty<C>> {
    pub(crate) fn as_slice(&self) -> &[T] {
        match self {
            Self::Empty | Self::Full => &[],
            Self::Bounded(items) => items.as_slice(),
        }
    }
}

type NonEmptyRings = NonEmpty<Box<[Ring]>>;
type NonEmptyRingSlice<'a> = NonEmpty<&'a [Ring]>;

/// A set of directed boundaries, possibly including holes or disjoint parts.
/// With no boundaries the region can be empty or cover the whole spheroid.
#[derive(Clone, Debug, PartialEq)]
pub struct Region(Coverage<NonEmptyRings>);

impl Region {
    pub(crate) fn from_boundaries(rings: Vec<Ring>, inside: bool) -> Self {
        Self(match NonEmptyRings::new(rings.into_boxed_slice()) {
            Some(rings) => Coverage::Bounded(rings),
            None if inside => Coverage::Full,
            None => Coverage::Empty,
        })
    }

    pub fn rings(&self) -> &[Ring] {
        self.0.as_slice()
    }

    pub fn is_empty(&self) -> bool {
        matches!(self.0, Coverage::Empty)
    }

    pub fn is_full(&self) -> bool {
        self.0.is_full()
    }
}

impl From<Ring> for Region {
    fn from(ring: Ring) -> Self {
        Self::from_boundaries(vec![ring], false)
    }
}

/// A borrowed ring or Boolean result, accepted by area and set operations.
#[derive(Clone, Copy)]
pub struct Surface<'a>(Coverage<NonEmptyRingSlice<'a>>);

impl<'a> From<&'a Ring> for Surface<'a> {
    fn from(ring: &'a Ring) -> Self {
        Self(Coverage::Bounded(NonEmptyRingSlice::singleton(ring)))
    }
}

impl<'a> From<&'a Region> for Surface<'a> {
    fn from(region: &'a Region) -> Self {
        Self(match &region.0 {
            Coverage::Empty => Coverage::Empty,
            Coverage::Full => Coverage::Full,
            Coverage::Bounded(rings) => Coverage::Bounded(rings.as_borrowed()),
        })
    }
}

// A conservative bound in the space of unit surface normals. For all supported
// flattenings the minimum principal radius exceeds 0.96 * a. By the triangle
// inequality, any normal along the edge is within length / (2 * 0.96 * a)
// of the mean of its endpoint normals. This works across poles and date lines.
#[derive(Clone, Copy)]
pub(crate) struct Edge {
    pub segment: Segment,
    bounds: Bounds,
}

#[derive(Clone, Copy)]
struct Bounds {
    center: [f64; 3],
    radius: [f64; 3],
}

// Each direction component costs at most 7 unit roundoffs. The rounded
// products cost less than 16 in total (8 epsilons), covered by the box.
fn normal(p: Point) -> [f64; 3] {
    let (sin_lat, cos_lat) = direction(p.latitude);
    let (sin_lon, cos_lon) = direction(p.longitude);
    [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat]
}

// A change in pruning can expose a precision failure in an otherwise
// unnecessary inverse solve. Retain the interval midpoints at box faces.
fn interval_normal(p: Point) -> Option<[f64; 3]> {
    let a = Angle::<f64>::degrees(p.latitude).ok()?;
    let b = Angle::<f64>::degrees(p.longitude).ok()?;
    let coords = [a.cos.mul(&b.cos), a.cos.mul(&b.sin), a.sin];
    let estimate = coords.each_ref().map(|v| v.midpoint());
    coords
        .iter()
        .zip(estimate)
        .all(|(v, x)| v.accepts(x, 16. * f64::EPSILON, 0.))
        .then_some(estimate)
}

impl Bounds {
    // Maximum change in the gap when both boxes use interval midpoints.
    const MARGIN: f64 = 128. * f64::EPSILON;

    fn point(center: [f64; 3]) -> Self {
        Self {
            center,
            radius: [0.; 3],
        }
    }

    fn edge(length: f64, a: [f64; 3], b: [f64; 3]) -> Self {
        // For unit speed, in units of a, |normal''| < 8 (docs/math.md).
        // Linear interpolation therefore misses each component by
        // at most L². Use whichever of the two proven bounds is tighter.
        // Include normal uncertainty, rounding and public proximity.
        Self {
            center: std::array::from_fn(|i| (a[i] + b[i]) * 0.5),
            radius: std::array::from_fn(|i| {
                let chord = (a[i] - b[i]).abs() * 0.5 + length * length;
                chord.min(length / 1.92) + 192. * f64::EPSILON
            }),
        }
    }

    fn gap(&self, other: &Self, i: usize) -> f64 {
        (self.center[i] - other.center[i]).abs() - (self.radius[i] + other.radius[i])
    }

    #[inline]
    fn overlaps(&self, other: &Self, refine: impl FnOnce() -> Option<(Self, Self)>) -> bool {
        let mut borderline = false;
        for i in 0..3 {
            let gap = self.gap(other, i);
            if gap > Self::MARGIN {
                return false;
            }
            borderline |= gap >= -Self::MARGIN;
        }
        !borderline || refine().is_none_or(|(a, b)| (0..3).all(|i| a.gap(&b, i) <= 0.))
    }
}

impl Edge {
    pub fn new(segment: Segment) -> Self {
        Self::bounded(segment, normal(segment.start), normal(segment.end))
    }

    fn bounded(segment: Segment, a: [f64; 3], b: [f64; 3]) -> Self {
        Self {
            segment,
            bounds: Bounds::edge(segment.arc_bound, a, b),
        }
    }

    #[cold]
    fn interval_bounds(&self) -> Option<Bounds> {
        let s = self.segment;
        Some(Bounds::edge(
            s.arc_bound,
            interval_normal(s.start)?,
            interval_normal(s.end)?,
        ))
    }

    #[inline]
    pub fn may_meet(&self, other: &Self) -> bool {
        self.bounds.overlaps(&other.bounds, || {
            Some((self.interval_bounds()?, other.interval_bounds()?))
        })
    }

    fn near(&self, point: Point, bounds: &Bounds) -> bool {
        self.bounds.overlaps(bounds, || {
            Some((
                self.interval_bounds()?,
                Bounds::point(interval_normal(point)?),
            ))
        })
    }

    fn point_above(&self, lo: f64, hi: f64) -> Option<bool> {
        let limits = |b: &Bounds| {
            (
                b.center[2] - b.radius[2] - 4. * f64::EPSILON,
                b.center[2] + b.radius[2] + 4. * f64::EPSILON,
            )
        };
        let (mut bottom, mut top) = limits(&self.bounds);
        if (lo - top).abs() <= Bounds::MARGIN || (hi - bottom).abs() <= Bounds::MARGIN {
            (bottom, top) = limits(&self.interval_bounds()?);
        }
        if lo > top {
            Some(true)
        } else if hi < bottom {
            Some(false)
        } else {
            None
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Location {
    Inside,
    Outside,
    Boundary,
}

pub(crate) struct Prepared {
    edges: Vec<Edge>,
    ranges: Vec<std::ops::Range<usize>>,
    // Just to the right of any directed boundary this many of the
    // individual ring interiors contain the point. To the left, one more.
    background: usize,
}

pub(crate) type Boundary = Coverage<Prepared>;

impl Boundary {
    pub(crate) fn as_slice(&self) -> &[Edge] {
        match self {
            Self::Bounded(b) => &b.edges,
            _ => &[],
        }
    }
}

impl Spheroid {
    /// Reject ambiguous edges, backtracking, crossings and non-adjacent touches.
    pub fn validate(&self, ring: &Ring) -> Result<(), Error> {
        self.prepare(ring.into()).map(|_| ())
    }

    pub(crate) fn prepare(&self, surface: Surface<'_>) -> Result<Boundary, Error> {
        let rings = match surface.0 {
            Coverage::Empty => return Ok(Boundary::Empty),
            Coverage::Full => return Ok(Boundary::Full),
            Coverage::Bounded(rings) => rings,
        };
        let mut edges = Vec::new();
        let mut ranges = Vec::new();
        for ring in rings.as_slice() {
            let base = edges.len();
            let first = normal(ring[0]);
            let mut previous = first;
            for (a, b) in ring.pairs() {
                let next = if b == ring[0] { first } else { normal(b) };
                edges.push(Edge::bounded(self.segment(a, b)?, previous, next));
                previous = next;
            }
            let current = &edges[base..];
            for (i, edge) in current.iter().enumerate() {
                for (j, other) in current[..i].iter().enumerate() {
                    let adjacent = j + 1 == i || (j == 0 && i + 1 == current.len());
                    if !adjacent && !edge.may_meet(other) {
                        continue;
                    }
                    match edge.segment.contact(self, other.segment)? {
                        Contact::Touch(_) if adjacent => (),
                        Contact::Disjoint if !adjacent => (),
                        _ => return Err(Error::SelfIntersection),
                    }
                }
            }
            ranges.push(base..edges.len());
        }
        let mut depth = vec![0; ranges.len()];
        for (i, r) in ranges.iter().enumerate() {
            for (j, t) in ranges[..i].iter().enumerate() {
                let (a_in_b, b_in_a) = self.relationship(&edges[r.clone()], &edges[t.clone()])?;
                depth[i] += usize::from(a_in_b);
                depth[j] += usize::from(b_in_a);
            }
        }
        let background = depth[0];
        if depth.iter().any(|&d| d != background) {
            return Err(Error::InvalidRegion);
        }
        Ok(Boundary::Bounded(Prepared {
            edges,
            ranges,
            background,
        }))
    }

    // At a point contact both incoming and outgoing rays must stay on
    // the same side of the other boundary. Check the sectors even at
    // contacts where the stored vertex belongs to only one of the rings.
    fn relationship(&self, a: &[Edge], b: &[Edge]) -> Result<(bool, bool), Error> {
        let mut contact = None;
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                if !x.may_meet(y) {
                    continue;
                }
                let p = match x.segment.contact(self, y.segment)? {
                    Contact::Disjoint => continue,
                    Contact::Touch(p) => p,
                    _ => return Err(Error::InvalidRegion),
                };
                // Each vertex belongs to the edge leaving it.
                if p.same_position(x.segment.end) || p.same_position(y.segment.end) {
                    continue;
                }
                let rays = |edges: &[Edge], k: usize| {
                    let e = edges[k].segment;
                    let prev = if e.start.same_position(p) {
                        edges[(k + edges.len() - 1) % edges.len()].segment.start
                    } else {
                        e.start
                    };
                    [prev, e.end]
                };
                let inside = |[prev, next]: [Point; 2], [u, v]: [Point; 2]| {
                    let side = self.clockwise_first(p, prev, u, next)?;
                    if side != self.clockwise_first(p, prev, v, next)? {
                        return Err(Error::InvalidRegion);
                    }
                    Ok(side)
                };
                let (u, v) = (rays(a, i), rays(b, j));
                let state = (inside(v, u)?, inside(u, v)?);
                if contact.replace(state).is_some_and(|old| old != state) {
                    return Err(Error::InvalidRegion);
                }
            }
        }
        if let Some(rel) = contact {
            return Ok(rel);
        }
        Ok((
            self.in_ring(b, a[0].segment.start)?,
            self.in_ring(a, b[0].segment.start)?,
        ))
    }

    /// Total surface area in the square of the radius unit, subject to
    /// [`Self::default_area_error`].
    pub fn surface_area(&self) -> Result<f64, Error> {
        *self
            .0
            .surface_area
            .get_or_init(|| self.solve(SurfaceArea(self.default_area_error())))
    }

    /// Signed area of the smaller side in the square of the radius unit.
    pub fn signed_area(&self, ring: &Ring) -> Result<f64, Error> {
        self.measurements().signed_area(ring)
    }

    /// Winding relative to the smaller side. Within eight binary64
    /// epsilons of half the surface, return [Orientation::Hemisphere].
    pub fn orientation(&self, ring: &Ring) -> Result<Orientation, Error> {
        let b = self.prepare(ring.into())?;
        if let Some(ccw) = self.strip_ccw(b.as_slice()) {
            return Ok(if ccw {
                Orientation::CounterClockwise
            } else {
                Orientation::Clockwise
            });
        }
        self.solve(RingOrientation(ring))
    }

    /// Area of the selected interior, including complements, in the square
    /// of the radius unit.
    pub fn area<'a>(&self, surface: impl Into<Surface<'a>>) -> Result<f64, Error> {
        self.measurements().area(surface)
    }

    /// Total length of all closed boundaries in the unit of the equatorial radius.
    /// The default linear limit applies to the sum including all holes.
    pub fn perimeter<'a>(&self, surface: impl Into<Surface<'a>>) -> Result<f64, Error> {
        self.measurements().perimeter(surface)
    }
}

impl Measurements<'_> {
    /// Signed area of the smaller side. An unresolved sign gives a precision error.
    pub fn signed_area(&self, ring: &Ring) -> Result<f64, Error> {
        self.spheroid.validate(ring)?;
        self.spheroid.solve(Area::Signed(ring, self.area_error))
    }

    /// Selected area with a single error limit across all boundaries.
    pub fn area<'a>(&self, surface: impl Into<Surface<'a>>) -> Result<f64, Error> {
        let surface = surface.into();
        let s = self.spheroid;
        let rings = match surface.0 {
            Coverage::Empty => return Ok(0.0),
            // Both cached results and cached failures apply only to the default.
            Coverage::Full if self.area_error == s.default_area_error() => return s.surface_area(),
            Coverage::Full => return s.solve(SurfaceArea(self.area_error)),
            Coverage::Bounded(rings) => rings,
        };
        s.prepare(surface)?;
        s.solve(Area::Selected(rings.as_slice(), self.area_error))
    }

    /// Total boundary length with a single linear goal, including all holes.
    pub fn perimeter<'a>(&self, surface: impl Into<Surface<'a>>) -> Result<f64, Error> {
        let boundary = self.spheroid.prepare(surface.into())?;
        self.spheroid.sum_edges(
            boundary
                .as_slice()
                .iter()
                .map(|edge| (edge.segment.start, edge.segment.end)),
            self.linear_error,
        )
    }
}

impl Spheroid {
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

    fn locate(&self, boundary: &Boundary, p: Point) -> Result<Location, Error> {
        let bounds = Bounds::point(normal(p));
        for edge in boundary.as_slice() {
            if edge.near(p, &bounds) && self.on_edge(p, edge.segment)? {
                return Ok(Location::Boundary);
            }
        }
        Ok(if self.off_boundary(boundary, p)? {
            Location::Inside
        } else {
            Location::Outside
        })
    }

    // For graph vertices proved to be off the other input by the contact
    // pass. Public proximity must never collapse a narrow component.
    pub(crate) fn off_boundary(&self, boundary: &Boundary, p: Point) -> Result<bool, Error> {
        let b = match boundary {
            Boundary::Empty => return Ok(false),
            Boundary::Full => return Ok(true),
            Boundary::Bounded(b) => b,
        };
        let mut count = 0;
        for range in &b.ranges {
            count += usize::from(self.in_ring(&b.edges[range.clone()], p)?);
        }
        if count == b.background {
            Ok(false)
        } else if count == b.background + 1 {
            Ok(true)
        } else {
            Err(Error::InvalidRegion)
        }
    }

    // On a validated simple ring the smaller side is contained in
    // the longitude strip, provided it spans less than a half-turn.
    // Nonmeridional edges are graphs over their endpoint longitudes.
    // The generous width margin also excludes the hemisphere band.
    fn strip_ccw(&self, edges: &[Edge]) -> Option<bool> {
        use crate::numeric::longitude_delta;
        use std::cmp::Ordering;
        let origin = edges.first()?.segment.start.longitude;
        let (mut left, mut right, mut west) = (longitude_delta(origin, origin), 0.0_f64, 0);
        for (i, e) in edges.iter().enumerate() {
            let p = e.segment.start;
            if p.latitude.abs() == 90. {
                return None;
            }
            let d = longitude_delta(origin, p.longitude);
            if d.high < left.high || (d.high == left.high && d.low < left.low) {
                west = i;
                left = d;
            }
            right = right.max(d.high);
        }
        if right - left.high >= 179.999 {
            return None;
        }
        let out = edges[west].segment;
        let back = edges[(west + edges.len() - 1) % edges.len()].segment;
        match out.west_corner(self, back)? {
            Ordering::Greater => Some(true),
            Ordering::Less => Some(false),
            Ordering::Equal => None,
        }
    }

    // Start at the south pole on the component outside the strip.
    // Callers establish that p is not on the ring.
    fn strip_contains(&self, edges: &[Edge], p: Point) -> Option<bool> {
        let south_inside = !self.strip_ccw(edges)?;
        if p.latitude.abs() == 90. {
            return Some(south_inside);
        }
        let z = Angle::<f64>::degrees(p.latitude).ok()?.sin;
        let (lo, hi) = z.scaled_endpoints(0);
        edges.iter().try_fold(south_inside, |inside, e| {
            Some(inside ^ e.segment.crosses_south(self, p, e.point_above(lo, hi))?)
        })
    }

    // Use an exact stored vertex as anchor. The clockwise sector from
    // its incoming back-azimuth to its outgoing tangent lies inside.
    fn in_ring(&self, edges: &[Edge], p: Point) -> Result<bool, Error> {
        if let Some(inside) = self.strip_contains(edges, p) {
            return Ok(inside);
        }
        let shoot = |target: Point| -> Result<Option<bool>, Error> {
            'anchor: for (i, e) in edges.iter().enumerate() {
                let origin = e.segment.start;
                let prev = edges[(i + edges.len() - 1) % edges.len()].segment.start;
                let ray = match self.segment(origin, target) {
                    Ok(ray) => Edge::new(ray),
                    Err(
                        Error::AmbiguousSegment
                        | Error::CoincidentEndpoints
                        | Error::InsufficientPrecision { .. },
                    ) => continue,
                    Err(e) => return Err(e),
                };
                let mut parity = false;
                for other in edges {
                    let s = other.segment;
                    if s.start.same_position(origin)
                        || s.end.same_position(origin)
                        || !ray.may_meet(other)
                    {
                        continue;
                    }
                    match ray.segment.contact(self, s) {
                        Ok(Contact::Disjoint) => (),
                        Ok(Contact::Crossing | Contact::Pole(_)) => parity = !parity,
                        Ok(_) | Err(Error::InsufficientPrecision { .. }) => continue 'anchor,
                        Err(e) => return Err(e),
                    }
                }
                match self.clockwise_first(origin, prev, target, e.segment.end) {
                    Ok(entered) => return Ok(Some(entered ^ parity)),
                    Err(Error::InsufficientPrecision { .. }) => continue,
                    Err(e) => return Err(e),
                }
            }
            Ok(None)
        };
        if let Some(answer) = shoot(p)? {
            return Ok(answer);
        }
        // For example, an antipode of a triangle vertex can make every
        // single-leg ray ambiguous. Retry with a checked, off-edge bend.
        'waypoint: for (lon, lat) in [(17., 23.), (-127., -37.), (71., -53.), (-63., 68.)] {
            let q = Point {
                longitude: lon,
                latitude: lat,
            };
            let Ok(ray) = self.segment(q, p) else {
                continue;
            };
            let mut parity = false;
            for other in edges {
                match ray.contact(self, other.segment) {
                    Ok(Contact::Disjoint) => (),
                    Ok(Contact::Crossing | Contact::Pole(_)) => parity = !parity,
                    _ => continue 'waypoint,
                }
            }
            if let Some(answer) = shoot(q)? {
                return Ok(answer ^ parity);
            }
        }
        Err(Error::InsufficientPrecision {
            operation: "ring membership",
            decision: "transverse ray",
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numeric::{Angle, Fixed};

    #[test]
    fn normal_components_stay_within_eight_epsilons_at_quadrant_boundaries() {
        let reference = Angle::<Fixed<128>>::degrees;
        let below = |x: f64| f64::from_bits(x.to_bits() - 1);
        for lat in [-90., -45., 0., below(45.), 45., below(90.), 90.] {
            for lon in [-180., -135., -90., 45., below(135.), below(180.)] {
                let n = normal(Point::new(lon, lat).unwrap());
                let (a, b) = (reference(lat).unwrap(), reference(lon).unwrap());
                let exact = [a.cos.mul(&b.cos), a.cos.mul(&b.sin), a.sin];
                for (bound, value) in exact.iter().zip(n) {
                    assert!(bound.accepts(value, 8. * f64::EPSILON, 0.));
                }
            }
        }
    }
}
