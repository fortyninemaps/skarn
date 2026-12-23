use crate::geodesic::topology::{Near, Side, Turn};
use crate::numeric::{direction, longitude_delta};
use std::cmp::Ordering::{self, Equal, Greater, Less};

use crate::{Error, Point, Spheroid};

/// A unique shortest geodesic. Incidence and order only need its
/// endpoints. The upper length bound (in units of a) is for pruning.
#[derive(Clone, Copy)]
pub(crate) struct Segment {
    pub start: Point,
    pub end: Point,
    pub arc_bound: f64,
}

impl Spheroid {
    pub(crate) fn segment(&self, start: Point, end: Point) -> Result<Segment, Error> {
        if start.same_position(end) {
            return Err(Error::CoincidentEndpoints);
        }
        // Bound the length of linear interpolation in geodetic angles.
        // Both principal radii are < 1.05 a, and 1.05 pi/180 < 0.019.
        // cos(latitude) <= sin(colatitude) <= colatitude in radians
        // on the same hemisphere (use 1 if we cross the equator).
        let (a, b) = (start.latitude, end.latitude);
        let parallel = if a.is_sign_negative() == b.is_sign_negative() {
            ((90. - a.abs().min(b.abs())) * 0.018).min(1.)
        } else {
            1.
        };
        let dx = longitude_delta(start.longitude, end.longitude).high * parallel;
        let dy = b - a;
        let bound = (dx * dx + dy * dy).sqrt() * 0.019 + 16. * f64::EPSILON;
        // Klingenberg's injectivity radius estimate places the cut locus
        // beyond 2.9 a (Abresch and Meyer, 1997, Theorem 1.5).
        // Long candidates still require a checked inverse and tie decision.
        let arc_bound = if bound < 2.9 {
            bound
        } else {
            self.track(start, end)?.arc + 64. * f64::EPSILON
        };
        Ok(Segment {
            start,
            end,
            arc_bound,
        })
    }
}

/// A measured segment with forward tangents for sampling along it.
#[derive(Clone, Copy)]
pub(crate) struct Track {
    pub start: Point,
    pub end: Point,
    pub azimuth: f64,
    pub final_azimuth: f64,
    /// Arc length in units of the equatorial radius.
    pub arc: f64,
}

/// Exact incidence of two finite shortest arcs. Only a proper crossing
/// needs a new coordinate. An interior pole crossing is known exactly.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Contact {
    Disjoint,
    Touch(Point),
    Shared(Point, Point),
    Crossing,
    Pole(Point),
}

/// A shortest non-meridional arc is a graph over an eastward longitude
/// interval strictly shorter than 180 degrees, even at the date line.
#[derive(Clone, Copy)]
struct Graph {
    west: Point,
    east: Point,
}

fn east_of(a: f64, b: f64) -> bool {
    let delta = longitude_delta(b, a);
    delta.high > 0. && !delta.opposite()
}

impl Graph {
    fn equatorial(self) -> bool {
        self.west.latitude == 0. && self.east.latitude == 0.
    }

    fn contains(self, lon: f64) -> bool {
        lon == self.west.longitude
            || lon == self.east.longitude
            || (east_of(lon, self.west.longitude) && east_of(self.east.longitude, lon))
    }

    // Compare the query latitude to the graph on its meridian. From
    // the nearer end the longitude span is <= 90 degrees. As the target
    // moves north, the unique initial tangent rotates monotonically.
    fn compare(self, s: &Spheroid, p: Point) -> Result<Ordering, Error> {
        let (a, b) = (self.west, self.east);
        let lat = p.latitude;
        let cmp = |y| lat.partial_cmp(&y).unwrap();
        if p.longitude == a.longitude {
            return Ok(cmp(a.latitude));
        }
        if p.longitude == b.longitude {
            return Ok(cmp(b.latitude));
        }
        if self.equatorial() {
            return Ok(cmp(0.));
        }
        // Between endpoints on the same side of the equator the
        // geodesic bows towards their pole.
        if lat <= a.latitude.min(b.latitude) && a.latitude.min(b.latitude) >= 0. {
            return Ok(Less);
        }
        if lat >= a.latitude.max(b.latitude) && a.latitude.max(b.latitude) <= 0. {
            return Ok(Greater);
        }
        if lat.abs() == 90. {
            return Ok(cmp(0.));
        }
        let left = longitude_delta(a.longitude, p.longitude);
        let right = longitude_delta(p.longitude, b.longitude);
        if a.latitude == -b.latitude && left == right {
            // Half-turn symmetry about this equatorial point.
            return Ok(cmp(0.));
        }
        if let Some(order) = self
            .compare_short(lat, left.high, right.high)
            .or_else(|| self.compare_sines(s.flattening(), lat, left.high, right.high))
        {
            return Ok(order);
        }
        if left.high <= right.high {
            s.solve(Side(a, b, p))
        } else {
            s.solve(Side(b, a, p)).map(Ordering::reverse)
        }
    }

    // On the auxiliary sphere tan(latitude) interpolates with sine
    // weights. Bound those weights directly from geodetic longitude,
    // without finding either heading. See docs/math.md for the constants.
    fn compare_short(self, lat: f64, left: f64, right: f64) -> Option<Ordering> {
        let span = left + right;
        if span > 20.
            || (lat - self.west.latitude).abs() > 20.
            || (lat - self.east.latitude).abs() > 20.
        {
            return None;
        }
        // Bound sin(lat - y) cos(lat)/cos(y) times the sine of the
        // opposite auxiliary longitude span, in square degrees.
        let term = |y: f64, d: f64| {
            let scaled = (lat - y) * d;
            let ratio = (90. - lat.abs()) / (90. - y.abs());
            let a = scaled * (0.92 * ratio.min(1.));
            let b = scaled * (1.03 * ratio.max(1.));
            (a.min(b), a.max(b))
        };
        let (lo1, hi1) = term(self.west.latitude, right);
        let (lo2, hi2) = term(self.east.latitude, left);
        let bow = 0.005 * left * right * span;
        let upper = if lat > 0. { bow } else { 0. };
        let lower = if lat < 0. { -bow } else { 0. };
        if lo1 + lo2 > upper + 1e-200 {
            Some(Greater)
        } else if hi1 + hi2 < lower - 1e-200 {
            Some(Less)
        } else {
            None
        }
    }

    // Clear the positive cosines in the auxiliary-sphere interpolation
    // formula. Use geodetic spans for the sines and bound their drift.
    fn compare_sines(self, flattening: f64, lat: f64, left: f64, right: f64) -> Option<Ordering> {
        let span = left + right;
        // Keep the auxiliary span below a half-turn. Preserve Side's
        // precision errors when radians or their squares risk underflow
        // in the longitude solve or the nearly equatorial line frame.
        let angles = [left, right, self.west.latitude, self.east.latitude, lat];
        if span > 176. || angles.into_iter().any(|x| x != 0. && x.abs() < 1e-150) {
            return None;
        }
        let (sa, ca) = direction(self.west.latitude);
        let (sb, cb) = direction(self.east.latitude);
        let (sp, cp) = direction(lat);
        let u = sp * ca * cb;
        let v = cp * sa * cb;
        let w = cp * ca * sb;
        let det = u * direction(span).0 - v * direction(right).0 - w * direction(left).0;

        // |sin(l) - sin(L)| <= |l - L| <= |f| L / (1 - |f|) in radians.
        // Include the discarded longitude tails and all arithmetic rounding
        // in the absolute allowance (docs/math.md).
        let f = flattening.abs();
        let drift = f / (1. - f) * (std::f64::consts::PI / 180.);
        let error =
            drift * (u.abs() * span + v.abs() * right + w.abs() * left) + 128. * f64::EPSILON;
        if det > error {
            Some(Greater)
        } else if det < -error {
            Some(Less)
        } else {
            None
        }
    }

    // Two unique shortest arcs from the same vertex cannot meet
    // again unless they coincide. Order their initial headings by
    // comparing latitudes at the far end of their common interval.
    fn heading_order(self, s: &Spheroid, other: Self, east: bool) -> Option<Ordering> {
        let (a, b) = if east {
            (self.east, other.east)
        } else {
            (self.west, other.west)
        };
        let order = if self.contains(b.longitude) {
            self.compare(s, b).ok()?
        } else {
            other.compare(s, a).ok()?.reverse()
        };
        Some(if east { order } else { order.reverse() })
    }

    fn contact(self, s: &Spheroid, other: Self) -> Result<Contact, Error> {
        // An interior arc of a shortest path is uniquely shortest.
        // Two intersections would therefore force coincidence between
        // them and, by continuation, throughout the common interval.
        let (west, left) = if self.contains(other.west.longitude) {
            (other.west, self.compare(s, other.west)?)
        } else if other.contains(self.west.longitude) {
            (self.west, other.compare(s, self.west)?.reverse())
        } else {
            return Ok(Contact::Disjoint);
        };
        let (east, right) = if self.contains(other.east.longitude) {
            (other.east, self.compare(s, other.east)?)
        } else {
            (self.east, other.compare(s, self.east)?.reverse())
        };
        Ok(match (left, right) {
            (Equal, Equal) if !west.same_position(east) => Contact::Shared(west, east),
            (Equal, _) => Contact::Touch(west),
            (_, Equal) => Contact::Touch(east),
            (Less, Greater) | (Greater, Less) => Contact::Crossing,
            _ => Contact::Disjoint,
        })
    }

    fn vertical(self, s: &Spheroid, edge: Segment) -> Result<Contact, Error> {
        for (a, b) in edge.limbs().into_iter().flatten() {
            let lon = if a.latitude.abs() == 90. {
                b.longitude
            } else {
                a.longitude
            };
            if !self.contains(lon) {
                continue;
            }
            for p in [self.west, self.east] {
                if p.longitude == lon && between(p.latitude, a.latitude, b.latitude) {
                    return Ok(Contact::Touch(p));
                }
            }
            let compare = |p: Point| {
                self.compare(
                    s,
                    Point {
                        longitude: lon,
                        ..p
                    },
                )
            };
            return Ok(match (compare(a)?, compare(b)?) {
                (Equal, _) => Contact::Touch(a),
                (_, Equal) => Contact::Touch(b),
                (Less, Greater) | (Greater, Less) => Contact::Crossing,
                _ => Contact::Disjoint,
            });
        }
        Ok(Contact::Disjoint)
    }
}

fn between(x: f64, a: f64, b: f64) -> bool {
    x >= a.min(b) && x <= a.max(b)
}

// Initial directions in clockwise order from north at a nonpolar
// vertex. Clairaut's constant keeps an eastgoing arc eastgoing.
#[derive(Clone, Copy)]
enum Ray {
    North,
    East(Graph),
    South,
    West(Graph),
}

impl Ray {
    fn new(edge: Segment) -> Self {
        debug_assert!(edge.start.latitude.abs() != 90.);
        match edge.graph() {
            Some(g) if g.west == edge.start => Self::East(g),
            Some(g) => Self::West(g),
            None if edge.pole().unwrap_or(edge.end).latitude > edge.start.latitude => Self::North,
            None => Self::South,
        }
    }

    fn compare(self, s: &Spheroid, other: Self) -> Option<Ordering> {
        use Ray::*;
        match (self, other) {
            (East(a), East(b)) => a.heading_order(s, b, true),
            (West(a), West(b)) => a.heading_order(s, b, false),
            (North, North) | (South, South) => Some(Equal),
            (North, _) | (_, West(_)) | (East(_), South) => Some(Less),
            _ => Some(Greater),
        }
    }
}

impl Segment {
    fn graph(self) -> Option<Graph> {
        let (a, b) = (self.start, self.end);
        let d = longitude_delta(a.longitude, b.longitude);
        if a.latitude.abs() == 90. || b.latitude.abs() == 90. || d.high == 0. || d.opposite() {
            None
        } else if d.high > 0. {
            Some(Graph { west: a, east: b })
        } else {
            Some(Graph { west: b, east: a })
        }
    }

    fn pole(self) -> Option<Point> {
        let (a, b) = (self.start, self.end);
        (a.latitude.abs() != 90.
            && b.latitude.abs() != 90.
            && longitude_delta(a.longitude, b.longitude).opposite())
        .then_some(Point {
            longitude: 0.,
            latitude: if a.latitude > -b.latitude { 90. } else { -90. },
        })
    }

    fn limbs(self) -> [Option<(Point, Point)>; 2] {
        match self.pole() {
            Some(p) => [Some((self.start, p)), Some((p, self.end))],
            None => [Some((self.start, self.end)), None],
        }
    }

    fn on_meridian(self, p: Point) -> bool {
        self.limbs().into_iter().flatten().any(|(a, b)| {
            between(p.latitude, a.latitude, b.latitude)
                && (p.latitude.abs() == 90.
                    || [a, b]
                        .iter()
                        .any(|q| q.latitude.abs() != 90. && q.longitude == p.longitude))
        })
    }

    fn meridian_contact(self, b: Self) -> Contact {
        let mut first = None;
        for (p, e) in [
            (self.start, b),
            (self.end, b),
            (b.start, self),
            (b.end, self),
        ] {
            if e.on_meridian(p) {
                if let Some(q) = first {
                    if !p.same_position(q) {
                        return Contact::Shared(q, p);
                    }
                }
                first = Some(p);
            }
        }
        if let Some(p) = first {
            return Contact::Touch(p);
        }
        if let (Some(u), Some(v)) = (self.pole(), b.pole()) {
            if u == v {
                return Contact::Pole(u);
            }
        }
        Contact::Disjoint
    }

    // Compare the two eastgoing arcs at the westernmost vertex of a
    // ring. A meridian there is an extreme heading in the same order.
    pub(crate) fn west_corner(self, s: &Spheroid, incoming: Self) -> Option<Ordering> {
        let back = Self {
            start: incoming.end,
            end: incoming.start,
            ..incoming
        };
        Ray::new(self).compare(s, Ray::new(back))
    }

    // Count intersections with the southward meridian at p. Include
    // western endpoints only. This is the limit from the east even
    // at a shared vertex or along a meridional edge.
    pub(crate) fn crosses_south(self, s: &Spheroid, p: Point, above: Option<bool>) -> Option<bool> {
        let Some(g) = self.graph() else {
            return Some(false);
        };
        if p.longitude == g.east.longitude || !g.contains(p.longitude) {
            return Some(false);
        }
        above.or_else(|| match g.compare(s, p).ok()? {
            Greater => Some(true),
            Less => Some(false),
            Equal => None,
        })
    }

    /// Sort incidences along the parent by a strictly monotone coordinate.
    /// This retains differences too small to survive in a rounded length.
    pub(crate) fn order(self, a: Point, b: Point) -> Ordering {
        if a.same_position(b) {
            return Equal;
        }
        if self.graph().is_some() {
            let forward = east_of(self.end.longitude, self.start.longitude);
            if a.longitude == b.longitude {
                return Equal;
            }
            return if forward == east_of(b.longitude, a.longitude) {
                Less
            } else {
                Greater
            };
        }
        let first = |p: Point| {
            self.pole().is_none() || p.longitude == self.start.longitude || p.latitude.abs() == 90.
        };
        let ascending = |p: Point| {
            if first(p) {
                self.pole().unwrap_or(self.end).latitude > self.start.latitude
            } else {
                self.pole().unwrap().latitude < self.end.latitude
            }
        };
        first(b).cmp(&first(a)).then_with(|| {
            if ascending(a) {
                a.latitude.partial_cmp(&b.latitude).unwrap()
            } else {
                b.latitude.partial_cmp(&a.latitude).unwrap()
            }
        })
    }

    pub(crate) fn contact(self, s: &Spheroid, other: Self) -> Result<Contact, Error> {
        match (self.graph(), other.graph()) {
            (Some(a), Some(b)) => a.contact(s, b),
            (Some(a), None) => a.vertical(s, other),
            (None, Some(b)) => b.vertical(s, self),
            (None, None) => Ok(self.meridian_contact(other)),
        }
    }

    /// A half-turn about the equatorial midpoint exchanges the two
    /// endpoints. Verify equality of the exact differences before
    /// assigning any coordinate, including across the date line.
    pub(crate) fn equatorial_crossing(self, other: Self) -> Option<Point> {
        let g = self.graph()?;
        let (a, b) = (g.west, g.east);
        if a.latitude == 0. || a.latitude != -b.latitude {
            return None;
        }
        let lon =
            (a.longitude + b.longitude) * 0.5 + if a.longitude > b.longitude { 180. } else { 0. };
        let p = Point::new(lon, 0.).ok()?;
        let symmetric = |g: Graph| {
            g.contains(p.longitude)
                && g.west.latitude == -g.east.latitude
                && (g.west.latitude == 0.
                    || longitude_delta(g.west.longitude, p.longitude)
                        == longitude_delta(p.longitude, g.east.longitude))
        };
        let on_other = match other.graph() {
            Some(graph) => symmetric(graph),
            None => other.on_meridian(p),
        };
        (symmetric(g) && on_other).then_some(p)
    }

    /// Longitude fixed by a meridian at a transverse crossing. When
    /// crossing a pole only one limb can lie in the other arc's span.
    pub(crate) fn fixed_longitude(self, other: Self) -> Option<f64> {
        let graph = other.graph()?;
        if self.graph().is_some() {
            return None;
        }
        [self.start, self.end]
            .into_iter()
            .find(|p| p.latitude.abs() != 90. && graph.contains(p.longitude))
            .map(|p| p.longitude)
    }
}

impl Spheroid {
    /// Does the point lie within 64 binary64 epsilons times the radius
    /// of this unique, nonzero shortest arc, including the endpoints?
    pub fn point_on_segment(&self, point: Point, start: Point, end: Point) -> Result<bool, Error> {
        self.on_edge(point, self.segment(start, end)?)
    }

    pub(crate) fn on_edge(&self, point: Point, edge: Segment) -> Result<bool, Error> {
        if point.same_position(edge.start) || point.same_position(edge.end) {
            return Ok(true);
        }
        // A point on a meridian limb or on an equatorial arc is
        // incident exactly. A miss still needs the proximity check.
        match edge.graph() {
            None if edge.on_meridian(point) => Ok(true),
            Some(g) if g.equatorial() && point.latitude == 0. && g.contains(point.longitude) => {
                Ok(true)
            }
            _ => self.solve(Near(edge, point)),
        }
    }

    /// Tests for a crossing, overlap or gap within the contact tolerance
    /// used by [Self::point_on_segment].
    pub fn segments_intersect(
        &self,
        a: Point,
        b: Point,
        c: Point,
        d: Point,
    ) -> Result<bool, Error> {
        let x = self.segment(a, b)?;
        let y = self.segment(c, d)?;
        let exact = x.contact(self, y);
        if matches!(
            exact,
            Ok(Contact::Disjoint) | Err(Error::InsufficientPrecision { .. })
        ) {
            // A positive minimum between two geodesics on a positively
            // curved surface must involve an endpoint. Apply the second
            // variation as in Petersen and Wilhelm (2003), Theorem 2.
            let mut unresolved = None;
            for (p, e) in [(a, y), (b, y), (c, x), (d, x)] {
                match self.on_edge(p, e) {
                    Ok(true) => return Ok(true),
                    Ok(false) => (),
                    Err(err) => unresolved = Some(err),
                }
            }
            if let Some(error) = unresolved {
                return Err(error);
            }
        }
        Ok(exact? != Contact::Disjoint)
    }

    /// Is the ray to a encountered before b, clockwise from the reference?
    /// Compare unrounded tangent components in the same frame. A sign
    /// is often resolved before any individual angle rounds accurately.
    pub(crate) fn clockwise_first(
        &self,
        p: Point,
        reference: Point,
        a: Point,
        b: Point,
    ) -> Result<bool, Error> {
        if p.latitude.abs() != 90. {
            // A long segment can require more precision to construct
            // than the original tangent test needs to decide a turn.
            let ray = |q| self.segment(p, q).map(Ray::new);
            if let [Ok(r), Ok(u), Ok(v)] = [reference, a, b].map(ray) {
                // A cyclically increasing triple has exactly one descent.
                // Leave ties and inconclusive orders to the tangent test.
                let order = [r.compare(self, u), u.compare(self, v), v.compare(self, r)];
                if order.iter().all(|x| matches!(x, Some(Less | Greater))) {
                    return Ok(order.into_iter().filter(|x| *x == Some(Greater)).count() == 1);
                }
            }
        }
        self.solve(Turn(p, reference, a, b))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_graph_orders_agree_with_interval_tangents() {
        let p = |x, y| Point::new(x, y).unwrap();
        let linear = crate::LinearUnits::new(0.001).unwrap();
        for f in [-0.02, 0., 1. / 298.257223563, 0.02] {
            let s = Spheroid::new(1., f, linear, crate::AreaError::default()).unwrap();
            for (y, z, q) in [
                (-11., 4., -1.),
                (78., 89.9, 71.),
                (-89.9, -78., -71.),
                (2., 6., 12.),
                (1e-12, -1e-12, 0.12),
            ] {
                let (a, b) = (p(177., y), p(-175., z));
                let graph = s.segment(a, b).unwrap().graph().unwrap();
                let query = p(180., q);
                let order = graph.compare_short(q, 3., 5.).unwrap();
                assert_eq!(s.solve(Side(a, b, query)), Ok(order));
                let c = p(177., 90.);
                for (r, u, v) in [(c, b, query), (query, b, c), (b, c, query)] {
                    assert_eq!(s.clockwise_first(a, r, u, v), s.solve(Turn(a, r, u, v)));
                }
            }
        }
        let graph = Graph {
            west: p(-1., -1.),
            east: p(1., 1.),
        };
        assert_eq!(graph.compare_short(0., 1., 1.), None);
        assert_eq!(graph.compare_short(1e-240, 1e-240, 1e-240), None);
    }

    #[test]
    fn sine_orders_agree_with_tangents_on_both_sides_of_the_date_line() {
        let p = |x, y| Point::new(x, y).unwrap();
        let linear = crate::LinearUnits::new(0.001).unwrap();
        for f in [-0.02, 0., 1. / 298.257223563, 0.02] {
            let s = Spheroid::new(1., f, linear, crate::AreaError::default()).unwrap();
            for (a, b, q) in [
                (p(150., -25.), p(-135., 40.), p(170., 35.)),
                (p(150., -25.), p(-135., 40.), p(-140., -10.)),
                (p(100., 30.), p(-84., 40.), p(180., 32.)),
            ] {
                let graph = s.segment(a, b).unwrap().graph().unwrap();
                let left = longitude_delta(a.longitude, q.longitude).high;
                let right = longitude_delta(q.longitude, b.longitude).high;
                let order = graph.compare_sines(f, q.latitude, left, right).unwrap();
                let tangent = if left <= right {
                    s.solve(Side(a, b, q))
                } else {
                    s.solve(Side(b, a, q)).map(Ordering::reverse)
                };
                assert_eq!(tangent, Ok(order));
            }
        }
        let span = f64::from_bits(176_f64.to_bits() + 1);
        let graph = Graph {
            west: p(100., 30.),
            east: p(span - 260., 40.),
        };
        assert_eq!(graph.compare_sines(0.02, 32., 80., span - 80.), None);
    }

    #[test]
    fn sine_comparison_defers_to_tangents_when_flattening_can_reverse_the_order() {
        let s = Spheroid::wgs84();
        let graph = Graph {
            west: Point::new(-60., 60.).unwrap(),
            east: Point::new(60., 60.).unwrap(),
        };
        let p = Point::new(0., 73.905).unwrap();
        assert_eq!(graph.compare_sines(0., p.latitude, 60., 60.), Some(Greater));
        assert_eq!(
            graph.compare_sines(s.flattening(), p.latitude, 60., 60.),
            None
        );
        assert_eq!(graph.compare(&s, p), Ok(Less));
    }

    #[test]
    fn stations_preserve_the_forward_tangent_in_both_directions() {
        let linear = crate::LinearUnits::new(0.001).unwrap();
        for f in [-0.02, 0., 0.02] {
            let s = Spheroid::new(6_378_137., f, linear, crate::AreaError::default()).unwrap();
            let a = Point::new(174.81, -41.32).unwrap();
            let b = Point::new(-5.50, 40.96).unwrap();
            let forward = s.track(a, b).unwrap();
            let reverse = s.track(b, a).unwrap();
            for fraction in [0.25, 0.5, 0.75] {
                let (p, az) = s.position(forward, forward.arc * fraction).unwrap();
                let (q, back) = s.position(reverse, reverse.arc * (1. - fraction)).unwrap();
                assert!(s.distance(p, q).unwrap() < 3e-8);
                assert!((longitude_delta(az, back).high.abs() - 180.).abs() < 1e-11);
                let rest = s.track(p, b).unwrap();
                assert!(longitude_delta(az, rest.azimuth).high.abs() < 1e-11);
            }
        }
    }
}
