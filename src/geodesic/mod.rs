//! Native geodesics. Keep the metric, its precision-specific coefficients
//! and the identity of a shortest path separate from stored coordinates.
mod area;
mod inverse;
mod length;
mod line;
mod local;
mod series;
pub(crate) mod topology;

use crate::numeric::{
    self, Attempt, Budget, Degrees, Double, Endpoint, Failure, Fixed, Interval as I, Scale,
    atan2_degrees, rounded_angle,
};
use crate::segment::Track;
use crate::{Error, Point, Spheroid};
pub(crate) use area::Anchor;
use inverse::Shortest;
pub(crate) use local::area::ShortArea;
pub(crate) use series::Model;
use std::sync::OnceLock;

pub(super) struct Models {
    binary: Model<f64>,
    double: OnceLock<Model<Double>>,
    wide: OnceLock<Model<Fixed<128>>>,
    extended: OnceLock<Model<Fixed<256>>>,
}

impl Models {
    pub fn new(flattening: f64) -> Self {
        Self {
            binary: Model::new(flattening),
            double: OnceLock::new(),
            wide: OnceLock::new(),
            extended: OnceLock::new(),
        }
    }

    pub(super) fn flattening(&self) -> f64 {
        self.binary.flattening
    }

    pub(crate) fn solve<P: Problem>(
        &self,
        scale: Scale,
        problem: P,
        limit: Budget,
    ) -> Result<P::Output, Error> {
        #[cfg(feature = "bench-counters")]
        crate::bench_counters::attempt::<f64>(false);
        if let Some(value) = problem.local(self.flattening(), scale) {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::local();
            return Ok(value);
        }
        let mut result = problem.evaluate(&self.binary, scale);
        if limit > Budget::Binary64 && matches!(result, Err(Failure::Retry(_))) {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::attempt::<Double>(true);
            result = problem.evaluate(
                self.double
                    .get_or_init(|| Model::new(self.binary.flattening)),
                scale,
            );
        }
        if limit > Budget::Binary64 && matches!(result, Err(Failure::Retry(_))) {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::attempt::<Fixed<128>>(false);
            result = problem.evaluate(
                self.wide.get_or_init(|| Model::new(self.binary.flattening)),
                scale,
            );
        }
        if limit > Budget::Wide && matches!(result, Err(Failure::Retry(_))) {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::attempt::<Fixed<256>>(false);
            result = problem.evaluate(
                self.extended
                    .get_or_init(|| Model::new(self.binary.flattening)),
                scale,
            );
        }
        numeric::finish(P::NAME, result)
    }
}

pub(crate) trait Problem {
    const NAME: &'static str;
    type Output;
    fn local(&self, _f: f64, _scale: Scale) -> Option<Self::Output> {
        None
    }
    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<Self::Output>;
}

/// The shortest path in units of the equatorial radius. Resolve only
/// the requested quantities, each inside the precision retry loop.
pub(crate) enum Inverse<T> {
    Coincident,
    Multiple {
        length: I<T>,
    },
    Unique {
        length: I<T>,
        initial: Azimuth<T>,
        terminal: Azimuth<T>,
    },
}

pub(crate) enum Azimuth<T> {
    Known(f64),
    Pole { delta: Degrees, southbound: bool },
    Components { east: I<T>, north: I<T> },
}

impl<T: Endpoint> Azimuth<T> {
    fn degrees(&self) -> Attempt<I<T>> {
        match self {
            Self::Known(value) => Ok(I::from(*value)),
            Self::Pole { delta, southbound } => {
                // When high is 180°, the low part alone determines the
                // southbound heading. Subtract it after the half turn.
                let high = I::from(delta.high);
                let low = I::from(delta.low);
                Ok(if *southbound {
                    I::from(180.).sub(&high).sub(&low)
                } else {
                    high.add(&low)
                })
            }
            Self::Components { east, north } => atan2_degrees(east, north),
        }
    }
}

impl<T: Endpoint> Inverse<T> {
    /// A unique meridian with exactly one polar endpoint. The supplied
    /// longitude at that pole sets the frame for its forward azimuth.
    pub(crate) fn polar(length: I<T>, start: Point, end: Point, delta: Degrees) -> Self {
        debug_assert_ne!(start.latitude.abs() == 90., end.latitude.abs() == 90.);
        let southbound = start.latitude > end.latitude;
        let polar = Azimuth::Pole { delta, southbound };
        let cardinal = Azimuth::Known(if southbound { 180. } else { 0. });
        let (initial, terminal) = if start.latitude.abs() == 90. {
            (polar, cardinal)
        } else {
            (cardinal, polar)
        };
        Self::Unique {
            length,
            initial,
            terminal,
        }
    }

    fn distance(&self, scale: Scale) -> Attempt<f64> {
        match self {
            Self::Coincident => Ok(0.),
            Self::Multiple { length } | Self::Unique { length, .. } => scale.length(length),
        }
    }

    fn bearing(&self) -> Attempt<f64> {
        match self {
            Self::Coincident => Ok(0.),
            Self::Multiple { .. } => Err(Failure::Error(Error::AmbiguousGeodesic)),
            Self::Unique { initial, .. } => {
                // Include rounding from the wrap in the final accuracy check.
                let mut angle = initial.degrees()?;
                if angle.midpoint() < 0. {
                    angle = angle.add(&I::from(360.));
                }
                let value = rounded_angle(&angle)?;
                Ok(if value == 360. { 0. } else { value })
            }
        }
    }
}

impl Shortest {
    // Resolve the exact identity before choosing a solver or scaling
    // a length. A pair of equal points has different semantics as an edge.
    fn distinct(start: Point, end: Point) -> Option<Self> {
        (!start.same_position(end)).then_some(Self { start, end })
    }

    fn solve<T: Endpoint>(&self, model: &Model<T>) -> Attempt<Inverse<T>> {
        let Self { start, end } = *self;
        if start.same_position(end) {
            Ok(Inverse::Coincident)
        } else if model.flattening == 0. {
            crate::sphere::inverse(start, end)
        } else {
            self.route(model)
        }
    }

    fn directed<T: Endpoint>(&self, model: &Model<T>, ambiguity: Error) -> Attempt<Inverse<T>> {
        // Central symmetry proves a tie at antipodes on every spheroid.
        // This holds even if f is too small to resolve the cut numerically.
        if self.start.latitude == -self.end.latitude
            && (self.start.latitude.abs() == 90.
                || numeric::longitude_delta(self.start.longitude, self.end.longitude).opposite())
        {
            return Err(Failure::Error(ambiguity));
        }
        self.solve(model)
    }
}

struct Distance(Shortest);
struct Bearing(Shortest);
struct DistanceAndBearing(Shortest);
struct Edge(Shortest);

impl Problem for Distance {
    const NAME: &'static str = "geodesic distance";
    type Output = f64;

    fn local(&self, f: f64, scale: Scale) -> Option<Self::Output> {
        self.0.local(f)?.length(scale)
    }

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<f64> {
        match self.0.solve(model) {
            Ok(route) => route.distance(scale),
            // A distance can still be bounded when a near tie prevents
            // selecting the shortest path. Try one nearby endpoint on
            // the last retry. The triangle inequality bounds the change
            // by its meridian displacement, since M/a < 1.05 for |f| ≤ .02.
            Err(Failure::Retry(_)) if T::BITS == 256 => {
                let Shortest { start, mut end } = self.0;
                let original = end.latitude;
                end.latitude -= 2_f64.powi(-44).copysign(original);
                let shift = I::from(end.latitude)
                    .sub(&I::from(original))
                    .abs()
                    .mul(&I::pi())
                    .over(180)
                    .times(1.05);
                let route = Shortest { start, end }.solve(model)?;
                match route {
                    Inverse::Coincident => Err(Failure::Retry("distance near coincidence")),
                    Inverse::Multiple { length } | Inverse::Unique { length, .. } => {
                        scale.length(&length.widen(&shift))
                    }
                }
            }
            Err(e) => Err(e),
        }
    }
}

impl Problem for Bearing {
    const NAME: &'static str = "geodesic bearing";
    type Output = f64;

    fn local(&self, f: f64, _scale: Scale) -> Option<Self::Output> {
        self.0.local(f)?.bearing()
    }

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, _: Scale) -> Attempt<f64> {
        self.0.directed(model, Error::AmbiguousGeodesic)?.bearing()
    }
}

impl Problem for DistanceAndBearing {
    const NAME: &'static str = "geodesic inverse";
    type Output = (f64, f64);

    fn local(&self, f: f64, scale: Scale) -> Option<Self::Output> {
        let solution = self.0.local(f)?;
        Some((solution.length(scale)?, solution.bearing()?))
    }

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<Self::Output> {
        let route = self.0.directed(model, Error::AmbiguousGeodesic)?;
        let bearing = route.bearing()?;
        Ok((route.distance(scale)?, bearing))
    }
}

impl Problem for Edge {
    const NAME: &'static str = "geodesic segment";
    type Output = Track;

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<Track> {
        match self.0.directed(model, Error::AmbiguousSegment)? {
            Inverse::Coincident => Err(Failure::Error(Error::CoincidentEndpoints)),
            Inverse::Multiple { .. } => Err(Failure::Error(Error::AmbiguousSegment)),
            Inverse::Unique {
                length,
                initial,
                terminal,
            } => Ok(Track::new(
                self.0.start,
                self.0.end,
                scale.length(&length)?,
                rounded_angle(&initial.degrees()?)?,
                rounded_angle(&terminal.degrees()?)?,
            )),
        }
    }
}

impl Spheroid {
    pub(crate) fn solve<P: Problem>(&self, problem: P) -> Result<P::Output, Error> {
        self.0.models.solve(
            Scale::new(self.equatorial_radius()),
            problem,
            Budget::Extended,
        )
    }

    /// Shortest distance in metres. This is unique even when several
    /// geodesics attain it.
    pub fn distance(&self, start: Point, end: Point) -> Result<f64, Error> {
        Shortest::distinct(start, end).map_or(Ok(0.), |path| self.solve(Distance(path)))
    }

    /// Initial bearing in degrees clockwise from north. Coincident positions
    /// return zero. Distinct positions with multiple shortest paths return
    /// [Error::AmbiguousGeodesic].
    pub fn bearing(&self, start: Point, end: Point) -> Result<f64, Error> {
        Shortest::distinct(start, end).map_or(Ok(0.), |path| self.solve(Bearing(path)))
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
        if let Some(point) = self.local_walk(start, bearing, distance) {
            #[cfg(feature = "bench-counters")]
            {
                crate::bench_counters::attempt::<f64>(false);
                crate::bench_counters::local();
            }
            return Ok(point);
        }
        self.direct(start, bearing, distance)
            .map(|(point, _)| point)
    }

    /// Return distance and bearing in a single solve. Coincident positions
    /// return (0, 0). A tie has a distance but no unique bearing.
    pub fn inverse(&self, start: Point, end: Point) -> Result<(f64, f64), Error> {
        Shortest::distinct(start, end)
            .map_or(Ok((0., 0.)), |path| self.solve(DistanceAndBearing(path)))
    }

    pub(crate) fn track(&self, start: Point, end: Point) -> Result<Track, Error> {
        self.0.models.solve(
            Scale::new(1.),
            Edge(Shortest { start, end }),
            Budget::Extended,
        )
    }

    pub(crate) fn at_station(
        &self,
        start: Point,
        bearing: f64,
        arc: f64,
    ) -> Result<(Point, f64), Error> {
        let scale = Scale::new(1.);
        if self.flattening() == 0. {
            return crate::sphere::Sphere(scale).position(start, bearing, arc);
        }
        self.0.models.solve(
            scale,
            line::Direct {
                start,
                bearing,
                distance: arc,
            },
            Budget::Extended,
        )
    }

    pub(crate) fn direct(
        &self,
        start: Point,
        bearing: f64,
        distance: f64,
    ) -> Result<(Point, f64), Error> {
        if distance == 0. {
            return Ok((start, bearing));
        }
        if let Some(sphere) = self.spherical() {
            return sphere.position(start, bearing, distance);
        }
        self.solve(line::Direct {
            start,
            bearing,
            distance,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::LineString;

    #[test]
    fn both_polar_azimuths_enclose_the_exact_reference_angles() {
        fn check<T: Endpoint>(f: f64) {
            let model = Model::<T>::new(f);
            let north = I::from(0.);
            let south = I::from(180.);
            let headings = |from, to, delta: I<T>, supplement: I<T>| {
                for (lat1, lat2, first, last) in [
                    (90., 0., &supplement, &south),
                    (-90., 0., &delta, &north),
                    (0., 90., &north, &delta),
                    (0., -90., &south, &supplement),
                ] {
                    let start = Point::new(from, lat1).unwrap();
                    let end = Point::new(to, lat2).unwrap();
                    let path = Shortest { start, end };
                    let Inverse::Unique {
                        initial, terminal, ..
                    } = path.solve(&model).unwrap()
                    else {
                        panic!("expected a unique meridian");
                    };
                    for (name, heading, expected) in
                        [("initial", initial, first), ("terminal", terminal, last)]
                    {
                        assert!(
                            heading.degrees().unwrap().encloses(expected),
                            "{name} {start:?} to {end:?}, f={f}, {} bits",
                            T::BITS
                        );
                    }
                }
            };
            // These offsets are exact on both fixed-point grids. Around
            // 180° the binary64 reference brackets the exact angle.
            for offset in [2_f64.powi(-60), 1e-14] {
                let d = I::from(offset);
                headings(offset, -180., south.sub(&d), d.clone());
                headings(-offset, -180., d.sub(&south), I::from(360.).sub(&d));
                headings(0., offset, d.clone(), south.sub(&d));
                headings(0., -offset, d.neg(), south.add(&d));
            }
            for (from, to, delta) in [
                (35., 35., 0.),
                (35., 125., 90.),
                (35., -55., -90.),
                (-180., 0., 180.),
                (0., -180., -180.),
            ] {
                headings(from, to, I::from(delta), I::from(180. - delta));
            }
        }
        for f in [-0.02, 0., Spheroid::wgs84().flattening(), 0.02] {
            check::<f64>(f);
            check::<Double>(f);
            check::<Fixed<128>>(f);
            check::<Fixed<256>>(f);
        }
    }

    #[test]
    fn a_near_tie_can_resolve_distance_without_bearing() {
        let s = Spheroid::wgs84();
        let a = Point::new(0., 0.).unwrap();
        let b = Point::new(179.8, 1e-200).unwrap();
        let c = s.walk(a, 37., 3000.).unwrap();
        s.inverse(a, c).unwrap();
        s.length(&LineString::new([a, c]).unwrap()).unwrap();
        s.distance(a, b).unwrap();
        assert!(matches!(
            s.bearing(a, b),
            Err(Error::InsufficientPrecision { .. })
        ));
    }
}
