//! Native geodesics. Keep the metric, its precision-specific coefficients
//! and the identity of a shortest path separate from stored coordinates.
mod area;
mod chord;
mod inverse;
mod length;
mod line;
mod local;
mod polynomial;
mod series;
mod short_walk;
pub(crate) mod topology;

use crate::numeric::{
    self, Attempt, Budget, Double, Endpoint, Failure, Fixed, Interval as I, Scale, Series,
    rounded_angle,
};
use crate::segment::Track;
use crate::{Error, LinearUnits, Measurements, Point, Spheroid};
pub(crate) use area::Anchor;
use inverse::Shortest;
pub(crate) use local::area::ShortArea;
pub(crate) use series::Model;
use std::sync::OnceLock;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FirstPrecision {
    Binary64,
    Double,
}

pub(super) struct Models {
    binary: Model<f64>,
    polynomial: polynomial::Polynomial,
    double: OnceLock<Model<Double>>,
    wide: OnceLock<Model<Fixed<128>>>,
    extended: OnceLock<Model<Fixed<256>>>,
}

impl Models {
    pub fn new(flattening: f64) -> Self {
        Self {
            binary: Model::new(flattening),
            polynomial: polynomial::Polynomial::new(flattening),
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
        let f = self.flattening();
        let first = if limit == Budget::Binary64 {
            FirstPrecision::Binary64
        } else {
            problem.first(f, scale)
        };
        let double = || self.double.get_or_init(|| Model::new(f));
        limit.run(
            P::NAME,
            || {
                if first == FirstPrecision::Double {
                    return problem.evaluate(double(), scale);
                }
                if let Some(value) = problem.estimate(self, scale) {
                    return Ok(value);
                }
                if let Some(value) = problem.local(f, scale) {
                    #[cfg(feature = "bench-counters")]
                    crate::bench_counters::local();
                    return Ok(value);
                }
                if let Some(value) = problem.continental(&self.binary, scale) {
                    return Ok(value);
                }
                problem.evaluate(&self.binary, scale)
            },
            || {
                let result = match first {
                    FirstPrecision::Binary64 => {
                        #[cfg(feature = "bench-counters")]
                        crate::bench_counters::retry::<Double>();
                        problem.evaluate(double(), scale)
                    }
                    FirstPrecision::Double => {
                        #[cfg(feature = "bench-counters")]
                        crate::bench_counters::retry::<f64>();
                        problem.evaluate(&self.binary, scale)
                    }
                };
                match result {
                    Err(Failure::Retry(reason)) => {
                        problem.recover(&self.binary, double(), scale, reason)
                    }
                    result => result,
                }
            },
            || problem.evaluate(self.wide.get_or_init(|| Model::new(f)), scale),
            || problem.evaluate(self.extended.get_or_init(|| Model::new(f)), scale),
        )
    }
}

pub(crate) trait Problem {
    const NAME: &'static str;
    type Output;
    fn first(&self, _flattening: f64, _scale: Scale) -> FirstPrecision {
        FirstPrecision::Binary64
    }
    fn estimate(&self, _models: &Models, _scale: Scale) -> Option<Self::Output> {
        None
    }
    fn local(&self, _f: f64, _scale: Scale) -> Option<Self::Output> {
        None
    }
    fn continental(&self, _model: &Model<f64>, _scale: Scale) -> Option<Self::Output> {
        None
    }
    fn recover(
        &self,
        _binary: &Model<f64>,
        _model: &Model<Double>,
        _scale: Scale,
        reason: &'static str,
    ) -> Attempt<Self::Output> {
        Err(Failure::Retry(reason))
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
    Pole {
        delta: numeric::Degrees,
        southbound: bool,
    },
    Components {
        east: I<T>,
        north: I<T>,
    },
}

impl<T: Endpoint> Azimuth<T> {
    fn degrees(&self, series: Series) -> Attempt<I<T>> {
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
            Self::Components { east, north } => series.atan2_degrees(east, north),
        }
    }
}

impl<T: Endpoint> Inverse<T> {
    /// A unique meridian with exactly one polar endpoint. The supplied
    /// longitude at that pole sets the frame for its forward azimuth.
    pub(crate) fn polar(length: I<T>, start: Point, end: Point, delta: numeric::Degrees) -> Self {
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

    fn distance(&self, scale: Scale, limit: LinearUnits) -> Attempt<f64> {
        match self {
            Self::Coincident => Ok(0.),
            Self::Multiple { length } | Self::Unique { length, .. } => {
                scale.distance(length, limit)
            }
        }
    }

    fn direction(&self) -> Attempt<(&I<T>, I<T>)> {
        match self {
            Self::Coincident => unreachable!("coincidence resolved before a directed solve"),
            Self::Multiple { .. } => Err(Failure::Error(Error::AmbiguousGeodesic)),
            Self::Unique {
                initial, length, ..
            } => {
                let mut angle = initial.degrees(Series::Compensated)?;
                if angle.midpoint() < 0. {
                    angle = angle.add(&I::from(360.));
                }
                Ok((length, angle))
            }
        }
    }
}

impl Shortest {
    fn estimate_distance(&self, models: &Models, scale: Scale, limit: LinearUnits) -> Option<f64> {
        self.chord_distance(models.flattening(), scale, limit)
            .or_else(|| models.polynomial.distance(self, scale, limit))
    }

    // Resolve the exact identity before choosing a solver or scaling
    // a length. A pair of equal points has different semantics as an edge.
    fn distinct(start: Point, end: Point) -> Option<Self> {
        (!start.same_position(end)).then_some(Self { start, end })
    }

    fn solve<T: Endpoint>(&self, model: &Model<T>) -> Attempt<Inverse<T>> {
        self.solve_with(model, Series::Interval)
    }

    fn solve_with<T: Endpoint>(&self, model: &Model<T>, series: Series) -> Attempt<Inverse<T>> {
        Ok(self.route(model, series)?.inverse)
    }

    fn directed<T: Endpoint>(
        &self,
        model: &Model<T>,
        series: Series,
        ambiguity: Error,
    ) -> Attempt<Inverse<T>> {
        // Central symmetry proves a tie at antipodes on every spheroid.
        // This holds even if f is too small to resolve the cut numerically.
        if self.start.latitude == -self.end.latitude
            && (self.start.latitude.abs() == 90.
                || numeric::longitude_delta(self.start.longitude, self.end.longitude).opposite())
        {
            return Err(Failure::Error(ambiguity));
        }
        self.solve_with(model, series)
    }
}

struct Distance(Shortest, LinearUnits);
struct Bearing(Shortest, LinearUnits);
struct DistanceAndBearing(Shortest, LinearUnits);
struct Edge(Shortest);

impl Distance {
    // About 6 nm on WGS84. This only screens candidates. Scale::length
    // still checks the entire widened interval, including final rounding.
    const STEP_DEGREES: f64 = 1. / (1_u64 << 44) as f64;

    // The meridional radius M/a is below 1.05 throughout |f| ≤ 0.02.
    fn meridian_bound<T: Endpoint>(degrees: I<T>) -> I<T> {
        degrees.abs().mul(&I::pi()).over(180).times(1.05)
    }

    // The triangle inequality lets us use a shortest path between nearby
    // points for distance alone. Never infer a heading or a tie from it.
    fn symmetric_arc<T: Endpoint>(&self, model: &Model<T>) -> Option<I<T>> {
        let Shortest { start, end } = self.0;
        let (p, q) = (start.latitude, end.latitude);
        if T::BITS != 53 || model.flattening == 0. || (p + q).abs() > Self::STEP_DEGREES {
            return None;
        }
        // Either move both endpoints onto the equator, or keep the one
        // nearer the equator and reflect its latitude to the other end.
        let equator = p.abs() + q.abs() <= Self::STEP_DEGREES;
        let shift = || {
            Self::meridian_bound(if equator {
                I::from(p.abs()).add(&I::from(q.abs()))
            } else {
                I::from(p).add(&I::from(q))
            })
        };
        let delta = numeric::longitude_delta(start.longitude, end.longitude);
        let gap = I::from(180.)
            .sub(&I::from(delta.high.abs()))
            .sub(&I::from(delta.high.signum() * delta.low));
        // On an oblate body K(u) ≤ π f. Outside this range only the
        // equatorial path is useful here. It also minimises for f < 0.
        if model.flattening < 0. || model.f.times(180.).below(&gap) {
            return equator.then(|| delta.radians::<T>().abs().widen(&shift()));
        }

        // An oblate half-turn minimises for 0 ≤ u ≤ cos β (docs/math.md,
        // "Symmetries and cut tests"). Its endpoint misses the requested
        // longitude by the residual. The parallel has radius a cos β ≤ a.
        let gap = gap.mul(&I::pi()).over(180);
        let u = model.half_turn_guess(gap.midpoint());
        if !(0. ..=1.).contains(&u) {
            return None;
        }
        let u = I::from(u);
        if !equator {
            // For colatitude t in quarter turns, t ≤ cos φ = sin(πt/2)
            // ≤ cos β ≤ (πt/2)/(1−f) ≤ 2t. Evaluate cos β only if
            // these bounds leave the comparison with u unresolved.
            let latitude = p.abs().min(q.abs());
            let t = I::from(90.).sub(&I::from(latitude)).over(90);
            if t.times(2.).below(&u) {
                return None;
            }
            if !u.below(&t) {
                let (beta, _) = model.reduced_latitude(latitude).ok()?;
                if !u.below(&beta.cos) {
                    return None;
                }
            }
        }
        let k2 = model.ep2.mul(&I::from(1.).sub(&u.square()));
        let half = model.half_turn(&k2).ok()?;
        let residual = gap.sub(&model.f.mul(&u).mul(&half.i3));
        Some(model.b.mul(&half.i1).widen(&shift().add(&residual.abs())))
    }
}

impl Problem for Distance {
    const NAME: &'static str = "geodesic distance";
    type Output = f64;

    fn estimate(&self, models: &Models, scale: Scale) -> Option<Self::Output> {
        self.0.estimate_distance(models, scale, self.1)
    }

    fn local(&self, f: f64, scale: Scale) -> Option<Self::Output> {
        self.0.local_distance(f, scale, self.1)
    }

    fn continental(&self, model: &Model<f64>, scale: Scale) -> Option<Self::Output> {
        self.0.continental_inverse(model)?.length(scale, self.1)
    }

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<f64> {
        if let Some(arc) = self.symmetric_arc(model) {
            match scale.distance(&arc, self.1) {
                Err(Failure::Retry(_)) => {}
                result => return result,
            }
        }
        match self.0.solve_with(model, Series::Compensated) {
            Ok(route) => route.distance(scale, self.1),
            // On the last retry move away from the symmetry and
            // bound the actual displacement after rounding.
            Err(Failure::Retry(_)) if T::BITS == 256 => {
                let Shortest { start, mut end } = self.0;
                let original = end.latitude;
                end.latitude -= Self::STEP_DEGREES.copysign(original);
                let shift = Self::meridian_bound(I::from(end.latitude).sub(&I::from(original)));
                let route = Shortest { start, end }.solve(model)?;
                match route {
                    Inverse::Coincident => Err(Failure::Retry("distance near coincidence")),
                    Inverse::Multiple { length } | Inverse::Unique { length, .. } => {
                        scale.distance(&length.widen(&shift), self.1)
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

    fn estimate(&self, models: &Models, scale: Scale) -> Option<Self::Output> {
        self.0
            .chord_bearing(models.flattening(), scale, self.1)
            .or_else(|| models.polynomial.bearing(&self.0, scale, self.1))
    }

    fn local(&self, f: f64, scale: Scale) -> Option<Self::Output> {
        self.0.local(f)?.bearing(scale, self.1)
    }

    fn continental(&self, model: &Model<f64>, scale: Scale) -> Option<Self::Output> {
        self.0.continental_inverse(model)?.bearing(scale, self.1)
    }

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<f64> {
        let route = self
            .0
            .directed(model, Series::Compensated, Error::AmbiguousGeodesic)?;
        let (length, angle) = route.direction()?;
        scale.bearing(length, &angle, self.1)
    }
}

impl Problem for DistanceAndBearing {
    const NAME: &'static str = "geodesic inverse";
    type Output = (f64, f64);

    fn estimate(&self, models: &Models, scale: Scale) -> Option<Self::Output> {
        self.0
            .chord_inverse(models.flattening(), scale, self.1)
            .or_else(|| models.polynomial.inverse(&self.0, scale, self.1))
    }

    fn local(&self, f: f64, scale: Scale) -> Option<Self::Output> {
        self.0.local(f)?.inverse(scale, self.1)
    }

    fn continental(&self, model: &Model<f64>, scale: Scale) -> Option<Self::Output> {
        self.0.continental_inverse(model)?.inverse(scale, self.1)
    }

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<Self::Output> {
        let route = self
            .0
            .directed(model, Series::Compensated, Error::AmbiguousGeodesic)?;
        let (length, angle) = route.direction()?;
        scale.inverse(length, &angle, self.1)
    }
}

impl Problem for Edge {
    const NAME: &'static str = "geodesic segment";
    type Output = Track;

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<Track> {
        match self
            .0
            .directed(model, Series::Interval, Error::AmbiguousSegment)?
        {
            Inverse::Coincident => Err(Failure::Error(Error::CoincidentEndpoints)),
            Inverse::Multiple { .. } => Err(Failure::Error(Error::AmbiguousSegment)),
            Inverse::Unique {
                length,
                initial,
                terminal,
            } => Ok(Track {
                start: self.0.start,
                end: self.0.end,
                arc: scale.length(&length, None)?,
                azimuth: rounded_angle(&initial.degrees(Series::Interval)?)?,
                final_azimuth: rounded_angle(&terminal.degrees(Series::Interval)?)?,
            }),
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

    /// Shortest distance in the unit of the equatorial radius.
    /// A tie between shortest routes still permits a distance measurement.
    pub fn distance(&self, start: Point, end: Point) -> Result<f64, Error> {
        self.measurements().distance(start, end)
    }

    /// Initial bearing in degrees clockwise from north. Coincident positions
    /// return zero. Distinct positions with multiple shortest paths return
    /// [Error::AmbiguousGeodesic].
    pub fn bearing(&self, start: Point, end: Point) -> Result<f64, Error> {
        self.measurements().bearing(start, end)
    }

    /// Follows a geodesic from `start` at `bearing` degrees clockwise from
    /// north. Supply `distance` in the same unit as the equatorial radius.
    /// Any finite bearing is valid. The distance must be finite and
    /// non-negative and may extend beyond the shortest path to the destination.
    pub fn walk(&self, start: Point, bearing: f64, distance: f64) -> Result<Point, Error> {
        self.measurements().walk(start, bearing, distance)
    }

    /// Return distance and bearing in a single solve. Coincident positions
    /// return (0, 0). A tie has a distance but no unique bearing.
    pub fn inverse(&self, start: Point, end: Point) -> Result<(f64, f64), Error> {
        self.measurements().inverse(start, end)
    }

    pub(crate) fn track(&self, start: Point, end: Point) -> Result<Track, Error> {
        self.0.models.solve(
            Scale::new(1.),
            Edge(Shortest { start, end }),
            Budget::Extended,
        )
    }

    /// Sample the original track at a distance in units of the equatorial radius.
    pub(crate) fn position(&self, track: Track, distance: f64) -> Result<(Point, f64), Error> {
        let scale = Scale::new(1.);
        if self.flattening() == 0. {
            return crate::sphere::Sphere(scale).position(track.start, track.azimuth, distance);
        }
        self.0.models.solve(
            scale,
            line::Direct {
                series: Series::Interval,
                start: track.start,
                bearing: track.azimuth,
                distance,
                output: WithHeading,
            },
            Budget::Extended,
        )
    }
}

impl Measurements<'_> {
    /// Shortest distance as in [`Spheroid::distance`], with the linear error limit.
    pub fn distance(&self, start: Point, end: Point) -> Result<f64, Error> {
        Shortest::distinct(start, end).map_or(Ok(0.), |path| {
            self.spheroid.solve(Distance(path, self.linear_error))
        })
    }

    /// Initial bearing in degrees for a shortest route to a point within
    /// the linear limit of `end`. The tie rules of [`Spheroid::bearing`] apply.
    pub fn bearing(&self, start: Point, end: Point) -> Result<f64, Error> {
        Shortest::distinct(start, end).map_or(Ok(0.), |path| {
            self.spheroid.solve(Bearing(path, self.linear_error))
        })
    }

    /// Bound the endpoint displacement of the rounded distance and bearing together.
    pub fn inverse(&self, start: Point, end: Point) -> Result<(f64, f64), Error> {
        Shortest::distinct(start, end).map_or(Ok((0., 0.)), |path| {
            self.spheroid
                .solve(DistanceAndBearing(path, self.linear_error))
        })
    }

    /// Follow a geodesic as in [`Spheroid::walk`]. The linear limit applies
    /// to the endpoint of this walk with the supplied bearing and distance.
    pub fn walk(&self, start: Point, bearing: f64, distance: f64) -> Result<Point, Error> {
        if !bearing.is_finite() {
            return Err(Error::InvalidBearing);
        }
        if !distance.is_finite() || distance < 0.0 {
            return Err(Error::InvalidDistance);
        }
        if distance == 0. {
            return Ok(start);
        }
        let s = self.spheroid;
        if let Some(point) = s.short_walk(start, bearing, distance, self.linear_error) {
            #[cfg(feature = "bench-counters")]
            {
                crate::bench_counters::start();
                crate::bench_counters::local();
            }
            return Ok(point);
        }
        let radius = s.equatorial_radius();
        if let Some(point) = s.0.models.polynomial.walk(
            start,
            bearing,
            distance / radius,
            self.linear_error.get() / radius,
        ) {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::start();
            return Ok(point);
        }
        if let Some(point) = s.local_walk(start, bearing, distance, Some(self.linear_error)) {
            #[cfg(feature = "bench-counters")]
            {
                crate::bench_counters::start();
                crate::bench_counters::local();
            }
            return Ok(point);
        }
        if let Some(point) = s.continental_walk(start, bearing, distance, self.linear_error) {
            #[cfg(feature = "bench-counters")]
            crate::bench_counters::start();
            return Ok(point);
        }
        let output = PositionOnly(self.linear_error);
        let series = Series::Compensated;
        if let Some(sphere) = s.spherical() {
            return sphere.direct(start, bearing, distance, output, series);
        }
        s.solve(line::Direct {
            series,
            start,
            bearing,
            distance,
            output,
        })
    }
}

// Keep the terminal heading lazy so only internal geometry operations
// can trigger a retry for its angular accuracy.
pub(crate) trait WalkOutput {
    type Output;

    fn finish<T: Endpoint>(
        &self,
        scale: Scale,
        lon: I<T>,
        lat: I<T>,
        terminal: impl FnOnce() -> Attempt<I<T>>,
    ) -> Attempt<Self::Output>;
}

fn rounded_point<T: Endpoint>(lon: &I<T>, lat: &I<T>) -> Attempt<Point> {
    let longitude = rounded_angle(lon)?;
    let latitude = rounded_angle(lat)?.clamp(-90., 90.);
    Point::new(longitude, latitude).map_err(Failure::Error)
}

pub(crate) struct WithHeading;

impl WalkOutput for WithHeading {
    type Output = (Point, f64);

    fn finish<T: Endpoint>(
        &self,
        _: Scale,
        lon: I<T>,
        lat: I<T>,
        terminal: impl FnOnce() -> Attempt<I<T>>,
    ) -> Attempt<Self::Output> {
        let point = rounded_point(&lon, &lat)?;
        let heading = rounded_angle(&terminal()?)?;
        Ok((point, heading))
    }
}

struct PositionOnly(LinearUnits);

impl WalkOutput for PositionOnly {
    type Output = Point;

    fn finish<T: Endpoint>(
        &self,
        scale: Scale,
        lon: I<T>,
        lat: I<T>,
        _: impl FnOnce() -> Attempt<I<T>>,
    ) -> Attempt<Point> {
        scale.position(&lon, &lat, self.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::LineString;

    #[test]
    fn the_equatorial_projection_can_fail_while_the_original_pair_passes() {
        let s = Spheroid::wgs84();
        let model = &s.0.models.binary;
        let scale = Scale::new(s.equatorial_radius());
        let path = Shortest {
            start: Point::new(0., 0.).unwrap(),
            end: Point::new(10.5, 2_f64.powi(-44)).unwrap(),
        };
        let limit = LinearUnits::new(4e-9).unwrap();
        let query = Distance(path, limit);
        let projected = query.symmetric_arc(model).unwrap();
        assert!(matches!(
            scale.distance(&projected, limit),
            Err(Failure::Retry(_))
        ));
        assert!(query.evaluate(model, scale).is_ok());
    }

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
                            heading
                                .degrees(Series::Interval)
                                .unwrap()
                                .encloses(expected),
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
