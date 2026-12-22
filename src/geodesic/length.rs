//! Lengths and perimeters share one sum in units of the equatorial
//! radius. Only the total needs to be representable in the output unit.
use super::{Inverse, Model, Models, Problem, Shortest, chord};
use crate::numeric::{Attempt, Endpoint, Failure, Interval, Scale, Series, Sum, longitude_delta};
use crate::{Error, Metres, Point, Spheroid};

// A screening threshold for individual edges. This leaves room for
// outward rounding of endpoints, summation and final scaling.
pub(super) const EDGE_TARGET: f64 = 12. * f64::EPSILON;

impl Shortest {
    fn edge_arc<T: Endpoint>(&self, model: &Model<T>) -> Attempt<Interval<T>> {
        match self.directed(model, Series::Compensated, Error::AmbiguousSegment)? {
            Inverse::Coincident => Err(Failure::Error(Error::CoincidentEndpoints)),
            Inverse::Multiple { .. } => Err(Failure::Error(Error::AmbiguousSegment)),
            Inverse::Unique { length, .. } => Ok(length),
        }
    }

    // A tiny edge can lose its direction at every precision. Bound it by
    // a meridian and a parallel, both with radii below 1.05 a. Below 2.9 a
    // uniqueness follows from Klingenberg's estimate (Abresch and Meyer,
    // 1997, Theorem 1.5). Keep binary64's exponent range for tiny steps.
    fn short_bound(&self) -> Option<Interval<f64>> {
        let step = |a, b| longitude_delta(a, b).radians::<f64>().abs();
        let dx = step(self.start.longitude, self.end.longitude);
        let dy = step(self.start.latitude, self.end.latitude);
        let bound = dx.add(&dy).times(1.05);
        bound
            .below(&Interval::from(2.9))
            .then(|| Interval::from(0.).widen(&bound).abs())
    }
}

struct EdgeArc(Shortest);

impl Problem for EdgeArc {
    const NAME: &'static str = "geodesic edge length";
    type Output = Interval<f64>;

    fn local(&self, f: f64, _: Scale) -> Option<Self::Output> {
        self.0.local(f)?.arc()
    }

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, _: Scale) -> Attempt<Self::Output> {
        let arc = match self.0.edge_arc(model) {
            Err(error @ Failure::Retry(_)) if T::BITS == 256 => {
                return self.0.short_bound().ok_or(error);
            }
            result => result?,
        };
        // Refine a loose edge independently before retrying a whole
        // path. Only the final aggregate check decides acceptance.
        if T::BITS < 256 && !arc.accepts(arc.midpoint(), 0., EDGE_TARGET) {
            return Err(Failure::Retry("edge length accuracy"));
        }
        Ok(arc.binary64())
    }
}

fn total<T: Endpoint>(
    scale: Scale,
    limit: Option<Metres>,
    arcs: impl Iterator<Item = Attempt<Interval<T>>>,
) -> Attempt<f64> {
    // Sum accumulates both endpoints with outward-rounded residuals
    // from TwoSum (Ogita et al., 2005, Algorithm 3.1) in binary64.
    let mut sum = Sum::new();
    for arc in arcs {
        match arc {
            Ok(length) => sum.push(&length),
            Err(error) => {
                scale.check_prefix(&sum.finish())?;
                return Err(error);
            }
        }
    }
    scale.length(&sum.finish(), limit)
}

// A single edge can use the regular scalar path directly. On a retry
// of a longer path, retain the full working precision through the sum.
struct Length<'a, E> {
    spheroid: &'a Spheroid,
    edges: E,
    limit: Option<Metres>,
}

impl<E: ExactSizeIterator<Item = (Point, Point)> + Clone> Problem for Length<'_, E> {
    const NAME: &'static str = "total length";
    type Output = f64;

    fn estimate(&self, models: &Models, scale: Scale) -> Option<f64> {
        let limit = self.limit?;
        if self.edges.len() != 1 {
            return None;
        }
        let (start, end) = self.edges.clone().next()?;
        Shortest { start, end }.estimate_distance(models, scale, limit)
    }

    fn local(&self, f: f64, scale: Scale) -> Option<f64> {
        if self.edges.len() != 1 {
            return None;
        }
        let (start, end) = self.edges.clone().next()?;
        Shortest { start, end }.local(f)?.length(scale, self.limit)
    }

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<f64> {
        if self.edges.len() == 1 {
            let (start, end) = self.edges.clone().next().unwrap();
            let path = Shortest { start, end };
            return match path
                .edge_arc(model)
                .and_then(|arc| scale.length(&arc, self.limit))
            {
                // A short bound below one fixed-point grid step can
                // still prove underflow in its original exponent range.
                Err(Failure::Retry(reason)) if T::BITS == 256 => {
                    let bound = path.short_bound().ok_or(Failure::Retry(reason))?;
                    match scale.length(&bound, self.limit) {
                        // The lower endpoint is always zero. If underflow
                        // is inconclusive, report the original failure.
                        Err(Failure::Retry(_)) => Err(Failure::Retry(reason)),
                        result => result,
                    }
                }
                result => result,
            };
        }
        let arcs = self.edges.clone().map(|(start, end)| {
            let arc = Shortest { start, end }.edge_arc(model);
            if T::BITS < 256 {
                return arc;
            }
            // The square of a tiny step can lose some or all of its
            // bits on the fixed-point grid. Recreate the first pass
            // enclosure on demand and use it if it is tighter.
            let first_pass = || {
                self.spheroid
                    .edge_arc(start, end)
                    .map(Interval::extend)
                    .map_err(Failure::Error)
            };
            match arc {
                Err(Failure::Retry(_)) => first_pass(),
                Ok(fixed) if !fixed.accepts(fixed.midpoint(), 0., EDGE_TARGET) => {
                    let other = first_pass()?;
                    Ok(if fixed.encloses(&other) { other } else { fixed })
                }
                result => result,
            }
        });
        total(scale, self.limit, arcs)
    }
}

impl Spheroid {
    pub(super) fn edge_arc(&self, start: Point, end: Point) -> Result<Interval<f64>, Error> {
        self.solve(EdgeArc(Shortest { start, end }))
    }

    // Specialise the default pass with an empty trial so the packed
    // solver does no chord bookkeeping for strict measurements.
    fn first_pass(
        &self,
        edges: impl ExactSizeIterator<Item = (Point, Point)>,
        scale: Scale,
        limit: Option<Metres>,
        chord: impl FnMut(Point, Point) -> Option<Interval<f64>>,
    ) -> Attempt<f64> {
        let arcs = self
            .edge_arcs(edges, chord)
            .map(|a| a.map_err(Failure::Error));
        total(scale, limit, arcs)
    }

    pub(crate) fn sum_edges(
        &self,
        edges: impl ExactSizeIterator<Item = (Point, Point)> + Clone,
        limit: Option<Metres>,
    ) -> Result<f64, Error> {
        let solve = |edges| {
            self.solve(Length {
                spheroid: self,
                edges,
                limit,
            })
        };
        match edges.len() {
            0 => return Ok(0.),
            1 => return solve(edges),
            _ => (),
        }
        let scale = Scale::new(self.equatorial_radius());
        if let Some(mut chords) =
            limit.and_then(|cap| chord::Edges::new(self.flattening(), scale, cap, edges.len()))
        {
            let result = self.first_pass(edges.clone(), scale, limit, |a, b| chords.arc(a, b));
            match result {
                Ok(length) => return Ok(length),
                Err(Failure::Error(error)) => return Err(error),
                // Retry uncertain totals and overflow boundaries with
                // the tighter packed pass before increasing precision.
                Err(Failure::Retry(_)) => {}
            }
        }
        match self.first_pass(edges.clone(), scale, limit, |_, _| None) {
            Ok(length) => Ok(length),
            Err(Failure::Error(error)) => Err(error),
            Err(Failure::Retry(_)) => solve(edges),
        }
    }
}
