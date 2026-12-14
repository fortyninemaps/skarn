//! Checked comparisons and construction on finite geodesics. Spatial
//! vectors are Cartesian positions on the ellipsoid with a = 1.
use super::{Azimuth, Inverse, Model, Problem, Shortest, line::Line};
use crate::numeric::{
    Angle, Attempt, Endpoint, Failure, Interval as I, Scale, atan2_degrees, longitude_delta,
};
use crate::segment::Segment;
use crate::{Error, Point};
use std::cmp::Ordering;

pub(crate) struct Side(pub Point, pub Point, pub Point);
pub(crate) struct Turn(pub Point, pub Point, pub Point, pub Point);
pub(crate) struct Near(pub Segment, pub Point);
pub(crate) struct Crossing(pub Segment, pub Segment);

const TAU: f64 = 64. * f64::EPSILON;

fn direction<T: Endpoint>(model: &Model<T>, start: Point, end: Point) -> Attempt<(I<T>, Angle<T>)> {
    let (length, initial) = match (Shortest { start, end }).solve(model)? {
        Inverse::Unique {
            length, initial, ..
        } => (length, initial),
        Inverse::Coincident => return Err(Failure::Error(Error::CoincidentEndpoints)),
        Inverse::Multiple { .. } => return Err(Failure::Error(Error::AmbiguousSegment)),
    };
    let heading = if start.latitude.abs() == 90. {
        // A pole's reference meridian matters here. Avoid rounding
        // 180 - delta or losing the low part of a tiny difference.
        let mut d = Angle::<T>::difference(longitude_delta(start.longitude, end.longitude))?;
        if start.latitude > 0. {
            d.cos = d.cos.neg();
        }
        d
    } else {
        match initial {
            Azimuth::Known(deg) => Angle::degrees(deg)?,
            Azimuth::Components { east, north } => {
                let norm = east.square().add(&north.square()).sqrt()?;
                Angle {
                    sin: east.div(&norm)?,
                    cos: north.div(&norm)?,
                }
            }
        }
    };
    Ok((length, heading))
}

impl Problem for Side {
    const NAME: &'static str = "arc incidence";
    type Output = Ordering;
    fn evaluate<T: Endpoint>(&self, model: &Model<T>, _: Scale) -> Attempt<Ordering> {
        let (_, a) = direction(model, self.0, self.1)?;
        let (_, b) = direction(model, self.0, self.2)?;
        let cross = a.sin.mul(&b.cos).sub(&a.cos.mul(&b.sin));
        if cross.positive() {
            Ok(Ordering::Greater)
        } else if cross.negative() {
            Ok(Ordering::Less)
        } else if cross.is_zero()
            || (model.flattening == 0. && crate::sphere::coplanar([self.0, self.1, self.2]))
        {
            Ok(Ordering::Equal)
        } else {
            Err(Failure::Retry("side of a geodesic"))
        }
    }
}

impl Problem for Turn {
    const NAME: &'static str = "junction";
    type Output = bool;
    fn evaluate<T: Endpoint>(&self, model: &Model<T>, _: Scale) -> Attempt<bool> {
        let (_, r) = direction(model, self.0, self.1)?;
        let (_, a) = direction(model, self.0, self.2)?;
        let (_, b) = direction(model, self.0, self.3)?;
        // Orientation of three points on the unit heading circle. This
        // has no branch cut and admits opposite outgoing tangents.
        let det = a
            .cos
            .sub(&r.cos)
            .mul(&b.sin.sub(&r.sin))
            .sub(&a.sin.sub(&r.sin).mul(&b.cos.sub(&r.cos)));
        if !det.positive() && !det.negative() {
            return Err(Failure::Retry("cyclic order of incident tangents"));
        }
        Ok(det.positive())
    }
}

type Vector<T> = [I<T>; 3];

fn dot<T: Endpoint>(a: &Vector<T>, b: &Vector<T>) -> I<T> {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
}

fn coordinates<T: Endpoint>(model: &Model<T>, p: Point) -> Attempt<Vector<T>> {
    let (beta, _) = model.reduced_latitude(p.latitude)?;
    let lon = Angle::degrees(p.longitude)?;
    Ok([
        beta.cos.mul(&lon.cos),
        beta.cos.mul(&lon.sin),
        model.b.mul(&beta.sin),
    ])
}

struct Frame<'a, T> {
    length: I<T>,
    line: Line<'a, T>,
    lambda: Angle<T>,
    beta: Angle<T>,
    heading: Angle<T>,
    model: &'a Model<T>,
}

struct State<T> {
    p: Vector<T>,
    tangent: Vector<T>,
}

#[derive(Clone, Copy)]
enum Parameter {
    AuxiliaryArc,
    Distance,
}

// Only trial positions can use auxiliary radians. Root enclosure and
// split ordering always use physical distance.
struct Sample<T> {
    state: State<T>,
    station: I<T>,
    arc_speed: Option<I<T>>,
}

impl<T: Endpoint> Sample<T> {
    fn step(&self, trial: &I<T>, ds: &I<T>, length: &I<T>) -> Attempt<I<T>> {
        let (next, limit) = match &self.arc_speed {
            // ds/dσ > 0.979, hence the end is before 1.03 times length.
            Some(speed) => (trial.add(&ds.div(speed)?), length.times(1.03)),
            None => (trial.add(ds), length.clone()),
        };
        Ok(next.max(&I::from(0.)).min(&limit).center())
    }
}

impl<'a, T: Endpoint> Frame<'a, T> {
    fn new(model: &'a Model<T>, e: Segment) -> Attempt<Self> {
        let (length, heading) = direction(model, e.start, e.end)?;
        let (beta, _) = model.reduced_latitude(e.start.latitude)?;
        let lambda = Angle::degrees(e.start.longitude)?;
        let line = Line::new(model, &beta, &heading)?;
        Ok(Self {
            length,
            line,
            lambda,
            beta,
            heading,
            model,
        })
    }

    fn at(&self, s: &I<T>) -> Attempt<State<T>> {
        let (arc, drift) = self.line.advance(s)?;
        self.state(arc, drift)
    }

    fn sample(&self, parameter: Parameter, trial: &I<T>) -> Attempt<Sample<T>> {
        if let Parameter::Distance = parameter {
            return Ok(Sample {
                state: self.at(trial)?,
                station: trial.clone(),
                arc_speed: None,
            });
        }
        let sigma = trial;
        let arc = Angle::radians(sigma)?;
        let path = self.line.path(sigma, &arc)?;
        let station = self.model.b.mul(&path.integrals.i1);
        let speed = self.model.b.mul(&path.d2);
        let drift = self
            .model
            .f
            .mul(&self.line.sin_alpha0)
            .mul(&path.integrals.i3);
        Ok(Sample {
            state: self.state(arc, drift)?,
            station,
            arc_speed: Some(speed),
        })
    }

    // Rotate the auxiliary great circle through sigma, subtract the
    // longitude drift, then scale z by b. Differentiate in this frame
    // before dividing by ds/dsigma = w. No singularity at a pole.
    fn state(&self, arc: Angle<T>, drift: I<T>) -> Attempt<State<T>> {
        let u = Angle::radians(&drift)?;
        let c = self
            .lambda
            .cos
            .mul(&u.cos)
            .add(&self.lambda.sin.mul(&u.sin));
        let d = self
            .lambda
            .sin
            .mul(&u.cos)
            .sub(&self.lambda.cos.mul(&u.sin));
        let rotate = |x: &I<T>, y: &I<T>, z: &I<T>| {
            [
                c.mul(x).sub(&d.mul(y)),
                d.mul(x).add(&c.mul(y)),
                self.model.b.mul(z),
            ]
        };
        let (b, h) = (&self.beta, &self.heading);
        let position = |co: &I<T>, si: &I<T>| {
            let north = si.mul(&h.cos);
            (
                b.cos.mul(co).sub(&b.sin.mul(&north)),
                h.sin.mul(si),
                b.sin.mul(co).add(&b.cos.mul(&north)),
            )
        };
        let (x, y, z) = position(&arc.cos, &arc.sin);
        let (dx, dy, dz) = position(&arc.sin.neg(), &arc.cos);
        let e2 = self.model.f.mul(&I::from(2.).sub(&self.model.f));
        let w = self.model.b.square().add(&e2.mul(&z.square())).sqrt()?;
        let rate = e2.mul(&self.line.sin_alpha0).div(&I::from(1.).add(&w))?;
        let tangent = rotate(
            &dx.add(&y.mul(&rate)).div(&w)?,
            &dy.sub(&x.mul(&rate)).div(&w)?,
            &dz.div(&w)?,
        );
        Ok(State {
            p: rotate(&x, &y, &z),
            tangent,
        })
    }
}

impl Problem for Near {
    const NAME: &'static str = "point on segment";
    type Output = bool;
    fn evaluate<T: Endpoint>(&self, model: &Model<T>, _: Scale) -> Attempt<bool> {
        let e = Frame::new(model, self.0)?;
        let d = match (Shortest {
            start: self.0.start,
            end: self.1,
        })
        .solve(model)?
        {
            Inverse::Coincident => return Ok(true),
            Inverse::Multiple { length } | Inverse::Unique { length, .. } => length,
        };
        let tolerance = I::from(TAU);
        if e.length.add(&tolerance).below(&d) {
            return Ok(false);
        }
        if d.below(&tolerance) {
            return Ok(true);
        }
        // Any point within tolerance is within TAU of the clamped
        // station by the reverse triangle inequality. Bound the curve
        // by its tangent there, including at the two ends.
        let station = d.min(&e.length);
        let state = e.at(&station)?;
        let q = coordinates(model, self.1)?;
        let delta = std::array::from_fn(|i| q[i].sub(&state.p[i]));
        let along = dot(&delta, &state.tangent)
            .max(&station.neg())
            .min(&e.length.sub(&station))
            .max(&tolerance.neg())
            .min(&tolerance);
        let gap: Vector<T> = std::array::from_fn(|i| delta[i].sub(&along.mul(&state.tangent[i])));
        // Normal curvature < 1.05. The tangent remainder is < TAU².
        // For a chord <= TAU, mapping to the unit sphere gives an arc
        // shorter than 2 TAU, so a further 3 TAU² covers arc minus chord.
        let chord = dot(&gap, &gap).sqrt()?.widen(&tolerance.square().times(4.));
        if chord.below(&tolerance) {
            Ok(true)
        } else if tolerance.below(&chord) {
            Ok(false)
        } else {
            Err(Failure::Retry("distance to finite arc"))
        }
    }
}

fn determinant<T: Endpoint>(a: &Vector<T>, b: &Vector<T>, i: usize) -> I<T> {
    let (j, k) = ((i + 1) % 3, (i + 2) % 3);
    a[j].mul(&b[k]).sub(&a[k].mul(&b[j]))
}

// Solve in the two coordinates perpendicular to axis i. Every entry of
// each derivative column may vary by 1.05 * radius in this box.
fn correction<T: Endpoint>(
    a: &State<T>,
    b: &State<T>,
    i: usize,
    radius: f64,
) -> Attempt<[I<T>; 2]> {
    let scale = I::from(radius).times(1.05);
    let x = std::array::from_fn(|j| a.tangent[j].widen(&scale));
    let y = std::array::from_fn(|j| b.tangent[j].widen(&scale));
    let rhs = std::array::from_fn(|j| b.p[j].sub(&a.p[j]));
    let det = determinant(&x, &y, i);
    let sign = if det.negative() { -1. } else { 1. };
    let divide = |v: I<T>| v.times(sign).div(&det.times(sign));
    Ok([
        divide(determinant(&rhs, &y, i))?,
        divide(determinant(&rhs, &x, i))?,
    ])
}

// Compare the spherical approximation in Karney (2024c), Appendix A.
// Here the tangent great circles supply only a seed on long arcs.
// They cannot confirm a crossing or exclude a parameter range.
fn seed<T: Endpoint>(a: &State<T>, b: &State<T>) -> [f64; 2] {
    let normal = |v: &State<T>| -> [f64; 3] {
        std::array::from_fn(|i| determinant(&v.p, &v.tangent, i).midpoint())
    };
    let (x, y) = (normal(a), normal(b));
    let direction: [f64; 3] = std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        x[j] * y[k] - x[k] * y[j]
    });
    let projection = |v: &Vector<T>| (0..3).map(|j| v[j].midpoint() * direction[j]).sum::<f64>();
    let sign = (projection(&a.p) + projection(&b.p)).signum();
    [a, b].map(|state| (sign * projection(&state.tangent)).atan2(sign * projection(&state.p)))
}

impl<T: Endpoint> State<T> {
    fn project(&self, step: &I<T>, model: &Model<T>, pair: &Crossing) -> Attempt<Point> {
        let (a, b) = (pair.0, pair.1);
        if let Some(p) = a
            .equatorial_crossing(b)
            .or_else(|| b.equatorial_crossing(a))
        {
            return Ok(p);
        }
        let error = step.square().times(0.53);
        let [x, y, z]: Vector<T> =
            std::array::from_fn(|i| self.p[i].add(&step.mul(&self.tangent[i])).widen(&error));
        let lon = atan2_degrees(&y, &x)?;
        let lat = atan2_degrees(
            &z,
            &x.square().add(&y.square()).sqrt()?.mul(&model.b.square()),
        )?;
        // Ziv's rounding test (1991) for each constructed coordinate.
        let project = |v: I<T>| {
            let (lo, hi) = v.scaled_endpoints(0);
            if lo == hi {
                Ok(lo)
            } else {
                Err(Failure::Retry("rounded crossing coordinate"))
            }
        };
        let reflected = |longitude: bool| {
            let mirror = |p: Point| {
                Point::new(
                    if longitude { -p.longitude } else { p.longitude },
                    if longitude { p.latitude } else { -p.latitude },
                )
                .unwrap()
            };
            let (u, v) = (mirror(a.start), mirror(a.end));
            (u.same_position(b.start) && v.same_position(b.end))
                || (u.same_position(b.end) && v.same_position(b.start))
        };
        // Preserve exact coordinates fixed by meridians, the equator
        // and reflection symmetry. A narrow interval alone cannot
        // distinguish an exact zero from a tiny representable coordinate.
        let longitude = if let Some(x) = a.fixed_longitude(b).or_else(|| b.fixed_longitude(a)) {
            x
        } else if reflected(true) {
            if x.positive() {
                0.
            } else if x.negative() {
                -180.
            } else {
                return Err(Failure::Retry("reflection axis"));
            }
        } else {
            project(lon)?
        };
        let latitude = if [a, b]
            .iter()
            .any(|e| e.start.latitude == 0. && e.end.latitude == 0.)
            || reflected(false)
        {
            0.
        } else {
            project(lat)?
        };
        let point = Point::new(longitude, latitude).map_err(Failure::Error)?;
        if point.latitude.abs() == 90. {
            return Err(Failure::Retry("crossing rounds to a pole"));
        }
        Ok(point)
    }
}

impl Problem for Crossing {
    const NAME: &'static str = "geodesic intersection";
    type Output = (Point, bool);
    fn evaluate<T: Endpoint>(&self, model: &Model<T>, _: Scale) -> Attempt<Self::Output> {
        // A binary64 interval can certify a binary64 coordinate only
        // if its endpoints coincide. If one edge lies strictly in a
        // hemisphere, the crossing latitude cannot be fixed to zero
        // by symmetry. Start that projection with guard digits.
        if T::BITS == 53
            && [self.0, self.1].iter().any(|e| {
                let (a, b) = (e.start.latitude, e.end.latitude);
                (a > 0. && b > 0.) || (a < 0. && b < 0.)
            })
        {
            return Err(Failure::Retry("intersection coordinate rounding"));
        }
        if let Some(result) = self.symmetric(model) {
            return Ok(result);
        }
        self.root(model).map(|(point, _, left)| (point, left))
    }
}

/// The other parent is retained so that unresolved stations can be
/// reconstructed at higher precision, without reusing a rounded point.
#[derive(Clone, Copy)]
pub(crate) enum Cut {
    Vertex(Point),
    Transverse { point: Point, other: Segment },
}

impl Cut {
    pub(crate) fn point(self) -> Point {
        match self {
            Self::Vertex(p) | Self::Transverse { point: p, .. } => p,
        }
    }
    fn station<T: Endpoint>(self, model: &Model<T>, parent: Segment) -> Attempt<I<T>> {
        match self {
            Self::Vertex(p) => Ok(direction(model, parent.start, p)?.0),
            Self::Transverse { other, .. } => Ok(Crossing(parent, other).root(model)?.1),
        }
    }
}

pub(crate) struct CutOrder(pub Segment, pub Cut, pub Cut);
impl Problem for CutOrder {
    const NAME: &'static str = "overlay split";
    type Output = Ordering;
    fn evaluate<T: Endpoint>(&self, model: &Model<T>, _: Scale) -> Attempt<Ordering> {
        let a = self.1.station(model, self.0)?;
        let b = self.2.station(model, self.0)?;
        if a.below(&b) {
            Ok(Ordering::Less)
        } else if b.below(&a) {
            Ok(Ordering::Greater)
        } else {
            Err(Failure::Retry("order of distinct parent stations"))
        }
    }
}

impl Crossing {
    // Contact has already proved a transverse interior crossing. When
    // reflection in a meridian swaps the other segment's endpoints,
    // uniqueness places its latitude extremum on that meridian.
    fn symmetric<T: Endpoint>(&self, model: &Model<T>) -> Option<(Point, bool)> {
        let (g, meridian, graph_first) = if self.0.start.longitude == self.0.end.longitude {
            (self.1, self.0, false)
        } else {
            (self.0, self.1, true)
        };
        let latitude = g.start.latitude;
        let longitude = meridian.start.longitude;
        if latitude != g.end.latitude || longitude != meridian.end.longitude {
            return None;
        }
        let half = longitude_delta(g.start.longitude, longitude);
        if half.high == 0.
            || half.high.abs() > 89.
            || half != longitude_delta(longitude, g.end.longitude)
        {
            return None;
        }
        let north = meridian.start.latitude < meridian.end.latitude;
        let meridian_goes_left = (half.high > 0.) == north;
        let left = meridian_goes_left == graph_first;
        if latitude == 0. {
            return Some((
                Point {
                    longitude,
                    latitude,
                },
                left,
            ));
        }

        // Clairaut gives cos β_max = cos β₁ |sin α₁|. Compute the
        // complementary sine directly for nearly equatorial crossings.
        let (_, h) = direction(model, g.start, g.end).ok()?;
        let (beta, _) = model.reduced_latitude(latitude).ok()?;
        let y = beta
            .sin
            .square()
            .add(&beta.cos.mul(&h.cos).square())
            .sqrt()
            .ok()?;
        let x = beta.cos.mul(&h.sin.abs()).mul(&model.b);
        let (lo, hi) = atan2_degrees(&y, &x).ok()?.scaled_endpoints(0);
        (lo == hi && lo < 90.).then_some((
            Point {
                longitude,
                latitude: lo.copysign(latitude),
            },
            left,
        ))
    }

    fn root<T: Endpoint>(&self, model: &Model<T>) -> Attempt<(Point, I<T>, bool)> {
        let a = Frame::new(model, self.0)?;
        let b = Frame::new(model, self.1)?;
        // Very shallow crossings and roots near an endpoint can
        // converge from only one of the two sets of trial stations.
        match self.iterate(&a, &b, Parameter::AuxiliaryArc) {
            Err(Failure::Retry(_)) => self.iterate(&a, &b, Parameter::Distance),
            result => result,
        }
    }

    fn iterate<T: Endpoint>(
        &self,
        a: &Frame<T>,
        b: &Frame<T>,
        parameter: Parameter,
    ) -> Attempt<(Point, I<T>, bool)> {
        let mut s = a.length.over(2).center();
        let mut t = b.length.over(2).center();
        for iteration in 0..18 {
            let p = a.sample(parameter, &s)?;
            let q = b.sample(parameter, &t)?;
            let (u, v) = (&p.state, &q.state);
            if iteration == 0 && a.length.midpoint().max(b.length.midpoint()) > 0.25 {
                let [ds, dt] = seed(u, v);
                s = p.step(&s, &I::from(ds), &a.length)?;
                t = q.step(&t, &I::from(dt), &b.length)?;
                continue;
            }
            let axis = (0..3)
                .max_by(|&i, &j| {
                    let size = |k| determinant(&u.tangent, &v.tangent, k).midpoint().abs();
                    size(i).total_cmp(&size(j))
                })
                .unwrap();
            let [ds, dt] = correction(u, v, axis, 0.)?;
            let radius = (4. * ds.abs().midpoint().max(dt.abs().midpoint()))
                .max(libm::scalbn(1., 2 - T::BITS as i32));
            if radius < 1e-6 {
                // Interval Newton inclusion (Moore et al., 2009, ch. 8)
                // on both original distance parameters.
                // Same sign of the dropped coordinate makes this chart
                // injective on the two surface patches.
                let r = I::from(radius);
                let x = u.p[axis].widen(&r);
                let y = v.p[axis].widen(&r);
                if x.mul(&y).positive() {
                    if let Ok([dx, dy]) = correction(u, v, axis, radius) {
                        let interior = |p: &I<T>, d: &I<T>, len: &I<T>| {
                            let value = p.add(d);
                            d.abs().below(&r) && value.positive() && value.below(len)
                        };
                        if interior(&p.station, &dx, &a.length)
                            && interior(&q.station, &dy, &b.length)
                        {
                            match u.project(&dx, a.model, self) {
                                Ok(point) => {
                                    // The interval Jacobian is nonsingular throughout
                                    // this box. Its sign and the chart hemisphere give
                                    // the side the second arc enters at the crossing.
                                    let det = determinant(&u.tangent, &v.tangent, axis);
                                    return Ok((
                                        point,
                                        p.station.add(&dx),
                                        det.positive() == x.positive(),
                                    ));
                                }
                                Err(e) if radius < 1e-60 => return Err(e),
                                _ => (),
                            }
                        }
                    }
                }
            }
            let next_s = p.step(&s, &ds, &a.length)?;
            let next_t = q.step(&t, &dt, &b.length)?;
            if s.encloses(&next_s) && t.encloses(&next_t) {
                break;
            }
            s = next_s;
            t = next_t;
        }
        Err(Failure::Retry("interior crossing enclosure"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Spheroid, segment::Contact};

    #[test]
    fn shallow_crossing_can_require_distance_parameterisation() {
        let s = Spheroid::new(1., -0.02).unwrap();
        let p = |x, y| Point::new(x, y).unwrap();
        let a = s
            .segment(
                p(-18.657809437077645, 3.788505758630373),
                p(117.4487666480616, 38.76370938045958),
            )
            .unwrap();
        let b = s
            .segment(
                p(-17.26880182430699, 5.4073596268377315),
                p(117.1713703611585, 38.91008826274409),
            )
            .unwrap();
        assert!(matches!(a.contact(&s, b), Ok(Contact::Crossing)));
        let point = p(113.1107504074225, 40.92024944715036);
        assert_eq!(s.solve(Crossing(a, b)), Ok((point, false)));
        assert_eq!(s.solve(Crossing(b, a)), Ok((point, true)));
    }
}
