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

    // Rotate the auxiliary great circle through sigma, subtract the
    // longitude drift, then scale z by b. Differentiate in this frame
    // before dividing by ds/dsigma = w. No singularity at a pole.
    fn at(&self, s: &I<T>) -> Attempt<State<T>> {
        let (arc, drift) = self.line.advance(s)?;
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

// A great-circle tangent intersection supplies a seed on long arcs.
// It has no role in accepting a crossing or excluding a parameter range.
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
    fn root<T: Endpoint>(&self, model: &Model<T>) -> Attempt<(Point, I<T>, bool)> {
        let a = Frame::new(model, self.0)?;
        let b = Frame::new(model, self.1)?;
        let mut s = a.length.over(2).center();
        let mut t = b.length.over(2).center();
        for iteration in 0..18 {
            let (u, v) = (a.at(&s)?, b.at(&t)?);
            if iteration == 0 && a.length.midpoint().max(b.length.midpoint()) > 0.25 {
                let [ds, dt] = seed(&u, &v);
                s = s
                    .add(&I::from(ds))
                    .max(&I::from(0.))
                    .min(&a.length)
                    .center();
                t = t
                    .add(&I::from(dt))
                    .max(&I::from(0.))
                    .min(&b.length)
                    .center();
                continue;
            }
            let axis = (0..3)
                .max_by(|&i, &j| {
                    let size = |k| determinant(&u.tangent, &v.tangent, k).midpoint().abs();
                    size(i).total_cmp(&size(j))
                })
                .unwrap();
            let [ds, dt] = correction(&u, &v, axis, 0.)?;
            let radius = (4. * ds.abs().midpoint().max(dt.abs().midpoint()))
                .max(libm::scalbn(1., 2 - T::BITS as i32));
            if radius < 1e-6 {
                // Interval Newton inclusion on both original parameters.
                // Same sign of the dropped coordinate makes this chart
                // injective on the two surface patches.
                let r = I::from(radius);
                let x = u.p[axis].widen(&r);
                let y = v.p[axis].widen(&r);
                if x.mul(&y).positive() {
                    if let Ok([dx, dy]) = correction(&u, &v, axis, radius) {
                        let interior = |p: &I<T>, d: &I<T>, len: &I<T>| {
                            let value = p.add(d);
                            d.abs().below(&r) && value.positive() && value.below(len)
                        };
                        if interior(&s, &dx, &a.length) && interior(&t, &dy, &b.length) {
                            match u.project(&dx, model, self) {
                                Ok(p) => {
                                    // The interval Jacobian is nonsingular throughout
                                    // this box. Its sign and the chart hemisphere give
                                    // the side the second arc enters at the crossing.
                                    let det = determinant(&u.tangent, &v.tangent, axis);
                                    return Ok((p, s.add(&dx), det.positive() == x.positive()));
                                }
                                Err(e) if radius < 1e-60 => return Err(e),
                                _ => (),
                            }
                        }
                    }
                }
            }
            let next_s = s.add(&ds).max(&I::from(0.)).min(&a.length).center();
            let next_t = t.add(&dt).max(&I::from(0.)).min(&b.length).center();
            if s.encloses(&next_s) && t.encloses(&next_t) {
                break;
            }
            s = next_s;
            t = next_t;
        }
        Err(Failure::Retry("interior crossing enclosure"))
    }
}
