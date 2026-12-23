//! Decide the side before rounding a directed sum. An inconclusive sign
//! requires a replay of all boundaries, including holes.
use crate::geodesic::{Anchor, FirstPrecision, Model, Problem, ShortArea};
use crate::numeric::{
    Angle, Attempt, Double, Endpoint, Failure, Interval, Scale, Series, Sum, longitude_delta,
};
use crate::{AreaError, Orientation, Ring};

pub(crate) struct SurfaceArea(pub(crate) AreaError);

impl Problem for SurfaceArea {
    const NAME: &'static str = "surface area";
    type Output = f64;

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<f64> {
        let total = model.surface();
        scale.area(&total, &total, self.0)
    }
}

pub(crate) enum Area<'a> {
    Signed(&'a Ring, AreaError),
    Selected(&'a [Ring], AreaError),
}

impl Problem for Area<'_> {
    const NAME: &'static str = "directed area";
    type Output = f64;

    fn first(&self, flattening: f64, scale: Scale) -> FirstPrecision {
        let (rings, limit) = self.inputs();
        if flattening == 0. || !scale.strict_area(limit) {
            return FirstPrecision::Binary64;
        }
        // Centring can put the entire sum well inside an absolute cap,
        // even when the cap is small compared with the squared radius.
        if matches!(limit, AreaError::Absolute(_))
            && rings.iter().all(|r| chart_origin(r).is_some())
        {
            return FirstPrecision::Binary64;
        }
        // Oblique edges within one open hemisphere often give large
        // cancelling terms. Leave meridians, repeated parallel wedges
        // and equator crossings eligible for the cheaper first pass.
        if rings.iter().flat_map(Ring::pairs).any(|(a, b)| {
            let same_side =
                (a.latitude > 0. && b.latitude > 0.) || (a.latitude < 0. && b.latitude < 0.);
            same_side
                && a.latitude != b.latitude
                && a.longitude != b.longitude
                && a.latitude.abs() != 90.
                && b.latitude.abs() != 90.
                && !longitude_delta(a.longitude, b.longitude).opposite()
        }) {
            FirstPrecision::Double
        } else {
            FirstPrecision::Binary64
        }
    }

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<f64> {
        self.measure(model, scale, Series::Compensated)
    }

    fn continental(&self, model: &Model<f64>, scale: Scale) -> Option<f64> {
        let (rings, limit) = self.inputs();
        let AreaError::Relative(fraction) = limit else {
            return None;
        };
        if fraction < 1e-10 {
            return None;
        }
        let selected = matches!(self, Self::Selected(..));
        let raw = model.relaxed_area(rings, fraction, selected)?;
        let area = Directed::new(raw, model.surface()).ok()?;
        // The general solver handles ambiguous halves and large sides.
        if (selected && area.raw.negative()) || !area.raw.abs().below(&area.total.over(2)) {
            return None;
        }
        let value = if selected {
            area.selected().ok()?
        } else {
            area.raw
        };
        scale.area(&value, &area.total, limit).ok()
    }

    fn recover(
        &self,
        binary: &Model<f64>,
        model: &Model<Double>,
        scale: Scale,
        _: &'static str,
    ) -> Attempt<f64> {
        // Interval series can enclose a longitude root or a cancelling
        // sum more tightly. Try both floating-point precisions before
        // the fixed-point grid loses a tiny longitude or latitude gap.
        match self.measure(binary, scale, Series::Interval) {
            Err(Failure::Retry(_)) => self.measure(model, scale, Series::Interval),
            result => result,
        }
    }
}

impl Area<'_> {
    fn inputs(&self) -> (&[Ring], AreaError) {
        match self {
            Area::Signed(ring, limit) => (std::slice::from_ref(ring), *limit),
            Area::Selected(rings, limit) => (rings, *limit),
        }
    }

    fn measure<T: Endpoint>(&self, model: &Model<T>, scale: Scale, series: Series) -> Attempt<f64> {
        let (rings, limit) = self.inputs();
        Directed::integrate(model, rings, Integration::Measure(series), |area| {
            let value = match self {
                Area::Signed(ring, _) => area.signed(model, ring, series)?,
                Area::Selected(..) => area.selected()?,
            };
            scale.area(&value, &area.total, limit)
        })
    }
}

pub(crate) struct RingOrientation<'a>(pub(crate) &'a Ring);

impl Problem for RingOrientation<'_> {
    const NAME: &'static str = "orientation";
    type Output = Orientation;

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, _: Scale) -> Attempt<Orientation> {
        // Orientation is a geometric predicate, independent of measurement shortcuts.
        let area = Directed::integrate(
            model,
            std::slice::from_ref(self.0),
            Integration::Orientation,
            Ok,
        )?;
        let half = area.total.over(2);
        let difference = area.raw.abs().sub(&half);
        let gap = difference.abs();
        let tolerance = half.times(8.0 * f64::EPSILON);
        if gap.below(&tolerance) {
            Ok(Orientation::Hemisphere)
        } else if tolerance.below(&gap) {
            // Outside the band the smaller side is already known.
            // Taking the complement reverses the sign of the raw sum.
            Ok(if area.raw.positive() == difference.negative() {
                Orientation::CounterClockwise
            } else {
                Orientation::Clockwise
            })
        } else {
            Err(Failure::Retry("hemisphere threshold"))
        }
    }
}

// Choose the same chart for every rotation and reversal, including
// across the date line. Even the diagonal spans less than 1e-5 radians.
fn chart_origin(ring: &Ring) -> Option<f64> {
    let mut south = ring[0].latitude;
    let mut north = south;
    let mut west = ring[0].longitude;
    let mut east = west;
    for p in ring {
        south = south.min(p.latitude);
        north = north.max(p.latitude);
        if p.latitude.abs() > ShortArea::DIRECT_MAX_LATITUDE
            || north - south > ShortArea::DIRECT_SPAN
        {
            return None;
        }
        let dx = longitude_delta(west, p.longitude).high;
        if dx < 0. {
            west = p.longitude;
        } else if longitude_delta(east, p.longitude).high > 0. {
            east = p.longitude;
        }
        if dx.abs() > ShortArea::DIRECT_SPAN
            || longitude_delta(west, east).high > ShortArea::DIRECT_SPAN
        {
            return None;
        }
    }
    Some(south)
}

// Each ring has zero longitude winding, so its primitive may be
// centred independently. Accumulate all rings before testing.
fn short_area<T: Endpoint>(model: &Model<T>, rings: &[Ring]) -> Option<Interval<T>> {
    type I<T> = Interval<T>;
    let e = model.f.mul(&I::from(2.).sub(&model.f));
    let b2 = model.b.square();
    let one = I::from(1.);
    let density =
        |u: &I<T>| -> Option<I<T>> { b2.div(&one.sub(&e.mul(&u.square())).square()).ok() };
    let mut sum = Sum::new();
    for ring in rings {
        let anchor = chart_origin(ring)?;
        let origin = Angle::<T>::degrees(anchor).ok()?;
        let v = &origin.sin;
        let g0 = density(v)?;
        let point = |lat: f64| -> Option<(I<T>, I<T>)> {
            if lat == anchor {
                return Some((v.clone(), I::from(0.)));
            }
            let d = Angle::<T>::difference(longitude_delta(anchor, lat)).ok()?;
            let du = d
                .sin
                .mul(&origin.cos.sub(&v.mul(&d.sin).div(&one.add(&d.cos)).ok()?));
            let u = v.add(&du);
            let gm = density(&v.add(&u).over(2))?;
            let g1 = density(&u)?;
            // H'(u)=(1-f)^2/(1-e²u²)^2. Simpson's mean remainder
            // is below |du|^4 / 1000 over the full flattening range.
            let mean = g0
                .add(&gm.times(4.))
                .add(&g1)
                .over(6)
                .widen(&du.square().square().over(1000));
            Some((u, du.mul(&mean)))
        };
        let (mut u, mut h) = point(ring[0].latitude)?;
        for (a, b) in ring.pairs() {
            let (z, k) = if b.latitude == a.latitude {
                (u.clone(), h.clone())
            } else {
                point(b.latitude)?
            };
            let delta = longitude_delta(a.longitude, b.longitude);
            if delta.high != 0. {
                let l = delta.radians::<T>();
                let ll = l.square();
                let xx = longitude_delta(a.latitude, b.latitude)
                    .radians::<T>()
                    .square();
                let m = u.add(&z).over(2);
                let m2 = m.square();
                let d = one.sub(&e.mul(&m2));
                let pp = one.sub(&m2).div(&d).ok()?;
                let mm = b2.square().div(&d.square().mul(&d)).ok()?;
                // At fixed longitude speed L, H'' = -u[(P L)²+3(M φ')²].
                let bend = m.mul(&pp.mul(&ll).add(&mm.mul(&xx).times(3.))).over(12);
                let mean = h
                    .add(&k)
                    .over(2)
                    .add(&bend)
                    .widen(&ll.add(&xx).square().times(4.));
                sum.push(&l.mul(&mean).neg());
            }
            (u, h) = (z, k);
        }
    }
    Some(sum.finish())
}

#[derive(Clone, Copy)]
enum Integration {
    Measure(Series),
    Orientation,
}

/// A complete boundary sum known to lie strictly inside (-S, 0) or (0, S).
/// Only after establishing this invariant may we choose a complement.
struct Directed<T> {
    raw: Interval<T>,
    total: Interval<T>,
}

impl<T: Endpoint> Directed<T> {
    fn integrate<R>(
        model: &Model<T>,
        rings: &[Ring],
        purpose: Integration,
        finish: impl Fn(Self) -> Attempt<R>,
    ) -> Attempt<R> {
        debug_assert!(!rings.is_empty());
        let series = match purpose {
            Integration::Measure(series) => series,
            Integration::Orientation => Series::Interval,
        };
        // Test a complete short sum through the same side selection and
        // output rounding as the general integral. In double-double,
        // remove the short rule's geometric remainder before widening.
        let short = |raw: Interval<T>, total| {
            if matches!(purpose, Integration::Orientation) {
                // Keep the predicate independent of measurement tolerances.
                if raw.accepts(raw.midpoint(), 0., 12. * f64::EPSILON) {
                    return Some(Self::new(raw, total).and_then(&finish));
                }
                return (T::BITS == 53).then_some(Err(Failure::Retry("short boundary accuracy")));
            }
            match Self::new(raw, total).and_then(&finish) {
                Err(Failure::Retry(_)) if T::BITS == 100 => None,
                result => Some(result),
            }
        };
        if T::BITS <= 100 {
            if let Some(raw) = short_area(model, rings) {
                if let Some(result) = short(raw, model.surface()) {
                    return result;
                }
            }
        }
        if model.flattening == 0. {
            // The spherical triangle fan is especially well conditioned
            // for local polygons. A singular fan can use the line integral.
            if let Ok(raw) = crate::sphere::solid_angle::<T>(rings) {
                let total = Interval::pi().times(4.);
                let half = total.over(2);
                // On an exact half the fan's arbitrary anchor determines
                // the sign. Use the same pole convention as on spheroids
                // so cycling or reversing the vertices cannot move it.
                if raw.abs().below(&half) || half.below(&raw.abs()) {
                    return Self::new(raw, total).and_then(finish);
                }
            }
        }
        let anchor = if rings.iter().flatten().all(|p| p.latitude < 0.) {
            Anchor::South
        } else {
            Anchor::North
        };
        if T::BITS <= 100 && model.flattening != 0. && ShortArea::applies(rings, series) {
            if T::BITS == 53 && matches!(purpose, Integration::Orientation) {
                return Err(Failure::Retry("unshifted short edge accumulation"));
            }
            if let Some(rule) = model.short_edges() {
                let (raw, total) = model.anchored_area(rings, anchor, series, Some(rule))?;
                if let Some(result) = short(raw, total) {
                    return result;
                }
            }
        }
        let (raw, total) = model.anchored_area(rings, anchor, series, None)?;
        Self::new(raw, total).and_then(finish)
    }

    fn new(mut raw: Interval<T>, total: Interval<T>) -> Attempt<Self> {
        // At an anchor singularity a pole crossing can contribute a
        // whole surface. The midpoint only proposes the integer.
        if !raw.abs().below(&total) {
            let turns = (raw.midpoint() / total.midpoint()).round();
            raw = raw.sub(&total.times(turns));
        }
        if !raw.positive() && !raw.negative() {
            return Err(Failure::Retry("sign of the directed boundary sum"));
        }
        if !raw.abs().below(&total) {
            return Err(Failure::Retry("whole surface boundary"));
        }
        Ok(Self { raw, total })
    }

    fn selected(&self) -> Attempt<Interval<T>> {
        let (selected, excluded) = if self.raw.negative() {
            (self.raw.add(&self.total), self.raw.neg())
        } else {
            (self.raw.clone(), self.total.sub(&self.raw))
        };
        // Preserve relative accuracy on the small side even when
        // returning the almost-full side.
        if !excluded.accepts(excluded.midpoint(), 0., 16. * f64::EPSILON) {
            return Err(Failure::Retry("area of the excluded side"));
        }
        Ok(selected)
    }

    fn signed(&self, model: &Model<T>, ring: &Ring, series: Series) -> Attempt<Interval<T>> {
        let magnitude = self.raw.abs();
        let half = self.total.over(2);
        if magnitude.below(&half) {
            return Ok(self.raw.clone());
        }
        if half.below(&magnitude) {
            return Ok(if self.raw.negative() {
                self.raw.add(&self.total)
            } else {
                self.raw.sub(&self.total)
            });
        }
        let difference = model.half_difference(ring, &self.total, series)?;
        if difference.negative() {
            Ok(difference.add(&half))
        } else if difference.positive() {
            Ok(difference.sub(&half))
        } else if difference.is_zero()
            || (T::BITS == 256 && model.flattening == 0. && great_circle(ring))
        {
            // Only proven equal halves use the common polar sign.
            Ok(if self.raw.positive() {
                half
            } else {
                half.neg()
            })
        } else {
            Err(Failure::Retry("smaller side of the boundary"))
        }
    }
}

// A simple closed chain of unique shortest arcs in one plane through
// the sphere's centre must traverse the entire great circle once.
fn great_circle(ring: &Ring) -> bool {
    ring[2..]
        .iter()
        .all(|&p| crate::sphere::coplanar([ring[0], ring[1], p]))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate as skarn;
    use crate::{
        Error, Spheroid,
        numeric::{Budget, Fixed, Sum},
        polar,
    };
    include!("../tests/support/polar.rs");

    #[test]
    fn first_precision_depends_on_the_chart_and_edge_geometry() {
        use FirstPrecision::{Binary64, Double};
        let triangle =
            |a, b, c| Ring::new([a, b, c].map(|(x, y)| crate::Point::new(x, y).unwrap())).unwrap();
        let first = |ring: &Ring, limit| Area::Signed(ring, limit).first(0.02, Scale::new(1.));
        let strict = AreaError::default();
        let oblique = triangle((0., 10.), (45., 20.), (5., 60.));
        assert_eq!(first(&oblique, strict), Double);
        assert_eq!(first(&oblique.reversed(), strict), Double);
        assert_eq!(
            Area::Signed(&oblique, strict).first(0., Scale::new(1.)),
            Binary64
        );
        for r in [
            triangle((0., 10.), (90., 10.), (0., 90.)),
            triangle((0., 80.), (120., 80.), (-120., 80.)),
            triangle((0., 0.), (120., -1e-10), (-120., 0.)),
            triangle((0., 20.), (180., 30.), (90., -10.)),
        ] {
            assert_eq!(first(&r, strict), Binary64);
        }

        let cap = AreaError::Absolute(crate::AreaUnits::new(f64::EPSILON).unwrap());
        let span = ShortArea::DIRECT_SPAN;
        let small = |dx| triangle((0., 10.), (dx, 10.0001), (0., 10.0002));
        assert_eq!(first(&small(span), cap), Binary64);
        assert_eq!(
            first(&small(f64::from_bits(span.to_bits() + 1)), cap),
            Double
        );
        assert_eq!(first(&small(span), strict), Double);
    }

    #[test]
    fn insufficient_precision_retries_the_whole_band() {
        let s = Spheroid::wgs84();
        let [_, _, outer, _, inner, _] = caps();
        let rings = [outer, inner.reversed()];
        let run = |limit| {
            s.0.models.solve(
                Scale::new(s.equatorial_radius()),
                Area::Selected(&rings, s.default_area_error()),
                limit,
            )
        };
        assert!(matches!(
            run(Budget::Binary64),
            Err(Error::InsufficientPrecision {
                operation: "directed area",
                ..
            })
        ));
        let area = run(Budget::Wide).unwrap();
        assert!((area - 0.0258835562014306).abs() < 1e-16);
    }

    #[test]
    fn a_sum_straddling_zero_cannot_select_a_complement() {
        let raw = Interval::<f64>::from(0.0).widen(&Interval::from(1e-19));
        let total = Model::<f64>::new(0.).surface();
        assert!(matches!(Directed::new(raw, total), Err(Failure::Retry(_))));
    }

    type Wide = Fixed<128>;

    fn agree(a: &Interval<Wide>, b: &Interval<Wide>) {
        assert!(
            !a.below(b) && !b.below(a),
            "{} vs {}",
            a.midpoint(),
            b.midpoint()
        );
        assert!(a.sub(b).abs().below(&Interval::from(1e-26)));
    }

    fn selected(model: &Model<Wide>, rings: &[Ring], anchor: Anchor) -> Interval<Wide> {
        let (raw, total) = model
            .anchored_area(rings, anchor, Series::Interval, None)
            .unwrap();
        Directed::new(raw, total).unwrap().selected().unwrap()
    }

    #[test]
    fn either_anchor_encloses_the_independent_polar_integral() {
        let [_, _, outer, _, inner, _] = caps();
        for f in [-0.02, 0., Spheroid::wgs84().flattening(), 0.02] {
            let model = Model::<Wide>::new(f);
            for sign in [1., -1.] {
                let reflect = |r: &Ring| {
                    let points = r
                        .iter()
                        .map(|p| Point::new(p.longitude(), sign * p.latitude()).unwrap())
                        .collect::<Vec<_>>();
                    let r = Ring::new(points).unwrap();
                    if sign < 0. { r.reversed() } else { r }
                };
                let rings = [reflect(&outer), reflect(&inner).reversed()];
                let mut reference = Sum::new();
                for r in &rings {
                    assert!(polar::supports(r));
                    polar::accumulate(&mut reference, r, f).unwrap();
                }
                let expected = reference.finish();
                for anchor in [Anchor::North, Anchor::South] {
                    agree(&selected(&model, &rings, anchor), &expected);
                }
            }
        }
    }

    #[test]
    fn either_anchor_encloses_the_spherical_triangle_fan() {
        let model = Model::<Wide>::new(0.);
        for coords in [
            [(0., 0.), (90., 0.), (15., 90.)],
            [(164., -30.), (-170., -24.), (-155., 45.)],
            [(30., 80.), (-150., 85.), (170., -22.)],
            [(10., 85.), (130., 87.), (-110., 86.)],
        ] {
            let r = Ring::new(coords.map(|(lon, lat)| Point::new(lon, lat).unwrap())).unwrap();
            for ring in [r.reversed(), r] {
                let rings = &[ring];
                let fan = crate::sphere::solid_angle::<Wide>(rings).unwrap();
                let expected = Directed::new(fan, Interval::pi().times(4.))
                    .unwrap()
                    .selected()
                    .unwrap();
                for anchor in [Anchor::North, Anchor::South] {
                    agree(&selected(&model, rings, anchor), &expected);
                }
            }
        }
    }

    #[test]
    fn subdividing_a_geodesic_preserves_the_enclosed_area() {
        let a = Point::new(-30., -20.).unwrap();
        let b = Point::new(30., 20.).unwrap();
        let c = Point::new(-35., 60.).unwrap();
        let middle = Point::new(0., 0.).unwrap();
        let original = [Ring::new([a, b, c]).unwrap()];
        let split = [Ring::new([a, middle, b, c]).unwrap()];
        for f in [0., -0.02, Spheroid::wgs84().flattening(), 0.02] {
            let model = Model::<Wide>::new(f);
            agree(
                &selected(&model, &original, Anchor::North),
                &selected(&model, &split, Anchor::South),
            );
        }
    }

    #[test]
    fn cancellation_at_a_whole_surface_cannot_escape_as_an_area() {
        let total = Model::<Wide>::new(-0.02).surface();
        for turns in [-2., -1., 0., 1., 2.] {
            let raw = total.times(turns).widen(&Interval::from(1e-32));
            assert!(matches!(
                Directed::new(raw, total.clone()),
                Err(Failure::Retry(_))
            ));
        }
        // Force exhaustion by bypassing topology with cancelling boundaries.
        let ring = Ring::new(
            [(0., 1.), (2., 10.), (5., 1.)].map(|(lon, lat)| Point::new(lon, lat).unwrap()),
        )
        .unwrap();
        let rings = [ring.reversed(), ring];
        let s = Spheroid::wgs84();
        assert!(matches!(
            s.solve(Area::Selected(&rings, s.default_area_error())),
            Err(Error::InsufficientPrecision { .. })
        ));
    }
}
