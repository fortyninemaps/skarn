//! Decide the side before rounding a directed sum. An inconclusive sign
//! requires a replay of all boundaries, including holes.
use crate::geodesic::{Anchor, Model, Problem};
use crate::numeric::{Attempt, Endpoint, Failure, Interval, Scale};
use crate::{Orientation, Ring};

pub(crate) struct SurfaceArea;

impl Problem for SurfaceArea {
    const NAME: &'static str = "surface area";
    type Output = f64;

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<f64> {
        let total = model.surface()?;
        scale.area(&total, &total)
    }
}

pub(crate) enum Area<'a> {
    Signed(&'a Ring),
    Selected(&'a [Ring]),
}

impl Problem for Area<'_> {
    const NAME: &'static str = "directed area";
    type Output = f64;

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, scale: Scale) -> Attempt<f64> {
        match self {
            Area::Signed(ring) => {
                let area = Directed::integrate(model, std::slice::from_ref(ring))?;
                scale.area(&area.signed()?, &area.total)
            }
            Area::Selected(rings) => {
                let area = Directed::integrate(model, rings)?;
                scale.area(&area.selected()?, &area.total)
            }
        }
    }
}

pub(crate) struct RingOrientation<'a>(pub(crate) &'a Ring);

impl Problem for RingOrientation<'_> {
    const NAME: &'static str = "orientation";
    type Output = Orientation;

    fn evaluate<T: Endpoint>(&self, model: &Model<T>, _: Scale) -> Attempt<Orientation> {
        let area = Directed::integrate(model, std::slice::from_ref(self.0))?;
        let half = area.total.over(2);
        let gap = area.raw.abs().sub(&half).abs();
        let tolerance = half.times(8.0 * f64::EPSILON);
        if gap.below(&tolerance) {
            Ok(Orientation::Hemisphere)
        } else if tolerance.below(&gap) {
            Ok(if area.signed()?.positive() {
                Orientation::CounterClockwise
            } else {
                Orientation::Clockwise
            })
        } else {
            Err(Failure::Retry("hemisphere threshold"))
        }
    }
}

/// A complete boundary sum known to lie strictly inside (-S, 0) or (0, S).
/// Only after establishing this invariant may we choose a complement.
struct Directed<T> {
    raw: Interval<T>,
    total: Interval<T>,
}

impl<T: Endpoint> Directed<T> {
    fn integrate(model: &Model<T>, rings: &[Ring]) -> Attempt<Self> {
        debug_assert!(!rings.is_empty());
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
                    return Self::new(raw, total);
                }
            }
        }
        let anchor = if rings.iter().flatten().all(|p| p.latitude < 0.) {
            Anchor::South
        } else {
            Anchor::North
        };
        let (raw, total) = model.anchored_area(rings, anchor)?;
        Self::new(raw, total)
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

    fn signed(&self) -> Attempt<Interval<T>> {
        let magnitude = self.raw.abs();
        let half = self.total.over(2);
        if magnitude.below(&half) {
            Ok(self.raw.clone())
        } else if half.below(&magnitude) {
            Ok(if self.raw.negative() {
                self.raw.add(&self.total)
            } else {
                self.raw.sub(&self.total)
            })
        } else if T::BITS == 256
            && magnitude
                .sub(&half)
                .abs()
                .below(&half.times(8. * f64::EPSILON))
        {
            // Only use the equal-halves convention after all retries.
            // An orientation inside the band can still have a smaller side.
            Ok(self.raw.clone())
        } else {
            Err(Failure::Retry("smaller side of the boundary"))
        }
    }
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
    fn insufficient_precision_retries_the_whole_band() {
        let s = Spheroid::wgs84();
        let [_, _, outer, _, inner, _] = caps();
        let rings = [outer, inner.reversed()];
        let run = |limit| {
            s.0.models.solve(
                Scale::new(s.equatorial_radius()),
                Area::Selected(&rings),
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
        let total = Model::<f64>::new(0.).surface().unwrap();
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
        let (raw, total) = model.anchored_area(rings, anchor).unwrap();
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
        let total = Model::<Wide>::new(-0.02).surface().unwrap();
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
            s.solve(Area::Selected(&rings)),
            Err(Error::InsufficientPrecision { .. })
        ));
    }
}
