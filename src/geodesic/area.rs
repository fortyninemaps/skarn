//! Integrate the authalic area form along an auxiliary-sphere arc.
//! Danielsen (1989) and Karney (2013), eqs. (58)–(61), separate the
//! spherical excess from the ellipsoidal correction. See docs/math.md for
//! Skarn's power moments and remainder bounds. Areas are in units of a².
use super::{Azimuth, Inverse, Model, ShortArea, Shortest};
use crate::numeric::{
    Attempt, Degrees, Endpoint, Failure, Interval as I, Series, Sum, longitude_delta,
};
use crate::{Error, Point, Ring};
use std::collections::BTreeMap;
use std::sync::OnceLock;

/// With z = sin(beta), w² = 1 - e²(1 - z²) and H' = w, expand
/// G(z²) = w H(z)/z. Its divided difference at 1 is regular at both
/// poles, unlike the two individual longitude integrals.
pub(super) struct Authalic<T> {
    h1: I<T>,
    correction: Vec<I<T>>,
    tail: I<T>,
    // Allocate only on floating-point passes that use short edges.
    short: OnceLock<Option<Box<ShortArea>>>,
}

struct Primitive<T> {
    e2: I<T>,
    g: Vec<I<T>>,
}

impl<T: Endpoint> Primitive<T> {
    fn new(model: &Model<T>) -> Self {
        let e2 = model.f.mul(&I::from(2.).sub(&model.f));
        let p = &model.ep2;
        // G + 2x(1+p x) G' = b²(1+p x)², where x = z² and p = e²/b².
        let n = T::BITS / 4 + 1;
        let mut g = Vec::with_capacity(n + 1);
        g.extend([
            model.b.square(),
            e2.times(2.).over(3),
            e2.mul(p).neg().over(15),
        ]);
        for j in 3..=n {
            g.push(g[j - 1].mul(p).times(-2. * (j - 1) as f64).over(2 * j + 1));
        }
        Self { e2, g }
    }

    /// Authalic primitive on [-1, 1], including the endpoints. H(z)/H(1)
    /// is the sine of authalic latitude (Karney, 2024b, eqs. (13)–(14)).
    fn h(&self, z: &I<T>) -> Attempt<I<T>> {
        let x = z.square();
        let w = I::from(1.).sub(&self.e2.mul(&I::from(1.).sub(&x))).sqrt()?;
        let g = self
            .g
            .iter()
            .rev()
            .fold(I::from(0.), |v, c| v.mul(&x).add(c));
        // The geometric tail is smaller than the last retained term
        // for |z| <= 1, including the limiting values at the poles.
        g.widen(self.g.last().unwrap()).mul(z).div(&w)
    }
}

impl<T: Endpoint> Authalic<T> {
    fn new(model: &Model<T>) -> Self {
        let primitive = Primitive::new(model);
        let h1 = primitive.h(&I::from(1.)).expect("w(1) = 1");
        // (G(1) - G(x))/(1 - x) = sum_j x^j sum_{k>j} g_k.
        let mut correction = primitive.g;
        correction.remove(0);
        let n = correction.len();
        for j in (0..n - 1).rev() {
            correction[j] = correction[j].add(&correction[j + 1]);
        }
        // |g_{j+1}/g_j| < 0.042 for j >= 2. For the divided
        // difference each omitted coefficient occurs at most j times.
        let tail = correction[n - 1].abs().times((n + 1) as f64);
        Self {
            h1,
            correction,
            tail,
            short: OnceLock::new(),
        }
    }

    fn surface(&self) -> I<T> {
        self.h1.mul(&I::pi()).times(4.)
    }
}

#[derive(Clone, Copy)]
pub(crate) enum Anchor {
    North,
    South,
}

// The exact longitude difference crosses the date line in this direction.
pub(super) fn turn(a: Point, b: Point, delta: Degrees) -> i64 {
    if delta.high > 0. && b.longitude < a.longitude {
        1
    } else if delta.high < 0. && b.longitude > a.longitude {
        -1
    } else {
        0
    }
}

// For a unique arc between opposite meridians only the nearer pole
// can lie on the shortest path. At a polar endpoint use that pole.
fn pole(a: Point, b: Point, delta: Degrees) -> Option<f64> {
    if a.latitude.abs() == 90. || b.latitude.abs() == 90. || delta.opposite() {
        Some(if a.latitude > -b.latitude { 1. } else { -1. })
    } else {
        None
    }
}

// At fixed longitude difference, exchanging the latitudes preserves
// -∫ H dλ (reflect the meridians and reverse traversal). Reversing
// traversal alone or reflecting across the equator negates it. Put
// every equivalent arc in the same order before integrating it.
fn canonical_arc(mut a: Point, mut b: Point, delta: Degrees) -> (Point, Point, Degrees, i64) {
    let mut sign = 1;
    if delta.high < 0. {
        std::mem::swap(&mut a, &mut b);
        sign = -sign;
    }
    if a.latitude < -b.latitude {
        a.latitude = -a.latitude + 0.;
        b.latitude = -b.latitude + 0.;
        sign = -sign;
    }
    if a.latitude > b.latitude {
        std::mem::swap(&mut a.latitude, &mut b.latitude);
    }
    (a, b, longitude_delta(a.longitude, b.longitude), sign)
}

/// Use the solid angle integral of Binysh and Alexander (2018), eq. (3),
/// on the authalic sphere. Changing the polar anchor shifts the integral
/// by whole surfaces, including at pole crossings.
struct Integral<'a, T> {
    model: &'a Model<T>,
    authalic: &'a Authalic<T>,
    series: Series,
}

impl<T: Endpoint> Model<T> {
    fn authalic(&self) -> &Authalic<T> {
        self.authalic.get_or_init(|| Authalic::new(self))
    }

    pub(crate) fn surface(&self) -> I<T> {
        self.authalic().surface()
    }

    /// Recompute the selected area minus half a surface. Remove the
    /// common winding term before adding the small edge contributions.
    pub(crate) fn half_difference(
        &self,
        ring: &Ring,
        total: &I<T>,
        series: Series,
    ) -> Attempt<I<T>> {
        let integral = Integral {
            model: self,
            authalic: self.authalic(),
            series,
        };
        let mut turns = 0_i64;
        let mut jumps = Sum::<T>::new();
        let mut edges = BTreeMap::new();
        for (a, b) in ring.pairs() {
            let (a, b) = (a.position(), b.position());
            let delta = longitude_delta(a.longitude, b.longitude);
            turns += turn(a, b, delta);
            if delta.high == 0. || a.latitude == -b.latitude {
                // A meridian or an arc exchanged end-for-end by a
                // half-turn about its equatorial midpoint.
                continue;
            }
            if let Some(pole) = pole(a, b, delta) {
                // On a validated meridional arc the entire longitude
                // change occurs at the pole. Keep these terms in degrees.
                jumps.push(&I::from(-pole * delta.high));
                jumps.push(&I::from(-pole * delta.low));
                continue;
            }
            // Match both parts of Δλ, even for nearly symmetric edges.
            let (a, b, delta, sign) = canonical_arc(a, b, delta);
            let key = (
                a.latitude.to_bits(),
                b.latitude.to_bits(),
                delta.high.to_bits(),
                delta.low.to_bits(),
            );
            let (_, _, _, count) = edges.entry(key).or_insert((a, b, delta, 0_i64));
            *count += sign;
        }
        let mut sum = Sum::new();
        for (a, b, delta, count) in edges.into_values() {
            if count != 0 {
                sum.push(&integral.edge(a, b, delta)?.times(count as f64));
            }
        }
        // The north anchor gives a representative modulo the surface.
        // Choose the whole-surface shift in degrees, where it can cancel
        // exactly. Only the strict enclosure below certifies that choice.
        let regular = sum.finish();
        // Subtract one turn for the target half. Two turns are a
        // whole surface and can be dropped before rounding.
        let remaining = (turns - 1) % 2;
        let degrees = jumps.finish().add(&I::from(360. * remaining as f64));
        let cycles = (regular.midpoint() / total.midpoint() + degrees.midpoint() / 720.).round();
        let residual = degrees.sub(&I::from(720.).times(cycles));
        let difference = regular.add(&residual.mul(total).over(720));
        if !difference.abs().below(&total.over(2)) {
            return Err(Failure::Retry("half-surface reduction"));
        }
        Ok(difference)
    }

    pub(crate) fn short_edges(&self) -> Option<&ShortArea> {
        self.authalic()
            .short
            .get_or_init(|| ShortArea::new(self.flattening).map(Box::new))
            .as_deref()
    }

    pub(crate) fn anchored_area(
        &self,
        rings: &[Ring],
        anchor: Anchor,
        series: Series,
        short: Option<&ShortArea>,
    ) -> Attempt<(I<T>, I<T>)> {
        let authalic = self.authalic();
        let total = authalic.surface();
        let integral = Integral {
            model: self,
            authalic,
            series,
        };
        let raw = integral.sum(rings, anchor, &total, short)?;
        Ok((raw, total))
    }
}

impl<T: Endpoint> Integral<'_, T> {
    fn sum(
        &self,
        rings: &[Ring],
        anchor: Anchor,
        total: &I<T>,
        short: Option<&ShortArea>,
    ) -> Attempt<I<T>> {
        let edge = |a, b, delta| {
            if let Some(value) = short.and_then(|rule| rule.edge(a, b, delta, self.series)) {
                return Ok(value);
            }
            self.edge(a, b, delta)
        };
        let mut sum = Sum::new();
        let mut turns = 0_i64;
        for ring in rings {
            // Rotation about the axis preserves the edge integral.
            // Polar buffers in particular have many repeated wedges.
            let mut parallel = BTreeMap::new();
            for (a, b) in ring.pairs() {
                let (a, b) = (a.position(), b.position());
                let delta = longitude_delta(a.longitude, b.longitude);
                turns += turn(a, b, delta);
                if a.latitude == b.latitude {
                    let key = (
                        a.latitude.to_bits(),
                        delta.high.to_bits(),
                        delta.low.to_bits(),
                    );
                    let (_, _, _, count) = parallel.entry(key).or_insert((a, b, delta, 0_i64));
                    *count += 1;
                } else {
                    sum.push(&edge(a, b, delta)?);
                }
            }
            for (_, (a, b, delta, count)) in parallel {
                sum.push(&edge(a, b, delta)?.times(count as f64));
            }
        }
        // Each longitude turn contributes half a surface at the chosen
        // pole (Karney, 2013, §6, discussion after Table 7).
        let sign = match anchor {
            Anchor::North => 1.,
            Anchor::South => -1.,
        };
        sum.push(&total.over(2).times(sign * turns as f64));
        Ok(sum.finish())
    }

    /// The anchor's constant longitude term is accumulated as integer
    /// turns. This is the remaining integral -∫ H(z) dλ.
    fn edge(&self, start: Point, end: Point, delta: Degrees) -> Attempt<I<T>> {
        // A validated edge on one meridian has dλ = 0 everywhere.
        if delta.high == 0. {
            return Ok(I::from(0.));
        }
        let route = Shortest { start, end }.route(self.model, self.series)?;
        let (initial, terminal) = match route.inverse {
            Inverse::Coincident => return Err(Failure::Error(Error::CoincidentEndpoints)),
            Inverse::Multiple { .. } => return Err(Failure::Error(Error::AmbiguousSegment)),
            Inverse::Unique {
                initial, terminal, ..
            } => (initial, terminal),
        };
        if let Some(pole) = pole(start, end, delta) {
            return Ok(self.authalic.h1.mul(&delta.radians()).times(-pole));
        }
        if start.latitude == 0. && end.latitude == 0. {
            return Ok(I::from(0.));
        }

        let (
            Azimuth::Components { east, north },
            Azimuth::Components {
                east: end_east,
                north: end_north,
            },
        ) = (initial, terminal)
        else {
            return Err(Failure::Retry("area tangent components"));
        };
        // Both headings point east, or both point west. Evaluate their
        // difference in a single half-plane to avoid a branch at ±pi.
        let sign = delta.high.signum();
        // Half the angle difference lies in (-pi/2, pi/2). Use the
        // larger of the sine and cosine sums as the denominator.
        // This avoids subtracting nearly equal rounded azimuths.
        let east_sum = east.abs().add(&end_east.abs());
        let north_sum = north.add(&end_north);
        let half = if east_sum.below(&north_sum.abs()) {
            let s = if north_sum.negative() { -1. } else { 1. };
            self.series
                .atan2(&east.abs().sub(&end_east.abs()).times(s), &north_sum.abs())?
        } else {
            self.series.atan2(&end_north.sub(&north), &east_sum)?
        };
        let angle = half.times(2. * sign).mul(&self.authalic.h1);
        let Some([p, q]) = route.reduced else {
            return Ok(angle);
        };
        // The common scale of the tangent components is sin(sigma12).
        let norm = east.square().add(&north.square()).sqrt()?;
        let spin = p.cos.mul(&east).div(&norm)?;
        let dz1 = p.cos.mul(&north).div(&norm)?;
        let dz2 = q.cos.mul(&end_north).div(&norm)?;
        let x1 = p.sin.square();
        let x2 = q.sin.square();
        let amplitude2 = x1.add(&dz1.square());

        // z(σ₁ + t) = z₁ cos t + z′₁ sin t. Retain the small factor
        // multiplying the series tail even very close to the equator.
        let max_z = p.sin.abs().add(&dz1.abs()).min(&I::from(1.));
        // z = cos(alpha0) sin(sigma). Integrate z^(2j+1) by parts.
        // The endpoint terms are z^(2j) dz/dsigma.
        let (mut left, mut right) = (dz1, dz2);
        let mut moment = I::from(0.);
        let mut correction = Sum::new();
        for (j, c) in self.authalic.correction.iter().enumerate() {
            moment = moment
                .mul(&amplitude2)
                .times((2 * j) as f64)
                .add(&left.sub(&right))
                .over(2 * j + 1);
            correction.push(&moment.mul(c));
            left = left.mul(&x1);
            right = right.mul(&x2);
        }
        // A shortest auxiliary arc has span at most pi.
        let remainder = I::pi().mul(&self.authalic.tail).mul(&max_z);
        Ok(angle.add(&spin.mul(&correction.finish().widen(&remainder))))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geodesic::local::area::Rule;
    use crate::numeric::{Double, Fixed};

    #[test]
    fn relaxed_ring_enclosures_contain_the_general_integral() {
        for f in [-0.02, 0., 1. / 298.257_223_563, 0.02] {
            let binary = Model::<f64>::new(f);
            let wide = Model::<Fixed<256>>::new(f);
            // Compact, narrow and continental rings, including the date
            // line and a large longitude change near the pole.
            for (x, y, dx, dy) in [
                (179.99999, 85., 0.0001, 0.00002),
                (-33., 63., 0.05, 0.02),
                (179.99, 71., 0.04, 0.00001),
                (0., -15., 8., 6.),
                (-30., 20., 40., 30.),
                (120., 70., 88., 12.),
            ] {
                let ring = Ring::new(
                    [(x, y), (x + dx, y), (x + dx, y + dy), (x, y + dy)]
                        .map(|(lon, lat)| Point::new(lon, lat).unwrap()),
                )
                .unwrap();
                let rings = std::slice::from_ref(&ring);
                let (reference, _) = wide
                    .anchored_area(rings, Anchor::North, Series::Interval, None)
                    .unwrap();
                for fraction in [1e-9, 1e-6, 1e-3] {
                    let Some(value) = binary.relaxed_area(rings, fraction, false) else {
                        // A spherical fan handles rings outside the projection budget.
                        assert!(f == 0. && dx > 0.001, "{f} {dx} {fraction}");
                        continue;
                    };
                    assert!(value.extend().encloses(&reference), "{f} {dx} {fraction}");
                }
            }
        }
    }

    #[test]
    fn compensated_edges_enclose_the_fixed_point_integral() {
        fn edge<T: Endpoint>(f: f64, series: Series, a: Point, b: Point) -> I<T> {
            let model = Model::new(f);
            Integral {
                model: &model,
                authalic: model.authalic(),
                series,
            }
            .edge(a, b, longitude_delta(a.longitude, b.longitude))
            .unwrap()
        }

        // Exercise both half-angle denominators, the far meridian
        // reflection, a short high-latitude edge and a pole crossing.
        for f in [-0.02, 0., 1. / 298.257_223_563, 0.02] {
            for (x, y, u, v) in [
                (10., 21., 45., 23.),
                (10., 21., 10.01, 53.),
                (10., -30., 165., 47.),
                (179.9999, 85., -179.9999, 85.00001),
                (0., 65., -180., 73.),
            ] {
                let a = Point::new(x, y).unwrap();
                let b = Point::new(u, v).unwrap();
                let reference = edge::<Fixed<256>>(f, Series::Interval, a, b);
                let binary = edge::<f64>(f, Series::Compensated, a, b);
                assert!(binary.extend().encloses(&reference), "{f} {a:?} {b:?}");

                // Convert the residual separately to retain the low limb.
                let high = reference.midpoint();
                let low = reference.sub(&I::from(high)).binary64();
                let double = edge::<Double>(f, Series::Compensated, a, b);
                assert!(
                    double.encloses(&I::from(high).add(&low.extend())),
                    "{f} {a:?} {b:?}"
                );
            }
        }
    }

    #[test]
    fn short_edge_limits_apply_to_both_endpoints_and_both_differences() {
        let short = ShortArea::new(-0.02).unwrap();
        let d = ShortArea::DIRECT_SPAN;
        let outside = f64::from_bits(d.to_bits() + 1);
        let longer = f64::from_bits(4_f64.to_bits() + 1);
        let beyond = f64::from_bits(60_f64.to_bits() + 1);
        for (lat, lon, end_lat, rule) in [
            (0., d, d, Some(Rule::Direct)),
            (0., outside, d, Some(Rule::Regional)),
            (0., d, outside, Some(Rule::Regional)),
            (60., d, 60., Some(Rule::Direct)),
            (60., d, beyond, Some(Rule::Regional)),
            (-60., d, -beyond, Some(Rule::Regional)),
            (0., 0., d, None), // A meridian has an exact zero contribution.
            (0., 4., 4., Some(Rule::Regional)),
            (60., 4., 56., Some(Rule::Regional)),
            (-60., 4., -60., Some(Rule::Regional)),
            (0., longer, 4., None),
            (0., 4., longer, None),
            (60., 4., beyond, Some(Rule::Regional)),
            (85., 4., 89., Some(Rule::Regional)),
            (-85., longer, -89., None),
            (85., 4., f64::from_bits(89_f64.to_bits() + 1), None),
            (89., 1., 90., None),
            (-90., 1., -89., None),
        ] {
            let a = Point::new(0., lat).unwrap();
            let b = Point::new(lon, end_lat).unwrap();
            for (start, end) in [(a, b), (b, a)] {
                let delta = longitude_delta(start.longitude, end.longitude);
                assert_eq!(
                    ShortArea::rule(start, end, delta, Series::Compensated),
                    rule
                );
                assert_eq!(
                    short
                        .edge::<Double>(start, end, delta, Series::Compensated)
                        .is_some(),
                    rule.is_some()
                );
                assert_eq!(
                    ShortArea::rule(start, end, delta, Series::Interval),
                    rule.filter(|_| lat.abs().max(end_lat.abs()) <= 60.)
                );
            }
        }
    }

    #[test]
    fn regional_edge_reversal_negates_the_entire_interval() {
        let short = ShortArea::new(-0.02).unwrap();
        let edge = |a: Point, b: Point| {
            short
                .edge::<Double>(
                    a,
                    b,
                    longitude_delta(a.longitude, b.longitude),
                    Series::Compensated,
                )
                .unwrap()
        };
        let a = Point::new(179.2, 55.3).unwrap();
        let b = Point::new(-177.7, 58.9).unwrap();
        let forward = edge(a, b);
        let reverse = edge(b, a).neg();
        assert!(forward.encloses(&reverse) && reverse.encloses(&forward));
    }

    #[test]
    fn regional_terms_retain_the_area_of_a_metre_wide_polar_rectangle() {
        // The meridians contribute zero. The two remaining terms nearly
        // cancel, so the latitude rotations need tight error bounds.
        let short = ShortArea::new(1. / 298.257_223_563).unwrap();
        let edge = |latitude| {
            let a = Point::new(0., latitude).unwrap();
            let b = Point::new(0.0001, latitude).unwrap();
            let delta = longitude_delta(a.longitude, b.longitude);
            short
                .edge::<Double>(a, b, delta, Series::Compensated)
                .unwrap()
        };
        let area = edge(85.).sub(&edge(85.00001));
        assert!(area.positive());
        assert!(area.accepts(area.midpoint(), 0., crate::DEFAULT_RELATIVE_AREA_ERROR));
    }

    #[test]
    fn regional_edge_declines_an_unresolved_longitude_ratio() {
        let short = ShortArea::new(0.02).unwrap();
        for latitude in [30., 88.] {
            let a = Point::new(0., latitude).unwrap();
            let b = Point::new(1e-70, latitude + 1.).unwrap();
            let delta = longitude_delta(a.longitude, b.longitude);
            assert_eq!(
                ShortArea::rule(a, b, delta, Series::Compensated),
                Some(Rule::Regional)
            );
            assert!(
                short
                    .edge::<Double>(a, b, delta, Series::Compensated)
                    .is_none()
            );
        }
    }

    #[test]
    fn short_edges_enclose_the_general_integral_at_both_chart_limits() {
        // The leading differences land exactly on a cutoff. Discarding
        // the low parts in the calculation would exceed the error bounds.
        for f in [-0.02, 1. / 298.257_223_563, 0.02] {
            let model = Model::<Fixed<256>>::new(f);
            let general = Integral {
                model: &model,
                authalic: model.authalic(),
                series: Series::Interval,
            };
            let short = ShortArea::new(f).unwrap();
            for (low, lon, lat) in [
                (2_f64.powi(-66), 0.0004, 59.9996),
                (2_f64.powi(-53), 4., 56.),
                (2_f64.powi(-53), 4., 60.),
                (2_f64.powi(-93), 2_f64.powi(-38), 56.),
            ] {
                let a = Point::new(low, 60.).unwrap();
                let b = Point::new(lon, lat).unwrap();
                for (start, end) in [(a, b), (b, a)] {
                    let delta = longitude_delta(start.longitude, end.longitude);
                    assert_ne!(delta.low, 0.);
                    let reference = general.edge(start, end, delta).unwrap();
                    let value = short.edge(start, end, delta, Series::Compensated).unwrap();
                    assert!(value.encloses(&reference), "{f} {start:?} {end:?}");
                }
            }
        }
    }

    #[test]
    fn regional_edges_enclose_the_general_integral_up_to_the_poles() {
        let beyond = f64::from_bits(60_f64.to_bits() + 1);
        let polar = f64::from_bits(90_f64.to_bits() - 1);
        for f in [-0.02, 1. / 298.257_223_563, 0.02] {
            let model = Model::<Fixed<256>>::new(f);
            let general = Integral {
                model: &model,
                authalic: model.authalic(),
                series: Series::Interval,
            };
            let short = ShortArea::new(f).unwrap();
            for (lat, end_lat, span) in [
                (60., beyond, 0.0001),
                (-beyond, -64., 4.),
                (85., 89., 4.),
                (86., polar, 4.),
                (-polar, -86., 0.0001),
                (polar, polar, 4.),
                (-polar, -polar, 4.),
            ] {
                let a = Point::new(179., lat).unwrap();
                let b = Point::new(179. + span, end_lat).unwrap();
                for (start, end) in [(a, b), (b, a)] {
                    let delta = longitude_delta(start.longitude, end.longitude);
                    let reference = general.edge(start, end, delta).unwrap();
                    let value = short.edge(start, end, delta, Series::Compensated).unwrap();
                    assert!(value.encloses(&reference), "{f} {start:?} {end:?}");
                    let binary = short
                        .edge::<f64>(start, end, delta, Series::Compensated)
                        .unwrap();
                    assert!(
                        binary.extend().encloses(&reference),
                        "{f} {start:?} {end:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn authalic_primitive_matches_the_closed_form_and_is_odd() {
        // 192-bit evaluation of the asinh (oblate) and asin (prolate)
        // primitives with the exact stored flattenings.
        for (f, expected, pole) in [
            (-0.02, 0.762_205_877_095_930_8, 1.013_359_698_751_683_7),
            (0., 0.75, 1.),
            (0.02, 0.737_831_395_360_623, 0.986_693_641_693_803_7),
        ] {
            let model = Model::<Fixed<128>>::new(f);
            assert!(model.authalic().h1.accepts(pole, 1e-16, 0.));
            let primitive = Primitive::new(&model);
            assert!(primitive.h(&I::from(0.)).unwrap().is_zero());
            for sign in [-1., 1.] {
                let h = primitive.h(&I::from(sign * 0.75)).unwrap();
                assert!(h.accepts(sign * expected, 1e-16, 0.));
            }
        }
    }
}
