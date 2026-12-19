//! Short auxiliary arcs. Integrate the two small corrections to the
//! distance and longitude means and add the leading arc only once.
use super::{Ball, Lanes, Model, ONE, Scalar, by_order, exact, rotation, small_rotation};

// Gauss–Legendre rules on [0,1]. See DLMF §3.5(v), eqs. (3.5.19)–(3.5.21),
// for the remainder in terms of the monic Legendre polynomial's norm.
const MID: [(f64, f64); 1] = [(0.5, 1.)];
const TWO: [(f64, f64); 2] = [(0.2113248654051871, 0.5), (0.7886751345948129, 0.5)];
const THREE: [(f64, f64); 3] = [
    (0.11270166537925831, 5. / 18.),
    (0.5, 4. / 9.),
    (0.8872983346207417, 5. / 18.),
];
const FOUR: [(f64, f64); 4] = [
    (0.06943184420297371, 0.17392742256872692),
    (0.33000947820757187, 0.32607257743127305),
    (0.6699905217924281, 0.32607257743127305),
    (0.9305681557970262, 0.17392742256872692),
];
const FIVE: [(f64, f64); 5] = [
    (0.046910077030668, 0.11846344252809454),
    (0.23076534494715845, 0.23931433524968324),
    (0.5, 0.28444444444444444),
    (0.7692346550528415, 0.23931433524968324),
    (0.953089922969332, 0.11846344252809454),
];

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Rule {
    One,
    Two,
    Three,
    Four,
    Five,
}

impl Rule {
    pub(super) fn for_arc(a: f64) -> Self {
        if a < 2.4e-8 {
            Self::One
        } else if a < 0.0004 {
            Self::Two
        } else if a < 0.0115 {
            Self::Three
        } else if a < 0.065 {
            Self::Four
        } else {
            Self::Five
        }
    }

    // For an explicit limit the quadrature can spend up to 2e-12
    // radians on either integral. Always charge the actual tail below.
    fn for_binary64(a: f64) -> Self {
        if a < 0.001 {
            Self::One
        } else if a < 0.03 {
            Self::Two
        } else {
            Self::Three
        }
    }

    pub(super) fn nodes(self) -> &'static [(f64, f64)] {
        match self {
            Self::One => &MID,
            Self::Two => &TWO,
            Self::Three => &THREE,
            Self::Four => &FOUR,
            Self::Five => &FIVE,
        }
    }

    // Coefficient bounds for both integrands, including the Legendre
    // norm. See docs/math.md for the power series and the rounding margins.
    fn coefficient(self) -> f64 {
        match self {
            Self::One => 0.044,
            Self::Two => 0.001,
            Self::Three => 1e-5,
            Self::Four => 7e-8,
            Self::Five => 5.1e-10,
        }
    }

    #[inline(always)]
    fn tail<T: Lanes>(self, a: T, k: f64) -> T {
        let q = a * a;
        self.nodes()
            .iter()
            .fold(T::splat(k * self.coefficient()), |v, _| v * q)
            + 1e-200
    }
}

impl Model {
    // Solve I₁(θ) = target and enclose both θ and I₃(θ).
    pub(super) fn walk_arc(
        &self,
        z: Ball,
        rate: Ball,
        norm: Ball,
        target: Ball,
    ) -> Option<(Ball, Ball)> {
        if self.f.value == 0. {
            return Some((target, target));
        }
        // Choose the step count by approximate distance / a. Each step
        // independently checks the trial arc and the input enclosures.
        if target.value * self.b.value <= 0.12 {
            return self.walk_step(z, rate, norm, target);
        }

        // Split the physical distance in half. Rotate the height and its
        // derivative on the same auxiliary great circle (Karney 2013,
        // equations (5)–(14)). The midpoint needs no geographic coordinates.
        let half = target * exact(0.5);
        let (first, i3) = self.walk_step(z, rate, norm, half)?;
        let v = rotation(first)?;
        let height = z * v.cos + rate * v.sin;
        let slope = rate * v.cos - z * v.sin;
        // The new normalisation is 1 / D(first).
        let norm = ONE.div((ONE + self.ep2 * height * height).sqrt()?)?;
        let (second, drift) = self.walk_step(height, slope, norm, half)?;
        Some((first + second, i3 + drift))
    }

    // The latitude norm N satisfies N D(0) = 1. Integrating changes from
    // the initial speeds makes the node errors shrink with the step.
    fn walk_step(&self, z: Ball, rate: Ball, norm: Ball, target: Ball) -> Option<(Ball, Ball)> {
        const U: f64 = f64::EPSILON * 0.5;

        let goal = target * norm;
        let e = self.ep2 * (norm * norm);
        let q = self.b.div(norm + self.b)?;
        if z.radius() + rate.radius() > 4. * U
            || q.radius() > 2. * U
            || e.upper() > 0.043
            || e.radius() > U
        {
            return None;
        }

        // Factor z(v)² − z² so the two corrections d = N D − 1 and
        // k = I₃′/I₃′(0) − 1 keep their small values even near a pole.
        let z2 = z.value * z.value;
        let rate2 = rate.value * rate.value;
        let a = rate2 - z2;
        let b = 2. * z.value * rate.value;
        let speed_change = |v: f64| {
            let (s, c) = small_rotation(v);
            let x = e.value * (s * (a * s + b * c));
            x / (1. + (1. + x).sqrt())
        };
        let drift_change = |d: f64| -q.value * d / (1. + q.value * d);

        // Propose a trial with one midpoint or two Gauss nodes. Only
        // the range of the proposal matters to the error bound.
        let init = goal.value;
        let t = if init < 0.0005 {
            init * (1. - speed_change(0.5 * init))
        } else {
            let sum = speed_change(TWO[0].0 * init) + speed_change(TWO[1].0 * init);
            init * (1. - 0.5 * sum / (1. + speed_change(init)))
        };
        if !(0.0..0.125).contains(&t) {
            return None;
        }

        let rule = Rule::for_arc(t);
        let mut mean_d = 0.;
        let mut mean_k = 0.;
        for &(v, w) in rule.nodes() {
            let d = speed_change(t * v);
            mean_d += w * d;
            mean_k += w * drift_change(d);
        }

        // Bound |a| by the squared amplitude of z(v). This can be much
        // smaller than one near the equator. The floor covers rounding
        // and the omitted low limbs (docs/math.md, “Normalised walks”).
        let amp = b.abs() + t * (rate2 + z2) + 1e-12;
        let inputs = (rate.value.abs() + t) * z.radius() + (z.value.abs() + t) * rate.radius();
        let mean_error = t * ((8. * U * amp + 0.6 * inputs) * e.upper() + 0.4 * amp * e.radius())
            + 1.03 * rule.tail(t, self.ep2.upper());

        // Keep the low limb of the goal when the trial nearly cancels it.
        let trial = exact(t);
        let residual = (trial - goal) + trial * exact(mean_d).widen(mean_error);
        let d = speed_change(t);
        let step = exact(residual.value / (1. + d))
            .widen(1.02 * residual.radius() + 6. * U * residual.upper());
        let slope_error = t * (24. * U * e.upper() + e.radius());

        // Correct both integrals with the same bounded Newton step.
        // Apply the Taylor remainders before restoring the drift scale.
        let r2 = residual.upper() * residual.upper();
        let theta = (trial - step).widen(0.015 * r2);
        let advance = trial * (ONE + exact(mean_k).widen(mean_error))
            - step * (ONE + exact(drift_change(d)).widen(slope_error));
        let initial_drift = (ONE + self.b) * (ONE - q);
        Some((theta, initial_drift * advance.widen(0.025 * r2)))
    }

    // A binary64 proposal for I₁(θ) = target. Reuse the inverse integrals
    // (Karney, 2013, eqs. 7–9) to bound the residual and longitude drift.
    pub(super) fn binary_walk_arc(
        &self,
        z: Scalar<false>,
        rate: Scalar<false>,
        norm: Scalar<false>,
        target: Scalar<false>,
    ) -> Option<(Scalar<false>, Scalar<false>)> {
        if self.f.value == 0. {
            return Some((target, target));
        }

        let init = target.value * norm.value;
        if !(0.0..0.17).contains(&init) {
            return None;
        }
        let speed = |v: f64| {
            let (s, c) = small_rotation(v);
            let h = z.value * c + rate.value * s;
            (1. + self.ep2.value * h * h).sqrt()
        };
        let t = if init < 0.001 {
            target.value / speed(init * 0.5)
        } else {
            let mean = 0.5 * (speed(init * TWO[0].0) + speed(init * TWO[1].0));
            init + (target.value - init * mean) / speed(init)
        };
        if !(0.0..0.17).contains(&t) {
            return None;
        }
        let trial = Ball::exact(t);
        let (i1, i3) = self.inverse_integrals(z, rate, trial)?;
        let residual = i1 - target;
        let bound = residual.upper();

        // With I₁ as parameter the derivatives of θ and I₃ differ from
        // one by less than 0.021 and 0.031 globally (docs/math.md).
        Some((
            (trial - residual).widen(0.021 * bound),
            (i3 - residual).widen(0.031 * bound),
        ))
    }

    // Inverses need a bounded length and direction. A common analytical
    // radius for the two means suffices even with binary64 nodes.
    #[cfg_attr(not(debug_assertions), inline(always))]
    pub(super) fn inverse_integrals<T: Lanes, const C: bool>(
        &self,
        z: Ball<T, C>,
        rate: Ball<T, C>,
        mut arc: Ball<T, C>,
    ) -> Option<(Ball<T, C>, Ball<T, C>)> {
        let a = arc.upper();
        // Height error at a node. The coefficient of rate is sin(t θ),
        // and the exact sinusoid has slope at most one. Keep the
        // original 0.126 bound on short arcs.
        let rate_factor = T::from_fn(|i| a.lane(i).max(0.126));
        let input = z.radius() + rate.radius() * rate_factor + arc.radius();
        arc.value = arc
            .value
            .checked(|i| a.lane(i) <= 0.17 && input.lane(i) <= 1e-6)?;
        if self.f.value == 0. {
            return Some((arc, arc));
        }
        let k = self.ep2.upper();
        // Both corrections vanish with e′². Charge 32 unit roundoffs
        // times its magnitude for node evaluation and summation.
        let error = (input * 2. + (16. * f64::EPSILON + self.b.radius())) * k + self.ep2.radius();
        let one = Ball::splat(ONE);
        let b = T::splat(self.b.value);
        by_order(
            a,
            if C { Rule::for_arc } else { Rule::for_binary64 },
            #[cfg_attr(not(debug_assertions), inline(always))]
            |rule| {
                let (mut u, mut v) = (T::splat(0.), T::splat(0.));
                for &(t, w) in rule.nodes() {
                    let (s, c) = small_rotation(arc.value * t);
                    let h = z.value * c + rate.value * s;
                    let x = T::splat(self.ep2.value) * h * h;
                    let d = x / ((x + 1.).sqrt() + 1.);
                    u = u + d * w;
                    v = v - (b * d * w) / (b * (d + 1.) + 1.);
                }
                let width = error + rule.tail(a, k);
                Some((
                    arc * (one + Ball::exact(u).widen(width)),
                    arc * (one + Ball::exact(v).widen(width)),
                ))
            },
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geodesic::{
        line::Line,
        local::{radians, rotation},
        series,
    };
    use crate::numeric::{Angle, Fixed, Interval};
    type Reference = Interval<Fixed<256>>;

    #[test]
    fn short_integrals_enclose_the_moment_recurrence_in_both_directions() {
        // Run the general moment recurrence forwards at a known arc,
        // then invert its distance using the short-walk quadrature.
        for (f, latitude, bearing) in [
            (-0.02, -45., 176.),
            (0.02, 89.9, 1.),
            (0.02, 0., 45.),
            (1. / 298.257223563, 52., 90.),
            (f64::from_bits(1), -76., 123.),
            (0., 33., 270.),
        ] {
            let reference = series::Model::<Fixed<256>>::new(f);
            let (beta, _) = reference.reduced_latitude(latitude).unwrap();
            let heading = Angle::degrees(bearing).unwrap();
            let line = Line::new(&reference, &beta, &heading).unwrap();

            let model = Model::new(f).unwrap();
            let start = rotation(radians(exact(latitude)).unwrap()).unwrap();
            let (p, norm) = model.reduced_latitude(start).unwrap();
            let heading = rotation(radians(exact(bearing)).unwrap()).unwrap();
            let rate = p.cos * heading.cos;

            let binary_rotation = |x| rotation::<false>(radians(Ball::exact(x)).unwrap()).unwrap();
            let (bp, bn) = model.reduced_latitude(binary_rotation(latitude)).unwrap();
            let br = bp.cos * binary_rotation(bearing).cos;

            // All five orders, the walk proposal transition, single
            // and split walks, and the upper limit for inverse trials.
            for t in [
                1e-30,
                2.39e-8,
                0.000399,
                0.000499,
                0.000501,
                0.000999,
                0.001001,
                0.01149,
                0.02999,
                0.03001,
                0.06499,
                0.117,
                0.124,
                0.124999,
                0.125001,
                0.1568,
                0.169999999999,
            ] {
                let arc = Reference::from(t);
                let angle = Angle::radians(&arc).unwrap();
                let integrals = line.path(&arc, &angle).unwrap().integrals;
                let high = integrals.i1.midpoint();
                let low = integrals.i1.sub(&Reference::from(high)).midpoint();
                let target = exact(high) + exact(low);
                assert!(target.interval().unwrap().encloses(&integrals.i1));

                if t <= 0.1568 {
                    let (theta, i3) = model
                        .binary_walk_arc(bp.sin, br, bn, Ball::splat(target))
                        .unwrap();
                    assert!(theta.interval().unwrap().encloses(&arc), "f={f} t={t}");
                    assert!(
                        i3.interval().unwrap().encloses(&integrals.i3),
                        "f={f} t={t}"
                    );
                }
                let (i1b, i3b) = model.inverse_integrals(bp.sin, br, Ball::exact(t)).unwrap();
                assert!(i1b.interval().unwrap().encloses(&integrals.i1));
                assert!(i3b.interval().unwrap().encloses(&integrals.i3));
                let (i1, i3) = model.inverse_integrals(p.sin, rate, exact(t)).unwrap();
                assert!(
                    i1.interval().unwrap().encloses(&integrals.i1),
                    "f={f} t={t}"
                );
                assert!(
                    i3.interval().unwrap().encloses(&integrals.i3),
                    "f={f} t={t}"
                );

                let (theta, i3) = model.walk_arc(p.sin, rate, norm, target).unwrap();
                assert!(theta.interval().unwrap().encloses(&arc), "f={f} t={t}");
                assert!(
                    i3.interval().unwrap().encloses(&integrals.i3),
                    "f={f} t={t}"
                );
            }
        }
    }

    #[test]
    fn binary64_integral_remainders_fit_the_order_selection() {
        for (limit, n) in [(0.001_f64, 1), (0.03, 2), (0.17, 3)] {
            let rule = Rule::for_binary64(f64::from_bits(limit.to_bits() - 1));
            assert_eq!(rule.nodes().len(), n);
            assert!(limit * rule.tail(limit, 0.042) < 2e-12);
        }
    }

    #[test]
    fn both_fourier_majorants_fit_the_quadrature_bounds() {
        // Coefficients in y² of D = 1 - sqrt(1 - K cosh² y),
        // V = m D / (1 - m D). See docs/math.md, "Short integrals".
        let one = Reference::from(1.);
        let k = Reference::from(42.).over(1000);
        let m = Reference::from(51.).over(100);
        let root = one.sub(&k).sqrt().unwrap();
        let mut d = vec![one.sub(&root)];
        let denominator = one.sub(&m.mul(&d[0]));
        let mut v = vec![m.mul(&d[0]).div(&denominator).unwrap()];
        for (limit, norm) in [
            (2.4e-8_f64, 12.),
            (0.0004, 180.),
            (0.0115, 2800.),
            (0.065, 44100.),
            (0.17, 698544.),
        ] {
            let n = d.len();
            let h = k
                .times((1 << (2 * n - 1)) as f64)
                .over((1..=2 * n).product());
            let a = (1..n).fold(h, |sum, i| sum.add(&d[i].mul(&d[n - i])));
            d.push(a.over(2).div(&root).unwrap());
            let b = (1..=n).fold(d[n].clone(), |sum, i| sum.add(&d[i].mul(&v[n - i])));
            v.push(b.mul(&m).div(&denominator).unwrap());

            let rule = Rule::for_arc(f64::from_bits(limit.to_bits() - 1));
            assert_eq!(rule.nodes().len(), n);
            // Leave at least 1% for rounding the bound at runtime.
            let bound = k.times(norm).times(rule.coefficient()).times(0.99);
            assert!(d[n].below(&bound) && v[n].below(&bound));
            assert!(rule.tail(limit, 0.042) < f64::EPSILON / 200.);
        }
    }

    #[test]
    fn quadrature_constants_enclose_the_exact_nodes_and_weights() {
        let check = |(t, w), node: Reference, weight: Reference| {
            let pad = Reference::from(1e-16);
            assert!(Reference::from(t).widen(&pad).encloses(&node));
            assert!(Reference::from(w).widen(&pad).encloses(&weight));
        };
        let one = Reference::from(1.);
        check(MID[0], one.over(2), one.clone());
        let offset = one.over(3).sqrt().unwrap();
        check(TWO[0], one.sub(&offset).over(2), one.over(2));
        check(TWO[1], one.add(&offset).over(2), one.over(2));
        let offset = Reference::from(3.).over(5).sqrt().unwrap();
        let weight = Reference::from(5.).over(18);
        check(THREE[0], one.sub(&offset).over(2), weight.clone());
        check(THREE[1], one.over(2), Reference::from(4.).over(9));
        check(THREE[2], one.add(&offset).over(2), weight);
        check(FIVE[2], one.over(2), Reference::from(64.).over(225));
        for (i, sign) in [(0, 1.), (1, -1.)] {
            let delta = Reference::from(6.).over(5).sqrt().unwrap().times(2. * sign);
            let offset = Reference::from(3.).add(&delta).over(7).sqrt().unwrap();
            let weight = Reference::from(18.)
                .sub(&Reference::from(30.).sqrt().unwrap().times(sign))
                .over(72);
            check(FOUR[i], one.sub(&offset).over(2), weight.clone());
            check(FOUR[3 - i], one.add(&offset).over(2), weight);
            let delta = Reference::from(10.)
                .over(7)
                .sqrt()
                .unwrap()
                .times(2. * sign);
            let offset = Reference::from(5.).add(&delta).sqrt().unwrap().over(3);
            let weight = Reference::from(322.)
                .sub(&Reference::from(70.).sqrt().unwrap().times(13. * sign))
                .over(1800);
            check(FIVE[i], one.sub(&offset).over(2), weight.clone());
            check(FIVE[4 - i], one.add(&offset).over(2), weight);
        }
    }
}
