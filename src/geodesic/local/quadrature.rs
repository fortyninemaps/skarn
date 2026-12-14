//! Short auxiliary arcs. Integrate the two small corrections to the
//! distance and longitude means and add the leading arc only once.
use super::{Ball, Lanes, Model, ONE, by_order, exact, small_rotation};

// Nodes on [0,1] and weights of the Gauss-Legendre rule.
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
    // norm. See ALGO.md for the power series and the rounding margins.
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
    // The walk must round both coordinates unambiguously. Compensate
    // at each node to keep the radii small enough for that decision.
    pub(super) fn walk_integrals(&self, z: Ball, rate: Ball, arc: Ball) -> Option<(Ball, Ball)> {
        let a = arc.upper();
        if a > 0.125 {
            return None;
        }
        if self.f.value == 0. {
            return Some((arc, arc));
        }
        let rule = Rule::for_arc(a);
        let tail = rule.tail(a, self.ep2.upper());
        let (mut u, mut v) = (exact(0.), exact(0.));
        for &(t, w) in rule.nodes() {
            let arg = arc * exact(t).widen(1e-16);
            let (s, c) = small_rotation(arg.value);
            let err = arg.radius() + 5e-16;
            let h = z * exact(c).widen(err) + rate * exact(s).widen(err);
            let x = self.ep2 * h * h;
            let d = x.div(ONE + (ONE + x).sqrt()?)?;
            let weight = exact(w).widen(1e-16);
            u = u + weight * d;
            v = v - weight * (self.b * d).div(ONE + self.b * (ONE + d))?;
        }
        Some((arc * (ONE + u.widen(tail)), arc * (ONE + v.widen(tail))))
    }

    // Inverses need a bounded length and direction. A common analytical
    // radius for the two means suffices even with binary64 nodes.
    #[cfg_attr(not(debug_assertions), inline(always))]
    pub(super) fn inverse_integrals<T: Lanes>(
        &self,
        z: Ball<T>,
        rate: Ball<T>,
        mut arc: Ball<T>,
    ) -> Option<(Ball<T>, Ball<T>)> {
        let a = arc.upper();
        // Height error at a node. The coefficient of rate is sin(t θ),
        // and the exact sinusoid has slope at most one.
        let input = z.radius() + rate.radius() * 0.126 + arc.radius();
        arc.value = arc
            .value
            .checked(|i| a.lane(i) <= 0.125 && input.lane(i) <= 1e-6)?;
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
            Rule::for_arc,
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
    use crate::numeric::{Fixed, Interval};
    type Reference = Interval<Fixed<256>>;

    #[test]
    fn both_fourier_majorants_fit_the_quadrature_bounds() {
        // Coefficients in y² of D = 1 - sqrt(1 - K cosh² y),
        // V = m D / (1 - m D). See ALGO.md, "Short integrals".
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
            (0.125, 698544.),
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
