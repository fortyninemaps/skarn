//! Karney (2013), eqs. (7)–(9) and (40), defines the auxiliary-sphere
//! integrals I₁, I₃ and J. Skarn integrates all three by the bounded
//! power-moment recurrence in docs/math.md. See CITATIONS.md for references.
use super::area::Authalic;
use crate::numeric::ball::{Ball, exact};
use crate::numeric::{Angle, Attempt, Endpoint, Interval as I, Series, Sum};
use std::sync::OnceLock;

pub(crate) struct Model<T> {
    // A fixed-point enclosure of a tiny nonzero f may include zero.
    // The input itself determines which cut locus to check.
    pub flattening: f64,
    pub f: I<T>,
    pub b: I<T>, // polar radius in units of the equatorial radius
    pub ep2: I<T>,
    terms: Vec<Coefficients<T>>,
    compensated: OnceLock<Vec<MomentTerm>>,
    pub(super) authalic: OnceLock<Authalic<T>>,
}

struct Coefficients<T> {
    i1: I<T>,
    i3: I<T>,
    j: I<T>,
}

struct MomentTerm {
    i1: Ball,
    i3: Ball,
    j: Ball,
    reciprocal: Ball,
}

pub(super) struct HalfTurn<T> {
    pub i1: I<T>,
    pub i3: I<T>,
}

pub(super) struct Integrals<T> {
    pub i1: T,
    pub i3: T,
    pub j: T,
}

// A compensated line frame. Each endpoint is (sin σ, cos σ).
pub(super) struct MomentArc {
    pub k2: Ball,
    pub start: (Ball, Ball),
    pub end: (Ball, Ball),
    pub arc: Ball,
    pub sin_arc: Ball,
}

impl<T: Endpoint> Model<T> {
    pub fn new(flattening: f64) -> Self {
        let f = I::from(flattening);
        let b = I::from(1.0).sub(&f);
        let two_minus_f = I::from(2.0).sub(&f);
        let ep2 = f
            .mul(&two_minus_f)
            .div(&b.square())
            .expect("positive polar radius");
        let d = b.div(&two_minus_f).expect("flattening below one");
        // Expand D, x/D and 1/(1+d(D-1)). The variable x is signed.
        let degree = match T::BITS {
            53 => 12,
            100 => 21,
            128 => 25,
            _ => 50,
        };
        let mut terms: Vec<Coefficients<T>> = Vec::with_capacity(degree);
        let mut root = I::from(1.);
        let mut reciprocal = I::from(1.);
        for n in 1..=degree {
            root = root.times(1.5 - n as f64).over(n);
            let mut convolution = root.clone();
            for k in 1..n {
                convolution = convolution.add(&terms[k - 1].i1.mul(&terms[n - k - 1].i3));
            }
            terms.push(Coefficients {
                i1: root.clone(),
                i3: convolution.mul(&d).neg(),
                j: reciprocal.clone(),
            });
            reciprocal = reciprocal.times(0.5 - n as f64).over(n);
        }
        Self {
            flattening,
            f,
            b,
            ep2,
            terms,
            compensated: OnceLock::new(),
            authalic: OnceLock::new(),
        }
    }

    pub fn reduced_latitude(&self, degrees: f64) -> Attempt<(Angle<T>, I<T>)> {
        self.reduce(Angle::degrees(degrees)?)
    }

    pub(super) fn reduce(&self, phi: Angle<T>) -> Attempt<(Angle<T>, I<T>)> {
        let y = phi.sin.mul(&self.b);
        let norm = y.square().add(&phi.cos.square()).sqrt()?;
        Ok((
            Angle {
                sin: y.div(&norm)?,
                cos: phi.cos.div(&norm)?,
            },
            norm,
        ))
    }

    fn truncated(&self, k2: &I<T>, arc: &I<T>) -> Attempt<(&[Coefficients<T>], I<T>)> {
        // A geometric bound lets the common, low-eccentricity case
        // stop early. Bound the *whole* k² interval before using it.
        let q = k2.abs();
        let degree = if q.below(&I::from(1. / 128.)) {
            (T::BITS + 4).div_ceil(7) - 1
        } else {
            self.terms.len()
        };
        // Keep the actual q dependence even when q is very small:
        // a uniform bound can hide the cut on a nearly spherical body.
        let mut power = q.clone();
        let n = degree + 1;
        for bit in (0..n.ilog2()).rev() {
            power = power.mul(&power);
            if (n >> bit) & 1 == 1 {
                power = power.mul(&q);
            }
        }
        // All three coefficient sequences are bounded by one.
        let tail = arc.abs().mul(&power).div(&I::from(1.).sub(&q))?;
        Ok((&self.terms[..degree], tail))
    }

    /// Integrate from sigma1 to sigma2. Form endpoint differences via
    /// sin(sigma2-sigma1) so the recurrence also works on tiny arcs.
    pub(super) fn integrate(
        &self,
        k2: &I<T>,
        start: &Angle<T>,
        end: &Angle<T>,
        arc: &I<T>,
        sin_arc: &I<T>,
        series: Series,
    ) -> Attempt<Integrals<I<T>>> {
        let (terms, tail) = self.truncated(k2, arc)?;
        if let Some(result) = series.compensated(|| {
            self.compensated_moments(k2, (start, end), arc, sin_arc, terms.len(), &tail)
        }) {
            return Ok(result);
        }
        let sin_sum = start.sin.mul(&end.cos).add(&start.cos.mul(&end.sin));
        let cos_sum = start.cos.mul(&end.cos).sub(&start.sin.mul(&end.sin));
        let x1 = k2.mul(&start.sin.square());
        let x2 = k2.mul(&end.sin.square());
        let dx = k2.mul(sin_arc).mul(&sin_sum);
        let mut p = k2.mul(&start.sin).mul(&start.cos);
        let mut dp = k2.mul(sin_arc).mul(&cos_sum);
        let mut moment = arc.clone();
        let (mut length, mut longitude, mut jacobi) = (Sum::new(), Sum::new(), Sum::new());
        for (index, c) in terms.iter().enumerate() {
            let j = index + 1;
            moment = moment
                .mul(k2)
                .times((2 * j - 1) as f64)
                .sub(&dp)
                .over(2 * j);
            length.push(&moment.mul(&c.i1));
            longitude.push(&moment.mul(&c.i3));
            jacobi.push(&moment.mul(&c.j));
            dp = dp.mul(&x2).add(&p.mul(&dx));
            p = p.mul(&x1);
        }
        // Sum the smaller corrections before adding the leading arc.
        // Any width in the period is amplified on multi-turn walks.
        length.push(arc);
        longitude.push(arc);
        Ok(Integrals {
            i1: length.finish().widen(&tail),
            i3: longitude.finish().widen(&tail),
            j: jacobi.finish().widen(&tail),
        })
    }

    // Cache the full coefficient enclosures, including any uncertainty
    // in flattening. The index of the first moment is one.
    fn moment_terms(&self) -> &[MomentTerm] {
        self.compensated.get_or_init(|| {
            self.terms
                .iter()
                .enumerate()
                .map(|(index, c)| MomentTerm {
                    i1: c.i1.reduced_ball(),
                    i3: c.i3.reduced_ball(),
                    j: c.j.reduced_ball(),
                    reciprocal: exact(1.).div(exact((2 * index + 2) as f64)).unwrap(),
                })
                .collect()
        })
    }

    // Evaluate the same recurrence with one propagated error radius.
    // Keep the interval version for tiny arguments where the absolute
    // underflow allowance of ball arithmetic could hide the result.
    fn compensated_moments(
        &self,
        k2: &I<T>,
        (start, end): (&Angle<T>, &Angle<T>),
        arc: &I<T>,
        sin_arc: &I<T>,
        degree: usize,
        tail: &I<T>,
    ) -> Option<Integrals<I<T>>> {
        if !T::EXACT_F64
            || k2.midpoint().abs() < 1e-75
            || arc.midpoint().abs() < 1e-75
            || !(k2.abs_upper() < 0.05 && arc.abs_upper() < 8.)
            || ![sin_arc, &start.sin, &start.cos, &end.sin, &end.cos]
                .iter()
                .all(|value| value.abs_upper() < 2.)
        {
            return None;
        }
        let path = MomentArc {
            k2: k2.reduced_ball(),
            start: (start.sin.reduced_ball(), start.cos.reduced_ball()),
            end: (end.sin.reduced_ball(), end.cos.reduced_ball()),
            arc: arc.reduced_ball(),
            sin_arc: sin_arc.reduced_ball(),
        };
        let values = self.sum_moments(&path, degree, tail.abs_upper());
        Some(Integrals {
            i1: values.i1.tight_interval()?,
            i3: values.i3.tight_interval()?,
            j: values.j.tight_interval()?,
        })
    }

    // Retain the low limbs in the residual. Only the degree selection
    // and the geometric series bound need outward-rounded intervals.
    pub(super) fn bounded_moments(&self, path: &MomentArc) -> Option<Integrals<Ball>> {
        let (terms, tail) = self
            .truncated(&path.k2.tight_interval()?, &path.arc.tight_interval()?)
            .ok()?;
        Some(self.sum_moments(path, terms.len(), tail.abs_upper()))
    }

    fn sum_moments(&self, path: &MomentArc, degree: usize, error: f64) -> Integrals<Ball> {
        let (k, t, s) = (path.k2, path.arc, path.sin_arc);
        let (s1, c1) = path.start;
        let (s2, c2) = path.end;
        let x1 = k * (s1 * s1);
        let x2 = k * (s2 * s2);
        let ks = k * s;
        let dx = ks * (s1 * c2 + c1 * s2);
        let mut p = k * s1 * c1;
        let mut dp = ks * (c1 * c2 - s1 * s2);
        let mut moment = t;
        let (mut length, mut longitude, mut jacobi) = (exact(0.), exact(0.), exact(0.));
        for (index, term) in self.moment_terms()[..degree].iter().enumerate() {
            moment = (moment * k * exact((2 * index + 1) as f64) - dp) * term.reciprocal;
            length = length + moment * term.i1;
            longitude = longitude + moment * term.i3;
            jacobi = jacobi + moment * term.j;
            dp = dp * x2 + p * dx;
            p = p * x1;
        }
        // Add the truncation allowance before rounding either endpoint.
        Integrals {
            i1: (t + length).widen(error),
            i3: (t + longitude).widen(error),
            j: jacobi.widen(error),
        }
    }

    // Propose u = sin α₀ by fixed-point iteration on f u I₃ = gap.
    // No precision claim depends on convergence. Distance::symmetric_arc
    // checks the domain and the full interval residual independently.
    pub(super) fn half_turn_guess(&self, gap: f64) -> f64 {
        let x = gap / (self.flattening * std::f64::consts::PI);
        let mut u = x.min(1.);
        let ep2 = self.ep2.midpoint();
        for _ in 0..8 {
            let k2 = ep2 * (1. - u * u);
            let mut moment = 1.;
            let mut correction = 0.;
            for (index, c) in self.terms.iter().enumerate() {
                let j = (index + 1) as f64;
                moment *= k2 * (2. * j - 1.) / (2. * j);
                correction += moment * c.i3.midpoint();
            }
            let next = (x / (1. + correction)).min(1.);
            if u == next {
                break;
            }
            u = next;
        }
        u
    }

    /// Over a half turn all boundary terms vanish. Starting at M₀ = π,
    /// Mⱼ = Mⱼ₋₁ k²(2j−1)/(2j). Apply those factors in reverse order
    /// to sum both corrections without computing J or the endpoint terms.
    pub(super) fn half_turn(&self, k2: &I<T>) -> Attempt<HalfTurn<T>> {
        let pi = I::pi();
        let (terms, tail) = self.truncated(k2, &pi)?;
        let (mut i1, mut i3) = (I::from(0.), I::from(0.));
        for (index, c) in terms.iter().enumerate().rev() {
            let j = index + 1;
            let factor = k2.times((2 * j - 1) as f64).over(2 * j);
            i1 = factor.mul(&i1.add(&c.i1));
            i3 = factor.mul(&i3.add(&c.i3));
        }
        let integral = |x: I<T>| pi.add(&pi.mul(&x)).widen(&tail);
        Ok(HalfTurn {
            i1: integral(i1),
            i3: integral(i3),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numeric::{Double, Fixed};

    fn integrals<T: Endpoint>(
        model: &Model<T>,
        k2: &I<T>,
        arc: &I<T>,
        series: Series,
    ) -> Integrals<I<T>> {
        let origin = I::from(-1.125);
        let start = Angle::radians(&origin).unwrap();
        let end = Angle::radians(&origin.add(arc)).unwrap();
        let rotation = Angle::radians(arc).unwrap();
        model
            .integrate(k2, &start, &end, arc, &rotation.sin, series)
            .unwrap()
    }

    #[test]
    fn compensated_integrals_enclose_both_ends_of_the_input_ranges() {
        fn check<T: Endpoint>() {
            let r = 2_f64.powi(-50);
            for (f, k, t) in [
                (0.02, 0.0412, 6.2),
                (-0.02, -0.0388, -2.8),
                (0.02, 1. / 128. - r, 1.125),
                (-0.02, -1. / 128. + r, std::f64::consts::PI),
                (0.02, 0.006, 2_f64.powi(-42)),
                (-0.02, -1e-12, -0.25),
            ] {
                let model = Model::<T>::new(f);
                let reference = Model::<Fixed<256>>::new(f);
                let k2 = I::from(k).widen(&I::from(r));
                let arc = I::from(t).widen(&I::from(r));
                let got = integrals(&model, &k2, &arc, Series::Compensated);
                assert!(model.compensated.get().is_some());
                for dk in [-r, r] {
                    for dt in [-r, r] {
                        let k2 = I::from(k).add(&I::from(dk));
                        let arc = I::from(t).add(&I::from(dt));
                        let target = integrals(&reference, &k2, &arc, Series::Interval);
                        for (actual, expected) in [
                            (&got.i1, target.i1),
                            (&got.i3, target.i3),
                            (&got.j, target.j),
                        ] {
                            let high = expected.midpoint();
                            let low = expected.sub(&I::from(high)).binary64();
                            assert!(actual.encloses(&I::from(high).add(&low.extend())));
                        }
                    }
                }
            }
        }
        check::<f64>();
        check::<Double>();
    }

    #[test]
    fn tiny_inputs_and_fixed_point_keep_interval_moments() {
        fn check<T: Endpoint>(k: f64, t: f64) {
            let model = Model::<T>::new(0.02);
            let run = |series| integrals(&model, &I::from(k), &I::from(t), series);
            let expected = run(Series::Interval);
            let actual = run(Series::Compensated);
            assert!(model.compensated.get().is_none());
            assert!(actual.i1 == expected.i1 && actual.i3 == expected.i3 && actual.j == expected.j);
        }
        check::<f64>(0.006, 1e-210);
        check::<Double>(1e-210, 0.5);
        check::<Fixed<128>>(0.006, 0.5);
        check::<Fixed<256>>(0.006, 0.5);
    }

    #[test]
    fn half_turn_encloses_the_general_integrals_at_higher_precision() {
        let equator = Angle::degrees(0.).unwrap();
        for f in [-0.02, 1. / 298.257_223_563, 0.02] {
            let binary = Model::<f64>::new(f);
            let wide = Model::<Fixed<256>>::new(f);
            for u in [0., 0.33, 0.99, 1.] {
                let k2 = binary.ep2.mul(&I::from(1.).sub(&I::from(u).square()));
                let half = binary.half_turn(&k2).unwrap();
                let k2 = wide.ep2.mul(&I::from(1.).sub(&I::from(u).square()));
                let full = wide
                    .integrate(
                        &k2,
                        &equator,
                        &equator,
                        &I::pi(),
                        &I::from(0.),
                        Series::Interval,
                    )
                    .unwrap();
                assert!(half.i1.extend().encloses(&full.i1));
                assert!(half.i3.extend().encloses(&full.i3));
            }
        }
    }
}
