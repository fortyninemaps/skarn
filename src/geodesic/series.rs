//! Karney (2013), eqs. (7)–(9) and (40), defines the auxiliary-sphere
//! integrals I₁, I₃ and J. Skarn integrates all three by the bounded
//! power-moment recurrence in ALGO.md. See CITATIONS.md for references.
use super::area::Authalic;
use crate::numeric::{Angle, Attempt, Endpoint, Interval as I, Sum};
use std::sync::OnceLock;

pub(crate) struct Model<T> {
    // A fixed-point enclosure of a tiny nonzero f may include zero.
    // The input itself determines which cut locus to check.
    pub flattening: f64,
    pub f: I<T>,
    pub b: I<T>, // polar radius in units of the equatorial radius
    pub ep2: I<T>,
    terms: Vec<Coefficients<T>>,
    pub(super) authalic: OnceLock<Authalic<T>>,
}

struct Coefficients<T> {
    i1: I<T>,
    i3: I<T>,
    j: I<T>,
}

pub(super) struct Integrals<T> {
    pub i1: I<T>,
    pub i3: I<T>,
    pub j: I<T>,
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
            authalic: OnceLock::new(),
        }
    }

    pub fn reduced_latitude(&self, degrees: f64) -> Attempt<(Angle<T>, I<T>)> {
        let phi = Angle::degrees(degrees)?;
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

    /// Integrate from sigma1 to sigma2. Form endpoint differences via
    /// sin(sigma2-sigma1) so the recurrence also works on tiny arcs.
    pub(super) fn integrate(
        &self,
        k2: &I<T>,
        start: &Angle<T>,
        end: &Angle<T>,
        arc: &I<T>,
        sin_arc: &I<T>,
    ) -> Attempt<Integrals<T>> {
        let sin_sum = start.sin.mul(&end.cos).add(&start.cos.mul(&end.sin));
        let cos_sum = start.cos.mul(&end.cos).sub(&start.sin.mul(&end.sin));
        let x1 = k2.mul(&start.sin.square());
        let x2 = k2.mul(&end.sin.square());
        let dx = k2.mul(sin_arc).mul(&sin_sum);
        let mut p = k2.mul(&start.sin).mul(&start.cos);
        let mut dp = k2.mul(sin_arc).mul(&cos_sum);
        let mut moment = arc.clone();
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
        let (mut length, mut longitude, mut jacobi) = (Sum::new(), Sum::new(), Sum::new());
        for (index, c) in self.terms[..degree].iter().enumerate() {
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

    /// Over a half turn all boundary terms vanish, including at a vertex.
    pub(super) fn half_turn(&self, k2: &I<T>) -> Attempt<Integrals<T>> {
        let equator = Angle {
            sin: I::from(0.),
            cos: I::from(1.),
        };
        self.integrate(k2, &equator, &equator, &I::pi(), &I::from(0.))
    }
}
