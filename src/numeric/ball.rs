//! Carry one absolute error radius through each operation. By default the
//! centre has the precision of a double-double interval endpoint. A first
//! pass for explicit measurement limits can use just the leading limb.
//! All arguments are dimensionless. See docs/math.md for the rounding budget.
use super::{Endpoint, Interval, interval::two_sum, lanes::Lanes};
use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug)]
pub(crate) struct Ball<T = f64, const COMPENSATED: bool = true> {
    pub value: T,
    low: T,
    error: T,
}

pub(crate) const fn exact(value: f64) -> Ball {
    Ball {
        value,
        low: 0.,
        error: 0.,
    }
}

// Split only where lanes need different polynomial degrees or quadrature
// rules. A lane always gets the same expression it would evaluate alone.
#[cfg_attr(not(debug_assertions), inline(always))]
pub(crate) fn by_order<T: Lanes, const C: bool, O: Copy + Eq>(
    limit: T,
    order: impl Fn(f64) -> O,
    evaluate: impl Fn(O) -> Option<(Ball<T, C>, Ball<T, C>)>,
) -> Option<(Ball<T, C>, Ball<T, C>)> {
    let rule = |i| order(limit.lane(i));
    let mut result = None;
    for i in 0..T::WIDTH {
        let n = rule(i);
        if (0..i).any(|j| rule(j) == n) {
            continue;
        }
        let (a, b) = evaluate(n)?;
        let choose = |x: Ball<T, C>, y: Ball<T, C>| {
            Ball::from_fn(|j| if rule(j) == n { x.lane(j) } else { y.lane(j) })
        };
        result = Some(match result {
            None => (a, b),
            Some((c, d)) => (choose(a, c), choose(b, d)),
        });
    }
    result
}

impl Ball {
    pub const PI: Self = Self {
        value: std::f64::consts::PI,
        low: 1.224_646_799_147_353_2e-16,
        error: 3e-32,
    };
}

impl<const C: bool> Ball<f64, C> {
    fn finite(self) -> bool {
        self.value.is_finite() && self.low.is_finite() && self.error.is_finite()
    }

    // Include the radius in the correction before adding it to the
    // leading limb. Rounding the centre to binary64 first can cost an
    // extra ulp at each endpoint, even for tiny nonzero radii.
    pub(super) fn angle_interval<T: Endpoint>(self) -> Option<Interval<T>> {
        if T::BITS != 53 {
            return self.interval();
        }
        self.finite().then(|| {
            let correction = Interval::from(self.low).widen(&Interval::from(self.error));
            Interval::from(self.value).add(&correction)
        })
    }

    pub fn interval<T: Endpoint>(self) -> Option<Interval<T>> {
        if !self.finite() {
            return None;
        }
        Some(
            Interval::from(self.value)
                .add(&Interval::from(self.low))
                .widen(&Interval::from(self.error)),
        )
    }
}

impl<T: Lanes, const C: bool> Ball<T, C> {
    #[inline(always)]
    pub fn from_fn(f: impl Fn(usize) -> Ball<f64, C>) -> Self {
        Self {
            value: T::from_fn(|i| f(i).value),
            low: T::from_fn(|i| f(i).low),
            error: T::from_fn(|i| f(i).error),
        }
    }

    #[inline(always)]
    pub fn lane(self, i: usize) -> Ball<f64, C> {
        Ball {
            value: self.value.lane(i),
            low: self.low.lane(i),
            error: self.error.lane(i),
        }
    }

    #[inline(always)]
    pub fn exact(value: T) -> Self {
        Self {
            value,
            low: T::splat(0.),
            error: T::splat(0.),
        }
    }

    #[inline(always)]
    pub fn splat(value: Ball) -> Self {
        // Shared constants and model parameters are compensated. Charge
        // their low limbs when importing them into a binary64 calculation.
        Self {
            value: T::splat(value.value),
            low: T::splat(if C { value.low } else { 0. }),
            error: T::splat(if C { value.error } else { value.radius() }),
        }
    }

    // 1e-30 exceeds 64u² for rounding the correction. A binary64 centre
    // pays 2u instead. The absolute allowance covers subnormal errors even
    // after division by the smallest allowed denominator.
    #[inline(always)]
    fn rounded(high: T, low: T, scale: T, propagated: T) -> Self {
        let (value, low) = if C {
            two_sum(high, low)
        } else {
            (high, T::splat(0.))
        };
        let rounding = if C { 1e-30 } else { f64::EPSILON };
        Self {
            value,
            low,
            error: (propagated + scale * rounding + 1e-200) * (1. + 32. * f64::EPSILON),
        }
    }

    #[inline(always)]
    pub fn widen(self, by: T) -> Self {
        Self {
            error: (self.error + by.abs() + 1e-200) * (1. + 32. * f64::EPSILON),
            ..self
        }
    }

    /// Error about the leading binary64 value alone.
    pub fn radius(self) -> T {
        (self.error + self.low.abs() + 1e-200) * (1. + 32. * f64::EPSILON)
    }

    /// Upper bound on the absolute value. The 32-epsilon margin
    /// includes the low part of the normalised centre.
    pub fn upper(self) -> T {
        (self.value.abs() + self.error + 1e-200) * (1. + 32. * f64::EPSILON)
    }

    #[inline(always)]
    pub fn div(self, b: Self) -> Option<Self> {
        let min = b.error * 2. + 1e-60;
        let denom = b.value.checked(|i| b.value.lane(i) > min.lane(i))?;
        let q = self.value / denom;
        let rem = (-q).mul_add(denom, self.value);
        let low = (rem + self.low - q * b.low) / denom;
        let error = (self.error + q.abs() * b.error) / (denom - b.error);
        Some(Self::rounded(q, low, q.abs(), error))
    }

    #[inline(always)]
    pub fn sqrt(self) -> Option<Self> {
        let min = self.error * 2. + 1e-60;
        let value = self.value.checked(|i| self.value.lane(i) > min.lane(i))?;
        let h = value.sqrt();
        let low = ((-h).mul_add(h, value) + self.low) / (h * 2.);
        Some(Self::rounded(h, low, h, self.error / h))
    }
}

impl<T: Lanes, const C: bool> Neg for Ball<T, C> {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self {
            value: -self.value,
            low: -self.low,
            error: self.error,
        }
    }
}
impl<T: Lanes, const C: bool> Add for Ball<T, C> {
    type Output = Self;
    #[inline(always)]
    fn add(self, b: Self) -> Self {
        let (h, l) = two_sum(self.value, b.value);
        Self::rounded(
            h,
            (self.low + b.low) + l,
            self.value.abs() + b.value.abs(),
            self.error + b.error,
        )
    }
}
impl<T: Lanes, const C: bool> Sub for Ball<T, C> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, b: Self) -> Self {
        self + -b
    }
}
impl<T: Lanes, const C: bool> Mul for Ball<T, C> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, b: Self) -> Self {
        let h = self.value * b.value;
        // TwoProductFMA (Ogita et al., 2005, Algorithm 3.5) recovers
        // the leading product's residual up to underflow.
        let l = self.value.mul_add(b.value, -h);
        let error = self.error * (b.value.abs() + b.error) + self.value.abs() * b.error;
        Self::rounded(
            h,
            l + (self.value * b.low + self.low * b.value),
            h.abs(),
            error,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numeric::Fixed;

    #[test]
    fn radius_covers_rounding_and_existing_input_widths() {
        let values = [
            exact(0.),
            exact(f64::from_bits(1)),
            exact(-1e-125),
            exact(3e-59),
            exact(1.).div(exact(3.)).unwrap(),
            Ball::PI,
            Ball::PI.widen(0.9),
            (exact(1.) + exact(1e-16)).widen(1e-22),
        ];
        check(&values);
        let binary = values.map(Ball::<f64, false>::splat);
        check(&binary);
        for (a, b) in values.into_iter().zip(binary) {
            assert!(
                b.interval::<Fixed<1100>>()
                    .unwrap()
                    .encloses(&a.interval().unwrap())
            );
        }
        let unresolved = exact(1.).widen(1.);
        assert!(unresolved.sqrt().is_none());
        assert!(exact(1.).div(unresolved).is_none());
    }

    fn check<const C: bool>(values: &[Ball<f64, C>]) {
        // Enough fractional bits to keep even subnormal inputs exact.
        let reference = |x: Ball<f64, C>| x.interval::<Fixed<1100>>().unwrap();
        for &a in values {
            let x = reference(a);
            if let Some(root) = a.sqrt() {
                assert!(reference(root).encloses(&x.sqrt().unwrap()));
            }
            for &b in values {
                let y = reference(b);
                assert!(reference(a + b).encloses(&x.add(&y)));
                assert!(reference(a - b).encloses(&x.sub(&y)));
                assert!(reference(a * b).encloses(&x.mul(&y)));
                if let Some(quotient) = a.div(b) {
                    assert!(reference(quotient).encloses(&x.div(&y).unwrap()));
                }
            }
        }
    }
}
