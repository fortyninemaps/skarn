//! A short calculation uses the same double-double centre as the interval
//! endpoints, carrying one absolute error radius through each operation.
//! All arguments are dimensionless. See ALGO.md for the rounding budget.
use super::{Endpoint, Interval, interval::two_sum};
use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug)]
pub(crate) struct Ball {
    pub value: f64,
    low: f64,
    error: f64,
}

pub(crate) const fn exact(value: f64) -> Ball {
    Ball {
        value,
        low: 0.,
        error: 0.,
    }
}

impl Ball {
    pub const PI: Self = Self {
        value: std::f64::consts::PI,
        low: 1.224_646_799_147_353_2e-16,
        error: 3e-32,
    };

    // 1e-30 exceeds 64u² for rounding the correction. The small absolute allowance
    // includes subnormal errors even after division by the smallest
    // allowed denominator. Compensate for rounding the radius itself.
    #[inline(always)]
    fn rounded(high: f64, low: f64, scale: f64, propagated: f64) -> Self {
        let (value, low) = two_sum(high, low);
        Self {
            value,
            low,
            error: (propagated + scale * 1e-30 + 1e-200) * (1. + 32. * f64::EPSILON),
        }
    }

    #[inline(always)]
    pub fn widen(self, by: f64) -> Self {
        Self {
            error: (self.error + by.abs() + 1e-200) * (1. + 32. * f64::EPSILON),
            ..self
        }
    }

    /// Error about the leading binary64 value alone.
    pub fn radius(self) -> f64 {
        (self.error + self.low.abs() + 1e-200) * (1. + 32. * f64::EPSILON)
    }

    /// Upper bound on the absolute value. The 32-epsilon margin
    /// includes the low part of the normalised centre.
    pub fn upper(self) -> f64 {
        (self.value.abs() + self.error + 1e-200) * (1. + 32. * f64::EPSILON)
    }

    pub fn interval<T: Endpoint>(self) -> Option<Interval<T>> {
        if !(self.value.is_finite() && self.low.is_finite() && self.error.is_finite()) {
            return None;
        }
        Some(
            Interval::from(self.value)
                .add(&Interval::from(self.low))
                .widen(&Interval::from(self.error)),
        )
    }

    #[inline(always)]
    pub fn div(self, b: Self) -> Option<Self> {
        if b.value <= 2. * b.error + 1e-60 {
            return None;
        }
        let q = self.value / b.value;
        let rem = (-q).mul_add(b.value, self.value);
        let low = (rem + self.low - q * b.low) / b.value;
        let error = (self.error + q.abs() * b.error) / (b.value - b.error);
        Some(Self::rounded(q, low, q.abs(), error))
    }

    #[inline(always)]
    pub fn sqrt(self) -> Option<Self> {
        if self.value <= 2. * self.error + 1e-60 {
            return None;
        }
        let h = self.value.sqrt();
        let low = ((-h).mul_add(h, self.value) + self.low) / (2. * h);
        Some(Self::rounded(h, low, h, self.error / h))
    }
}

impl Neg for Ball {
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
impl Add for Ball {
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
impl Sub for Ball {
    type Output = Self;
    #[inline(always)]
    fn sub(self, b: Self) -> Self {
        self + -b
    }
}
impl Mul for Ball {
    type Output = Self;
    #[inline(always)]
    fn mul(self, b: Self) -> Self {
        let h = self.value * b.value;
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
        // Enough fractional bits to keep even subnormal inputs exact.
        let reference = |x: Ball| x.interval::<Fixed<1100>>().unwrap();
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
        for a in values {
            let x = reference(a);
            if let Some(root) = a.sqrt() {
                assert!(reference(root).encloses(&x.sqrt().unwrap()));
            }
            for b in values {
                let y = reference(b);
                assert!(reference(a + b).encloses(&x.add(&y)));
                assert!(reference(a - b).encloses(&x.sub(&y)));
                assert!(reference(a * b).encloses(&x.mul(&y)));
                if let Some(quotient) = a.div(b) {
                    assert!(reference(quotient).encloses(&x.div(&y).unwrap()));
                }
            }
        }
        let unresolved = exact(1.).widen(1.);
        assert!(unresolved.sqrt().is_none());
        assert!(exact(1.).div(unresolved).is_none());
    }
}
