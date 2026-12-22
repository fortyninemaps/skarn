//! Outward-rounded arithmetic for dimensionless, range-reduced inputs.
//! The fast path uses adjacent binary64 numbers. Fixed-point retries
//! use integer endpoints in units of 2^-P for exact summation.
use super::{Attempt, Failure};
use num_bigint::{BigInt, Sign};
use num_integer::Integer;
use num_traits::ToPrimitive;

pub(crate) trait Endpoint: Clone + PartialOrd {
    const BITS: usize;
    const EXACT_F64: bool = false;
    fn input(value: f64, up: bool) -> Self;
    fn pi(up: bool) -> Self;
    fn estimate(&self) -> f64;
    fn neg(&self) -> Self;
    fn add(&self, rhs: &Self, up: bool) -> Self;
    fn mul(&self, rhs: &Self, up: bool) -> Self;
    fn div(&self, rhs: &Self, up: bool) -> Self;
    fn sqrt(&self, up: bool) -> Self;
    fn accumulate(&mut self, correction: &mut Self, term: &Self, up: bool);
}

// Rust 1.85 predates f64::next_up and next_down.
pub(super) fn adjacent(x: f64, up: bool) -> f64 {
    if x == 0.0 {
        return f64::from_bits(1).copysign(if up { 1.0 } else { -1.0 });
    }
    if up == x.is_sign_positive() {
        f64::from_bits(x.to_bits() + 1)
    } else {
        f64::from_bits(x.to_bits() - 1)
    }
}

// For products in this range the last of the 106 possible product bits
// still fits in a subnormal. A zero FMA residual then proves exactness.
// Below it the residual itself may have underflowed to zero.
fn directed(value: f64, residual: f64, product: f64, up: bool) -> f64 {
    let uncertain = residual == 0.0 && product.abs() < f64::from_bits(73 << 52);
    if uncertain && value == 0.0 && up == value.is_sign_negative() {
        // A signed zero from underflow still gives the sign of the product.
        value
    } else if uncertain || (residual != 0.0 && residual.is_sign_positive() == up) {
        adjacent(value, up)
    } else {
        value
    }
}

/// Knuth's TwoSum (Ogita et al., 2005, Algorithm 3.1). This transform
/// is error-free for finite sums with no overflow.
#[inline(always)]
pub(crate) fn two_sum<T: super::lanes::Lanes>(a: T, b: T) -> (T, T) {
    let s = a + b;
    let b_high = s - a;
    (s, (a - (s - b_high)) + (b - b_high))
}

impl Endpoint for f64 {
    const BITS: usize = 53;
    const EXACT_F64: bool = true;

    fn input(value: f64, _: bool) -> Self {
        value
    }
    fn pi(up: bool) -> Self {
        let pi = std::f64::consts::PI;
        if up { adjacent(pi, true) } else { pi }
    }
    fn estimate(&self) -> f64 {
        *self
    }
    fn neg(&self) -> Self {
        -*self
    }

    fn add(&self, rhs: &Self, up: bool) -> Self {
        let (sum, residual) = two_sum(*self, *rhs);
        if residual != 0.0 && residual.is_sign_positive() == up {
            adjacent(sum, up)
        } else {
            sum
        }
    }

    fn mul(&self, rhs: &Self, up: bool) -> Self {
        let product = self * rhs;
        if *self == 0.0 || *rhs == 0.0 || self.abs() == 1.0 || rhs.abs() == 1.0 {
            product
        } else {
            // TwoProductFMA (Ogita et al., 2005, Algorithm 3.5).
            // directed also handles a residual lost to underflow.
            directed(product, self.mul_add(*rhs, -product), product, up)
        }
    }

    fn div(&self, rhs: &Self, up: bool) -> Self {
        if *self == 0.0 || *rhs == 1.0 {
            return *self;
        }
        let quotient = self / rhs;
        directed(quotient, (-quotient).mul_add(*rhs, *self), *self, up)
    }

    fn sqrt(&self, up: bool) -> Self {
        if *self == 0.0 {
            return 0.0;
        }
        let root = f64::sqrt(*self);
        directed(root, (-root).mul_add(root, *self), *self, up)
    }

    fn accumulate(&mut self, correction: &mut Self, term: &Self, up: bool) {
        let (sum, tail) = two_sum(*self, *term);
        *self = sum;
        *correction = correction.add(&tail, up);
    }
}

#[derive(Clone, PartialEq, PartialOrd)]
pub(crate) struct Fixed<const P: usize>(BigInt);

impl<const P: usize> Fixed<P> {
    fn shift(value: BigInt, shift: usize, up: bool) -> Self {
        // Arithmetic right shift rounds toward negative infinity.
        if up {
            Self(-((-value) >> shift))
        } else {
            Self(value >> shift)
        }
    }
}

impl<const P: usize> Endpoint for Fixed<P> {
    const BITS: usize = P;
    fn input(value: f64, up: bool) -> Self {
        let (fraction, exponent) = libm::frexp(value);
        let mantissa = BigInt::from((fraction * (1_u64 << 53) as f64) as i64);
        let shift = exponent + P as i32 - 53;
        if shift >= 0 {
            Self(mantissa << shift as usize)
        } else {
            Self::shift(mantissa, (-shift) as usize, up)
        }
    }

    fn pi(up: bool) -> Self {
        // floor(pi * 2^256), independently reproducible by Machin's formula.
        let pi = BigInt::parse_bytes(
            b"3243f6a8885a308d313198a2e03707344a4093822299f31d0082efa98ec4e6c89",
            16,
        )
        .unwrap();
        Self((pi >> (256 - P)) + u8::from(up))
    }

    fn estimate(&self) -> f64 {
        // Endpoint agreement certifies rounding. BigInt::to_f64 in
        // num-bigint 0.4.8 can miss low bits and break monotonicity.
        // Keep 53 bits, stopping at 2^-1074 for subnormal results.
        let magnitude = self.0.magnitude();
        let shift = magnitude
            .bits()
            .saturating_sub(53)
            .max(P.saturating_sub(1074) as u64);
        let mut significand = (magnitude >> shift).to_u64().unwrap();
        if shift > 0 && magnitude.bit(shift - 1) {
            // Exactly halfway iff the rounding bit is the lowest set bit.
            let tie = magnitude.trailing_zeros() == Some(shift - 1);
            if !tie || significand & 1 != 0 {
                significand += 1;
            }
        }
        // Even a carry to 2^53 converts exactly.
        let value = libm::scalbn(significand as f64, shift as i32 - P as i32);
        if self.0.sign() == Sign::Minus {
            -value
        } else {
            value
        }
    }

    fn neg(&self) -> Self {
        Self(-&self.0)
    }
    fn add(&self, rhs: &Self, _: bool) -> Self {
        Self(&self.0 + &rhs.0)
    }
    fn mul(&self, rhs: &Self, up: bool) -> Self {
        Self::shift(&self.0 * &rhs.0, P, up)
    }
    fn div(&self, rhs: &Self, up: bool) -> Self {
        let numerator = &self.0 << P;
        if up {
            Self(numerator.div_ceil(&rhs.0))
        } else {
            Self(numerator.div_floor(&rhs.0))
        }
    }

    fn sqrt(&self, up: bool) -> Self {
        let scaled = &self.0 << P;
        let root = scaled.sqrt();
        let increment = up && &root * &root != scaled;
        Self(root + u8::from(increment))
    }

    fn accumulate(&mut self, _: &mut Self, term: &Self, _: bool) {
        self.0 += &term.0;
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Interval<T> {
    lo: T,
    hi: T,
}

impl<T: Endpoint> From<f64> for Interval<T> {
    fn from(value: f64) -> Self {
        debug_assert!(value.is_finite());
        Self {
            lo: T::input(value, false),
            hi: T::input(value, true),
        }
    }
}

impl Interval<f64> {
    /// A binary64 endpoint can fall between two fixed-point grid points.
    pub(crate) fn extend<T: Endpoint>(self) -> Interval<T> {
        Interval {
            lo: T::input(self.lo, false),
            hi: T::input(self.hi, true),
        }
    }
}

impl<T: Endpoint> Interval<T> {
    pub(crate) fn pi() -> Self {
        Self {
            lo: T::pi(false),
            hi: T::pi(true),
        }
    }

    /// Project both endpoints to the output scale before deciding
    /// whether rounding or a range boundary is resolved.
    pub(crate) fn scaled_endpoints(&self, exponent: i32) -> (f64, f64) {
        let project = |x: &T| {
            let estimate = x.estimate();
            let rounded = libm::scalbn(estimate, exponent);
            if T::BITS > 53 && exponent < 0 && rounded.abs() <= f64::MIN_POSITIVE {
                // Scaling a rounded estimate into the subnormal range can
                // create a spurious tie. Compare the original endpoint to
                // that midpoint, in the original units (half a step is
                // 2^-1075 at the output scale).
                let residual = estimate - libm::scalbn(rounded, -exponent);
                if residual.abs() == libm::scalbn(1., -1075 - exponent) {
                    let tie = T::input(estimate, false);
                    if (residual > 0. && x > &tie) || (residual < 0. && x < &tie) {
                        return adjacent(rounded, residual > 0.);
                    }
                }
            }
            rounded
        };
        (project(&self.lo), project(&self.hi))
    }

    pub(crate) fn midpoint(&self) -> f64 {
        (self.lo.estimate() + self.hi.estimate()) * 0.5
    }

    /// Enclose a range-reduced interval in binary64. Each wider
    /// endpoint rounds to nearest, so one outward step suffices.
    pub(crate) fn binary64(&self) -> Interval<f64> {
        let (lo, hi) = (self.lo.estimate(), self.hi.estimate());
        if T::BITS == 53 {
            Interval { lo, hi }
        } else {
            Interval {
                lo: adjacent(lo, false),
                hi: adjacent(hi, true),
            }
        }
    }

    /// Upper bound on the magnitude, including any conversion error.
    pub(crate) fn abs_upper(&self) -> f64 {
        self.abs().binary64().hi
    }

    /// Centre a bounded interval on two binary64 values. Both midpoint
    /// choices are proposals. Outward subtraction bounds the remainder.
    pub(crate) fn reduced_ball(&self) -> super::ball::Ball {
        use super::ball::exact;
        let high = self.midpoint();
        let rest = self.sub(&Self::from(high));
        if T::BITS == 53 {
            return exact(high).widen(rest.abs().hi.estimate());
        }
        let low = rest.midpoint();
        let error = rest.sub(&Self::from(low)).abs_upper();
        (exact(high) + exact(low)).widen(error)
    }

    /// Choose a working point without rounding a wide iterate to binary64.
    /// Only use this for a guess. Its residual must be checked independently.
    pub(crate) fn center(&self) -> Self {
        let value = self
            .lo
            .add(&self.hi, false)
            .div(&T::input(2.0, false), false);
        Self {
            lo: value.clone(),
            hi: value,
        }
    }

    pub(crate) fn encloses(&self, inner: &Self) -> bool {
        self.lo <= inner.lo && inner.hi <= self.hi
    }

    pub(crate) fn at_least(&self, value: f64) -> bool {
        self.lo >= T::input(value, true)
    }

    pub(crate) fn positive(&self) -> bool {
        self.lo > T::input(0.0, false)
    }
    pub(crate) fn negative(&self) -> bool {
        self.hi < T::input(0.0, false)
    }
    pub(crate) fn is_zero(&self) -> bool {
        self.lo == self.hi && self.lo == T::input(0.0, false)
    }
    pub(crate) fn below(&self, other: &Self) -> bool {
        self.hi < other.lo
    }

    pub(crate) fn neg(&self) -> Self {
        Self {
            lo: self.hi.neg(),
            hi: self.lo.neg(),
        }
    }

    pub(crate) fn abs(&self) -> Self {
        if self.positive() {
            return self.clone();
        }
        if self.negative() {
            return self.neg();
        }
        Self {
            lo: T::input(0.0, false),
            hi: larger(self.lo.neg(), self.hi.clone()),
        }
    }

    pub(crate) fn add(&self, b: &Self) -> Self {
        Self {
            lo: self.lo.add(&b.lo, false),
            hi: self.hi.add(&b.hi, true),
        }
    }

    pub(crate) fn sub(&self, b: &Self) -> Self {
        self.add(&b.neg())
    }

    pub(crate) fn widen(&self, error: &Self) -> Self {
        let r = error.abs().hi;
        Self {
            lo: self.lo.add(&r.neg(), false),
            hi: self.hi.add(&r, true),
        }
    }

    pub(crate) fn times(&self, b: f64) -> Self {
        if T::EXACT_F64 {
            // Both floating point representations store b exactly.
            let scalar = T::input(b, false);
            let (lo, hi) = if b < 0. {
                (&self.hi, &self.lo)
            } else {
                (&self.lo, &self.hi)
            };
            return Self {
                lo: lo.mul(&scalar, false),
                hi: hi.mul(&scalar, true),
            };
        }
        self.mul(&Self::from(b))
    }

    pub(crate) fn mul(&self, b: &Self) -> Self {
        let zero = T::input(0.0, false);
        if self.lo >= zero {
            let lo = if b.lo >= zero { &self.lo } else { &self.hi };
            let hi = if b.hi >= zero { &self.hi } else { &self.lo };
            Self {
                lo: lo.mul(&b.lo, false),
                hi: hi.mul(&b.hi, true),
            }
        } else if self.hi <= zero {
            let lo = if b.hi >= zero { &self.lo } else { &self.hi };
            let hi = if b.lo >= zero { &self.hi } else { &self.lo };
            Self {
                lo: lo.mul(&b.hi, false),
                hi: hi.mul(&b.lo, true),
            }
        } else if b.lo >= zero {
            Self {
                lo: self.lo.mul(&b.hi, false),
                hi: self.hi.mul(&b.hi, true),
            }
        } else if b.hi <= zero {
            Self {
                lo: self.hi.mul(&b.lo, false),
                hi: self.lo.mul(&b.lo, true),
            }
        } else {
            Self {
                lo: smaller(self.lo.mul(&b.hi, false), self.hi.mul(&b.lo, false)),
                hi: larger(self.lo.mul(&b.lo, true), self.hi.mul(&b.hi, true)),
            }
        }
    }

    pub(crate) fn min(&self, rhs: &Self) -> Self {
        Self {
            lo: smaller(self.lo.clone(), rhs.lo.clone()),
            hi: smaller(self.hi.clone(), rhs.hi.clone()),
        }
    }

    pub(crate) fn max(&self, rhs: &Self) -> Self {
        Self {
            lo: larger(self.lo.clone(), rhs.lo.clone()),
            hi: larger(self.hi.clone(), rhs.hi.clone()),
        }
    }

    pub(crate) fn square(&self) -> Self {
        let x = self.abs();
        x.mul(&x)
    }

    /// Euclidean norm of two range-reduced components. Scale tiny pairs
    /// together to avoid losing the larger square to underflow.
    pub(crate) fn hypot(&self, rhs: &Self) -> Attempt<Self> {
        let (x, y) = (self.abs(), rhs.abs());
        let norm = |x: Self, y: Self| x.mul(&x).add(&y.mul(&y)).sqrt();
        // At 2^-32 the larger square is still 2^64 steps above zero
        // on the coarsest fixed grid, with ample range in binary64.
        let largest = x.hi.estimate().max(y.hi.estimate());
        if largest == 0. || largest >= f64::from_bits((1023 - 32) << 52) {
            return norm(x, y);
        }

        // Only the choice of scale uses an estimate. Keep both powers
        // normal even when the components themselves are subnormal.
        let shift = (-libm::frexp(largest).1).min(1022);
        let scale = libm::scalbn(1., shift);
        Ok(norm(x.times(scale), y.times(scale))?.times(1. / scale))
    }

    pub(crate) fn sqrt(&self) -> Attempt<Self> {
        if self.hi < T::input(0.0, false) {
            return Err(Failure::Retry("square root domain"));
        }
        Ok(Self {
            lo: larger(self.lo.clone(), T::input(0.0, false)).sqrt(false),
            hi: self.hi.sqrt(true),
        })
    }

    pub(crate) fn div(&self, b: &Self) -> Attempt<Self> {
        if !b.positive() {
            return Err(Failure::Retry("positive denominator"));
        }
        let zero = T::input(0.0, false);
        let lo = if self.lo >= zero { &b.hi } else { &b.lo };
        let hi = if self.hi >= zero { &b.lo } else { &b.hi };
        Ok(Self {
            lo: self.lo.div(lo, false),
            hi: self.hi.div(hi, true),
        })
    }

    pub(crate) fn over(&self, integer: usize) -> Self {
        debug_assert!(integer > 0);
        let d = T::input(integer as f64, false);
        Self {
            lo: self.lo.div(&d, false),
            hi: self.hi.div(&d, true),
        }
    }

    /// Compare against the least tolerance anywhere in the interval.
    /// Reinsert the rounded output before measuring its worst error.
    pub(crate) fn accepts(&self, output: f64, absolute: f64, relative: f64) -> bool {
        if !output.is_finite() {
            return false;
        }
        let tolerance = Self::from(absolute).add(&self.abs().times(relative));
        self.sub(&Self::from(output)).abs().hi <= tolerance.lo
    }
}

fn smaller<T: PartialOrd>(a: T, b: T) -> T {
    if a < b { a } else { b }
}
fn larger<T: PartialOrd>(a: T, b: T) -> T {
    if a > b { a } else { b }
}

/// Two compensated sums, one per endpoint. Round the residuals outwards
/// so even cancellation in the correction terms is accounted for.
pub(crate) struct Sum<T> {
    sum: Interval<T>,
    correction: Interval<T>,
}

impl<T: Endpoint> Sum<T> {
    pub(crate) fn new() -> Self {
        Self {
            sum: Interval::from(0.0),
            correction: Interval::from(0.0),
        }
    }

    pub(crate) fn push(&mut self, term: &Interval<T>) {
        self.sum
            .lo
            .accumulate(&mut self.correction.lo, &term.lo, false);
        self.sum
            .hi
            .accumulate(&mut self.correction.hi, &term.hi, true);
    }

    pub(crate) fn finish(self) -> Interval<T> {
        self.sum.add(&self.correction)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_rounding_uses_every_bit_below_the_midpoint() {
        fn check<const P: usize>() {
            // Even and odd lower significands, including a carry into 2.
            for lower in [1., 1. + f64::EPSILON, 2. - f64::EPSILON] {
                let upper = lower + f64::EPSILON;
                let tie = if lower.to_bits() & 1 == 0 {
                    lower
                } else {
                    upper
                };
                let midpoint = Fixed::<P>::input(lower, false).0 + (BigInt::from(1u8) << (P - 53));
                let check_pair = |n: BigInt, lo: f64, hi: f64| {
                    let pair = Interval {
                        lo: Fixed::<P>(&n - 1u8),
                        hi: Fixed::<P>(n),
                    };
                    assert_eq!(pair.scaled_endpoints(0), (lo, hi));
                    assert_eq!(pair.neg().scaled_endpoints(0), (-hi, -lo));
                };
                check_pair(midpoint.clone(), lower, tie);
                // In particular, 2^256 + 2^203 + 2^100 used to round
                // below its immediate predecessor.
                for bit in 0..P - 53 {
                    let n = &midpoint + (BigInt::from(1u8) << bit);
                    check_pair(n, if bit == 0 { tie } else { upper }, upper);
                }
            }
        }
        check::<128>();
        check::<256>();
    }

    #[test]
    fn fixed_rounding_preserves_the_side_of_a_subnormal_midpoint() {
        fn check<const P: usize>(exponent: i32) {
            for lower in [0, 1, (1_u64 << 52) - 1] {
                // The output midpoint is (2 * lower + 1) * 2^-1075.
                let mid = BigInt::from(2 * lower + 1) << (P as i32 - 1075 - exponent);
                let around = Interval {
                    lo: Fixed::<P>(&mid - 1u8),
                    hi: Fixed::<P>(&mid + 1u8),
                };
                let lo = f64::from_bits(lower);
                let hi = f64::from_bits(lower + 1);
                assert_eq!(around.scaled_endpoints(exponent), (lo, hi));
                assert_eq!(around.neg().scaled_endpoints(exponent), (-hi, -lo));
                let tie = Fixed::<P>(mid);
                let even = f64::from_bits(lower + (lower & 1));
                let exact = Interval {
                    lo: tie.clone(),
                    hi: tie,
                };
                assert_eq!(exact.scaled_endpoints(exponent), (even, even));
            }
        }
        check::<128>(-1075);
        check::<256>(-1075);
        check::<1100>(0);
    }

    #[test]
    fn hypot_encloses_tiny_components_at_each_precision() {
        fn check<T: Endpoint>(unit: f64) {
            let x = Interval::<T>::from(-3. * unit);
            let y = Interval::<T>::from(4. * unit);
            let norm = x.hypot(&y).unwrap();
            assert!(norm.positive());
            assert!(norm.encloses(&Interval::from(5. * unit)));

            // Both component intervals include zero. Scaling must
            // preserve that possibility as well as the far corner.
            let zero = Interval::from(0.);
            let norm = zero.widen(&x).hypot(&zero.widen(&y)).unwrap();
            assert!(norm.encloses(&zero));
            assert!(norm.encloses(&Interval::from(5. * unit)));
        }
        check::<f64>(f64::from_bits(1));
        check::<crate::numeric::Double>(f64::from_bits(1));
        check::<Fixed<128>>(2_f64.powi(-128));
        check::<Fixed<256>>(2_f64.powi(-256));
    }

    #[test]
    fn compensation_preserves_the_residual_on_both_sides() {
        let mut sum = Sum::new();
        for x in [1e16, 1.0, -1e16] {
            sum.push(&Interval::<f64>::from(x));
        }
        let result = sum.finish();
        assert_eq!((result.lo, result.hi), (1., 1.));
    }

    #[test]
    fn outward_rounding_covers_underflow_and_signed_products() {
        let tiny = f64::from_bits(1);
        let half = Interval::<f64>::from(tiny).times(-0.5);
        assert_eq!(half.lo, -tiny);
        assert_eq!(half.hi, 0.0);
        let a = Interval { lo: -3.0, hi: 2.0 };
        let b = Interval { lo: -1.0, hi: 4.0 };
        let product = a.mul(&b);
        assert_eq!((product.lo, product.hi), (-12.0, 8.0));
        assert!(a.div(&b).is_err());
    }

    #[test]
    fn a_rounded_output_must_meet_the_goal_even_for_a_narrow_interval() {
        let third = Interval::<Fixed<128>>::from(1.0).over(3);
        assert!(third.accepts(1.0 / 3.0, 2e-17, 0.0));
        assert!(!third.accepts(1.0 / 3.0, 1e-17, 0.0));
        let x = Interval::<Fixed<128>>::from(-1.0).over(3);
        let triple = x.times(3.0);
        assert!(triple.lo < Fixed::input(-1.0, false) && triple.hi > Fixed::input(-1.0, true));
    }
}
