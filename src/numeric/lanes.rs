//! Independent binary64 lanes. They share the expressions for the
//! compensated centre and its rounding budget. No horizontal reductions.
use std::ops::{Add, Div, Mul, Neg, Sub};

pub(crate) trait Lanes:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + Add<f64, Output = Self>
    + Mul<f64, Output = Self>
{
    const WIDTH: usize;

    fn splat(x: f64) -> Self;
    fn from_fn(f: impl Fn(usize) -> f64) -> Self;
    fn lane(self, i: usize) -> f64;

    // Reject a failed scalar immediately. A packed calculation marks just
    // the failed lane and keeps its neighbours live through to extraction.
    fn checked(self, valid: impl Fn(usize) -> bool) -> Option<Self>;

    #[inline(always)]
    fn abs(self) -> Self {
        Self::from_fn(|i| self.lane(i).abs())
    }
    #[inline(always)]
    fn sqrt(self) -> Self {
        Self::from_fn(|i| self.lane(i).sqrt())
    }
    #[inline(always)]
    fn mul_add(self, b: Self, c: Self) -> Self {
        Self::from_fn(|i| self.lane(i).mul_add(b.lane(i), c.lane(i)))
    }
}

impl Lanes for f64 {
    const WIDTH: usize = 1;

    fn splat(x: f64) -> Self {
        x
    }
    fn from_fn(f: impl Fn(usize) -> f64) -> Self {
        f(0)
    }
    fn lane(self, _: usize) -> f64 {
        self
    }
    fn checked(self, valid: impl Fn(usize) -> bool) -> Option<Self> {
        valid(0).then_some(self)
    }
}

// Small fixed arrays let LLVM use packed binary64 operations in the
// feature-specific kernel without platform intrinsics in the arithmetic.
#[derive(Clone, Copy)]
pub(crate) struct Packed<const N: usize>([f64; N]);

impl<const N: usize> Lanes for Packed<N> {
    const WIDTH: usize = N;

    #[inline(always)]
    fn splat(x: f64) -> Self {
        Self([x; N])
    }
    #[inline(always)]
    fn from_fn(f: impl Fn(usize) -> f64) -> Self {
        Self(std::array::from_fn(f))
    }
    #[inline(always)]
    fn lane(self, i: usize) -> f64 {
        self.0[i]
    }
    #[inline(always)]
    fn checked(self, valid: impl Fn(usize) -> bool) -> Option<Self> {
        Some(Self::from_fn(
            |i| if valid(i) { self.0[i] } else { f64::NAN },
        ))
    }
}

macro_rules! binary_op {
    ($trait:ident, $op:ident, $rhs:ty) => {
        impl<const N: usize> $trait<$rhs> for Packed<N> {
            type Output = Self;
            #[inline(always)]
            fn $op(self, b: $rhs) -> Self {
                Self::from_fn(|i| self.0[i].$op(b.lane(i)))
            }
        }
    };
}
binary_op!(Add, add, Self);
binary_op!(Add, add, f64);
binary_op!(Sub, sub, Self);
binary_op!(Mul, mul, Self);
binary_op!(Mul, mul, f64);
binary_op!(Div, div, Self);

impl<const N: usize> Neg for Packed<N> {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self::from_fn(|i| -self.0[i])
    }
}
