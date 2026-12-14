//! Quadrant reduction precedes conversion to radians. Trigonometric
//! enclosures use series with explicit remainders, never a libm estimate.
use super::interval::two_sum;
use super::{Attempt, Endpoint, Failure, Interval};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Degrees {
    pub(crate) high: f64,
    pub(crate) low: f64,
}

/// Exact difference of two already normalised longitudes. A low part may
/// decide on which side of 180 degrees the shortest path lies.
pub(crate) fn longitude_delta(from: f64, to: f64) -> Degrees {
    let (high, low) = two_sum(to, -from);
    let (high, low) = if high > 180.0 || (high == 180.0 && low > 0.0) {
        two_sum(high - 360.0, low)
    } else if high < -180.0 || (high == -180.0 && low < 0.0) {
        two_sum(high + 360.0, low)
    } else {
        (high, low)
    };
    Degrees { high, low }
}

impl Degrees {
    pub(crate) fn opposite(self) -> bool {
        self.high.abs() == 180.0 && self.low == 0.0
    }

    pub(crate) fn radians<T: Endpoint>(self) -> Interval<T> {
        Interval::from(self.high)
            .add(&Interval::from(self.low))
            .mul(&Interval::pi())
            .over(180)
    }
}

#[derive(Clone)]
pub(crate) struct Angle<T> {
    pub(crate) sin: Interval<T>,
    pub(crate) cos: Interval<T>,
}

impl<T: Endpoint> Angle<T> {
    pub(crate) fn degrees(value: f64) -> Attempt<Self> {
        Self::difference(Degrees {
            high: value % 360.0,
            low: 0.0,
        })
    }

    pub(crate) fn difference(value: Degrees) -> Attempt<Self> {
        let quadrant = (value.high / 90.0).round();
        let residual = Degrees {
            high: value.high - 90.0 * quadrant,
            low: value.low,
        };
        Self::reduced(&residual.radians(), quadrant as i64)
    }

    pub(crate) fn radians(value: &Interval<T>) -> Attempt<Self> {
        let quadrant = (value.midpoint() / std::f64::consts::FRAC_PI_2).round();
        let residual = value.sub(&Interval::pi().times(0.5 * quadrant));
        Self::reduced(&residual, quadrant as i64)
    }

    fn reduced(x: &Interval<T>, quadrant: i64) -> Attempt<Self> {
        if !x.abs().below(&Interval::from(0.8)) {
            return Err(Failure::Retry("angular range reduction"));
        }
        let one = Interval::from(1.0);
        let (sin, cos) = if x.is_zero() {
            (Interval::from(0.0), one)
        } else {
            let n = circular_order(T::BITS, reduction(x, 0));
            let square = x.square();
            let mut sinc = one.clone();
            let mut cos = one.clone();
            for i in (1..=n).rev() {
                let j = 2 * i;
                sinc = one.sub(&square.mul(&sinc).over(j * (j + 1)));
                cos = one.sub(&square.mul(&cos).over(j * (j - 1)));
            }
            let tail = Interval::from(libm::scalbn(1.0, -(T::BITS as i32) - 4));
            (x.mul(&sinc.widen(&tail)), cos.widen(&tail))
        };
        let (sin, cos) = match quadrant.rem_euclid(4) {
            0 => (sin, cos),
            1 => (cos, sin.neg()),
            2 => (sin.neg(), cos.neg()),
            _ => (cos.neg(), sin),
        };
        Ok(Self { sin, cos })
    }
}

/// Rotate by a multiple of 45° so that atan only needs a small argument.
/// Midpoints choose a candidate octant. The positive denominator and
/// series domain are checked over the full interval.
fn octant<T: Endpoint>(y: &Interval<T>, x: &Interval<T>) -> Attempt<(f64, Interval<T>)> {
    let (a, b) = (x.midpoint().abs(), y.midpoint().abs());
    let (k, ratio) = if b < 0.42 * a {
        if x.positive() {
            (0.0, y.div(x)?)
        } else {
            (
                if y.negative() { -4.0 } else { 4.0 },
                y.neg().div(&x.neg())?,
            )
        }
    } else if a < 0.42 * b {
        if y.positive() {
            (2.0, x.neg().div(y)?)
        } else {
            (-2.0, x.div(&y.neg())?)
        }
    } else {
        let (u, v, k) = match (x.negative(), y.negative()) {
            (false, false) => (x.clone(), y.clone(), 1.0),
            (true, false) => (y.clone(), x.neg(), 3.0),
            (true, true) => (x.neg(), y.neg(), -3.0),
            (false, true) => (y.neg(), x.clone(), -1.0),
        };
        (k, v.sub(&u).div(&v.add(&u))?)
    };
    Ok((k, atan(&ratio)?))
}

pub(crate) fn atan2<T: Endpoint>(y: &Interval<T>, x: &Interval<T>) -> Attempt<Interval<T>> {
    let (k, delta) = octant(y, x)?;
    Ok(Interval::pi().times(k * 0.25).add(&delta))
}

pub(crate) fn atan2_degrees<T: Endpoint>(y: &Interval<T>, x: &Interval<T>) -> Attempt<Interval<T>> {
    let (k, delta) = octant(y, x)?;
    Ok(Interval::from(45.0 * k).add(&delta.times(180.0).div(&Interval::pi())?))
}

// The first omitted cosine term bounds both tails. For |x| < 2^-k
// choose n with (2n+2)! 2^(k(2n+2)) >= 2^(bits+4).
fn circular_order(bits: usize, k: usize) -> usize {
    let orders = match bits {
        53 => [9, 7, 6, 4, 2, 1],
        100 => [14, 12, 10, 7, 5, 2],
        128 => [17, 14, 12, 9, 6, 3],
        _ => [28, 24, 21, 16, 11, 6],
    };
    orders[(usize::BITS - k.leading_zeros()) as usize]
}

// Width buckets for the reduced argument. Only a proven bound can
// shorten a series, even if the midpoint rounds to zero.
fn reduction<T: Endpoint>(x: &Interval<T>, minimum: usize) -> usize {
    let a = x.abs();
    let mut bits = 16;
    while bits > minimum {
        if a.below(&Interval::from(1. / (1 << bits) as f64)) {
            return bits;
        }
        bits /= 2;
    }
    minimum
}

fn atan<T: Endpoint>(t: &Interval<T>) -> Attempt<Interval<T>> {
    if t.is_zero() {
        return Ok(Interval::from(0.0));
    }
    if !t.abs().below(&Interval::from(0.5)) {
        return Err(Failure::Retry("azimuth range reduction"));
    }
    let one = Interval::from(1.0);
    let square = t.square();
    let mut sum = Interval::from(0.0);
    let bits = reduction(t, 1);
    let terms = (T::BITS / 2 + 1).div_ceil(bits);
    for i in (0..terms).rev() {
        sum = one.over(2 * i + 1).sub(&square.mul(&sum));
    }
    // The next term of the alternating series for atan(t)/t is <= 2^(-2kn).
    let tail = Interval::from(libm::scalbn(1.0, -2 * ((terms * bits) as i32)));
    Ok(t.mul(&sum.widen(&tail)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numeric::interval::Fixed;
    use num_bigint::BigUint;

    #[test]
    fn first_omitted_cosine_term_fits_the_tail_allowance() {
        for bits in [53, 100, 128, 256] {
            for k in [0, 1, 2, 4, 8, 16] {
                let m = 2 * circular_order(bits, k) + 2;
                let factorial: BigUint = (1..=m).map(BigUint::from).product();
                assert!(factorial << (k * m) >= BigUint::from(1u8) << (bits + 4));
            }
        }
    }

    #[test]
    fn the_low_part_selects_the_correct_side_of_a_half_turn() {
        for (a, b, sign) in [(1e-20, -180., 1.), (-180., 1e-20, -1.)] {
            let d = longitude_delta(a, b);
            assert!(!d.opposite());
            assert_eq!(d.high, sign * 180.);
            assert_eq!(d.low, -sign * 1e-20);
            let angle = Angle::<f64>::difference(d).unwrap();
            assert_eq!(angle.sin.midpoint().signum(), sign);
        }
    }

    #[test]
    fn quadrants_are_exact_and_diagonals_enclose_their_known_values() {
        fn check<T: Endpoint>() {
            for angle in [-720., -180., 0., 90., 270., 360.] {
                let a = Angle::<T>::degrees(angle).unwrap();
                assert!(a.sin.is_zero() || a.cos.is_zero());
            }
            for k in -3..=4 {
                let expected = f64::from(k) * 45.;
                let angle = Angle::<T>::degrees(expected).unwrap();
                let actual = atan2_degrees(&angle.sin, &angle.cos).unwrap();
                assert!(!actual.sub(&Interval::from(expected)).positive());
                assert!(!actual.sub(&Interval::from(expected)).negative());
                assert!(actual.accepts(expected, 1e-12, 0.0));
            }
        }
        check::<f64>();
        check::<Fixed<128>>();
        check::<Fixed<256>>();
    }
}
