//! Bounded trigonometry on reduced angles. See docs/math.md,
//! “Trigonometric series” and “Distance and drift” for the error bounds.
use super::ball::{Ball, by_order, exact};
use super::lanes::Lanes;
use super::{Endpoint, Interval};
use std::f64::consts::PI;

// Reduce in degrees before conversion. Sine through degree 17 and
// cosine through degree 16 have absolute errors below 7u on this octant.
#[inline]
pub(crate) fn direction(degrees: f64) -> (f64, f64) {
    debug_assert!(degrees.abs() <= 360.);
    let k = (degrees / 90.).round();
    let x = (degrees - 90. * k) * (PI / 180.);
    let q = x * x;
    let (mut s, mut c) = (0., 0.);
    for (a, b) in [
        (1. / 355_687_428_096_000., 1. / 20_922_789_888_000.),
        (1. / 1_307_674_368_000., 1. / 87_178_291_200.),
        (1. / 6_227_020_800., 1. / 479_001_600.),
        (1. / 39_916_800., 1. / 3_628_800.),
        (1. / 362_880., 1. / 40_320.),
        (1. / 5040., 1. / 720.),
        (1. / 120., 1. / 24.),
        (1. / 6., 1. / 2.),
    ] {
        s = a - q * s;
        c = b - q * c;
    }
    let (s, c) = (x * (1. - q * s), 1. - q * c);
    match (k as i32).rem_euclid(4) {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}

impl<T: Lanes, const C: bool> Ball<T, C> {
    // Short geodesics use the same orders for scalar and packed lanes.
    #[cfg_attr(not(debug_assertions), inline(always))]
    pub(crate) fn sin_cos(mut self) -> Option<(Self, Self)> {
        let limit = self.upper();
        self.value = self.value.checked(|i| limit.lane(i) < 0.8)?;
        let order = |x| {
            if x < 0.001 {
                (3, 1)
            } else if x < 0.13 {
                (7, 2)
            } else {
                (11, 4)
            }
        };
        by_order(
            limit,
            order,
            #[cfg_attr(not(debug_assertions), inline(always))]
            |(n, full)| Some(series(self, n, full, 1e-24)),
        )
    }
}

impl Ball {
    // Keep the double-double pass close to its 100-bit working precision.
    pub(crate) fn rotation<T: Endpoint>(self) -> Option<(Ball, Ball)> {
        if T::BITS == 53 {
            return self.sin_cos();
        }
        let bound = self.upper();
        let (n, full) = if bound < 0.001 {
            (4, 2)
        } else if bound < 0.13 {
            (8, 5)
        } else if bound < 0.8 {
            (13, 8)
        } else {
            return None;
        };
        Some(series(self, n, full, 1e-31))
    }
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn series<T: Lanes, const C: bool>(
    x: Ball<T, C>,
    n: usize,
    full: usize,
    tail: f64,
) -> (Ball<T, C>, Ball<T, C>) {
    use std::sync::LazyLock;
    static TERMS: LazyLock<[(Ball, Ball); 13]> = LazyLock::new(|| {
        let mut factorial: f64 = 1.;
        let mut c = exact(1.);
        std::array::from_fn(|i| {
            let j = 2. * (i + 1) as f64;
            // Preserve the short solver's coefficients through 22!.
            // Beyond that, extend the enclosed reciprocal factorial.
            c = if i < 11 {
                factorial *= -(j - 1.) * j;
                exact(factorial.signum())
                    .div(exact(factorial.abs()))
                    .unwrap()
            } else {
                -c.div(exact((j - 1.) * j)).unwrap()
            };
            (c.div(exact(j + 1.)).unwrap(), c)
        })
    });
    let xx = x * x;
    let terms = &TERMS[..n];
    // Bound the small high-order polynomial in binary64. Its leading
    // cosine coefficient bounds both derivatives on |xx| ≤ 1.
    let (mut u, mut v) = (T::splat(0.), T::splat(0.));
    for &(a, b) in terms[full..].iter().rev() {
        u = T::splat(a.value) + xx.value * u;
        v = T::splat(b.value) + xx.value * v;
    }
    let magnitude = terms[full].1.upper();
    let padding = (xx.radius() + 1e-14) * magnitude;
    let (mut s, mut c) = (Ball::exact(u).widen(padding), Ball::exact(v).widen(padding));
    for &(a, b) in terms[..full].iter().rev() {
        s = Ball::splat(a) + xx * s;
        c = Ball::splat(b) + xx * c;
    }
    let err = T::splat(tail);
    let one = Ball::splat(exact(1.));
    (x * (one + xx * s).widen(err), (one + xx * c).widen(err))
}

// For tiny angles the interval series is short and avoids the extra
// absolute allowance of 1e-200. Endpoint underflow can still limit accuracy.
fn argument<T: Endpoint>(x: &Interval<T>) -> Option<Ball> {
    if !T::EXACT_F64 || x.midpoint().abs() < 1. / 65536. {
        return None;
    }
    Some(x.reduced_ball())
}

pub(super) fn sin_cos<T: Endpoint>(x: &Interval<T>) -> Option<(Interval<T>, Interval<T>)> {
    let (sin, cos) = argument(x)?.rotation::<T>()?;
    Some((sin.tight_interval()?, cos.tight_interval()?))
}

// For |x| < 1/2 both the desired arctangent and the checked proposal
// are in (-1/2, 1/2). The residual cannot wrap to another branch.
pub(super) fn atan<T: Endpoint>(x: &Interval<T>) -> Option<Interval<T>> {
    let x = argument(x)?;
    let a = x.value.atan();
    if !a.is_finite() || a.abs() >= 0.5 {
        return None;
    }
    let (sin, cos) = exact(a).rotation::<T>()?;
    let tangent = (x * cos - sin).div(cos + x * sin)?;
    let r = tangent.upper();
    if r > 1e-11 {
        return None;
    }
    // |atan(t) - t| <= |t|^3. Keep the correction until the final sum.
    (exact(a) + tangent.widen(r * r * r)).tight_interval()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numeric::{Angle, Double, Fixed, Series, atan2};

    type Reference = Interval<Fixed<256>>;

    // Project only the difference from the nearest binary64 number.
    // This retains the low limb when checking double-double enclosures.
    fn check<T: Endpoint>(actual: &Interval<T>, expected: &Reference) {
        let high = expected.midpoint();
        let low = expected.sub(&Reference::from(high)).binary64();
        assert!(actual.encloses(&Interval::from(high).add(&low.extend())));
    }

    #[test]
    fn reduced_angles_enclose_both_ends_across_series_transitions() {
        fn compare<T: Endpoint>() {
            for x in [0.00002, 0.00099, 0.001, 0.129, 0.13, 0.42, 0.4999, 0.7999] {
                for x in [x, -x] {
                    let low = x * 2_f64.powi(-55);
                    let centre = Interval::<T>::from(x).add(&Interval::from(low));
                    for radius in [0., 2_f64.powi(-45)] {
                        let input = centre.widen(&Interval::from(radius));
                        let (s, c) = sin_cos(&input).unwrap();
                        for delta in [-radius, radius] {
                            let t = Reference::from(x)
                                .add(&Reference::from(low))
                                .add(&Reference::from(delta));
                            let angle = Angle::radians(&t).unwrap();
                            check(&s, &angle.sin);
                            check(&c, &angle.cos);
                            if x.abs() < 0.5 {
                                check(
                                    &atan(&input).unwrap(),
                                    &atan2(&t, &Reference::from(1.)).unwrap(),
                                );
                            }
                        }
                    }
                }
            }
        }
        compare::<f64>();
        compare::<Double>();
    }

    #[test]
    fn unresolved_proposals_fall_back_at_the_same_precision() {
        let wide = Interval::<f64>::from(0.3).widen(&Interval::from(1e-6));
        let tiny = Interval::from(1e-200);
        assert!(sin_cos(&tiny).is_none());
        assert!(sin_cos(&Reference::from(0.2)).is_none());
        assert!(atan(&Reference::from(0.2)).is_none());
        for y in [wide, tiny] {
            assert!(atan(&y).is_none());
            let one = Interval::from(1.);
            assert_eq!(
                Series::Compensated.atan2(&y, &one).unwrap(),
                atan2(&y, &one).unwrap()
            );
        }
        // The outward radius crosses 0.8 even though the original
        // binary64 input is strictly inside the series domain.
        let edge = Interval::<f64>::from(f64::from_bits(0.8_f64.to_bits() - 1));
        assert!(sin_cos(&edge).is_none());
    }
}
