//! An allocation-free retry for geodesics. Each endpoint is the exact
//! sum of two non-overlapping binary64 numbers. Keep the leading sum or
//! product and bound roundoff on the residual (see docs/math.md).
use super::interval::{Endpoint, adjacent, two_sum};

// two_sum normalises the pair, so ordering the leading parts first is valid.
#[derive(Clone, Copy, PartialEq, PartialOrd)]
pub(crate) struct Double {
    high: f64,
    low: f64,
}

impl Double {
    fn sum(a: f64, b: f64) -> Self {
        let (high, low) = two_sum(a, b);
        Self { high, low }
    }

    // Allow 24 u² of the leading value (u = 2^-53) for errors in
    // the low-order correction. |correction| < 5 u |head|, so
    // Dekker's FastTwoSum (Rump, 2010, Algorithm 3.3) renormalises
    // the padded pair without further loss.
    fn corrected(head: f64, correction: f64, up: bool) -> Self {
        const PAD: f64 = 6. * f64::EPSILON * f64::EPSILON;
        let low = correction + head.abs() * if up { PAD } else { -PAD };
        let high = head + low;
        Self {
            high,
            low: low - (high - head),
        }
    }

    // Leave the pad and the leading product residual safely above
    // the underflow threshold. Use directed operations below it.
    const PAD_LIMIT: f64 = f64::from_bits((1023 - 900) << 52);

    fn bound(self, up: bool) -> f64 {
        self.high.add(&self.low, up)
    }
}

impl Endpoint for Double {
    const BITS: usize = 100;
    const EXACT_F64: bool = true;

    fn input(value: f64, _: bool) -> Self {
        Self {
            high: value,
            low: 0.,
        }
    }

    fn pi(up: bool) -> Self {
        Self {
            high: std::f64::consts::PI,
            low: adjacent(1.224_646_799_147_353_2e-16, up),
        }
    }

    fn estimate(&self) -> f64 {
        self.high
    }

    fn neg(&self) -> Self {
        Self {
            high: -self.high,
            low: -self.low,
        }
    }

    fn add(&self, rhs: &Self, up: bool) -> Self {
        let (head, tail) = two_sum(self.high, rhs.high);
        if self.low == -rhs.low {
            return Self {
                high: head,
                low: tail,
            };
        }
        let magnitude = tail.abs() + self.low.abs() + rhs.low.abs();
        if magnitude < Self::PAD_LIMIT {
            return Self::sum(head, tail.add(&self.low, up).add(&rhs.low, up));
        }
        // The two sums and the addition of the pad each cost at
        // most u times the sum of magnitudes, to first order.
        let pad = magnitude * (4. * f64::EPSILON);
        let low = (self.low + rhs.low) + tail;
        Self::sum(head, if up { low + pad } else { low - pad })
    }

    fn mul(&self, rhs: &Self, up: bool) -> Self {
        if self.high == 0. || rhs.high == 0. {
            return Self::input(0., up);
        }
        // TwoProductFMA on the leading limbs (Ogita et al., 2005,
        // Algorithm 3.5). Account for underflow below the normal range.
        let head = self.high * rhs.high;
        let mut tail = self.high.mul_add(rhs.high, -head);
        if head.abs() >= Self::PAD_LIMIT {
            if self.low == 0. && rhs.low == 0. {
                return Self {
                    high: head,
                    low: tail,
                };
            }
            // Each cross product is O(u) and the omitted low-low
            // product is at most u² times the exact high-high product.
            let cross = self.low * rhs.high + self.high * rhs.low;
            return Self::corrected(head, tail + cross, up);
        }
        // Below 2^-950 the exact product residual can lose bits to
        // underflow, including when the computed residual is zero.
        if head.abs() < f64::from_bits(73 << 52) {
            tail = adjacent(tail, up);
        }
        if self.low != 0. {
            tail = tail.add(&self.low.mul(&rhs.high, up), up);
        }
        if rhs.low != 0. {
            tail = tail.add(&self.high.mul(&rhs.low, up), up);
            tail = tail.add(&self.low.mul(&rhs.low, up), up);
        }
        Self::sum(head, tail)
    }

    // For a positive denominator, x/y = q + (x - q*y)/y. In the
    // padded range replacing y in the correction by its high part
    // incurs only a second-order error.
    fn div(&self, rhs: &Self, up: bool) -> Self {
        let q = self.high / rhs.high;
        if self.high == 0. {
            return *self;
        }
        if self.high.abs() >= Self::PAD_LIMIT && q.abs() >= Self::PAD_LIMIT {
            let rem = (-q).mul_add(rhs.high, self.high);
            if rem == 0. && self.low == 0. && rhs.low == 0. {
                return Self::input(q, up);
            }
            let correction = (rem + self.low - q * rhs.low) / rhs.high;
            return Self::corrected(q, correction, up);
        }
        // Otherwise the residual sign selects the safe bound on y.
        let product = rhs.mul(&Self::input(q, false), !up);
        let residual = self.add(&product.neg(), up).bound(up);
        let denominator = rhs.bound((residual < 0.) == up);
        Self::sum(q, residual.div(&denominator, up))
    }

    fn sqrt(&self, up: bool) -> Self {
        if self.high == 0. {
            return *self;
        }
        // sqrt(x) = q + (x - q*q)/(sqrt(x) + q).
        let q = self.high.sqrt();
        if self.high >= Self::PAD_LIMIT {
            let rem = (-q).mul_add(q, self.high);
            if rem == 0. && self.low == 0. {
                return Self::input(q, up);
            }
            let correction = (rem + self.low) / (2. * q);
            return Self::corrected(q, correction, up);
        }
        let root = Self::input(q, false);
        let residual = self.add(&root.mul(&root, !up).neg(), up).bound(up);
        let side = (residual < 0.) == up;
        let bound = Endpoint::sqrt(&self.bound(side), side);
        let denominator = q.add(&bound, side);
        Self::sum(q, residual.div(&denominator, up))
    }

    fn accumulate(&mut self, _: &mut Self, term: &Self, up: bool) {
        *self = self.add(term, up);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numeric::Fixed;

    type Exact = Fixed<256>;

    fn exact(x: Double) -> Exact {
        Exact::input(x.high, false).add(&Exact::input(x.low, false), false)
    }

    fn check(op: impl Fn(bool) -> Double, reference: impl Fn(bool) -> Exact) {
        assert!(exact(op(false)) <= reference(false));
        assert!(exact(op(true)) >= reference(true));
    }

    #[test]
    fn rounding_encloses_both_sides_of_the_padding_threshold() {
        // All binary64 limbs are exact on this grid, even subnormals.
        type Grid = Fixed<1100>;
        let grid = |a: Double| Grid::input(a.high, false).add(&Grid::input(a.low, false), false);
        let b = Double::sum(1.125, -1e-16);
        let y = grid(b);
        for e in [-1074, -1022, -951, -901, -900, -899, -50, 0, 40, 900] {
            let high = libm::scalbn(1., e);
            for low in [-0.5, -0.25, 0., 0.25, 0.5] {
                let a = Double::sum(high, high * (low * f64::EPSILON));
                let x = grid(a);
                for up in [false, true] {
                    let check = |actual, bound| {
                        if up {
                            assert!(grid(actual) >= bound);
                        } else {
                            assert!(grid(actual) <= bound);
                        }
                    };
                    check(a.sqrt(up), x.sqrt(up));
                    for d in [a, a.neg()] {
                        check(d.add(&b, up), grid(d).add(&y, up));
                        check(d.mul(&b, up), grid(d).mul(&y, up));
                        check(d.div(&b, up), grid(d).div(&y, up));
                    }
                }
            }
        }
    }

    #[test]
    fn both_directions_enclose_longer_fixed_point_arithmetic() {
        check(Double::pi, Exact::pi);
        let inputs = [
            Double::sum(0., 0.),
            Double::sum(1., -2e-17),
            Double::sum(1., 4e-17),
            Double::sum(1e-6, 1e-23),
            Double::pi(false),
            Double::sum(1e12, -0.00003),
        ];
        for b in inputs {
            let y = exact(b);
            check(|up| b.sqrt(up), |up| y.sqrt(up));
            for a in inputs.into_iter().flat_map(|a| [a, a.neg()]) {
                let x = exact(a);
                check(|up| a.add(&b, up), |up| x.add(&y, up));
                check(|up| a.mul(&b, up), |up| x.mul(&y, up));
                if b.high > 0. {
                    check(|up| a.div(&b, up), |up| x.div(&y, up));
                }
            }
        }
    }
}
