//! An allocation-free retry for geodesics. Each endpoint is the exact
//! sum of two non-overlapping binary64 numbers. Keep the leading sum or
//! product and round every operation on its residual outwards.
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

    fn bound(self, up: bool) -> f64 {
        self.high.add(&self.low, up)
    }
}

impl Endpoint for Double {
    const BITS: usize = 100;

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
        Self::sum(head, tail.add(&self.low, up).add(&rhs.low, up))
    }

    fn mul(&self, rhs: &Self, up: bool) -> Self {
        if self.high == 0. || rhs.high == 0. {
            return Self::input(0., up);
        }
        let head = self.high * rhs.high;
        let mut tail = self.high.mul_add(rhs.high, -head);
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

    // For a positive denominator, x/y = q + (x - q*y)/y. Once the
    // residual is bounded its sign selects the safe bound on y.
    fn div(&self, rhs: &Self, up: bool) -> Self {
        let q = self.high / rhs.high;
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
