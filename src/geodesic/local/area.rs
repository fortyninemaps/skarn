//! Short edges in a general boundary. Unlike the centred whole-ring
//! formula, each term must use the equator as the origin of H.
use super::{Ball, Degrees, ONE, Point, exact, radians, rotation};
use crate::numeric::{Endpoint, Interval};
use std::sync::LazyLock;

pub(crate) struct ShortArea {
    e2: Ball,
    b2: Ball,
}

impl ShortArea {
    // Even the diagonal is shorter than 1e-5 radians in the input chart.
    pub(crate) const MAX_SPAN: f64 = 0.0004;
    pub(crate) const MAX_LATITUDE: f64 = 60.;

    // Both the centred and the mixed sum need room for scaling and
    // rounding within the final 16-epsilon target.
    pub(crate) fn accepts<T: Endpoint>(sum: &Interval<T>) -> bool {
        sum.accepts(sum.midpoint(), 0., 12. * f64::EPSILON)
    }

    pub(in crate::geodesic) fn new(flattening: f64) -> Self {
        let f = exact(flattening);
        let b = ONE - f;
        Self {
            e2: f * (exact(2.) - f),
            b2: b * b,
        }
    }

    pub(in crate::geodesic) fn supports(a: Point, b: Point, delta: Degrees) -> bool {
        delta.high != 0.
            && delta.high.abs() <= Self::MAX_SPAN
            && (a.latitude - b.latitude).abs() <= Self::MAX_SPAN
            && a.latitude.abs().max(b.latitude.abs()) <= Self::MAX_LATITUDE
    }

    // Integrate H'(u) = b²/(1 − e²u²)² from zero to u = sin φ.
    fn primitive(&self, u: Ball) -> Ball {
        static COEFFICIENTS: LazyLock<[Ball; 15]> = LazyLock::new(|| {
            std::array::from_fn(|k| {
                exact((k + 1) as f64)
                    .div(exact((2 * k + 1) as f64))
                    .expect("positive odd denominator")
            })
        });
        let q = self.e2 * u * u;
        let polynomial = COEFFICIENTS.iter().rev().fold(exact(0.), |p, c| p * q + *c);
        // |q| < 0.03031, so the tail is below 0.03031^15/(1−0.03031).
        self.b2 * u * polynomial.widen(1e-22)
    }

    pub(in crate::geodesic) fn edge<T: Endpoint>(
        &self,
        a: Point,
        b: Point,
        delta: Degrees,
    ) -> Option<Interval<T>> {
        if !Self::supports(a, b, delta) {
            return None;
        }
        let l = radians(exact(delta.high) + exact(delta.low))?;
        let x = radians(exact(b.latitude) - exact(a.latitude))?;
        let endpoint = |latitude| {
            let u = rotation(radians(exact(latitude))?)?.sin;
            Some((u, self.primitive(u)))
        };
        let (u, h) = endpoint(a.latitude)?;
        let (z, k) = if a.latitude == b.latitude {
            (u, h)
        } else {
            endpoint(b.latitude)?
        };

        // The curvature correction and mean remainder are independent of
        // the origin of H. See the short-ring derivation in ALGO.md.
        let half = exact(0.5);
        let m = (u + z) * half;
        let d = ONE - self.e2 * m * m;
        let pp = (ONE - m * m).div(d)?;
        let mm = (self.b2 * self.b2).div(d * d * d)?;
        let ll = l * l;
        let xx = x * x;
        let bend = (m * (pp * ll + exact(3.) * mm * xx)).div(exact(12.))?;
        let r2 = ll + xx;
        let mean = (h + k) * half + bend;
        (-l * mean.widen((exact(4.) * r2 * r2).upper())).interval()
    }
}
