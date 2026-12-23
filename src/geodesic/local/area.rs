//! Short edges in a general boundary. Unlike the centred whole-ring
//! formula, each term must use the equator as the origin of H.
mod regional;

use super::{Ball, Degrees, Model, ONE, Point, Rotation, exact, radians, rotation};
use crate::Ring;
use crate::numeric::{Endpoint, Interval, Series, longitude_delta};
use regional::Regional;
use std::sync::LazyLock;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(in crate::geodesic) enum Rule {
    Direct,
    Regional,
}

pub(crate) struct ShortArea {
    e2: Ball,
    b2: Ball,
    regional: Regional,
}

impl ShortArea {
    // Even the diagonal is shorter than 1e-5 radians in the input chart.
    pub(crate) const DIRECT_SPAN: f64 = 0.0004;
    const REGIONAL_SPAN: f64 = 4.;
    pub(crate) const DIRECT_MAX_LATITUDE: f64 = 60.;

    pub(crate) fn applies(rings: &[Ring], series: Series) -> bool {
        rings.iter().flat_map(Ring::pairs).any(|(a, b)| {
            Self::rule(a, b, longitude_delta(a.longitude, b.longitude), series).is_some()
        })
    }

    pub(in crate::geodesic) fn new(flattening: f64) -> Option<Self> {
        let model = Model::new(flattening)?;
        let e2 = model.f * (exact(2.) - model.f);
        let b2 = model.b * model.b;
        let regional = Regional::new(model, e2, b2)?;
        Some(Self { e2, b2, regional })
    }

    pub(in crate::geodesic) fn rule(
        a: Point,
        b: Point,
        delta: Degrees,
        series: Series,
    ) -> Option<Rule> {
        let latitude = a.latitude.abs().max(b.latitude.abs());
        if delta.high == 0. || latitude == 90. {
            return None;
        }
        // Keep the original chart for orientation and interval replays.
        // A newly eligible edge could suppress the binary64 interval
        // solve needed by a different, nearly opposite edge.
        if latitude > Self::DIRECT_MAX_LATITUDE && matches!(series, Series::Interval) {
            return None;
        }
        let span = delta.high.abs().max((a.latitude - b.latitude).abs());
        if span <= Self::DIRECT_SPAN && latitude <= Self::DIRECT_MAX_LATITUDE {
            Some(Rule::Direct)
        } else if span <= Self::REGIONAL_SPAN {
            Some(Rule::Regional)
        } else {
            None
        }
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
        series: Series,
    ) -> Option<Interval<T>> {
        let rule = Self::rule(a, b, delta, series)?;
        let l = radians(exact(delta.high) + exact(delta.low))?;
        match rule {
            Rule::Direct => self.direct(a, b, l),
            Rule::Regional => self.regional.edge(a, b, l),
        }?
        .tight_interval()
    }

    fn direct(&self, a: Point, b: Point, l: Ball) -> Option<Ball> {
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
        // the origin of H. See the short-ring derivation in docs/math.md.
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
        Some(-l * mean.widen((exact(4.) * r2 * r2).upper()))
    }
}
