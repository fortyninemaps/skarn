//! Whole-ring area estimates for relative limits and short edges in
//! general boundaries. Each uncentred edge uses the equator as origin.
mod projection;
mod regional;

use super::{Ball, Degrees, Model, ONE, Point, Rotation, exact, radians, rotation};
use crate::Ring;
use crate::geodesic::area::turn;
use crate::numeric::{Endpoint, Interval, Series, Sum, direction, longitude_delta};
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

// Dispatch estimates only. The chosen method encloses the integral
// independently and the caller checks the complete scaled result.
struct Chart {
    latitude: f64,
    longitude: f64,
    area: f64,
    variation: f64,
    projection_error: f64,
}

impl Chart {
    fn new(ring: &Ring) -> Option<Self> {
        let origin = ring[0];
        let cos = direction(origin.latitude).1;
        let (mut south, mut north) = (origin.latitude, origin.latitude);
        let (mut west, mut east) = (0_f64, 0_f64);
        let (mut x, mut area, mut variation, mut cubes) = (0., 0., 0., 0.);
        let mut turns = 0;
        for (a, b) in ring.pairs() {
            let delta = longitude_delta(a.longitude, b.longitude);
            let dx = delta.high;
            let dy = b.latitude - a.latitude;
            if b.latitude.abs() == 90. || dx.abs() > 89. || dy.abs() > 54. {
                return None;
            }
            turns += turn(a, b, delta);
            x += dx;
            west = west.min(x);
            east = east.max(x);
            south = south.min(b.latitude);
            north = north.max(b.latitude);
            area -= dx * ((a.latitude - origin.latitude) + (b.latitude - origin.latitude));
            variation += dx.abs();
            let square = dy * dy + (dx * cos).powi(2);
            cubes += square * square.sqrt();
        }
        if turns != 0 || variation == 0. {
            return None;
        }
        let latitude = (south + north) * 0.5;
        let longitude = origin.longitude + (west + east) * 0.5;
        let cos = direction(latitude).1;
        let rad = 1_f64.to_radians();
        let area = area * 0.5 * cos * rad * rad;
        let radius = 0.5 * rad * ((north - south).powi(2) + ((east - west) * cos).powi(2)).sqrt();
        let projection_error = if radius < 0.025 && east - west < 14. {
            radius * (0.3 * radius * area.abs() + 0.11 * cubes * rad.powi(3))
        } else {
            f64::INFINITY
        };
        Some(Self {
            latitude,
            longitude,
            area,
            variation: variation * rad,
            projection_error,
        })
    }
}

impl crate::geodesic::Model<f64> {
    pub(crate) fn relaxed_area(
        &self,
        rings: &[Ring],
        fraction: f64,
        selected: bool,
    ) -> Option<Interval<f64>> {
        // Plan from the net area, including cancellation by holes. Keep
        // the common single-ring case allocation-free.
        let single;
        let multiple;
        let charts = if let [ring] = rings {
            single = Chart::new(ring)?;
            std::slice::from_ref(&single)
        } else {
            multiple = rings.iter().map(Chart::new).collect::<Option<Vec<_>>>()?;
            &multiple[..]
        };
        let estimate = charts.iter().map(|c| c.area).sum::<f64>();
        if selected && estimate <= 0. {
            return None;
        }
        let mut budget = fraction * estimate.abs();
        if selected {
            // The excluded side must still meet its fixed relative limit.
            budget = budget.min(1.5e-14);
        }
        let allowance = budget / charts.iter().map(|c| c.variation).sum::<f64>();
        let mut sum = Sum::new();
        for (ring, chart) in rings.iter().zip(charts) {
            let value = if chart.projection_error < allowance * chart.variation {
                projection::area(self.flattening, ring, chart)?
            } else if self.flattening != 0. {
                self.short_edges()?.regional.ring(ring, allowance)?
            } else {
                return None;
            };
            sum.push(&value);
        }
        Some(sum.finish())
    }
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
