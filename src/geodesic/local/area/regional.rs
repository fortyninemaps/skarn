//! Danielsen's area split (1989), as given by Karney (2013), §6.
//! See docs/math.md for Skarn's shared moments and longitude rescaling.
use super::super::{Scalar, atan2};
use super::{Ball, Model, ONE, Point, Rotation, ShortArea, exact, radians, rotation};
use crate::Ring;
use crate::numeric::{Double, Interval, direction, longitude_delta};
use std::sync::LazyLock;

const MAX_DEGREE: usize = 16;
const MAX_TERMS: usize = 26;
// Bounds each omitted suffix sum after weighting by moments of magnitude
// at most one. The same bound covers the pole value H(1).
const TAIL: f64 = 2e-24;

fn reciprocals() -> impl Fn(usize) -> Ball {
    static TABLE: LazyLock<[Ball; 2 * MAX_TERMS - 1]> = LazyLock::new(|| {
        std::array::from_fn(|i| {
            ONE.div(exact((i + 1) as f64))
                .expect("positive denominator")
        })
    });
    let table = &*TABLE;
    move |n| table[n - 1]
}

#[derive(Clone, Copy)]
struct Corrections<const C: bool = true> {
    longitude: Scalar<C>,
    area: Scalar<C>,
}

#[derive(Clone, Copy)]
struct Order {
    pairs: usize,
    tail: f64,
    // The fixed short-edge rule has its own degree and remainder for W₀.
    target: Option<f64>,
}

pub(super) struct Regional {
    model: Model,
    h1: Ball,
    coefficients: [Corrections; MAX_DEGREE],
    degree: usize,
}

impl Regional {
    pub(super) fn new(model: Model, e2: Ball, b2: Ball) -> Option<Self> {
        let p = model.ep2;
        if p.upper() > 0.042 {
            return None;
        }
        let degree = if p.upper() < 0.007 { 10 } else { MAX_DEGREE };
        let inv = reciprocals();
        let mut coefficients = [Corrections {
            longitude: exact(0.),
            area: exact(0.),
        }; MAX_DEGREE];
        // First generate wᵢ and Gᵢ, starting at i = 1. Descending sums
        // then give the divided differences (1−w)/(1−z²) and (H(1)−G)/(1−z²).
        let mut w = model.b;
        let mut g = b2;
        for i in 1..=degree {
            w = w * p * exact(3. - (2 * i) as f64) * inv(2 * i);
            g = match i {
                1 => e2 * exact(2.) * inv(3),
                2 => -e2 * p * inv(15),
                _ => -g * p * exact((2 * i - 2) as f64) * inv(2 * i + 1),
            };
            coefficients[i - 1] = Corrections {
                longitude: w,
                area: g,
            };
        }
        for i in (1..degree).rev() {
            let next = coefficients[i];
            let term = &mut coefficients[i - 1];
            term.longitude = term.longitude + next.longitude;
            term.area = term.area + next.area;
        }
        let h1 = (b2 + coefficients[0].area).widen(TAIL);
        Some(Self {
            model,
            h1,
            coefficients,
            degree,
        })
    }

    // The suffix coefficients already include the full table. Each
    // omitted original coefficient i contributes at most i − k times
    // after retaining k pairs. See docs/math.md for the tail bounds.
    fn order(&self, allowance: f64) -> Order {
        let p = self.model.ep2.upper();
        // Leave room for the residual screen even at very loose limits.
        let target = (allowance * 0.04).clamp(1e-22, 3e-7);
        let mut power = p;
        for pairs in 1..self.degree {
            power *= p;
            let coefficient = match pairs {
                1 => 0.14,
                2 => 0.071,
                3 => 0.044,
                _ => 0.033,
            };
            let tail = TAIL + coefficient * power;
            if tail <= target {
                return Order {
                    pairs,
                    tail,
                    target: Some(target),
                };
            }
        }
        Order {
            pairs: self.degree,
            tail: TAIL,
            target: Some(target),
        }
    }

    pub(super) fn ring(&self, ring: &Ring, allowance: f64) -> Option<Interval<f64>> {
        let order = self.order(allowance);
        if allowance >= 1e-13 {
            self.sum::<false>(ring, order)
        } else {
            self.sum::<true>(ring, order)
        }
    }

    fn sum<const C: bool>(&self, ring: &Ring, order: Order) -> Option<Interval<f64>> {
        let frame = |lat| {
            if C {
                let p = self.frame(lat)?;
                Some(Rotation {
                    sin: Scalar::<C>::splat(p.sin),
                    cos: Scalar::<C>::splat(p.cos),
                })
            } else {
                let (s, c) = direction(lat);
                self.model
                    .reduced_latitude(Rotation {
                        sin: Scalar::<C>::exact(s).widen(1e-15),
                        cos: Scalar::<C>::exact(c).widen(1e-15),
                    })
                    .map(|(beta, _)| beta)
            }
        };
        let first = frame(ring[0].latitude)?;
        let mut u = first;
        let mut sum = Scalar::<C>::exact(0.);
        for (a, b) in ring.pairs() {
            let v = if b.latitude == a.latitude {
                u
            } else if b.latitude == ring[0].latitude {
                first
            } else {
                frame(b.latitude)?
            };
            let delta = longitude_delta(a.longitude, b.longitude);
            if delta.high != 0. {
                let l = radians(Scalar::<C>::exact(delta.high) + Scalar::<C>::exact(delta.low))?;
                sum = if delta.high < 0. {
                    sum - self.trial(v, u, -l, order)?
                } else {
                    sum + self.trial(u, v, l, order)?
                };
            }
            u = v;
        }
        sum.tight_interval()
    }

    // Wⱼ = (1−g) ∫ zʲ dσ / sin θ. Even moments correct longitude and
    // odd moments correct area. Keep only the previous moment of each parity.
    fn corrections<const C: bool>(
        &self,
        m: Scalar<C>,
        n2: Scalar<C>,
        g: Scalar<C>,
        order: Order,
    ) -> Option<Corrections<C>> {
        let import = Scalar::<C>::splat;
        let slope2 = n2.div(g)?;
        let amplitude2 = (m * m).div(import(ONE) - g)? + slope2;
        let mut moments = [zeroth_moment(g, order.target), m];
        let mut longitude = import(self.coefficients[0].longitude) * moments[0];
        let mut area = import(self.coefficients[0].area) * m;
        let inv = reciprocals();
        // Average and divided difference of the endpoint powers. This
        // recurrence also works when both endpoint latitudes are equal.
        let (mut average, mut difference) = (m, import(ONE));
        for j in 2..2 * order.pairs {
            let next = m * average + n2 * difference;
            let previous = moments[j % 2];
            let moment = (Scalar::<C>::exact((j - 1) as f64) * amplitude2 * previous + next
                - slope2 * difference)
                * import(inv(j));
            moments[j % 2] = moment;
            let c = self.coefficients[j / 2];
            if j % 2 == 0 {
                longitude = longitude + import(c.longitude) * moment;
            } else {
                area = area + import(c.area) * moment;
            }
            difference = average + m * difference;
            average = next;
        }
        Some(Corrections {
            longitude: longitude.widen(order.tail),
            area: area.widen(order.tail),
        })
    }

    pub(super) fn edge(&self, a: Point, b: Point, target: Ball) -> Option<Ball> {
        // Use the same scalar longitude proposal in both directions. Its
        // quadrature otherwise sums the samples in the opposite order.
        if target.value < 0. {
            return Some(-self.eastward(b, a, -target)?);
        }
        self.eastward(a, b, target)
    }

    fn frame(&self, latitude: f64) -> Option<Rotation> {
        let angle = if latitude.abs() > ShortArea::DIRECT_MAX_LATITUDE {
            // The complement is exact. Use the tighter series to limit
            // cancellation errors in differences of nearby latitude sines.
            let polar = radians(exact(90. - latitude.abs()))?;
            let (cos, sin) = polar.rotation::<Double>()?;
            Rotation {
                sin: if latitude < 0. { -sin } else { sin },
                cos,
            }
        } else {
            rotation(radians(exact(latitude))?)?
        };
        self.model.reduced_latitude(angle).map(|(beta, _)| beta)
    }

    fn eastward(&self, a: Point, b: Point, target: Ball) -> Option<Ball> {
        let u = self.frame(a.latitude)?;
        let v = if a.latitude == b.latitude {
            u
        } else {
            self.frame(b.latitude)?
        };
        self.trial(
            u,
            v,
            target,
            Order {
                pairs: self.degree,
                tail: TAIL,
                target: None,
            },
        )
    }

    fn trial<const C: bool>(
        &self,
        u: Rotation<f64, C>,
        v: Rotation<f64, C>,
        target: Scalar<C>,
        order: Order,
    ) -> Option<Scalar<C>> {
        let one = Scalar::<C>::exact(1.);
        let half = Scalar::<C>::exact(0.5);
        let wide = order.target.is_some();
        let (max_t, max_g) = if wide { (1.599, 0.199) } else { (0.075, 0.004) };
        let guess = self.model.longitude_proposal(
            (u.sin.value, u.cos.value),
            (v.sin.value, v.cos.value),
            target.value,
            order.target.unwrap_or(f64::INFINITY),
        );
        let t = target + Scalar::<C>::exact(guess);
        if t.upper() > max_t || (wide && t.value <= t.radius()) {
            return None;
        }
        let Rotation { sin, cos } = rotation(t)?;
        let horizontal = u.cos * v.cos;
        let m = (v.sin + u.sin) * half;
        let n = (v.sin - u.sin) * half;
        let dx = (v.cos - u.cos) * half;
        let n2 = n * n;
        let g0 = n2 + dx * dx;
        // g = sin²(θ/2). Keep the uncertainty in 1−cos(t) proportional
        // to t² since the moment recurrence divides by g.
        let versine = (sin * sin).div(one + cos)?;
        let g = g0 + horizontal * versine * half;
        if g.upper() > max_g {
            return None;
        }
        let factor = (horizontal * sin).div(one - g)?;
        let correction = self.corrections(m, n2, g, order)?;
        let residual = Scalar::<C>::exact(guess) - factor * correction.longitude;
        let r = residual.upper();
        if r > 1e-6 {
            return None;
        }
        // Bessel (1825), §11, in the form of Karney (2013), eq. (64).
        // m/(1−g₀) = sin((β₁+β₂)/2)/cos((β₂−β₁)/2). The nonpolar
        // chord has monotone longitude and |Δα| ≤ |t| even near a pole.
        let x = (m * sin).div((one - g0) * (one + cos))?;
        let angle = if wide && x.upper() > 0.04 {
            atan2(x, one, rotation)?
        } else {
            small_atan(x)?
        };
        let trial =
            factor * correction.area - Scalar::<C>::exact(2.) * Scalar::<C>::splat(self.h1) * angle;

        // The trial area divided by its longitude is a weighted mean of
        // −H. Rescale by the known longitude, then bound the mean's change
        // from the trial to the root. Reject an unresolved denominator.
        let ratio = target.div(target + residual)?;
        let q = t.upper() + 1.1 * r;
        // The bound on B |dR/dg| already includes the product B of the
        // horizontal radii in dg/dt. See "Rescaling the trial area".
        let error = if wide {
            0.60 * target.upper() * q.min(1.) * r
        } else {
            0.28 * target.upper() * q * r
        };
        Some((trial * ratio).widen(error))
    }
}

fn zeroth_moment<const C: bool>(g: Scalar<C>, target: Option<f64>) -> Scalar<C> {
    // Multiplying the geometric series tail by 1−g leaves at most gⁿ.
    static COEFFICIENTS: LazyLock<[Ball; MAX_TERMS]> = LazyLock::new(|| {
        let inv = reciprocals();
        let mut c = [ONE; MAX_TERMS];
        for j in 1..c.len() {
            c[j] = c[j - 1] * exact((2 * j) as f64) * inv(2 * j + 1);
        }
        c
    });
    let (terms, tail) = if let Some(target) = target {
        let limit = g.upper();
        let (mut n, mut bound) = (1, limit);
        while bound > target && n < COEFFICIENTS.len() {
            n += 1;
            bound *= limit;
        }
        (n, bound)
    } else {
        (11, 5e-27)
    };
    let polynomial = COEFFICIENTS[..terms]
        .iter()
        .rev()
        .fold(Scalar::<C>::exact(0.), |s, a| {
            s * g + Scalar::<C>::splat(*a)
        });
    let l = Scalar::<C>::exact(1.) - g;
    if target.is_some() {
        (l * polynomial).widen(tail)
    } else {
        l * polynomial.widen(tail)
    }
}

fn small_atan<const C: bool>(x: Scalar<C>) -> Option<Scalar<C>> {
    if x.upper() > 0.04 {
        return None;
    }
    let q = x * x;
    let inv = reciprocals();
    let polynomial = (0..=7).rev().fold(Scalar::<C>::exact(0.), |s, j| {
        Scalar::<C>::splat(inv(2 * j + 1)) - s * q
    });
    // Alternating tail for atan(x)/x is at most .04¹⁶/17.
    Some(x * polynomial.widen(3e-24))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn moment_order_depends_on_flattening_and_allowance_per_radian() {
        let wgs84 = ShortArea::new(1. / 298.257_223_563).unwrap().regional;
        let flat = ShortArea::new(0.02).unwrap().regional;
        assert_eq!(wgs84.order(1e-5).pairs, 2);
        assert_eq!(wgs84.order(1e-9).pairs, 4);
        assert!(wgs84.order(1e-13).pairs > 4);
        assert!(flat.order(1e-9).pairs > 4);
    }
}
