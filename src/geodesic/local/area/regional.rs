//! Danielsen's area split (1989), as given by Karney (2013), §6.
//! See docs/math.md for Skarn's shared moments and longitude rescaling.
use super::{Ball, Model, ONE, Point, Rotation, ShortArea, exact, radians, rotation};
use crate::numeric::Double;
use std::sync::LazyLock;

const HALF: Ball = exact(0.5);
const MAX_DEGREE: usize = 16;
// Bounds each omitted suffix sum after weighting by moments of magnitude
// at most one. The same bound covers the pole value H(1).
const TAIL: f64 = 2e-24;

fn reciprocals() -> impl Fn(usize) -> Ball {
    static TABLE: LazyLock<[Ball; 2 * MAX_DEGREE + 1]> = LazyLock::new(|| {
        std::array::from_fn(|i| {
            ONE.div(exact((i + 1) as f64))
                .expect("positive denominator")
        })
    });
    let table = &*TABLE;
    move |n| table[n - 1]
}

#[derive(Clone, Copy)]
struct Corrections {
    longitude: Ball,
    area: Ball,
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

    // Wⱼ = (1−g) ∫ zʲ dσ / sin θ. Even moments correct longitude and
    // odd moments correct area. Keep only the previous moment of each parity.
    fn corrections(&self, m: Ball, n2: Ball, g: Ball) -> Option<Corrections> {
        let slope2 = n2.div(g)?;
        let amplitude2 = (m * m).div(ONE - g)? + slope2;
        let mut moments = [zeroth_moment(g), m];
        let mut longitude = self.coefficients[0].longitude * moments[0];
        let mut area = self.coefficients[0].area * m;
        let inv = reciprocals();
        // Average and divided difference of the endpoint powers. This
        // recurrence also works when both endpoint latitudes are equal.
        let (mut average, mut difference) = (m, ONE);
        for j in 2..2 * self.degree {
            let next = m * average + n2 * difference;
            let previous = moments[j % 2];
            let moment = (exact((j - 1) as f64) * amplitude2 * previous + next
                - slope2 * difference)
                * inv(j);
            moments[j % 2] = moment;
            let c = self.coefficients[j / 2];
            if j % 2 == 0 {
                longitude = longitude + c.longitude * moment;
            } else {
                area = area + c.area * moment;
            }
            difference = average + m * difference;
            average = next;
        }
        Some(Corrections {
            longitude: longitude.widen(TAIL),
            area: area.widen(TAIL),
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
        let guess = self.model.longitude_guess(
            (u.sin.value, u.cos.value),
            (v.sin.value, v.cos.value),
            target.value,
        );
        let t = target + exact(guess);
        if t.upper() > 0.075 {
            return None;
        }
        let Rotation { sin, cos } = rotation(t)?;
        let horizontal = u.cos * v.cos;
        let m = (v.sin + u.sin) * HALF;
        let n = (v.sin - u.sin) * HALF;
        let dx = (v.cos - u.cos) * HALF;
        let n2 = n * n;
        let g0 = n2 + dx * dx;
        // g = sin²(θ/2). Keep the uncertainty in 1−cos(t) proportional
        // to t² since the moment recurrence divides by g.
        let versine = (sin * sin).div(ONE + cos)?;
        let g = g0 + horizontal * versine * HALF;
        if g.upper() > 0.004 {
            return None;
        }
        let factor = (horizontal * sin).div(ONE - g)?;
        let correction = self.corrections(m, n2, g)?;
        let residual = exact(guess) - factor * correction.longitude;
        let r = residual.upper();
        if r > 1e-6 {
            return None;
        }
        // Bessel (1825), §11, in the form of Karney (2013), eq. (64).
        // m/(1−g₀) = sin((β₁+β₂)/2)/cos((β₂−β₁)/2). The nonpolar
        // chord has monotone longitude and |Δα| ≤ |t| even near a pole.
        let x = (m * sin).div((ONE - g0) * (ONE + cos))?;
        let trial = factor * correction.area - exact(2.) * self.h1 * small_atan(x)?;

        // The trial area divided by its longitude is a weighted mean of
        // −H. Rescale by the known longitude, then bound the mean's change
        // from the trial to the root. Reject an unresolved denominator.
        let ratio = target.div(target + residual)?;
        let q = t.upper() + 1.1 * r;
        // The bound on B |dR/dg| already includes the product B of the
        // horizontal radii in dg/dt. See "Rescaling the trial area".
        Some((trial * ratio).widen(0.28 * target.upper() * q * r))
    }
}

fn zeroth_moment(g: Ball) -> Ball {
    // W₀/(1−g) = θ/sin θ. The tail after degree 10 is bounded by
    // .004¹¹/(1−.004) on the screened arc.
    static COEFFICIENTS: LazyLock<[Ball; 11]> = LazyLock::new(|| {
        let inv = reciprocals();
        let mut c = [ONE; 11];
        for j in 1..=10 {
            c[j] = c[j - 1] * exact((2 * j) as f64) * inv(2 * j + 1);
        }
        c
    });
    let polynomial = COEFFICIENTS.iter().rev().fold(exact(0.), |s, a| s * g + *a);
    (ONE - g) * polynomial.widen(5e-27)
}

fn small_atan(x: Ball) -> Option<Ball> {
    if x.upper() > 0.04 {
        return None;
    }
    let q = x * x;
    let inv = reciprocals();
    let polynomial = (0..=7).rev().fold(exact(0.), |s, j| inv(2 * j + 1) - s * q);
    // Alternating tail for atan(x)/x is at most .04¹⁶/17.
    Some(x * polynomial.widen(3e-24))
}
