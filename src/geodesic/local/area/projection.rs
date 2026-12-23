//! Orthogonal projection on a nearby tangent plane. See docs/math.md
//! for the normal cap, projected geodesic error and surface Jacobian.
use super::super::small_steps;
use super::{Ball, Chart, Interval, Point, Ring, direction, longitude_delta, radians};

type B = Ball<f64, false>;

fn steps(from: f64, to: f64) -> Option<(B, B)> {
    let d = longitude_delta(from, to);
    let x = radians(B::exact(d.high) + B::exact(d.low))?;
    (x.upper() <= 0.13).then(|| small_steps(x))
}

pub(super) fn area(f: f64, ring: &Ring, chart: &Chart) -> Option<Interval<f64>> {
    let centre = Point::new(chart.longitude, chart.latitude).ok()?;
    let (s, c) = direction(centre.latitude);
    let s = B::exact(s).widen(1e-15);
    let c = B::exact(c).widen(1e-15);
    let one = B::exact(1.);
    let two = B::exact(2.);
    let f = B::exact(f);
    let e2 = f * (two - f);
    let d0 = (one - e2 * s * s).sqrt()?;

    let project = |p: Point| {
        let (sin, vers) = steps(centre.latitude, p.latitude)?;
        let (east, bend) = steps(centre.longitude, p.longitude)?;
        let du = c * sin - s * vers;
        let u = s + du;
        let v = c * (one - vers) - s * sin;
        let d = (one - e2 * u * u).sqrt()?;
        // Factor the difference of the normalised heights before
        // subtracting. Direct Cartesian subtraction loses tiny rings.
        let change = du * (one + (e2 * s * (s + u)).div(d0 * (d + d0))?);
        let x = (v * east).div(d)?;
        let y = (sin + s * v * bend - e2 * c * change).div(d)?;
        let square = two * (vers + c * v * bend);
        Some((x, y, square.upper()))
    };

    let first = project(ring[0])?;
    let (mut x, mut y, mut square) = first;
    let mut sum = B::exact(0.);
    let mut cubes = B::exact(0.);
    for i in 1..=ring.len() {
        let (u, v, q) = if i == ring.len() {
            first
        } else {
            project(ring[i])?
        };
        square = square.max(q);
        sum = sum + (x * v - y * u);
        let dx = u - x;
        let dy = v - y;
        let length2 = (dx * dx + dy * dy).upper();
        cubes = cubes + B::exact(length2 * length2.sqrt());
        (x, y) = (u, v);
    }
    if square > 0.0004 {
        return None;
    }
    let radius = 1.1 * square.sqrt();
    let projected = (sum * B::exact(0.5)).widen(0.10 * radius * cubes.upper());
    // Projection can only contract area. Centre the one-sided allowance.
    let half = 0.251 * radius * radius;
    (projected * (one + B::exact(half).widen(half))).tight_interval()
}
