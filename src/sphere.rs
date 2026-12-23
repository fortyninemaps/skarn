//! Great circles in a frame centred on the starting meridian. The local
//! east and north components give the tangent without subtracting two
//! nearly parallel (or antiparallel) Cartesian unit vectors.
use crate::geodesic::{Azimuth, Inverse, WalkOutput, WithHeading};
use crate::numeric::{
    Angle, Attempt, Budget, Double, Endpoint, Failure, Fixed, Interval, Scale, Series, atan2,
    longitude_delta,
};
use crate::{Error, Point, Spheroid};

#[derive(Clone, Copy)]
pub(crate) struct Sphere(pub(crate) Scale);

impl Spheroid {
    pub(crate) fn spherical(&self) -> Option<Sphere> {
        (self.flattening() == 0.0).then(|| Sphere(Scale::new(self.equatorial_radius())))
    }
}

impl Sphere {
    pub(crate) fn position(
        self,
        start: Point,
        bearing: f64,
        distance: f64,
    ) -> Result<(Point, f64), Error> {
        if distance == 0.0 {
            return Ok((start, bearing));
        }
        self.direct(start, bearing, distance, WithHeading, Series::Interval)
    }

    pub(crate) fn direct<O: WalkOutput>(
        self,
        start: Point,
        bearing: f64,
        distance: f64,
        output: O,
        series: Series,
    ) -> Result<O::Output, Error> {
        let walk = Direct {
            sphere: self,
            series,
            start,
            bearing,
            distance,
            output,
        };
        Budget::Extended.run(
            "spherical walk",
            || walk.evaluate::<f64>(),
            || {
                #[cfg(feature = "bench-counters")]
                crate::bench_counters::retry::<Double>();
                walk.evaluate::<Double>()
            },
            || walk.evaluate::<Fixed<128>>(),
            || walk.evaluate::<Fixed<256>>(),
        )
    }
}

/// Distance in units of radius is the central angle. The length of the
/// tangent projection is the reduced length in the same units. The radial
/// projection is the geodesic scale in either direction.
struct Arc<T> {
    reduced: Interval<T>,
    scale: Interval<T>,
}

impl<T: Endpoint> Arc<T> {
    fn angle(&self, series: Series) -> Attempt<Interval<T>> {
        if !self.reduced.positive() && !self.scale.negative() {
            return Err(Failure::Retry("great-circle plane"));
        }
        series.atan2(&self.reduced, &self.scale)
    }
}

pub(crate) fn inverse<T: Endpoint>(a: Point, b: Point, series: Series) -> Attempt<Inverse<T>> {
    let delta = longitude_delta(a.longitude, b.longitude);
    if a.latitude == -b.latitude && (a.latitude.abs() == 90.0 || delta.opposite()) {
        return Ok(Inverse::Multiple {
            length: Interval::pi(),
        });
    }

    let p = series.degrees::<T>(a.latitude)?;
    let q = series.degrees::<T>(b.latitude)?;
    let lon = series.difference::<T>(delta)?;
    let east = q.cos.mul(&lon.sin);
    let east_at_end = p.cos.mul(&lon.sin);
    let product = p.cos.mul(&q.sin);
    let other = p.sin.mul(&q.cos);

    // Write the small north component in terms of sin(phi2 +/- phi1)
    // and 1 - |cos(delta)|. Rationalise the latter near 0 and pi.
    let reflected = lon.cos.negative();
    let origin = if reflected { -a.latitude } else { a.latitude };
    let meridian = series
        .difference::<T>(longitude_delta(origin, b.latitude))?
        .sin;
    let cosine = if reflected {
        lon.cos.neg()
    } else {
        lon.cos.clone()
    };
    let correction = lon.sin.square().div(&Interval::from(1.0).add(&cosine))?;
    let (north, north_at_end) = if reflected {
        (
            meridian.sub(&other.mul(&correction)),
            product.mul(&correction).sub(&meridian),
        )
    } else {
        (
            meridian.add(&other.mul(&correction)),
            meridian.sub(&product.mul(&correction)),
        )
    };

    let arc = Arc {
        reduced: east.hypot(&north)?,
        scale: p.sin.mul(&q.sin).add(&p.cos.mul(&q.cos).mul(&lon.cos)),
    };
    let length = arc.angle(series)?;
    if a.latitude.abs() == 90. || b.latitude.abs() == 90. {
        return Ok(Inverse::polar(length, a, b, delta));
    }
    Ok(Inverse::Unique {
        length,
        initial: Azimuth::Components { east, north },
        terminal: Azimuth::Components {
            east: east_at_end,
            north: north_at_end,
        },
    })
}

struct Direct<O> {
    sphere: Sphere,
    series: Series,
    start: Point,
    bearing: f64,
    distance: f64,
    output: O,
}

impl<O: WalkOutput> Direct<O> {
    fn evaluate<T: Endpoint>(&self) -> Attempt<O::Output> {
        let series = self.series;
        let p = series.degrees::<T>(self.start.latitude)?;
        let heading = series.degrees::<T>(self.bearing)?;
        let arc = series.radians(&self.sphere.0.arc::<T>(self.distance)?)?;

        // Rotate position and tangent by s/a in their common plane.
        let north = heading.cos.mul(&arc.sin);
        let x = p.cos.mul(&arc.cos).sub(&p.sin.mul(&north));
        let y = heading.sin.mul(&arc.sin);
        let z = p.sin.mul(&arc.cos).add(&p.cos.mul(&north));
        let longitude = series
            .atan2_degrees(&y, &x)?
            .add(&Interval::from(self.start.longitude));
        let turns = (longitude.midpoint() / 360.0).round();
        let longitude = longitude.sub(&Interval::from(turns * 360.0));
        let latitude = series.atan2_degrees(&z, &x.hypot(&y)?)?;
        self.output.finish(self.sphere.0, longitude, latitude, || {
            let tangent = p
                .cos
                .mul(&heading.cos)
                .mul(&arc.cos)
                .sub(&p.sin.mul(&arc.sin));
            series.atan2_degrees(&p.cos.mul(&heading.sin), &tangent)
        })
    }
}

type Vector<T> = [Interval<T>; 3];

fn unit<T: Endpoint>(p: Point) -> Attempt<Vector<T>> {
    let lat = Angle::<T>::degrees(p.latitude)?;
    let lon = Angle::<T>::degrees(p.longitude)?;
    Ok([lat.cos.mul(&lon.cos), lat.cos.mul(&lon.sin), lat.sin])
}

fn dot<T: Endpoint>(a: &Vector<T>, b: &Vector<T>) -> Interval<T> {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
}

// Signed unit-vector form of van Oosterom and Strackee (1983).
// atan2 preserves the quadrant when the denominator is negative.
fn triangle<T: Endpoint>(h: &Vector<T>, p: &Vector<T>, q: &Vector<T>) -> Attempt<Interval<T>> {
    // The determinant is unchanged by subtracting the anchor. This keeps
    // both factors small in a local fan and avoids cancellation in p x q.
    let u: Vector<T> = std::array::from_fn(|i| p[i].sub(&h[i]));
    let v: Vector<T> = std::array::from_fn(|i| q[i].sub(&h[i]));
    let cross = std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        u[j].mul(&v[k]).sub(&u[k].mul(&v[j]))
    });
    let det = dot(h, &cross);
    let denominator = Interval::from(1.0)
        .add(&dot(h, p))
        .add(&dot(p, q))
        .add(&dot(q, h));
    // The antipode of h may lie on this arc. Try another fan instead of
    // allowing different edges to choose different branches of atan2.
    if !denominator.positive() && !det.positive() && !det.negative() {
        return Err(Failure::Retry("solid angle anchor"));
    }
    Ok(atan2(&det, &denominator)?.times(2.0))
}

pub(crate) fn solid_angle<T: Endpoint>(rings: &[crate::Ring]) -> Attempt<Interval<T>> {
    let vertices: Vec<Vec<_>> = rings
        .iter()
        .map(|ring| ring.iter().copied().map(unit::<T>).collect::<Attempt<_>>())
        .collect::<Attempt<_>>()?;
    let fan = |h: &Vector<T>| -> Attempt<Interval<T>> {
        let mut terms = crate::numeric::Sum::new();
        for ring in &vertices {
            for (p, q) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                terms.push(&triangle(h, p, q)?);
            }
        }
        Ok(terms.finish())
    };
    if let Ok(area) = fan(&vertices[0][0]) {
        return Ok(area);
    }
    for (lon, lat) in [(0.0, 90.0), (0.0, 0.0), (90.0, 0.0), (45.0, 45.0)] {
        let h = unit(Point {
            longitude: lon,
            latitude: lat,
        })?;
        if let Ok(area) = fan(&h) {
            return Ok(area);
        }
    }
    Err(Failure::Retry("solid angle anchor"))
}

/// Prove equality in the great-circle determinant when a numerical
/// enclosure contains zero. Every stored angle is an integral number
/// of 2^-1074 degrees. With ζ that rotation, ζ^(12·2^1074) is a
/// primitive 30th root and Φ_(360·2^1074)(x) = Φ_30(x^(12·2^1074)).
/// See Conrad, §5, identity (6), for this cyclotomic reduction.
/// Only the residues occurring in the 48 monomials need storage.
pub(crate) fn coplanar(points: [Point; 3]) -> bool {
    use num_bigint::BigInt;
    use num_integer::Integer;
    use num_traits::ToPrimitive;
    use std::collections::BTreeMap;

    let units = |degrees: f64| {
        let bits = degrees.abs().to_bits();
        let exponent = (bits >> 52) as usize;
        let significand = (bits & ((1 << 52) - 1)) | (u64::from(exponent != 0) << 52);
        let n = BigInt::from(significand) << exponent.saturating_sub(1);
        if degrees < 0. { -n } else { n }
    };
    let lat = points.map(|p| units(p.latitude));
    let lon = points.map(|p| units(p.longitude));
    let stride = BigInt::from(12) << 1074;
    let mut terms = BTreeMap::new();
    // Expand sum_cyclic sin φi cos φj cos φk sin(λk - λj)
    // into exponentials, omitting the common factor -1/16.
    for i in 0..3 {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        for signs in 0..16 {
            let [a, b, c, d] = [1, 2, 4, 8].map(|mask| if signs & mask == 0 { 1_i32 } else { -1 });
            let power = &lat[i] * a + &lat[j] * b + &lat[k] * c + (&lon[k] - &lon[j]) * d;
            let (degree, residue) = power.div_mod_floor(&stride);
            let degree = degree.to_i32().unwrap().rem_euclid(30) as usize;
            terms.entry(residue).or_insert([0_i32; 30])[degree] += a * d;
        }
    }
    terms.into_values().all(|mut coefficients| {
        // Φ_30(x) = x^8 + x^7 - x^5 - x^4 - x^3 + x + 1.
        for j in (8..30).rev() {
            for (k, c) in [(7, 1), (5, -1), (4, -1), (3, -1), (1, 1), (0, 1)] {
                coefficients[j - 8 + k] -= c * coefficients[j];
            }
        }
        coefficients[..8] == [0; 8]
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use geographiclib_rs::{DirectGeodesic, Geodesic, InverseGeodesic};

    fn same_angle(a: f64, b: f64) {
        assert!(longitude_delta(a, b).high.abs() < 1e-11, "{a} vs {b}");
    }

    #[test]
    fn inverse_and_walk_preserve_the_forward_tangent() {
        let linear = crate::LinearUnits::new(0.001).unwrap();
        let sphere = Spheroid::sphere(1., linear, crate::AreaError::default()).unwrap();
        let reference = Geodesic::new(1., 0.);
        for (lon1, lat1, lon2, lat2) in [
            (179., 11., -153., -45.),
            (20., -82., -77., 56.),
            (-45., 90., 167., 41.),
            (-179., -53., 172., -90.),
            (-142., 8., 75., -42.),
        ] {
            let start = Point::new(lon1, lat1).unwrap();
            let end = Point::new(lon2, lat2).unwrap();
            let line = sphere.track(start, end).unwrap();
            let (distance, initial, terminal, _): (f64, f64, f64, f64) =
                reference.inverse(lat1, lon1, lat2, lon2);
            assert!((line.arc - distance).abs() < 1e-14);
            same_angle(line.azimuth, initial);
            same_angle(line.final_azimuth, terminal);
            let (middle, tangent) = sphere.position(line, line.arc / 2.).unwrap();
            let (lat, lon, heading): (f64, f64, f64) =
                reference.direct(lat1, lon1, initial, distance / 2.);
            same_angle(middle.longitude, lon);
            same_angle(middle.latitude, lat);
            same_angle(tangent, heading);
        }
    }
}
