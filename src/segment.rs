use crate::{Error, Point, Spheroid};
use geographiclib_rs::DirectGeodesic;

/// A unique shortest geodesic on the spheroid used to solve it.
#[derive(Clone, Copy)]
struct Segment {
    start: Point,
    end: Point,
    azimuth: f64,
    length: f64,
}

impl Spheroid {
    // The numerical floor scales with the body (about 90 nm on WGS84).
    fn tolerance(&self) -> f64 {
        64.0 * f64::EPSILON * self.equatorial_radius()
    }

    fn segment(&self, start: Point, end: Point) -> Result<Segment, Error> {
        let (length, azimuth, final_azimuth, _): (f64, f64, f64, f64) = self.solve(start, end);
        if length == 0.0 {
            return Err(Error::CoincidentEndpoints);
        }

        // GeographicLib's multiple-shortest-geodesics cases. Reflection across
        // the equator or the starting meridian can yield a second path.
        // https://geographiclib.sourceforge.io/html/js/tutorial-1-geodesics.html#multiple
        let opposite_latitudes = start.latitude == -end.latitude;
        // A difference rounded to 180° can hide a small longitude offset.
        // At least one of the two half-turn subtractions is exact.
        let half_turn = 180.0_f64.copysign(end.longitude - start.longitude);
        let opposite_meridians = start.longitude + half_turn == end.longitude
            && end.longitude - half_turn == start.longitude;
        if (opposite_latitudes && (opposite_meridians || start.latitude.abs() == 90.0))
            || (self.flattening() > 0.0 && opposite_latitudes && azimuth != final_azimuth)
            || (self.flattening() < 0.0 && opposite_meridians && azimuth % 180.0 != 0.0)
        {
            return Err(Error::AmbiguousSegment);
        }
        Ok(Segment {
            start,
            end,
            azimuth,
            length,
        })
    }

    pub(super) fn edge_length(&self, start: Point, end: Point) -> Result<f64, Error> {
        // Only symmetric endpoints can have multiple shortest paths. Avoid
        // computing azimuths for ordinary edges of a LineString.
        if start.latitude == -end.latitude || (start.longitude - end.longitude).abs() == 180.0 {
            return Ok(self.segment(start, end)?.length);
        }
        Ok(self.distance(start, end))
    }

    /// Does `point` lie on the shortest geodesic from `start` to `end`,
    /// including its endpoints? The segment must be unique and nonzero.
    pub fn point_on_segment(&self, point: Point, start: Point, end: Point) -> Result<bool, Error> {
        let edge = self.segment(start, end)?;
        if point.same_position(start) || point.same_position(end) {
            return Ok(true);
        }
        let distance = self.distance(start, point);
        if distance > edge.length + self.tolerance() {
            return Ok(false);
        }
        // Distance sums lose cross-track information quadratically near
        // the line. Compare directly with the position on the geodesic.
        let candidate = self.walk(start, edge.azimuth, distance.min(edge.length))?;
        Ok(self.distance(point, candidate) <= self.tolerance())
    }

    /// Do the shortest geodesics AB and CD intersect? Endpoint touches and
    /// overlapping segments count. Both segments must be unique and nonzero.
    pub fn segments_intersect(
        &self,
        a: Point,
        b: Point,
        c: Point,
        d: Point,
    ) -> Result<bool, Error> {
        let ab = self.segment(a, b)?;
        let cd = self.segment(c, d)?;
        if a.same_position(c) || a.same_position(d) || b.same_position(c) || b.same_position(d) {
            return Ok(true);
        }
        self.intersects(ab, cd)
    }

    fn intersects(&self, ab: Segment, cd: Segment) -> Result<bool, Error> {
        let tolerance = self.tolerance();
        let span = ab.length + cd.length;
        let (ac, azi_ac, azi_ac_end, _): (f64, f64, f64, f64) = self.solve(ab.start, cd.start);
        if ac > span + tolerance {
            return Ok(false);
        }

        // A global straddle test can pick different crossings on opposite
        // sides of the spheroid. With AC <= span, both arcs are within
        // 2 * span of A and C. Keep that below 3 equatorial radii, short
        // of the cut locus for the supported flattenings. Split using the
        // true midpoint and tangent, preserving the original geodesic.
        if span > 1.5 * self.equatorial_radius() {
            let (long, short) = if ab.length >= cd.length {
                (ab, cd)
            } else {
                (cd, ab)
            };
            let length = long.length / 2.0;
            let (lat, lon, azimuth): (f64, f64, f64) = self.0.direct(
                long.start.latitude,
                long.start.longitude,
                long.azimuth,
                length,
            );
            let mid = Point::new(lon, lat)?;
            let first = Segment {
                end: mid,
                length,
                ..long
            };
            let second = Segment {
                start: mid,
                azimuth,
                length,
                ..long
            };
            return Ok(self.intersects(first, short)? || self.intersects(second, short)?);
        }

        // A crossing requires each segment to straddle the other. Reuse
        // the azimuths at both ends of AC for two of the four side tests.
        let c = ab.side(ac, azi_ac, tolerance);
        let a = cd.side(ac, azi_ac_end + 180.0, tolerance);
        if c == Side::OnSegment || a == Side::OnSegment {
            return Ok(true);
        }
        let (ad, azi_ad, _, _): (f64, f64, f64, f64) = self.solve(ab.start, cd.end);
        if ad > span + tolerance {
            return Ok(false);
        }
        let d = ab.side(ad, azi_ad, tolerance);
        let (cb, azi_cb, _, _): (f64, f64, f64, f64) = self.solve(cd.start, ab.end);
        let b = cd.side(cb, azi_cb, tolerance);
        Ok(d == Side::OnSegment || b == Side::OnSegment || (c.opposes(d) && a.opposes(b)))
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Side {
    Left,
    Right,
    OnSegment,
    OnExtension,
}

impl Side {
    fn opposes(self, other: Self) -> bool {
        matches!(
            (self, other),
            (Self::Left, Self::Right) | (Self::Right, Self::Left)
        )
    }
}

impl Segment {
    // Measure the turn at the common origin of two shortest geodesics.
    fn side(self, distance: f64, azimuth: f64, tolerance: f64) -> Side {
        let (sin, cos) = (azimuth - self.azimuth).to_radians().sin_cos();
        let offset = distance * sin;
        if offset > tolerance {
            Side::Right
        } else if offset < -tolerance {
            Side::Left
        } else if distance <= tolerance || (cos >= 0.0 && distance <= self.length + tolerance) {
            Side::OnSegment
        } else {
            Side::OnExtension
        }
    }
}
