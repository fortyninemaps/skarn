use crate::{Error, Point, Spheroid};

/// A unique shortest geodesic on the spheroid used to solve it.
#[derive(Clone, Copy)]
pub(crate) struct Segment {
    pub start: Point,
    pub end: Point,
    pub azimuth: f64,
    pub final_azimuth: f64,
    pub length: f64,
    // Subsegments use one continuous line, including through a pole.
    origin: Point,
    initial: f64,
    offset: f64,
}

impl Segment {
    pub(crate) fn new(
        start: Point,
        end: Point,
        length: f64,
        azimuth: f64,
        final_azimuth: f64,
    ) -> Self {
        Self {
            start,
            end,
            length,
            azimuth,
            final_azimuth,
            origin: start,
            initial: azimuth,
            offset: 0.,
        }
    }
}

impl Spheroid {
    // The numerical floor scales with the body (about 90 nm on WGS84).
    pub(crate) fn tolerance(&self) -> f64 {
        64.0 * f64::EPSILON * self.equatorial_radius()
    }

    /// Does `point` lie on the shortest geodesic from `start` to `end`,
    /// including its endpoints? The segment must be unique and nonzero.
    pub fn point_on_segment(&self, point: Point, start: Point, end: Point) -> Result<bool, Error> {
        let edge = self.segment(start, end)?;
        self.on_edge(point, edge)
    }

    pub(crate) fn on_edge(&self, point: Point, edge: Segment) -> Result<bool, Error> {
        let Segment { start, end, .. } = edge;
        if point.same_position(start) || point.same_position(end) {
            return Ok(true);
        }
        let distance = self.distance(start, point)?;
        if distance > edge.length + self.tolerance() {
            return Ok(false);
        }
        // Reconstruct from the farther endpoint. Near the start, walking
        // forward by the unsigned distance to a point just behind it would
        // double the apparent separation. Clamp to the finite segment.
        let (origin, azimuth, along) = if distance < edge.length / 2.0 {
            (end, edge.final_azimuth + 180.0, self.distance(end, point)?)
        } else {
            (start, edge.azimuth, distance)
        };
        let candidate = self.walk(origin, azimuth, along.min(edge.length))?;
        Ok(self.distance(point, candidate)? <= self.tolerance())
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

    pub(crate) fn intersects(&self, ab: Segment, cd: Segment) -> Result<bool, Error> {
        let tolerance = self.tolerance();
        let span = ab.length + cd.length;
        let (ac, azi_ac, azi_ac_end, _): (f64, f64, f64, f64) =
            self.legacy_inverse(ab.start, cd.start);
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
            let (first, second) = self.bisect(long)?;
            return Ok(self.intersects(first, short)? || self.intersects(second, short)?);
        }

        // A crossing requires each segment to straddle the other. Reuse
        // the azimuths at both ends of AC for two of the four side tests.
        let c = ab.side(self, cd.start, ac, azi_ac)?;
        let a = cd.side(self, ab.start, ac, azi_ac_end + 180.0)?;
        if c == Side::OnSegment || a == Side::OnSegment {
            return Ok(true);
        }
        let (ad, azi_ad, _, _): (f64, f64, f64, f64) = self.legacy_inverse(ab.start, cd.end);
        if ad > span + tolerance {
            return Ok(false);
        }
        let d = ab.side(self, cd.end, ad, azi_ad)?;
        let (cb, azi_cb, _, _): (f64, f64, f64, f64) = self.legacy_inverse(cd.start, ab.end);
        let b = cd.side(self, ab.end, cb, azi_cb)?;
        Ok(d == Side::OnSegment || b == Side::OnSegment || (c.opposes(d) && a.opposes(b)))
    }

    pub(crate) fn position(&self, edge: Segment, distance: f64) -> Result<(Point, f64), Error> {
        self.direct(edge.origin, edge.initial, edge.offset + distance)
    }

    pub(crate) fn bisect(&self, edge: Segment) -> Result<(Segment, Segment), Error> {
        let length = edge.length / 2.0;
        let (mid, azimuth) = self.position(edge, length)?;
        Ok((
            Segment {
                end: mid,
                final_azimuth: azimuth,
                length,
                ..edge
            },
            Segment {
                start: mid,
                offset: edge.offset + length,
                azimuth,
                length,
                ..edge
            },
        ))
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
    fn side(self, s: &Spheroid, point: Point, distance: f64, azimuth: f64) -> Result<Side, Error> {
        let tolerance = s.tolerance();
        let (sin, cos) = (azimuth - self.azimuth).to_radians().sin_cos();
        let offset = distance * sin;
        Ok(if offset > tolerance {
            Side::Right
        } else if offset < -tolerance {
            Side::Left
        } else if distance <= tolerance || (cos >= 0.0 && distance <= self.length) {
            Side::OnSegment
        } else if distance <= self.length + tolerance && s.distance(self.end, point)? <= tolerance {
            // Beyond the far endpoint, combining two separate tolerances
            // would accept diagonal gaps up to sqrt(2) times the limit.
            Side::OnSegment
        } else {
            Side::OnExtension
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splitting_keeps_the_original_line_and_forward_tangent() {
        for f in [-0.02, 0., 0.02] {
            let s = Spheroid::new(6_378_137., f).unwrap();
            let a = Point::new(174.81, -41.32).unwrap();
            let b = Point::new(-5.50, 40.96).unwrap();
            let line = s.segment(a, b).unwrap();
            let (first, second) = s.bisect(line).unwrap();
            let (third, last) = s.bisect(second).unwrap();
            assert_eq!(first.end, second.start);
            assert_eq!(first.final_azimuth, second.azimuth);
            assert_eq!(
                (third.end, last.azimuth),
                s.position(line, line.length * 0.75).unwrap()
            );
            let reverse = s.segment(b, a).unwrap();
            let (rev_mid, _) = s.position(reverse, line.length * 0.25).unwrap();
            assert!(s.distance(rev_mid, last.start).unwrap() < 3e-8);
        }
    }
}
