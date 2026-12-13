//! Sample circular caps and equidistant offsets directly on the spheroid.
use crate::segment::Segment;
use crate::{Error, LineString, Point, Region, Ring, Spheroid};
use std::f64::consts::{FRAC_PI_2, TAU};

struct Buffer<'a> {
    spheroid: &'a Spheroid,
    radius: f64,
    segments: usize,
}

impl Spheroid {
    /// A geodesic polygon approximating a disc, with one vertex per sample.
    pub fn buffer_point(&self, point: Point, radius: f64, segments: usize) -> Result<Ring, Error> {
        let buffer = Buffer::new(self, radius, segments)?;
        let mut vertices = Vec::new();
        vertices
            .try_reserve_exact(segments)
            .map_err(|_| Error::InvalidResolution)?;
        for i in 0..segments {
            vertices.push(buffer.offset(point, -360.0 * i as f64 / segments as f64)?);
        }
        let ring = Ring::new(vertices)?;
        self.validate(&ring)?;
        Ok(ring)
    }

    /// Round-ended corridor around a polyline. Bends and self-crossings are
    /// resolved by taking the union of the individual edge buffers.
    pub fn buffer_line(
        &self,
        line: &LineString,
        radius: f64,
        segments: usize,
    ) -> Result<Region, Error> {
        let buffer = Buffer::new(self, radius, segments)?;
        let edges = self.line_edges(line)?;
        let mut parts = edges
            .into_iter()
            .map(|edge| buffer.corridor(edge.segment))
            .collect::<Result<Vec<_>, _>>()?;
        // Merge in balanced pairs so early edges aren't reprocessed for
        // every subsequent vertex along a long line.
        while parts.len() > 1 {
            let mut next = Vec::with_capacity(parts.len().div_ceil(2));
            let mut iter = parts.into_iter();
            while let Some(a) = iter.next() {
                next.push(match iter.next() {
                    Some(b) => self.union(&a, &b)?,
                    None => a,
                });
            }
            parts = next;
        }
        Ok(parts.pop().expect("LineString has at least one edge"))
    }
}

impl<'a> Buffer<'a> {
    fn new(spheroid: &'a Spheroid, radius: f64, segments: usize) -> Result<Self, Error> {
        if !radius.is_finite() || radius <= 0.0 {
            return Err(Error::InvalidBufferRadius);
        }
        if segments < 4 || segments > isize::MAX as usize / std::mem::size_of::<Point>() {
            return Err(Error::InvalidResolution);
        }
        Ok(Self {
            spheroid,
            radius,
            segments,
        })
    }

    fn offset(&self, origin: Point, bearing: f64) -> Result<Point, Error> {
        let p = self.spheroid.walk(origin, bearing, self.radius)?;
        // A direct geodesic can continue past its cut point. Its endpoint
        // would then be closer to the source than the requested radius.
        if (self.spheroid.distance(origin, p)? - self.radius).abs() > self.spheroid.tolerance() {
            return Err(Error::InvalidBufferRadius);
        }
        Ok(p)
    }

    fn corridor(&self, edge: Segment) -> Result<Region, Error> {
        let half = self.segments.div_ceil(2);
        // Sample long sides too. An offset of a geodesic is generally curved.
        let intervals = ((edge.length / self.spheroid.equatorial_radius() / TAU
            * self.segments as f64)
            .ceil() as usize)
            .max(1);
        // Near a quarter circumference the two offsets can collapse or
        // fold back past the poles of the geodesic. Sample discs along the
        // segment instead. On a sphere, once the radius reaches a quadrant
        // every point in the corridor lies in at least one endpoint disc.
        let s = self.spheroid;
        let quadrant = FRAC_PI_2 * s.equatorial_radius() * (1.0 - s.flattening().abs());
        if self.radius >= quadrant {
            let disc = |p| s.buffer_point(p, self.radius, self.segments);
            let mut region = s.union(&disc(edge.start)?, &disc(edge.end)?)?;
            if s.flattening() != 0.0 {
                for i in 1..intervals {
                    if region.is_full() {
                        break;
                    }
                    let (p, _) = s.position(edge, edge.length * (i as f64 / intervals as f64))?;
                    region = s.union(&region, &disc(p)?)?;
                }
            }
            return Ok(region);
        }
        let mut vertices = Vec::new();
        vertices
            .try_reserve_exact(2 * (half + intervals))
            .map_err(|_| Error::InvalidResolution)?;
        for i in 0..half {
            let angle = 180.0 * i as f64 / half as f64;
            vertices.push(self.offset(edge.start, edge.azimuth - 90.0 - angle)?);
        }
        vertices.push(self.offset(edge.start, edge.azimuth + 90.0)?);
        let mut left = Vec::with_capacity(intervals);
        for i in 1..intervals {
            let (p, az) = self
                .spheroid
                .position(edge, edge.length * (i as f64 / intervals as f64))?;
            vertices.push(self.offset(p, az + 90.0)?);
            left.push(self.offset(p, az - 90.0)?);
        }
        for i in 0..=half {
            let angle = 180.0 * i as f64 / half as f64;
            vertices.push(self.offset(edge.end, edge.final_azimuth + 90.0 - angle)?);
        }
        vertices.extend(left.into_iter().rev());
        let ring = Ring::new(vertices)?;
        self.spheroid.validate(&ring)?;
        Ok(ring.into())
    }
}
