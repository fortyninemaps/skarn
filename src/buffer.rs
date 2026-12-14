//! Sample circular caps and equidistant offsets directly on the spheroid.
use crate::geodesic::Offset;
use crate::segment::Track;
use crate::{Error, LineString, Point, Region, Ring, Spheroid};
use std::collections::BTreeMap;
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
        // A corridor is undirected. Sample a retraced arc exactly once
        // in a canonical direction, including when a pole has two frames.
        let mut edges = BTreeMap::new();
        for pair in line.windows(2) {
            let (mut a, mut b) = (pair[0].position(), pair[1].position());
            if a.position_key() > b.position_key() {
                std::mem::swap(&mut a, &mut b);
            }
            edges.insert((a.position_key(), b.position_key()), (a, b));
        }
        let parts = edges
            .into_values()
            .map(|(a, b)| buffer.corridor(self.track(a, b)?))
            .collect::<Result<Vec<_>, _>>()?;
        self.merge_parts(parts)
    }

    fn merge_parts(&self, mut parts: Vec<Region>) -> Result<Region, Error> {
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
        if !radius.is_finite() || radius <= 0.0 || radius / spheroid.equatorial_radius() > 3.3 {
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
        // Sample with the same general line solver as corridor stations.
        // Changing even one rounded vertex can alter a very small buffer.
        let (p, _) = self.spheroid.direct(origin, bearing, self.radius)?;
        self.spheroid.solve(Offset {
            origin,
            bearing,
            radius: self.radius,
            vertex: p,
        })?;
        Ok(p)
    }

    fn corridor(&self, edge: Track) -> Result<Region, Error> {
        let half = self.segments.div_ceil(2);
        // Sample long sides too. An offset of a geodesic is generally curved.
        let intervals = ((edge.arc / TAU * self.segments as f64).ceil() as usize).max(1);
        // Near a quarter circumference the two offsets can collapse or
        // fold back past the poles of the geodesic. Sample discs along the
        // segment instead. On a sphere, once the radius reaches a quadrant
        // every point in the corridor lies in at least one endpoint disc.
        let s = self.spheroid;
        let quadrant = FRAC_PI_2 * s.equatorial_radius() * (1.0 - s.flattening().abs());
        if self.radius >= quadrant {
            let disc = |p| {
                s.buffer_point(p, self.radius, self.segments)
                    .map(Region::from)
            };
            let mut discs = vec![disc(edge.start)?, disc(edge.end)?];
            if s.flattening() != 0. {
                for i in 1..intervals {
                    let (p, _) = s.position(edge, edge.arc * (i as f64 / intervals as f64))?;
                    discs.push(disc(p)?);
                }
            }
            return s.merge_parts(discs);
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
                .position(edge, edge.arc * (i as f64 / intervals as f64))?;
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
