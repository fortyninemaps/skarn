//! Boolean operations on directed geodesic boundaries.
use crate::ring::{Boundary, Edge, Location, normal};
use crate::segment::Segment;
use crate::{Error, LineString, Point, Region, Ring, Spheroid, Surface};
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
enum Op {
    Union,
    Intersection,
    Difference,
    SymmetricDifference,
}

impl Op {
    fn eval(self, a: bool, b: bool) -> bool {
        match self {
            Self::Union => a || b,
            Self::Intersection => a && b,
            Self::Difference => a && !b,
            Self::SymmetricDifference => a != b,
        }
    }
}

impl Spheroid {
    pub(crate) fn line_edges(&self, line: &LineString) -> Result<Vec<Edge>, Error> {
        line.windows(2)
            .map(|w| Ok(Edge::new(self, self.segment(w[0], w[1])?)))
            .collect()
    }

    /// Whether the two line strings share any stretch of positive length.
    pub fn overlaps(&self, a: &LineString, b: &LineString) -> Result<bool, Error> {
        let (a, b) = (self.line_edges(a)?, self.line_edges(b)?);
        for &x in &a {
            for &y in &b {
                if x.may_meet(y) && self.shared_endpoints(x.segment, y.segment)?.len() == 2 {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Shared portions in traversal order along the first line string.
    pub fn overlap(&self, a: &LineString, b: &LineString) -> Result<Vec<LineString>, Error> {
        let (a, b) = (self.line_edges(a)?, self.line_edges(b)?);
        let mut parts = Vec::new();
        let mut path = Vec::new();
        for &x in &a {
            let mut intervals = Vec::new();
            for &y in &b {
                if !x.may_meet(y) {
                    continue;
                }
                let hits = self.shared_endpoints(x.segment, y.segment)?;
                if let [u, v] = hits[..] {
                    let from = self.distance(x.segment.start, u)?;
                    let to = self.distance(x.segment.start, v)?;
                    intervals.push(if from < to {
                        (from, to, u, v)
                    } else {
                        (to, from, v, u)
                    });
                }
            }
            intervals.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            let mut last = None;
            for (lo, hi, start, end) in intervals {
                if let Some(previous) = last {
                    if lo <= previous + self.tolerance() {
                        if hi > previous {
                            path.pop();
                            path.push(end);
                            last = Some(hi);
                        }
                        continue;
                    }
                }
                if path
                    .last()
                    .map(|&p| self.distance(p, start))
                    .transpose()?
                    .is_some_and(|d| d > self.tolerance())
                {
                    parts.push(LineString::new(std::mem::take(&mut path))?);
                }
                if path.is_empty() {
                    path.push(start);
                }
                path.push(end);
                last = Some(hi);
            }
            if !path.is_empty() && last.is_none_or(|d| d + self.tolerance() < x.segment.length) {
                parts.push(LineString::new(std::mem::take(&mut path))?);
            }
        }
        if !path.is_empty() {
            parts.push(LineString::new(path)?);
        }
        Ok(parts)
    }

    // Coincident subarcs have two distinct common endpoints. A single
    // common endpoint represents a touch, including a T-junction.
    fn shared_endpoints(&self, a: Segment, b: Segment) -> Result<Vec<Point>, Error> {
        let mut hits = Vec::new();
        for (p, edge) in [(a.start, b), (a.end, b), (b.start, a), (b.end, a)] {
            if !self.on_edge(p, edge)? {
                continue;
            }
            let mut distinct = true;
            for &q in &hits {
                if self.distance(p, q)? <= self.tolerance() {
                    distinct = false;
                    break;
                }
            }
            if distinct {
                hits.push(p);
            }
        }
        Ok(hits)
    }

    /// Locate an already established proper crossing. Subdivide long arcs as
    /// in the predicate, then bracket the change of side on the actual geodesic.
    fn crossing(&self, a: Segment, b: Segment) -> Result<Point, Error> {
        if a.length + b.length > 1.5 * self.equatorial_radius() {
            let (long, short) = if a.length >= b.length { (a, b) } else { (b, a) };
            let (left, right) = self.bisect(long)?;
            if self.on_edge(left.end, short)? {
                return Ok(left.end);
            }
            let half = if self.intersects(left, short)? {
                left
            } else {
                right
            };
            return self.crossing(half, short);
        }
        let side = |p| {
            let (d, az, _, _): (f64, f64, f64, f64) = self.legacy_inverse(b.start, p);
            d * (az - b.azimuth).to_radians().sin()
        };
        let (mut lo, mut hi) = (0., a.length);
        let (mut flo, mut fhi) = (side(a.start), side(a.end));
        for step in 0..64 {
            // Use secant steps first, with bisection to guarantee progress.
            let fraction = if step < 6 && flo != fhi {
                (flo / (flo - fhi)).clamp(0.0, 1.0)
            } else {
                0.5
            };
            let x = lo + fraction * (hi - lo);
            let (p, _) = self.position(a, x)?;
            let f = side(p);
            if f == 0.0
                || hi - lo < self.tolerance() / 8.0
                || (step < 6 && f.abs() < self.tolerance() / 32.0)
            {
                return Ok(p);
            }
            if f.is_sign_negative() == flo.is_sign_negative() {
                lo = x;
                flo = f;
            } else {
                hi = x;
                fhi = f;
            }
        }
        Err(Error::IndeterminateTopology)
    }

    /// Combine the interiors, discarding internal boundaries.
    pub fn union<'a>(
        &self,
        a: impl Into<Surface<'a>>,
        b: impl Into<Surface<'a>>,
    ) -> Result<Region, Error> {
        self.overlay(a.into(), b.into(), Op::Union)
    }

    /// Common area. Isolated points and shared edges alone contribute no area.
    pub fn intersection<'a>(
        &self,
        a: impl Into<Surface<'a>>,
        b: impl Into<Surface<'a>>,
    ) -> Result<Region, Error> {
        self.overlay(a.into(), b.into(), Op::Intersection)
    }

    /// The part of A outside B.
    pub fn difference<'a>(
        &self,
        a: impl Into<Surface<'a>>,
        b: impl Into<Surface<'a>>,
    ) -> Result<Region, Error> {
        self.overlay(a.into(), b.into(), Op::Difference)
    }

    /// The parts belonging to exactly one of A and B.
    pub fn symmetric_difference<'a>(
        &self,
        a: impl Into<Surface<'a>>,
        b: impl Into<Surface<'a>>,
    ) -> Result<Region, Error> {
        self.overlay(a.into(), b.into(), Op::SymmetricDifference)
    }

    fn overlay(&self, a: Surface<'_>, b: Surface<'_>, op: Op) -> Result<Region, Error> {
        let (a, b) = (self.prepare(a)?, self.prepare(b)?);
        let (edges_a, edges_b) = (a.as_slice(), b.as_slice());
        let mut cuts = vec![Vec::new(); edges_a.len() + edges_b.len()];
        for (i, &x) in edges_a.iter().enumerate() {
            for (j, &y) in edges_b.iter().enumerate() {
                if !x.may_meet(y) || !self.intersects(x.segment, y.segment)? {
                    continue;
                }
                let mut hits = self.shared_endpoints(x.segment, y.segment)?;
                if hits.is_empty() {
                    hits.push(self.crossing(x.segment, y.segment)?);
                }
                for p in hits {
                    cuts[i].push(p);
                    cuts[edges_a.len() + j].push(p);
                }
            }
        }
        let mut graph = Graph::default();
        for (i, edge) in edges_a.iter().chain(edges_b).enumerate() {
            graph.split(
                self,
                edge.segment,
                &mut cuts[i],
                usize::from(i >= edges_a.len()),
            )?;
        }
        graph.finish(self, &a, &b, op)
    }
}

// Each undirected fragment records whether each input traverses it forwards,
// backwards, or not at all. This also handles shared edges with unequal splits.
#[derive(Default)]
struct Graph {
    vertices: Vec<Point>,
    normals: Vec<[f64; 3]>,
    pieces: BTreeMap<(usize, usize), [Option<bool>; 2]>,
}

impl Graph {
    fn vertex(&mut self, s: &Spheroid, p: Point) -> Result<usize, Error> {
        let n = normal(p);
        for (i, u) in self.normals.iter().enumerate() {
            if (0..3).all(|k| (n[k] - u[k]).abs() <= 128.0 * f64::EPSILON)
                && (p.same_position(self.vertices[i])
                    || s.distance(p, self.vertices[i])? <= s.tolerance())
            {
                return Ok(i);
            }
        }
        self.normals.push(n);
        self.vertices.push(p);
        Ok(self.vertices.len() - 1)
    }

    fn split(
        &mut self,
        s: &Spheroid,
        edge: Segment,
        cuts: &mut [Point],
        input: usize,
    ) -> Result<(), Error> {
        let mut ordered = cuts
            .iter()
            .map(|&p| Ok((s.distance(edge.start, p)?, p)))
            .collect::<Result<Vec<_>, Error>>()?;
        ordered.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut u = self.vertex(s, edge.start)?;
        for p in ordered.into_iter().map(|(_, p)| p).chain([edge.end]) {
            let v = self.vertex(s, p)?;
            if u == v {
                continue;
            }
            let piece = self.pieces.entry((u.min(v), u.max(v))).or_default();
            if piece[input].replace(u < v).is_some() {
                return Err(Error::IndeterminateTopology);
            }
            u = v;
        }
        Ok(())
    }

    fn finish(self, s: &Spheroid, a: &Boundary, b: &Boundary, op: Op) -> Result<Region, Error> {
        let mut outgoing = vec![Vec::new(); self.vertices.len()];
        // If neither input has edges, there are no pieces to classify below.
        let mut inside = op.eval(a.is_full(), b.is_full());
        let mut incident = vec![[Vec::new(), Vec::new()]; self.vertices.len()];
        for (&(u, v), directions) in &self.pieces {
            for (i, &direction) in directions.iter().enumerate() {
                if let Some(forward) = direction {
                    incident[u][i].push((v, forward));
                    incident[v][i].push((u, !forward));
                }
            }
        }

        // A chain between junctions lies entirely on one side of the other
        // boundary. Classify one vertex per chain, never a tiny sliver near
        // a crossing when a regular vertex is available.
        let mut membership = vec![None; self.vertices.len()];
        for (v, edges) in incident.iter().enumerate() {
            if membership[v].is_some() {
                continue;
            }
            let (owner, other) = match (edges[0].is_empty(), edges[1].is_empty()) {
                (false, true) => (0, b),
                (true, false) => (1, a),
                _ => continue,
            };
            let member = match s.locate(other, self.vertices[v])? {
                Location::Inside => true,
                Location::Outside => false,
                Location::Boundary => return Err(Error::IndeterminateTopology),
            };
            let mut stack = vec![v];
            while let Some(at) = stack.pop() {
                if membership[at].is_some() || !incident[at][1 - owner].is_empty() {
                    continue;
                }
                membership[at] = Some(member);
                stack.extend(incident[at][owner].iter().map(|&(next, _)| next));
            }
        }

        for ((u, v), directions) in self.pieces {
            let mut left = [false; 2];
            let mut right = [false; 2];
            for (i, direction) in directions.into_iter().enumerate() {
                if let Some(forward) = direction {
                    left[i] = forward;
                    right[i] = !forward;
                } else {
                    let member = match membership[u].or(membership[v]) {
                        Some(value) => value,
                        // Both endpoints are junctions. The first ray clockwise
                        // from UV exits the interior if it points out from U.
                        None => {
                            let az = |p| s.bearing(self.vertices[u], self.vertices[p]);
                            let heading = az(v)?;
                            let mut nearest = 360.0;
                            let mut selected = None;
                            for &(next, forward) in &incident[u][i] {
                                let turn = (az(next)? - heading).rem_euclid(360.0);
                                if turn < nearest {
                                    nearest = turn;
                                    selected = Some(forward);
                                }
                            }
                            selected.ok_or(Error::IndeterminateTopology)?
                        }
                    };
                    left[i] = member;
                    right[i] = member;
                }
            }
            inside = op.eval(left[0], left[1]);
            if inside != op.eval(right[0], right[1]) {
                let (start, end) = if inside { (u, v) } else { (v, u) };
                outgoing[start].push(end);
            }
        }
        let rings = trace(s, &self.vertices, &mut outgoing)?;
        Ok(Region::from_boundaries(rings, inside))
    }
}

fn trace(s: &Spheroid, points: &[Point], outgoing: &mut [Vec<usize>]) -> Result<Vec<Ring>, Error> {
    let mut rings = Vec::new();
    for start in 0..points.len() {
        while !outgoing[start].is_empty() {
            let mut path = vec![start];
            while let Some(&at) = path.last() {
                let choices = &mut outgoing[at];
                if choices.is_empty() {
                    return Err(Error::IndeterminateTopology);
                }
                let mut index = 0;
                if choices.len() > 1 && path.len() > 1 {
                    // Follow the first exit clockwise from the reverse of
                    // the incoming edge to keep the selected face on the left.
                    let az = |v: usize| s.bearing(points[at], points[v]);
                    let reverse = az(path[path.len() - 2])?;
                    let mut best = 360.0;
                    for (i, &v) in choices.iter().enumerate() {
                        let turn = (az(v)? - reverse).rem_euclid(360.0);
                        if turn < best {
                            best = turn;
                            index = i;
                        }
                    }
                }
                let next = choices.swap_remove(index);
                if let Some(i) = path.iter().position(|&v| v == next) {
                    let cycle = path.drain(i..).map(|v| points[v]).collect::<Vec<_>>();
                    rings.push(Ring::new(cycle)?);
                    if i == 0 {
                        break;
                    }
                }
                path.push(next);
            }
        }
    }
    Ok(rings)
}
