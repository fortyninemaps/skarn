//! Boolean operations on directed geodesic boundaries.
use crate::geodesic::topology::{Crossing, Cut, CutOrder};
use crate::numeric::{Budget, Scale};
use crate::ring::{Boundary, Edge};
use crate::segment::{Contact, Segment};
use crate::{Error, LineString, Point, Region, Ring, Spheroid, Surface};
use std::collections::{BTreeMap, BTreeSet};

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
            .map(|w| Ok(Edge::new(self.segment(w[0], w[1])?)))
            .collect()
    }

    /// Whether the two line strings share any stretch of positive length.
    pub fn overlaps(&self, a: &LineString, b: &LineString) -> Result<bool, Error> {
        let (a, b) = (self.line_edges(a)?, self.line_edges(b)?);
        for x in a {
            for y in &b {
                if x.may_meet(*y)
                    && matches!(x.segment.contact(self, y.segment)?, Contact::Shared(..))
                {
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
        let mut path: Vec<Point> = Vec::new();
        for x in a {
            let edge = x.segment;
            let mut spans = Vec::new();
            for y in &b {
                if !x.may_meet(*y) {
                    continue;
                }
                if let Contact::Shared(u, v) = edge.contact(self, y.segment)? {
                    spans.push(if edge.order(u, v).is_lt() {
                        (u, v)
                    } else {
                        (v, u)
                    });
                }
            }
            spans.sort_by(|a, b| edge.order(a.0, b.0));
            let mut last = None;
            for (u, v) in spans {
                if let Some(previous) = last {
                    if edge.order(u, previous).is_le() {
                        if edge.order(v, previous).is_gt() {
                            path.pop();
                            path.push(v);
                            last = Some(v);
                        }
                        continue;
                    }
                }
                if path.last().is_some_and(|p| !p.same_position(u)) {
                    parts.push(LineString::new(std::mem::take(&mut path))?);
                }
                if path.is_empty() {
                    path.push(u);
                }
                path.push(v);
                last = Some(v);
            }
            if !path.is_empty() && last.is_none_or(|p| !edge.end.same_position(p)) {
                parts.push(LineString::new(std::mem::take(&mut path))?);
            }
        }
        if !path.is_empty() {
            parts.push(LineString::new(path)?);
        }
        Ok(parts)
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
        self.overlay_with_budget(a, b, op, Budget::Extended)
    }

    fn overlay_with_budget(
        &self,
        a: Surface<'_>,
        b: Surface<'_>,
        op: Op,
        budget: Budget,
    ) -> Result<Region, Error> {
        let (a, b) = (self.prepare(a)?, self.prepare(b)?);
        let (left, right) = (a.as_slice(), b.as_slice());
        let mut cuts = vec![Vec::new(); left.len() + right.len()];
        let mut graph = Graph::default();
        let mut occupied: BTreeSet<_> = left
            .iter()
            .chain(right)
            .map(|e| e.segment.start.position_key())
            .collect();
        for (i, x) in left.iter().enumerate() {
            for (j, y) in right.iter().enumerate() {
                if !x.may_meet(*y) {
                    continue;
                }
                let j = j + left.len();
                let mut split = |p| {
                    cuts[i].push(Cut::Vertex(p));
                    cuts[j].push(Cut::Vertex(p));
                };
                match x.segment.contact(self, y.segment)? {
                    Contact::Disjoint => (),
                    Contact::Touch(p) | Contact::Pole(p) => split(p),
                    Contact::Shared(p, q) => {
                        graph.shared.insert((i, j));
                        split(p);
                        split(q);
                    }
                    Contact::Crossing => {
                        let (p, left) = self.0.models.solve(
                            Scale::new(self.equatorial_radius()),
                            Crossing(x.segment, y.segment),
                            budget,
                        )?;
                        // A new transverse vertex must survive projection
                        // to the public coordinates as a distinct event.
                        if !occupied.insert(p.position_key()) {
                            return Err(unresolved("rounded crossings coincide"));
                        }
                        let v = graph.vertex(p);
                        debug_assert_eq!(v, graph.crossings.len());
                        graph.crossings.push(left);
                        cuts[i].push(Cut::Transverse {
                            point: p,
                            other: y.segment,
                        });
                        cuts[j].push(Cut::Transverse {
                            point: p,
                            other: x.segment,
                        });
                    }
                }
            }
        }
        for (i, edge) in left.iter().chain(right).enumerate() {
            graph.split(
                self,
                edge.segment,
                &mut cuts[i],
                i,
                usize::from(i >= left.len()),
            )?;
        }
        let region = graph.finish(self, &a, &b, op)?;
        // Never let a rounding-induced invalid graph escape.
        self.prepare((&region).into())?;
        Ok(region)
    }
}

fn unresolved(decision: &'static str) -> Error {
    Error::InsufficientPrecision {
        operation: "overlay",
        decision,
    }
}

#[derive(Default)]
struct Piece {
    directions: [Option<bool>; 2],
    parent: usize,
}

#[derive(Default)]
struct Graph {
    vertices: Vec<Point>,
    index: BTreeMap<(u64, u64), usize>,
    pieces: BTreeMap<(usize, usize), Piece>,
    shared: BTreeSet<(usize, usize)>,
    // Register all transverse crossings before splitting introduces other
    // vertices. For each crossing vertex, record whether B enters A's left side.
    crossings: Vec<bool>,
}

impl Graph {
    fn vertex(&mut self, p: Point) -> usize {
        *self.index.entry(p.position_key()).or_insert_with(|| {
            self.vertices.push(p);
            self.vertices.len() - 1
        })
    }

    fn split(
        &mut self,
        s: &Spheroid,
        edge: Segment,
        cuts: &mut Vec<Cut>,
        parent: usize,
        input: usize,
    ) -> Result<(), Error> {
        // The crossing enclosure already proves strict interiority on
        // each parent. Its rounded longitude may equal that of an end,
        // particularly for a nearly vertical edge.
        cuts.retain(|cut| {
            !cut.point().same_position(edge.start) && !cut.point().same_position(edge.end)
        });
        cuts.sort_by(|a, b| edge.order(a.point(), b.point()));
        cuts.dedup_by(|a, b| a.point().same_position(b.point()));
        // Distinct correctly rounded monotone coordinates certify order.
        // For a tie, compare the original enclosed distances along the
        // parent. Never infer the order from the other rounded coordinate.
        for i in 1..cuts.len() {
            let mut j = i;
            while j > 0 && edge.order(cuts[j - 1].point(), cuts[j].point()).is_eq() {
                if s.solve(CutOrder(edge, cuts[j - 1], cuts[j]))?.is_lt() {
                    break;
                }
                cuts.swap(j - 1, j);
                j -= 1;
            }
        }
        cuts.insert(0, Cut::Vertex(edge.start));
        cuts.push(Cut::Vertex(edge.end));
        for pair in cuts.windows(2) {
            let (p, q) = (pair[0].point(), pair[1].point());
            // A perturbation at the cut locus can select a different
            // route even if the rounded endpoints are extremely close.
            if cuts.len() > 2 && edge.arc_bound > 2.9 {
                let part = s.track(p, q)?;
                if part.arc > 2.9 {
                    let (mid, _) = s.position(part, part.arc * 0.5)?;
                    if !s.on_edge(mid, edge)? {
                        return Err(unresolved("rounded fragment changed path"));
                    }
                }
            }
            let (u, v) = (self.vertex(p), self.vertex(q));
            let piece = self
                .pieces
                .entry((u.min(v), u.max(v)))
                .or_insert_with(|| Piece {
                    parent,
                    ..Piece::default()
                });
            if piece.parent != parent && !self.shared.contains(&(piece.parent, parent)) {
                return Err(unresolved("distinct paths have the same rounded vertices"));
            }
            if piece.directions[input].replace(u < v).is_some() {
                return Err(Error::IndeterminateTopology);
            }
        }
        Ok(())
    }

    // At an original vertex, each incidence still has a known tangent
    // on its original parent. Check the circular order against the
    // rounded fragments relative to one fixed ray.
    fn check_junction(
        &self,
        s: &Spheroid,
        a: &Boundary,
        b: &Boundary,
        at: usize,
        neighbors: &BTreeSet<usize>,
    ) -> Result<(), Error> {
        let rays = neighbors
            .iter()
            .map(|&v| {
                let piece = &self.pieces[&(at.min(v), at.max(v))];
                let n = a.as_slice().len();
                let (input, edge) = if piece.parent < n {
                    (0, a.as_slice()[piece.parent])
                } else {
                    (1, b.as_slice()[piece.parent - n])
                };
                let forward =
                    piece.directions[input].expect("piece belongs to its parent") == (at < v);
                let original = if forward {
                    edge.segment.end
                } else {
                    edge.segment.start
                };
                (original, self.vertices[v])
            })
            .collect::<Vec<_>>();
        let origin = self.vertices[at];
        for i in 1..rays.len() {
            for j in 1..i {
                if s.clockwise_first(origin, rays[0].0, rays[i].0, rays[j].0)?
                    != s.clockwise_first(origin, rays[0].1, rays[i].1, rays[j].1)?
                {
                    return Err(unresolved("rounded junction changed tangent order"));
                }
            }
        }
        Ok(())
    }

    fn finish(self, s: &Spheroid, a: &Boundary, b: &Boundary, op: Op) -> Result<Region, Error> {
        let mut outgoing = vec![Vec::new(); self.vertices.len()];
        // If neither input has edges, there are no pieces to classify below.
        let mut inside = op.eval(a.is_full(), b.is_full());
        let mut incident = vec![[Vec::new(), Vec::new()]; self.vertices.len()];
        for (&(u, v), piece) in &self.pieces {
            let directions = &piece.directions;
            for (i, &direction) in directions.iter().enumerate() {
                if let Some(forward) = direction {
                    incident[u][i].push((v, forward));
                    incident[v][i].push((u, !forward));
                }
            }
        }

        // Rounding a shallow crossing must preserve the cyclic order
        // of all four incident arcs. Checking only the final rings could
        // miss a switch between two individually simple outputs.
        for (v, &enters_left) in self.crossings.iter().enumerate() {
            let neighbors = |input: usize| -> Result<(Point, Point), Error> {
                let pair = &incident[v][input];
                match pair.as_slice() {
                    &[(u, false), (w, true)] | &[(w, true), (u, false)] => {
                        Ok((self.vertices[u], self.vertices[w]))
                    }
                    _ => Err(unresolved("crossing incidence")),
                }
            };
            let (prev, next) = neighbors(0)?;
            let (from, to) = neighbors(1)?;
            let at = self.vertices[v];
            if s.clockwise_first(at, prev, to, next)? != enters_left
                || s.clockwise_first(at, prev, from, next)? == enters_left
            {
                return Err(unresolved("rounded crossing changed tangent order"));
            }
        }

        // Only a neighboring crossing can move a ray off its original parent.
        let crossings = self.crossings.len();
        for (at, sides) in incident.iter().enumerate().skip(crossings) {
            if sides.iter().any(Vec::is_empty)
                || !sides.iter().flatten().any(|&(v, _)| v < crossings)
            {
                continue;
            }
            let rays: BTreeSet<_> = sides.iter().flatten().map(|&(v, _)| v).collect();
            if rays.len() > 2 {
                self.check_junction(s, a, b, at, &rays)?;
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
            let member = s.off_boundary(other, self.vertices[v])?;
            let mut stack = vec![v];
            while let Some(at) = stack.pop() {
                if membership[at].is_some() || !incident[at][1 - owner].is_empty() {
                    continue;
                }
                membership[at] = Some(member);
                stack.extend(incident[at][owner].iter().map(|&(next, _)| next));
            }
        }

        // At a junction, the first ray clockwise from the fragment
        // exits the other interior if it points out of the vertex.
        let member_at = |u: usize, v: usize, input: usize| -> Result<bool, Error> {
            if let Some(value) = membership[u] {
                return Ok(value);
            }
            let mut choices = incident[u][input].iter().copied();
            let mut first = choices.next().ok_or(Error::IndeterminateTopology)?;
            for candidate in choices {
                if s.clockwise_first(
                    self.vertices[u],
                    self.vertices[v],
                    self.vertices[candidate.0],
                    self.vertices[first.0],
                )? {
                    first = candidate;
                }
            }
            Ok(first.1)
        };
        for ((u, v), Piece { directions, .. }) in self.pieces {
            let mut left = [false; 2];
            let mut right = [false; 2];
            for (i, direction) in directions.into_iter().enumerate() {
                if let Some(forward) = direction {
                    left[i] = forward;
                    right[i] = !forward;
                } else {
                    let member = member_at(u, v, i)?;
                    if member != member_at(v, u, i)? {
                        return Err(unresolved("fragment sides disagree at its endpoints"));
                    }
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
                    let reverse = points[path[path.len() - 2]];
                    for i in 1..choices.len() {
                        if s.clockwise_first(
                            points[at],
                            reverse,
                            points[choices[i]],
                            points[choices[index]],
                        )? {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_inconclusive_split_aborts_the_entire_overlay() {
        let s = Spheroid::wgs84();
        let ring = |x: f64, y: f64| {
            Ring::new(
                [(x, y), (x + 5., y), (x + 5., y + 5.), (x, y + 5.)]
                    .map(|(x, y)| Point::new(x, y).unwrap()),
            )
            .unwrap()
        };
        let a = ring(0., 0.);
        let b = ring(2., 2.);
        assert!(matches!(
            s.overlay_with_budget((&a).into(), (&b).into(), Op::Union, Budget::Binary64),
            Err(Error::InsufficientPrecision {
                operation: "geodesic intersection",
                ..
            })
        ));
        let whole = s.union(&a, &b).unwrap();
        assert_eq!(whole.rings().len(), 1);
        assert_eq!(whole.rings()[0].len(), 8);
    }
}
