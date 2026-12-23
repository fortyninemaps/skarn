//! Evaluate independent geodesics together. Only resolved edges are
//! returned. The caller runs the usual adaptive solver for every other edge.
use super::{Ball, Input, Model, Point, Spheroid, local_arc};
use crate::Error;
use crate::numeric::Interval;
use crate::numeric::lanes::Packed;

type Edge = (Point, Point);

// A batch is only constructed when the host can execute the kernel.
struct Batch {
    model: Model,
}

fn supported() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

impl Batch {
    fn new(spheroid: &Spheroid, count: usize) -> Option<Self> {
        if count < 2 || !supported() {
            return None;
        }
        Some(Self {
            model: Model::new(spheroid.flattening())?,
        })
    }

    // The closure puts the shared rotation routine in this target-feature
    // context, so it too gets packed operations and hardware mul_add.
    #[allow(
        clippy::redundant_closure,
        reason = "specialise rotation for the same CPU features"
    )]
    #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
    unsafe fn packed<const N: usize>(&self, inputs: [Input; N]) -> Option<Ball<Packed<N>>> {
        self.model
            .solve(|i| inputs[i], |x| super::rotate(x))
            .map(|s| s.length)
    }

    fn fill<const N: usize>(
        &self,
        out: &mut [Option<Interval<f64>>; 4],
        lanes: [(usize, Input); N],
    ) {
        // SAFETY: Batch::new checked both AVX2 and FMA support.
        let result = unsafe { self.packed(lanes.map(|(_, input)| input)) };
        if let Some(lengths) = result {
            for (i, (index, _)) in lanes.into_iter().enumerate() {
                out[index] = local_arc(lengths.lane(i));
            }
        }
    }

    fn arcs(&self, edges: [Option<Edge>; 4]) -> [Option<Interval<f64>>; 4] {
        let mut ready = edges.into_iter().enumerate().filter_map(|(i, edge)| {
            let (a, b) = edge?;
            Some((i, Input::new(a, b)?))
        });
        let mut out = [None; 4];
        if let (Some(a), Some(b)) = (ready.next(), ready.next()) {
            match ready.next() {
                // A third edge pads the fourth lane at its own output index.
                Some(c) => self.fill(&mut out, [a, b, c, ready.next().unwrap_or(c)]),
                None => self.fill(&mut out, [a, b]),
            }
        }
        out
    }
}

enum Estimate {
    Chord(Interval<f64>),
    Packed(Interval<f64>),
    Scalar,
}

impl Spheroid {
    pub(in crate::geodesic) fn edge_arcs(
        &self,
        edges: impl ExactSizeIterator<Item = Edge>,
        mut chord: impl FnMut(Point, Point) -> Option<Interval<f64>>,
    ) -> impl Iterator<Item = Result<Interval<f64>, Error>> {
        let batch = Batch::new(self, edges.len());
        let mut edges = edges.fuse();
        let groups = std::iter::from_fn(move || {
            let block = [
                Some(edges.next()?),
                edges.next(),
                edges.next(),
                edges.next(),
            ];
            // Leave the other lanes available for the packed solver,
            // even when only part of this block fits the chord budget.
            let mut pending = block;
            let fast = pending.each_mut().map(|slot| {
                let (a, b) = (*slot)?;
                let arc = chord(a, b)?;
                *slot = None;
                Some(arc)
            });
            let packed = batch
                .as_ref()
                .map_or([None; 4], |batch| batch.arcs(pending));
            let arcs = std::array::from_fn::<_, 4, _>(|i| match (fast[i], packed[i]) {
                (Some(value), _) => Estimate::Chord(value),
                (_, Some(value)) => Estimate::Packed(value),
                _ => Estimate::Scalar,
            });
            Some(block.into_iter().flatten().zip(arcs))
        });
        groups.flatten().map(|((a, b), arc)| {
            let value = match arc {
                Estimate::Scalar => return self.edge_arc(a, b),
                Estimate::Chord(value) | Estimate::Packed(value) => value,
            };
            #[cfg(feature = "bench-counters")]
            {
                crate::bench_counters::attempt::<f64>();
                crate::bench_counters::local();
                if matches!(arc, Estimate::Packed(_)) {
                    crate::bench_counters::vector();
                } else {
                    crate::bench_counters::chord();
                }
            }
            Ok(value)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geodesic::local::Shortest;

    #[test]
    fn tails_and_mixed_scales_match_scalar_intervals_in_both_directions() {
        let p = |lon, lat| Point::new(lon, lat).unwrap();
        let mut vertices = [
            p(179.95, 48.),
            p(-179.97, 48.01),
            p(-179.97, 48.010001),
            p(-179.96, 48.010001),
            p(-177., 48.02),
            p(-105., 20.),
            p(-104.99, 20.001),
            p(-104.99, 20.002),
            p(-105., 90.),
            p(0., 89.),
            p(39., 88.),
            p(39., 87.99999999),
            p(40., 87.),
            p(40.00001, 87.00001),
        ];
        let linear = crate::LinearUnits::new(0.001).unwrap();
        let area = crate::AreaError::default();
        for s in [
            Spheroid::wgs84(),
            Spheroid::sphere(1., linear, area).unwrap(),
            Spheroid::new(6.4e6, -0.02, linear, area).unwrap(),
            Spheroid::new(6.4e6, 0.02, linear, area).unwrap(),
        ] {
            for _ in 0..2 {
                vertices.reverse();
                for n in 2..=vertices.len() {
                    let edges = vertices[..n].windows(2).map(|w| (w[0], w[1]));
                    let scalar = edges.clone().map(|(a, b)| s.edge_arc(a, b));
                    assert!(
                        s.edge_arcs(edges, |_, _| None).eq(scalar),
                        "prefix of {n} points"
                    );
                }
            }
        }
    }

    #[test]
    fn mixed_quadrature_and_longitude_branches_match_scalar_lengths() {
        let p = |lon, lat| Point::new(lon, lat).unwrap();
        let edges = [
            (p(0., 0.), p(1e-7, 1e-7)),
            (p(0., 0.), p(0.01, 0.01)),
            (p(1., 20.), p(1.3, 20.)),
            (p(179., -40.), p(-179., -38.)),
            // Short arc with a longitude step above 0.13 radians.
            (p(179., 83.), p(-148., 85.)),
            // Steps above 0.13 radians in latitude and longitude,
            // respectively, both using the longer arcsine series.
            (p(179., 47.), p(-177., 55.)),
            (p(179., -9.), p(-172.5, -5.5)),
        ];
        let linear = crate::LinearUnits::new(0.001).unwrap();
        for f in [-0.02, 0.02] {
            let s = Spheroid::new(6_378_137., f, linear, crate::AreaError::default()).unwrap();
            let Some(batch) = Batch::new(&s, 4) else {
                return;
            };
            let scalar = edges.map(|(start, end)| Shortest { start, end }.local(f)?.arc());
            assert!(scalar.iter().all(Option::is_some));
            for offset in 0..edges.len() {
                let indices = std::array::from_fn(|i| (i + offset) % edges.len());
                assert_eq!(
                    batch.arcs(indices.map(|i| Some(edges[i]))),
                    indices.map(|i| scalar[i])
                );
            }
        }
    }

    #[test]
    fn each_lane_makes_its_own_precision_decision() {
        let p = |lon, lat| Point::new(lon, lat).unwrap();
        let mut edges = [
            // Different rotation degrees and quadrature orders.
            (p(0., 0.), p(1e-5, 1e-5)),
            (p(179., 4.), p(-179., 4.01)),
            (p(-90., -50.), p(-90., -50.001)),
            // Passes input screening, but the norm is too small to certify.
            (p(0., 0.), p(1e-40, 0.)),
        ];
        let s = Spheroid::wgs84();
        let Some(batch) = Batch::new(&s, 4) else {
            return;
        };
        for _ in 0..4 {
            let scalar =
                edges.map(|(start, end)| Shortest { start, end }.local(s.flattening())?.arc());
            assert_eq!(scalar.iter().flatten().count(), 3);
            assert_eq!(batch.arcs(edges.map(Some)), scalar);
            for i in [0, 2] {
                let [a, b] = [edges[i], edges[i + 1]];
                assert_eq!(
                    batch.arcs([Some(a), None, Some(b), None]),
                    [scalar[i], None, scalar[i + 1], None]
                );
            }
            edges.rotate_left(1);
        }
    }
}
