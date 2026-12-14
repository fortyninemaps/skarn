//! Evaluate independent geodesics together. Only resolved edges are
//! returned. The caller runs the usual adaptive solver for every other edge.
use super::{Ball, Double, Input, Model, Point, Scale, Spheroid};
use crate::Error;
use crate::line_string::sum_lengths;
use crate::numeric::lanes::Packed;

type Edge = (Point, Point);

// A batch is only constructed when the host can execute the kernel.
struct Batch {
    model: Model,
    scale: Scale,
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
            scale: Scale::new(spheroid.equatorial_radius()),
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

    fn fill<const N: usize>(&self, out: &mut [Option<f64>; 4], lanes: [(usize, Input); N]) {
        // SAFETY: Batch::new checked both AVX2 and FMA support.
        let result = unsafe { self.packed(lanes.map(|(_, input)| input)) };
        if let Some(lengths) = result {
            for (i, (index, _)) in lanes.into_iter().enumerate() {
                out[index] = lengths
                    .lane(i)
                    .interval::<Double>()
                    .and_then(|length| self.scale.length(&length).ok());
            }
        }
    }

    fn lengths(&self, edges: [Option<Edge>; 4]) -> [Option<f64>; 4] {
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

impl Spheroid {
    pub(crate) fn sum_edges(
        &self,
        edges: impl ExactSizeIterator<Item = Edge>,
    ) -> Result<f64, Error> {
        let Some(batch) = Batch::new(self, edges.len()) else {
            return sum_lengths(edges.map(|(a, b)| self.edge_length(a, b)));
        };
        let mut edges = edges.fuse();
        let groups = std::iter::from_fn(|| {
            let block = [
                Some(edges.next()?),
                edges.next(),
                edges.next(),
                edges.next(),
            ];
            let lengths = batch.lengths(block);
            Some(block.into_iter().flatten().zip(lengths))
        });
        // Both errors and compensated additions are observed in edge order.
        sum_lengths(groups.flatten().map(|((a, b), length)| {
            let Some(value) = length else {
                return self.edge_length(a, b);
            };
            #[cfg(feature = "bench-counters")]
            {
                crate::bench_counters::attempt::<f64>(false);
                crate::bench_counters::local();
                crate::bench_counters::vector();
            }
            Ok(value)
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geodesic::local::Shortest;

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
        ];
        for f in [-0.02, 0.02] {
            let s = Spheroid::new(6_378_137., f).unwrap();
            let Some(batch) = Batch::new(&s, 4) else {
                return;
            };
            let scalar =
                edges.map(|(start, end)| Shortest { start, end }.local(f)?.length(batch.scale));
            assert!(scalar.iter().all(Option::is_some));
            for offset in 0..edges.len() {
                let indices = std::array::from_fn(|i| (i + offset) % edges.len());
                assert_eq!(
                    batch.lengths(indices.map(|i| Some(edges[i]))),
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
            let scalar = edges.map(|(start, end)| {
                Shortest { start, end }
                    .local(s.flattening())?
                    .length(batch.scale)
            });
            assert_eq!(scalar.iter().flatten().count(), 3);
            assert_eq!(batch.lengths(edges.map(Some)), scalar);
            for i in [0, 2] {
                let [a, b] = [edges[i], edges[i + 1]];
                assert_eq!(
                    batch.lengths([Some(a), None, Some(b), None]),
                    [scalar[i], None, scalar[i + 1], None]
                );
            }
            edges.rotate_left(1);
        }
    }
}
