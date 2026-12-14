// Time complete calls on the seeded inputs, including all fallbacks.
use skarn::{Point, Spheroid};
use std::hint::black_box;
use std::time::Instant;

struct Query(Spheroid, Point, Point, f64, f64);

fn main() {
    let mut groups: [Vec<Query>; 4] = std::array::from_fn(|_| Vec::new());
    let input = std::fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
    for line in input.lines().skip(1) {
        let [f, x, y, az, d, xx, yy]: [f64; 7] = line
            .split(',')
            .take(7)
            .map(|v| v.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let i = [1., 10000., 500000.].partition_point(|&max| d > max);
        groups[i].push(Query(
            Spheroid::new(6378137., f).unwrap(),
            Point::new(x, y).unwrap(),
            Point::new(xx, yy).unwrap(),
            az,
            d,
        ));
    }
    for group in &mut groups {
        // Interleave the four flattenings.
        let n = group.len() / 4;
        group.sort_by_key(|q| q.4.to_bits().wrapping_mul(0x9e3779b97f4a7c15));
        assert_eq!(group.len(), 4 * n);
    }
    for (i, group) in groups.iter().enumerate() {
        for operation in ["distance", "bearing", "inverse", "walk"] {
            let call = |Query(s, a, b, az, d): &Query| match operation {
                "distance" => {
                    black_box(s.distance(*a, *b).unwrap());
                }
                "bearing" => {
                    black_box(s.bearing(*a, *b).unwrap());
                }
                "inverse" => {
                    black_box(s.inverse(*a, *b).unwrap());
                }
                _ => {
                    black_box(s.walk(*a, *az, *d).unwrap());
                }
            };
            group.iter().take(32).for_each(call);
            let start = Instant::now();
            group.iter().for_each(call);
            println!("{i},{operation},{}", start.elapsed().as_nanos());
        }
    }
}
