//! Compare a single geometry call with the same edges evaluated one at a time.
use skarn::{Error, LineString, Point, Ring, Spheroid};

fn p(x: f64, y: f64) -> Point {
    Point::new(x, y).unwrap()
}

// Single-edge calls always use the scalar solver, including its uniqueness
// and precision checks. Keep the same compensated accumulation order.
fn scalar(s: &Spheroid, edges: impl Iterator<Item = (Point, Point)>) -> Result<f64, Error> {
    let (mut sum, mut correction) = (0., 0.);
    for (a, b) in edges {
        let step = s.length(&LineString::new([a, b]).unwrap())? - correction;
        let next = sum + step;
        if !next.is_finite() {
            return Err(Error::LengthOverflow);
        }
        correction = (next - sum) - step;
        sum = next;
    }
    Ok(sum)
}

#[test]
fn tails_and_mixed_scales_match_single_edges_in_both_directions() {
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
    for s in [
        Spheroid::wgs84(),
        Spheroid::sphere(1.).unwrap(),
        Spheroid::new(6.4e6, -0.02).unwrap(),
        Spheroid::new(6.4e6, 0.02).unwrap(),
    ] {
        for _ in 0..2 {
            vertices.reverse();
            for n in 2..=vertices.len() {
                let line = LineString::new(&vertices[..n]).unwrap();
                let expected = scalar(&s, line.windows(2).map(|w| (w[0], w[1]))).unwrap();
                assert_eq!(s.length(&line), Ok(expected), "prefix of {n} points");
            }
        }
    }
}

#[test]
fn tiny_steps_and_extreme_radii_preserve_rounding_and_fallbacks() {
    let line = LineString::new([
        p(0., 0.),
        p(1e-40, 0.),
        p(0., 1e-10),
        p(0., 1.),
        p(0.00001, 1.),
        p(0., 2.),
        p(0., 2.000000000001),
        p(0.5, 1.5),
    ])
    .unwrap();
    for radius in [f64::from_bits(1), 1e-300, 1., 6_378_137., 2.8e307] {
        let s = Spheroid::new(radius, -0.02).unwrap();
        for start in 0..3 {
            let path = LineString::new(&line[start..]).unwrap();
            assert_eq!(
                s.length(&path),
                scalar(&s, path.windows(2).map(|w| (w[0], w[1])))
            );
        }
    }
}

#[test]
fn errors_follow_the_input_even_within_a_group() {
    let s = Spheroid::sphere(2.8e307).unwrap();
    // A full turn plus five degrees fits. Another five degrees overflows
    // the sum, immediately before the antipodal edge in the same group.
    let mut points = [0., 90., 180., -90., 0., 5., 10., -170., -169.].map(|x| p(x, 0.));
    assert!(s.length(&LineString::new(&points[..6]).unwrap()).is_ok());
    assert_eq!(
        s.length(&LineString::new(points).unwrap()),
        Err(Error::LengthOverflow)
    );
    points.reverse();
    assert_eq!(
        s.length(&LineString::new(points).unwrap()),
        Err(Error::AmbiguousSegment)
    );
}

#[test]
fn every_ring_closes_even_when_a_group_straddles_a_hole() {
    let s = Spheroid::wgs84();
    let outer = Ring::new([p(0., 0.), p(4., 0.), p(2., 4.)]).unwrap();
    let inner = Ring::new([p(1.5, 0.5), p(2.5, 0.5), p(2.5, 1.), p(1.5, 1.)]).unwrap();
    let region = s.difference(&outer, &inner).unwrap();
    assert_eq!(region.rings().len(), 2);
    let edges = region
        .rings()
        .iter()
        .flat_map(|r| r.iter().copied().zip(r.iter().copied().cycle().skip(1)));
    assert_eq!(s.perimeter(&region), Ok(scalar(&s, edges).unwrap()));
}

#[cfg(feature = "bench-counters")]
#[test]
fn count_only_resolved_lanes_once_including_the_tail() {
    use skarn::bench_counters::{take, take_vector};
    let s = Spheroid::wgs84();
    let line = LineString::new([
        p(0., 0.),
        p(0., 1.),
        p(90., 1.),
        p(90., 1.001),
        p(91., 1.001),
        p(91., 1.002),
        p(91., 2.),
    ])
    .unwrap();
    take();
    take_vector();
    s.length(&line).unwrap();
    assert_eq!(take()[0], 6);
    #[cfg(target_arch = "x86_64")]
    let packed = is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma");
    #[cfg(not(target_arch = "x86_64"))]
    let packed = false;
    assert_eq!(take_vector(), if packed { 5 } else { 0 });
}
