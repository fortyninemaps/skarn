//! Check total length and perimeter against independent reference values.
mod support;
use skarn::{Error, LineString, LinearUnits, Measurements, Point, Ring, Spheroid};

fn p(x: f64, y: f64) -> Point {
    Point::new(x, y).unwrap()
}

// Allow for final rounding near the largest finite length.
fn near_overflow(s: &Spheroid) -> Measurements<'_> {
    s.measurements()
        .with_linear_error(LinearUnits::new(f64::MAX * f64::EPSILON).unwrap())
}

#[test]
fn mixed_scales_use_the_whole_path_on_a_prolate_spheroid() {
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
    // In units of a, from independent 256-bit quadrature on the
    // auxiliary sphere. Dropping the first edge changes only digits
    // beyond binary64 precision.
    let arcs = [
        0.048905869792019094,
        0.048905869792019094,
        0.048905869790203255,
    ];
    for (start, arc) in arcs.into_iter().enumerate() {
        let path = LineString::new(&line[start..]).unwrap();
        for radius in [1e-300, 1., 6_378_137., 2.8e307] {
            let s = Spheroid::new(radius, -0.02, support::linear_limit()).unwrap();
            let value = s
                .measurements()
                .with_linear_error(LinearUnits::new(radius * arc * (12. * f64::EPSILON)).unwrap())
                .length(&path)
                .unwrap();
            assert!((value / (radius * arc) - 1.).abs() <= 15. * f64::EPSILON);
        }
        let tiny = Spheroid::new(f64::from_bits(1), -0.02, support::linear_limit()).unwrap();
        assert_eq!(tiny.length(&path), Err(Error::LengthOverflow));
    }
}

#[test]
fn errors_follow_the_input_even_within_a_group() {
    let s = Spheroid::sphere(2.8e307, support::linear_limit()).unwrap();
    let s = near_overflow(&s);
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
    // Inclusive limits from independent 256-bit integration of all
    // seven edges on WGS84.
    let perimeter = s
        .measurements()
        .with_linear_error(LinearUnits::new(6e-9).unwrap())
        .perimeter(&region)
        .unwrap();
    assert!((1_768_664.681_245_688_6..=1_768_664.681_245_701).contains(&perimeter));

    // Check both totals with a subnormal limit on a subnormal sphere.
    let tiny = Spheroid::sphere(2.5e-309, support::linear_limit()).unwrap();
    let cap = LinearUnits::new(2.5e-319).unwrap();
    let m = tiny.measurements().with_linear_error(cap);
    let tight = tiny
        .measurements()
        .with_linear_error(LinearUnits::new(f64::from_bits(1)).unwrap());
    assert_eq!(tight.perimeter(&region), Ok(6.95628362181453e-310));
    for ring in [&inner, &outer] {
        let reference = tight.perimeter(ring).unwrap();
        assert!((m.perimeter(ring).unwrap() - reference).abs() < cap.get());
    }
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
    s.measurements()
        .with_linear_error(LinearUnits::new(3e-8).unwrap())
        .length(&line)
        .unwrap();
    assert_eq!(take()[0], 6);
    #[cfg(target_arch = "x86_64")]
    let packed = is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma");
    #[cfg(not(target_arch = "x86_64"))]
    let packed = false;
    assert_eq!(take_vector(), if packed { 5 } else { 0 });
}

fn steps(degrees: f64, count: usize) -> Vec<Point> {
    (0..=count)
        .map(|i| p(degrees * (i % 2) as f64, 0.))
        .collect()
}

#[test]
fn the_total_decides_overflow_in_both_directions() {
    // Equatorial totals a n Δλ π/180 evaluated at 384 bits on the
    // stored inputs. Overflow starts half an ulp above f64::MAX.
    let sphere =
        Spheroid::sphere(f64::MAX / std::f64::consts::TAU, support::linear_limit()).unwrap();
    let sphere = near_overflow(&sphere);
    let mut circuit = [p(0., 0.), p(120., 0.), p(-120., 0.)];
    for _ in 0..2 {
        let boundary = Ring::new(circuit).unwrap();
        let closed = LineString::new([circuit[0], circuit[1], circuit[2], circuit[0]]).unwrap();
        assert_eq!(sphere.length(&closed), Ok(f64::MAX));
        assert_eq!(sphere.perimeter(&boundary), Ok(f64::MAX));
        circuit.reverse();
    }
    for (radius, degrees, n, expected) in [
        (
            2.145_838_114_317_770_6e307,
            120.,
            4,
            Ok(f64::from_bits(f64::MAX.to_bits() - 1)),
        ),
        (
            1.775_866_025_642_293_4e307,
            58.,
            10,
            Err(Error::LengthOverflow),
        ),
        (
            2.591_200_741_817_685_8e306,
            159.,
            25,
            Err(Error::LengthOverflow),
        ),
    ] {
        let s = Spheroid::sphere(radius, support::linear_limit()).unwrap();
        let s = near_overflow(&s);
        let mut vertices = steps(degrees, n);
        for _ in 0..2 {
            assert_eq!(s.length(&LineString::new(&vertices[..]).unwrap()), expected);
            vertices.reverse();
        }
    }
}

#[test]
fn only_a_proven_overflow_takes_priority_over_a_later_ambiguous_edge() {
    for (radius, degrees, n, expected) in [
        (
            2.145_838_114_317_770_6e307,
            120.,
            4,
            Error::AmbiguousSegment,
        ),
        (2.591_200_741_817_685_8e306, 159., 25, Error::LengthOverflow),
        (f64::from_bits(1), 1., 2, Error::AmbiguousSegment),
    ] {
        let s = Spheroid::sphere(radius, support::linear_limit()).unwrap();
        let mut vertices = steps(degrees, n);
        vertices.push(p(if n % 2 == 0 { 180. } else { degrees - 180. }, 0.));
        assert_eq!(
            s.length(&LineString::new(&vertices[..]).unwrap()),
            Err(expected)
        );
        vertices.reverse();
        assert_eq!(
            s.length(&LineString::new(vertices).unwrap()),
            Err(Error::AmbiguousSegment)
        );
    }
}

#[test]
fn underflow_and_insufficient_precision_are_distinct() {
    let unit = f64::from_bits(1);
    let tiny = Spheroid::sphere(unit, support::linear_limit()).unwrap();
    let large = Spheroid::sphere(2_f64.powi(43), support::linear_limit()).unwrap();
    let path = |degrees| LineString::new(steps(degrees, 2)).unwrap();
    // In units of the smallest subnormal, π/90 rounds to zero
    // and π rounds to three. Only the positive length is representable.
    assert_eq!(tiny.length(&path(1.)), Err(Error::LengthOverflow));
    assert_eq!(tiny.length(&path(90.)), Ok(3. * unit));
    assert!(matches!(
        large.length(&path(90.)),
        Err(Error::InsufficientPrecision { .. })
    ));
    // The inverse can lose both components of the tangent on this
    // scale, but the upper bound still proves the whole sum underflows.
    let a = p(0., 0.);
    for f in [0., -0.02, 0.02] {
        let s = Spheroid::new(1e-298, f, support::linear_limit()).unwrap();
        for b in [p(1e-160, 0.), p(1e-160, 1e-160)] {
            let line = LineString::new([a, b, a]).unwrap();
            assert_eq!(s.length(&line), Err(Error::LengthOverflow));
        }
    }
    // Converting the bound to the finest fixed grid would lose this
    // proof for the single edge.
    let s = Spheroid::sphere(1e-200, support::linear_limit()).unwrap();
    let b = p(1e-200, 0.);
    for vertices in [&[a, b][..], &[a, b, a]] {
        let line = LineString::new(vertices).unwrap();
        assert_eq!(s.length(&line), Err(Error::LengthOverflow));
    }
}

#[test]
fn tiny_edges_survive_retries_at_the_overflow_boundary() {
    let s = Spheroid::sphere(f64::MAX / std::f64::consts::TAU, support::linear_limit()).unwrap();
    let s = near_overflow(&s);
    // At 500 bits, 360 + 2(c + b + tiny) degrees falls just below or
    // above the overflow midpoint. The square of the tiny step in
    // radians vanishes on the fixed-point grid in the first pair
    // and retains only a few bits in the second.
    let c = 1.027_077_976_692_929_7e-14;
    for (tiny, b, expected) in [
        (1e-40, 5.282_401_551_497_228e-31, Ok(f64::MAX)),
        (1e-40, 5.282_401_551_747_228e-31, Err(Error::LengthOverflow)),
        (2e-37, 5.282_399_550_547_228e-31, Ok(f64::MAX)),
        (2e-37, 5.282_399_554_547_228e-31, Err(Error::LengthOverflow)),
    ] {
        let mut vertices = [0., tiny, 0., c, 0., b, 0., 120., -120., 0.].map(|x| p(x, 0.));
        for _ in 0..2 {
            assert_eq!(s.length(&LineString::new(vertices).unwrap()), expected);
            vertices.reverse();
        }
    }
}

#[test]
fn an_edge_can_round_to_zero_when_the_total_is_measurable() {
    for (radius, tiny, end, expected) in [
        (1e-298, 1e-30, 1., 1.745_329_251_994_329_3e-300),
        (1e-308, 1e-18, 60., 1.047_197_551_196_597_5e-308),
    ] {
        let s = Spheroid::sphere(radius, support::linear_limit()).unwrap();
        let [a, b, c] = [0., tiny, end].map(|x| p(x, 0.));
        assert_eq!(s.distance(a, b), Err(Error::LengthOverflow));
        for v in [&[a, c][..], &[a, b, c], &[c, b, a]] {
            let value = s
                .measurements()
                .with_linear_error(LinearUnits::new(14. * f64::EPSILON * expected).unwrap())
                .length(&LineString::new(v).unwrap())
                .unwrap();
            assert!((value / expected - 1.).abs() <= 15. * f64::EPSILON);
        }
    }
    // Squaring the first arc can exhaust even the fixed-point solver.
    let s = Spheroid::sphere(1e-298, support::linear_limit()).unwrap();
    let line = LineString::new([0., 1e-155, 1.].map(|x| p(x, 0.))).unwrap();
    let value = s
        .measurements()
        .with_linear_error(LinearUnits::new(5e-315).unwrap())
        .length(&line)
        .unwrap();
    assert!((1.7453292519943234e-300..=1.7453292519943356e-300).contains(&value));
}

#[test]
fn subnormal_edges_meet_the_relative_target_for_the_whole_path() {
    // Inclusive binary64 limits for ±16ε around each 384-bit total.
    for (radius, degrees, n, min, max) in [
        (
            4.3381109157446e-310,
            90.,
            69,
            4.701859197259515e-308,
            4.701859197259548e-308,
        ),
        (
            f64::from_bits(1 << 46),
            90.16,
            83,
            4.54081512563892e-308,
            4.540815125638951e-308,
        ),
        (
            2.9679740198833e-310,
            123.88932020520477,
            73,
            4.684833846218101e-308,
            4.684833846218134e-308,
        ),
        // Short arcs exercise the packed solver. Each individual
        // subnormal distance has too little precision to return alone.
        (
            1e-308,
            0.1,
            1000,
            1.7453292519943233e-308,
            1.7453292519943357e-308,
        ),
    ] {
        let s = Spheroid::sphere(radius, support::linear_limit()).unwrap();
        let mut vertices = steps(degrees, n);
        for _ in 0..2 {
            let value = s
                .measurements()
                .with_linear_error(LinearUnits::new(14. * f64::EPSILON * min).unwrap())
                .length(&LineString::new(&vertices[..]).unwrap())
                .unwrap();
            assert!((min..=max).contains(&value), "{n} steps gave {value:e}");
            vertices.reverse();
        }
    }
}
