//! Absolute goals for measurements that can use Cartesian chords.
mod support;
use skarn::{Error, LineString, LinearUnits, Measurements, Point, Ring, Spheroid};

const A: f64 = 6_378_137.;
const F: f64 = 1. / 298.257223563;

fn p(x: f64, y: f64) -> Point {
    Point::new(x, y).unwrap()
}

fn explicit_limit(s: &Spheroid) -> Measurements<'_> {
    s.measurements()
        .with_linear_error(LinearUnits::new(0.001).unwrap())
}

fn angle_error(a: f64, b: f64) -> f64 {
    assert!((0. ..360.).contains(&a));
    let delta = (a - b).abs();
    delta.min(360. - delta)
}

#[test]
fn point_goals_match_elliptic_integrals() {
    // Independent 256-bit elliptic integrals on the stored coordinates
    // using experiments/bounds/check.py. Include the antimeridian,
    // headings just west of north and large polar longitude differences.
    #[rustfmt::skip]
    let cases = [
        (F, p(179.7, 45.), p(-179.4, 45.7), 105006.59373426932, 41.875258880522296),
        (F, p(-0.01, -45.), p(-0.92, -45.7), 105534.5019329347, 222.18691734526405),
        (F, p(-179., 89.), p(-49., 89.7), 135682.42884427545, 10.90586586235318),
        (F, p(0., 12.), p(-1e-15, 12.1), 11062.26855545963, 359.99999999999943),
        (F, p(44., -1.), p(46.65, -0.01), 314638.74693771056, 69.65544204054665),
        (0.02, p(16., 33.), p(16.57, 33.16), 56246.68524538308, 71.81051400674275),
        (-0.02, p(16., 33.), p(16.57, 33.16), 55896.285408101154, 70.8413081495345),
        (-0.02, p(32., -72.), p(27., -72.5), 175398.43218691237, 249.40801721221024),
        (0.02, p(56., 69.), p(60., 67.), 281891.875076861, 141.133186844194),
        (0., p(91., -60.), p(92., -60.8), 104660.04162392697, 148.74158663937854),
    ];
    for (f, a, b, length, initial) in cases {
        let s = Spheroid::new(A, f, support::linear_limit()).unwrap();
        for linear in [1., 0.001, 1e-8] {
            let m = s
                .measurements()
                .with_linear_error(LinearUnits::new(linear).unwrap());
            let (d, az) = m.inverse(a, b).unwrap();
            let line = LineString::new([a, b]).unwrap();
            for value in [
                d,
                m.distance(a, b).unwrap(),
                m.distance(b, a).unwrap(),
                m.length(&line).unwrap(),
            ] {
                assert!((value - length).abs() <= linear);
            }
            assert!((d - length).hypot(length * angle_error(az, initial).to_radians()) <= linear);
            for value in [az, m.bearing(a, b).unwrap()] {
                assert!(length * angle_error(value, initial).to_radians() <= linear);
            }
        }
    }
}

#[test]
fn the_default_matches_an_absolute_limit_for_every_linear_result() {
    let a = p(179.7, 45.);
    let b = p(-179.4, 45.7);
    let line = LineString::new([a, b]).unwrap();
    let ring = Ring::new([a, b, p(-179.4, 45.)]).unwrap();
    for radius in [f64::MIN_POSITIVE, 1., A / 1000., A, 2.8e307] {
        let s = Spheroid::new(radius, F, support::linear_limit()).unwrap();
        let m = explicit_limit(&s);
        let length = radius * (105006.59373426932 / A);
        let initial = 41.875258880522296;
        assert_eq!(s.distance(a, b), m.distance(a, b));
        assert_eq!(s.bearing(a, b), m.bearing(a, b));
        assert_eq!(s.inverse(a, b), m.inverse(a, b));
        assert_eq!(s.length(&line), m.length(&line));
        assert_eq!(s.perimeter(&ring), m.perimeter(&ring));
        assert_eq!(s.walk(a, initial, length), m.walk(a, initial, length));
        if radius <= A {
            let (d, az) = s.inverse(a, b).unwrap();
            assert!((d - length).hypot(length * angle_error(az, initial).to_radians()) <= 0.001);
            assert!(s.perimeter(&ring).is_ok());
        }
    }
}

#[test]
fn many_equal_errors_cannot_spend_the_total_on_each_edge() {
    // At one degree the cubic chord correction on a sphere misses by
    // about 0.05 mm per edge, more than 3 mm over 64 edges.
    let points: Vec<_> = (0..=64).map(|i| p(i as f64, 0.)).collect();
    let path = LineString::new(points).unwrap();
    for radius in [f64::MIN_POSITIVE, 1., A, 2.8e307] {
        let s = Spheroid::sphere(radius, support::linear_limit()).unwrap();
        let cap = LinearUnits::new(radius * (0.001 / A)).unwrap();
        let m = s.measurements().with_linear_error(cap);
        let total = m.length(&path).unwrap();
        assert!((total - radius * 64_f64.to_radians()).abs() <= cap.get());
        assert!(
            (m.distance(path[0], path[1]).unwrap() - radius * 1_f64.to_radians()).abs()
                <= cap.get()
        );
    }
}

#[test]
fn length_preserves_errors_and_resets_the_cached_vertex_between_rings() {
    let s = Spheroid::wgs84();
    let m = explicit_limit(&s);
    let a = p(0., 0.);
    let b = p(0.1, 0.);
    let ambiguous = LineString::new([a, b, a, b, a, p(179.8, 0.)]).unwrap();
    assert_eq!(m.length(&ambiguous), Err(Error::AmbiguousSegment));
    let outer = Ring::new([a, b, p(0.1, 0.1), p(0., 0.1)]).unwrap();
    let inner = Ring::new([p(0.02, 0.02), p(0.05, 0.02), p(0.04, 0.08)]).unwrap();
    let region = s.difference(&outer, &inner).unwrap();
    assert_eq!(region.rings().len(), 2);
    let perimeter = s
        .measurements()
        .with_linear_error(LinearUnits::new(1e-8).unwrap())
        .perimeter(&region)
        .unwrap();
    assert!((m.perimeter(&region).unwrap() - perimeter).abs() < 0.001);
}

#[test]
fn a_chord_near_overflow_cannot_hide_or_create_an_earlier_error() {
    // A full turn rounds to MAX. Its last half-degree chord leaves
    // overflow undecided until the tighter pass recomputes the prefix.
    let s = Spheroid::sphere(f64::MAX / std::f64::consts::TAU, support::linear_limit()).unwrap();
    let m = s
        .measurements()
        .with_linear_error(LinearUnits::new(f64::MAX).unwrap());
    for (end, expected) in [(0., Error::AmbiguousSegment), (0.25, Error::LengthOverflow)] {
        let points = [0., 120., -120., -0.5, end, end - 180.].map(|x| p(x, 0.));
        let path = LineString::new(points).unwrap();
        assert_eq!(m.length(&path), Err(expected));
    }
}

#[cfg(feature = "bench-counters")]
#[test]
fn dispatch_is_conditional_on_the_requested_outputs() {
    use skarn::bench_counters::{take_chord, take_vector};
    let s = Spheroid::wgs84();
    let m = explicit_limit(&s);
    let a = p(179.7, 45.);
    let b = p(-179.4, 45.7);
    let line = LineString::new([a, b]).unwrap();
    take_chord();
    s.distance(a, b).unwrap();
    s.bearing(a, b).unwrap();
    s.inverse(a, b).unwrap();
    s.length(&line).unwrap();
    assert_eq!(take_chord(), 4);
    let strict = m.with_linear_error(LinearUnits::new(1e-8).unwrap());
    strict.distance(a, b).unwrap();
    strict.bearing(a, b).unwrap();
    strict.inverse(a, b).unwrap();
    strict.length(&line).unwrap();
    assert_eq!(take_chord(), 0);
    m.distance(a, b).unwrap();
    m.bearing(a, b).unwrap();
    m.inverse(a, b).unwrap();
    m.length(&line).unwrap();
    assert_eq!(take_chord(), 4);

    // Each individual chord bound fits at 0.98°, but the combined
    // displacement exceeds 1 mm. Refine the pair from the original inputs.
    let (west, east) = (p(0., 0.), p(0.98, 0.));
    s.distance(west, east).unwrap();
    s.bearing(west, east).unwrap();
    assert_eq!(take_chord(), 2);
    let (d, az) = s.inverse(west, east).unwrap();
    assert_eq!(take_chord(), 0);
    assert!((d - A * 0.98_f64.to_radians()).abs() <= 0.001);
    assert_eq!(az, 90.);

    // The direction passes at this separation, but the distance needs
    // a larger allowance. An unverified pair must fall back together.
    let c = p(-178.8, 45.);
    m.distance(a, c).unwrap();
    m.inverse(a, c).unwrap();
    assert_eq!(take_chord(), 0);
    m.bearing(a, c).unwrap();
    m.with_linear_error(LinearUnits::new(1.).unwrap())
        .inverse(a, c)
        .unwrap();
    assert_eq!(take_chord(), 2);

    let close = p(179.7000000001, 45.);
    m.bearing(a, close).unwrap();
    m.inverse(a, close).unwrap();
    m.bearing(a, p(0., 90.)).unwrap();
    assert_eq!(take_chord(), 0);

    // Two short chords and two longer packed lanes followed by a
    // one-edge tail. Unresolved lanes still take the original solver.
    let path = LineString::new([0., 0.01, 1.01, 2.01, 2.02, 2.03].map(|x| p(x, 0.))).unwrap();
    take_vector();
    let total = m.length(&path).unwrap();
    assert!((total - A * 2.03_f64.to_radians()).abs() < 0.001);
    assert_eq!(take_chord(), 3);
    #[cfg(target_arch = "x86_64")]
    let packed = is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma");
    #[cfg(not(target_arch = "x86_64"))]
    let packed = false;
    assert_eq!(take_vector(), if packed { 2 } else { 0 });
}
