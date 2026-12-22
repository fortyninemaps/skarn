//! Explicit error limits on regional and longer geodesics.
use skarn::{Degrees, Error, LineString, Measurements, Metres, Point, Spheroid};

const A: f64 = 6_378_137.;
const F: f64 = 1. / 298.257223563;

fn p(x: f64, y: f64) -> Point {
    Point::new(x, y).unwrap()
}

fn goals(s: &Spheroid, linear: f64, angular: f64) -> Measurements<'_> {
    let limit = Metres::new(linear).unwrap();
    s.measurements()
        .with_linear_error(limit)
        .with_position_error(limit)
        .with_bearing_error(Degrees::new(angular).unwrap())
}

fn gap(a: f64, b: f64) -> f64 {
    let d = (a - b).abs();
    d.min(360. - d)
}

#[test]
fn inverse_on_both_sides_of_the_degree_and_tangent_cutoffs() {
    // 256-bit elliptic integrals on the stored inputs, using
    // experiments/bounds/check.py with up to 18 Newton iterations.
    #[rustfmt::skip]
    let cases = [
        (F, p(-123., 49.), p(-117., 51.), 484086.2054435222, 60.37813848523693),
        (F, p(-123., 49.), p(-73., 40.), 4022482.090210719, 85.07498607538204),
        (F, p(179.95, 62.), p(-151., -3.), 7619974.122701837, 148.553683921581),
        (F, p(-122., -1.9), p(38., 5.7), 17775689.742752917, 78.42682650658259),
        (F, p(0., -60.), p(-1e-7, 52.), 12417416.36950093, 359.99999993339776),
        (F, p(10., 89.99999), p(-169.99, -70.), 17770947.574022695, 359.9899999952211),
        (F, p(16., -40.), p(-163.5, 40.5), 19939136.96054406, 335.0546246745872),
        (F, p(16., -40.), p(-163.8, 40.2), 19979379.70612777, 344.18147555711545),
        (0.02, p(12., 24.), p(169., 33.), 13267229.564411817, 21.61013669324694),
        (-0.02, p(-155., -42.), p(-20., 20.), 15259287.782892993, 104.4685206756427),
        (0.004, p(3., 33.), p(-144., -13.), 16005983.263572102, 296.18118716657233),
        (-0.004000000000000001, p(3., 33.), p(-144., -13.), 16028910.84830132, 295.39933283440536),
        (0., p(135., 0.), p(-135., 45.), 10018754.171394622, 45.),
    ];
    for (f, a, b, length, initial) in cases {
        let s = Spheroid::new(A, f).unwrap();
        let line = LineString::new([a, b]).unwrap();
        for (linear, angular) in [(0.001, 1e-5), (0.0001, 1.), (1., 1e-9), (1e-7, 1e-12)] {
            let m = goals(&s, linear, angular);
            let (d, az) = m.inverse(a, b).unwrap();
            for value in [
                d,
                m.distance(a, b).unwrap(),
                m.distance(b, a).unwrap(),
                m.length(&line).unwrap(),
            ] {
                assert!((value - length).abs() <= linear, "{a:?} {b:?} {value}");
            }
            for value in [az, m.bearing(a, b).unwrap()] {
                assert!((0. ..360.).contains(&value));
                assert!(gap(value, initial) <= angular, "{a:?} {b:?} {value}");
            }
        }
    }
}

#[test]
fn walk_checks_include_wrap_polar_displacement_and_complete_turns() {
    // Independent 256-bit reference_walk in experiments/bounds/check.py.
    #[rustfmt::skip]
    let cases = [
        (F, p(179.8, 45.), 14., 520000., p(-178.4640565827163, 49.525895347207985)),
        (F, p(-12., 64.), -23., 11000000., p(-168.37839414237655, 15.138770096525013)),
        (F, p(167., -81.), 562., 61000000., p(-89.55963645076271, 86.60417755667315)),
        (0.02, p(0., 2.), 0.2, 9800000., p(166.80721035494759, 89.14094207533941)),
        (-0.02, p(-11., -32.), 359.91, 100000000., p(168.9989347611818, 42.521065191239835)),
        (0.004, p(-12., 64.), -23., 11000000., p(-168.36977974209898, 15.140297322802816)),
        (-0.004000000000000001, p(0., 23.), 273.1, 11000000., p(-99.3489897632159, -0.4808082613517687)),
        (0., p(130., 89.9999999), 141., 11000000., p(169.0000000097589, -8.81468133086195)),
    ];
    for (f, start, az, length, end) in cases {
        let s = Spheroid::new(A, f).unwrap();
        for cap in [0.001, 1e-7] {
            let actual = goals(&s, cap, 1e-5).walk(start, az, length).unwrap();
            let dx = gap(actual.longitude(), end.longitude());
            let dy = (actual.latitude() - end.latitude()).abs();
            // A meridian and parallel, including reference rounding.
            let error = dy + dx * actual.latitude().to_radians().cos() + 3e-14;
            assert!(1.05 * A * error.to_radians() <= cap, "{actual:?} {end:?}");
        }
    }
}

#[test]
fn goals_scale_with_radius_and_an_unrepresentable_length_still_has_a_bearing() {
    let (a, b) = (p(135., 0.), p(-135., 45.));
    for radius in [f64::MIN_POSITIVE, 1., A, 2.8e307] {
        let s = Spheroid::sphere(radius).unwrap();
        let cap = radius * (0.001 / A);
        let m = goals(&s, cap, 1e-5);
        let (d, az) = m.inverse(a, b).unwrap();
        let length = radius * std::f64::consts::FRAC_PI_2;
        assert!((d - length).abs() < cap);
        assert!((az - 45.).abs() < 1e-5);
        let q = m.walk(a, 45., length).unwrap();
        let angle = gap(q.longitude(), b.longitude()) + (q.latitude() - b.latitude()).abs();
        assert!(angle.to_radians() < cap / radius);
    }
    let unit = f64::from_bits(1);
    let s = Spheroid::sphere(unit).unwrap();
    let m = goals(&s, unit, 1e-5);
    let (a, b) = (p(0., 0.), p(15., 0.));
    assert_eq!(m.distance(a, b), Err(Error::LengthOverflow));
    assert_eq!(m.inverse(a, b), Err(Error::LengthOverflow));
    assert_eq!(m.bearing(a, b), Ok(90.));
}

#[test]
fn a_relaxed_direction_still_requires_one_shortest_route() {
    let a = p(0., 20.);
    for (f, b) in [
        (0.02, p(179., -20.)),
        (-0.02, p(180., -20.1)),
        (0., p(180., -20.)),
    ] {
        let s = Spheroid::new(A, f).unwrap();
        let m = goals(&s, 1e6, 360.);
        assert!(m.distance(a, b).is_ok());
        assert_eq!(m.bearing(a, b), Err(Error::AmbiguousGeodesic));
        assert_eq!(m.inverse(a, b), Err(Error::AmbiguousGeodesic));
        let line = LineString::new([a, b]).unwrap();
        assert_eq!(m.length(&line), Err(Error::AmbiguousSegment));
    }
}

#[cfg(feature = "bench-counters")]
#[test]
fn either_output_can_finish_first_and_a_joint_solve_keeps_that_result() {
    use skarn::bench_counters::take_polynomial;
    let s = Spheroid::wgs84();
    for (a, b, m, nd, nb) in [
        (p(-123., 49.), p(-73., 40.), goals(&s, 0.001, 1e-5), 1, 2),
        (p(179.95, 62.), p(-151., -3.), goals(&s, 0.0001, 1.), 2, 1),
    ] {
        take_polynomial();
        let d = m.distance(a, b).unwrap();
        assert_eq!(take_polynomial(), [1, nd]);
        let az = m.bearing(a, b).unwrap();
        assert_eq!(take_polynomial(), [1, nb]);
        assert_eq!(m.inverse(a, b), Ok((d, az)));
        assert_eq!(take_polynomial(), [1, nd.max(nb)]);
        m.walk(a, az, d).unwrap();
        assert_eq!(take_polynomial(), [1, 1]);
    }
}

#[cfg(feature = "bench-counters")]
#[test]
fn defaults_tight_limits_and_sensitive_branches_keep_the_existing_solvers() {
    use skarn::bench_counters::take_polynomial;
    let s = Spheroid::wgs84();
    let (a, b) = (p(-123., 49.), p(-73., 40.));
    let m = goals(&s, 0.001, 1e-5);
    take_polynomial();
    let (d, az) = s.inverse(a, b).unwrap();
    s.distance(a, b).unwrap();
    s.bearing(a, b).unwrap();
    s.walk(a, az, d).unwrap();
    s.measurements()
        .with_linear_error(Metres::new(0.001).unwrap())
        .inverse(a, b)
        .unwrap();
    s.measurements()
        .with_bearing_error(Degrees::new(1e-5).unwrap())
        .inverse(a, b)
        .unwrap();
    let tight = goals(&s, 1e-7, 1e-12);
    tight.inverse(a, b).unwrap();
    tight.walk(a, az, d).unwrap();
    m.inverse(p(16., -40.), p(-163.8, 40.2)).unwrap();
    m.inverse(a, p(0., 90.)).unwrap();
    m.walk(p(0., 90.), 27., d).unwrap();
    m.walk(a, az, 24. * A).unwrap();
    assert_eq!(take_polynomial(), [0, 0]);
}
