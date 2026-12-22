mod support;
use skarn::{Error, LinearUnits, Measurements, Point, Spheroid};
use std::f64::consts::{FRAC_PI_2, PI};

fn point(lon: f64, lat: f64) -> Point {
    Point::new(lon, lat).unwrap()
}

// Tighten the budget for fixtures that check individual coordinates,
// quadrature cutoffs and rounding against high-precision integrals.
fn precise(s: &Spheroid) -> Measurements<'_> {
    s.measurements()
        .with_linear_error(LinearUnits::new(s.equatorial_radius() * 1.6e-15).unwrap())
}

fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} != {expected}"
    );
}

#[test]
fn local_inverse_matches_elliptic_integrals_across_scales() {
    // Independent 350-bit integrals on the exact stored coordinates.
    let earth = Spheroid::wgs84();
    let a = point(-123., 49.);
    for (step, length, initial) in [
        (2_f64.powi(-40), 1.2107460866285736e-7, 33.34340119355188),
        (2_f64.powi(-20), 0.12695592849447324, 33.34340058034528),
        (2_f64.powi(-13), 16.250353014774145, 33.343322702979215),
        (2., 264644.0974559194, 32.04265558230711),
    ] {
        let m = earth
            .measurements()
            .with_linear_error(LinearUnits::new(12. * f64::EPSILON * length).unwrap());
        let b = point(-123. + step, 49. + step);
        let (d, az) = m.inverse(a, b).unwrap();
        for value in [d, m.distance(b, a).unwrap()] {
            assert_close(value, length, 16. * f64::EPSILON * length);
        }
        assert_close(az, initial, 1e-13);
        let p = precise(&earth).walk(a, initial, length).unwrap();
        assert_close(p.longitude(), b.longitude(), 1e-13);
        assert_close(p.latitude(), b.latitude(), 1e-13);
    }
}

#[test]
fn almost_due_east_across_each_quadrature_threshold() {
    // From (13°, 47°), walk due east on the auxiliary sphere for
    // (1 ± 0.0001) times each of the four transitions and the old and
    // new arc caps of 0.125 and 0.17 radians.
    // Round the endpoints, then re-solve with 320-bit elliptic integrals.
    // Small changes in the latitude matter when the north terms cancel.
    let a = point(13., 47.);
    #[rustfmt::skip]
    let pairs = [
        (-0.02, 13.000002056398525, 46.99999999999998, 0.15446121719777758, 90.00000013489085),
        (0.02, 13.000001976150637, 46.999999999999986, 0.1516433717112251, 89.99999987014166),
        (-0.02, 13.034273306600978, 46.99999497941173, 2574.3536224791364, 90.00000000000136),
        (0.02, 13.032935841994659, 46.99999518777533, 2527.389527494692, 89.99999999999578),
        (-0.02, 13.985306142444175, 46.995850385503886, 74012.70184788313, 89.99999999999986),
        (0.02, 13.946858965407094, 46.99602257885474, 72662.4150268148, 90.00000000000014),
        (-0.02, 18.560150833700998, 46.86764462518789, 418338.8221890538, 89.99999999999994),
        (0.02, 18.343698960852006, 46.87311397249091, 410694.67668365914, 90.0),
        (-0.02, 23.645216493392944, 46.512685985351794, 804530.6253607617, 90.0),
        (0.02, 23.23346027249765, 46.532591068011534, 789765.7875820973, 89.99999999999999),
        (-0.02, 27.40410154305505, 46.103246772635586, 1094213.477538345, 89.99999999999999),
        (0.02, 26.85099349280346, 46.13938680252613, 1074031.5631735353, 90.00000000000001),
    ];
    for (i, (f, x, y, length, bearing)) in pairs.into_iter().enumerate() {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&s);
        let b = point(x, y);
        let local = i + 1 < pairs.len();
        #[cfg(feature = "bench-counters")]
        skarn::bench_counters::take_local();
        let (d, az) = m.inverse(a, b).unwrap();
        #[cfg(feature = "bench-counters")]
        assert_eq!(skarn::bench_counters::take_local(), u64::from(local));
        assert_close(d, length, 16. * f64::EPSILON * length);
        assert_close(az, bearing, 1e-13);
        if local {
            assert_eq!(m.distance(a, b), Ok(d));
            assert_eq!(m.bearing(a, b), Ok(az));
        } else {
            // Above the cap the general solves can finish at different precisions.
            assert_close(
                m.distance(a, b).unwrap(),
                length,
                16. * f64::EPSILON * length,
            );
            assert_close(m.bearing(a, b).unwrap(), bearing, 1e-13);
        }
        let p = m.walk(a, bearing, length).unwrap();
        assert_close(p.longitude(), x, 1e-13);
        assert_close(p.latitude(), y, 1e-13);
    }
}

#[test]
fn short_arcs_match_elliptic_integrals_across_the_date_line_and_near_poles() {
    // 280-bit references computed from the binary64 inputs.
    let wgs = Spheroid::wgs84().flattening();
    for (f, a, b, length, bearing) in [
        (
            wgs,
            point(1., 37.),
            point(1.004, 37.003),
            487.4511796735679,
            46.91965517190945,
        ),
        (
            wgs,
            point(1., 37.),
            point(1.008, 37.006),
            974.8922564478621,
            46.917882691527005,
        ),
        (
            0.02,
            point(179., 83.),
            point(-148., 85.),
            443523.3720702286,
            44.1857338509228,
        ),
        (
            -0.02,
            point(-179., -81.),
            point(153., -83.),
            471696.00965890253,
            229.41156261654405,
        ),
        (
            wgs,
            point(179., 47.),
            point(-177., 55.),
            932833.3974458893,
            15.971729970507258,
        ),
        (
            0.02,
            point(32., -2.),
            point(32.0001, 7.),
            962426.9220056101,
            0.0006605740656470021,
        ),
        (
            -0.02,
            point(174., -83.),
            point(-146., -77.),
            966443.8517758461,
            70.0876927863271,
        ),
    ] {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&s);
        let (d, az) = m.inverse(a, b).unwrap();
        assert_close(d, length, 16. * f64::EPSILON * length);
        assert_close(az, bearing, 1e-13);
        assert_eq!(m.distance(a, b), Ok(d));
        assert_eq!(m.bearing(a, b), Ok(az));
        for limit in [0.001, 0.1] {
            let m = s
                .measurements()
                .with_linear_error(LinearUnits::new(limit).unwrap());
            assert_close(m.distance(a, b).unwrap(), length, limit);
            let (d, az) = m.inverse(a, b).unwrap();
            assert_close(d, length, limit);
            assert!((d - length).hypot(length * (az - bearing).to_radians()) <= limit);
        }
    }

    for (f, start, az, distance, end) in [
        (
            0.02,
            point(12., -8.),
            15.,
            500.,
            point(12.00117346734721, -7.99548777230892),
        ),
        (
            0.02,
            point(12., -8.),
            15.,
            700.,
            point(12.001642847298719, -7.99368287863837),
        ),
        (
            wgs,
            point(179.99, 7.5),
            83.,
            540000.,
            point(-175.1474217433974, 8.067518454598256),
        ),
        (
            -0.02,
            point(108., 67.),
            -481.,
            400000.,
            point(100.59150270041384, 64.94604942525974),
        ),
        (
            0.02,
            point(25., 89.),
            23.,
            250000.,
            point(165.03593564356595, 88.6613476497812),
        ),
        (
            -0.02,
            point(-20., 89.5),
            265.,
            750000.,
            point(-100.90023982673084, 83.06844638109649),
        ),
    ] {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&s);
        let p = m.walk(start, az, distance).unwrap();
        assert_close(p.longitude(), end.longitude(), 1e-13);
        assert_close(p.latitude(), end.latitude(), 1e-13);
        for limit in [0.001, 0.1] {
            let m = s
                .measurements()
                .with_linear_error(LinearUnits::new(limit).unwrap());
            let p = m.walk(start, az, distance).unwrap();
            let dx = (p.longitude() - end.longitude()).abs();
            let dy = (p.latitude() - end.latitude()).abs();
            // Meridian and parallel, including reference coordinate rounding.
            assert!(1.05 * s.equatorial_radius() * (dx + dy + 3e-14).to_radians() < limit);
        }
    }
}

#[test]
fn short_arcs_with_zero_longitude_or_zero_auxiliary_height() {
    // Meridian distance = 2 b E(β(3.5°) | −e′²), evaluated at 320 bits.
    // Equatorial distance = a |Δλ|. Neither needs a longitude solve.
    for (f, meridian) in [(-0.02, 810656.5301062698), (0.02, 748433.9314957641)] {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let equator = 6_378_137. * 7_f64.to_radians();
        for (a, b, length, bearing) in [
            (point(13., -3.5), point(13., 3.5), meridian, 0.),
            (point(-176., 0.), point(177., 0.), equator, 270.),
        ] {
            let (d, az) = s.inverse(a, b).unwrap();
            assert_close(d, length, 16. * f64::EPSILON * length);
            assert_eq!(az, bearing);
            let p = s.walk(a, az, length).unwrap();
            assert_close(p.longitude(), b.longitude(), 1e-13);
            assert_close(p.latitude(), b.latitude(), 1e-13);
        }
    }
}

#[test]
fn short_walks_round_both_coordinates_near_the_equator_and_poles() {
    // Nearest binary64 coordinates from 256-bit elliptic integrals.
    // The nearly eastward walks have small changes in reduced latitude.
    // The polar walks turn rapidly in longitude near the opposite meridian.
    let wgs = Spheroid::wgs84().flattening();
    #[rustfmt::skip]
    let walks = [
        (0.02, point(0., 47.), 1., 15., point(3.4114913577803077e-6, 47.00013584860492)),
        (wgs, point(-175., 89.99), 7., 3_200., point(-5.7239219348513055, 89.98123613435745)),
        (-0.02, point(-175., 89.99), 1., 265_000., point(3.9958672840713088, 87.58193585205761)),
        (-0.02, point(0., 0.), 30., 490_000., point(2.2039983059889305, 3.6634321460221297)),
        (wgs, point(0., 0.), 73., 730_000., point(6.273513105015584, 1.9263213463426874)),
        (0.02, point(-4., 3.), 88., 765_000., point(2.8784306200264074, 3.2266230297309995)),
        (-0.02, point(32., 87.), 2., 900_000., point(-151.13646966802776, 84.75161435922477)),
        (wgs, point(179., 47.), 63., 1_000_000., point(-168.4118438707217, 50.4241530168507)),
        (0.02, point(32., -2.), 0.0001, 1_000_000., point(32.000015736058835, 7.351116072599892)),
    ];
    for (f, start, bearing, distance, end) in walks {
        let spheroid = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&spheroid);
        #[cfg(feature = "bench-counters")]
        skarn::bench_counters::take_local();
        assert_eq!(m.walk(start, bearing, distance), Ok(end));
        #[cfg(feature = "bench-counters")]
        assert_eq!(skarn::bench_counters::take_local(), 1);
    }
}

#[test]
fn regional_walk_at_the_split_and_the_outer_limit() {
    // WGS84 elliptic integrals at 320 bits on the stored distances.
    // Test adjacent binary64 distances on both sides of each cut.
    let s = Spheroid::wgs84();
    let m = precise(&s);
    let start = point(27., 43.);
    for (cut, expected) in [
        (0.12, point(34.63852521066035, 47.27528067465351)),
        (0.17, point(38.17629698968407, 48.89057695650353)),
    ] {
        let bits = (cut * s.equatorial_radius()).to_bits();
        for i in [bits - 1, bits, bits + 1] {
            #[cfg(feature = "bench-counters")]
            skarn::bench_counters::take_local();
            let end = m.walk(start, 49., f64::from_bits(i)).unwrap();
            let local = cut == 0.12 || i <= bits;
            #[cfg(feature = "bench-counters")]
            assert_eq!(skarn::bench_counters::take_local(), u64::from(local));
            if local {
                assert_eq!(end, expected);
            } else {
                assert_close(end.longitude(), 38.176296989684076, 1e-13);
                assert_close(end.latitude(), expected.latitude(), 1e-13);
            }
        }
    }
}

#[test]
fn continental_walks_and_inverses_match_elliptic_integrals() {
    // 256-bit references for the stored inputs. The first two walks
    // finish near a pole. Their original binary64 longitude estimates
    // missed the angular limit, so merely skipping retries would fail.
    let wgs = Spheroid::wgs84().flattening();
    let cases = [
        (
            wgs,
            point(-6.082186966733133, 44.41794875748954),
            1.60028351889689,
            4_956_026.774649784,
            point(38.47604450460421, 88.40541582801639),
            (4_956_026.774649784, 1.6002835188968954),
        ),
        (
            wgs,
            point(-75.16200462608028, -56.030089280865255),
            175.95714066240163,
            3_886_800.8004696327,
            point(33.947738655970184, -87.5596762395412),
            (3_886_800.8004696327, 175.95714066240163),
        ),
        (
            wgs,
            point(44., -72.),
            201.,
            2_250_000.,
            point(-53.27918969047701, -82.8524315953487),
            (2_250_000., 201.),
        ),
        (
            -0.02,
            point(12., 56.),
            335.,
            4_500_000.,
            point(-92.28487691797197, 73.31258348547568),
            (4_500_000., 335.),
        ),
        (
            0.02,
            point(169., -27.),
            78.,
            0.8 * 6_378_137.,
            point(-145.58697930460372, -10.060643585592445),
            (5_102_509.6, 78.),
        ),
    ];
    for (f, start, bearing, length, end, (distance, initial)) in cases {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&s);
        #[cfg(feature = "bench-counters")]
        skarn::bench_counters::take();
        let walked = m.walk(start, bearing, length).unwrap();
        let (d, az) = m.inverse(start, end).unwrap();
        #[cfg(feature = "bench-counters")]
        if f == wgs {
            assert_eq!(skarn::bench_counters::take(), [2, 0, 0, 0, 0]);
        }
        assert_close(walked.longitude(), end.longitude(), 1e-13);
        assert_close(walked.latitude(), end.latitude(), 1e-13);
        assert_close(d, distance, 16. * f64::EPSILON * distance);
        assert_close(az, initial, 1e-13);
    }
}

#[test]
fn walk_skips_a_retry_for_the_final_bearing() {
    // The 8,000 km case exercises the general solver beyond the
    // continental limit. At both distances the original general solver
    // retried only for the final bearing. References use 256-bit integrals.
    let s = Spheroid::wgs84();
    let m = s
        .measurements()
        .with_linear_error(LinearUnits::new(3e-8).unwrap());
    for (az, length, x, y) in [
        (211., 1_100_000., 144.14600016554732, -42.311266366071266),
        (113., 8_000_000., -122.37775603504929, -28.809529636191694),
    ] {
        #[cfg(feature = "bench-counters")]
        skarn::bench_counters::take();
        let end = m.walk(point(151., -34.), az, length).unwrap();
        #[cfg(feature = "bench-counters")]
        assert_eq!(skarn::bench_counters::take(), [1, 0, 0, 0, 0]);
        assert_close(end.longitude(), x, 1e-13);
        assert_close(end.latitude(), y, 1e-13);
    }
}

#[test]
fn walk_preserves_small_offsets_from_the_opposite_meridian() {
    let s = Spheroid::sphere(1., support::linear_limit()).unwrap();
    let m = precise(&s);
    for sign in [-1., 1.] {
        let p = m.walk(point(-180., 89.), sign * 1e-14, 0.04).unwrap();
        assert_close(p.longitude(), -sign * 1.7737721814186065e-14, 1e-27);
        assert_close(p.latitude(), 88.70816881947671, 1e-13);
    }
}

#[cfg(feature = "bench-counters")]
#[test]
fn normal_point_queries_take_the_short_path_and_antipodes_do_not() {
    use skarn::bench_counters;
    let s = Spheroid::wgs84();
    let m = precise(&s);
    let (a, b) = (point(-123., 49.), point(-121., 51.));
    bench_counters::take();
    bench_counters::take_local();
    let (d, az) = m.inverse(a, b).unwrap();
    m.distance(a, b).unwrap();
    m.bearing(a, b).unwrap();
    m.walk(a, az, d).unwrap();
    assert_eq!(bench_counters::take_local(), 4);
    assert_eq!(bench_counters::take(), [4, 0, 0, 0, 0]);
    assert_eq!(
        m.inverse(a, point(57., -49.)),
        Err(Error::AmbiguousGeodesic)
    );
    assert_eq!(bench_counters::take_local(), 0);
}

#[test]
fn wgs84_nearly_antipodal() {
    // Wellington to Salamanca, from GeographicLib's inverse example.
    // https://geographiclib.sourceforge.io/html/python/examples.html
    let earth = Spheroid::wgs84();
    let m = precise(&earth);
    let start = point(174.81, -41.32);
    let end = point(-5.50, 40.96);
    let (distance, bearing) = m.inverse(start, end).unwrap();
    assert_close(distance, 19_959_679.267_354, 1e-6);
    assert_close(bearing, 161.067_669_986, 1e-9);
    assert_close(m.distance(end, start).unwrap(), distance, 1e-8);
    assert_eq!(m.bearing(start, end), Ok(bearing));
}

#[test]
fn walk_follows_the_full_distance_from_perth() {
    // GeographicLib's direct example goes beyond a half turn.
    // https://geographiclib.sourceforge.io/html/python/examples.html
    let destination = Spheroid::wgs84()
        .walk(point(115.74, -32.06), 225.0, 20_000_000.0)
        .unwrap();
    assert_close(destination.longitude(), -63.959_252_783_637, 1e-10);
    assert_close(destination.latitude(), 32.111_955_291_432, 1e-10);
}

#[test]
fn walk_recovers_the_endpoint_on_each_spheroid() {
    let start = point(158.0, -37.5);
    let end = point(-141.2, 63.4);
    for spheroid in [
        Spheroid::wgs84(),
        Spheroid::sphere(1_737_400.0, support::linear_limit()).unwrap(),
        Spheroid::new(6_400_000.0, -0.02, support::linear_limit()).unwrap(),
        Spheroid::new(6_400_000.0, 0.02, support::linear_limit()).unwrap(),
    ] {
        let m = precise(&spheroid);
        let (distance, bearing) = m.inverse(start, end).unwrap();
        let result = m.walk(start, bearing, distance).unwrap();
        assert_close(result.longitude(), end.longitude(), 1e-10);
        assert_close(result.latitude(), end.latitude(), 1e-10);
    }
}

#[test]
fn walk_crosses_the_pole_and_preserves_zero_distance() {
    let sphere = Spheroid::sphere(1.0, support::linear_limit()).unwrap();
    let across = sphere.walk(point(15.0, 80.0), 0.0, PI / 9.0).unwrap();
    assert_close(across.longitude(), -165.0, 1e-12);
    assert_close(across.latitude(), 80.0, 1e-12);

    let pole = point(35.0, 90.0);
    assert_eq!(sphere.walk(pole, 60.0, 0.0), Ok(pole));
}

#[test]
fn walk_rejects_invalid_bearings_and_distances() {
    let earth = Spheroid::wgs84();
    let start = point(0.0, 0.0);
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(earth.walk(start, value, 0.0), Err(Error::InvalidBearing));
        assert_eq!(earth.walk(start, 0.0, value), Err(Error::InvalidDistance));
    }
    assert_eq!(earth.walk(start, 0.0, -1.0), Err(Error::InvalidDistance));
}

#[test]
fn crosses_the_antimeridian_in_both_directions() {
    let earth = Spheroid::wgs84();
    let west = point(179.0, 0.0);
    let east = point(-179.0, 0.0);
    let expected = 6_378_137.0 * 2.0_f64.to_radians();
    assert_close(earth.distance(west, east).unwrap(), expected, 1e-8);
    assert_eq!(earth.bearing(west, east), Ok(90.0));
    assert_eq!(earth.bearing(east, west), Ok(270.0));
}

#[test]
fn sphere_scales_with_radius_and_preserves_polar_bearings() {
    let sphere = Spheroid::sphere(2.5, support::linear_limit()).unwrap();
    let north = point(0.0, 90.0);
    let equator = point(90.0, 0.0);
    assert_close(
        sphere.distance(north, equator).unwrap(),
        2.5 * FRAC_PI_2,
        1e-14,
    );
    assert_eq!(sphere.bearing(north, equator), Ok(90.0));
    assert_eq!(sphere.bearing(point(90.0, 90.0), equator), Ok(180.0));
    let south = point(0.0, -90.0);
    assert_close(sphere.distance(north, south).unwrap(), 2.5 * PI, 1e-14);
    assert_eq!(sphere.inverse(north, south), Err(Error::AmbiguousGeodesic));
}

#[test]
fn pole_bearings_keep_the_reference_meridian_through_the_wrap() {
    let opposite = point(-180., 0.);
    for s in [
        Spheroid::wgs84(),
        Spheroid::sphere(1., support::linear_limit()).unwrap(),
        Spheroid::new(1., -0.02, support::linear_limit()).unwrap(),
        Spheroid::new(1., 0.02, support::linear_limit()).unwrap(),
    ] {
        for offset in [2_f64.powi(-60), 1e-14, 2_f64.powi(-40)] {
            let west = (360. - offset) % 360.;
            for (start, end, expected) in [
                (point(offset, 90.), opposite, offset),
                (point(-offset, 90.), opposite, west),
                (point(0., -90.), point(offset, 0.), offset),
                (point(0., -90.), point(-offset, 0.), west),
            ] {
                assert_eq!(s.bearing(start, end), Ok(expected));
                assert_eq!(s.inverse(start, end).unwrap().1, expected);
            }
        }
        for lat in [-90., 90.] {
            let pole = point(35., lat);
            let same = point(-60., lat);
            let other = point(45., -lat);
            assert_eq!(s.bearing(pole, same), Ok(0.));
            assert_eq!(s.inverse(pole, same), Ok((0., 0.)));
            assert_eq!(s.bearing(pole, other), Err(Error::AmbiguousGeodesic));
            assert_eq!(s.inverse(pole, other), Err(Error::AmbiguousGeodesic));
        }
    }
}

#[test]
fn reference_spheroids_match_epsg_parameters() {
    for (s, radius, inverse_flattening) in [
        (Spheroid::wgs84(), 6_378_137.0, 298.257_223_563),
        (Spheroid::grs80(), 6_378_137.0, 298.257_222_101),
        (Spheroid::bessel1841(), 6_377_397.155, 299.152_812_8),
        (Spheroid::airy1830(), 6_377_563.396, 299.324_964_6),
    ] {
        assert_eq!(s.equatorial_radius(), radius);
        assert_eq!(s.flattening(), 1.0 / inverse_flattening);
    }

    // EPSG:7008 specifies the polar radius in metres.
    let clarke = Spheroid::clarke1866();
    assert_eq!(clarke.equatorial_radius(), 6_378_206.4);
    let polar_radius = clarke.equatorial_radius() * (1.0 - clarke.flattening());
    assert_close(polar_radius, 6_356_583.8, 1e-9);
}

#[test]
fn custom_spheroids_at_both_flattening_limits() {
    // Quarter meridian lengths from GeographicLib 2.1.
    for (flattening, expected) in [(-0.02, 10_119_189.703_593), (0.02, 9_918_819.630_137)] {
        let spheroid = Spheroid::new(6_378_137.0, flattening, support::linear_limit()).unwrap();
        let distance = spheroid
            .distance(point(0.0, 0.0), point(0.0, 90.0))
            .unwrap();
        assert_close(distance, expected, 1e-6);
    }
}

#[test]
fn coincident_positions_give_zero_bearing() {
    for (a, b) in [
        (point(1.0, 2.0), point(1.0, 2.0)),
        (point(180.0, -45.0), point(-180.0, -45.0)),
        (point(20.0, -90.0), point(50.0, -90.0)),
    ] {
        let earth = Spheroid::wgs84();
        assert_eq!(earth.inverse(a, b), Ok((0.0, 0.0)));
        assert_eq!(earth.bearing(a, b), Ok(0.0));
        assert_eq!(earth.distance(a, b), Ok(0.0));
    }
}

#[test]
fn longitude_wraps_without_losing_small_offsets() {
    assert_eq!(point(540.0, 0.0).longitude(), -180.0);
    assert_eq!(point(-541.0, 1.0), point(179.0, 1.0));
    assert_eq!(point(1e-15, 0.0).longitude(), 1e-15);
    let bearing = Spheroid::wgs84().bearing(point(0.0, 0.0), point(-1e-15, 45.0));
    assert!((0.0..360.0).contains(&bearing.unwrap()));
}

#[test]
fn invalid_parameters_are_rejected_at_construction() {
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(Point::new(value, 0.0), Err(Error::InvalidLongitude));
        assert_eq!(Point::new(0.0, value), Err(Error::InvalidLatitude));
        assert_eq!(
            Spheroid::sphere(value, support::linear_limit()).unwrap_err(),
            Error::InvalidRadius
        );
        assert_eq!(
            Spheroid::new(1.0, value, support::linear_limit()).unwrap_err(),
            Error::UnsupportedFlattening
        );
    }
    for value in [-90.01, 90.01] {
        assert_eq!(Point::new(0.0, value), Err(Error::InvalidLatitude));
    }
    for radius in [-1.0, 0.0, f64::MAX] {
        assert_eq!(
            Spheroid::sphere(radius, support::linear_limit()).unwrap_err(),
            Error::InvalidRadius
        );
    }
    for flattening in [-0.021, 0.021] {
        assert_eq!(
            Spheroid::new(1.0, flattening, support::linear_limit()).unwrap_err(),
            Error::UnsupportedFlattening
        );
    }
}

#[path = "support/geodesics.rs"]
mod reference;

fn same_angle(actual: f64, expected: f64, tolerance: f64) {
    let delta = (actual - expected).abs().rem_euclid(360.);
    assert!(
        delta.min(360. - delta) <= tolerance,
        "{actual} vs {expected}"
    );
}

#[test]
fn reference_geodesics_in_both_directions() {
    for (f, [lat1, lon1, az1, lat2, lon2, az2, distance, ..]) in reference::cases() {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&s);
        let a = point(lon1, lat1);
        let b = point(lon2, lat2);
        for (start, end, expected) in [(a, b, az1), (b, a, az2 + 180.)] {
            let (length, heading) = m.inverse(start, end).unwrap();
            assert_close(length, distance, 3e-8);
            // Rounding the reference endpoints matters for the sub-metre case.
            let tolerance = if distance < 1. { 3e-6 } else { 5e-11 };
            same_angle(heading, expected, tolerance);
            let recovered = m.walk(start, heading, length).unwrap();
            same_angle(recovered.longitude(), end.longitude(), 2e-12);
            assert_close(recovered.latitude(), end.latitude(), 3e-13);
            let direct = m.walk(start, expected, distance).unwrap();
            same_angle(direct.longitude(), end.longitude(), 3e-12);
            assert_close(direct.latitude(), end.latitude(), 4e-13);
        }
    }
}

#[test]
fn ties_preserve_the_distance_and_reject_both_heading_queries() {
    for (s, a, b) in [
        (
            Spheroid::sphere(1., support::linear_limit()).unwrap(),
            point(17., 45.),
            point(-163., -45.),
        ),
        (Spheroid::wgs84(), point(0., 0.), point(179.8, 0.)),
        (Spheroid::wgs84(), point(0., 30.), point(-179.9, -30.)),
        (Spheroid::wgs84(), point(10., 90.), point(-75., -90.)),
        (
            Spheroid::new(1., -0.02, support::linear_limit()).unwrap(),
            point(0., 0.),
            point(180., 0.1),
        ),
        (
            Spheroid::new(1., -0.02, support::linear_limit()).unwrap(),
            point(70., 45.),
            point(-110., -45.),
        ),
    ] {
        let d = s.distance(a, b).unwrap();
        assert!(d > 0.);
        assert_close(s.distance(b, a).unwrap(), d, 5e-15 * d);
        for (start, end) in [(a, b), (b, a)] {
            assert_eq!(s.bearing(start, end), Err(Error::AmbiguousGeodesic));
            assert_eq!(s.inverse(start, end), Err(Error::AmbiguousGeodesic));
        }
    }
}

#[test]
fn the_equatorial_cut_and_its_neighbours_are_distinct() {
    let s = Spheroid::new(1., 1. / 64., support::linear_limit()).unwrap();
    let a = point(0., 0.);
    let cut = 180_f64 * 63. / 64.;
    for lon in [f64::from_bits(cut.to_bits() - 1), cut] {
        assert_eq!(s.bearing(a, point(lon, 0.)), Ok(90.));
    }
    let lon = f64::from_bits(cut.to_bits() + 1);
    assert_eq!(s.bearing(a, point(lon, 0.)), Err(Error::AmbiguousGeodesic));
    let above = s.bearing(a, point(lon, 1e-15)).unwrap();
    let below = s.bearing(a, point(lon, -1e-15)).unwrap();
    assert!(above < 90. && below > 90.);
    assert_close(above + below, 180., 1e-12);
}

#[test]
fn precision_retries_preserve_the_sign_of_very_small_flattenings() {
    for (f, a, b) in [
        (
            1e-40,
            point(1.799_999_999_999_999_8e-38, 0.),
            point(180., 0.),
        ),
        (-1e-40, point(0., 0.), point(180., 1.799_999_999_999_9e-38)),
    ] {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        // Even a retry where the enclosure of f contains zero must
        // check the cut locus for the original sign.
        assert_eq!(s.bearing(a, b), Err(Error::AmbiguousGeodesic));
    }
}

#[test]
fn precision_is_checked_independently_for_each_requested_output() {
    let origin = point(0., 0.);
    let earth = Spheroid::wgs84();
    let north = point(0., 1e-19);
    let (d, az) = earth.inverse(origin, north).unwrap();
    assert!(d > 0.);
    assert_eq!(az, 0.);
    let s = Spheroid::new(6_378_137., 0.02, support::linear_limit()).unwrap();
    let near_cut = point(176.4, 1e-34);
    assert_close(
        s.distance(origin, near_cut).unwrap(),
        6_378_137. * 0.98 * PI,
        1e-7,
    );

    // Rounding the quarter circumference costs 0.001077 units here.
    // The bearing is exactly representable.
    for f in [0., -0.02, 0.02] {
        let large = Spheroid::new(2_f64.powi(44), f, support::linear_limit()).unwrap();
        let east = point(90., 0.);
        assert_eq!(large.bearing(origin, east), Ok(90.));
        assert!(matches!(
            large.distance(origin, east),
            Err(Error::InsufficientPrecision { .. })
        ));
        assert!(matches!(
            large.inverse(origin, east),
            Err(Error::InsufficientPrecision { .. })
        ));
        assert_eq!(
            large.inverse(origin, point(180., 0.)),
            Err(Error::AmbiguousGeodesic)
        );
    }
    let sphere = Spheroid::sphere(1., support::linear_limit()).unwrap();
    assert_close(
        sphere.distance(origin, point(180., 1e-200)).unwrap(),
        PI,
        1e-14,
    );
}

#[test]
fn general_point_queries_cross_quadrants_and_octants() {
    // 256-bit elliptic integrals on the exact stored inputs. The inverse
    // references use the rounded endpoints of the direct calculation.
    let f = Spheroid::wgs84().flattening();
    #[rustfmt::skip]
    let cases = [
        (f, point(-114.05024679887293, 31.189699514978415), 67.1676002258306,
         1435140.0532450194, point(-99.45712052705443, 35.38800293790626), 1435140.0532450199),
        (-0.02, point(179.8, 44.99999999999999), 135.,
         14500000., point(-84.99644678695155, -55.694803660955586), 14500000.),
        (0.02, point(45., 89.99999999999999), 315.,
         8500000., point(-90., 13.257080465050619), 8500000.),
        (f, point(-179.95, 7.45), 23.,
         10900000., point(-56.47764404769788, 62.40383268291773), 10900000.),
    ];
    for (f, a, heading, walk, b, distance) in cases {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&s);
        let end = m.walk(a, heading, walk).unwrap();
        assert_close(end.longitude(), b.longitude(), 8e-14);
        assert_close(end.latitude(), b.latitude(), 8e-14);
        let (d, az) = m.inverse(a, b).unwrap();
        for length in [d, m.distance(a, b).unwrap()] {
            assert_close(length, distance, 15. * f64::EPSILON * distance);
        }
        for bearing in [az, m.bearing(a, b).unwrap()] {
            assert_close(bearing, heading, 7e-14);
        }
    }
}

#[test]
fn long_arcs_on_both_sides_of_the_moment_degree_threshold() {
    // At an equatorial start, k² = e'² cos²(azimuth). These headings
    // put |k²| within 2⁻³⁷ relative of 1/128, on opposite sides.
    // 256-bit elliptic integrals give the endpoints. The inverse on
    // the stored endpoints rounds back to the input distance and heading.
    let start = point(177., 0.);
    let distance = 14_500_000.;
    #[rustfmt::skip]
    let cases = [
        (-0.02, 63.34972942347025, point(-49.5440021794743, 20.32466332411062)),
        (-0.02, 63.34972942357486, point(-49.544002179500545, 20.324663324033686)),
        ( 0.02, 64.19658273437115, point(-49.77885200544374, 19.042074589532085)),
        ( 0.02, 64.19658273447193, point(-49.7788520054679, 19.04207458945972)),
    ];
    for (f, azimuth, end) in cases {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&s);
        let p = m.walk(start, azimuth, distance).unwrap();
        assert_close(p.longitude(), end.longitude(), 9e-14);
        assert_close(p.latitude(), end.latitude(), 9e-14);
        let (d, bearing) = m.inverse(start, end).unwrap();
        assert_close(d, distance, 15. * f64::EPSILON * distance);
        assert_close(bearing, azimuth, 9e-14);

        // Check the nearest representable pair under one endpoint budget.
        let strict = s
            .measurements()
            .with_linear_error(LinearUnits::new(9e-10).unwrap());
        assert_eq!(strict.inverse(start, end), Ok((distance, azimuth)));
    }
}

#[test]
fn multi_turn_walk_keeps_the_drift_of_complete_periods() {
    // Independent 256-bit elliptic integrals. Removing five complete
    // turns leaves a negative distance at 189,000 km and a positive
    // distance at 211,000 km.
    for (f, distance, lon, lat) in [
        (-0.02, 189e6, -85.289_768_712_614_39, -44.915_634_573_061_6),
        (0.02, 189e6, -80.257_029_736_851_75, -20.954_481_208_897_99),
        (-0.02, 211e6, 116.495_464_348_233_3, 39.883_431_194_802_38),
        (0.02, 211e6, 112.167_714_616_168_15, 6.193_903_121_237_04),
    ] {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&s);
        let end = m.walk(point(2., 33.), 55., distance).unwrap();
        assert_close(end.longitude(), lon, 1e-13);
        assert_close(end.latitude(), lat, 1e-13);
    }
    let s = Spheroid::new(1., 0.02, support::linear_limit()).unwrap();
    let m = precise(&s);
    let end = m.walk(point(20., 10.), 25., 2_f64.powi(50)).unwrap();
    assert_close(end.longitude(), 44.520_263_730_496_985, 1e-13);
    assert_close(end.latitude(), 11.421_813_485_520_392, 1e-13);
    assert!(matches!(
        m.walk(point(20., 10.), 25., 2_f64.powi(51)),
        Err(Error::InsufficientPrecision { .. })
    ));
}

#[test]
fn an_exact_antipode_is_ambiguous_even_for_subnormal_flattenings() {
    for f in [-1e-200, -f64::from_bits(1), f64::from_bits(1)] {
        let s = Spheroid::new(1., f, support::linear_limit()).unwrap();
        for lat in [0., 10.] {
            let a = point(0., lat);
            let b = point(180., -lat);
            assert_eq!(s.bearing(a, b), Err(Error::AmbiguousGeodesic));
            assert_eq!(s.inverse(a, b), Err(Error::AmbiguousGeodesic));
            assert_eq!(s.point_on_segment(a, a, b), Err(Error::AmbiguousSegment));
            assert_close(s.distance(a, b).unwrap(), PI, 1e-14);
        }
    }
}

#[test]
fn a_bound_on_distance_does_not_establish_a_tie() {
    let s = Spheroid::wgs84();
    let a = point(0., 0.);
    let b = point(179.8, 1e-200);
    let tie = point(179.8, 0.);
    let d = s.distance(a, tie).unwrap();
    assert_close(s.distance(a, b).unwrap(), d, 3e-8);
    assert_close(s.distance(b, a).unwrap(), d, 3e-8);
    assert!(matches!(
        s.inverse(a, b),
        Err(Error::InsufficientPrecision { .. })
    ));
    assert!(matches!(
        s.bearing(a, b),
        Err(Error::InsufficientPrecision { .. })
    ));
    assert_eq!(s.bearing(a, tie), Err(Error::AmbiguousGeodesic));
}

#[test]
fn distances_near_symmetries_resolve_without_precision_retries() {
    // 384-bit elliptic integrals on the stored inputs. For displacements
    // below 1e-100 degrees use the tie as reference (change < 1e-94 m).
    let earth = Spheroid::wgs84();
    let origin = point(0., 0.);
    let tie = 20_000_239.437_724_67;
    let check = |s: &Spheroid, a, b, expected| {
        for (start, end) in [(a, b), (b, a)] {
            #[cfg(feature = "bench-counters")]
            skarn::bench_counters::take();
            let length = s
                .measurements()
                .with_linear_error(LinearUnits::new(16. * f64::EPSILON * expected).unwrap())
                .distance(start, end)
                .unwrap();
            assert_close(length, expected, 16. * f64::EPSILON * expected);
            #[cfg(feature = "bench-counters")]
            assert_eq!(skarn::bench_counters::take(), [1, 0, 0, 0, 0]);
        }
    };
    for lat in [0., f64::from_bits(1), 1e-200, -1e-200] {
        check(&earth, origin, point(179.8, lat), tie);
    }
    check(
        &earth,
        point(0., 45.),
        point(-179.8, -45. + 2_f64.powi(-45)),
        20_000_239.437_724_665,
    );
    check(
        &Spheroid::new(6_378_137., 0.02, support::linear_limit()).unwrap(),
        origin,
        point(176.4, 1e-200),
        19_636_758.175_933_458,
    );
    // The equator itself minimises before the oblate cut and on prolates.
    for (s, lon) in [
        (earth, 175_f64),
        (
            Spheroid::new(6_378_137., -0.02, support::linear_limit()).unwrap(),
            179.8,
        ),
    ] {
        check(
            &s,
            point(0., -1e-200),
            point(lon, -1e-200),
            s.equatorial_radius() * lon.to_radians(),
        );
    }
}

#[test]
fn a_half_turn_must_be_reachable_and_close_enough() {
    let earth = Spheroid::wgs84();
    // Same longitude gap as the tie above. At 72° and 80° a half-turn would
    // require sin α₀ > cos β. At the equator the latitude shift alone
    // costs about 11 cm, well beyond the distance error budget.
    for (a, b, expected) in [
        (point(0., 72.), point(179.8, -72.), 20_000_255.228_481_37),
        (point(0., 80.), point(179.8, -80.), 20_001_071.430_754_974),
        (point(0., 0.), point(179.8, 1e-6), 20_000_239.333_408_4),
    ] {
        assert_close(
            earth.distance(a, b).unwrap(),
            expected,
            16. * f64::EPSILON * expected,
        );
    }
}

#[test]
fn a_symmetric_distance_can_prove_underflow_without_retries() {
    let s = Spheroid::new(1e-200, 0.02, support::linear_limit()).unwrap();
    let a = point(0., 0.);
    let b = point(1e-180, 1e-200);
    // Even the upper bound of the projected distance rounds to zero.
    #[cfg(feature = "bench-counters")]
    skarn::bench_counters::take();
    assert_eq!(s.distance(a, b), Err(Error::LengthOverflow));
    #[cfg(feature = "bench-counters")]
    assert_eq!(skarn::bench_counters::take(), [1, 0, 0, 0, 0]);
}

#[test]
fn a_loose_equatorial_projection_falls_back_to_the_original_pair() {
    let s = Spheroid::wgs84();
    let a = point(0., 0.);
    // The first pair resolves locally. Beyond the arc cap the 6 nm
    // latitude allowance exceeds the 4.2 nm distance budget. The full
    // solve now certifies the original pair in binary64 as well.
    for (lon, expected) in [
        (7.5, 834_896.180_949_551_8),
        (10.5, 1_168_854.653_329_372_4),
    ] {
        let b = point(lon, 2_f64.powi(-44));
        #[cfg(feature = "bench-counters")]
        {
            skarn::bench_counters::take();
            skarn::bench_counters::take_local();
        }
        assert_close(
            s.measurements()
                .with_linear_error(LinearUnits::new(16. * f64::EPSILON * expected).unwrap())
                .distance(a, b)
                .unwrap(),
            expected,
            16. * f64::EPSILON * expected,
        );
        #[cfg(feature = "bench-counters")]
        {
            assert_eq!(skarn::bench_counters::take_local(), u64::from(lon == 7.5));
            assert_eq!(skarn::bench_counters::take(), [1, 0, 0, 0, 0]);
        }
    }
}

#[test]
fn half_turn_latitude_shift_matters_at_the_subnormal_rounding_limit() {
    let s = Spheroid::new(
        f64::from_bits(43_884_000_263_796),
        0.02,
        support::linear_limit(),
    )
    .unwrap();
    let a = point(0., 0.);
    let b = point(180., 2_f64.powi(-44));
    // The 512-bit meridian integral is 136490477788566.51262… in units
    // of 2⁻¹⁰⁷⁴ m. A shortest prefix rounds down on this side of the cut.
    let expected = f64::from_bits(136_490_477_788_566);
    let m = s
        .measurements()
        .with_linear_error(LinearUnits::new(f64::from_bits(1)).unwrap());
    assert_eq!(m.distance(a, b), Ok(expected));
    assert_eq!(m.inverse(a, b), Ok((expected, 0.)));
}

#[test]
fn inverse_across_the_chord_refinement_threshold() {
    // Both sides of |t| = 0.0016 radians. The longitudes cross the date line.
    // References use 256-bit elliptic integrals, with binary64 endpoint inputs.
    let a = point(179.985, 34.);
    #[rustfmt::skip]
    let cases = [
        (-0.02, -179.9222524730658, 8581.015587147844, 82.36286252915545),
        (-0.02, -179.92188073949092, 8614.806260315734, 82.39278854358705),
        (0.02, -179.9247677254812, 8449.430439738058, 82.56767190509598),
        (0.02, -179.9244060730783, 8482.73415240181, 82.59681361330429),
    ];
    for (f, lon, distance, bearing) in cases {
        let s = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&s);
        let b = point(lon, 34.01);
        let (length, azimuth) = m.inverse(a, b).unwrap();
        assert_close(length, distance, 16. * f64::EPSILON * distance);
        assert_close(azimuth, bearing, 1e-13);
        assert_eq!(m.distance(a, b), Ok(length));
        assert_eq!(m.bearing(a, b), Ok(azimuth));
    }
}

#[test]
fn walks_near_one_kilometre_round_to_elliptic_integral_endpoints() {
    // Independent 256-bit elliptic integrals, experiments/bounds/check.py.
    // Reduce bearings in degrees before converting to radians. In
    // particular, f64::MAX % 360. is exactly 128 degrees.
    // The 447 m case is within 0.0001 ulp of a rounding midpoint.
    let wgs = Spheroid::wgs84().flattening();
    #[rustfmt::skip]
    let walks = [
        (wgs, point(-123., 49.), 85., 500., point(-122.99319271494677, 49.000391652199305)),
        (wgs, point(-123., 49.), 85., 447., point(-122.99391429221973, 49.00035015609665)),
        (-0.02, point(16., 75.), 90., 1020.50192, point(16.036081195904828, 74.99999716718551)),
        (0.02, point(-90., -75.), -765., 1020.50192, point(-90.02456837727951, -74.99361969824629)),
        (-0.02, point(11., -75.), -225., 1020.5019200000005, point(11.025524238404184, -75.00658473543967)),
        (0.02, point(130., 75.00000000000001), 12., 1020.50192, point(130.0072310160522, 75.00882395485449)),
        (0., point(-12., 30.), f64::MAX, 300., point(-11.997547865456934, 29.998340802939136)),
        (wgs, point(179.997, 49.), 89.99999999999999, 1000., point(-179.9893335317697, 48.99999919064191)),
    ];
    for (f, start, bearing, distance, end) in walks {
        let spheroid = Spheroid::new(6_378_137., f, support::linear_limit()).unwrap();
        let m = precise(&spheroid);
        assert_eq!(m.walk(start, bearing, distance), Ok(end));
    }
}

#[test]
fn short_walks_keep_the_same_endpoint_at_extreme_scales() {
    let start = point(-123., 49.);
    let end = point(-122.98939990569441, 49.00060969182976);
    for radius in [f64::from_bits(1 << 34), 6_378_137., 2_f64.powi(1020)] {
        let spheroid = Spheroid::new(
            radius,
            Spheroid::wgs84().flattening(),
            support::linear_limit(),
        )
        .unwrap();
        let m = spheroid
            .measurements()
            .with_linear_error(LinearUnits::new(radius * 1e-10).unwrap());
        assert_eq!(m.walk(start, 85., radius / 8192.), Ok(end));
    }
}
