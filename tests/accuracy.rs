//! Requested bounds apply to the rounded result for the stored inputs.
use skarn::{Degrees, Error, LineString, Metres, Point, Ring, Spheroid, SquareMetres};
use std::f64::consts::{FRAC_PI_2, PI};

fn p(x: f64, y: f64) -> Point {
    Point::new(x, y).unwrap()
}

fn octant() -> Ring {
    Ring::new([p(0., 0.), p(90., 0.), p(0., 90.)]).unwrap()
}

fn insufficient<T: std::fmt::Debug>(result: Result<T, Error>) {
    assert!(
        matches!(result, Err(Error::InsufficientPrecision { .. })),
        "{result:?}"
    );
}

#[test]
fn goals_are_positive_finite_and_keep_their_units() {
    for x in [-1., -0., 0., f64::NEG_INFINITY, f64::INFINITY, f64::NAN] {
        assert_eq!(Metres::new(x), Err(Error::InvalidTolerance));
        assert_eq!(Degrees::new(x), Err(Error::InvalidTolerance));
        assert_eq!(SquareMetres::new(x), Err(Error::InvalidTolerance));
    }
    for x in [f64::from_bits(1), 0.1, f64::MAX] {
        assert_eq!(Metres::new(x).unwrap().get(), x);
        assert_eq!(Degrees::new(x).unwrap().get(), x);
        assert_eq!(SquareMetres::new(x).unwrap().get(), x);
    }
}

#[test]
fn the_linear_goal_includes_rounding_and_applies_once_to_the_sum() {
    let s = Spheroid::sphere(1.).unwrap();
    let measure = |e| s.measurements().with_linear_error(Metres::new(e).unwrap());
    let (a, b) = (p(0., 0.), p(90., 0.));
    let edge = LineString::new([a, b]).unwrap();
    let path = LineString::new([a, b, a]).unwrap();
    // The nearest binary64 to π/2 misses by 6.12323… × 10⁻¹⁷.
    // The errors at π and 3π/2 are twice and three times as large.
    insufficient(measure(6e-17).distance(a, b));
    assert!(matches!(
        measure(6e-17).length(&edge),
        Err(Error::InsufficientPrecision {
            decision: "accuracy of the scaled result",
            ..
        })
    ));
    assert_eq!(measure(7e-17).distance(a, b), Ok(FRAC_PI_2));
    assert_eq!(measure(7e-17).length(&edge), Ok(FRAC_PI_2));
    // Mix short edges eligible for packed evaluation with a long one.
    let split = LineString::new([0., 0.1, 0.2, 89.5, 89.6, 89.9, 90.].map(|x| p(x, 0.))).unwrap();
    insufficient(measure(6e-17).length(&split));
    assert_eq!(measure(7e-17).length(&split), Ok(FRAC_PI_2));
    insufficient(measure(7e-17).length(&path));
    assert_eq!(measure(1.3e-16).length(&path), Ok(PI));
    insufficient(measure(1.8e-16).perimeter(&octant()));
    assert_eq!(measure(2e-16).perimeter(&octant()), Ok(3. * FRAC_PI_2));
}

#[test]
fn inverse_checks_both_outputs_including_the_wrap_to_zero() {
    let s = Spheroid::sphere(1.).unwrap();
    // From the south pole the bearing is exactly -gap modulo 360°.
    let gap = 2_f64.powi(-47);
    let (a, b) = (p(0., -90.), p(-gap, 0.));
    let m = s
        .measurements()
        .with_linear_error(Metres::new(7e-17).unwrap())
        .with_bearing_error(Degrees::new(gap).unwrap());
    assert_eq!(m.bearing(a, b), Ok(0.));
    assert_eq!(m.inverse(a, b), Ok((FRAC_PI_2, 0.)));
    let smaller = f64::from_bits(gap.to_bits() - 1);
    let angular = m.with_bearing_error(Degrees::new(smaller).unwrap());
    insufficient(angular.bearing(a, b));
    insufficient(angular.inverse(a, b));
    assert_eq!(angular.distance(a, b), Ok(FRAC_PI_2));
    let linear = m.with_linear_error(Metres::new(6e-17).unwrap());
    insufficient(linear.inverse(a, b));
    assert_eq!(linear.bearing(a, b), Ok(0.));
    assert_eq!(s.inverse(a, b), s.measurements().inverse(a, b));
}

#[test]
fn walk_checks_the_stored_endpoint_at_the_antimeridian_and_pole() {
    let s = Spheroid::sphere(1.).unwrap();
    let measure = |e| {
        s.measurements()
            .with_position_error(Metres::new(e).unwrap())
    };
    // The supplied length falls 6.12323… × 10⁻¹⁷ m short of a quarter turn.
    // The closest representable latitude or longitude rounds to the turn.
    for (bearing, expected) in [(90., p(-180., 0.)), (0., p(90., 90.))] {
        let start = p(90., 0.);
        insufficient(measure(6e-17).walk(start, bearing, FRAC_PI_2));
        assert_eq!(measure(7e-17).walk(start, bearing, FRAC_PI_2), Ok(expected));
    }
}

#[test]
fn area_checks_signed_results_and_full_coverage_even_with_a_warm_cache() {
    let s = Spheroid::sphere(1.).unwrap();
    let measure = |e| {
        s.measurements()
            .with_area_error(SquareMetres::new(e).unwrap())
    };
    let ring = octant();
    let reverse = ring.reversed();
    insufficient(measure(6e-17).area(&ring));
    insufficient(measure(6e-17).signed_area(&reverse));
    assert_eq!(measure(7e-17).area(&ring), Ok(FRAC_PI_2));
    assert_eq!(measure(7e-17).signed_area(&reverse), Ok(-FRAC_PI_2));
    // A loose bound still cannot decide which side of a near-hemisphere
    // is smaller. The perturbation is below the finest working grid.
    let almost_half = Ring::new([p(0., -1e-120), p(90., 30.), p(180., 0.), p(-90., -30.)]).unwrap();
    insufficient(measure(100.).signed_area(&almost_half));

    let full = s.union(&ring, &reverse).unwrap();
    assert!(full.is_full());
    assert_eq!(s.surface_area(), Ok(4. * PI));
    insufficient(measure(4e-16).area(&full));
    assert_eq!(measure(5e-16).area(&full), Ok(4. * PI));
    assert_eq!(s.area(&full), Ok(4. * PI));
    let empty = s.difference(&ring, &ring).unwrap();
    let zeros =
        measure(f64::from_bits(1)).with_linear_error(Metres::new(f64::from_bits(1)).unwrap());
    assert_eq!(zeros.area(&empty), Ok(0.));
    assert_eq!(zeros.perimeter(&full), Ok(0.));
}

#[test]
fn subnormal_results_can_meet_absolute_goals_but_must_remain_representable() {
    let unit = f64::from_bits(1);
    let s = Spheroid::sphere(unit).unwrap();
    let a = p(0., 0.);
    let b = p(90., 0.);
    let m = s
        .measurements()
        .with_linear_error(Metres::new(unit).unwrap());
    insufficient(s.distance(a, b));
    assert_eq!(m.distance(a, b), Ok(2. * unit));
    assert_eq!(
        m.length(&LineString::new([a, b, a]).unwrap()),
        Ok(3. * unit)
    );
    assert_eq!(m.distance(a, p(1., 0.)), Err(Error::LengthOverflow));

    let s = Spheroid::sphere(2_f64.powi(-530)).unwrap();
    let m = s
        .measurements()
        .with_area_error(SquareMetres::new(unit).unwrap());
    insufficient(s.area(&octant()));
    // π/2 · 2⁻¹⁰⁶⁰ in units of the smallest subnormal.
    assert_eq!(m.area(&octant()), Ok((FRAC_PI_2 * 16384.).round() * unit));
    insufficient(s.area(&octant()));
    for radius in [unit, 2.8e307] {
        let s = Spheroid::sphere(radius).unwrap();
        let m = s
            .measurements()
            .with_area_error(SquareMetres::new(f64::MAX).unwrap());
        assert_eq!(m.area(&octant()), Err(Error::AreaOverflow));
    }
}

#[test]
fn short_arcs_cannot_bypass_tight_goals() {
    let s = Spheroid::wgs84();
    let (a, b) = (p(-123., 49.), p(-122.999, 49.001));
    let tiny = f64::from_bits(1);
    let m = s
        .measurements()
        .with_linear_error(Metres::new(tiny).unwrap())
        .with_bearing_error(Degrees::new(tiny).unwrap())
        .with_position_error(Metres::new(tiny).unwrap());
    insufficient(m.distance(a, b));
    insufficient(m.bearing(a, b));
    insufficient(m.inverse(a, b));
    insufficient(m.walk(a, 85., 1.));
    let regional = p(-120., 57.);
    insufficient(m.distance(a, regional));
    insufficient(m.bearing(a, regional));
    insufficient(m.inverse(a, regional));
    insufficient(m.walk(a, 85., 1_000_000.));
    assert_eq!(m.walk(a, 85., 0.), Ok(a));
    assert_eq!(m.inverse(a, a), Ok((0., 0.)));
    assert_eq!(s.measurements().walk(a, 85., 1.), s.walk(a, 85., 1.));
}

#[test]
fn regional_position_limit_across_the_antimeridian() {
    let earth = Spheroid::wgs84();
    // Nearest coordinates from 256-bit elliptic integrals.
    let end = p(-168.4118438707217, 50.4241530168507);
    for cap in [0.001, 0.1] {
        let m = earth
            .measurements()
            .with_position_error(Metres::new(cap).unwrap());
        let q = m.walk(p(179., 47.), 63., 1_000_000.).unwrap();
        let dx = (q.longitude() - end.longitude()).abs();
        let dy = (q.latitude() - end.latitude()).abs();
        // Include the rounding uncertainty of the reference coordinates.
        assert!(1.05 * earth.equatorial_radius() * (dx + dy + 3e-14).to_radians() < cap);
    }
}

#[test]
fn short_point_limits_scale_to_subnormal_lengths_and_large_radii() {
    for radius in [f64::MIN_POSITIVE, 1., 2.8e307] {
        let s = Spheroid::sphere(radius).unwrap();
        let limit = Metres::new(radius * 1e-8).unwrap();
        let m = s
            .measurements()
            .with_linear_error(limit)
            .with_position_error(limit);
        let start = p(179., 0.);
        let end = p(-179., 0.);
        let angle = 2_f64.to_radians();
        let distance = angle * radius;
        let d = m.distance(start, end).unwrap();
        assert!(d > 0. && (d - distance).abs() < limit.get());
        let actual = m.walk(start, 90., distance).unwrap();
        let dx = (actual.longitude() - end.longitude()).abs();
        let dy = actual.latitude().abs();
        assert!((dx + dy).to_radians() < 1e-8);
    }
}

#[test]
fn short_walk_limits_cover_crossing_and_approaching_a_pole() {
    let s = Spheroid::sphere(1.).unwrap();
    let m = s
        .measurements()
        .with_position_error(Metres::new(1e-8).unwrap());
    let start = p(179., 85.);
    let pole = m.walk(start, 0., 5_f64.to_radians()).unwrap();
    assert!((90. - pole.latitude()).to_radians() < 1e-8);
    let across = m.walk(start, 0., 6_f64.to_radians()).unwrap();
    let dx = (across.longitude() + 1.).abs();
    let dy = (across.latitude() - 89.).abs();
    assert!((dx + dy).to_radians() < 1e-8);
}

#[test]
fn relaxed_goals_preserve_ambiguity_and_validation_errors() {
    let s = Spheroid::wgs84();
    let (a, b) = (p(0., 0.), p(179.8, 0.));
    let m = s
        .measurements()
        .with_linear_error(Metres::new(f64::MAX).unwrap())
        .with_bearing_error(Degrees::new(f64::MAX).unwrap())
        .with_position_error(Metres::new(f64::MAX).unwrap())
        .with_area_error(SquareMetres::new(f64::MAX).unwrap());
    assert!(m.distance(a, b).is_ok());
    assert_eq!(m.bearing(a, b), Err(Error::AmbiguousGeodesic));
    assert_eq!(m.inverse(a, b), Err(Error::AmbiguousGeodesic));
    assert_eq!(
        m.length(&LineString::new([a, b]).unwrap()),
        Err(Error::AmbiguousSegment)
    );
    let crossing = Ring::new([a, p(1., 1.), p(0., 1.), p(1., 0.)]).unwrap();
    assert_eq!(m.area(&crossing), Err(Error::SelfIntersection));
    assert_eq!(m.signed_area(&crossing), Err(Error::SelfIntersection));
    assert_eq!(m.perimeter(&crossing), Err(Error::SelfIntersection));
    assert_eq!(m.walk(a, f64::NAN, 0.), Err(Error::InvalidBearing));
    assert_eq!(m.walk(a, 0., -1.), Err(Error::InvalidDistance));
}

#[test]
fn continental_trials_still_check_the_rounded_results() {
    let s = Spheroid::wgs84();
    let (a, b) = (p(-123., 49.), p(-73., 40.));
    let linear = s
        .measurements()
        .with_linear_error(Metres::new(1e-12).unwrap());
    let angular = s
        .measurements()
        .with_bearing_error(Degrees::new(1e-16).unwrap());
    let position = s
        .measurements()
        .with_position_error(Metres::new(1e-12).unwrap());
    insufficient(linear.distance(a, b));
    insufficient(linear.inverse(a, b));
    insufficient(angular.bearing(a, b));
    insufficient(angular.inverse(a, b));
    insufficient(position.walk(a, 85., 4e6));
}

#[cfg(feature = "bench-counters")]
#[test]
fn relaxed_goals_can_avoid_retries_on_long_wgs84_arcs() {
    use skarn::bench_counters::take;
    let s = Spheroid::wgs84();
    let a = p(-123., 49.);
    let m = s
        .measurements()
        .with_linear_error(Metres::new(1.).unwrap())
        .with_bearing_error(Degrees::new(0.001).unwrap())
        .with_position_error(Metres::new(1.).unwrap());
    // The continental pair now meets the defaults on the first pass.
    // The longer pair still exercises both general precision retries.
    for (b, length, retries) in [(p(-73., 40.), 4e6, 0), (p(-43., 40.), 6e6, 2)] {
        take();
        let (distance, bearing) = s.inverse(a, b).unwrap();
        let end = s.walk(a, 85., length).unwrap();
        assert_eq!(take()[4], retries);
        let (d, az) = m.inverse(a, b).unwrap();
        let walked = m.walk(a, 85., length).unwrap();
        assert_eq!(take(), [2, 0, 0, 0, 0]);
        assert!((distance - d).abs() <= 1.);
        assert!((bearing - az).abs() <= 0.001);
        assert!(s.distance(end, walked).unwrap() <= 1.);
    }
}
