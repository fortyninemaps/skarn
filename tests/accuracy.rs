//! Requested bounds apply to the rounded result for the stored inputs.
mod support;
use skarn::{
    AreaError, AreaUnits, DEFAULT_RELATIVE_AREA_ERROR, Error, LineString, LinearUnits, Point, Ring,
    Spheroid,
};
use std::f64::consts::{FRAC_PI_2, PI};

fn p(x: f64, y: f64) -> Point {
    Point::new(x, y).unwrap()
}

fn octant() -> Ring {
    Ring::new([p(0., 0.), p(90., 0.), p(0., 90.)]).unwrap()
}

fn absolute_area_error(value: f64) -> AreaError {
    AreaError::Absolute(AreaUnits::new(value).unwrap())
}

fn insufficient<T: std::fmt::Debug>(result: Result<T, Error>) {
    assert!(
        matches!(result, Err(Error::InsufficientPrecision { .. })),
        "{result:?}"
    );
}

#[test]
fn goals_are_positive_finite_and_keep_their_units() {
    let s = Spheroid::wgs84();
    let linear = s.default_linear_error();
    for x in [-1., -0., 0., f64::NEG_INFINITY, f64::INFINITY, f64::NAN] {
        assert_eq!(LinearUnits::new(x), Err(Error::InvalidTolerance));
        assert_eq!(AreaUnits::new(x), Err(Error::InvalidTolerance));
        assert_eq!(
            Spheroid::new(1., 0.01, linear, AreaError::Relative(x)).unwrap_err(),
            Error::InvalidTolerance
        );
        assert_eq!(
            Spheroid::sphere(1., linear, AreaError::Relative(x)).unwrap_err(),
            Error::InvalidTolerance
        );
        assert!(matches!(
            s.measurements().with_area_error(AreaError::Relative(x)),
            Err(Error::InvalidTolerance)
        ));
    }
    for x in [f64::from_bits(1), 0.1, f64::MAX] {
        assert_eq!(LinearUnits::new(x).unwrap().get(), x);
        assert_eq!(AreaUnits::new(x).unwrap().get(), x);
        let custom = Spheroid::sphere(1., linear, AreaError::Relative(x)).unwrap();
        assert_eq!(custom.default_area_error(), AreaError::Relative(x));
        assert!(
            s.measurements()
                .with_area_error(AreaError::Relative(x))
                .is_ok()
        );
    }
}

#[test]
fn reference_spheroids_use_independent_linear_and_area_limits() {
    assert_eq!(DEFAULT_RELATIVE_AREA_ERROR, 16. * f64::EPSILON);
    assert_eq!(
        AreaError::default(),
        AreaError::Relative(DEFAULT_RELATIVE_AREA_ERROR)
    );
    let a = p(0., 0.);
    let b = p(2., 3.);
    for (s, expected) in [
        (Spheroid::wgs84(), 0.001),
        (Spheroid::grs80(), 0.001),
        (Spheroid::clarke1866(), 10.),
        (Spheroid::bessel1841(), 10.),
        (Spheroid::airy1830(), 10.),
    ] {
        let limit = LinearUnits::new(expected).unwrap();
        assert_eq!(s.default_linear_error(), limit);
        assert_eq!(s.default_area_error(), AreaError::default());
        let explicit = s.measurements().with_linear_error(limit);
        assert_eq!(s.inverse(a, b).unwrap(), explicit.inverse(a, b).unwrap());
    }
}

#[test]
fn relative_area_limits_apply_to_the_rounded_result_at_every_radius() {
    let ring = octant();
    let reverse = ring.reversed();
    let linear = support::linear_limit();
    // Rounding π/2 and 4π costs about 3.89817e-17 of either exact area.
    // A power-of-two radius changes the absolute error by its square.
    for radius in [1., 1024., 2_f64.powi(22)] {
        let sphere =
            |fraction| Spheroid::sphere(radius, linear, AreaError::Relative(fraction)).unwrap();
        let strict = sphere(3.8e-17);
        let loose = sphere(4e-17);
        let default = Spheroid::sphere(radius, linear, AreaError::default()).unwrap();
        let expected = FRAC_PI_2 * radius * radius;
        assert_eq!(default.default_area_error(), AreaError::default());
        assert_eq!(
            strict.clone().default_area_error(),
            AreaError::Relative(3.8e-17)
        );
        assert_eq!(strict.perimeter(&ring), default.perimeter(&ring));
        insufficient(strict.area(&ring));
        insufficient(strict.signed_area(&reverse));
        insufficient(strict.surface_area());
        assert_eq!(loose.area(&ring), Ok(expected));
        assert_eq!(loose.signed_area(&reverse), Ok(-expected));
        assert_eq!(loose.surface_area(), Ok(8. * expected));

        // Full coverage must respect the override after either cache outcome.
        let full = strict.union(&ring, &reverse).unwrap();
        insufficient(strict.area(&full));
        let tighter = loose
            .measurements()
            .with_area_error(AreaError::Relative(3.8e-17))
            .unwrap();
        insufficient(tighter.area(&ring));
        insufficient(tighter.signed_area(&reverse));
        insufficient(tighter.area(&full));
        assert_eq!(loose.area(&full), Ok(8. * expected));
        let relaxed = strict
            .measurements()
            .with_area_error(AreaError::Relative(4e-17))
            .unwrap();
        assert_eq!(relaxed.area(&ring), Ok(expected));
        assert_eq!(relaxed.signed_area(&reverse), Ok(-expected));
        assert_eq!(relaxed.area(&full), Ok(8. * expected));
        let absolute = strict
            .measurements()
            .with_area_error(absolute_area_error(1.))
            .unwrap();
        assert!((absolute.area(&ring).unwrap() - expected).abs() <= 1.);
        assert!((absolute.signed_area(&reverse).unwrap() + expected).abs() <= 1.);
        assert_eq!(absolute.area(&full), Ok(8. * expected));
        insufficient(strict.surface_area());
        assert_eq!(
            strict.area(&strict.difference(&ring, &ring).unwrap()),
            Ok(0.)
        );
    }
}

#[test]
fn absolute_area_defaults_apply_in_square_units_and_allow_either_override() {
    let ring = octant();
    let reverse = ring.reversed();
    let linear = support::linear_limit();
    // On a unit sphere rounding π/2 costs 6.12e-17 and rounding 4π costs 4.90e-16.
    let limit = absolute_area_error(7e-17);
    let s = Spheroid::new(1., 0., linear, limit).unwrap();
    assert_eq!(s.default_area_error(), limit);
    assert_eq!(s.area(&ring), Ok(FRAC_PI_2));
    assert_eq!(s.signed_area(&reverse), Ok(-FRAC_PI_2));
    let full = s.union(&ring, &reverse).unwrap();
    insufficient(s.surface_area());
    insufficient(s.area(&full));

    // The same number as a fraction permits the entire surface.
    let relative = s
        .measurements()
        .with_area_error(AreaError::Relative(7e-17))
        .unwrap();
    assert_eq!(relative.area(&full), Ok(4. * PI));
    let relaxed = relative
        .with_area_error(absolute_area_error(5e-16))
        .unwrap();
    assert_eq!(relaxed.area(&full), Ok(4. * PI));
    insufficient(s.area(&full));

    // Doubling the radius quadruples the absolute rounding error.
    let large = Spheroid::sphere(2., linear, limit).unwrap();
    insufficient(large.area(&ring));
    insufficient(large.signed_area(&reverse));
    let measured = large
        .measurements()
        .with_area_error(AreaError::default())
        .unwrap();
    assert_eq!(measured.area(&ring), Ok(2. * PI));
    assert_eq!(measured.signed_area(&reverse), Ok(-2. * PI));
    assert_eq!(large.perimeter(&ring), measured.perimeter(&ring));
}

#[test]
fn custom_linear_limits_apply_to_all_linear_results_and_leave_area_unchanged() {
    let strict = LinearUnits::new(1e-20).unwrap();
    let loose = LinearUnits::new(0.01).unwrap();
    let a = p(0., 0.);
    let b = p(10., 10.);
    let path = LineString::new([a, b, a]).unwrap();
    let ring = Ring::new([a, b, p(90., 0.)]).unwrap();
    for s in [
        Spheroid::sphere(1., strict, AreaError::default()).unwrap(),
        Spheroid::new(1., 0.02, strict, AreaError::default()).unwrap(),
    ] {
        let other = Spheroid::new(1., s.flattening(), loose, AreaError::default()).unwrap();
        let m = s.measurements().with_linear_error(loose);
        assert_eq!(s.default_linear_error(), strict);
        assert_eq!(other.default_linear_error(), loose);
        insufficient(s.distance(a, b));
        insufficient(s.bearing(a, b));
        insufficient(s.inverse(a, b));
        insufficient(s.walk(a, 50., 0.2));
        insufficient(s.length(&path));
        insufficient(s.perimeter(&ring));
        assert_eq!(other.distance(a, b).unwrap(), m.distance(a, b).unwrap());
        assert_eq!(other.bearing(a, b).unwrap(), m.bearing(a, b).unwrap());
        assert_eq!(other.inverse(a, b).unwrap(), m.inverse(a, b).unwrap());
        assert_eq!(
            other.walk(a, 50., 0.2).unwrap(),
            m.walk(a, 50., 0.2).unwrap()
        );
        assert_eq!(other.length(&path).unwrap(), m.length(&path).unwrap());
        assert_eq!(other.perimeter(&ring).unwrap(), m.perimeter(&ring).unwrap());
        assert_eq!(s.area(&ring).unwrap(), other.area(&ring).unwrap());
        insufficient(other.measurements().with_linear_error(strict).inverse(a, b));
        insufficient(s.clone().inverse(a, b));
    }
}

#[test]
fn the_linear_goal_includes_rounding_and_applies_once_to_the_sum() {
    let s = support::sphere(1.);
    let measure = |e| {
        s.measurements()
            .with_linear_error(LinearUnits::new(e).unwrap())
    };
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
    let s = support::sphere(1.);
    // From the south pole the bearing is exactly -gap modulo 360°.
    // At ten degrees, rounding the arc costs 9.89e-18 and rounding
    // the heading costs 2.15e-17 transversely. The endpoint misses
    // by 2.37e-17, even though each component fits in 2.2e-17.
    let gap = 2_f64.powi(-47);
    let (a, b) = (p(0., -90.), p(-gap, -80.));
    let measure = |e| {
        s.measurements()
            .with_linear_error(LinearUnits::new(e).unwrap())
    };
    let m = measure(2.2e-17);
    assert_eq!(m.distance(a, b), Ok(PI / 18.));
    assert_eq!(m.bearing(a, b), Ok(0.));
    insufficient(m.inverse(a, b));
    assert_eq!(measure(2.4e-17).inverse(a, b), Ok((PI / 18., 0.)));
    insufficient(measure(2.1e-17).bearing(a, b));
    insufficient(m.bearing(a, p(-gap, -70.)));
    assert_eq!(s.inverse(a, b), s.measurements().inverse(a, b));
}

#[test]
fn rounded_lengths_remain_shortest_on_each_side_of_the_cut() {
    // In units of the least subnormal, 4π rounds to 13 and the
    // oblate equatorial cusp at 6π(1−f) rounds to 19. Both rounded
    // paths would extend past the last minimising endpoint.
    let unit = f64::from_bits(1);
    let a = p(0., 0.);
    for (radius, f, longitude, expected) in [
        (4., 0., 179.99999999999997, 12.),
        (4., -0.02, 179.99999999999997, 12.),
        (6., 1. / 64., 177.1875, 18.),
    ] {
        let s = support::spheroid(radius * unit, f);
        let m = s
            .measurements()
            .with_linear_error(LinearUnits::new(unit).unwrap());
        let b = p(longitude, 0.);
        assert_eq!(m.distance(a, b), Ok(expected * unit));
        assert_eq!(m.inverse(a, b), Ok((expected * unit, 90.)));
        assert_eq!(m.bearing(a, b), Ok(90.));
    }
}

#[test]
fn walk_checks_the_stored_endpoint_at_the_antimeridian_and_pole() {
    let s = support::sphere(1.);
    let measure = |e| {
        s.measurements()
            .with_linear_error(LinearUnits::new(e).unwrap())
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
    let s = support::sphere(1.);
    let measure = |e| {
        s.measurements()
            .with_area_error(absolute_area_error(e))
            .unwrap()
    };
    let ring = octant();
    let reverse = ring.reversed();
    // Configuring either limit preserves the other.
    let tiny = LinearUnits::new(f64::from_bits(1)).unwrap();
    let mixed = measure(7e-17).with_linear_error(tiny);
    assert_eq!(mixed.area(&ring), Ok(FRAC_PI_2));
    insufficient(mixed.distance(p(0., 0.), p(90., 0.)));
    let relative = mixed.with_area_error(AreaError::Relative(3.8e-17)).unwrap();
    insufficient(relative.distance(p(0., 0.), p(90., 0.)));
    insufficient(relative.area(&ring));
    assert_eq!(mixed.area(&ring), Ok(FRAC_PI_2));
    let absolute = relative
        .with_area_error(absolute_area_error(7e-17))
        .unwrap();
    assert_eq!(absolute.area(&ring), Ok(FRAC_PI_2));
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
        measure(f64::from_bits(1)).with_linear_error(LinearUnits::new(f64::from_bits(1)).unwrap());
    assert_eq!(zeros.area(&empty), Ok(0.));
    assert_eq!(zeros.perimeter(&full), Ok(0.));
}

#[test]
fn the_default_linear_limit_includes_rounding_in_radius_units() {
    let a = p(0., 0.);
    let b = p(90., 0.);
    // Rounding π/2 to binary64 misses by about 6.123e-17 radians.
    // At these radii that gives errors of 0.000539 and 0.001077.
    let radius = 2_f64.powi(43);
    let d = FRAC_PI_2 * radius;
    let small = support::sphere(radius);
    assert_eq!(small.inverse(a, b), Ok((d, 90.)));
    assert_eq!(small.walk(a, 90., d), Ok(b));

    let large = support::sphere(2. * radius);
    insufficient(large.inverse(a, b));
    insufficient(large.walk(a, 90., 2. * d));
    let relaxed = large
        .measurements()
        .with_linear_error(LinearUnits::new(0.002).unwrap());
    assert_eq!(relaxed.inverse(a, b), Ok((2. * d, 90.)));
    assert_eq!(relaxed.walk(a, 90., 2. * d), Ok(b));
}

#[test]
fn subnormal_results_can_meet_absolute_goals_but_must_remain_representable() {
    let unit = f64::from_bits(1);
    let s = support::sphere(unit);
    let a = p(0., 0.);
    let b = p(90., 0.);
    let m = s
        .measurements()
        .with_linear_error(LinearUnits::new(unit).unwrap());
    assert_eq!(s.distance(a, b), Ok(2. * unit));
    assert_eq!(m.distance(a, b), Ok(2. * unit));
    assert_eq!(
        m.length(&LineString::new([a, b, a]).unwrap()),
        Ok(3. * unit)
    );
    assert_eq!(m.distance(a, p(1., 0.)), Err(Error::LengthOverflow));

    let s = support::sphere(2_f64.powi(-530));
    let m = s
        .measurements()
        .with_area_error(absolute_area_error(unit))
        .unwrap();
    insufficient(s.area(&octant()));
    // π/2 · 2⁻¹⁰⁶⁰ in units of the smallest subnormal.
    assert_eq!(m.area(&octant()), Ok((FRAC_PI_2 * 16384.).round() * unit));
    insufficient(s.area(&octant()));
    // Rounding the subnormal area costs about 2.84 parts per million.
    let relaxed = Spheroid::new(
        s.equatorial_radius(),
        0.,
        s.default_linear_error(),
        AreaError::Relative(3e-6),
    )
    .unwrap();
    assert_eq!(relaxed.area(&octant()), Ok(25736. * unit));
    for radius in [unit, 2.8e307] {
        let s = support::sphere(radius);
        let m = s
            .measurements()
            .with_area_error(absolute_area_error(f64::MAX))
            .unwrap();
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
        .with_linear_error(LinearUnits::new(tiny).unwrap());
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
            .with_linear_error(LinearUnits::new(cap).unwrap());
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
        let s = support::sphere(radius);
        let limit = LinearUnits::new(radius * 1e-8).unwrap();
        let m = s.measurements().with_linear_error(limit);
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
    let s = support::sphere(1.);
    let m = s
        .measurements()
        .with_linear_error(LinearUnits::new(1e-8).unwrap());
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
        .with_linear_error(LinearUnits::new(f64::MAX).unwrap())
        .with_area_error(absolute_area_error(f64::MAX))
        .unwrap();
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
        .with_linear_error(LinearUnits::new(1e-12).unwrap());
    insufficient(linear.distance(a, b));
    insufficient(linear.inverse(a, b));
    insufficient(linear.bearing(a, b));
    insufficient(linear.walk(a, 85., 4e6));
}

#[cfg(feature = "bench-counters")]
#[test]
fn a_walk_counts_as_retried_once_across_all_precisions() {
    use skarn::bench_counters::take;
    let start = p(0., 0.);
    for f in [0., Spheroid::wgs84().flattening()] {
        let s = Spheroid::new(
            1.,
            f,
            LinearUnits::new(1e-16).unwrap(),
            AreaError::default(),
        )
        .unwrap();
        // The stored quarter turn misses the exact equatorial endpoint
        // by about 6.12e-17 radius units on both bodies.
        take();
        assert_eq!(s.walk(start, 90., FRAC_PI_2), Ok(p(90., 0.)));
        assert_eq!(take(), [1, 1, 0, 0, 1]);

        let tight = s
            .measurements()
            .with_linear_error(LinearUnits::new(1e-20).unwrap());
        insufficient(tight.walk(start, 90., FRAC_PI_2));
        assert_eq!(take(), [1, 1, 1, 1, 1]);
    }
}

#[cfg(feature = "bench-counters")]
#[test]
fn relaxed_goals_can_avoid_retries_on_long_wgs84_arcs() {
    use skarn::bench_counters::take;
    let s = Spheroid::wgs84();
    let a = p(-123., 49.);
    let precise = s
        .measurements()
        .with_linear_error(LinearUnits::new(1e-8).unwrap());
    for (b, length, retries) in [(p(-73., 40.), 4e6, 0), (p(-43., 40.), 6e6, 2)] {
        take();
        let (distance, bearing) = precise.inverse(a, b).unwrap();
        let end = precise.walk(a, 85., length).unwrap();
        assert_eq!(take()[4], retries);
        let (d, az) = s.inverse(a, b).unwrap();
        let walked = s.walk(a, 85., length).unwrap();
        assert_eq!(take(), [2, 0, 0, 0, 0]);
        assert!((distance - d).hypot(distance * (bearing - az).to_radians()) <= 0.001);
        assert!(precise.distance(end, walked).unwrap() <= 0.001);
    }
}
