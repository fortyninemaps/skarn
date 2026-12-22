mod support;
use skarn::{Error, LineString, LinearUnits, Point, Spheroid};
use std::f64::consts::PI;

fn p(lon: f64, lat: f64) -> Point {
    Point::new(lon, lat).unwrap()
}

#[test]
fn vertices_are_ordered_and_may_form_a_closed_self_crossing_path() {
    let vertices = [
        p(0.0, 0.0),
        p(2.0, 2.0),
        p(0.0, 2.0),
        p(2.0, 0.0),
        p(0.0, 0.0),
    ];
    let line = LineString::new(vertices).unwrap();
    assert_eq!(line.len(), vertices.len());
    assert_eq!(line[2], vertices[2]);
    assert_eq!(line, LineString::new(vertices.to_vec()).unwrap());
    assert!((&line).into_iter().eq(&vertices));
    let mut reversed = vertices;
    reversed.reverse();
    assert_ne!(line, LineString::new(reversed).unwrap());
    assert!(line.into_iter().eq(vertices));
}

#[test]
fn invalid_lines_are_rejected_before_choosing_a_spheroid() {
    let a = p(0.0, 0.0);
    assert_eq!(LineString::new([]), Err(Error::TooFewPoints));
    assert_eq!(LineString::new([a]), Err(Error::TooFewPoints));
    for (b, c) in [
        (p(10.0, 20.0), p(10.0, 20.0)),
        (p(-180.0, 0.0), p(180.0, 0.0)),
        (p(12.0, 90.0), p(35.0, 90.0)),
        (p(0.0, -90.0), p(140.0, -90.0)),
    ] {
        assert_eq!(LineString::new([a, b, c]), Err(Error::CoincidentEndpoints));
    }
}

#[test]
fn length_counts_only_explicit_edges_and_scales_with_radius() {
    let a = p(179.0, 0.0);
    let b = p(-179.0, 0.0);
    let c = p(-179.0, 90.0);
    let open = LineString::new([a, b, c]).unwrap();
    let closed = LineString::new([a, b, c, a]).unwrap();
    for radius in [1.0, 6_371_000.0] {
        let sphere = Spheroid::sphere(radius, support::linear_limit()).unwrap();
        let m = sphere
            .measurements()
            .with_linear_error(LinearUnits::new(radius * 5e-15).unwrap());
        let length = m.length(&open).unwrap();
        assert!((length / radius - 92_f64.to_radians()).abs() < 1e-14);
        assert!((m.length(&closed).unwrap() / radius - 182_f64.to_radians()).abs() < 1e-14);
    }
    // 16ε limits for two equatorial degrees plus a quarter meridian,
    // a [π/90 + E(f(2 − f))], evaluated at 384 bits.
    let length = Spheroid::wgs84().length(&open).unwrap();
    assert!((10_224_604.710_899_234..=10_224_604.710_899_305).contains(&length));
}

#[test]
fn tiny_edges_are_distinct_in_both_directions() {
    let earth = Spheroid::wgs84();
    let origin = p(0., 0.);
    for point in [p(0., 1e-19), p(1e-19, 0.)] {
        for [a, b] in [[origin, point], [point, origin]] {
            let line = LineString::new([a, b]).unwrap();
            assert!(earth.length(&line).unwrap() > 0.0);
            assert_eq!(earth.point_on_segment(a, a, b), Ok(true));
        }
    }
}

#[test]
fn a_finite_edge_can_belong_to_a_path_too_long_to_represent() {
    let sphere = Spheroid::sphere(2e307, support::linear_limit()).unwrap();
    let a = p(0.0, 0.0);
    let b = p(100.0, 0.0);
    let line = LineString::new([a, b, a, b, a, b, a]).unwrap();
    let m = sphere
        .measurements()
        .with_linear_error(LinearUnits::new(1e292).unwrap());
    assert!(m.distance(a, b).unwrap().is_finite());
    assert_eq!(m.length(&line), Err(Error::LengthOverflow));
}

#[test]
fn rounded_longitude_differences_do_not_create_prolate_ties() {
    let s = Spheroid::new(1.0, -0.02, support::linear_limit()).unwrap();
    let a = p(0.1, 45.0);
    let b = p(-179.9, 45.0);
    for points in [[a, b], [b, a]] {
        assert_eq!(
            s.length(&LineString::new(points).unwrap()),
            s.distance(a, b)
        );
    }
}

#[test]
fn ambiguity_depends_on_the_spheroid() {
    let earth = Spheroid::wgs84();
    let sphere = Spheroid::sphere(1.0, support::linear_limit()).unwrap();
    let prolate = Spheroid::new(1.0, -0.02, support::linear_limit()).unwrap();
    let a = p(0.0, 0.0);
    let b = p(179.8, 0.0);
    let c = p(180.0, 0.1);
    let line = LineString::new([a, b]).unwrap();
    assert!((sphere.length(&line).unwrap() - 179.8 * PI / 180.0).abs() < 1e-14);
    assert_eq!(earth.length(&line), Err(Error::AmbiguousSegment));
    assert!(earth.length(&LineString::new([a, c]).unwrap()).is_ok());
    for (s, x, y) in [
        (earth, a, b),
        (prolate, a, c),
        (sphere.clone(), p(30.0, 20.0), p(-150.0, -20.0)),
        (sphere, p(70.0, 90.0), p(15.0, -90.0)),
    ] {
        assert_eq!(s.point_on_segment(x, x, y), Err(Error::AmbiguousSegment));
        assert_eq!(
            s.segments_intersect(x, p(10.0, 30.0), x, y),
            Err(Error::AmbiguousSegment)
        );
    }
    assert_eq!(
        Spheroid::wgs84().point_on_segment(b, a, a),
        Err(Error::CoincidentEndpoints)
    );
}

#[test]
fn membership_near_endpoints_is_independent_of_segment_direction() {
    let earth = Spheroid::wgs84();
    let a = p(0., 0.);
    let b = p(1., 0.);
    // On WGS84 the tolerance is about 91 nm. Exercise points just beyond
    // each end and points just off the segment near an endpoint.
    for (point, expected) in [
        (p(-7e-13, 0.), true),
        (p(1. + 7e-13, 0.), true),
        (p(8e-13, 8e-13), true),
        (p(1. - 8e-13, 8e-13), true),
        (p(-1e-12, 0.), false),
        (p(1. + 1e-12, 0.), false),
        (p(8e-13, 1e-12), false),
        (p(1. - 8e-13, 1e-12), false),
    ] {
        assert_eq!(earth.point_on_segment(point, a, b), Ok(expected));
        assert_eq!(earth.point_on_segment(point, b, a), Ok(expected));
    }
}

#[test]
fn point_membership_distinguishes_the_segment_from_its_extension() {
    let earth = Spheroid::wgs84();
    let a = p(100.0, 0.0);
    let b = p(-100.0, 0.0);
    for (start, end) in [(a, b), (b, a)] {
        for point in [a, b, p(-180.0, 0.0)] {
            assert!(earth.point_on_segment(point, start, end).unwrap());
        }
        // A distance-sum check alone can round away this 1 mm offset.
        for point in [p(0.0, 0.0), p(99.0, 0.0), p(-180.0, 1e-8)] {
            assert!(!earth.point_on_segment(point, start, end).unwrap());
        }
    }
}

fn assert_intersection(s: &Spheroid, a: Point, b: Point, c: Point, d: Point, expected: bool) {
    for (a, b) in [(a, b), (b, a)] {
        for (c, d) in [(c, d), (d, c)] {
            assert_eq!(s.segments_intersect(a, b, c, d), Ok(expected));
            assert_eq!(s.segments_intersect(c, d, a, b), Ok(expected));
        }
    }
}

#[test]
fn intersections_include_touches_and_overlaps_but_exclude_near_misses() {
    let s = Spheroid::wgs84();
    let a = p(-2.0, 0.0);
    let b = p(2.0, 0.0);
    for (c, d, expected) in [
        (p(0.0, -1.0), p(0.0, 1.0), true),
        (p(0.0, 0.0), p(0.0, 1.0), true),
        (b, p(3.0, 1.0), true),
        (a, b, true),
        (p(1.0, 0.0), p(3.0, 0.0), true),
        (p(-1.0, 0.0), p(1.0, 0.0), true),
        (p(2.00000001, 0.0), p(3.0, 0.0), false),
        (p(0.0, 1e-8), p(0.0, 1.0), false),
        (p(-2.0, 1e-8), p(2.0, 1e-8), false),
    ] {
        assert_intersection(&s, a, b, c, d, expected);
    }
}

#[test]
fn diagonal_endpoint_gaps_use_the_distance_between_endpoints() {
    let earth = Spheroid::wgs84();
    let (a, b) = (p(0., 0.), p(1., 0.));
    // Both offsets individually fit inside the tolerance. Only the first
    // diagonal separation is within it.
    for (offset, expected) in [(5e-13, true), (7e-13, false)] {
        let c = p(1. + offset, offset);
        let d = p(1. + offset, 1.);
        assert_eq!(earth.point_on_segment(c, a, b), Ok(expected));
        assert_eq!(earth.point_on_segment(b, c, d), Ok(expected));
        assert_intersection(&earth, a, b, c, d, expected);
    }
}

#[test]
fn long_segments_must_cross_at_the_same_position() {
    let s = Spheroid::wgs84();
    let a = p(100.0, 0.0);
    let b = p(-100.0, 0.0);
    // The meridians' extensions cross the equator on both sides of the globe.
    for (lon, expected) in [(180.0, true), (0.0, false), (101.0, true), (99.0, false)] {
        assert_intersection(&s, a, b, p(lon, -80.0), p(lon, 80.0), expected);
    }
    let north = p(20.0, 90.0);
    let x = p(-90.0, 80.0);
    let y = p(90.0, 80.0);
    assert!(s.point_on_segment(north, x, y).unwrap());
    assert_intersection(&s, x, y, p(0.0, 80.0), p(180.0, 80.0), true);
}

#[test]
fn high_latitude_crossing_depends_on_flattening() {
    let a = p(-60.0, 60.0);
    let b = p(60.0, 60.0);
    let c = p(0.0, 73.9);
    let d = p(0.0, 74.0);
    let midpoint = p(0.0, 73.90894412305497);
    for (s, expected) in [
        (Spheroid::wgs84(), true),
        (
            Spheroid::sphere(6_378_137.0, support::linear_limit()).unwrap(),
            false,
        ),
    ] {
        assert_eq!(s.point_on_segment(midpoint, a, b), Ok(expected));
        assert_intersection(&s, a, b, c, d, expected);
    }
}
