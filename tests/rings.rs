mod support;
use skarn::{Error, Orientation, Point, Region, Ring, Spheroid, Surface};
use std::f64::consts::{FRAC_PI_2, PI};

fn p(lon: f64, lat: f64) -> Point {
    Point::new(lon, lat).unwrap()
}

fn rect(w: f64, s: f64, e: f64, n: f64) -> Ring {
    Ring::new([p(w, s), p(e, s), p(e, n), p(w, n)]).unwrap()
}

#[test]
fn construction_and_validation() {
    let s = Spheroid::wgs84();
    let [a, b, c, d] = [p(0., 0.), p(2., 0.), p(2., 2.), p(0., 2.)];
    assert_eq!(Ring::new([a, b, c, d, a]), Ring::new([a, b, c, d]));
    assert_eq!(Ring::new([a, b, a]), Err(Error::TooFewRingPoints));
    assert_eq!(Ring::new([a, b, c, b]), Err(Error::RepeatedVertex));
    assert_eq!(
        Ring::new([a, b, p(0., 90.), p(90., 90.)]),
        Err(Error::RepeatedVertex)
    );
    for ring in [
        Ring::new([a, c, b, d]),
        Ring::new([a, b, p(1., 0.)]),
        Ring::new([a, b, c, p(1., 0.), d]),
    ] {
        assert_eq!(s.validate(&ring.unwrap()), Err(Error::SelfIntersection));
    }
    let ring = Ring::new([a, p(179.8, 0.), c]).unwrap();
    assert_eq!(s.validate(&ring), Err(Error::AmbiguousSegment));
    Spheroid::sphere(1., support::linear_limit())
        .unwrap()
        .validate(&ring)
        .unwrap();
}

#[test]
fn octant_and_its_complement() {
    let s = Spheroid::sphere(1., support::linear_limit()).unwrap();
    let octant = Ring::new([p(0., 0.), p(90., 0.), p(45., 90.)]).unwrap();
    for (r, inside) in [(&octant, true), (&octant.reversed(), false)] {
        let area = if inside { FRAC_PI_2 } else { 7. * FRAC_PI_2 };
        assert!((s.area(r).unwrap() - area).abs() < 1e-13);
        assert!((s.perimeter(r).unwrap() - 3. * FRAC_PI_2).abs() < 1e-13);
        assert_eq!(
            s.orientation(r).unwrap(),
            if inside {
                Orientation::CounterClockwise
            } else {
                Orientation::Clockwise
            }
        );
        assert_eq!(s.contains(r, p(30., 30.)), Ok(inside));
        assert_eq!(s.contains(r, p(-150., -30.)), Ok(!inside));
        for q in [p(80., 90.), p(45., 0.), p(0., 40.), p(90., 0.)] {
            assert_eq!(s.contains(r, q), Ok(false));
            assert_eq!(s.covers(r, q), Ok(true));
        }
    }
}

#[test]
fn hemisphere_uses_direction_even_at_equal_area() {
    let s = Spheroid::sphere(1., support::linear_limit()).unwrap();
    let north = Ring::new([p(0., 0.), p(120., 0.), p(-120., 0.)]).unwrap();
    for r in [&north, &north.reversed()] {
        assert!((s.area(r).unwrap() - 2. * PI).abs() < 1e-13);
        assert_eq!(s.orientation(r), Ok(Orientation::Hemisphere));
    }
    assert!(s.contains(&north, p(0., 90.)).unwrap());
    assert!(!s.contains(&north, p(0., -90.)).unwrap());
    assert!(s.contains(&north.reversed(), p(0., -90.)).unwrap());
}

#[test]
fn polar_and_antimeridian_membership() {
    let cap = Ring::new([p(0., 80.), p(90., 80.), p(180., 80.), p(-90., 80.)]).unwrap();
    let dateline = rect(179., -5., -179., 5.);
    for s in [
        Spheroid::wgs84(),
        Spheroid::new(1., -0.02, support::linear_limit()).unwrap(),
        Spheroid::new(1., 0.02, support::linear_limit()).unwrap(),
    ] {
        for (r, a, b) in [
            (&cap, p(45., 90.), p(30., -90.)),
            (&dateline, p(180., 0.), p(0., 0.)),
        ] {
            assert_eq!(s.orientation(r), Ok(Orientation::CounterClockwise));
            assert_eq!(s.contains(r, a), Ok(true));
            assert_eq!(s.contains(r, b), Ok(false));
            assert_eq!(s.contains(&r.reversed(), a), Ok(false));
            assert_eq!(s.contains(&r.reversed(), b), Ok(true));
        }
    }
    assert!(
        (Spheroid::wgs84().area(&rect(0., 0., 1., 1.)).unwrap() - 12_308_778_361.469_45).abs()
            < 0.01
    );
}

#[test]
fn overlap_preserves_direction_and_ignores_point_contacts() {
    use skarn::LineString;
    let s = Spheroid::wgs84();
    let a = LineString::new([p(178., 0.), p(-178., 0.)]).unwrap();
    let b = LineString::new([p(-177., 0.), p(-179., 0.), p(179., 0.)]).unwrap();
    assert!(s.overlaps(&a, &b).unwrap());
    let result = s.overlap(&a, &b).unwrap();
    assert_eq!(
        result,
        [LineString::new([p(179., 0.), p(-178., 0.)]).unwrap()]
    );
    let c = LineString::new([p(180., -1.), p(180., 1.)]).unwrap();
    assert!(!s.overlaps(&a, &c).unwrap());
    assert!(s.overlap(&a, &c).unwrap().is_empty());
}

#[test]
fn crossing_boundaries_and_boolean_identities() {
    for s in [
        Spheroid::wgs84(),
        Spheroid::new(1., -0.02, support::linear_limit()).unwrap(),
        Spheroid::sphere(1., support::linear_limit()).unwrap(),
    ] {
        for (a, b) in [
            (rect(-2., -3., 1., 1.), rect(-1., -2., 2., 3.)),
            (rect(175., 0., -177., 7.), rect(179., 2., -170., 10.)),
            (rect(-1., -5., 1., 5.), rect(-4., -1., 4., 1.)),
        ] {
            let both = s.intersection(&a, &b).unwrap();
            let either = s.union(&a, &b).unwrap();
            let xor = s.symmetric_difference(&a, &b).unwrap();
            let diff = s.difference(&a, &b).unwrap();
            assert_eq!(both.rings().len(), 1);
            assert_eq!(either.rings().len(), 1);
            let area_a = s.area(&a).unwrap();
            let area_b = s.area(&b).unwrap();
            let area_ab = s.area(&both).unwrap();
            assert!(area_ab > 0.0 && area_ab < area_a && area_ab < area_b);
            let tol = s.surface_area().unwrap() * 1e-14;
            assert!((s.area(&either).unwrap() + area_ab - area_a - area_b).abs() < tol);
            assert!((s.area(&diff).unwrap() + area_ab - area_a).abs() < tol);
            assert!((s.area(&xor).unwrap() + 2. * area_ab - area_a - area_b).abs() < tol);
            for point in [
                p(0., 0.1),
                p(179.9, 3.),
                p(-1.5, 0.),
                p(0., -2.5),
                p(0., 89.),
            ] {
                let (x, y) = (
                    s.contains(&a, point).unwrap(),
                    s.contains(&b, point).unwrap(),
                );
                assert_eq!(s.contains(&both, point), Ok(x && y));
                assert_eq!(s.contains(&either, point), Ok(x || y));
                assert_eq!(s.contains(&xor, point), Ok(x ^ y));
                assert_eq!(s.contains(&diff, point), Ok(x && !y));
            }
        }
    }
}

#[test]
fn empty_full_nested_disjoint_and_shared_edges() {
    let s = Spheroid::wgs84();
    let a = rect(0., 0., 4., 4.);
    let b = rect(1., 1., 3., 3.);
    let hole = s.difference(&a, &b).unwrap();
    assert_eq!(hole.rings().len(), 2);
    assert!(s.contains(&hole, p(0.5, 0.5)).unwrap());
    assert!(!s.contains(&hole, p(2., 2.)).unwrap());
    assert!(!s.contains(&hole, p(10., 10.)).unwrap());
    assert_eq!(
        s.area(&hole).unwrap(),
        s.area(&a).unwrap() - s.area(&b).unwrap()
    );
    assert!(s.intersection(&hole, &b).unwrap().is_empty());
    assert_eq!(
        s.area(&s.union(&hole, &b).unwrap()).unwrap(),
        s.area(&a).unwrap()
    );
    assert_eq!(s.union(&a, &a).unwrap().rings().len(), 1);
    let full = s.union(&a, &a.reversed()).unwrap();
    let empty = s.intersection(&a, &a.reversed()).unwrap();
    assert!(full.is_full() && empty.is_empty());
    assert_eq!(s.area(&full), s.surface_area());
    assert_eq!(s.area(&empty), Ok(0.0));
    assert!(s.contains(&full, p(20., 20.)).unwrap());
    assert_eq!(
        s.area(&s.difference(&full, &a).unwrap()),
        s.area(&a.reversed())
    );
    for (other, count) in [
        (rect(8., 0., 10., 4.), 2),
        (rect(4., 4., 8., 8.), 2),
        (rect(4., 0., 8., 4.), 1),
    ] {
        let union = s.union(&a, &other).unwrap();
        assert_eq!(union.rings().len(), count);
        assert!(s.intersection(&a, &other).unwrap().is_empty());
        assert!(
            (s.area(&union).unwrap() - s.area(&a).unwrap() - s.area(&other).unwrap()).abs() < 0.001
        );
    }
}

#[test]
fn boundaryless_regions_retain_their_coverage() {
    let s = Spheroid::wgs84();
    let ring = rect(0., 0., 4., 4.);
    let complement = ring.reversed();
    let full = s.union(&ring, &complement).unwrap();
    let empty = s.intersection(&ring, &complement).unwrap();

    for (region, inside) in [(&empty, false), (&full, true)] {
        assert!(region.rings().is_empty());
        assert_eq!(region.is_empty(), !inside);
        assert_eq!(region.is_full(), inside);
        let surface = Surface::from(region);
        assert_eq!(s.perimeter(surface), Ok(0.0));
        assert_eq!(s.contains(surface, ring[0]), Ok(inside));
        assert_eq!(s.covers(surface, ring[0]), Ok(inside));
    }

    // No input edges are available to determine the result in these cases.
    assert_eq!(s.union(&empty, &full).unwrap(), full);
    assert_eq!(s.intersection(&full, &empty).unwrap(), empty);
    assert_eq!(s.difference(&full, &empty).unwrap(), full);
    assert_eq!(s.difference(&empty, &full).unwrap(), empty);
    assert_eq!(s.symmetric_difference(&full, &full).unwrap(), empty);
    assert_eq!(s.symmetric_difference(&empty, &full).unwrap(), full);
}

#[test]
fn bounded_region_borrows_like_its_ring() {
    let s = Spheroid::wgs84();
    let ring = rect(0., 0., 4., 4.);
    let region = Region::from(ring.clone());
    assert!(!region.is_empty() && !region.is_full());
    assert_eq!(region.rings(), std::slice::from_ref(&ring));
    let borrowed = Surface::from(&region);
    assert_eq!(s.area(borrowed), s.area(&ring));
    assert_eq!(s.perimeter(borrowed), s.perimeter(&ring));
    assert!(s.difference(borrowed, &ring).unwrap().is_empty());
    assert!(s.union(&ring.reversed(), borrowed).unwrap().is_full());
}

#[test]
fn point_buffers_are_directed_and_follow_the_requested_radius() {
    let s = Spheroid::sphere(1., support::linear_limit()).unwrap();
    let m = s
        .measurements()
        .with_linear_error(skarn::LinearUnits::new(4e-15).unwrap());
    for origin in [p(180., 10.), p(30., 90.), p(-40., -90.)] {
        for radius in [0.05, 2.] {
            let ring = s.buffer_point(origin, radius, 64).unwrap();
            assert_eq!(ring.len(), 64);
            for &vertex in &ring {
                assert!((m.distance(origin, vertex).unwrap() - radius).abs() < 1e-13);
            }
            assert!(s.contains(&ring, origin).unwrap());
            assert!((s.area(&ring).unwrap() - 2. * PI * (1. - radius.cos())).abs() < 0.003);
        }
    }
    assert_eq!(
        s.buffer_point(p(0., 0.), 4., 12),
        Err(Error::InvalidBufferRadius)
    );
    assert_eq!(
        s.buffer_point(p(0., 0.), 0.1, 2),
        Err(Error::InvalidResolution)
    );
}

#[test]
fn spheroidal_buffers_preserve_the_radius_across_the_date_line() {
    let origin = p(174., 37.);
    for f in [-0.02, 0.02] {
        let s = Spheroid::new(1., f, support::linear_limit()).unwrap();
        let ring = s.buffer_point(origin, 1., 12).unwrap();
        assert!(s.contains(&ring, origin).unwrap());
        for &vertex in &ring {
            let radius = s
                .measurements()
                .with_linear_error(skarn::LinearUnits::new(4e-15).unwrap())
                .distance(origin, vertex)
                .unwrap();
            assert!((radius - 1.).abs() <= 64. * f64::EPSILON);
        }
    }
}

#[test]
fn line_buffers_include_round_ends_bends_and_holes() {
    use skarn::LineString;
    let s = Spheroid::wgs84();
    let a = p(179., 0.);
    let b = p(-179., 0.);
    let c = p(-179., 1.);
    let d = p(179., 1.);
    let bend = s
        .buffer_line(&LineString::new([a, b, c]).unwrap(), 10_000., 32)
        .unwrap();
    assert_eq!(bend.rings().len(), 1);
    for q in [a, b, c, p(180., 0.), p(178.95, 0.), p(-178.95, 0.5)] {
        assert!(s.contains(&bend, q).unwrap());
    }
    assert!(!s.contains(&bend, p(180., 0.5)).unwrap());
    let looped = s
        .buffer_line(&LineString::new([a, b, c, d, a]).unwrap(), 10_000., 32)
        .unwrap();
    assert_eq!(looped.rings().len(), 2);
    assert!(!s.covers(&looped, p(180., 0.5)).unwrap());
    assert!(s.contains(&looped, p(179., 0.5)).unwrap());
}

#[test]
fn wide_corridors_can_cover_the_whole_spheroid() {
    let line = skarn::LineString::new([p(0., 0.), p(90., 0.)]).unwrap();
    let sphere = Spheroid::sphere(1., support::linear_limit()).unwrap();
    let three_quarters = sphere.buffer_line(&line, FRAC_PI_2, 32).unwrap();
    assert!((sphere.area(&three_quarters).unwrap() - 3. * PI).abs() < 1e-13);
    assert!(sphere.contains(&three_quarters, p(45., 0.)).unwrap());
    assert!(!sphere.contains(&three_quarters, p(-135., 0.)).unwrap());
    for f in [-0.02, 0., 0.02] {
        let s = Spheroid::new(1., f, support::linear_limit()).unwrap();
        assert!(s.buffer_line(&line, 2.5, 32).unwrap().is_full());
    }
}

#[test]
fn tiny_polar_area_does_not_cancel() {
    let s = Spheroid::wgs84();
    let expected = 32.0 * (PI / 32.0).sin();
    for lat in [-90., 0., 90.] {
        let disc = s.buffer_point(p(0., lat), 1.0, 64).unwrap();
        assert!((s.signed_area(&disc).unwrap() - expected).abs() < 1e-7);
        assert!((s.signed_area(&disc.reversed()).unwrap() + expected).abs() < 1e-7);
    }
}

#[test]
fn a_nearly_straight_buffer_has_a_valid_boundary_at_the_join() {
    let earth = Spheroid::wgs84();
    let origin = p(0., 0.);
    let north = earth.walk(origin, 0., 100.).unwrap();
    let south = earth.walk(origin, 179.99999, 100.).unwrap();
    let path = skarn::LineString::new([north, origin, south]).unwrap();
    let corridor = earth.buffer_line(&path, 1., 4).unwrap();
    assert_eq!(corridor.rings().len(), 1);
    // A 200 m by 2 m strip with two triangular end caps.
    assert!((earth.area(&corridor).unwrap() - 402.).abs() < 1e-6);
}

#[test]
fn shallow_joins_in_a_buffer_do_not_leave_gaps() {
    let s = Spheroid::wgs84();
    let points: Vec<_> = (0..16).map(|i| p(i as f64 / 10., i as f64 / 20.)).collect();
    let line = skarn::LineString::new(points).unwrap();
    let corridor = s.buffer_line(&line, 500., 64).unwrap();
    assert_eq!(corridor.rings().len(), 1);
    assert!(s.contains(&corridor, line[11]).unwrap());
}

#[test]
fn concave_strip_counts_each_meridian_crossing_once() {
    // The meridians through the notch also contain vertical sides.
    // The ring has two equally western vertices and crosses the date line.
    let mut vertices = [
        p(178., -2.),
        p(-178., -2.),
        p(-178., 2.),
        p(-179., 2.),
        p(-179., -0.5),
        p(180., -0.5),
        p(180., 2.),
        p(178., 2.),
    ];
    for f in [-0.02, 0., 1. / 298.257223563, 0.02] {
        let s = Spheroid::new(1., f, support::linear_limit()).unwrap();
        for _ in 0..vertices.len() {
            let r = Ring::new(vertices).unwrap();
            assert_eq!(s.orientation(&r), Ok(Orientation::CounterClockwise));
            let complement = r.reversed();
            assert_eq!(s.orientation(&complement), Ok(Orientation::Clockwise));
            for (q, inside) in [
                (p(180., -1.), true),
                (p(-179., -1.), true),
                (p(-179.5, 0.), false),
                (p(180., 3.), false),
                (p(90., -90.), false),
                (p(-90., 90.), false),
            ] {
                assert_eq!(s.contains(&r, q), Ok(inside));
                assert_eq!(s.contains(&complement, q), Ok(!inside));
            }
            assert_eq!(s.contains(&r, p(180., 0.)), Ok(false));
            assert_eq!(s.covers(&r, p(180., 0.)), Ok(true));
            vertices.rotate_left(1);
        }
    }
}
