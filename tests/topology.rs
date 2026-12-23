mod support;
use skarn::{AreaError, AreaUnits, Error, LineString, Point, Ring, Spheroid};
use std::f64::consts::{PI, TAU};

fn p(x: f64, y: f64) -> Point {
    Point::new(x, y).unwrap()
}
fn rect(w: f64, s: f64, e: f64, n: f64) -> Ring {
    Ring::new([p(w, s), p(e, s), p(e, n), p(w, n)]).unwrap()
}
fn line(v: impl Into<Box<[Point]>>) -> LineString {
    LineString::new(v).unwrap()
}

fn shapes() -> [Spheroid; 4] {
    [
        Spheroid::wgs84(),
        support::sphere(1.),
        support::spheroid(1., -0.02),
        support::spheroid(1., 0.02),
    ]
}

#[test]
fn spatial_exclusion_keeps_bowed_arcs_and_close_points() {
    for s in shapes() {
        let m = s
            .measurements()
            .with_linear_error(skarn::LinearUnits::new(s.equatorial_radius() * 2e-15).unwrap());
        for (west, east, lat) in [(179., -179., 70.), (-35., 35., 89.9), (-40., 40., -45.)] {
            let a = p(west, lat);
            let b = p(east, lat);
            let (d, bearing) = m.inverse(a, b).unwrap();
            let r = rect(west, lat, east, lat - lat.signum());
            for fraction in [0.125, 0.5, 0.875] {
                let q = m.walk(a, bearing, d * fraction).unwrap();
                assert!(q.latitude().abs() > lat.abs());
                assert_eq!(s.covers(&r, q), Ok(true));
                assert_eq!(s.contains(&r, q), Ok(false));
            }
        }
        let r = rect(0., 0., 1., 1.);
        assert_eq!(s.covers(&r, p(0.5, -7e-13)), Ok(true));
        assert_eq!(s.covers(&r, p(0.5, -9e-13)), Ok(false));
    }
}

#[test]
fn polar_rings_distinguish_crossings_backtracking_and_near_misses() {
    // On the sphere the first edge crosses the date line at exactly 30°.
    // A lower vertex makes the meridian from the pole cross that edge.
    // At equality the closing edge retraces part of the first edge.
    let ring = |lat| Ring::new([p(150., 0.), p(-150., 45.), p(17., 90.), p(180., lat)]).unwrap();
    let sphere = support::sphere(1.);
    let check = |s: &Spheroid, r: Ring, valid| {
        let loose = s
            .measurements()
            .with_area_error(AreaError::Relative(1e-6))
            .unwrap();
        for r in [&r, &r.reversed()] {
            if valid {
                s.validate(r).unwrap();
                s.signed_area(r).unwrap();
                loose.signed_area(r).unwrap();
            } else {
                assert_eq!(s.validate(r), Err(Error::SelfIntersection));
                assert_eq!(s.signed_area(r), Err(Error::SelfIntersection));
                assert_eq!(loose.signed_area(r), Err(Error::SelfIntersection));
                assert_eq!(loose.area(r), Err(Error::SelfIntersection));
            }
        }
    };
    for s in shapes() {
        check(&s, ring(10.), false);
        check(&s, ring(50.), true);
    }
    check(&sphere, ring(f64::from_bits(30_f64.to_bits() - 1)), false);
    check(&sphere, ring(30.), false);
    check(&sphere, ring(f64::from_bits(30_f64.to_bits() + 1)), true);
}

#[test]
fn tiny_angles_preserve_arc_incidence_errors() {
    let s = Spheroid::wgs84();
    let loose = s
        .measurements()
        .with_area_error(AreaError::Absolute(AreaUnits::new(f64::MAX).unwrap()))
        .unwrap();
    for (vertices, decision) in [
        (
            [p(0., 30.), p(60., 45.), p(f64::from_bits(1), 75.)],
            "longitude root enclosure",
        ),
        (
            [p(0., 0.), p(45., 1e-200), p(15., 45.)],
            "positive denominator",
        ),
    ] {
        let r = Ring::new(vertices).unwrap();
        let error = Error::InsufficientPrecision {
            operation: "arc incidence",
            decision,
        };
        assert_eq!(s.validate(&r), Err(error));
        assert_eq!(s.signed_area(&r), Err(error));
        assert_eq!(loose.signed_area(&r), Err(error));
        assert_eq!(loose.area(&r), Err(error));
    }
}

#[test]
fn rounding_at_box_faces_preserves_exclusion_and_precision_errors() {
    let s = Spheroid::wgs84();
    // The lower edge is too close to the equator for a tangent solve.
    // The upper edges straddle the exclusion threshold in the z component.
    let ring =
        |x: f64, y| Ring::new([p(0., 0.), p(x, 1e-200), p(x, y), p(x / 2., y), p(0., y)]).unwrap();
    assert_eq!(s.validate(&ring(22., 12.61536822976114)), Ok(()));
    assert_eq!(
        s.validate(&ring(21.5, 12.03975374343812)),
        Err(Error::InsufficientPrecision {
            operation: "arc incidence",
            decision: "positive denominator",
        })
    );

    let triangle = Ring::new([p(0., 0.), p(3., 1e-200), p(0., 89.)]).unwrap();
    let q = p(1.5, 0.18615431514897265);
    assert_eq!(s.contains(&triangle, q), Ok(true));
    assert_eq!(s.covers(&triangle, q), Ok(true));
}

#[test]
fn changing_flattening_revalidates_the_whole_region() {
    let a = rect(-60., 0., 60., 60.);
    let b = rect(-1., 73.9, 1., 75.);
    let q = p(0., 73.905);
    let sphere = support::sphere(1.);
    let pair = sphere.union(&a, &b).unwrap();
    assert_eq!(pair.rings().len(), 2);
    let large = support::sphere(6_378_137.);
    assert_eq!(large.contains(&pair, q), sphere.contains(&pair, q));
    assert!(
        (large.area(&pair).unwrap() / large.equatorial_radius().powi(2)
            - sphere.area(&pair).unwrap())
        .abs()
            < 1e-14
    );
    let s = Spheroid::wgs84();
    assert_eq!(s.contains(&a, q), Ok(true));
    assert_eq!(s.contains(&b, q), Ok(true));
    assert_eq!(s.contains(&pair, q), Err(Error::InvalidRegion));
    assert_eq!(s.covers(&pair, q), Err(Error::InvalidRegion));
    assert_eq!(s.area(&pair), Err(Error::InvalidRegion));
    assert_eq!(s.perimeter(&pair), Err(Error::InvalidRegion));
    assert_eq!(s.intersection(&pair, &a), Err(Error::InvalidRegion));
    assert_eq!(s.union(&b, &pair), Err(Error::InvalidRegion));
    assert_eq!(s.contains(&s.union(&a, &b).unwrap(), q), Ok(true));
    // A smaller component is entirely swallowed. There are no edge
    // intersections to detect the invalid nesting on the new body.
    let small = rect(-0.01, 73.901, 0.01, 73.902);
    let two = sphere.union(&a, &small).unwrap();
    assert_eq!(two.rings().len(), 2);
    assert_eq!(s.area(&two), Err(Error::InvalidRegion));
}

#[test]
fn nesting_and_tangent_contacts_preserve_directed_membership() {
    let s = Spheroid::wgs84();
    let outer = rect(0., 0., 10., 10.);
    let lake = rect(1., 1., 9., 9.);
    let island = rect(2., 2., 8., 8.);
    let pond = rect(3., 3., 7., 7.);
    let a = s.difference(&outer, &lake).unwrap();
    let b = s.difference(&island, &pond).unwrap();
    for (u, v) in [(&a, &b), (&b, &a)] {
        let r = s.union(u, v).unwrap();
        assert_eq!(r.rings().len(), 4);
        for (x, inside) in [
            (-1., false),
            (0.5, true),
            (1.5, false),
            (2.5, true),
            (5., false),
        ] {
            assert_eq!(s.contains(&r, p(x, 5.)), Ok(inside));
        }
        assert!(s.intersection(u, v).unwrap().is_empty());
    }
    let touch = Ring::new([p(10., 5.), p(12., 4.), p(12., 6.)]).unwrap();
    let pair = s.union(&outer, &touch).unwrap();
    assert_eq!(pair.rings().len(), 2);
    assert!(s.intersection(&touch, &outer).unwrap().is_empty());
    assert_eq!(s.contains(&pair, p(10., 5.)), Ok(false));
    assert_eq!(s.covers(&pair, p(10., 5.)), Ok(true));
}

#[test]
fn endpoints_inside_tolerance_can_select_opposite_hemispheres() {
    let s = Spheroid::wgs84();
    let (o, q, a, b) = (p(0., 0.), p(90., 0.), p(179.9, 1e-13), p(179.9, -1e-13));
    for x in [line([o, a]), line([a, o])] {
        for y in [line([o, b]), line([b, o])] {
            assert_eq!(s.overlaps(&x, &y), Ok(false));
            assert!(s.overlap(&y, &x).unwrap().is_empty());
        }
        assert_eq!(s.overlap(&x, &line([a, o])).unwrap(), [x]);
    }
    let upper = Ring::new([o, a, q]).unwrap();
    let lower = Ring::new([o, b, q]).unwrap();
    for (x, y) in [(&upper, &lower), (&lower, &upper)] {
        let both = s.intersection(x, y).unwrap();
        let either = s.union(x, y).unwrap();
        let xor = s.symmetric_difference(x, y).unwrap();
        assert_eq!(s.area(&both), s.area(&lower));
        assert_eq!(s.area(&either), s.area(&upper));
        assert!(s.area(&xor).unwrap() > s.surface_area().unwrap() / 2.);
        assert!(
            (s.area(&xor).unwrap() + s.area(&both).unwrap() - s.area(&either).unwrap()).abs()
                < 0.25
        );
    }
}

#[test]
fn pole_membership_is_independent_of_traversal() {
    let n = p(0., 90.);
    let a = p(1e-20, 10.);
    let b = p(180., -10.);
    for s in [support::sphere(1.), support::spheroid(1., -0.02)] {
        for (a, b) in [(a, b), (b, a)] {
            assert_eq!(s.point_on_segment(n, a, b), Ok(false));
        }
    }
    let s = Spheroid::wgs84();
    let (a, b) = (p(0., -1e-18), p(180., 0.));
    for (u, v) in [(a, b), (b, a)] {
        assert_eq!(s.point_on_segment(n, u, v), Ok(false));
        assert_eq!(s.point_on_segment(p(80., -90.), u, v), Ok(true));
    }
}

#[test]
fn proximity_is_symmetric_but_does_not_join_disjoint_regions() {
    let s = Spheroid::wgs84();
    for span in [80., 160.] {
        for (dy, expected) in [(7e-13, true), (9e-13, false)] {
            let (a, b, c, d) = (p(0., 0.), p(span, 0.), p(60., dy), p(60., 1.));
            for (x, y) in [(a, b), (b, a)] {
                assert_eq!(s.point_on_segment(c, x, y), Ok(expected));
                for (u, v) in [(c, d), (d, c)] {
                    assert_eq!(s.segments_intersect(x, y, u, v), Ok(expected));
                    assert_eq!(s.segments_intersect(u, v, x, y), Ok(expected));
                }
            }
        }
    }
    let a = rect(0., -2., 80., 0.);
    let b = rect(59., 7e-13, 61., 1.);
    assert!(s.intersection(&a, &b).unwrap().is_empty());
    assert_eq!(s.union(&b, &a).unwrap().rings().len(), 2);
}

#[test]
fn arbitrarily_short_positive_overlaps_and_gaps_survive() {
    for s in shapes() {
        let [a, b, c, d] = [0., 1e-14, 2e-14, 1e-13].map(|x| p(x, 0.));
        let x = line([a, d]);
        for y in [line([a, d]), line([d, a]), line([d, c, b, a])] {
            assert_eq!(s.overlaps(&x, &y), Ok(true));
            assert_eq!(s.overlap(&x, &y).unwrap(), std::slice::from_ref(&x));
        }
        assert_eq!(
            s.overlap(&line([d, b]), &line([a, c])).unwrap(),
            [line([c, b])]
        );
        let y = line([a, b, p(15., 2.), c, d]);
        assert_eq!(s.overlap(&x, &y).unwrap(), [line([a, b]), line([c, d])]);
        let near = line([p(0., 1e-14), p(1e-13, 1e-14)]);
        assert_eq!(s.overlaps(&x, &near), Ok(false));
    }
}

#[test]
fn a_split_great_circle_can_be_proved_exactly() {
    let sphere = support::sphere(1.);
    // tan φ = 2 sin λ / √3. The middle vertex is exactly on the
    // great circle despite unequal lengths of the two subarcs.
    let (a, b, c) = (p(0., 0.), p(30., 30.), p(60., 45.));
    let arc = line([a, c]);
    assert_eq!(
        sphere.overlap(&arc, &line([c, b, a])).unwrap(),
        std::slice::from_ref(&arc)
    );
    let next = p(30., f64::from_bits(30.0_f64.to_bits() + 1));
    assert_eq!(sphere.overlaps(&arc, &line([a, next])), Ok(false));
    assert_eq!(Spheroid::wgs84().overlaps(&arc, &line([a, b])), Ok(false));
}

#[test]
fn rounded_junctions_preserve_tiny_longitudes_and_exact_symmetries() {
    let d = 1e-26;
    let a = rect(-1., -1., 2. * d, 1.);
    let b = rect(d, -2., 2., 2.);
    let expected = rect(d, -1., 2. * d, 1.);
    for s in shapes() {
        for (x, y) in [(&a, &b), (&b, &a)] {
            let result = s.intersection(x, y).unwrap();
            assert_eq!(s.area(&result), s.area(&expected));
            assert!(result.rings()[0].iter().all(|p| p.longitude() >= d));
        }
        let diagonal = Ring::new([p(-1., -1.), p(1., 1.), p(-2., 1.)]).unwrap();
        let other = Ring::new([p(-1., 1.5), p(1., -1.5), p(2., 2.)]).unwrap();
        for y in [other, rect(0., -2., 2., 2.)] {
            let result = s.intersection(&diagonal, &y).unwrap();
            assert!(result.rings().iter().any(|r| r.contains(&p(0., 0.))));
            assert_eq!(
                s.area(&result),
                s.area(&s.intersection(&y, &diagonal).unwrap())
            );
        }
    }
}

fn assert_crossing_in_both_orders(s: &Spheroid, a: &Ring, b: &Ring, expected: Point) {
    for (u, v) in [(a, b), (b, a)] {
        for region in [s.intersection(u, v).unwrap(), s.union(u, v).unwrap()] {
            assert!(region.rings()[0].contains(&expected), "{region:?}");
        }
    }
}

#[test]
fn equatorial_crossing_rounds_up_in_both_operand_orders() {
    // The crossing is exactly halfway along the diagonal, at longitude
    // 1 + 2^-53 + 2^-104. The last term puts it above the rounding midpoint.
    let x = f64::EPSILON + 2_f64.powi(-103);
    let a = Ring::new([p(x, -1.), p(2., -1.), p(2., 1.)]).unwrap();
    let b = Ring::new([p(-1., 0.), p(3., 0.), p(1., 5.)]).unwrap();
    for s in shapes() {
        assert_crossing_in_both_orders(&s, &a, &b, p(1. + f64::EPSILON, 0.));
    }
}

#[test]
fn symmetric_crossing_rounds_above_the_latitude_midpoint() {
    let s = support::sphere(1.);
    let h = 1.000_000_000_000_042_6;
    let d = 8.538_603_456_164_059e-7;
    let a = rect(-d, 0., d, h);
    let b = rect(0., -1., 1., 2.);
    // Evaluated in degrees at 440 bits, atan(tan(h)/cos(d)) is
    // 1.6033e-34 degrees above the midpoint between h and its successor.
    assert_crossing_in_both_orders(&s, &a, &b, p(0., h + f64::EPSILON));
}

#[test]
fn corridors_handle_self_crossings_retracing_and_pole_frames() {
    for s in shapes() {
        let (a, b) = (p(1., 2.), p(2., 3.));
        let radius = 0.01 * s.equatorial_radius();
        let single = s.buffer_line(&line([a, b]), radius, 8).unwrap();
        assert_eq!(s.buffer_line(&line([a, b, a]), radius, 8), Ok(single));
        let north = p(40., 90.);
        assert_eq!(
            s.buffer_line(&line([a, north]), radius, 8).unwrap(),
            s.buffer_line(&line([a, north, a, p(-70., 90.)]), radius, 8)
                .unwrap()
        );
        let path = line([p(-2., -2.), p(2., 2.), p(-2., 2.), p(2., -2.)]);
        let corridor = s.buffer_line(&path, radius, 12).unwrap();
        assert!(s.contains(&corridor, p(0., 0.)).unwrap());
        assert!(!s.contains(&corridor, p(0., 5.)).unwrap());
    }
}

#[test]
fn disc_samples_converge_and_cannot_round_past_the_cut() {
    let s = support::sphere(1.);
    let origin = p(0., 0.);
    assert_eq!(
        s.buffer_point(origin, PI + 3e-15, 8),
        Err(Error::InvalidBufferRadius)
    );
    let mut previous = f64::INFINITY;
    for n in [8, 16, 32, 64] {
        let r = s.buffer_point(origin, 0.6, n).unwrap();
        let error = (s.area(&r).unwrap() - TAU * (1. - 0.6_f64.cos())).abs();
        assert!(error < previous * 0.3);
        previous = error;
    }
}

#[test]
fn rounding_cannot_flip_a_sliver_into_the_whole_sphere() {
    // The true crossing is (9.9999999999999621329, 45.0000000000000029976).
    // Its rounded latitude inverts the orientation of this tiny triangle.
    let s = support::sphere(1.);
    let mut x = [p(0., 45.), p(10., 45.), p(2., 45.35027520853276)];
    let mut y = [p(0., 45.), p(6., 40.), p(22., 43.829598944789744)];
    for _ in 0..3 {
        x.rotate_left(1);
        for _ in 0..3 {
            y.rotate_left(1);
            let (a, b) = (Ring::new(x).unwrap(), Ring::new(y).unwrap());
            for (u, v) in [(&a, &b), (&b, &a)] {
                assert!(matches!(
                    s.intersection(u, v),
                    Err(Error::InsufficientPrecision { .. })
                ));
            }
        }
    }
}

#[test]
fn topology_is_unchanged_across_extreme_sphere_radii() {
    let a = rect(0., 0., 2., 2.);
    let b = rect(1., 1., 3., 3.);
    for radius in [1e-320, 1., 1e307] {
        let s = support::sphere(radius);
        s.validate(&a).unwrap();
        let shared = s.intersection(&a, &b).unwrap();
        assert_eq!(s.contains(&shared, p(1.5, 1.5)), Ok(true));
        assert_eq!(s.point_on_segment(p(1., 0.), a[0], a[1]), Ok(true));
        assert_eq!(
            s.overlaps(&line([a[0], a[1]]), &line([a[1], a[0]])),
            Ok(true)
        );
    }
}

#[test]
fn reflection_in_the_date_line_fixes_the_crossing_longitude() {
    // Vertex latitudes from 256-bit elliptic integrals on the original edges.
    let symmetric = rect(178., -36., -178., 36.);
    let clip = rect(180., -60., -175., 60.);
    let vertices = [
        36.01667724431294,
        36.01660400189389,
        36.01618199842267,
        36.017052105465694,
    ];
    for (s, y) in shapes().into_iter().zip(vertices) {
        for (a, b) in [(&symmetric, &clip), (&clip, &symmetric)] {
            let intersection = s.intersection(a, b).unwrap();
            assert_eq!(intersection.rings().len(), 1);
            let ring = &intersection.rings()[0];
            assert_eq!(ring.len(), 4);
            for latitude in [-y, y] {
                assert!(ring.contains(&p(180., latitude)), "{ring:?}");
            }
            assert_eq!(s.contains(ring, p(-179., 0.)), Ok(true));
            assert_eq!(s.contains(ring, p(179., 0.)), Ok(false));
        }
    }
}
