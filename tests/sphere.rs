use skarn::{Error, LineString, Orientation, Point, Ring, Spheroid};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn p(longitude: f64, latitude: f64) -> Point {
    Point::new(longitude, latitude).unwrap()
}

fn close(actual: f64, expected: f64) {
    assert!((actual - expected).abs() <= 1e-12, "{actual} vs {expected}");
}

#[test]
fn walks_preserve_spin_direction_and_polar_bearing_frames() {
    let s = Spheroid::sphere(1.0).unwrap();
    for (start, bearing, distance, expected) in [
        (p(179., 0.), 90., 5. * TAU + PI / 60., p(-178., 0.)),
        (p(-179., 0.), -90., PI / 60., p(178., 0.)),
        (p(30., 90.), 0., FRAC_PI_2, p(-150., 0.)),
        (p(30., 90.), 90., FRAC_PI_2, p(120., 0.)),
        (p(-30., -90.), 0., FRAC_PI_2, p(-30., 0.)),
        (p(-30., -90.), 270., FRAC_PI_2, p(-120., 0.)),
        (p(15., 80.), 360., PI / 9., p(-165., 80.)),
    ] {
        let end = s.walk(start, bearing, distance).unwrap();
        close(end.latitude(), expected.latitude());
        close(end.longitude(), expected.longitude());
    }
}

#[test]
fn tiny_edges_and_near_antipodes_are_distinct_from_exact_ties() {
    let s = Spheroid::sphere(1.).unwrap();
    for b in [p(1e-19, 0.), p(0., 1e-19)] {
        let a = p(0., 0.);
        for pair in [[a, b], [b, a]] {
            let d = s.length(&LineString::new(pair).unwrap()).unwrap();
            assert!((d / 1e-19_f64.to_radians() - 1.).abs() < 5e-15);
        }
    }

    let a = p(1e-20, 10.);
    let b = p(180., -10.);
    for (u, v) in [(a, b), (b, a)] {
        assert_eq!(s.point_on_segment(p(0., 90.), u, v), Ok(false));
        assert_eq!(s.point_on_segment(p(0., -90.), u, v), Ok(false));
        close(s.length(&LineString::new([u, v]).unwrap()).unwrap(), PI);
    }
    for (u, v) in [(p(0., 10.), b), (p(30., 90.), p(-45., -90.))] {
        assert_eq!(
            s.length(&LineString::new([u, v]).unwrap()),
            Err(Error::AmbiguousSegment)
        );
    }
}

#[test]
fn sphere_scaling_and_distance_limits() {
    for radius in [1e-300, 1e-150, 1.0, 1e150, 1e300] {
        let s = Spheroid::sphere(radius).unwrap();
        let r = Ring::new([p(0., 0.), p(90., 0.), p(0., 90.)]).unwrap();
        close(
            s.walk(r[0], 90., radius * FRAC_PI_2).unwrap().longitude(),
            90.,
        );
        close(
            s.length(&LineString::new([r[0], r[1]]).unwrap()).unwrap() / radius,
            FRAC_PI_2,
        );
        if (1e-150..=1e150).contains(&radius) {
            close(s.area(&r).unwrap() / radius / radius, FRAC_PI_2);
        } else {
            assert_eq!(s.area(&r), Err(Error::AreaOverflow));
        }
    }
    let s = Spheroid::sphere(0.5).unwrap();
    assert!(matches!(
        s.walk(p(0., 0.), 90., 1e308),
        Err(Error::InsufficientPrecision {
            operation: "spherical walk",
            decision: "distance to radius ratio"
        })
    ));
}

#[test]
fn equal_halves_are_stable_under_rotation_and_reversal() {
    let s = Spheroid::sphere(3.).unwrap();
    let mut v = [p(0., 0.), p(0., 90.), p(180., 0.), p(180., -90.)];
    for _ in 0..v.len() {
        let r = Ring::new(v).unwrap();
        for ring in [r.reversed(), r] {
            close(s.area(&ring).unwrap(), 18. * PI);
            close(s.signed_area(&ring).unwrap().abs(), 18. * PI);
            assert_eq!(s.orientation(&ring), Ok(Orientation::Hemisphere));
        }
        v.rotate_left(1);
    }
}

#[test]
fn solid_angle_accounts_for_all_directed_boundaries() {
    let s = Spheroid::sphere(1.).unwrap();
    let octant = Ring::new([p(0., 0.), p(90., 0.), p(0., 90.)]).unwrap();
    let opposite = Ring::new([p(-180., 0.), p(0., -90.), p(-90., 0.)]).unwrap();
    let both = s.union(&octant, &opposite).unwrap();
    assert_eq!(both.rings().len(), 2);
    close(s.area(&both).unwrap(), PI);
    let neither = s
        .intersection(&octant.reversed(), &opposite.reversed())
        .unwrap();
    close(s.area(&neither).unwrap(), 3. * PI);
}
