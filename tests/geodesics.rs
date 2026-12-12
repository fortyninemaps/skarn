use skarn::{Error, Point, Spheroid};
use std::f64::consts::{FRAC_PI_2, PI};

fn point(lon: f64, lat: f64) -> Point {
    Point::new(lon, lat).unwrap()
}

fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} != {expected}"
    );
}

#[test]
fn wgs84_nearly_antipodal() {
    // Wellington to Salamanca, from GeographicLib's inverse example.
    // https://geographiclib.sourceforge.io/html/python/examples.html
    let earth = Spheroid::wgs84();
    let start = point(174.81, -41.32);
    let end = point(-5.50, 40.96);
    let (distance, bearing) = earth.inverse(start, end);
    assert_close(distance, 19_959_679.267_354, 1e-6);
    assert_close(bearing.unwrap(), 161.067_669_986, 1e-9);
    assert_close(earth.distance(end, start), distance, 1e-8);
    assert_eq!(earth.bearing(start, end), bearing);
}

#[test]
fn crosses_the_antimeridian_in_both_directions() {
    let earth = Spheroid::wgs84();
    let west = point(179.0, 0.0);
    let east = point(-179.0, 0.0);
    let expected = 6_378_137.0 * 2.0_f64.to_radians();
    assert_close(earth.distance(west, east), expected, 1e-8);
    assert_eq!(earth.bearing(west, east), Some(90.0));
    assert_eq!(earth.bearing(east, west), Some(270.0));
}

#[test]
fn sphere_scales_with_radius_and_preserves_polar_bearings() {
    let sphere = Spheroid::sphere(2.5).unwrap();
    let north = point(0.0, 90.0);
    let equator = point(90.0, 0.0);
    assert_close(sphere.distance(north, equator), 2.5 * FRAC_PI_2, 1e-14);
    assert_eq!(sphere.bearing(north, equator), Some(90.0));
    assert_eq!(sphere.bearing(point(90.0, 90.0), equator), Some(180.0));
    let (distance, bearing) = sphere.inverse(north, point(0.0, -90.0));
    assert_close(distance, 2.5 * PI, 1e-14);
    assert!((0.0..360.0).contains(&bearing.unwrap()));
}

#[test]
fn custom_spheroids_at_both_flattening_limits() {
    // Quarter meridian lengths from GeographicLib 2.1.
    for (flattening, expected) in [(-0.02, 10_119_189.703_593), (0.02, 9_918_819.630_137)] {
        let spheroid = Spheroid::new(6_378_137.0, flattening).unwrap();
        let distance = spheroid.distance(point(0.0, 0.0), point(0.0, 90.0));
        assert_close(distance, expected, 1e-6);
    }
}

#[test]
fn coincident_positions_have_no_bearing() {
    for (a, b) in [
        (point(1.0, 2.0), point(1.0, 2.0)),
        (point(180.0, -45.0), point(-180.0, -45.0)),
        (point(20.0, -90.0), point(50.0, -90.0)),
    ] {
        assert_eq!(Spheroid::wgs84().inverse(a, b), (0.0, None));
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
        assert_eq!(Spheroid::sphere(value).unwrap_err(), Error::InvalidRadius);
        assert_eq!(
            Spheroid::new(1.0, value).unwrap_err(),
            Error::UnsupportedFlattening
        );
    }
    for value in [-90.01, 90.01] {
        assert_eq!(Point::new(0.0, value), Err(Error::InvalidLatitude));
    }
    for radius in [-1.0, 0.0, f64::MAX] {
        assert_eq!(Spheroid::sphere(radius).unwrap_err(), Error::InvalidRadius);
    }
    for flattening in [-0.021, 0.021] {
        assert_eq!(
            Spheroid::new(1.0, flattening).unwrap_err(),
            Error::UnsupportedFlattening
        );
    }
}
