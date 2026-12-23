#[path = "support/polar.rs"]
mod fixture;
mod support;
use skarn::{Orientation, Point, Ring, Spheroid};

fn rotate(r: &Ring, n: usize) -> Ring {
    let mut vertices = r.to_vec();
    vertices.rotate_left(n);
    Ring::new(vertices).unwrap()
}

#[test]
fn stored_polar_holes_on_both_sides_of_the_old_cutoff() {
    let s = Spheroid::wgs84();
    let caps = fixture::caps();
    let cutoff = 0.005 * s.equatorial_radius();
    assert!(s.perimeter(&caps[0]).unwrap() < cutoff);
    assert!(s.perimeter(&caps[2]).unwrap() > cutoff);

    // Independent 192-bit polar reference, degree 10 (ALGO.md).
    for (a, b, expected) in [
        (0, 1, 0.025_129_666_379_927_76),
        (2, 3, 0.3235444522288977),
        (2, 4, 0.0258835562014306),
        (2, 5, 0.006470889050734587),
    ] {
        let outer = rotate(&caps[a], 11);
        let inner = rotate(&caps[b], 93);
        let band = s.difference(&outer, &inner).unwrap();
        assert_eq!(band.rings().len(), 2);
        let actual = s.area(&band).unwrap();
        assert!((actual - expected).abs() < 1e-14, "{actual} vs {expected}");
        let complement = s.union(&outer.reversed(), &inner).unwrap();
        assert_eq!(complement.rings().len(), 2);
        assert!(
            (s.area(&complement).unwrap() - (s.surface_area().unwrap() - expected)).abs() <= 0.125
        );
    }
}

#[test]
fn southern_band_uses_the_metric_of_the_chosen_spheroid() {
    // Reflect the same stored 0.8 µm fixture and reverse to preserve its
    // inside. The independent polar integral also works at f = 0, where
    // Skarn uses a different algorithm (spherical triangle solid angles).
    let [_, _, outer, _, inner, _] = fixture::caps();
    let south = |r: Ring| {
        let points: Vec<_> = r
            .iter()
            .rev()
            .map(|p| Point::new(p.longitude(), -p.latitude()).unwrap())
            .collect();
        Ring::new(points).unwrap()
    };
    let (outer, inner) = (south(outer), south(inner));
    let radius = 6_378_137.;
    for (s, expected) in [
        (support::spheroid(radius, -0.02), 0.024711921720717532),
        (support::sphere(radius), 0.02571028206514841),
        (Spheroid::wgs84(), 0.0258835562014306),
        (support::spheroid(radius, 0.02), 0.026770388059234373),
    ] {
        let band = s.difference(&outer, &inner).unwrap();
        let area = s.area(&band).unwrap();
        assert!((area - expected).abs() < 1e-16, "{area} vs {expected}");
    }
}

#[test]
fn thin_triangle_is_invariant_to_start_and_changes_sign_on_reversal() {
    let s = Spheroid::wgs84();
    for lat in [89.9, -89.9] {
        let ring =
            Ring::new([0.0, 180.0, 180.0 + 2e-9].map(|lon| Point::new(lon, lat).unwrap())).unwrap();
        let expected = 0.004354804702105252 * lat.signum();
        for n in 0..3 {
            let r = rotate(&ring, n);
            let a = s.signed_area(&r).unwrap();
            assert!((a - expected).abs() < 1e-16, "{a}");
            assert_eq!(s.signed_area(&r.reversed()).unwrap(), -a);
            assert_eq!(
                s.orientation(&r).unwrap(),
                if lat > 0.0 {
                    Orientation::CounterClockwise
                } else {
                    Orientation::Clockwise
                }
            );
        }
    }
}
