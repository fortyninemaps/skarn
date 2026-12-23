mod support;
use skarn::{AreaError, AreaUnits, Error, Orientation, Point, Ring, Spheroid};

fn ring(vertices: &[(f64, f64)]) -> Ring {
    Ring::new(
        vertices
            .iter()
            .map(|&(lon, lat)| Point::new(lon, lat).unwrap())
            .collect::<Vec<_>>(),
    )
    .unwrap()
}

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 16. * f64::EPSILON * expected.abs(),
        "{actual} vs {expected}"
    );
}

fn earths() -> [Spheroid; 3] {
    [
        Spheroid::wgs84(),
        support::spheroid(6_378_137., -0.02),
        support::spheroid(6_378_137., 0.02),
    ]
}

fn mixed_boundary() -> Ring {
    // One direct edge, one long edge and three regional edges.
    let d = 2_f64.powi(-13);
    ring(&[
        (174., 55.),
        (174. + 2. * d, 55. - d),
        (180., 54.),
        (182., 58.),
        (178., 60.),
        (174., 59.),
    ])
}

#[test]
fn centred_and_mixed_sums_use_the_final_area_limit() {
    let s = Spheroid::wgs84();
    // WGS84 4-2m at 76ba165 and the mixed 384-bit quadrature case below.
    let centred = ring(&[
        (151.00000206537229, -33.99999115032392),
        (150.99998937457988, -33.99999827979677),
        (150.9999979346273, -34.000008849676036),
        (151.00001062542054, -34.000001720202306),
    ]);
    // A cap sufficient for the small side can be below the rounding
    // error of its complement at the scale of the entire surface.
    let tight = s
        .measurements()
        .with_area_error(AreaError::Absolute(AreaUnits::new(1e-12).unwrap()))
        .unwrap();
    assert!((tight.area(&centred).unwrap() - 2.000_000_002_502_878).abs() <= 1e-12);
    assert!(matches!(
        tight.area(&centred.reversed()),
        Err(Error::InsufficientPrecision { .. })
    ));

    for (r, expected) in [
        (centred, 2.000_000_002_502_878),
        (mixed_boundary(), 235_684_931_807.984_9),
    ] {
        close(s.signed_area(&r).unwrap(), expected);
        let reverse = r.reversed();
        let complement = s.area(&reverse).unwrap();
        for (limit, allowance) in [
            (AreaError::Relative(1e-6), expected * 1e-6),
            (AreaError::Absolute(AreaUnits::new(1.).unwrap()), 1.),
        ] {
            let m = s.measurements().with_area_error(limit).unwrap();
            #[cfg(feature = "bench-counters")]
            skarn::bench_counters::take();
            assert!((m.signed_area(&r).unwrap() - expected).abs() <= allowance);
            #[cfg(feature = "bench-counters")]
            assert_eq!(skarn::bench_counters::take(), [1, 0, 0, 0, 0]);
            assert!((m.signed_area(&reverse).unwrap() + expected).abs() <= allowance);
            assert!((m.area(&r).unwrap() - expected).abs() <= allowance);
            assert_eq!(m.area(&reverse), Ok(complement));
        }
        let strict = s
            .measurements()
            .with_area_error(AreaError::Relative(1e-99))
            .unwrap();
        #[cfg(feature = "bench-counters")]
        skarn::bench_counters::take();
        assert!(matches!(
            strict.signed_area(&r),
            Err(Error::InsufficientPrecision { .. })
        ));
        #[cfg(feature = "bench-counters")]
        assert_eq!(skarn::bench_counters::take(), [1, 0, 1, 1, 1]);
    }
}

#[test]
fn continental_quadrilateral_keeps_its_area_without_tangent_solves() {
    // WGS84, 4-4250000m from the 256-bit quadrature corpus at 76ba165.
    let s = Spheroid::wgs84();
    let r = ring(&[
        (-9.600998960081899, 80.98842465239579),
        (-73.59202407040638, 60.51591300138742),
        (-37.97914779736859, 44.12403162216742),
        (0.4549521376444657, 54.472496469526966),
    ]);
    #[cfg(feature = "bench-counters")]
    skarn::bench_counters::take();
    s.validate(&r).unwrap();
    #[cfg(feature = "bench-counters")]
    assert_eq!(skarn::bench_counters::take()[0], 0);

    let expected = 9_197_946_292_427.018;
    let loose = s
        .measurements()
        .with_area_error(AreaError::Relative(1e-6))
        .unwrap();
    for (ring, area) in [(&r, expected), (&r.reversed(), -expected)] {
        close(s.signed_area(ring).unwrap(), area);
        assert!((loose.signed_area(ring).unwrap() - area).abs() <= 1e-6 * area.abs());
    }
}

#[test]
fn signed_areas_meet_each_limit_after_rotation_and_reversal() {
    // Independent 256-bit quadrature on WGS84. The 2 m ring crosses
    // the date line at 85° N. The final ring approaches an antipode.
    let s = Spheroid::wgs84();
    let absolute = s
        .measurements()
        .with_area_error(AreaError::Absolute(AreaUnits::new(0.1).unwrap()))
        .unwrap();
    for (mut vertices, expected) in [
        (
            [
                (-32.99434918232906, 63.01321016421456),
                (-33.0290603503831, 63.00256483468122),
                (-33.00564571301976, 62.98678958536226),
                (-32.970944754265815, 62.99742919494298),
            ],
            4_500_000.041_318_888,
        ),
        (
            [
                (-31.28539563868798, 66.51266658651252),
                (-40.89486343326764, 63.467844267723166),
                (-34.345545416158096, 59.46925312977403),
                (-25.4627168044019, 62.10898435987784),
            ],
            320_208_955_094.358_1,
        ),
        (
            [
                (-176.22113442022098, 18.844721452266437),
                (161.2366025755654, 3.601330664587607),
                (176.22111442022097, -18.844721452266437),
                (-161.2366225755654, -3.601330664587607),
            ],
            9_199_631_902_977.037,
        ),
        (
            [
                (152.0770676152224, -29.126029994110233),
                (145.2255446642741, -32.917804129857245),
                (149.79233184653293, -38.85954920863031),
                (156.90334610616299, -34.80474372679955),
            ],
            605_751_780_875.395_1,
        ),
        (
            [
                (-179.99999039869667, 85.00000878921618),
                (179.9998891601786, 85.00000170844291),
                (179.99997039876538, 84.99999121078324),
                (-179.99990916024734, 84.99999829154169),
            ],
            2.000_000_000_779_66,
        ),
        (
            [
                (59.999996666666675, -26.66666666666667),
                (119.99999333333335, -26.66666666666667),
                (179.99999, 1e-5),
                (0., 0.),
            ],
            170_042_692_654_309.34,
        ),
    ] {
        for _ in 0..vertices.len() {
            let r = ring(&vertices);
            close(s.area(&r).unwrap(), expected);
            for (boundary, area) in [(&r, expected), (&r.reversed(), -expected)] {
                close(s.signed_area(boundary).unwrap(), area);
                assert!((absolute.signed_area(boundary).unwrap() - area).abs() <= 0.1);
                for limit in [1e-9, 1e-6, 1e-3] {
                    let m = s
                        .measurements()
                        .with_area_error(AreaError::Relative(limit))
                        .unwrap();
                    assert!((m.signed_area(boundary).unwrap() - area).abs() <= limit * expected);
                    if area > 0. {
                        assert!((m.area(boundary).unwrap() - area).abs() <= limit * expected);
                    } else {
                        // The large side still requires a unique rounded value.
                        assert_eq!(m.area(boundary).unwrap(), s.area(boundary).unwrap());
                    }
                }
            }
            vertices.rotate_left(1);
        }
    }
}

#[test]
fn prolate_area_resolves_a_gap_smaller_than_the_fixed_point_grid() {
    let s = support::spheroid(6_378_137., -0.02);
    // Only the low part of the longitude difference distinguishes
    // the first edge from a pole crossing. The areas round identically.
    let triangle = |x| ring(&[(x, 0.), (-180., 45.), (-90., 40.)]);
    let expected = s.signed_area(&triangle(0.)).unwrap();
    let r = triangle(1e-99);
    close(s.signed_area(&r).unwrap(), expected);
    close(s.signed_area(&r.reversed()).unwrap(), -expected);
    close(s.area(&r).unwrap(), expected);
}

#[test]
fn prolate_area_can_need_the_binary64_interval_root() {
    // Double-double fails to enclose this root with either series.
    let s = support::spheroid(6_378_137., -0.02);
    let triangle = |x| ring(&[(x, 60.), (-180., 62.), (-90., 40.)]);
    let r = triangle(1e-145);
    let expected = s.signed_area(&triangle(0.)).unwrap();
    let relative = s
        .measurements()
        .with_area_error(AreaError::Relative(1e-6))
        .unwrap();
    assert!((relative.signed_area(&r).unwrap() - expected).abs() <= 1e-6 * expected);
    let absolute = s
        .measurements()
        .with_area_error(AreaError::Absolute(AreaUnits::new(1000.).unwrap()))
        .unwrap();
    assert!((absolute.signed_area(&r).unwrap() - expected).abs() <= 1000.);
    // The selected area still requires a tight bound on the excluded side.
    assert!(matches!(
        absolute.area(&r),
        Err(Error::InsufficientPrecision { .. })
    ));
    assert!(matches!(
        s.signed_area(&r),
        Err(Error::InsufficientPrecision { .. })
    ));
}

#[test]
fn a_thin_equatorial_strip_survives_cancellation_before_fixed_point() {
    let s = Spheroid::wgs84();
    let (south, north) = (1e-100, 1.0000000000000122e-100);
    let r = ring(&[(0., south), (45., south), (45., north), (0., north)]);
    // Linearising the geodesics at the equator gives
    // 2 a² (1-f)³ tan(π / (8 (1-f))) Δφ, with Δφ in radians.
    // The relative correction is quadratic in the endpoint latitudes.
    let expected = 7.120_118_758_515_479e-103;
    close(s.signed_area(&r).unwrap(), expected);
    close(s.signed_area(&r.reversed()).unwrap(), -expected);
    close(s.area(&r).unwrap(), expected);
    close(s.area(&r.reversed()).unwrap(), s.surface_area().unwrap());
}

#[test]
fn nearly_parallel_headings_preserve_small_signed_areas() {
    // Independent quadrature on four geodesic edges about (−123°, 49°).
    let s = Spheroid::wgs84();
    for (d, expected) in [
        (2_f64.powi(-40), 6.731112724740637e-15),
        (2_f64.powi(-20), 0.007400936638688053),
        (2_f64.powi(-13), 121.25680016084914),
    ] {
        let (x, y) = (-123., 49.);
        let r = ring(&[(x, y), (x + d, y), (x + d, y + d), (x, y + d)]);
        close(s.area(&r).unwrap(), expected);
        close(s.signed_area(&r.reversed()).unwrap(), -expected);
    }
}

#[test]
fn geodesic_polygons_match_independent_quadrature() {
    let d = 2_f64.powi(-13);
    // 245-bit FLINT elliptic integrals for longitude, then direct
    // quadrature of H(z) dλ along each arc. See ALGO.md for details.
    let cases = [
        (
            ring(&[(164., -30.), (-170., -24.), (-155., 45.), (159., 38.)]),
            [
                28_052_238_373_053.598,
                29_005_198_920_075.605,
                27_375_595_166_297.24,
            ],
        ),
        (
            ring(&[(-54., -8.), (79., 12.), (49., 53.), (-25., 49.)]),
            [
                57_018_574_019_173.82,
                58_772_465_668_014.18,
                55_745_119_208_589.336,
            ],
        ),
        (
            ring(&[(10., 85.), (130., 87.), (-110., 86.)]),
            [
                254_270_387_315.194_3,
                242_819_110_464.463_04,
                262_934_409_488.037_4,
            ],
        ),
        // The nearly meridional sides use the other half-angle
        // denominator. References computed as above at 350 bits.
        (
            ring(&[
                (-123., -87.5),
                (-122.625, -87.453125),
                (-122.62499999860302, -87.125),
                (-122.99999999860302, -87.125),
            ]),
            [
                77_474_170.881_281_4,
                73_982_264.156_353_94,
                80_116_316.898_026_57,
            ],
        ),
        // The remaining cases use 384-bit auxiliary-arc quadrature.
        // All four regional edges change both longitude and latitude.
        (
            ring(&[(10., 21.2), (12., 22.2), (12.8, 24.4), (10.3, 23.4)]),
            [
                50_032_902_621.998_11,
                51_666_976_522.094_154,
                48_860_316_904.062_996,
            ],
        ),
        // Both longitude crossings must use the same equatorial origin.
        (
            mixed_boundary(),
            [
                235_684_931_807.984_9,
                231_242_889_565.577_85,
                238_835_089_261.559_72,
            ],
        ),
        // Two repeated short steps at the latitude limit, longer edges
        // and a short closing edge across the date line.
        (
            ring(&[
                (180. + d, -60.),
                (180. + 3. * d, -60.),
                (180. + 5. * d, -60.),
                (180. + 7. * d, -60. + 2. * d),
                (180. + 4. * d, -60. + 10. * d),
                (180. - 3. * d, -60. + 8. * d),
                (180. - d, -60. + d),
            ]),
            [6392.096305079853, 6243.983175765705, 6498.726580780522],
        ),
        // The only short edge completes a full longitude turn.
        (
            ring(&[
                (-180. + d, 49.),
                (-90., 49.),
                (0., 49.),
                (90., 49.),
                (180. - d, 49.),
            ]),
            [
                45_362_105_337_627.98,
                44_251_772_042_863.94,
                46_170_274_329_941.52,
            ],
        ),
    ];
    for (r, areas) in cases {
        for (s, expected) in earths().into_iter().zip(areas) {
            let mut vertices = r.to_vec();
            for _ in 0..vertices.len() {
                let r = Ring::new(vertices.clone()).unwrap();
                close(s.area(&r).unwrap(), expected);
                close(s.signed_area(&r.reversed()).unwrap(), -expected);
                close(
                    s.area(&r.reversed()).unwrap(),
                    s.surface_area().unwrap() - expected,
                );
                vertices.rotate_left(1);
            }
        }
    }
}

#[test]
fn reversing_a_thin_regional_ring_preserves_the_magnitude() {
    // The two long edges almost cancel. Evaluating their longitude
    // proposals in opposite orders changed the result by six ulps.
    let s = support::spheroid(6_378_137., 0.02);
    let d = 2_f64.powi(-16);
    let vertices = [(0., 30.), (2., 29.), (2. + d, 29. + d), (d, 30. + d)];
    let r = ring(&vertices);
    let area = s.signed_area(&r).unwrap();
    close(area, 483_428.190_660_164_6); // 384-bit auxiliary-arc quadrature.
    assert_eq!(s.signed_area(&r.reversed()).unwrap(), -area);
}

#[test]
fn repeated_regional_edges_complete_a_longitude_turn_in_either_hemisphere() {
    // Independent integral of one wedge times 128, plus the polar term.
    for (s, expected) in earths().into_iter().zip([
        62_911_950_483_999.26,
        61_318_777_124_177.83,
        64_074_410_366_214.3,
    ]) {
        for sign in [1., -1.] {
            let vertices: Vec<_> = (0..128)
                .map(|i| (sign * (i as f64 * 360. / 128. - 180.), sign * 49.))
                .collect();
            let cap = ring(&vertices);
            close(s.area(&cap).unwrap(), expected);
            close(s.signed_area(&cap.reversed()).unwrap(), -expected);
            close(
                s.area(&cap.reversed()).unwrap(),
                s.surface_area().unwrap() - expected,
            );
        }
    }
}

#[test]
fn short_edges_are_recomputed_when_a_hole_exhausts_the_area_budget() {
    // Only the east-west edges are short. Their individual remainder
    // bounds exceed the allowance for the difference of the two rings.
    let rectangle = |inset| {
        let (x, y) = (-123., 49.);
        let (east, north) = (x + 2_f64.powi(-12), y + 2_f64.powi(-6));
        ring(&[
            (x + inset, y + inset),
            (east - inset, y + inset),
            (east - inset, north - inset),
            (x + inset, north - inset),
        ])
    };
    let outer = rectangle(0.);
    let inner = rectangle(2_f64.powi(-30));
    // Subtract before rounding in independent 384-bit quadrature.
    for (s, expected) in earths().into_iter().zip([
        0.24049311928190958,
        0.23885566325458987,
        0.24153134002917268,
    ]) {
        let band = s.difference(&outer, &inner).unwrap();
        assert_eq!(band.rings().len(), 2);
        close(s.area(&band).unwrap(), expected);
        for limit in [1e-9, 1e-6, 1e-3] {
            let m = s
                .measurements()
                .with_area_error(AreaError::Relative(limit))
                .unwrap();
            assert!((m.area(&band).unwrap() - expected).abs() <= limit * expected);
        }
    }
}

#[test]
fn a_thin_hole_away_from_the_poles_is_integrated_before_rounding() {
    let rectangle = |east, north, d| {
        ring(&[
            (10. + d, 30. + d),
            (east - d, 30. + d),
            (east - d, north - d),
            (10. + d, north - d),
        ])
    };
    // Independent quadrature, subtracting before rounding. The second
    // region needs a retry after cancellation of the regional terms.
    for (east, north, inset, areas) in [
        (
            21.,
            36.,
            2_f64.powi(-37),
            [
                2.562_761_279_198_933_4,
                2.610_483_327_084_532_7,
                2.527_228_617_345_023_6,
            ],
        ),
        (
            12.,
            32.,
            2_f64.powi(-35),
            [
                2.465_182_102_681_506_4,
                2.518_618_900_151_399,
                2.425_763_149_184_214_7,
            ],
        ),
    ] {
        let outer = rectangle(east, north, 0.);
        let inner = rectangle(east, north, inset);
        for (s, expected) in earths().into_iter().zip(areas) {
            let band = s.difference(&outer, &inner).unwrap();
            let complement = s.union(&inner, &outer.reversed()).unwrap();
            assert_eq!(band.rings().len(), 2);
            close(s.area(&band).unwrap(), expected);
            let m = s
                .measurements()
                .with_area_error(AreaError::Absolute(AreaUnits::new(0.001).unwrap()))
                .unwrap();
            assert!((m.area(&band).unwrap() - expected).abs() <= 0.001);
            let relative = m.with_area_error(AreaError::Relative(1e-12)).unwrap();
            assert!((relative.area(&band).unwrap() - expected).abs() <= 1e-12 * expected);
            close(
                s.area(&complement).unwrap(),
                s.surface_area().unwrap() - expected,
            );
        }
    }
}

#[test]
fn high_latitude_regional_area_crosses_the_date_line_without_a_retry() {
    // Independent 256-bit quadrature for a 3 km ring at 72° N.
    let s = Spheroid::wgs84();
    let r = ring(&[
        (-179.99170909533996, 72.01319535466943),
        (179.95730992836812, 72.00256027867412),
        (179.99170084694, 71.98680427411644),
        (-179.95734167995622, 71.99743037355806),
    ]);
    let expected = 4_500_000.041_257_325;
    for (boundary, area) in [(&r, expected), (&r.reversed(), -expected)] {
        #[cfg(feature = "bench-counters")]
        skarn::bench_counters::take();
        close(s.signed_area(boundary).unwrap(), area);
        #[cfg(feature = "bench-counters")]
        assert_eq!(skarn::bench_counters::take(), [1, 0, 0, 0, 0]);
    }
    close(s.area(&r).unwrap(), expected);
    close(
        s.area(&r.reversed()).unwrap(),
        s.surface_area().unwrap() - expected,
    );
}

#[test]
fn a_high_latitude_edge_preserves_the_binary64_orientation_solve() {
    // Only the binary64 interval pass resolves the longitude root
    // of the first edge. Both endpoints of the next edge are at 62° N.
    let s = support::spheroid(6_378_137., -0.02);
    let r = ring(&[(1e-99, 60.), (-180., 62.), (-179., 62.), (-90., 40.)]);
    assert_eq!(s.orientation(&r), Ok(Orientation::CounterClockwise));
    let area = s.signed_area(&r).unwrap();
    assert!(area > 0.);
    close(s.signed_area(&r.reversed()).unwrap(), -area);
}

#[test]
fn exact_subdivision_keeps_the_integral_even_through_a_pole() {
    // The half-turn about (0,0) interchanges the first two vertices
    // of the diagonal, so the midpoint is exact on every spheroid.
    for s in earths() {
        for (a, b, c, m) in [
            ((-30., -20.), (30., 20.), (-35., 60.), (0., 0.)),
            ((30., 80.), (-150., 85.), (170., -22.), (91., 90.)),
            ((30., -80.), (-150., -85.), (170., 22.), (-76., -90.)),
            ((179., 0.), (-179., 0.), (170., 40.), (180., 0.)),
        ] {
            let original = ring(&[a, b, c]);
            let split = ring(&[a, m, b, c]);
            close(
                s.signed_area(&split).unwrap(),
                s.signed_area(&original).unwrap(),
            );
            close(s.area(&split).unwrap(), s.area(&original).unwrap());
            assert_eq!(s.orientation(&split), s.orientation(&original));
        }
    }
}

#[test]
fn both_poles_have_arbitrary_reference_meridians() {
    for s in earths() {
        let total = s.surface_area().unwrap();
        for (north, south) in [(0., 0.), (177., -91.), (-180., 165.)] {
            let lune = ring(&[(0., 0.), (south, -90.), (53., 0.), (north, 90.)]);
            close(s.area(&lune).unwrap(), total * (53. / 360.));
            close(
                s.signed_area(&lune.reversed()).unwrap(),
                -total * (53. / 360.),
            );
            let halves = ring(&[(0., 0.), (north, 90.), (180., 0.), (south, -90.)]);
            for r in [halves.reversed(), halves] {
                close(s.area(&r).unwrap(), total / 2.);
                close(s.signed_area(&r).unwrap().abs(), total / 2.);
                assert_eq!(s.orientation(&r), Ok(Orientation::Hemisphere));
            }
            // The selected lune spans 180° − x. Rounding the difference
            // of the meridians to one binary64 value erases its sign.
            for x in [-1e-100_f64, 1e-100] {
                let r = ring(&[(north, 90.), (x, 0.), (south, -90.), (180., 0.)]);
                let expected = x.signum() * (total / 2.);
                assert_eq!(s.signed_area(&r), Ok(expected));
                assert_eq!(s.signed_area(&r.reversed()), Ok(-expected));
            }
        }
    }
}

#[test]
fn a_relaxed_mixed_sum_still_identifies_the_smaller_side() {
    let s = Spheroid::wgs84();
    let half = s.surface_area().unwrap() / 2.;
    // A regional edge and three longer oblique or equatorial arcs
    // complete the turn. The displacement changes the sign within the
    // hemisphere band by much less than either requested error limit.
    for latitude in [-1e-35_f64, 1e-35] {
        let r = ring(&[(0., 0.), (1., latitude), (120., 0.), (-120., 0.)]);
        assert_eq!(s.orientation(&r), Ok(Orientation::Hemisphere));
        for limit in [
            AreaError::Relative(1e-6),
            AreaError::Absolute(AreaUnits::new(1.).unwrap()),
        ] {
            let m = s.measurements().with_area_error(limit).unwrap();
            let expected = half.copysign(latitude);
            close(m.signed_area(&r).unwrap(), expected);
            close(m.signed_area(&r.reversed()).unwrap(), -expected);
            assert_eq!(m.area(&r).unwrap(), half);
        }
    }
}

#[test]
fn hemisphere_label_does_not_decide_the_smaller_side() {
    let s = Spheroid::wgs84();
    for latitude in [-5e-14, -1e-35] {
        let r = ring(&[(0., 0.), (120., latitude), (-120., 0.)]);
        assert_eq!(s.orientation(&r), Ok(Orientation::Hemisphere));
        assert!(s.signed_area(&r).unwrap() < 0.);
        assert!(s.signed_area(&r.reversed()).unwrap() > 0.);
    }
    for latitude in [-1e-10, 1e-10] {
        let r = ring(&[(0., 0.), (120., latitude), (-120., 0.)]);
        assert_eq!(
            s.orientation(&r),
            Ok(if latitude < 0. {
                Orientation::Clockwise
            } else {
                Orientation::CounterClockwise
            })
        );
    }
}

#[test]
fn near_half_sign_survives_rotation_reversal_and_exact_subdivision() {
    let sphere = support::sphere(1.);
    let spheroids = earths();
    let t = 1e-74;
    // The first two rings enclose the north plus a strip south of the
    // equator. In the third the 120° southern arc outweighs the 30°
    // northern arc. The middle arc has exact midpoint (60°, 0°).
    // Checked on all four bodies by 384-bit auxiliary-arc quadrature.
    for vertices in [
        &[(0., 0.), (120., -2_f64.powi(-248)), (-120., 0.)][..],
        &[(-120., 0.), (0., -3. * 2_f64.powi(-249)), (90., 0.)],
        &[(-120., 0.), (0., -t), (120., t), (150., 0.)],
        &[(-120., 0.), (0., -t), (60., 0.), (120., t), (150., 0.)],
    ] {
        for sign in [-1., 1.] {
            for s in std::iter::once(&sphere).chain(&spheroids) {
                let reflected = vertices.iter().map(|&(x, y)| (x, y * sign)).collect();
                check_half(s, reflected, -sign);
            }
        }
    }
}

fn check_half(s: &Spheroid, mut vertices: Vec<(f64, f64)>, sign: f64) {
    let half = s.surface_area().unwrap() / 2.;
    let north = Point::new(0., 90.).unwrap();
    for _ in 0..vertices.len() {
        let r = ring(&vertices);
        for (r, direction) in [(&r, 1.), (&r.reversed(), -1.)] {
            assert_eq!(s.orientation(r), Ok(Orientation::Hemisphere));
            assert_eq!(s.contains(r, north), Ok(direction > 0.));
            close(s.area(r).unwrap(), half);
            assert_eq!(s.signed_area(r), Ok(direction * sign * half));
        }
        vertices.rotate_left(1);
    }
}

#[test]
fn exact_halves_use_the_polar_sign() {
    for s in [
        support::sphere(1.),
        Spheroid::wgs84(),
        support::spheroid(1., -0.02),
        support::spheroid(1., 0.02),
    ] {
        check_half(&s, vec![(0., 0.), (120., 0.), (-120., 0.)], 1.);
        check_half(&s, vec![(0., 0.), (90., 30.), (180., 0.), (-90., -30.)], 1.);
    }
    // tan φ = 2 sin λ / √3. One semicircle has an extra vertex,
    // so pairwise cancellation alone cannot prove this equality.
    check_half(
        &support::sphere(1.),
        vec![(0., 0.), (30., 30.), (60., 45.), (180., 0.), (-150., -30.)],
        1.,
    );
}

#[test]
fn unresolved_smaller_side_does_not_choose_the_polar_sign() {
    let s = support::sphere(1.);
    // Perturb an exact tilted great circle well below the final grid.
    let mut vertices = [(0., -1e-120), (90., 30.), (180., 0.), (-90., -30.)];
    for _ in 0..vertices.len() {
        let r = ring(&vertices);
        for r in [&r, &r.reversed()] {
            assert_eq!(s.orientation(r), Ok(Orientation::Hemisphere));
            close(s.area(r).unwrap(), std::f64::consts::TAU);
            assert!(matches!(
                s.signed_area(r),
                Err(Error::InsufficientPrecision {
                    decision: "smaller side of the boundary",
                    ..
                })
            ));
        }
        vertices.rotate_left(1);
    }
}

#[test]
fn a_large_lune_rounds_to_the_same_area_at_every_start_vertex() {
    let s = support::sphere(1.);
    let x = 6.595_097_596_061_679e-18;
    let y = -156.027_024_933_282_58;
    let mut vertices = [(0., 90.), (x, 0.), (0., -90.), (y, 0.)];
    // On the stored inputs π(360 + y − x)/90 lies 6.735e-38 above
    // the binary64 midpoint. The large side requires unique rounding.
    for _ in 0..vertices.len() {
        assert_eq!(s.area(&ring(&vertices)), Ok(7.120_000_000_005_04));
        vertices.rotate_left(1);
    }
}

#[test]
fn surface_area_rounding_is_monotone_at_the_range_limits() {
    // Closed-form spheroid areas evaluated at 224 bits on the binary inputs.
    for (s, expected) in earths().into_iter().zip([
        510_065_621_724_088.5,
        518_037_476_851_061.94,
        504_405_577_997_330.56,
    ]) {
        assert_eq!(s.surface_area(), Ok(expected));
    }
    let almost_full = ring(&[(0., 0.), (0., 1e-7), (1e-7, 1e-7), (1e-7, 0.)]);
    for (a, f) in [(1., -0.02), (6_378_137., -0.0199)] {
        let s = support::spheroid(a, f);
        assert_eq!(s.area(&almost_full).unwrap(), s.surface_area().unwrap());
    }
    let last = support::spheroid(3.759_493_125_547_779e153, -0.0182);
    assert_eq!(last.surface_area(), Ok(1.797_693_134_862_315_3e308));
    let over = support::spheroid(3.757_506_311_014_633e153, -0.0198);
    assert_eq!(over.surface_area(), Err(Error::AreaOverflow));
    let octant = ring(&[(0., 0.), (90., 0.), (0., 90.)]);
    assert!(over.area(&octant).unwrap().is_finite());
    // In units of the smallest subnormal, 4πa² ends in .62679 and
    // .41456 respectively. Rounding before scaling would give two ties.
    for (a, bits) in [
        (4.038_049_536_896_006e-155, 4_147_329_031_944_755),
        (2.269_479_936_881_816_6e-155, 1_310_019_929_407_877),
    ] {
        let sphere = support::sphere(a);
        assert_eq!(sphere.surface_area(), Ok(f64::from_bits(bits)));
    }
    let tiny = support::spheroid(1e-158, 0.02);
    assert!(matches!(
        tiny.area(&octant),
        Err(Error::InsufficientPrecision { .. })
    ));
    for radius in [1e-200, 1e200] {
        let s = support::spheroid(radius, 0.02);
        assert_eq!(s.surface_area(), Err(Error::AreaOverflow));
        assert_eq!(s.area(&octant), Err(Error::AreaOverflow));
        assert_eq!(s.orientation(&octant), Ok(Orientation::CounterClockwise));
    }
}

#[test]
fn an_equal_area_boundary_keeps_its_sign_under_cyclic_permutation() {
    let mut vertices = [(0., 20.), (90., -20.), (180., 20.), (-90., -20.)];
    for s in [
        support::sphere(1.),
        support::spheroid(1., 0.02),
        support::spheroid(1., -0.02),
    ] {
        let first = s.signed_area(&ring(&vertices)).unwrap();
        close(first.abs(), s.surface_area().unwrap() / 2.);
        for _ in 0..vertices.len() {
            vertices.rotate_left(1);
            let r = ring(&vertices);
            assert_eq!(s.orientation(&r), Ok(Orientation::Hemisphere));
            close(s.signed_area(&r).unwrap(), first);
            close(s.signed_area(&r.reversed()).unwrap(), -first);
        }
    }
}

#[test]
fn a_tiny_triangle_has_a_resolvable_directed_area() {
    // 384-bit quadrature along the three geodesics on the stored inputs.
    let s = Spheroid::wgs84();
    let expected = 6.154536039647434e-21;
    let mut vertices = [(0., 0.), (1e-15, 0.), (0., 1e-15)];
    for _ in 0..3 {
        let triangle = ring(&vertices);
        close(s.area(&triangle).unwrap(), expected);
        close(s.signed_area(&triangle.reversed()).unwrap(), -expected);
        assert_eq!(s.orientation(&triangle), Ok(Orientation::CounterClockwise));
        vertices.rotate_left(1);
    }
}

#[test]
fn short_date_line_rings_can_use_different_origins_for_a_hole() {
    let square = |h| {
        let y = 59.999;
        [
            (180. - h, y - h),
            (180. + h, y - h),
            (180. + h, y + h),
            (180. - h, y + h),
        ]
    };
    let d = 2_f64.powi(-14);
    let inner = ring(&square(d));
    // Independent quadrature at 384 bits in experiments/identities/check_area.py.
    let areas = [
        (833.7636642812719, 741.1232571384104),
        (814.4447643798333, 723.950901670527),
        (847.6717891987546, 753.4860348427939),
    ];
    for (s, (total, band)) in earths().into_iter().zip(areas) {
        let mut vertices = square(3. * d);
        for _ in 0..4 {
            let outer = ring(&vertices);
            close(s.area(&outer).unwrap(), total);
            close(s.signed_area(&outer.reversed()).unwrap(), -total);
            let result = s.difference(&outer, &inner).unwrap();
            close(s.area(&result).unwrap(), band);
            vertices.rotate_left(1);
        }
    }
}
