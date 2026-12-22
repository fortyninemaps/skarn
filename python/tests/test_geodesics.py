import math
import unittest

from skarn import (
    AmbiguousGeodesicError,
    InsufficientPrecisionError,
    AIRY1830,
    BESSEL1841,
    CLARKE1866,
    GRS80,
    WGS84,
    Point,
    Spheroid,
)


class GeodesicTests(unittest.TestCase):
    def test_reference_spheroid_linear_limits(self):
        for s, limit in (
            (WGS84, 0.001), (GRS80, 0.001), (CLARKE1866, 10),
            (BESSEL1841, 10), (AIRY1830, 10),
        ):
            with self.subTest(s=s):
                self.assertEqual(s.default_linear_error, limit)
                a, b = Point(0, 0), Point(2, 3)
                self.assertEqual(s.inverse(a, b), s.inverse(a, b, max_error=limit))

    def test_reference_spheroid_quarter_meridians(self):
        equator, pole = Point(0, 0), Point(0, 90)
        # Quarter meridians in metres from the complete elliptic integral.
        for s, expected in (
            (WGS84, 10_001_965.729312723),
            (GRS80, 10_001_965.729230464),
            (CLARKE1866, 10_001_888.042982861),
            (BESSEL1841, 10_000_855.764432517),
            (AIRY1830, 10_001_126.080716504),
        ):
            with self.subTest(s=s):
                self.assertIsInstance(s, Spheroid)
                self.assertAlmostEqual(s.distance(equator, pole), expected, delta=4e-8)

    def test_extreme_spherical_walk_reports_distance_precision(self):
        sphere = Spheroid.sphere(0.5, 0.001)
        self.assertTrue(issubclass(InsufficientPrecisionError, ValueError))
        with self.assertRaisesRegex(InsufficientPrecisionError, "distance"):
            sphere.walk(Point(0, 0), 90, 1e308)

    def test_spherical_walk_keeps_full_turns_and_the_polar_frame(self):
        sphere = Spheroid.sphere(1, 0.001)
        north = Point(30, 90)
        end = sphere.walk(north, 90, 4 * math.tau + math.pi / 3)
        self.assertAlmostEqual(end.longitude, 120)
        self.assertAlmostEqual(end.latitude, 30)

    def test_point_coordinates_are_immutable(self):
        point = Point(longitude=181, latitude=-5)
        self.assertEqual((point.longitude, point.latitude), (-179, -5))
        self.assertEqual(point, Point(-179, -5))
        with self.assertRaises(AttributeError):
            point.latitude = 91

    def test_wgs84_crossing_the_antimeridian(self):
        start, end = Point(179, 0), Point(-179, 0)
        distance, bearing = WGS84.inverse(start, end)
        self.assertAlmostEqual(distance, 222_638.981586547, places=6)
        self.assertEqual(distance, WGS84.distance(start, end))
        self.assertEqual(bearing, 90)
        self.assertEqual(WGS84.bearing(end, start), 270)

    def test_walk_wraps_bearings_and_longitudes(self):
        start = Point(179, 0)
        for bearing in (90, -270, 450):
            end = WGS84.walk(start, bearing=bearing, distance=250_000)
            self.assertIsInstance(end, Point)
            self.assertAlmostEqual(end.longitude, -178.7542117897012)
            self.assertAlmostEqual(end.latitude, 0)
            self.assertAlmostEqual(WGS84.distance(start, end), 250_000)

    def test_walk_respects_the_polar_reference_meridian(self):
        north = Point(30, 90)
        self.assertEqual(WGS84.walk(north, 90, 0), north)
        end = WGS84.walk(north, 90, 100_000)
        self.assertAlmostEqual(end.longitude, 120)
        self.assertAlmostEqual(end.latitude, 89.10469586032752)

    def test_inverse_preserves_the_polar_reference_meridian(self):
        for s in (
            WGS84, Spheroid.sphere(1, 0.001), Spheroid(1, -0.02, 0.001), Spheroid(1, 0.02, 0.001),
        ):
            for offset in (2.0**-60, 1e-14):
                for start, end, expected in (
                    (Point(offset, 90), Point(-180, 0), offset),
                    (Point(-offset, 90), Point(-180, 0), 0),
                    (Point(0, -90), Point(offset, 0), offset),
                ):
                    with self.subTest(s=s, start=start, end=end):
                        self.assertEqual(s.bearing(start, end), expected)
                        self.assertEqual(s.inverse(start, end)[1], expected)
            north = Point(35, 90)
            self.assertEqual(s.bearing(north, Point(-55, 0)), 270)
            self.assertEqual(s.inverse(north, Point(-55, 90)), (0, 0))
            for query in (s.bearing, s.inverse):
                with self.assertRaises(AmbiguousGeodesicError):
                    query(north, Point(45, -90))

    def test_coincident_points_give_zero_bearing(self):
        a, b = Point(10, 90), Point(75, 90)
        self.assertEqual(WGS84.bearing(a, b), 0)
        self.assertEqual(WGS84.inverse(a, b), (0, 0))

    def test_ties_have_a_distance_and_no_unique_direction(self):
        self.assertTrue(issubclass(AmbiguousGeodesicError, ValueError))
        for model, a, b in [
            (WGS84, Point(0, 0), Point(179.8, 0)),
            (WGS84, Point(70, 90), Point(-45, -90)),
            (Spheroid.sphere(1, 0.001), Point(10, 30), Point(-170, -30)),
            (Spheroid(1, -0.02, 0.001), Point(0, 0), Point(180, 0.1)),
        ]:
            with self.subTest(model=model, a=a, b=b):
                self.assertGreater(model.distance(a, b), 0)
                for query in (model.bearing, model.inverse):
                    with self.assertRaises(AmbiguousGeodesicError):
                        query(a, b)

    def test_short_edges_remain_distinct(self):
        for end, expected in [(Point(1e-19, 0), 90), (Point(0, 1e-19), 0)]:
            distance, bearing = WGS84.inverse(Point(0, 0), end)
            self.assertGreater(distance, 0)
            self.assertEqual(bearing, expected)

    def test_inverse_at_tiny_angular_separation_on_a_large_sphere(self):
        s = Spheroid.sphere(1e200, 0.001)
        a, b = Point(0, 0), Point(1e-198, 0)
        self.assertEqual(s.walk(a, 90, 1.7453292519943295, max_error=5e-15), b)
        # Inclusive binary64 bounds for a * Δλ * π/180 ± 16 epsilons relative.
        for start, end, expected in [(a, b, 90), (b, a, 270)]:
            with self.subTest(start=start, end=end):
                distance, bearing = s.inverse(start, end)
                for d in (distance, s.distance(start, end)):
                    self.assertGreaterEqual(d, 1.7453292519943233)
                    self.assertLessEqual(d, 1.7453292519943355)
                for h in (bearing, s.bearing(start, end)):
                    self.assertAlmostEqual(h, expected, delta=1e-13)

    def test_precision_failure_is_specific_to_the_requested_output(self):
        a, b = Point(0, 0), Point(90, 0)
        large = Spheroid(2**44, 0.02, 0.001)
        self.assertEqual(large.bearing(a, b), 90)
        for query in (large.inverse, large.distance):
            with self.assertRaises(InsufficientPrecisionError):
                query(a, b)
        with self.assertRaises(AmbiguousGeodesicError):
            large.inverse(a, Point(180, 0))

    def test_projected_distance_proves_underflow(self):
        s = Spheroid(1e-200, 0.02, 0.001)
        with self.assertRaisesRegex(ValueError, "outside the range"):
            s.distance(Point(0, 0), Point(1e-180, 1e-200))

    def test_unresolved_direction_is_distinct_from_a_tie(self):
        a, b = Point(0, 0), Point(179.8, 1e-200)
        tie = Point(179.8, 0)
        self.assertAlmostEqual(WGS84.distance(a, b), WGS84.distance(a, tie), places=7)
        with self.assertRaises(InsufficientPrecisionError):
            WGS84.inverse(a, b)
        with self.assertRaises(AmbiguousGeodesicError):
            WGS84.inverse(a, tie)

    def test_nearly_antipodal_paths_are_unique(self):
        a = Point(0, 0)
        b = Point(179.8, 1e-12)
        distance, bearing = WGS84.inverse(a, b, max_error=1e-8)
        self.assertLess(bearing, 90)
        walked = WGS84.walk(a, bearing, distance, max_error=1e-8)
        self.assertAlmostEqual(walked.longitude, b.longitude, places=12)
        self.assertAlmostEqual(walked.latitude, b.latitude, places=12)

    def test_same_points_on_different_spheroids(self):
        start, end = Point(0, 0), Point(0, 90)
        radius = WGS84.equatorial_radius
        sphere = Spheroid.sphere(radius, 0.001)
        prolate = Spheroid(equatorial_radius=radius, flattening=-0.01, default_linear_error=0.1)
        self.assertEqual(prolate.default_linear_error, 0.1)
        self.assertEqual(sphere.flattening, 0)
        self.assertEqual(prolate.flattening, -0.01)
        distance = sphere.distance(start, end)
        self.assertAlmostEqual(distance, radius * math.pi / 2)
        self.assertLess(WGS84.distance(start, end), distance)
        self.assertGreater(prolate.distance(start, end), distance)

    def test_invalid_inputs_raise_value_error(self):
        with self.assertRaisesRegex(ValueError, "longitude"):
            Point(math.inf, 0)
        with self.assertRaisesRegex(ValueError, "latitude"):
            Point(0, 91)
        with self.assertRaisesRegex(ValueError, "radius"):
            Spheroid.sphere(0, 0.001)
        with self.assertRaisesRegex(ValueError, "flattening"):
            Spheroid(1, math.nan, 0.001)
        with self.assertRaisesRegex(ValueError, "bearing"):
            WGS84.walk(Point(0, 0), math.inf, 1)
        with self.assertRaisesRegex(ValueError, "distance"):
            WGS84.walk(Point(0, 0), 0, -1)
