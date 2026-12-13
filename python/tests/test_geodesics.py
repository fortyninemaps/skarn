import math
import unittest

from skarn import InsufficientPrecisionError, WGS84, Point, Spheroid


class GeodesicTests(unittest.TestCase):
    def test_extreme_spherical_walk_reports_distance_precision(self):
        sphere = Spheroid.sphere(0.5)
        self.assertTrue(issubclass(InsufficientPrecisionError, ValueError))
        with self.assertRaisesRegex(InsufficientPrecisionError, "distance"):
            sphere.walk(Point(0, 0), 90, 1e308)

    def test_spherical_walk_keeps_full_turns_and_the_polar_frame(self):
        sphere = Spheroid.sphere(1)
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

    def test_coincident_points_have_no_bearing(self):
        a, b = Point(10, 90), Point(75, 90)
        self.assertIsNone(WGS84.bearing(a, b))
        self.assertEqual(WGS84.inverse(a, b), (0, None))

    def test_same_points_on_different_spheroids(self):
        start, end = Point(0, 0), Point(0, 90)
        radius = WGS84.equatorial_radius
        sphere = Spheroid.sphere(radius)
        prolate = Spheroid(equatorial_radius=radius, flattening=-0.01)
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
            Spheroid.sphere(0)
        with self.assertRaisesRegex(ValueError, "flattening"):
            Spheroid(1, math.nan)
        with self.assertRaisesRegex(ValueError, "bearing"):
            WGS84.walk(Point(0, 0), math.inf, 1)
        with self.assertRaisesRegex(ValueError, "distance"):
            WGS84.walk(Point(0, 0), 0, -1)
