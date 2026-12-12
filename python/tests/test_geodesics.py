import math
import unittest

from skarn import WGS84, Point, Spheroid


class GeodesicTests(unittest.TestCase):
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
