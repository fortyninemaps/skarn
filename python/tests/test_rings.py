import math
import unittest

from skarn import WGS84, LineString, Point, Region, Ring, Spheroid


def rectangle(west, south, east, north):
    return Ring([
        Point(west, south), Point(east, south),
        Point(east, north), Point(west, north),
    ])


class RingTests(unittest.TestCase):
    def test_thin_polar_band_and_signed_triangle(self):
        pole = Point(0, 90)
        outer = WGS84.buffer(pole, 5150, segments=256)
        inner = WGS84.buffer(pole, 5150 - 8e-7, segments=256)
        band = WGS84.difference(outer, inner)
        self.assertEqual(len(band.rings), 2)
        # The sampled latitudes can differ in their last bit across platforms.
        self.assertAlmostEqual(WGS84.area(band), 0.025884, delta=0.0002)

        triangle = Ring(Point(lon, 89.9) for lon in (0, 180, 180 + 2e-9))
        self.assertAlmostEqual(WGS84.signed_area(triangle), 0.004354804702105252, places=14)
        self.assertEqual(WGS84.signed_area(triangle.reversed()), -WGS84.signed_area(triangle))

    def test_closure_and_iteration(self):
        vertices = [Point(0, 0), Point(90, 0), Point(0, 90)]
        ring = Ring(iter(vertices))
        self.assertEqual(ring, Ring(vertices + vertices[:1]))
        self.assertEqual(len(ring), 3)
        self.assertEqual(ring[-1], vertices[-1])
        for index in (3, -4, 10**50, -(10**50)):
            with self.assertRaises(IndexError):
                ring[index]
        self.assertEqual(ring[::-1], tuple(reversed(vertices)))
        self.assertEqual(ring.reversed(), Ring(reversed(ring)))
        iterator = iter(ring)
        del ring
        self.assertEqual(list(iterator), vertices)
        with self.assertRaises(TypeError):
            Ring([Point(0, 0), (1, 1), Point(0, 1)])

    def test_validation(self):
        a, b, c, d = rectangle(0, 0, 1, 1)
        for vertices in ([], [a, b, a], [a, b, c, b], [a, b, c, c]):
            with self.assertRaises(ValueError):
                Ring(vertices)
        bow_tie = Ring([a, c, b, d])
        with self.assertRaisesRegex(ValueError, "cross"):
            WGS84.validate(bow_tie)
        with self.assertRaises(ValueError):
            WGS84.area(bow_tie)
        with self.assertRaises(ValueError):
            WGS84.contains(bow_tie, a)
        ring = Ring([a, Point(179.8, 0), c])
        self.assertIsNone(Spheroid.sphere(1).validate(ring))
        with self.assertRaisesRegex(ValueError, "multiple shortest"):
            WGS84.perimeter(ring)

    def test_directed_interior_and_boundary(self):
        ring = rectangle(179, -1, -179, 1)
        reverse = ring.reversed()
        self.assertEqual(WGS84.orientation(ring), "counterclockwise")
        self.assertEqual(WGS84.orientation(reverse), "clockwise")
        self.assertAlmostEqual(WGS84.signed_area(ring), -WGS84.signed_area(reverse))
        self.assertEqual(WGS84.area(ring) + WGS84.area(reverse), WGS84.surface_area)
        self.assertTrue(WGS84.contains(ring, Point(180, 0)))
        self.assertTrue(WGS84.contains(reverse, Point(0, 0)))
        for region in (ring, reverse):
            self.assertFalse(WGS84.contains(region, Point(179, 0)))
            self.assertTrue(WGS84.covers(region, Point(179, 0)))

    def test_boolean_results_are_reusable(self):
        outer = rectangle(-4, -4, 4, 4)
        inner = rectangle(-1, -1, 1, 1)
        hole = WGS84.difference(outer, inner)
        self.assertIsInstance(hole, Region)
        self.assertEqual(len(hole.rings), 2)
        self.assertFalse(WGS84.contains(hole, Point(0, 0)))
        self.assertTrue(WGS84.contains(hole, Point(2, 2)))
        self.assertTrue(WGS84.covers(hole, inner[0]))
        self.assertEqual(WGS84.area(WGS84.union(hole, inner)), WGS84.area(outer))
        empty = WGS84.intersection(hole, inner)
        self.assertTrue(empty.is_empty)
        self.assertFalse(empty)
        self.assertEqual(WGS84.area(empty), 0)
        full = WGS84.union(outer, outer.reversed())
        self.assertTrue(full.is_full)
        self.assertTrue(full)
        self.assertEqual(full.rings, ())
        self.assertEqual(WGS84.area(full), WGS84.surface_area)
        self.assertTrue(WGS84.symmetric_difference(hole, hole).is_empty)

    def test_buffers(self):
        origin = Point(179, 0)
        disc = WGS84.buffer(origin, 500, segments=32)
        self.assertIsInstance(disc, Ring)
        self.assertEqual(len(disc), 32)
        self.assertTrue(WGS84.contains(disc, origin))
        for vertex in disc:
            self.assertAlmostEqual(WGS84.distance(origin, vertex), 500)
        path = LineString([origin, Point(-179, 0)])
        corridor = WGS84.buffer(path, 1000)
        self.assertIsInstance(corridor, Ring)
        self.assertTrue(WGS84.contains(corridor, Point(180, 0)))
        closed = LineString([*disc, disc[0]])
        annulus = WGS84.buffer(closed, 50, segments=12)
        self.assertIsInstance(annulus, Region)
        self.assertFalse(WGS84.contains(annulus, origin))
        for radius in (0, -1, math.nan, math.inf):
            with self.assertRaises(ValueError):
                WGS84.buffer(origin, radius)
        with self.assertRaises(ValueError):
            WGS84.buffer(origin, 1, segments=3)

    def test_line_overlap(self):
        path = LineString([Point(0, 0), Point(3, 0)])
        other = LineString([Point(2, 0), Point(1, 0)])
        self.assertTrue(WGS84.overlaps(path, other))
        self.assertEqual(WGS84.overlap(path, other), [LineString(reversed(other))])
        crossing = LineString([Point(2, -1), Point(2, 1)])
        self.assertFalse(WGS84.overlaps(path, crossing))
        self.assertEqual(WGS84.overlap(path, crossing), [])
