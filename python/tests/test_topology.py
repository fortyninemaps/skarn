import math
import unittest

from skarn import InsufficientPrecisionError, WGS84, LineString, Point, Ring, Spheroid


def box(w, s, e, n):
    return Ring([Point(w, s), Point(e, s), Point(e, n), Point(w, n)])


class TopologyTests(unittest.TestCase):
    def test_invalid_components_are_rejected_by_all_consumers(self):
        a = box(-60, 0, 60, 60)
        b = box(-1, 73.9, 1, 75)
        pair = Spheroid.sphere(1, 0.001).union(a, b)
        q = Point(0, 73.905)
        self.assertEqual(len(pair.rings), 2)
        self.assertTrue(Spheroid.sphere(6378137, 0.001).contains(pair, q))
        for method, args in [
            (WGS84.contains, (pair, q)),
            (WGS84.covers, (pair, q)),
            (WGS84.area, (pair,)),
            (WGS84.perimeter, (pair,)),
            (WGS84.union, (a, pair)),
            (WGS84.intersection, (pair, b)),
        ]:
            with self.subTest(method=method), self.assertRaisesRegex(ValueError, "region"):
                method(*args)

    def test_near_antipodes_keep_distinct_paths(self):
        p, q = Point(0, 0), Point(90, 0)
        a, b = Point(179.9, 1e-13), Point(179.9, -1e-13)
        self.assertFalse(WGS84.overlaps(LineString([p, a]), LineString([p, b])))
        x, y = Ring([p, a, q]), Ring([p, b, q])
        for u, v in [(x, y), (y, x)]:
            self.assertEqual(WGS84.area(WGS84.intersection(u, v)), WGS84.area(y))
            self.assertGreater(WGS84.area(WGS84.symmetric_difference(u, v)), 0)

    def test_contact_tolerance_does_not_define_overlap(self):
        a, b = Point(0, 0), Point(80, 0)
        for gap, expected in [(7e-13, True), (9e-13, False)]:
            c, d = Point(60, gap), Point(60, 1)
            for x, y in [(a, b), (b, a)]:
                self.assertEqual(WGS84.point_on_segment(c, x, y), expected)
                for u, v in [(c, d), (d, c)]:
                    self.assertEqual(WGS84.segments_intersect(x, y, u, v), expected)
                    self.assertEqual(WGS84.segments_intersect(u, v, x, y), expected)
        short = LineString([a, Point(1e-13, 0)])
        reverse = LineString([short[1], Point(5e-14, 0), a])
        self.assertTrue(WGS84.overlaps(short, reverse))
        self.assertEqual(WGS84.overlap(short, reverse), [short])
        sphere = Spheroid.sphere(1, 0.001)
        u, v = Point(1e-20, 10), Point(180, -10)
        for x, y in [(u, v), (v, u)]:
            self.assertFalse(sphere.point_on_segment(Point(0, 90), x, y))

    def test_crossing_rounding_preserves_meridians_or_reports_precision(self):
        d = 1e-26
        sliver = WGS84.intersection(box(-1, -1, 2 * d, 1), box(d, -2, 2, 2))
        self.assertEqual(WGS84.area(sliver), WGS84.area(box(d, -1, 2 * d, 1)))
        sphere = Spheroid.sphere(1, 0.001)
        a = Ring([Point(10, 45), Point(2, 45.35027520853276), Point(0, 45)])
        b = Ring([Point(0, 45), Point(6, 40), Point(22, 43.829598944789744)])
        for u, v in [(a, b), (b, a)]:
            with self.assertRaises(InsufficientPrecisionError):
                sphere.intersection(u, v)

    def test_retraced_buffers_and_shortest_offset_limit(self):
        a, b = Point(1, 2), Point(2, 3)
        single = WGS84.buffer(LineString([a, b]), 63781.37, 8)
        repeated = WGS84.buffer(LineString([a, b, a]), 63781.37, 8)
        self.assertEqual(single, repeated)
        with self.assertRaisesRegex(ValueError, "shortest"):
            Spheroid.sphere(1, 0.001).buffer(Point(0, 0), math.pi + 3e-15, 8)
