import math
import unittest

from skarn import WGS84, LineString, Point, Spheroid


class LineStringTests(unittest.TestCase):
    def test_order_indexing_and_slices(self):
        vertices = [Point(0, 0), Point(2, 2), Point(0, 2), Point(2, 0)]
        line = LineString(iter(vertices))
        self.assertEqual(len(line), 4)
        self.assertEqual(line[0], vertices[0])
        self.assertEqual(line[-1], vertices[-1])
        self.assertEqual(line[::-2], tuple(vertices[::-2]))
        self.assertEqual(line[1:1], ())
        self.assertEqual(list(line), vertices)
        self.assertEqual(line, LineString(vertices))
        self.assertNotEqual(line, LineString(reversed(vertices)))
        for index in (4, -5, 10**50, -(10**50)):
            with self.assertRaises(IndexError):
                line[index]

    def test_iterator_owns_a_reference_to_immutable_vertices(self):
        a, b = Point(1, 1), Point(2, 2)
        vertices = [a, b, a]
        line = LineString(vertices)
        vertices.clear()
        with self.assertRaises(TypeError):
            line[0] = b
        iterator = iter(line)
        self.assertEqual(next(iterator), a)
        del line
        self.assertEqual(list(iterator), [b, a])

    def test_index_conversion_errors_are_preserved(self):
        class BadIndex:
            def __index__(self):
                raise OverflowError("custom conversion failed")

        line = LineString([Point(0, 0), Point(1, 0)])
        with self.assertRaisesRegex(OverflowError, "custom conversion failed"):
            line[BadIndex()]

    def test_invalid_vertices(self):
        a = Point(0, 0)
        for points in ([], [a], [a, a], [Point(-180, 0), Point(180, 0)],
                       [Point(20, 90), Point(40, 90)]):
            with self.assertRaises(ValueError):
                LineString(points)
        with self.assertRaises(TypeError):
            LineString([a, (1, 1)])

    def test_lengths_on_different_spheroids(self):
        a, b, c = Point(179, 0), Point(-179, 0), Point(-179, 90)
        line = LineString([a, b, c])
        self.assertAlmostEqual(Spheroid.sphere(1).length(line), math.radians(92))
        self.assertEqual(WGS84.length(line), WGS84.distance(a, b) + WGS84.distance(b, c))

    def test_segment_predicates(self):
        a, b = Point(179, 0), Point(-179, 0)
        c, d = Point(180, -1), Point(180, 1)
        self.assertTrue(WGS84.point_on_segment(Point(180, 0), a, b))
        self.assertFalse(WGS84.point_on_segment(c, a, b))
        self.assertTrue(WGS84.segments_intersect(a, b, c, d))
        self.assertTrue(WGS84.segments_intersect(a, b, b, c))
        self.assertFalse(WGS84.segments_intersect(a, b, c, Point(180, -2)))
        with self.assertRaises(ValueError):
            WGS84.point_on_segment(a, b, b)

    def test_ambiguous_edges_are_checked_on_the_chosen_spheroid(self):
        a, b, c = Point(0, 0), Point(179.8, 0), Point(45, 20)
        line = LineString([c, a, b])
        self.assertGreater(Spheroid.sphere(1).length(line), 0)
        with self.assertRaisesRegex(ValueError, "multiple shortest"):
            WGS84.length(line)
        with self.assertRaisesRegex(ValueError, "multiple shortest"):
            WGS84.segments_intersect(a, c, a, b)
