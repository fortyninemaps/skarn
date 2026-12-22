import math
import struct
import unittest
from pathlib import Path

from skarn import (
    InsufficientPrecisionError,
    WGS84,
    LineString,
    Point,
    Region,
    Ring,
    Spheroid,
)


def rectangle(west, south, east, north):
    return Ring([
        Point(west, south), Point(east, south),
        Point(east, north), Point(west, north),
    ])


class RingTests(unittest.TestCase):
    def test_tiny_geodesic_triangle(self):
        ring = Ring([Point(0, 0), Point(1e-15, 0), Point(0, 1e-15)])
        expected = 6.154536039647434e-21
        self.assertTrue(math.isclose(WGS84.area(ring), expected, rel_tol=3.6e-15))
        self.assertTrue(math.isclose(WGS84.signed_area(ring.reversed()), -expected,
                                     rel_tol=3.6e-15))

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

    def test_frozen_polar_bands_across_the_old_perimeter_cutoff(self):
        # Reconstruct the same binary inputs as tests/support/polar.rs,
        # independently of the current walk and buffer implementations.
        path = Path(__file__).resolve().parents[2] / "tests/fixtures/polar.txt"
        words = iter(
            word for line in path.read_text().splitlines()
            if not line.startswith("#") for word in line.split()
        )

        def number(bits):
            return struct.unpack(">d", struct.pack(">Q", bits))[0]

        def cap():
            latitude = number(int(next(words), 16))
            points = []
            for i in range(256):
                base = -180.0 + i * 360.0 / 256
                (bits,) = struct.unpack(">Q", struct.pack(">d", base))
                points.append(Point(number(bits + int(next(words))), latitude))
            return Ring(points)

        caps = [cap() for _ in range(6)]
        for outer, inner, expected in [
            (0, 1, 0.02512966637992776),
            (2, 3, 0.3235444522288977),
            (2, 4, 0.0258835562014306),
            (2, 5, 0.006470889050734587),
        ]:
            with self.subTest(expected=expected):
                band = WGS84.difference(caps[outer], caps[inner])
                self.assertEqual(len(band.rings), 2)
                self.assertAlmostEqual(WGS84.area(band), expected, delta=1e-14)

    def test_thin_nonpolar_hole_and_its_complement(self):
        d = 2**-37
        outer = rectangle(10, 30, 21, 36)
        inner = rectangle(10 + d, 30 + d, 21 - d, 36 - d)
        for s, expected in [
            (WGS84, 2.5627612791989334),
            (Spheroid(6378137, -0.02, 0.001), 2.6104833270845327),
            (Spheroid(6378137, 0.02, 0.001), 2.5272286173450236),
        ]:
            band = s.difference(outer, inner)
            self.assertAlmostEqual(s.area(band), expected, delta=1e-14)
            rest = s.union(outer.reversed(), inner)
            self.assertAlmostEqual(
                s.area(rest) + s.area(band), s.surface_area, delta=math.ulp(s.surface_area)
            )

    def test_hemisphere_classification_and_signed_area(self):
        almost = Ring([Point(0, 0), Point(120, -5e-14), Point(-120, 0)])
        self.assertEqual(WGS84.orientation(almost), "hemisphere")
        self.assertLess(WGS84.signed_area(almost), 0)
        self.assertGreater(WGS84.signed_area(almost.reversed()), 0)
        sphere = Spheroid.sphere(1, 0.001)
        exact = Ring([Point(0, 20), Point(90, -20), Point(180, 20), Point(-90, -20)])
        rotated = Ring(exact[1:] + exact[:1])
        self.assertEqual(sphere.signed_area(exact), sphere.signed_area(rotated))
        self.assertEqual(sphere.signed_area(exact), -sphere.signed_area(exact.reversed()))

    def test_signed_area_near_a_hemisphere(self):
        sphere = Spheroid.sphere(1, 0.001)
        for sign in (1, -1):
            t = sign * 1e-74
            for vertices in (
                [(0, 0), (120, -sign * 2.0**-248), (-120, 0)],
                [(-120, 0), (0, -sign * 3 * 2.0**-249), (90, 0)],
                [(-120, 0), (0, -t), (120, t), (150, 0)],
                [(-120, 0), (0, -t), (60, 0), (120, t), (150, 0)],
            ):
                for i in range(len(vertices)):
                    ring = Ring(Point(x, y) for x, y in vertices[i:] + vertices[:i])
                    for boundary, direction in ((ring, 1), (ring.reversed(), -1)):
                        self.assertEqual(sphere.orientation(boundary), "hemisphere")
                        self.assertEqual(sphere.area(boundary), math.tau)
                        self.assertEqual(sphere.signed_area(boundary), -direction * sign * math.tau)
                        self.assertEqual(sphere.contains(boundary, Point(0, 90)), direction > 0)

    def test_exact_and_unresolved_halves(self):
        sphere = Spheroid.sphere(1, 0.001)
        equator = Ring([Point(0, 0), Point(120, 0), Point(-120, 0)])
        self.assertEqual(sphere.signed_area(equator), math.tau)
        self.assertEqual(sphere.signed_area(equator.reversed()), -math.tau)
        # Only the low part of each adjacent longitude difference changes.
        tilted = Ring([Point(1e-100, 0), Point(90, 30), Point(180, 0), Point(-90, -30)])
        for boundary in (tilted, tilted.reversed()):
            self.assertEqual(sphere.orientation(boundary), "hemisphere")
            self.assertEqual(sphere.area(boundary), math.tau)
            with self.assertRaisesRegex(InsufficientPrecisionError, "smaller side"):
                sphere.signed_area(boundary)

    def test_area_precision_and_range_errors_leave_orientation_available(self):
        octant = Ring([Point(0, 0), Point(90, 0), Point(0, 90)])
        tiny = Spheroid(1e-158, -0.02, 0.001)
        self.assertEqual(tiny.orientation(octant), "counterclockwise")
        with self.assertRaises(InsufficientPrecisionError):
            tiny.area(octant)
        large = Spheroid(3.757506311014633e153, -0.0198, 0.001)
        with self.assertRaisesRegex(ValueError, "range"):
            _ = large.surface_area
        self.assertTrue(math.isfinite(large.area(octant)))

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
        self.assertIsNone(Spheroid.sphere(1, 0.001).validate(ring))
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
