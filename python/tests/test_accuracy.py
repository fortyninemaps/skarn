import math
import unittest

from skarn import (
    AmbiguousGeodesicError,
    InsufficientPrecisionError,
    LineString,
    Point,
    Ring,
    Spheroid,
    WGS84,
)


class AccuracyTests(unittest.TestCase):
    def setUp(self):
        self.s = Spheroid.sphere(1, 0.001)
        self.a, self.b = Point(0, 0), Point(90, 0)
        self.route = LineString([self.a, self.b, self.a])
        self.octant = Ring([self.a, self.b, Point(0, 90)])

    def test_custom_spheroids_require_a_valid_default_linear_error(self):
        for constructor, args in ((Spheroid, (1, 0.02)), (Spheroid.sphere, (1,))):
            with self.assertRaises(TypeError):
                constructor(*args)
            with self.assertRaises(TypeError):
                constructor(*args, None)
            for error in (0, -0.0, -1, math.inf, -math.inf, math.nan):
                with self.assertRaisesRegex(ValueError, "positive and finite"):
                    constructor(*args, default_linear_error=error)

    def test_measurement_overrides_leave_the_spheroid_default_unchanged(self):
        a, b = self.a, Point(10, 10)
        for s in (Spheroid.sphere(1, default_linear_error=1e-20), Spheroid(1, 0.02, 1e-20)):
            other = Spheroid(1, s.flattening, 0.01)
            self.assertEqual(s.default_linear_error, 1e-20)
            with self.assertRaises(AttributeError):
                s.default_linear_error = 0.01
            for name, args in (
                ("distance", (a, b)), ("bearing", (a, b)), ("inverse", (a, b)),
                ("walk", (a, 50, 0.2)), ("length", (self.route,)), ("perimeter", (self.octant,)),
            ):
                with self.subTest(s=s, method=name):
                    measure = getattr(s, name)
                    with self.assertRaises(InsufficientPrecisionError):
                        measure(*args)
                    self.assertEqual(measure(*args, max_error=0.01), getattr(other, name)(*args))
                    with self.assertRaises(InsufficientPrecisionError):
                        measure(*args, max_error=None)
            self.assertEqual(s.area(self.octant), other.area(self.octant))

    def test_goals_are_optional_validated_keywords(self):
        s, a, b, ring = self.s, self.a, self.b, self.octant
        for method, args in [
            (s.distance, (a, b)),
            (s.length, (self.route,)),
            (s.perimeter, (ring,)),
            (s.area, (ring,)),
            (s.signed_area, (ring,)),
            (s.walk, (a, 90, 1)),
            (s.bearing, (a, b)),
            (s.inverse, (a, b)),
        ]:
            with self.subTest(method=method):
                self.assertEqual(method(*args), method(*args, max_error=None))
                with self.assertRaises(TypeError):
                    method(*args, 1)
                for error in (0, -0.0, -1, math.inf, -math.inf, math.nan):
                    with self.assertRaisesRegex(ValueError, "positive and finite"):
                        method(*args, max_error=error)

        with self.assertRaises(ValueError):
            s.inverse(a, a, max_error=0)
        with self.assertRaises(ValueError):
            s.walk(a, 90, 0, max_error=0)

    def test_default_linear_error_is_in_radius_units(self):
        a, b = self.a, self.b
        for radius in (1, 6378.137, 6378137, 2**43):
            s = Spheroid.sphere(radius, 0.001)
            self.assertEqual(s.inverse(a, b), s.inverse(a, b, max_error=0.001))
        # Rounding the quarter circumference now costs more than 0.001.
        s = Spheroid.sphere(2**44, 0.001)
        for limit in (None, 0.001):
            with self.assertRaises(InsufficientPrecisionError):
                s.inverse(a, b, max_error=limit)
        self.assertEqual(s.inverse(a, b, max_error=0.002), (math.pi * 2**43, 90))

    def test_absolute_error_applies_to_the_rounded_total(self):
        s, a, b, ring = self.s, self.a, self.b, self.octant
        self.assertEqual(s.distance(a, b, max_error=7e-17), math.pi / 2)
        self.assertEqual(s.length(self.route, max_error=1.3e-16), math.pi)
        self.assertEqual(s.perimeter(ring, max_error=2e-16), 3 * math.pi / 2)
        self.assertEqual(s.area(ring, max_error=7e-17), math.pi / 2)
        self.assertEqual(s.signed_area(ring.reversed(), max_error=7e-17), -math.pi / 2)
        with self.assertRaises(InsufficientPrecisionError):
            s.distance(a, b, max_error=6e-17)
        with self.assertRaises(InsufficientPrecisionError):
            s.length(self.route, max_error=7e-17)
        with self.assertRaises(InsufficientPrecisionError):
            s.perimeter(ring, max_error=1.8e-16)
        with self.assertRaises(InsufficientPrecisionError):
            s.area(ring, max_error=6e-17)
        with self.assertRaises(InsufficientPrecisionError):
            s.signed_area(ring, max_error=6e-17)

    def test_inverse_shares_one_endpoint_budget_and_preserves_ties(self):
        a, b = Point(0, -90), Point(-(2.0**-47), -80)
        s = self.s
        self.assertEqual(s.bearing(a, b, max_error=2.2e-17), 0)
        self.assertEqual(s.distance(a, b, max_error=2.2e-17), math.pi / 18)
        self.assertEqual(s.inverse(a, b, max_error=2.4e-17), (math.pi / 18, 0))
        with self.assertRaises(InsufficientPrecisionError):
            s.inverse(a, b, max_error=2.2e-17)
        with self.assertRaises(InsufficientPrecisionError):
            s.bearing(a, b, max_error=2.1e-17)
        with self.assertRaises(AmbiguousGeodesicError):
            WGS84.inverse(self.a, Point(179.8, 0), max_error=1)

    def test_walk_checks_endpoint_in_radius_units(self):
        end = self.s.walk(
            self.b, bearing=90, distance=math.pi / 2, max_error=7e-17
        )
        self.assertEqual(end, Point(-180, 0))
        with self.assertRaises(InsufficientPrecisionError):
            self.s.walk(self.b, 90, math.pi / 2, max_error=6e-17)

    def test_error_limits_scale_with_the_result_units(self):
        # Doubling the radius doubles the quarter-circle distance and
        # quadruples the octant area, including their final rounding errors.
        s = Spheroid.sphere(2, 0.001)
        a, b = self.a, self.b
        self.assertEqual(s.distance(a, b, max_error=1.3e-16), math.pi)
        with self.assertRaises(InsufficientPrecisionError):
            s.inverse(a, b, max_error=7e-17)
        self.assertEqual(s.walk(a, 90, math.pi, max_error=1.3e-16), b)
        with self.assertRaises(InsufficientPrecisionError):
            s.walk(a, 90, math.pi, max_error=7e-17)
        self.assertEqual(s.area(self.octant, max_error=2.6e-16), math.tau)
        with self.assertRaises(InsufficientPrecisionError):
            s.area(self.octant, max_error=1.3e-16)

    def test_region_goals_do_not_change_the_spheroid(self):
        outer = Ring([Point(0, 0), Point(4, 0), Point(2, 4)])
        inner = Ring([Point(1.5, 0.5), Point(2.5, 0.5), Point(2, 1)])
        region = WGS84.difference(outer, inner)
        area, perimeter = WGS84.area(region), WGS84.perimeter(region)
        self.assertAlmostEqual(WGS84.area(region, max_error=1), area, delta=1)
        self.assertAlmostEqual(WGS84.perimeter(region, max_error=0.1), perimeter, delta=0.1)
        with self.assertRaises(InsufficientPrecisionError):
            WGS84.area(region, max_error=1e-20)
        with self.assertRaises(InsufficientPrecisionError):
            WGS84.perimeter(region, max_error=1e-20)
        self.assertEqual((WGS84.area(region), WGS84.perimeter(region)), (area, perimeter))
        with self.assertRaises(TypeError):
            WGS84.contains(region, self.a, max_error=1)
