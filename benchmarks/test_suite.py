"""Exercise the corpus and report rules without building extension modules."""

import math
import unittest

from cases import PROFILES, Case, cases, edge_cases
from report import Measurement, diagnostics, record, status, tables


class BenchmarkTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = {c.key: c for c in cases()}

    def test_complete_matrix_and_unambiguous_inputs(self):
        ops = set("""
            distance bearing inverse walk length point_on_segment segments_intersect
            overlaps overlap validate orientation signed_area area perimeter contains
            covers union intersection difference symmetric_difference buffer_point
            buffer_line point line_string ring reversed
        """.split())
        self.assertEqual(len(self.cases), len(list(cases())))
        for name in PROFILES:
            self.assertEqual({c.op for c in cases() if c.name == name}, ops)
        for op in ops | {"spheroid", "surface_area"}:
            self.assertEqual({c.scale for c in cases() if c.op == op}, {"small", "normal", "large"})
        for case in cases():
            self.assertEqual(len(case.wire().split("\t")), 5)

    def test_edge_sweep_includes_all_original_measurements(self):
        edges = {c.key: c for c in edge_cases()}
        self.assertEqual(len(edges), len(list(edge_cases())))
        for c in self.cases.values():
            if c.op in ("length", "perimeter"):
                self.assertEqual(c, edges[c.key])
        for n in (4, 16, 64, 256, 1024):
            for op in ("length", "perimeter"):
                self.assertEqual(len(edges[f"{op}/n{n}"].a), n)

    def test_linear_checks_apply_one_limit_per_result(self):
        case = self.cases["inverse/regional"]
        length, az = case.expected
        distance = str(length + 0.0008)
        bearing = str(az + math.degrees(0.0008 / length))
        self.assertEqual(status(self.cases["distance/regional"], distance, True), "ok")
        self.assertEqual(status(self.cases["bearing/regional"], bearing, True), "ok")
        self.assertEqual(status(case, f"{distance},{bearing}", True), "different")
        self.assertEqual(status(case, f"{distance},{az}", True), "ok")
        self.assertEqual(status(self.cases["distance/floor"], "0", True), "different")
        self.assertEqual(status(self.cases["bearing/cm"], "360", True), "different")

    def test_linear_checks_use_the_same_default_at_different_radii(self):
        for radius in (1., 1e8):
            case = Case("normal", "arc", "distance", shape=(radius, 0.), expected=1.)
            self.assertEqual(status(case, "1.0008", True), "ok")
            self.assertEqual(status(case, "1.0012", True), "different")

    def test_custom_limit_reaches_the_workers_and_the_result_check(self):
        case = Case("normal", "arc", "distance", expected=100., default_linear_error=10.)
        self.assertEqual(float(case.wire().split("\t")[1].split()[2]), 10.)
        self.assertEqual(status(case, "109", True), "ok")
        self.assertEqual(status(case, "111", True), "different")

    def test_tiny_reference_cannot_be_replaced_with_zero(self):
        case = self.cases["area/resolved"]
        for value in ("0", "nan", "inf", "precision"):
            self.assertNotEqual(status(case, value, True), "ok")
        self.assertEqual(status(case, str(case.expected), True), "ok")

    def test_formerly_exhausted_area_requires_the_reference_on_current_skarn(self):
        case = self.cases["area/exhausted"]
        self.assertEqual(status(case, "precision", True, previous=True), "expected_error")
        self.assertEqual(status(case, str(case.expected), True), "ok")
        for value in ("precision", "0", "6.1e-21"):
            self.assertNotEqual(status(case, value, True), "ok")

    def test_error_paths_and_different_results_never_get_a_ratio(self):
        for key, a, b in [
            ("bearing/tie", "ambiguous", "19.3"),
            ("area/exhausted", "precision", "precision"),
            ("area/polar_band", "0.3235444522288977", "0.34375"),
            ("validate/floor", "valid", "error:invalid"),
            ("overlap/floor", "1,5e-8", "1,1e-7"),
            ("union/metres", "1,8,212.2", "1,7,212.2"),
        ]:
            with self.subTest(key=key):
                data = {(key, "python", "current"): Measurement(a, 1, (100,)),
                        (key, "python", "legacy"): Measurement(b, 1, (50,))}
                row = record(self.cases[key], "python", ("current", "legacy"), data)
                self.assertNotIn("ratio", row)

    def test_per_call_statistics_and_sign_of_ratio(self):
        key = "contains/regional"
        data = {(key, "python", "current"): Measurement.parse("true\t4\t440 400 360\n"),
                (key, "python", "legacy"): Measurement("true", 8, (400, 400, 400))}
        row = record(self.cases[key], "python", ("current", "legacy"), data)
        self.assertEqual(row["current_ns"], 100)
        self.assertEqual(row["current_calls_per_s"], 10_000_000)
        self.assertEqual(row["current_mad_pct"], 10)
        self.assertEqual(row["ratio"], 2)

    def test_initial_speedup_is_separate_from_legacy_comparison(self):
        key = "contains/regional"
        sides = ("current", "legacy", "initial")
        data = {(key, "python", side): Measurement("true", 1, (ns,))
                for side, ns in zip(sides, [100, 50, 300])}
        row = record(self.cases[key], "python", sides, data)
        self.assertEqual(row["speedup"], 3)
        self.assertEqual(row["ratio"], 2)
        self.assertIn("(3.00×)", tables([row], speedups=True))
        self.assertIn("(2.00×)", tables([row]))
        data[key, "python", "initial"] = Measurement("false", 1, (300,))
        row = record(self.cases[key], "python", sides, data)
        self.assertNotIn("speedup", row)
        self.assertEqual(row["ratio"], 2)

    def test_native_geometry_summaries_use_the_stricter_numeric_check(self):
        key = "union/metres"
        sides = ("current", "legacy", "initial")
        data = {(key, "python", side): Measurement(signature, 1, (200,))
                for side, signature in zip(sides, ["1,8,210", "1,8,210.000001", "1,8,210.000001"])}
        row = record(self.cases[key], "python", sides, data)
        self.assertEqual(row["comparison"], "matched")
        self.assertEqual(row["initial_comparison"], "different")
        self.assertNotIn("speedup", row)

    def test_retries_count_solves_once_even_across_multiple_tiers(self):
        counts = diagnostics((0, 0, 4, 2, 2, 1, 3, 1, 1), True)
        self.assertEqual(counts["retry_pct"], 75)
        self.assertEqual(counts["local"], 1)
        self.assertEqual(counts["vector"], 1)
        self.assertEqual(diagnostics((0,) * 9, True)["retry_pct"], "")
        with self.assertRaises(ValueError):
            diagnostics((0, 0, 4, 2, 2, 1, 3, 2, 1), True)
        with self.assertRaises(ValueError):
            diagnostics((0, 0, 4, 2, 2, 1, 3, 1, 2), True)


if __name__ == "__main__":
    unittest.main()
