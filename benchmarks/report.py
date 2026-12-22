"""Validate the untimed summaries before making comparisons."""

import csv
from dataclasses import dataclass
import json
import math
from statistics import median

from cases import PROFILES


@dataclass(frozen=True)
class Measurement:
    signature: str
    loops: int
    data: tuple[int, ...]

    @classmethod
    def parse(cls, line):
        signature, loops, data = line.rstrip("\n").split("\t")
        return cls(signature, int(loops), tuple(map(int, data.split())))

    def metrics(self):
        if not self.loops:
            return {}
        m = median(self.data)
        return {
            "ns": round(m / self.loops, 3),
            "calls_per_s": round(self.loops * 1e9 / m, 3),
            "mad_pct": round(100 * median(abs(t - m) for t in self.data) / m, 2),
            "loops": self.loops,
            "batches_ns": " ".join(map(str, self.data)),
        }


def numbers(signature):
    try:
        values = tuple(map(float, signature.split(",")))
    except ValueError:
        return ()
    return values if all(map(math.isfinite, values)) else ()


def equivalent(case, a, b, *, reference=False, current=True):
    """Screen rounded measurements against the applicable error model."""
    op = case.op
    if len(a) != len(b) or not a:
        return False
    if op in ("point", "spheroid"):
        return a == b
    if current and op in ("distance", "bearing", "inverse", "walk", "length", "perimeter"):
        radius = case.shape[0]
        # Allow for rounding the independent reference and walk inputs.
        limit = case.default_linear_error + 32 * math.ulp(1.) * radius
        if op == "walk":
            if len(a) != 2 or abs(a[0]) > 180 or abs(a[1]) > 90:
                return False
            lon = math.remainder(a[0] - b[0], 360) * math.cos(math.radians(a[1]))
            return 1.05 * radius * math.radians(abs(lon) + abs(a[1] - b[1])) <= limit
        if op == "bearing":
            a, b = (case.reference_distance, a[0]), (case.reference_distance, b[0])
        if b[0] == 0:
            return a == b
        if a[0] <= 0:
            return False
        radial = abs(a[0] - b[0])
        if op in ("bearing", "inverse"):
            if not 0 <= a[1] < 360:
                return False
            angle = math.radians(math.remainder(a[1] - b[1], 360))
            return math.hypot(radial, max(a[0], b[0]) * angle) <= limit
        return radial <= limit
    if op == "walk":
        return all(abs(x - y) <= 1e-13 for x, y in zip(a, b))
    if op in ("inverse", "bearing"):
        if abs(a[-1] - b[-1]) > (1e-13 if reference else 1e-7):
            return False
        a, b = a[:-1], b[:-1]
    # No absolute floor. Returning zero for a tiny positive area is a failure.
    tol = 16 * math.ulp(1.) if reference else 1e-8
    return all(math.isclose(x, y, rel_tol=tol) for x, y in zip(a, b))


def status(case, signature, current, *, previous=False):
    expected = case.expected
    if previous and case.previous_error and signature == case.previous_error:
        return "expected_error"
    if signature in ("precision", "ambiguous") and expected == signature:
        return "expected_error"
    if signature.startswith(("error:", "setup:", "summary:")):
        return "error"
    if isinstance(expected, (str, bool)):
        ok = signature == str(expected).lower()
    else:
        values = numbers(signature)
        if expected is None:
            ok = len(values) == 1 and values[0] > 0
        elif isinstance(expected, int):
            if case.op in ("line_string", "ring", "reversed"):
                ok = values == (expected,)
            elif case.op == "overlap":
                ok = len(values) == 2 and values[0] == expected and values[1] > 0
            else:
                ok = (len(values) == 3 and values[0] == expected
                      and values[1] >= 3 * expected and values[2] > 0)
        else:
            ref = expected if isinstance(expected, tuple) else (expected,)
            ok = equivalent(case, values, ref, reference=current, current=current and not previous)
    return "ok" if ok else "different"


def comparison(case, row, baseline="legacy"):
    if row["current_status"] != "ok":
        return row["current_status"]
    outcome = row.get(f"{baseline}_status")
    if outcome is None:
        return "unpaired"
    if outcome != "ok":
        return f"{baseline}_{outcome}"
    a, b = row["current_result"], row[f"{baseline}_result"]
    if a == b or equivalent(case, numbers(a), numbers(b), reference=baseline == "initial"):
        return "matched"
    return "different"


def diagnostics(data, current):
    if not data:
        return {}
    calls, size, solves, double, wide, extended, retried, local, vector = data
    counts = {"allocations": calls, "bytes": size}
    if current:
        if not (0 <= vector <= local and double <= retried <= solves - local
                and extended <= wide <= retried):
            raise ValueError(f"inconsistent retry counts {data}")
        counts.update(solves=solves, local=local, vector=vector, double=double,
                      wide=wide, extended=extended,
                      retried=retried, retry_pct=round(100 * retried / solves, 3) if solves else "")
    return counts


def record(case, layer, sides, results):
    row = {"operation": case.op, "case": case.name, "scale": case.scale, "layer": layer}
    for side in sides:
        m = results[case.key, layer, side]
        native = side != "legacy"
        metrics = m.metrics()
        if layer == "rust":
            probe = results[case.key, "probe", side]
            if probe.signature != m.signature:
                raise ValueError(f"{case.key} {side} changed under instrumentation")
            metrics.update(diagnostics(probe.data, native))
        result_status = status(case, m.signature, native, previous=side == "initial")
        metrics.update(result=m.signature, status=result_status)
        row.update({f"{side}_{key}": value for key, value in metrics.items()})

    row["comparison"] = comparison(case, row)
    if row["comparison"] == "matched" and "current_ns" in row:
        row["ratio"] = round(row["current_ns"] / row["legacy_ns"], 4)
    if "initial" in sides:
        row["initial_comparison"] = comparison(case, row, "initial")
        if row["initial_comparison"] == "matched" and "current_ns" in row:
            row["speedup"] = round(row["initial_ns"] / row["current_ns"], 4)
    return row


def tables(rows, *, speedups=False):
    """Show both APIs in the same units. The CSV also includes every batch."""
    def formatted(value):
        digits = max(0, 2 - math.floor(math.log10(value))) if value else 0
        return f"{value:,.{digits}f}"

    def cell(row):
        if not row or not row.get("current_ns"):
            return "—"
        text = formatted(float(row["current_ns"]) / 1000)
        relative = row.get("speedup" if speedups else "ratio")
        if relative:
            text += f" ({formatted(float(relative))}×)"
        elif row["current_status"] != "ok":
            text += f" ({row['current_result']})"
        return text

    lines = ["# Median microseconds per call", ""]
    if speedups:
        lines += [
            "Parentheses show native baseline time divided by current time for matching successes.",
            "A value above 1× means the optimisation reduced latency.",
        ]
    elif "legacy_status" in rows[0]:
        lines += [
            "Parentheses show Skarn time divided by historical time for matching successes.",
            "A value above 1× means Skarn took longer.",
        ]
    lines += ["See [results.csv](results.csv) for results, raw batches, allocations and retries.", ""]
    by_case = {(r["layer"], r["operation"], r["case"]): r for r in rows}
    main = dict.fromkeys(r["operation"] for r in rows if r["case"] in PROFILES)
    extra = dict.fromkeys((r["operation"], r["case"]) for r in rows if r["case"] not in PROFILES)
    for layer in ("rust", "python"):
        if main:
            lines += [
                f"## {layer.title()}", "",
                "| Operation | 121 nm | 12.7 cm | 16 m | 265 km | Near antipodes |",
                "| --- | ---: | ---: | ---: | ---: | ---: |",
            ]
            for op in main:
                times = [cell(by_case.get((layer, op, name))) for name in PROFILES]
                lines.append(f"| `{op}` | " + " | ".join(times) + " |")
            lines.append("")
    if extra:
        lines += ["## Additional cases", "", "| Case | Rust | Python |", "| --- | ---: | ---: |"]
        for op, name in extra:
            times = [cell(by_case[layer, op, name]) for layer in ("rust", "python")]
            lines.append(f"| `{op}/{name}` | " + " | ".join(times) + " |")
    return "\n".join(lines).strip() + "\n"


def report(info, selected, sides, results, output):
    rows = []
    failures = []
    for c in selected:
        rust = results[c.key, "rust", "current"].signature
        python = results[c.key, "python", "current"].signature
        if rust != python and not (numbers(rust) and numbers(rust) == numbers(python)):
            failures.append(f"{c.key} disagrees between Rust ({rust}) and Python ({python})")
        for layer in ("rust", "python"):
            row = record(c, layer, sides, results)
            if row["current_status"] not in ("ok", "expected_error"):
                failures.append(f"{c.key} {layer} expected {c.expected}, got {row['current_result']}")
            improved = (c.previous_error and row.get("initial_result") == c.previous_error
                        and row["current_status"] == "ok")
            if "initial" in sides and not improved and (
                    row["initial_status"] != row["current_status"]
                    or row["initial_comparison"] == "different"):
                failures.append(f"{c.key} {layer} changed from {row['initial_result']} "
                                f"to {row['current_result']}")
            rows.append(row)

    for layer in ("rust", "python"):
        group = [r for r in rows if r["layer"] == layer]
        passed = sum(r["current_status"] == "ok" for r in group)
        expected = sum(r["current_status"] == "expected_error" for r in group)
        matched = sum(r["comparison"] == "matched" for r in group)
        summary = f"{layer}  {passed} successful, {expected} expected errors"
        if "legacy" in sides:
            summary += f", {matched} historical matches"
        if "initial" in sides:
            original = sum(r["initial_comparison"] == "matched" for r in group)
            summary += f", {original} native matches"
        print(summary)
    if output:
        output.mkdir(parents=True, exist_ok=True)
        keys = list(dict.fromkeys(k for row in rows for k in row))
        with (output / "results.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, keys, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        (output / "run.json").write_text(json.dumps(info, indent=2) + "\n")
        (output / "tables.md").write_text(tables(rows))
        if "initial" in sides:
            (output / "speedups.md").write_text(tables(rows, speedups=True))
        print(f"Wrote {output}")
    for failure in failures:
        print(failure)
    return int(bool(failures))
