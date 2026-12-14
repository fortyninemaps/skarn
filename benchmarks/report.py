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


def equivalent(op, a, b, *, reference=False):
    """Use the tighter numerical targets for Skarn's reference checks."""
    if len(a) != len(b) or not a:
        return False
    if op in ("point", "spheroid"):
        return a == b
    if op == "walk":
        return all(abs(x - y) <= 1e-13 for x, y in zip(a, b))
    if op in ("inverse", "bearing"):
        if abs(a[-1] - b[-1]) > (1e-13 if reference else 1e-7):
            return False
        a, b = a[:-1], b[:-1]
    # No absolute floor. Returning zero for a tiny positive area is a failure.
    tol = 16 * math.ulp(1.) if reference else 1e-8
    return all(math.isclose(x, y, rel_tol=tol) for x, y in zip(a, b))


def status(case, signature, current):
    expected = case.expected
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
            ok = equivalent(case.op, values, ref, reference=current)
    return "ok" if ok else "different"


def comparison(case, row):
    if row["current_status"] != "ok":
        return row["current_status"]
    if "legacy_status" not in row:
        return "unpaired"
    if row["legacy_status"] != "ok":
        return "legacy_" + row["legacy_status"]
    a, b = row["current_result"], row["legacy_result"]
    if a == b or equivalent(case.op, numbers(a), numbers(b)):
        return "matched"
    return "different"


def diagnostics(data, current):
    if not data:
        return {}
    calls, size, binary, double, wide, extended, retried = data
    counts = {"allocations": calls, "bytes": size}
    if current:
        if not (double <= retried <= binary and extended <= wide <= retried):
            raise ValueError(f"inconsistent retry counts {data}")
        counts.update(solves=binary, double=double, wide=wide, extended=extended,
                      retried=retried, retry_pct=round(100 * retried / binary, 3) if binary else "")
    return counts


def record(case, layer, sides, results):
    row = {"operation": case.op, "case": case.name, "scale": case.scale, "layer": layer}
    for side in sides:
        m = results[case.key, layer, side]
        current = side == "current"
        metrics = m.metrics()
        if layer == "rust":
            probe = results[case.key, "probe", side]
            if probe.signature != m.signature:
                raise ValueError(f"{case.key} {side} changed under instrumentation")
            metrics.update(diagnostics(probe.data, current))
        metrics.update(result=m.signature, status=status(case, m.signature, current))
        row.update({f"{side}_{key}": value for key, value in metrics.items()})

    row["comparison"] = comparison(case, row)
    if row["comparison"] == "matched" and "current_ns" in row:
        row["ratio"] = round(row["current_ns"] / row["legacy_ns"], 4)
    return row


def tables(rows):
    """Show both APIs in the same units. The CSV also includes every batch."""
    def formatted(value):
        digits = max(0, 2 - math.floor(math.log10(value))) if value else 0
        return f"{value:,.{digits}f}"

    def cell(row):
        if not row or not row.get("current_ns"):
            return "—"
        text = formatted(float(row["current_ns"]) / 1000)
        if row.get("ratio"):
            text += f" ({formatted(float(row['ratio']))}×)"
        elif row["current_status"] != "ok":
            text += f" ({row['current_result']})"
        return text

    lines = ["# Median microseconds per call", ""]
    if "legacy_status" in rows[0]:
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
            rows.append(row)

    for layer in ("rust", "python"):
        group = [r for r in rows if r["layer"] == layer]
        passed = sum(r["current_status"] == "ok" for r in group)
        expected = sum(r["current_status"] == "expected_error" for r in group)
        matched = sum(r["comparison"] == "matched" for r in group)
        print(f"{layer}  {passed} successful, {expected} expected errors, {matched} matched pairs")
    if output:
        output.mkdir(parents=True, exist_ok=True)
        keys = list(dict.fromkeys(k for row in rows for k in row))
        with (output / "results.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, keys, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        (output / "run.json").write_text(json.dumps(info, indent=2) + "\n")
        (output / "tables.md").write_text(tables(rows))
        print(f"Wrote {output}")
    for failure in failures:
        print(failure)
    return int(bool(failures))
