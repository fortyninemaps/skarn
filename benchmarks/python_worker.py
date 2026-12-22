"""Run under -S with just one extracted release wheel on PYTHONPATH."""

import gc
import operator
import os
import sys
from time import perf_counter_ns

from skarn import LineString, Point, Region, Ring, Spheroid


def prepare(line):
    op, shape, left, right, params = line.rstrip("\n").split("\t")

    def numbers(text):
        return tuple(map(float, text.split()))

    def points(text):
        coords = iter(numbers(text))
        return [Point(x, next(coords)) for x in coords]

    args = numbers(shape)
    if os.environ.get("SKARN_BENCH_SIDE") in ("legacy", "initial"):
        args = args[:2]
    s = Spheroid(*args)
    a, b = points(left), points(right)
    if op == "spheroid":
        return s, Spheroid, args
    if op == "point":
        return s, Point, numbers(left)
    if op in ("ring", "line_string"):
        return s, Ring if op == "ring" else LineString, (a,)
    if op == "reversed":
        return s, Ring(a).reversed, ()
    if op == "surface_area":
        return s, operator.attrgetter("surface_area"), (s,)
    if op in ("buffer_point", "buffer_line"):
        radius, segments = params.split()
        geometry = a[0] if op == "buffer_point" else LineString(a)
        return s, s.buffer, (geometry, float(radius), int(segments))

    fn = getattr(s, op)
    if op == "length":
        args = (LineString(a),)
    elif op in ("overlap", "overlaps"):
        args = (LineString(a), LineString(b))
    elif op in ("contains", "covers"):
        args = (Ring(a), b[0])
    elif op in ("union", "difference", "intersection", "symmetric_difference"):
        args = (Ring(a), Ring(b))
    elif op == "area" and b:
        args = (s.difference(Ring(a), Ring(b)),)
    elif op in ("area", "signed_area", "perimeter", "validate", "orientation"):
        args = (Ring(a),)
    else:
        args = (*a, *numbers(params))
    return s, fn, args


def error(exc):
    return {"InsufficientPrecisionError": "precision",
            "AmbiguousGeodesicError": "ambiguous"}.get(type(exc).__name__, f"error:{exc}")


def describe(op, s, value):
    if op == "validate" and value is None:
        return "valid"
    if isinstance(value, Spheroid):
        value = value.equatorial_radius, value.flattening
    if isinstance(value, Point):
        value = value.longitude, value.latitude
    if isinstance(value, tuple):
        return ",".join(str(x) if x is not None else "NaN" for x in value)
    if op in ("line_string", "ring", "reversed"):
        return str(len(value))
    if isinstance(value, (Ring, Region)):
        if isinstance(value, Region):
            if value.is_full:
                return "full"
            if value.is_empty:
                return "empty"
            rings = value.rings
        else:
            rings = (value,)
        return f"{len(rings)},{sum(map(len, rings))},{s.area(value)}"
    if op == "overlap":
        def length(line):
            d = s.length(line)
            if os.environ.get("SKARN_BENCH_SIDE") == "current":
                return s.length(line, max_error=12 * sys.float_info.epsilon * d)
            return d

        return f"{len(value)},{sum(map(length, value))}"
    return str(value).lower()


def measure(line, samples, target_ns):
    try:
        s, fn, args = prepare(line)
    except ValueError as exc:
        return f"setup:{error(exc)}\t0\t"

    try:
        value = fn(*args)
    except ValueError as exc:
        signature = error(exc)

        def elapsed(n):
            start = perf_counter_ns()
            for _ in range(n):
                try:
                    fn(*args)
                except ValueError:
                    pass
            return perf_counter_ns() - start
    else:
        try:
            signature = describe(line.partition("\t")[0], s, value)
        except ValueError as exc:
            signature = f"summary:{error(exc)}"
        del value

        def elapsed(n):
            start = perf_counter_ns()
            for _ in range(n):
                fn(*args)
            return perf_counter_ns() - start

    if not samples:
        return f"{signature}\t0\t"
    n = 1
    while elapsed(n) < target_ns and n < 1 << 22:
        n *= 2
    data = " ".join(str(elapsed(n)) for _ in range(samples))
    return f"{signature}\t{n}\t{data}"


if __name__ == "__main__":
    gc.disable()
    samples, target_ns = map(int, sys.argv[1:])
    for line in sys.stdin:
        print(measure(line, samples, target_ns), flush=True)
