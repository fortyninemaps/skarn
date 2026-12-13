"""Geodesic operations on spheroids."""

from ._skarn import InsufficientPrecisionError, WGS84, LineString, Point, Region, Ring, Spheroid

__all__ = [
    "InsufficientPrecisionError", "WGS84", "LineString", "Point", "Region", "Ring", "Spheroid",
]
