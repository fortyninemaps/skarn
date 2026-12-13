"""Geodesic operations on spheroids."""

from ._skarn import (
    AmbiguousGeodesicError,
    InsufficientPrecisionError,
    WGS84,
    LineString,
    Point,
    Region,
    Ring,
    Spheroid,
)

__all__ = [
    "AmbiguousGeodesicError",
    "InsufficientPrecisionError",
    "WGS84",
    "LineString",
    "Point",
    "Region",
    "Ring",
    "Spheroid",
]
