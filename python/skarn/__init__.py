"""Geodesic operations on spheroids."""

from ._skarn import (
    AmbiguousGeodesicError,
    InsufficientPrecisionError,
    AIRY1830,
    BESSEL1841,
    CLARKE1866,
    DEFAULT_RELATIVE_AREA_ERROR,
    GRS80,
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
    "AIRY1830",
    "BESSEL1841",
    "CLARKE1866",
    "DEFAULT_RELATIVE_AREA_ERROR",
    "GRS80",
    "WGS84",
    "LineString",
    "Point",
    "Region",
    "Ring",
    "Spheroid",
]
