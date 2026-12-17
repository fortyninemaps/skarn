# Geometry on a spheroid

Skarn is a Python and Rust library for measuring paths and areas on
curved surfaces. Start with longitude and latitude in degrees. Choose a
spheroid, such as WGS84 for Earth, and Skarn follows the surface between
your points.

![A globe with two points on the same northern parallel. The shorter arc bends towards the North Pole.](geodesic.svg)

1. [API](api.md)
   API documentation in Python and Rust
2. [Skarn's alpgorithms](algorithms.md)
   Description of the algorithms implemented in Skarn
3. [Precision and error](precision.md)
   How Skarn tracks numerical precision
4. [Foundations](math.md)
   Underlying geodesic equations Skarn is based on

For installation instructions, see the [Python](../README.md#python)
and [Rust](../README.md#rust) sections of the README.
