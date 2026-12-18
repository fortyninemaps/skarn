# Accurate and fast geometry on a spheroid

Skarn is a Rust library (with Python bindings) for measuring paths and areas on
curved surfaces. It aims to rigorously and quickly compute results within
configurable error tolerances.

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
