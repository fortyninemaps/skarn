use crate::{Error, Point, Spheroid};
use std::ops::Deref;

/// An immutable, ordered sequence of vertices, independent of any spheroid.
/// The last vertex may repeat the first. Self-intersections are allowed.
#[derive(Debug, Clone, PartialEq)]
pub struct LineString(Box<[Point]>);

impl LineString {
    /// Requires at least two points and distinct consecutive positions.
    pub fn new(points: impl Into<Box<[Point]>>) -> Result<Self, Error> {
        let points = points.into();
        if points.len() < 2 {
            return Err(Error::TooFewPoints);
        }
        if points.windows(2).any(|pair| pair[0].same_position(pair[1])) {
            return Err(Error::CoincidentEndpoints);
        }
        Ok(Self(points))
    }
}

impl Deref for LineString {
    type Target = [Point];

    fn deref(&self) -> &[Point] {
        &self.0
    }
}

impl<'a> IntoIterator for &'a LineString {
    type Item = &'a Point;
    type IntoIter = std::slice::Iter<'a, Point>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl IntoIterator for LineString {
    type Item = Point;
    type IntoIter = std::vec::IntoIter<Point>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}

impl Spheroid {
    /// Sum the shortest geodesic lengths of consecutive edges in metres.
    /// An edge without a unique shortest path returns [Error::AmbiguousSegment].
    pub fn length(&self, line: &LineString) -> Result<f64, Error> {
        sum_lengths(
            line.windows(2)
                .map(|pair| self.edge_length(pair[0], pair[1])),
        )
    }
}

// Kahan summation keeps short steps significant on long paths and rings.
pub(crate) fn sum_lengths(
    mut lengths: impl Iterator<Item = Result<f64, Error>>,
) -> Result<f64, Error> {
    let mut correction = 0.0;
    lengths.try_fold(0.0, |sum, length| {
        let step = length? - correction;
        let next = sum + step;
        if !next.is_finite() {
            return Err(Error::LengthOverflow);
        }
        correction = (next - sum) - step;
        Ok(next)
    })
}
