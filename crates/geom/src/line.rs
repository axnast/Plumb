//! Infinite lines.

use plumb_math::{Aabb, Vec3};

use crate::curve::Curve;

/// An infinite line `origin + t * direction`, with a unit direction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line {
    pub origin: Vec3,
    pub direction: Vec3,
}

impl Line {
    /// Returns `None` for a zero or non-finite direction.
    #[must_use]
    pub fn new(origin: Vec3, direction: Vec3) -> Option<Self> {
        Some(Self {
            origin,
            direction: direction.normalized()?,
        })
    }

    #[must_use]
    pub fn project(&self, p: Vec3) -> Vec3 {
        self.origin + self.direction * (p - self.origin).dot(self.direction)
    }
}

impl Curve for Line {
    fn eval(&self, t: f64) -> Vec3 {
        self.origin + self.direction * t
    }

    fn derivative(&self, _t: f64) -> Vec3 {
        self.direction
    }

    fn bounds(&self) -> Option<Aabb> {
        None
    }

    fn closest_point(&self, p: Vec3) -> (f64, f64) {
        let t = (p - self.origin).dot(self.direction);
        (t, self.eval(t).distance(p))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn line_closest_point_is_perpendicular() {
        let line = Line::new(Vec3::new(1.0, 0.0, 0.0), Vec3::X).unwrap();
        let (t, d) = line.closest_point(Vec3::new(4.0, 3.0, 0.0));
        assert!((t - 3.0).abs() < 1e-15);
        assert!((d - 3.0).abs() < 1e-15);
        assert_eq!(line.eval(t), Vec3::new(4.0, 0.0, 0.0));
    }

    #[test]
    fn zero_direction_is_rejected() {
        assert!(Line::new(Vec3::ZERO, Vec3::ZERO).is_none());
    }
}
