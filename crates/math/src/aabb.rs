//! Axis-aligned bounding boxes.

use crate::transform::Transform;
use crate::vec::Vec3;

/// An axis-aligned bounding box. The empty box has `min > max` on every axis.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Aabb {
    pub min: Vec3,
    pub max: Vec3,
}

impl Aabb {
    pub const EMPTY: Self = Self {
        min: Vec3::splat(f64::INFINITY),
        max: Vec3::splat(f64::NEG_INFINITY),
    };

    #[must_use]
    pub const fn new(min: Vec3, max: Vec3) -> Self {
        Self { min, max }
    }

    #[must_use]
    pub const fn from_point(p: Vec3) -> Self {
        Self { min: p, max: p }
    }

    #[must_use]
    pub fn from_points(points: impl IntoIterator<Item = Vec3>) -> Self {
        let mut bb = Self::EMPTY;
        for p in points {
            bb.expand(p);
        }
        bb
    }

    #[must_use]
    pub fn is_empty(self) -> bool {
        self.min.x > self.max.x || self.min.y > self.max.y || self.min.z > self.max.z
    }

    #[must_use]
    pub fn is_finite(self) -> bool {
        self.min.is_finite() && self.max.is_finite()
    }

    pub fn expand(&mut self, p: Vec3) {
        self.min = self.min.min(p);
        self.max = self.max.max(p);
    }

    #[must_use]
    pub fn union(self, other: Self) -> Self {
        if self.is_empty() {
            return other;
        }
        if other.is_empty() {
            return self;
        }
        Self {
            min: self.min.min(other.min),
            max: self.max.max(other.max),
        }
    }

    #[must_use]
    pub fn contains_point(self, p: Vec3) -> bool {
        p.x >= self.min.x
            && p.x <= self.max.x
            && p.y >= self.min.y
            && p.y <= self.max.y
            && p.z >= self.min.z
            && p.z <= self.max.z
    }

    /// Box overlap, inclusive of touching boundaries.
    #[must_use]
    pub fn intersects(self, other: Self) -> bool {
        !self.is_empty()
            && !other.is_empty()
            && self.min.x <= other.max.x
            && self.max.x >= other.min.x
            && self.min.y <= other.max.y
            && self.max.y >= other.min.y
            && self.min.z <= other.max.z
            && self.max.z >= other.min.z
    }

    #[must_use]
    pub fn center(self) -> Vec3 {
        (self.min + self.max) * 0.5
    }

    #[must_use]
    pub fn size(self) -> Vec3 {
        if self.is_empty() {
            Vec3::ZERO
        } else {
            self.max - self.min
        }
    }

    #[must_use]
    pub fn diagonal(self) -> f64 {
        self.size().length()
    }

    /// The eight corners of the box.
    #[must_use]
    pub fn corners(self) -> [Vec3; 8] {
        [
            Vec3::new(self.min.x, self.min.y, self.min.z),
            Vec3::new(self.max.x, self.min.y, self.min.z),
            Vec3::new(self.min.x, self.max.y, self.min.z),
            Vec3::new(self.max.x, self.max.y, self.min.z),
            Vec3::new(self.min.x, self.min.y, self.max.z),
            Vec3::new(self.max.x, self.min.y, self.max.z),
            Vec3::new(self.min.x, self.max.y, self.max.z),
            Vec3::new(self.max.x, self.max.y, self.max.z),
        ]
    }

    /// Conservative bound of the transformed box.
    #[must_use]
    pub fn transformed(self, t: Transform) -> Self {
        if self.is_empty() {
            return self;
        }
        Self::from_points(self.corners().iter().map(|&p| t.apply_point(p)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_is_empty() {
        assert!(Aabb::EMPTY.is_empty());
        let bb = Aabb::from_point(Vec3::new(1.0, 2.0, 3.0));
        assert!(!bb.is_empty());
        assert_eq!(bb.min, bb.max);
    }

    #[test]
    fn union_and_contains() {
        let a = Aabb::new(Vec3::ZERO, Vec3::splat(1.0));
        let b = Aabb::new(Vec3::splat(2.0), Vec3::splat(4.0));
        let u = a.union(b);
        assert!(u.contains_point(Vec3::new(3.0, 3.0, 3.0)));
        assert!(u.contains_point(Vec3::new(0.5, 0.5, 0.5)));
        assert!(!u.contains_point(Vec3::new(5.0, 0.0, 0.0)));
    }

    #[test]
    fn overlap_is_inclusive() {
        let a = Aabb::new(Vec3::ZERO, Vec3::splat(1.0));
        let b = Aabb::new(Vec3::splat(1.0), Vec3::splat(2.0));
        assert!(a.intersects(b));
    }

    #[test]
    fn transform_expands_bound() {
        let bb = Aabb::new(Vec3::ZERO, Vec3::splat(1.0));
        let t = Transform::from_rotation(crate::quat::Quat::from_rotation_z(
            std::f64::consts::FRAC_PI_4,
        ));
        let moved = bb.transformed(t);
        // The corner (0, 1, 0.5) rotates to (-sqrt(2)/2, sqrt(2)/2, 0.5).
        assert!(moved.contains_point(Vec3::new(
            -std::f64::consts::FRAC_1_SQRT_2,
            std::f64::consts::FRAC_1_SQRT_2,
            0.5
        )));
        assert!(!moved.contains_point(Vec3::new(0.0, std::f64::consts::SQRT_2, 0.5)));
    }
}
