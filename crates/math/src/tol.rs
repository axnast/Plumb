//! The Plumb tolerance policy.
//!
//! There are exactly **two** geometric tolerances in the kernel: one linear
//! and one angular. Everything else is derived from them. See
//! `docs/TOLERANCE.md` for the normative rules and `docs/DECISIONS.md`
//! (ADR-0004) for why relative scaling is deliberately not used.
//!
//! Predicates never consult these values: exact predicates decide topology,
//! tolerance only classifies input as degenerate and merges output.

use std::f64::consts::PI;

use crate::vec::{Vec2, Vec3};

/// Linear tolerance in model units (millimetres): 1 nanometre.
pub const TOL_LEN: f64 = 1e-6;

/// Angular tolerance in radians, approximately 5.7e-8 degrees.
pub const TOL_ANG: f64 = 1e-9;

/// Hard cap on an entity tolerance after tolerant merging (10x `TOL_LEN`).
pub const TOL_LEN_MAX: f64 = 1e-5;

/// Maximum chord (sagitta) error allowed when tessellating a curve.
pub const TOL_SAGITTA: f64 = TOL_LEN / 4.0;

/// Smallest supported model coordinate magnitude, in millimetres.
pub const TOL_SUPPORTED_MIN: f64 = 1e-3;

/// Largest supported model coordinate magnitude, in millimetres (100 m).
pub const TOL_SUPPORTED_MAX: f64 = 1e7;

/// Classification of a signed distance relative to the linear tolerance.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Classification {
    /// Strictly inside (negative side), beyond tolerance.
    Inside,
    /// Within tolerance of the boundary.
    OnBoundary,
    /// Strictly outside (positive side), beyond tolerance.
    Outside,
}

/// A tolerance pair. Passed explicitly through every operation; there are no
/// global tolerance settings.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Tol {
    pub len: f64,
    pub ang: f64,
}

impl Tol {
    pub const STANDARD: Self = Self {
        len: TOL_LEN,
        ang: TOL_ANG,
    };

    #[must_use]
    pub const fn new(len: f64, ang: f64) -> Self {
        Self { len, ang }
    }

    /// Sine of the angular tolerance, for direction comparisons.
    #[must_use]
    pub fn sin_ang(self) -> f64 {
        self.ang.sin()
    }

    /// Two points are the same point when their distance is at most `len`.
    #[must_use]
    pub fn same_point(self, a: Vec3, b: Vec3) -> bool {
        a.distance_squared(b) <= self.len * self.len
    }

    /// Two 2D points are the same point when their distance is at most `len`.
    #[must_use]
    pub fn same_point_2d(self, a: Vec2, b: Vec2) -> bool {
        a.distance(b) <= self.len
    }

    /// Two directions are the same when they are within the angular tolerance
    /// and point into the same hemisphere. Zero or non-finite vectors never
    /// compare equal.
    #[must_use]
    pub fn same_direction(self, a: Vec3, b: Vec3) -> bool {
        let (Some(a), Some(b)) = (a.normalized(), b.normalized()) else {
            return false;
        };
        let dot = a.dot(b);
        dot > 0.0 && a.cross(b).length() <= self.sin_ang()
    }

    /// Three-way sign with a dead band of `len`. Intended for distances and
    /// coordinate differences, not for exact predicates.
    #[must_use]
    pub fn sign(self, value: f64) -> i8 {
        if value.abs() <= self.len {
            0
        } else if value > 0.0 {
            1
        } else {
            -1
        }
    }

    /// Classify a signed distance.
    #[must_use]
    pub fn classify(self, signed_distance: f64) -> Classification {
        if signed_distance.abs() <= self.len {
            Classification::OnBoundary
        } else if signed_distance < 0.0 {
            Classification::Inside
        } else {
            Classification::Outside
        }
    }

    /// A parameter step corresponding to `len` for a curve/surface whose
    /// derivative magnitude is `derivative_len`. Never use a fixed parametric
    /// epsilon.
    #[must_use]
    pub fn param_step(self, derivative_len: f64) -> f64 {
        if derivative_len > 0.0 && derivative_len.is_finite() {
            self.len / derivative_len
        } else {
            f64::INFINITY
        }
    }

    /// Angular step corresponding to `len` at the given radius.
    #[must_use]
    pub fn angular_step(self, radius: f64) -> f64 {
        if radius > 0.0 && radius.is_finite() {
            (self.len / radius).min(PI)
        } else {
            PI
        }
    }

    /// Maximum tolerated diameter of a merged vertex cluster.
    #[must_use]
    pub fn merge_diameter(self) -> f64 {
        2.0 * self.len
    }
}

impl Default for Tol {
    fn default() -> Self {
        Self::STANDARD
    }
}

/// Absolute difference at most `tol`.
#[must_use]
pub fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

/// Relative difference at most `rel_tol`, falling back to `abs_tol` near zero.
#[must_use]
pub fn approx_eq_rel(a: f64, b: f64, rel_tol: f64, abs_tol: f64) -> bool {
    let diff = (a - b).abs();
    diff <= abs_tol || diff <= rel_tol * a.abs().max(b.abs())
}

/// Distance from `p` to the infinite line through `origin` with unit
/// direction `dir`.
#[must_use]
pub fn point_line_distance(p: Vec3, origin: Vec3, dir: Vec3) -> f64 {
    let Some(dir) = dir.normalized() else {
        return p.distance(origin);
    };
    (p - origin).cross(dir).length()
}

/// True when the two values are within the supported coordinate range.
#[must_use]
pub fn in_supported_range(v: f64) -> bool {
    v.is_finite() && v.abs() <= TOL_SUPPORTED_MAX && (v == 0.0 || v.abs() >= TOL_SUPPORTED_MIN)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn same_point_uses_inclusive_tolerance() {
        let tol = Tol::STANDARD;
        let a = Vec3::ZERO;
        assert!(tol.same_point(a, Vec3::new(TOL_LEN, 0.0, 0.0)));
        assert!(!tol.same_point(a, Vec3::new(TOL_LEN * 2.0, 0.0, 0.0)));
        assert!(tol.same_point(a, Vec3::new(0.0, 0.0, TOL_LEN * 0.5)));
    }

    #[test]
    fn same_direction_rejects_antiparallel_and_zero() {
        let tol = Tol::STANDARD;
        assert!(tol.same_direction(Vec3::X, Vec3::X));
        assert!(!tol.same_direction(Vec3::X, -Vec3::X));
        assert!(!tol.same_direction(Vec3::ZERO, Vec3::X));
        let slightly_tilted = Vec3::new(1.0, TOL_ANG * 0.5, 0.0);
        assert!(tol.same_direction(Vec3::X, slightly_tilted));
        let too_tilted = Vec3::new(1.0, TOL_ANG * 10.0, 0.0);
        assert!(!tol.same_direction(Vec3::X, too_tilted));
    }

    #[test]
    fn sign_has_a_dead_band() {
        let tol = Tol::STANDARD;
        assert_eq!(tol.sign(TOL_LEN), 0);
        assert_eq!(tol.sign(TOL_LEN * 0.5), 0);
        assert_eq!(tol.sign(TOL_LEN * 2.0), 1);
        assert_eq!(tol.sign(-TOL_LEN * 2.0), -1);
    }

    #[test]
    fn classify_signed_distance() {
        let tol = Tol::STANDARD;
        assert_eq!(tol.classify(0.0), Classification::OnBoundary);
        assert_eq!(tol.classify(-TOL_LEN * 0.5), Classification::OnBoundary);
        assert_eq!(tol.classify(-TOL_LEN * 2.0), Classification::Inside);
        assert_eq!(tol.classify(TOL_LEN * 2.0), Classification::Outside);
    }

    #[test]
    fn parameter_steps_are_derived_not_fixed() {
        let tol = Tol::STANDARD;
        assert!(approx_eq(tol.param_step(2.0), TOL_LEN / 2.0, f64::EPSILON));
        assert!(tol.param_step(0.0).is_infinite());
        assert!(approx_eq(tol.angular_step(1000.0), TOL_LEN / 1000.0, 1e-18));
    }

    #[test]
    fn point_line_distance_is_perpendicular() {
        let d = point_line_distance(Vec3::new(0.0, 3.0, 0.0), Vec3::ZERO, Vec3::X);
        assert!(approx_eq(d, 3.0, 1e-15));
    }
}
