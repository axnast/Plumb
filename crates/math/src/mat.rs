//! Small dense matrices. Storage is column-major, matching the graphics
//! conventions used by the viewer.

use std::ops::Mul;

use crate::vec::{Vec3, Vec4};

/// A 3x3 matrix stored as three column vectors.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Mat3 {
    pub cols: [Vec3; 3],
}

impl Mat3 {
    pub const IDENTITY: Self = Self {
        cols: [Vec3::X, Vec3::Y, Vec3::Z],
    };

    pub const ZERO: Self = Self {
        cols: [Vec3::ZERO, Vec3::ZERO, Vec3::ZERO],
    };

    #[must_use]
    pub const fn from_cols(c0: Vec3, c1: Vec3, c2: Vec3) -> Self {
        Self { cols: [c0, c1, c2] }
    }

    #[must_use]
    pub const fn from_rows(r0: Vec3, r1: Vec3, r2: Vec3) -> Self {
        Self {
            cols: [
                Vec3::new(r0.x, r1.x, r2.x),
                Vec3::new(r0.y, r1.y, r2.y),
                Vec3::new(r0.z, r1.z, r2.z),
            ],
        }
    }

    #[must_use]
    pub const fn from_diagonal(d: Vec3) -> Self {
        Self {
            cols: [
                Vec3::new(d.x, 0.0, 0.0),
                Vec3::new(0.0, d.y, 0.0),
                Vec3::new(0.0, 0.0, d.z),
            ],
        }
    }

    #[must_use]
    pub fn transpose(self) -> Self {
        Self::from_rows(self.cols[0], self.cols[1], self.cols[2])
    }

    #[must_use]
    pub fn determinant(self) -> f64 {
        self.cols[0].dot(self.cols[1].cross(self.cols[2]))
    }

    #[must_use]
    pub fn mul_vec(self, v: Vec3) -> Vec3 {
        self.cols[0] * v.x + self.cols[1] * v.y + self.cols[2] * v.z
    }

    #[must_use]
    pub fn inverse(self) -> Option<Self> {
        let [a, b, c] = self.cols;
        let det = a.dot(b.cross(c));
        if det == 0.0 || !det.is_finite() {
            return None;
        }
        let inv_det = 1.0 / det;
        let r0 = b.cross(c) * inv_det;
        let r1 = c.cross(a) * inv_det;
        let r2 = a.cross(b) * inv_det;
        Some(Self::from_rows(r0, r1, r2))
    }

    #[must_use]
    pub fn to_mat4(self) -> Mat4 {
        Mat4 {
            cols: [
                Vec4::new(self.cols[0].x, self.cols[0].y, self.cols[0].z, 0.0),
                Vec4::new(self.cols[1].x, self.cols[1].y, self.cols[1].z, 0.0),
                Vec4::new(self.cols[2].x, self.cols[2].y, self.cols[2].z, 0.0),
                Vec4::new(0.0, 0.0, 0.0, 1.0),
            ],
        }
    }

    #[must_use]
    pub fn is_finite(self) -> bool {
        self.cols.iter().all(|c| c.is_finite())
    }
}

impl Mul for Mat3 {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self::from_cols(
            self.mul_vec(rhs.cols[0]),
            self.mul_vec(rhs.cols[1]),
            self.mul_vec(rhs.cols[2]),
        )
    }
}

impl Mul<Vec3> for Mat3 {
    type Output = Vec3;

    fn mul(self, rhs: Vec3) -> Vec3 {
        self.mul_vec(rhs)
    }
}

/// A 4x4 matrix stored as four column vectors.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Mat4 {
    pub cols: [Vec4; 4],
}

impl Mat4 {
    pub const IDENTITY: Self = Self {
        cols: [
            Vec4::new(1.0, 0.0, 0.0, 0.0),
            Vec4::new(0.0, 1.0, 0.0, 0.0),
            Vec4::new(0.0, 0.0, 1.0, 0.0),
            Vec4::new(0.0, 0.0, 0.0, 1.0),
        ],
    };

    #[must_use]
    pub const fn from_cols(c0: Vec4, c1: Vec4, c2: Vec4, c3: Vec4) -> Self {
        Self {
            cols: [c0, c1, c2, c3],
        }
    }

    #[must_use]
    pub fn mul_vec(self, v: Vec4) -> Vec4 {
        let [c0, c1, c2, c3] = self.cols;
        Vec4::new(
            c0.x * v.x + c1.x * v.y + c2.x * v.z + c3.x * v.w,
            c0.y * v.x + c1.y * v.y + c2.y * v.z + c3.y * v.w,
            c0.z * v.x + c1.z * v.y + c2.z * v.z + c3.z * v.w,
            c0.w * v.x + c1.w * v.y + c2.w * v.z + c3.w * v.w,
        )
    }

    #[must_use]
    pub fn transform_point(self, p: Vec3) -> Vec3 {
        let v = self.mul_vec(Vec4::new(p.x, p.y, p.z, 1.0));
        if v.w != 0.0 && v.w != 1.0 {
            Vec3::new(v.x / v.w, v.y / v.w, v.z / v.w)
        } else {
            Vec3::new(v.x, v.y, v.z)
        }
    }

    #[must_use]
    pub fn transform_vector(self, p: Vec3) -> Vec3 {
        let v = self.mul_vec(Vec4::new(p.x, p.y, p.z, 0.0));
        Vec3::new(v.x, v.y, v.z)
    }

    /// Column-major `f32` array for `three.js` / WebGL.
    #[must_use]
    pub fn to_cols_array(self) -> [f32; 16] {
        let mut out = [0.0f32; 16];
        for (c, col) in self.cols.iter().enumerate() {
            out[c * 4] = col.x as f32;
            out[c * 4 + 1] = col.y as f32;
            out[c * 4 + 2] = col.z as f32;
            out[c * 4 + 3] = col.w as f32;
        }
        out
    }

    #[must_use]
    pub fn is_finite(self) -> bool {
        self.cols.iter().all(|c| c.is_finite())
    }
}

impl Mul for Mat4 {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self::from_cols(
            self.mul_vec(rhs.cols[0]),
            self.mul_vec(rhs.cols[1]),
            self.mul_vec(rhs.cols[2]),
            self.mul_vec(rhs.cols[3]),
        )
    }
}

impl Mul<Vec4> for Mat4 {
    type Output = Vec4;

    fn mul(self, rhs: Vec4) -> Vec4 {
        self.mul_vec(rhs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-12
    }

    #[test]
    fn mat3_identity() {
        let v = Vec3::new(1.0, -2.0, 3.5);
        assert_eq!(Mat3::IDENTITY.mul_vec(v), v);
    }

    #[test]
    fn mat3_inverse_round_trip() {
        let m = Mat3::from_cols(
            Vec3::new(2.0, 1.0, 0.0),
            Vec3::new(-1.0, 3.0, 1.0),
            Vec3::new(0.0, 2.0, 4.0),
        );
        let inv = m.inverse().unwrap();
        let id = m * inv;
        for c in 0..3 {
            for r in 0..3 {
                let expected = if c == r { 1.0 } else { 0.0 };
                assert!(close(id.cols[c][r], expected));
            }
        }
    }

    #[test]
    fn mat3_singular_has_no_inverse() {
        let m = Mat3::from_cols(Vec3::X, Vec3::Y, Vec3::new(1.0, 1.0, 0.0));
        assert!(m.inverse().is_none());
    }

    #[test]
    fn mat4_matches_mat3_on_vectors() {
        let m3 = Mat3::from_cols(Vec3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0), Vec3::Z);
        let m4 = m3.to_mat4();
        let v = Vec3::new(2.0, 3.0, -1.0);
        assert_eq!(m3.mul_vec(v), m4.transform_vector(v));
    }
}
