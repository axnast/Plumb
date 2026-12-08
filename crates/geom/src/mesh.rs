//! Triangle meshes: the exchange format between the kernel and the viewer.

use std::collections::BTreeMap;
use std::fmt;

use plumb_math::{Aabb, Transform, Vec3};

use crate::curve::Curve;
use crate::surface::Surface;

/// A triangle mesh with optional per-vertex normals.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mesh {
    pub positions: Vec<Vec3>,
    pub normals: Vec<Vec3>,
    pub indices: Vec<[u32; 3]>,
}

/// Structural problems found by [`Mesh::validate`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MeshError {
    Empty,
    IndexOutOfBounds { triangle: usize, index: u32 },
    NonFinitePosition { vertex: usize },
    NormalCountMismatch { positions: usize, normals: usize },
    DegenerateTriangle { triangle: usize },
    NotWatertight,
}

impl fmt::Display for MeshError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "mesh has no triangles"),
            Self::IndexOutOfBounds { triangle, index } => {
                write!(
                    f,
                    "triangle {triangle} references vertex {index} out of bounds"
                )
            }
            Self::NonFinitePosition { vertex } => {
                write!(f, "vertex {vertex} has a non-finite position")
            }
            Self::NormalCountMismatch { positions, normals } => write!(
                f,
                "normal count {normals} does not match position count {positions}"
            ),
            Self::DegenerateTriangle { triangle } => {
                write!(f, "triangle {triangle} is degenerate")
            }
            Self::NotWatertight => write!(f, "mesh is not watertight"),
        }
    }
}

impl std::error::Error for MeshError {}

/// Normalise `-0.0` to `0.0` so welded keys agree.
fn canonical_bits(value: f64) -> u64 {
    let value = if value == 0.0 { 0.0 } else { value };
    value.to_bits()
}

impl Mesh {
    #[must_use]
    pub fn new(positions: Vec<Vec3>, indices: Vec<[u32; 3]>) -> Self {
        Self {
            positions,
            normals: Vec::new(),
            indices,
        }
    }

    #[must_use]
    pub fn with_normals(positions: Vec<Vec3>, normals: Vec<Vec3>, indices: Vec<[u32; 3]>) -> Self {
        Self {
            positions,
            normals,
            indices,
        }
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.indices.is_empty()
    }

    #[must_use]
    pub fn triangle_count(&self) -> usize {
        self.indices.len()
    }

    #[must_use]
    pub fn vertex_count(&self) -> usize {
        self.positions.len()
    }

    #[must_use]
    pub fn bounds(&self) -> Option<Aabb> {
        if self.positions.is_empty() {
            None
        } else {
            Some(Aabb::from_points(self.positions.iter().copied()))
        }
    }

    /// Signed volume via the divergence theorem. Positive for a closed mesh
    /// with outward-facing triangles.
    #[must_use]
    pub fn signed_volume(&self) -> f64 {
        let mut volume = 0.0;
        for tri in &self.indices {
            let Some(&a) = self.positions.get(tri[0] as usize) else {
                return f64::NAN;
            };
            let Some(&b) = self.positions.get(tri[1] as usize) else {
                return f64::NAN;
            };
            let Some(&c) = self.positions.get(tri[2] as usize) else {
                return f64::NAN;
            };
            volume += a.dot(b.cross(c));
        }
        volume / 6.0
    }

    /// Every undirected edge is used exactly twice, with opposite orientation.
    ///
    /// Vertices are welded by exact position first, so meshes that duplicate
    /// corners to keep flat normals (like the box primitive) are still
    /// recognised as closed. Welding is by bit identity, not tolerance.
    #[must_use]
    pub fn is_watertight(&self) -> bool {
        if self.indices.is_empty() || self.positions.is_empty() {
            return false;
        }

        let mut weld: BTreeMap<[u64; 3], u32> = BTreeMap::new();
        let mut welded = Vec::with_capacity(self.positions.len());
        for p in &self.positions {
            if !p.is_finite() {
                return false;
            }
            let key = [
                canonical_bits(p.x),
                canonical_bits(p.y),
                canonical_bits(p.z),
            ];
            let next = weld.len() as u32;
            let id = *weld.entry(key).or_insert(next);
            welded.push(id);
        }

        let mut edges: BTreeMap<(u32, u32), (u32, i32)> = BTreeMap::new();
        for tri in &self.indices {
            if tri.iter().any(|&i| i as usize >= self.positions.len()) {
                return false;
            }
            let a = welded[tri[0] as usize];
            let b = welded[tri[1] as usize];
            let c = welded[tri[2] as usize];
            if a == b || b == c || c == a {
                return false;
            }
            for (from, to) in [(a, b), (b, c), (c, a)] {
                let (key, dir) = if from < to {
                    ((from, to), 1)
                } else {
                    ((to, from), -1)
                };
                let entry = edges.entry(key).or_insert((0, 0));
                entry.0 += 1;
                entry.1 += dir;
            }
        }
        edges
            .values()
            .all(|&(count, balance)| count == 2 && balance == 0)
    }

    /// Structural validation. Watertightness is required for solids.
    pub fn validate(&self) -> Result<(), MeshError> {
        if self.indices.is_empty() {
            return Err(MeshError::Empty);
        }
        if !self.normals.is_empty() && self.normals.len() != self.positions.len() {
            return Err(MeshError::NormalCountMismatch {
                positions: self.positions.len(),
                normals: self.normals.len(),
            });
        }
        for (i, p) in self.positions.iter().enumerate() {
            if !p.is_finite() {
                return Err(MeshError::NonFinitePosition { vertex: i });
            }
        }
        for (t, tri) in self.indices.iter().enumerate() {
            for &index in tri {
                if index as usize >= self.positions.len() {
                    return Err(MeshError::IndexOutOfBounds { triangle: t, index });
                }
            }
            let a = self.positions[tri[0] as usize];
            let b = self.positions[tri[1] as usize];
            let c = self.positions[tri[2] as usize];
            if (b - a).cross(c - a).length_squared() == 0.0 {
                return Err(MeshError::DegenerateTriangle { triangle: t });
            }
        }
        if !self.is_watertight() {
            return Err(MeshError::NotWatertight);
        }
        Ok(())
    }

    /// Transform positions and (if present) normals.
    #[must_use]
    pub fn transformed(&self, t: Transform) -> Self {
        let positions = self.positions.iter().map(|&p| t.apply_point(p)).collect();
        let normals = self
            .normals
            .iter()
            .filter_map(|&n| t.rotation.rotate(n).normalized())
            .collect();
        Self {
            positions,
            normals,
            indices: self.indices.clone(),
        }
    }
}

/// A tessellated surface patch. Phase 3 will fill this in with trim-aware
/// triangulation; the viewer only needs a mesh today.
#[derive(Clone, Debug)]
pub struct SurfacePatch<'a, S: Surface> {
    pub surface: &'a S,
    pub u_range: (f64, f64),
    pub v_range: (f64, f64),
}

/// A tessellated curve: adaptive sampling of `curve` over `t_range` until the
/// chord (sagitta) error is at most `max_chord_error`.
#[derive(Clone, Debug)]
pub struct CurveSamples<'a, C: Curve> {
    pub curve: &'a C,
    pub t_range: (f64, f64),
    pub max_chord_error: f64,
}

impl<C: Curve> CurveSamples<'_, C> {
    /// Deepest bisection allowed before accepting a segment.
    const MAX_DEPTH: u32 = 40;

    /// Sample into a polyline, endpoints included.
    #[must_use]
    pub fn polyline(&self) -> Vec<Vec3> {
        let (t0, t1) = self.t_range;
        let (p0, p1) = (self.curve.eval(t0), self.curve.eval(t1));
        let mut out = vec![p0];
        self.subdivide(t0, p0, t1, p1, 0, &mut out);
        out
    }

    fn subdivide(&self, t0: f64, p0: Vec3, t1: f64, p1: Vec3, depth: u32, out: &mut Vec<Vec3>) {
        let tm = 0.5 * (t0 + t1);
        let pm = self.curve.eval(tm);
        let chord = p0.lerp(p1, 0.5);
        if depth >= Self::MAX_DEPTH || pm.distance(chord) <= self.max_chord_error {
            out.push(p1);
            return;
        }
        self.subdivide(t0, p0, tm, pm, depth + 1, out);
        self.subdivide(tm, pm, t1, p1, depth + 1, out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tetrahedron() -> Mesh {
        let positions = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        let indices = vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
        Mesh::new(positions, indices)
    }

    #[test]
    fn tetrahedron_is_watertight_and_has_known_volume() {
        let mesh = tetrahedron();
        assert!(mesh.is_watertight());
        assert!((mesh.signed_volume() - 1.0 / 6.0).abs() < 1e-15);
        assert!(mesh.validate().is_ok());
    }

    #[test]
    fn open_mesh_is_rejected() {
        let mut mesh = tetrahedron();
        mesh.indices.pop();
        assert!(!mesh.is_watertight());
        assert_eq!(mesh.validate(), Err(MeshError::NotWatertight));
    }

    #[test]
    fn inverted_triangle_breaks_watertightness() {
        let mut mesh = tetrahedron();
        mesh.indices[0] = [0, 1, 2];
        assert!(!mesh.is_watertight());
    }

    #[test]
    fn bounds_are_exact() {
        let bounds = tetrahedron().bounds().unwrap();
        assert_eq!(bounds.min, Vec3::ZERO);
        assert_eq!(bounds.max, Vec3::splat(1.0));
    }

    #[test]
    fn curve_sampling_respects_the_chord_error() {
        use crate::circle::Circle;
        use std::f64::consts::TAU;

        let circle = Circle::new(Vec3::ZERO, Vec3::Z, 1.0).unwrap();
        let samples = CurveSamples {
            curve: &circle,
            t_range: (0.0, TAU),
            max_chord_error: 0.01,
        };
        let polyline = samples.polyline();
        assert!(polyline.len() > 8);
        for window in polyline.windows(2) {
            let midpoint = window[0].lerp(window[1], 0.5);
            // The chord midpoint of a unit circle is at most the sagitta away.
            let sagitta = 1.0 - midpoint.length();
            assert!(sagitta <= 0.01 + 1e-12, "{sagitta}");
        }
        for p in &polyline {
            assert!((p.length() - 1.0).abs() < 1e-12);
        }
    }
}
