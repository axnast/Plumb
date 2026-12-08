//! Plumb geometry: curves, surfaces, intersections and tessellation.
//!
//! Phase 2 provides line/circle/ellipse curves, plane/cylinder/cone/sphere/torus
//! surfaces, and the generic residual-controlled marching intersector that
//! serves as the permanent fallback for any surface pair (ADR-0011).

#![forbid(unsafe_code)]

pub mod circle;
pub mod cone;
pub mod curve;
pub mod cylinder;
pub mod ellipse;
pub mod intersect;
pub mod line;
pub mod mesh;
pub mod plane;
pub mod sphere;
pub mod surface;
pub mod torus;

pub use circle::Circle;
pub use cone::Cone;
pub use curve::Curve;
pub use cylinder::Cylinder;
pub use ellipse::Ellipse;
pub use intersect::{IntersectionBranch, MarchSettings, SurfaceIntersection, intersect_surfaces};
pub use line::Line;
pub use mesh::{CurveSamples, Mesh, MeshError, SurfacePatch};
pub use plane::Plane;
pub use sphere::Sphere;
pub use surface::Surface;
pub use torus::Torus;

pub use plumb_math as math;
