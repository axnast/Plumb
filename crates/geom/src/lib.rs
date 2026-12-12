//! Plumb geometry: curves, surfaces, intersections and tessellation.
//!
//! Phase 2 provides line/circle/ellipse curves, plane/cylinder/cone/sphere/torus
//! surfaces, and the generic residual-controlled marching intersector that
//! serves as the permanent fallback for any surface pair (ADR-0011).

#![forbid(unsafe_code)]

pub mod circle;
pub mod closed_form;
pub mod cone;
pub mod curve;
pub mod cylinder;
pub mod ellipse;
pub mod intersect;
pub mod line;
pub mod mesh;
pub mod plane;
pub mod polygon;
pub mod sphere;
pub mod surface;
pub mod torus;

pub use circle::Circle;
pub use closed_form::{
    IntersectionSet, line_cone, line_cylinder, line_plane, line_sphere, line_torus, plane_cone,
    plane_cylinder, plane_plane, plane_sphere, plane_torus,
};
pub use cone::Cone;
pub use curve::Curve;
pub use cylinder::Cylinder;
pub use ellipse::Ellipse;
pub use intersect::{IntersectionBranch, MarchSettings, SurfaceIntersection, intersect_surfaces};
pub use line::Line;
pub use mesh::{CurveSamples, Mesh, MeshError, SurfacePatch};
pub use plane::Plane;
pub use polygon::{split_by_curves, split_polygon, trim_polyline};
pub use sphere::Sphere;
pub use surface::{Surface, wrap_delta};
pub use torus::Torus;

pub use plumb_math as math;
