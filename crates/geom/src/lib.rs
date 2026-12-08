//! Plumb geometry: curves, surfaces, intersections and tessellation.
//!
//! Phase 2 fills this crate in: line/circle/ellipse curves, plane/cylinder/
//! cone/sphere/torus surfaces, closed-form intersections, and the generic
//! marching intersector that serves as the permanent fallback.

#![forbid(unsafe_code)]

pub mod curve;
pub mod line;
pub mod mesh;
pub mod plane;
pub mod surface;

pub use curve::Curve;
pub use line::Line;
pub use mesh::{CurveSamples, Mesh, MeshError, SurfacePatch};
pub use plane::Plane;
pub use surface::Surface;

pub use plumb_math as math;
