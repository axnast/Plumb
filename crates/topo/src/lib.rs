//! Plumb topology: the arena B-rep, validator, primitives, tessellation and
//! mass properties.
//!
//! The data model is described in `ARCHITECTURE.md` §4: append-only arenas of
//! typed entities, built through [`BrepBuilder`] and checked by [`validate`]
//! before anything is merged or returned.

#![forbid(unsafe_code)]

pub mod brep;
pub mod classify;
pub mod geom;
pub mod mass;
pub mod primitives;
pub mod tessellate;
pub mod validate;

use std::fmt;

pub use brep::{
    Brep, BrepBuilder, Coedge, CoedgeId, CurveId, Edge, EdgeId, Face, FaceId, Loop, LoopId, Shell,
    ShellId, SurfaceId, Vertex, VertexId,
};
pub use classify::{LocateError, PointLocation, PreparedSolid, locate_point};
pub use geom::{CurveGeom, SurfaceGeom};
pub use mass::{MassError, MassProperties, mass_properties};
pub use primitives::{box_brep, box_mesh, cone_brep, cylinder_brep, sphere_brep, torus_brep};
pub use tessellate::{TessError, tessellate};
pub use validate::{ShellStats, ValidateError, Validation, validate};

pub use plumb_geom::Mesh;

/// Errors produced while constructing topology.
#[derive(Clone, Debug, PartialEq)]
pub enum TopoError {
    /// A dimension was zero, negative or non-finite.
    InvalidDimension { name: &'static str, value: f64 },
    /// An edge is used by more than two coedges.
    EdgeOverused { edge: EdgeId, count: usize },
    /// An edge would have identical endpoints.
    DegenerateEdge,
    /// A surface could not be built from the given data.
    DegenerateSurface,
    /// A face references an edge that the builder never created.
    MissingEdge,
}

impl fmt::Display for TopoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDimension { name, value } => {
                write!(f, "invalid {name} dimension: {value}")
            }
            Self::EdgeOverused { edge, count } => {
                write!(f, "edge {} is used by {count} coedges", edge.0)
            }
            Self::DegenerateEdge => write!(f, "edge endpoints coincide"),
            Self::DegenerateSurface => write!(f, "surface is degenerate"),
            Self::MissingEdge => write!(f, "face references a missing edge"),
        }
    }
}

impl std::error::Error for TopoError {}
