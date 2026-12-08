//! Plumb topology. Phase 3 adds the arena B-rep, validator, extrude/revolve,
//! trim-aware tessellation and analytic mass properties.

#![forbid(unsafe_code)]

pub mod primitives;

use std::fmt;

pub use plumb_geom::Mesh;

/// Errors produced while constructing topology.
#[derive(Clone, Debug, PartialEq)]
pub enum TopoError {
    /// A dimension was zero, negative or non-finite.
    InvalidDimension { name: &'static str, value: f64 },
}

impl fmt::Display for TopoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDimension { name, value } => {
                write!(f, "invalid {name} dimension: {value}")
            }
        }
    }
}

impl std::error::Error for TopoError {}
