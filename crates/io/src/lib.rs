//! Plumb I/O: binary STL now, STEP for the analytic subset in Phase 4, and
//! STEP import in Phase 8.

#![forbid(unsafe_code)]

pub mod stl;

pub use stl::{StlError, write_stl_binary};
