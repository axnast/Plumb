//! Plumb operations: BVH, booleans, chamfers, fillets and healing.
//!
//! Phase 5 starts the boolean pipeline: [`intersect_solids`] for convex planar
//! solids and the BSP-based [`boolean_solids`] for general planar solids.
//! Phase 6 adds chamfers and fillets.

#![forbid(unsafe_code)]

pub mod arrangement;
pub mod boolean;
pub mod bsp;
pub mod bvh;
pub mod chamfer;
mod exact_seams;
pub mod features;
pub mod fillet;
pub mod revolve;

pub use boolean::{BooleanError, intersect_solids};
pub use bsp::{BooleanOp, boolean_solids, boolean_solids_tolerant};
pub use bvh::Bvh;
pub use chamfer::{
    ChamferError, chamfer_arc_edge, chamfer_edge, chamfer_edges, chamfer_edges_variable,
};
pub use features::{FeatureError, extrude_wire, sweep_wire};
pub use fillet::{
    FilletError, fillet_arc_edge, fillet_edge, fillet_edges, fillet_edges_variable,
    fillet_plane_cylinder_edge,
};
pub use revolve::{RevolveError, revolve_wire};
pub mod sketch_features;
pub use sketch_features::{
    SketchFeatureError, extrude_sketch, extrude_sketch_general, extrude_sketch_holes,
    revolve_sketch,
};
pub mod feature_tree;
pub use feature_tree::{Feature, FeatureTreeError, rebuild};
