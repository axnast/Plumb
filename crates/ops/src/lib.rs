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
pub mod features;

pub use boolean::{BooleanError, intersect_solids};
pub use bsp::{BooleanOp, boolean_solids};
pub use bvh::Bvh;
pub use chamfer::{ChamferError, chamfer_edge};
pub use features::{FeatureError, extrude_wire};
