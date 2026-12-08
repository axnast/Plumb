//! Plumb operations: BVH, booleans, chamfers, fillets and healing.
//!
//! Phase 5 starts the boolean pipeline with [`boolean::intersect_solids`] for
//! convex planar solids; Phase 6 adds chamfers and fillets.

#![forbid(unsafe_code)]

pub mod boolean;
pub mod bvh;

pub use boolean::{BooleanError, intersect_solids};
pub use bvh::Bvh;
