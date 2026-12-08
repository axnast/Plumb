//! Plumb operations: BVH, booleans, chamfers, fillets and healing.
//!
//! At `v0.0.1` this crate contains the AABB tree. Phase 5 adds the boolean
//! pipeline; Phase 6 adds chamfers and fillets.

#![forbid(unsafe_code)]

pub mod bvh;

pub use bvh::Bvh;
