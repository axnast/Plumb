//! Feature tree rebuild (Phase 7): apply a linear list of features to a
//! sketch snapshot, in order, producing a single solid.
//!
//! The first feature must create the solid ([`Feature::ExtrudeSketch`],
//! [`Feature::ExtrudeSketchHoles`], [`Feature::RevolveSketch`] or
//! [`Feature::RevolveSketchHoles`]); every later feature must refine
//! that solid in place ([`Feature::Fillet`] / [`Feature::Chamfer`]) or
//! boolean-combine it with a newly built tool solid
//! ([`Feature::UnionSketch`] / [`Feature::CutSketch`] /
//! [`Feature::RevolveUnion`] / [`Feature::RevolveCut`]). A second
//! *base* feature (an extrude/revolve variant above) still cannot be
//! appended to fuse with (or replace) the first: it is rejected rather
//! than silently discarding the current solid -- use a union/cut
//! variant to combine solids instead. [`Feature::ExtrudeSketch`] /
//! [`Feature::RevolveSketch`] remain limited to the single closed wire
//! [`crate::sketch_features`]
//! supports; [`Feature::ExtrudeSketchHoles`] /
//! [`Feature::RevolveSketchHoles`] go through `extrude_sketch_holes` /
//! `revolve_sketch_holes`, so a base sketch may carry holes (and
//! disjoint outers) classified by `plumb_sketch::extract_wires`.
//!
//! # EdgeId stability (the caller's problem)
//!
//! [`Feature::Fillet`] and [`Feature::Chamfer`] name an edge by
//! [`plumb_topo::EdgeId`]. An `EdgeId` is only an arena index into the
//! `edges` vector of one particular [`Brep`] -- namely the solid as
//! rebuilt *immediately before* that feature runs, during the same
//! [`rebuild`] call. It is not a persistent name attached to a geometric
//! edge, and [`rebuild`] cannot verify that an id still denotes the edge
//! the caller intended: it can only pass it to the edge operation. An id
//! that is out of range for the current solid fails with the underlying
//! dangling-reference error; an id that is in range but now denotes a
//! different edge would silently fillet or chamfer that other edge.
//!
//! Ids are nevertheless reproducible across rebuilds of the *same* tree,
//! because every operation here is deterministic: rebuilding the same
//! prefix of a tree with the same tolerance yields the same topology with
//! the same ids. The intended workflow is therefore:
//!
//! 1. Rebuild the prefix tree (all features before the new one).
//! 2. Find the target edge in that solid by a geometric search.
//! 3. Append the edge feature carrying that id and rebuild the full tree.
//!
//! Editing any earlier feature (sketch entities, depth, radius, ...) or
//! changing `tol` may renumber edges, in which case step 2 must be
//! repeated. The bracket test below exercises exactly this workflow,
//! including a second fillet whose id is captured from the solid rebuilt
//! after the first fillet.
//!
//! # Determinism
//!
//! Same feature list and same [`Tol`] in, same solid out: sketch wire
//! extraction, extrusion, revolution, fillet, chamfer and the boolean
//! combination of a union/cut tool are all deterministic, so two
//! rebuilds produce bit-identical mass volume (the tests assert
//! equality of the volume bits, not merely closeness).
//!
//! # Limits inherited from the underlying operations
//!
//! * The stored [`Sketch`] is rebuilt as-is; [`rebuild`] does not solve
//!   constraints. Callers solve first (if they use constraints) and store
//!   the solved snapshot here.
//! * Straight-edge fillets/chamfers require both faces adjacent to the
//!   edge to be planar (and, for chamfer, the solid convex). In
//!   addition, both underlying ops support a full circular rim edge
//!   between one planar cap and one coaxial cylindrical/conical face
//!   whose axis is perpendicular to the cap (see `fillet.rs` /
//!   `chamfer.rs`): the `rim_fillet_feature_...` test below verifies
//!   this through the tree by filleting the top rim of an extruded
//!   circle sketch. Rim shapes outside that configuration keep the
//!   underlying errors (`NonPlanarFace` / `NonConvex`).
//! * [`Feature::Chamfer`] carries a single `distance`, applied to both
//!   faces adjacent to the edge (equal-leg chamfer; on a supported rim,
//!   the same leg along the cap and along the lateral face).
//! * Revolving a lone circle wire is unsupported by
//!   [`Feature::RevolveSketch`] (as in [`crate::revolve_sketch`]), but
//!   [`Feature::RevolveSketchHoles`] supports circle wires: each circle
//!   becomes the analytic torus obtained by revolving its disk about
//!   the sketch Y axis (see [`crate::sketch_features::revolve_sketch_holes`]).
//! * [`Feature::UnionSketch`] / [`Feature::CutSketch`] build their tool
//!   with `extrude_sketch_holes` and [`Feature::RevolveUnion`] /
//!   [`Feature::RevolveCut`] with `revolve_sketch_holes`, exactly as the
//!   corresponding base features do: an extruded tool spans
//!   `z = 0..depth` (no offset and no hole-style overshoot is added),
//!   and a revolved tool turns about the sketch Y axis. A union/cut
//!   feature before any base solid fails with
//!   [`FeatureTreeError::MissingBaseFeature`]; a cut that removes the
//!   whole current solid fails with
//!   [`FeatureTreeError::EmptyBooleanResult`]. Coplanar or tangent
//!   tool/current-solid contacts inherit the boolean kernel's limits
//!   and may surface as [`FeatureTreeError::Boolean`] errors (choose
//!   depths/placements that poke through where a through opening is
//!   intended, as with the hole tools in `sketch_features`).

use std::fmt;

use plumb_math::Tol;
use plumb_sketch::Sketch;
use plumb_topo::{Brep, EdgeId, ValidateError, validate};

use crate::boolean::BooleanError;
use crate::bsp::{BooleanOp, boolean_solids};
use crate::chamfer::{ChamferError, chamfer_edge};
use crate::fillet::{FilletError, fillet_edge};
use crate::sketch_features::{
    SketchFeatureError, extrude_sketch, extrude_sketch_holes, revolve_sketch, revolve_sketch_holes,
};

/// One step of a feature tree.
///
/// The first feature in a tree must be a solid-producing one
/// ([`Feature::ExtrudeSketch`] / [`Feature::ExtrudeSketchHoles`] /
/// [`Feature::RevolveSketch`] / [`Feature::RevolveSketchHoles`]); later
/// features refine the current solid by edge id (see the module docs on
/// [`EdgeId`] stability) or boolean-combine it with a sketch tool
/// ([`Feature::UnionSketch`] / [`Feature::CutSketch`] /
/// [`Feature::RevolveUnion`] / [`Feature::RevolveCut`]).
#[derive(Clone, Debug)]
pub enum Feature {
    /// Extrude the sketch's single closed wire along +Z by `depth`.
    ExtrudeSketch {
        /// The (typically solved) sketch snapshot to extrude.
        sketch: Sketch,
        /// Extrusion depth in millimetres; must be positive and finite.
        depth: f64,
    },
    /// Extrude the sketch's wires (outers with holes, and any disjoint
    /// outers) along +Z by `depth`, via
    /// [`crate::sketch_features::extrude_sketch_holes`]: each hole is
    /// subtracted with a through-extruded tool and the per-outer solids
    /// are unioned. Solid-producing like [`Feature::ExtrudeSketch`], so
    /// it is only valid as the base (first) feature.
    ExtrudeSketchHoles {
        /// The (typically solved) sketch snapshot to extrude.
        sketch: Sketch,
        /// Extrusion depth in millimetres; must be positive and finite.
        depth: f64,
    },
    /// Revolve the sketch's single closed (polygon) wire a full turn
    /// about the sketch Y axis.
    RevolveSketch {
        /// The (typically solved) sketch snapshot to revolve.
        sketch: Sketch,
    },
    /// Revolve the sketch's wires (outers with holes, and any disjoint
    /// outers) a full turn about the sketch Y axis, via
    /// [`crate::sketch_features::revolve_sketch_holes`]: each hole is
    /// subtracted with its own revolved tool and the per-outer solids
    /// are unioned; circle wires become analytic tori. Solid-producing
    /// like [`Feature::RevolveSketch`], so it is only valid as the base
    /// (first) feature.
    RevolveSketchHoles {
        /// The (typically solved) sketch snapshot to revolve.
        sketch: Sketch,
    },
    /// Extrude the sketch's wires along +Z by `depth` (via
    /// [`crate::sketch_features::extrude_sketch_holes`], spanning
    /// `z = 0..depth` exactly like [`Feature::ExtrudeSketchHoles`]) and
    /// union the tool with the current solid. Only valid after a base
    /// solid exists.
    UnionSketch {
        /// The (typically solved) sketch snapshot to extrude.
        sketch: Sketch,
        /// Extrusion depth in millimetres; must be positive and finite.
        depth: f64,
    },
    /// Extrude the sketch's wires along +Z by `depth` (via
    /// [`crate::sketch_features::extrude_sketch_holes`], spanning
    /// `z = 0..depth` exactly like [`Feature::ExtrudeSketchHoles`]) and
    /// subtract the tool from the current solid. Only valid after a
    /// base solid exists; a cut that removes the whole solid fails
    /// with [`FeatureTreeError::EmptyBooleanResult`].
    CutSketch {
        /// The (typically solved) sketch snapshot to extrude.
        sketch: Sketch,
        /// Extrusion depth in millimetres; must be positive and finite.
        depth: f64,
    },
    /// Revolve the sketch's wires a full turn about the sketch Y axis
    /// (via [`crate::sketch_features::revolve_sketch_holes`], exactly
    /// like [`Feature::RevolveSketchHoles`]) and union the tool with
    /// the current solid. Only valid after a base solid exists.
    RevolveUnion {
        /// The (typically solved) sketch snapshot to revolve.
        sketch: Sketch,
    },
    /// Revolve the sketch's wires a full turn about the sketch Y axis
    /// (via [`crate::sketch_features::revolve_sketch_holes`], exactly
    /// like [`Feature::RevolveSketchHoles`]) and subtract the tool from
    /// the current solid. Only valid after a base solid exists; a cut
    /// that removes the whole solid fails with
    /// [`FeatureTreeError::EmptyBooleanResult`].
    RevolveCut {
        /// The (typically solved) sketch snapshot to revolve.
        sketch: Sketch,
    },
    /// Fillet `edge` of the current solid with the given `radius`.
    ///
    /// `edge` refers to the solid as rebuilt immediately before this
    /// feature; see the module docs.
    Fillet {
        /// Edge of the current solid to fillet.
        edge: EdgeId,
        /// Fillet radius in millimetres; must be positive and finite.
        radius: f64,
    },
    /// Chamfer `edge` of the current solid, cutting `distance` along
    /// both faces adjacent to the edge.
    ///
    /// `edge` refers to the solid as rebuilt immediately before this
    /// feature; see the module docs.
    Chamfer {
        /// Edge of the current solid to chamfer.
        edge: EdgeId,
        /// Chamfer leg length along each adjacent face, in millimetres;
        /// must be positive and finite.
        distance: f64,
    },
}

/// Why rebuilding a feature tree failed.
#[derive(Clone, Debug, PartialEq)]
pub enum FeatureTreeError {
    /// The feature list was empty; a tree needs at least a base feature.
    Empty,
    /// The first feature was an edge or boolean feature, so there is
    /// no solid yet for it to act on.
    MissingBaseFeature {
        /// Index of the offending feature (always 0).
        index: usize,
    },
    /// A base solid-producing feature appeared after the base feature.
    /// A second base has no replace semantics, so the later
    /// extrude/revolve is rejected instead of discarding the current
    /// solid; use a union/cut feature to combine solids instead.
    UnexpectedSolidFeature {
        /// Index of the offending feature.
        index: usize,
    },
    /// A union/cut boolean feature failed for a reason other than an
    /// empty or invalid result (validation failures are passed through
    /// to [`FeatureTreeError::InvalidResult`], as for the other
    /// underlying operations).
    Boolean(BooleanError),
    /// A union/cut boolean feature produced an empty result: a cut
    /// removed the whole current solid (or the tool covered it
    /// entirely), so there is no solid for the next feature.
    EmptyBooleanResult {
        /// Index of the offending feature.
        index: usize,
    },
    /// Building the base solid from its sketch failed.
    Sketch(SketchFeatureError),
    /// A fillet feature failed.
    Fillet(FilletError),
    /// A chamfer feature failed.
    Chamfer(ChamferError),
    /// A result failed validation. Validation failures from the
    /// underlying operations are passed through to this variant rather
    /// than nested, so callers can match on them uniformly.
    InvalidResult(Vec<ValidateError>),
}

impl fmt::Display for FeatureTreeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "feature tree is empty"),
            Self::MissingBaseFeature { index } => write!(
                f,
                "feature {index} needs an existing solid but no base solid exists yet; \
                 the first feature must extrude or revolve a sketch"
            ),
            Self::UnexpectedSolidFeature { index } => write!(
                f,
                "feature {index} extrudes/revolves a new base solid but the tree already \
                 has one; only fillet/chamfer/union/cut features may follow the base feature"
            ),
            Self::Boolean(error) => write!(f, "boolean feature failed: {error}"),
            Self::EmptyBooleanResult { index } => write!(
                f,
                "boolean feature {index} produced an empty result; a cut must leave \
                 part of the current solid"
            ),
            Self::Sketch(error) => write!(f, "sketch feature failed: {error}"),
            Self::Fillet(error) => write!(f, "fillet feature failed: {error}"),
            Self::Chamfer(error) => write!(f, "chamfer feature failed: {error}"),
            Self::InvalidResult(errors) => {
                write!(f, "the rebuilt result is invalid: ")?;
                for (index, error) in errors.iter().enumerate() {
                    if index > 0 {
                        write!(f, "; ")?;
                    }
                    write!(f, "{error}")?;
                }
                Ok(())
            }
        }
    }
}

impl std::error::Error for FeatureTreeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Sketch(error) => Some(error),
            Self::Fillet(error) => Some(error),
            Self::Chamfer(error) => Some(error),
            Self::Boolean(error) => Some(error),
            Self::Empty
            | Self::MissingBaseFeature { .. }
            | Self::UnexpectedSolidFeature { .. }
            | Self::EmptyBooleanResult { .. }
            | Self::InvalidResult(_) => None,
        }
    }
}

impl From<SketchFeatureError> for FeatureTreeError {
    fn from(error: SketchFeatureError) -> Self {
        match error {
            SketchFeatureError::InvalidResult(errors) => Self::InvalidResult(errors),
            other => Self::Sketch(other),
        }
    }
}

impl From<FilletError> for FeatureTreeError {
    fn from(error: FilletError) -> Self {
        match error {
            FilletError::InvalidResult(errors) => Self::InvalidResult(errors),
            other => Self::Fillet(other),
        }
    }
}

impl From<ChamferError> for FeatureTreeError {
    fn from(error: ChamferError) -> Self {
        match error {
            ChamferError::InvalidResult(errors) => Self::InvalidResult(errors),
            other => Self::Chamfer(other),
        }
    }
}

/// Map a boolean failure at feature `index`: validation failures pass
/// through unwrapped (as for the other underlying operations), an
/// empty result (a cut that removed the whole solid) gets its own
/// variant, and anything else is nested under
/// [`FeatureTreeError::Boolean`].
fn boolean_feature_error(index: usize, error: BooleanError) -> FeatureTreeError {
    match error {
        BooleanError::InvalidResult(errors) => FeatureTreeError::InvalidResult(errors),
        BooleanError::Empty => FeatureTreeError::EmptyBooleanResult { index },
        other => FeatureTreeError::Boolean(other),
    }
}

/// Rebuild `features` from scratch and return the resulting solid.
///
/// Features are applied sequentially: the first must be
/// [`Feature::ExtrudeSketch`], [`Feature::ExtrudeSketchHoles`],
/// [`Feature::RevolveSketch`] or [`Feature::RevolveSketchHoles`], and
/// each subsequent feature must be a
/// [`Feature::Fillet`] / [`Feature::Chamfer`] naming an edge of the solid
/// built so far (see the module docs for how those edge ids stay
/// meaningful) or a union/cut feature combining the solid so far with
/// a sketch tool. The result is validated before being returned.
///
/// Rebuilds are deterministic: the same `features` and `tol` produce a
/// bit-identical mass volume on every call.
///
/// # Errors
///
/// Returns [`FeatureTreeError::Empty`] for an empty tree,
/// [`FeatureTreeError::MissingBaseFeature`] if the first feature is an
/// edge or boolean feature, [`FeatureTreeError::UnexpectedSolidFeature`]
/// if a second base extrude/revolve appears, the underlying
/// sketch/fillet/chamfer/boolean error (with validation failures
/// passed through as [`FeatureTreeError::InvalidResult`]) if a feature
/// fails, [`FeatureTreeError::EmptyBooleanResult`] if a boolean
/// feature leaves no solid, or [`FeatureTreeError::InvalidResult`] if
/// the final solid fails validation.
pub fn rebuild(features: &[Feature], tol: Tol) -> Result<Brep, FeatureTreeError> {
    let (first, rest) = features.split_first().ok_or(FeatureTreeError::Empty)?;
    let mut solid = match first {
        Feature::ExtrudeSketch { sketch, depth } => extrude_sketch(sketch, *depth, tol)?,
        Feature::ExtrudeSketchHoles { sketch, depth } => extrude_sketch_holes(sketch, *depth, tol)?,
        Feature::RevolveSketch { sketch } => revolve_sketch(sketch, tol)?,
        Feature::RevolveSketchHoles { sketch } => revolve_sketch_holes(sketch, tol)?,
        Feature::Fillet { .. }
        | Feature::Chamfer { .. }
        | Feature::UnionSketch { .. }
        | Feature::CutSketch { .. }
        | Feature::RevolveUnion { .. }
        | Feature::RevolveCut { .. } => {
            return Err(FeatureTreeError::MissingBaseFeature { index: 0 });
        }
    };
    for (offset, feature) in rest.iter().enumerate() {
        let index = offset + 1;
        match feature {
            Feature::ExtrudeSketch { .. }
            | Feature::ExtrudeSketchHoles { .. }
            | Feature::RevolveSketch { .. }
            | Feature::RevolveSketchHoles { .. } => {
                return Err(FeatureTreeError::UnexpectedSolidFeature { index });
            }
            Feature::Fillet { edge, radius } => {
                solid = fillet_edge(&solid, *edge, *radius, tol)?;
            }
            Feature::Chamfer { edge, distance } => {
                solid = chamfer_edge(&solid, *edge, *distance, *distance, tol)?;
            }
            Feature::UnionSketch { sketch, depth } => {
                let tool = extrude_sketch_holes(sketch, *depth, tol)?;
                solid = boolean_solids(&solid, &tool, BooleanOp::Union, tol)
                    .map_err(|error| boolean_feature_error(index, error))?;
            }
            Feature::CutSketch { sketch, depth } => {
                let tool = extrude_sketch_holes(sketch, *depth, tol)?;
                solid = boolean_solids(&solid, &tool, BooleanOp::Difference, tol)
                    .map_err(|error| boolean_feature_error(index, error))?;
            }
            Feature::RevolveUnion { sketch } => {
                let tool = revolve_sketch_holes(sketch, tol)?;
                solid = boolean_solids(&solid, &tool, BooleanOp::Union, tol)
                    .map_err(|error| boolean_feature_error(index, error))?;
            }
            Feature::RevolveCut { sketch } => {
                let tool = revolve_sketch_holes(sketch, tol)?;
                solid = boolean_solids(&solid, &tool, BooleanOp::Difference, tol)
                    .map_err(|error| boolean_feature_error(index, error))?;
            }
        }
    }
    validate(&solid).map_err(FeatureTreeError::InvalidResult)?;
    Ok(solid)
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::{Vec2, Vec3};
    use plumb_sketch::{
        Constraint, Entity, PointRef, Wire, WireError, extract_wire, extract_wires, solve,
    };
    use plumb_topo::{CurveGeom, CurveId, mass_properties};
    use std::f64::consts::PI;

    const ANALYTIC_REL_TOL: f64 = 1e-12; // numeric-const: analytic quadrature bound
    const SOLVED_REL_TOL: f64 = 1e-6; // numeric-const: solved-corner residual bound
    const SEARCH_TOL: f64 = 1e-3; // numeric-const: geometric edge-search tolerance

    fn line(x1: f64, y1: f64, x2: f64, y2: f64) -> Entity {
        Entity::Line {
            start: Vec2::new(x1, y1),
            end: Vec2::new(x2, y2),
        }
    }

    fn volume(brep: &Brep) -> f64 {
        validate(brep).expect("solid validates");
        mass_properties(brep).expect("mass properties").volume
    }

    fn assert_bit_identical(a: &Brep, b: &Brep) {
        assert_eq!(
            volume(a).to_bits(),
            volume(b).to_bits(),
            "rebuilds must be bit-identical in volume"
        );
    }

    /// Edge running along X at the given `(y, z)`, at least `min_length`
    /// long -- the geometric search a caller uses to capture an `EdgeId`
    /// from a rebuilt prefix solid.
    fn find_edge_along_x(brep: &Brep, y: f64, z: f64, min_length: f64) -> EdgeId {
        for (index, edge) in brep.edges.iter().enumerate() {
            let a = brep.vertices[edge.v0.index()].point;
            let b = brep.vertices[edge.v1.index()].point;
            if (a.y - y).abs() < SEARCH_TOL
                && (b.y - y).abs() < SEARCH_TOL
                && (a.z - z).abs() < SEARCH_TOL
                && (b.z - z).abs() < SEARCH_TOL
                && (a.x - b.x).abs() > min_length
            {
                return EdgeId(index as u32);
            }
        }
        panic!("long edge at y={y}, z={z} not found");
    }

    /// Full-circle rim edge whose curve circle has the given centre and
    /// radius -- the geometric search a caller uses to capture the top
    /// rim of an extruded circle sketch from a rebuilt prefix solid.
    fn find_rim_edge(brep: &Brep, centre: Vec3, radius: f64) -> EdgeId {
        for (index, edge) in brep.edges.iter().enumerate() {
            if let CurveGeom::Circle(circle) = brep.curves[edge.curve.index()]
                && circle.center.distance(centre) < SEARCH_TOL
                && (circle.radius - radius).abs() < SEARCH_TOL
            {
                return EdgeId(index as u32);
            }
        }
        panic!("rim edge centre {centre:?} radius {radius} not found");
    }

    /// Donut sketch: outer circle r=4 with a coaxial r=2 hole, both at
    /// `cx=10` on the sketch x axis.
    fn donut_sketch() -> Sketch {
        let mut sketch = Sketch::new();
        sketch.push(Entity::Circle {
            center: Vec2::new(10.0, 0.0),
            radius: 4.0,
        });
        sketch.push(Entity::Circle {
            center: Vec2::new(10.0, 0.0),
            radius: 2.0,
        });
        sketch
    }

    /// Fully constrained 40 x 25 rectangle constraints (anchored at the
    /// origin by `Fix`), as in the sketch-features tests.
    fn plate_constraints() -> Vec<Constraint> {
        use PointRef::{End, Start};
        vec![
            Constraint::Coincident {
                entity_a: 0,
                point_a: End,
                entity_b: 1,
                point_b: Start,
            },
            Constraint::Coincident {
                entity_a: 1,
                point_a: End,
                entity_b: 2,
                point_b: Start,
            },
            Constraint::Coincident {
                entity_a: 2,
                point_a: End,
                entity_b: 3,
                point_b: Start,
            },
            Constraint::Coincident {
                entity_a: 3,
                point_a: End,
                entity_b: 0,
                point_b: Start,
            },
            Constraint::Horizontal(0),
            Constraint::Horizontal(2),
            Constraint::Vertical(1),
            Constraint::Vertical(3),
            Constraint::Distance {
                entity_a: 0,
                point_a: Start,
                entity_b: 0,
                point_b: End,
                value: 40.0,
            },
            Constraint::Distance {
                entity_a: 1,
                point_a: Start,
                entity_b: 1,
                point_b: End,
                value: 25.0,
            },
            Constraint::Fix {
                entity: 0,
                point: Start,
                x: 0.0,
                y: 0.0,
            },
        ]
    }

    fn solved_plate_sketch() -> Sketch {
        // Perturbed start: every corner is off, coincident endpoints apart.
        let mut perturbed = Sketch::new();
        perturbed.push(line(0.4, -0.3, 40.6, 0.5));
        perturbed.push(line(39.5, 0.2, 40.4, 25.6));
        perturbed.push(line(40.7, 24.5, -0.5, 25.4));
        perturbed.push(line(0.3, 25.8, -0.4, -0.6));
        let (solved, report) = solve(&perturbed, &plate_constraints()).expect("plate solves");
        assert!(report.converged && report.iterations > 0);
        solved
    }

    fn rectangle_sketch(width: f64, height: f64) -> Sketch {
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, width, 0.0));
        sketch.push(line(width, 0.0, width, height));
        sketch.push(line(width, height, 0.0, height));
        sketch.push(line(0.0, height, 0.0, 0.0));
        sketch
    }

    /// Rectangle-loop sketch with corners `(x0, y0)`--`(x1, y1)`.
    fn rectangle_at(x0: f64, y0: f64, x1: f64, y1: f64) -> Sketch {
        let mut sketch = Sketch::new();
        sketch.push(line(x0, y0, x1, y0));
        sketch.push(line(x1, y0, x1, y1));
        sketch.push(line(x1, y1, x0, y1));
        sketch.push(line(x0, y1, x0, y0));
        sketch
    }

    /// Lone circle sketch: centre `(cx, cy)`, radius `radius`.
    fn circle_sketch(cx: f64, cy: f64, radius: f64) -> Sketch {
        let mut sketch = Sketch::new();
        sketch.push(Entity::Circle {
            center: Vec2::new(cx, cy),
            radius,
        });
        sketch
    }

    #[test]
    fn bracket_plate_with_two_long_edge_fillets_rebuilds_deterministically() {
        // Bracket slice: solved-rectangle plate (Fix + dimension
        // constraints, perturbed start) extruded, then filleted on its
        // two long top edges. (A vertical wall would need a union
        // extrude; that path is covered by
        // `bracket_plate_with_circle_boss_union_...` below.)
        let plate = solved_plate_sketch();
        let depth = 6.0;
        let radius = 1.0;
        let base = || Feature::ExtrudeSketch {
            sketch: plate.clone(),
            depth,
        };

        // Capture the first fillet's edge id from a rebuild of the
        // prefix tree, exactly as a caller must (module docs).
        let base_solid = rebuild(&[base()], Tol::STANDARD).expect("base plate rebuilds");
        let first_edge = find_edge_along_x(&base_solid, 0.0, depth, 30.0);
        let after_first = rebuild(
            &[
                base(),
                Feature::Fillet {
                    edge: first_edge,
                    radius,
                },
            ],
            Tol::STANDARD,
        )
        .expect("first fillet rebuilds");

        // The second id is captured from the solid rebuilt after the
        // first fillet: ids refer to the solid before their feature.
        let second_edge = find_edge_along_x(&after_first, 25.0, depth, 30.0);

        let tree = vec![
            base(),
            Feature::Fillet {
                edge: first_edge,
                radius,
            },
            Feature::Fillet {
                edge: second_edge,
                radius,
            },
        ];
        let first = rebuild(&tree, Tol::STANDARD).expect("bracket rebuilds");
        let second = rebuild(&tree, Tol::STANDARD).expect("bracket rebuilds again");
        assert_bit_identical(&first, &second);

        // Plate 40*25*6 minus two fillet corner prisms: each removes
        // (r^2 - quarter disk) along the 40 mm edge. The solved corners
        // carry solver-residual error, so compare to a tight relative
        // tolerance rather than exactly.
        let plate_volume = 40.0 * 25.0 * depth;
        let removed_each = (radius * radius - PI * radius * radius / 4.0) * 40.0;
        let expected = plate_volume - 2.0 * removed_each;
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < SOLVED_REL_TOL,
            "volume {actual} vs {expected}"
        );
        assert!(actual < plate_volume, "fillets must remove material");
    }

    #[test]
    fn flange_circle_extrude_has_exact_volume_and_deterministic_rebuild() {
        // Flange slice: circle sketch extruded to a cylinder. (A rim
        // fillet on this same geometry is exercised separately in
        // `rim_fillet_feature_...` below; both underlying edge ops
        // support the coaxial cylinder/plane rim -- see module docs.)
        let mut sketch = Sketch::new();
        sketch.push(Entity::Circle {
            center: Vec2::new(3.0, -2.0),
            radius: 5.0,
        });
        let depth = 4.0;
        let tree = vec![Feature::ExtrudeSketch { sketch, depth }];
        let first = rebuild(&tree, Tol::STANDARD).expect("flange rebuilds");
        let second = rebuild(&tree, Tol::STANDARD).expect("flange rebuilds again");
        assert_bit_identical(&first, &second);

        let expected = PI * 25.0 * depth;
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < ANALYTIC_REL_TOL,
            "volume {actual} vs {expected}"
        );
    }

    #[test]
    fn rim_fillet_feature_on_extruded_circle_sketch_removes_material() {
        // Verifies the module-docs claim about rim support through the
        // tree: the top rim of an extruded circle sketch (planar cap
        // meeting the coaxial cylindrical face) is filletable via
        // `Feature::Fillet`. The rim edge id is captured geometrically
        // from a rebuild of the prefix tree, exactly as a caller must.
        let mut sketch = Sketch::new();
        sketch.push(Entity::Circle {
            center: Vec2::new(3.0, -2.0),
            radius: 5.0,
        });
        let depth = 4.0;
        let base = || Feature::ExtrudeSketch {
            sketch: sketch.clone(),
            depth,
        };
        let base_solid = rebuild(&[base()], Tol::STANDARD).expect("base cylinder rebuilds");
        let base_volume = volume(&base_solid);
        let rim_edge = find_rim_edge(&base_solid, Vec3::new(3.0, -2.0, depth), 5.0);

        let tree = vec![
            base(),
            Feature::Fillet {
                edge: rim_edge,
                radius: 1.0,
            },
        ];
        let first = rebuild(&tree, Tol::STANDARD).expect("rim fillet rebuilds");
        validate(&first).expect("rim-filleted solid validates");
        let second = rebuild(&tree, Tol::STANDARD).expect("rim fillet rebuilds again");
        assert_bit_identical(&first, &second);
        assert!(
            volume(&first) < base_volume,
            "rim fillet must remove material: {} vs base {base_volume}",
            volume(&first)
        );
    }

    #[test]
    fn gear_blank_from_trapezoid_teeth_matches_shoelace_volume() {
        // Crude gear blank: 8 trapezoid teeth (lines only) -- per tooth
        // root land, up-flank, tip land; the down-flank is the segment
        // from one tooth's tip end to the next tooth's root start.
        const TEETH: usize = 8;
        const ROOT_RADIUS: f64 = 8.0;
        const TIP_RADIUS: f64 = 11.0;
        let pitch = std::f64::consts::TAU / TEETH as f64;
        let mut points: Vec<Vec2> = Vec::new();
        for tooth in 0..TEETH {
            let base_angle = pitch * tooth as f64;
            let polar =
                |radius: f64, angle: f64| Vec2::new(radius * angle.cos(), radius * angle.sin());
            points.push(polar(ROOT_RADIUS, base_angle));
            points.push(polar(TIP_RADIUS, base_angle + pitch * 0.27));
            points.push(polar(TIP_RADIUS, base_angle + pitch * 0.53));
            points.push(polar(ROOT_RADIUS, base_angle + pitch * 0.8));
        }
        let mut sketch = Sketch::new();
        for i in 0..points.len() {
            let a = points[i];
            let b = points[(i + 1) % points.len()];
            sketch.push(Entity::Line { start: a, end: b });
        }
        let depth = 3.0;
        let tree = vec![Feature::ExtrudeSketch {
            sketch: sketch.clone(),
            depth,
        }];
        let first = rebuild(&tree, Tol::STANDARD).expect("gear blank rebuilds");
        let second = rebuild(&tree, Tol::STANDARD).expect("gear blank rebuilds again");
        assert_bit_identical(&first, &second);

        // Self-consistent expectation: shoelace area of the discretised
        // wire (as extruded) times the depth.
        let wire = extract_wire(&sketch, Tol::STANDARD.len).expect("gear wire extracts");
        let Wire::Polygon(wire_points) = &wire else {
            panic!("gear wire must be a polygon");
        };
        let mut twice_area = 0.0;
        for i in 0..wire_points.len() {
            twice_area += wire_points[i].cross(wire_points[(i + 1) % wire_points.len()]);
        }
        let expected = (twice_area * 0.5).abs() * depth;
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < 1e-9, // numeric-const: shoelace-vs-quadrature bound
            "volume {actual} vs shoelace expectation {expected}"
        );
    }

    /// Exact outline points of the 8-tooth trapezoid gear used below:
    /// per tooth root (r=8) -> tip (r=11) -> tip -> root, closing back to
    /// the next tooth's root. Simple / star-shaped by construction.
    fn gear_points() -> Vec<Vec2> {
        const TEETH: usize = 8;
        const ROOT_RADIUS: f64 = 8.0;
        const TIP_RADIUS: f64 = 11.0;
        let pitch = std::f64::consts::TAU / TEETH as f64;
        let mut points = Vec::new();
        for tooth in 0..TEETH {
            let base_angle = pitch * tooth as f64;
            let polar =
                |radius: f64, angle: f64| Vec2::new(radius * angle.cos(), radius * angle.sin());
            points.push(polar(ROOT_RADIUS, base_angle));
            points.push(polar(TIP_RADIUS, base_angle + pitch * 0.27));
            points.push(polar(TIP_RADIUS, base_angle + pitch * 0.53));
            points.push(polar(ROOT_RADIUS, base_angle + pitch * 0.8));
        }
        points
    }

    /// Gear sketch: `points.len()` line entities for the outline plus one
    /// centre bore circle (r=3 at the origin) as the last entity.
    fn gear_sketch(points: &[Vec2]) -> Sketch {
        let mut sketch = Sketch::new();
        for i in 0..points.len() {
            sketch.push(Entity::Line {
                start: points[i],
                end: points[(i + 1) % points.len()],
            });
        }
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 3.0,
        });
        sketch
    }

    /// Analytic gear-blank volume: shoelace area of the tooth outline
    /// (from the same points used to build the sketch) minus the bore
    /// disk, times `depth`.
    fn gear_expected_volume(points: &[Vec2], depth: f64) -> f64 {
        let mut twice_area = 0.0;
        for i in 0..points.len() {
            twice_area += points[i].cross(points[(i + 1) % points.len()]);
        }
        ((twice_area * 0.5).abs() - PI * 9.0) * depth
    }

    #[test]
    fn gear_with_bore_extrude_sketch_holes_matches_analytic_volume() {
        // Reference gear: exact entities (no solver -- determinism is the
        // point), bore classified as a hole by `extract_wires`, extruded
        // via the holes path. No fillet/chamfer on the bore rim is
        // attempted here (this test is about extrusion volume); rim
        // edge features are covered by `rim_fillet_feature_...` below
        // and in `fillet.rs` / `chamfer.rs`.
        let points = gear_points();
        let sketch = gear_sketch(&points);
        let set = extract_wires(&sketch, Tol::STANDARD.len).expect("gear wires extract");
        assert_eq!(set.outers.len(), 1);
        assert!(matches!(&set.outers[0], Wire::Polygon(pts) if pts.len() == points.len()));
        assert_eq!(set.holes.len(), 1);
        assert_eq!(set.holes[0].len(), 1);
        assert!(matches!(
            &set.holes[0][0],
            Wire::Circle { center, radius }
                if *center == Vec2::ZERO && *radius == 3.0
        ));

        let depth = 4.0;
        let tree = vec![Feature::ExtrudeSketchHoles { sketch, depth }];
        let first = rebuild(&tree, Tol::STANDARD).expect("gear rebuilds");
        let second = rebuild(&tree, Tol::STANDARD).expect("gear rebuilds again");
        assert_bit_identical(&first, &second);
        assert_eq!(first.shells.len(), 1);

        let expected = gear_expected_volume(&points, depth);
        let actual = volume(&first);
        // Not 1e-9: the hole tool is an analytic cylinder, but the result
        // goes through the BSP boolean and its mass quadrature, which
        // deviates ~1e-8 relative here -- the same bound the
        // plate-with-circular-hole test in sketch_features uses.
        assert!(
            (actual - expected).abs() / expected < 1e-7, // numeric-const: analytic volume bound for boolean-combined solids
            "volume {actual} vs analytic {expected}"
        );
    }

    #[test]
    fn gear_with_bore_resolved_from_perturbed_entities_matches_analytic_volume() {
        // Same gear, but every line endpoint (and the bore) starts
        // perturbed and is driven back by solved constraints: coincident
        // tooth corners, each corner's radial distance from the bore
        // centre (root 8 / tip 11), each outline chord length, the bore
        // pinned at the origin with radius 3, and the first root corner
        // fixed to remove the residual global-rotation freedom.
        use PointRef::{Center, End, Start};
        let points = gear_points();
        let n = points.len();
        let bore = n; // entity index of the bore circle in `gear_sketch`
        let mut constraints = Vec::new();
        for i in 0..n {
            constraints.push(Constraint::Coincident {
                entity_a: i,
                point_a: End,
                entity_b: (i + 1) % n,
                point_b: Start,
            });
        }
        for (i, point) in points.iter().enumerate() {
            constraints.push(Constraint::Distance {
                entity_a: bore,
                point_a: Center,
                entity_b: i,
                point_b: Start,
                value: point.length(),
            });
            constraints.push(Constraint::Distance {
                entity_a: i,
                point_a: Start,
                entity_b: i,
                point_b: End,
                value: point.distance(points[(i + 1) % n]),
            });
        }
        constraints.push(Constraint::Fix {
            entity: bore,
            point: Center,
            x: 0.0,
            y: 0.0,
        });
        constraints.push(Constraint::Radius {
            entity: bore,
            value: 3.0,
        });
        constraints.push(Constraint::Fix {
            entity: 0,
            point: Start,
            x: points[0].x,
            y: points[0].y,
        });

        let offset = |seed: usize| {
            Vec2::new(
                ((seed * 7 % 5) as f64 - 2.0) * 0.06,
                ((seed * 11 % 3) as f64 - 1.0) * 0.05,
            )
        };
        let mut perturbed = Sketch::new();
        for i in 0..n {
            perturbed.push(Entity::Line {
                start: points[i] + offset(i),
                end: points[(i + 1) % n] + offset(i + 37),
            });
        }
        perturbed.push(Entity::Circle {
            center: Vec2::new(0.25, -0.2),
            radius: 3.35,
        });

        let (solved, report) = solve(&perturbed, &constraints).expect("gear solves");
        assert!(report.converged && report.iterations > 0);
        assert!(
            report.final_residual_norm < 1e-9, // numeric-const: solved gear residual bound
            "residual {}",
            report.final_residual_norm
        );
        // Converged back onto the exact outline (bore entity last).
        for (i, entity) in solved.entities[..n].iter().enumerate() {
            let Entity::Line { start, .. } = entity else {
                panic!("gear outline entities are lines");
            };
            assert!(
                start.distance(points[i]) < 1e-6, // numeric-const: solved corner recovery bound
                "corner {i}: solved {start:?} vs exact {:?}",
                points[i]
            );
        }

        let depth = 4.0;
        let tree = vec![Feature::ExtrudeSketchHoles {
            sketch: solved,
            depth,
        }];
        // One rebuild here: bit-determinism of this feature is asserted
        // in the exact-entity gear test above (each rebuild is a
        // ~minute-scale BSP boolean in debug).
        let first = rebuild(&tree, Tol::STANDARD).expect("solved gear rebuilds");

        let expected = gear_expected_volume(&points, depth);
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < SOLVED_REL_TOL,
            "volume {actual} vs analytic {expected}"
        );
    }

    #[test]
    fn chamfer_by_edge_id_removes_the_prism() {
        let sketch = rectangle_sketch(10.0, 4.0);
        let depth = 2.0;
        let base = || Feature::ExtrudeSketch {
            sketch: sketch.clone(),
            depth,
        };
        let base_solid = rebuild(&[base()], Tol::STANDARD).expect("plate rebuilds");
        let edge = find_edge_along_x(&base_solid, 0.0, depth, 5.0);
        let tree = vec![
            base(),
            Feature::Chamfer {
                edge,
                distance: 0.5,
            },
        ];
        let first = rebuild(&tree, Tol::STANDARD).expect("chamfer rebuilds");
        let second = rebuild(&tree, Tol::STANDARD).expect("chamfer rebuilds again");
        assert_bit_identical(&first, &second);
        // Removed: right-triangle prism, legs 0.5 along both faces,
        // length 10 along the edge.
        let expected = 10.0 * 4.0 * depth - 0.5 * 0.5 * 0.5 * 10.0;
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < 1e-9, // numeric-const: exact-prism quadrature bound
            "volume {actual} vs {expected}"
        );
    }

    #[test]
    fn revolve_base_feature_rebuilds_deterministically() {
        // Rectangle profile on the sketch Y axis: radius 0..2, height
        // 0..3 along Y, revolved a full turn: a cylinder of radius 2.
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 0.0));
        sketch.push(line(2.0, 0.0, 2.0, 3.0));
        sketch.push(line(2.0, 3.0, 0.0, 3.0));
        sketch.push(line(0.0, 3.0, 0.0, 0.0));
        let tree = vec![Feature::RevolveSketch { sketch }];
        let first = rebuild(&tree, Tol::STANDARD).expect("revolve rebuilds");
        let second = rebuild(&tree, Tol::STANDARD).expect("revolve rebuilds again");
        assert_bit_identical(&first, &second);
        let expected = PI * 4.0 * 3.0;
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < ANALYTIC_REL_TOL,
            "volume {actual} vs {expected}"
        );
    }

    #[test]
    fn donut_revolve_sketch_holes_matches_analytic_volume_deterministically() {
        // Donut: outer circle (10, 0) r=4 with coaxial r=2 hole, via
        // `RevolveSketchHoles` -- torus(10, 4) minus torus(10, 2) as
        // solids, volume 2*pi^2 * 10 * (16 - 4) = 240*pi^2.
        let tree = vec![Feature::RevolveSketchHoles {
            sketch: donut_sketch(),
        }];
        // Same tolerance the donut test in `sketch_features` uses: the
        // loosest valid tolerance keeps the torus boolean fast (and
        // validates); `Tol::STANDARD` is not needed here.
        let tol = Tol::new(1e-5, plumb_math::TOL_ANG); // numeric-const: loosest valid tolerance keeps the torus boolean fast
        let first = rebuild(&tree, tol).expect("donut rebuilds");
        let second = rebuild(&tree, tol).expect("donut rebuilds again");
        assert_bit_identical(&first, &second);
        let expected = 240.0 * PI * PI;
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < 1e-6, // numeric-const: analytic volume bound for boolean-combined torus solids
            "volume {actual} vs {expected}"
        );
    }

    #[test]
    fn revolve_sketch_holes_as_non_first_feature_is_rejected() {
        // `RevolveSketchHoles` is solid-producing and base-only, like
        // `RevolveSketch`: appended after another base feature it is
        // rejected rather than fused.
        let tree = vec![
            Feature::ExtrudeSketch {
                sketch: rectangle_sketch(4.0, 3.0),
                depth: 2.0,
            },
            Feature::RevolveSketchHoles {
                sketch: donut_sketch(),
            },
        ];
        assert_eq!(
            rebuild(&tree, Tol::STANDARD),
            Err(FeatureTreeError::UnexpectedSolidFeature { index: 1 })
        );
    }

    #[test]
    fn bracket_plate_with_circle_boss_union_matches_analytic_volume() {
        // Bracket-like boss: a 10x6 plate extruded to z=2, then a
        // circle sketch (r=1.5 at the plate centre) unioned as a tool
        // spanning z=0..4. Only the part of the boss above the plate
        // (pi*r^2 * (4-2)) adds volume; the rest overlaps the plate.
        let plate_depth: f64 = 2.0;
        let boss_depth: f64 = 4.0;
        let boss_radius: f64 = 1.5;
        let tree = vec![
            Feature::ExtrudeSketch {
                sketch: rectangle_sketch(10.0, 6.0),
                depth: plate_depth,
            },
            Feature::UnionSketch {
                sketch: circle_sketch(5.0, 3.0, boss_radius),
                depth: boss_depth,
            },
        ];
        let first = rebuild(&tree, Tol::STANDARD).expect("boss union rebuilds");
        let second = rebuild(&tree, Tol::STANDARD).expect("boss union rebuilds again");
        assert_bit_identical(&first, &second);

        let expected =
            10.0 * 6.0 * plate_depth + PI * boss_radius * boss_radius * (boss_depth - plate_depth);
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < 1e-6, // numeric-const: analytic volume bound for boolean-combined solids
            "volume {actual} vs {expected}"
        );
    }

    #[test]
    fn pocket_cut_sketch_through_plate_matches_analytic_volume() {
        // 10x6 plate extruded to z=2; a 2x2 rectangular pocket cut
        // with a tool spanning z=0..4 (through the plate, poking out
        // of the top per the extrude-from-z=0 semantics) removes
        // exactly 2*2*2 of material.
        let plate_depth: f64 = 2.0;
        let cut_depth: f64 = 4.0;
        let tree = vec![
            Feature::ExtrudeSketch {
                sketch: rectangle_sketch(10.0, 6.0),
                depth: plate_depth,
            },
            Feature::CutSketch {
                sketch: rectangle_at(2.0, 1.0, 4.0, 3.0),
                depth: cut_depth,
            },
        ];
        let first = rebuild(&tree, Tol::STANDARD).expect("pocket cut rebuilds");
        let second = rebuild(&tree, Tol::STANDARD).expect("pocket cut rebuilds again");
        assert_bit_identical(&first, &second);

        let expected: f64 = 10.0 * 6.0 * plate_depth - 2.0 * 2.0 * plate_depth;
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < 1e-9, // numeric-const: exact-prism quadrature bound
            "volume {actual} vs {expected}"
        );
    }

    #[test]
    fn revolve_union_adds_a_coaxial_step() {
        // Base: rectangle profile x=0..2, y=0..3 revolved to a solid
        // cylinder (r=2, y=0..3). Tool: profile x=0..1, y=2..5
        // revolved to a cylinder (r=1, y=2..5), unioned: the overlap
        // (r=1, y=2..3) is counted once, so the result is 12*pi + 3*pi
        // - pi = 14*pi, a stepped cylinder.
        let tree = vec![
            Feature::RevolveSketch {
                sketch: rectangle_at(0.0, 0.0, 2.0, 3.0),
            },
            Feature::RevolveUnion {
                sketch: rectangle_at(0.0, 2.0, 1.0, 5.0),
            },
        ];
        // One rebuild here: bit-determinism of the boolean path is
        // asserted in the boss-union test above (each rebuild is a
        // ~minute-scale arrangement boolean in debug).
        let first = rebuild(&tree, Tol::STANDARD).expect("revolve union rebuilds");

        let expected: f64 = 14.0 * PI;
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < 1e-6, // numeric-const: analytic volume bound for boolean-combined solids
            "volume {actual} vs {expected}"
        );
    }

    #[test]
    fn revolve_cut_bores_through_a_revolved_cylinder() {
        // Base: profile x=0..3, y=0..4 revolved to a cylinder
        // (r=3, volume 36*pi). Tool: profile x=0..1, y=-1..5
        // revolved to a cylinder (r=1) poking past both caps, cut
        // through: a tube of volume pi*(9-1)*4 = 32*pi remains.
        let tree = vec![
            Feature::RevolveSketch {
                sketch: rectangle_at(0.0, 0.0, 3.0, 4.0),
            },
            Feature::RevolveCut {
                sketch: rectangle_at(0.0, -1.0, 1.0, 5.0),
            },
        ];
        // One rebuild here, as in the revolve-union test above.
        let first = rebuild(&tree, Tol::STANDARD).expect("revolve cut rebuilds");

        let expected: f64 = 32.0 * PI;
        let actual = volume(&first);
        assert!(
            (actual - expected).abs() / expected < 1e-6, // numeric-const: analytic volume bound for boolean-combined solids
            "volume {actual} vs {expected}"
        );
    }

    #[test]
    fn boolean_feature_before_base_and_cut_removing_everything_are_rejected() {
        // A boolean feature cannot be first: there is no base solid
        // for it to combine with.
        for first in [
            Feature::UnionSketch {
                sketch: circle_sketch(5.0, 3.0, 1.0),
                depth: 4.0,
            },
            Feature::CutSketch {
                sketch: rectangle_at(2.0, 1.0, 4.0, 3.0),
                depth: 4.0,
            },
            Feature::RevolveUnion {
                sketch: rectangle_at(0.0, 2.0, 1.0, 5.0),
            },
            Feature::RevolveCut {
                sketch: rectangle_at(0.0, -1.0, 1.0, 5.0),
            },
        ] {
            assert_eq!(
                rebuild(&[first], Tol::STANDARD),
                Err(FeatureTreeError::MissingBaseFeature { index: 0 })
            );
        }

        // A cut whose tool covers the whole base solid (larger
        // footprint, deeper than the plate) leaves nothing: an error,
        // not an empty solid.
        let tree = vec![
            Feature::ExtrudeSketch {
                sketch: rectangle_sketch(4.0, 3.0),
                depth: 2.0,
            },
            Feature::CutSketch {
                sketch: rectangle_sketch(10.0, 10.0),
                depth: 5.0,
            },
        ];
        let error = rebuild(&tree, Tol::STANDARD).expect_err("cut removes everything");
        assert_eq!(error, FeatureTreeError::EmptyBooleanResult { index: 1 });
        assert!(
            format!("{error}").contains("empty"),
            "display names the empty result: {error}"
        );
    }

    #[test]
    fn malformed_trees_are_rejected() {
        assert_eq!(rebuild(&[], Tol::STANDARD), Err(FeatureTreeError::Empty));

        // Edge feature first: no solid exists for it to act on.
        assert_eq!(
            rebuild(
                &[Feature::Fillet {
                    edge: EdgeId(0),
                    radius: 1.0,
                }],
                Tol::STANDARD
            ),
            Err(FeatureTreeError::MissingBaseFeature { index: 0 })
        );
        assert!(matches!(
            rebuild(
                &[Feature::Chamfer {
                    edge: EdgeId(0),
                    distance: 1.0,
                }],
                Tol::STANDARD
            ),
            Err(FeatureTreeError::MissingBaseFeature { index: 0 })
        ));

        // A second solid-producing feature is rejected, not fused.
        let plate = rectangle_sketch(4.0, 3.0);
        let tree = vec![
            Feature::ExtrudeSketch {
                sketch: plate.clone(),
                depth: 2.0,
            },
            Feature::ExtrudeSketch {
                sketch: plate.clone(),
                depth: 1.0,
            },
        ];
        assert_eq!(
            rebuild(&tree, Tol::STANDARD),
            Err(FeatureTreeError::UnexpectedSolidFeature { index: 1 })
        );

        // ExtrudeSketchHoles is likewise base-only: neither after another
        // base, nor does a holes-extrude base accept a second solid.
        let holes_tree = vec![
            Feature::ExtrudeSketchHoles {
                sketch: plate.clone(),
                depth: 2.0,
            },
            Feature::ExtrudeSketchHoles {
                sketch: plate,
                depth: 1.0,
            },
        ];
        assert_eq!(
            rebuild(&holes_tree, Tol::STANDARD),
            Err(FeatureTreeError::UnexpectedSolidFeature { index: 1 })
        );
    }

    #[test]
    fn feature_errors_propagate_and_invalid_results_pass_through() {
        // Sketch failure is nested under Sketch.
        let tree = vec![Feature::ExtrudeSketch {
            sketch: Sketch::new(),
            depth: 1.0,
        }];
        assert_eq!(
            rebuild(&tree, Tol::STANDARD),
            Err(FeatureTreeError::Sketch(SketchFeatureError::Wire(
                WireError::Empty
            )))
        );
        // ... and through the holes paths too.
        let tree = vec![Feature::ExtrudeSketchHoles {
            sketch: Sketch::new(),
            depth: 1.0,
        }];
        assert_eq!(
            rebuild(&tree, Tol::STANDARD),
            Err(FeatureTreeError::Sketch(SketchFeatureError::Wire(
                WireError::Empty
            )))
        );
        let tree = vec![Feature::RevolveSketchHoles {
            sketch: Sketch::new(),
        }];
        assert_eq!(
            rebuild(&tree, Tol::STANDARD),
            Err(FeatureTreeError::Sketch(SketchFeatureError::Wire(
                WireError::Empty
            )))
        );

        // Invalid fillet radius propagates as Fillet(InvalidRadius).
        let tree = vec![
            Feature::ExtrudeSketch {
                sketch: rectangle_sketch(4.0, 3.0),
                depth: 2.0,
            },
            Feature::Fillet {
                edge: EdgeId(0),
                radius: 0.0,
            },
        ];
        assert!(matches!(
            rebuild(&tree, Tol::STANDARD),
            Err(FeatureTreeError::Fillet(FilletError::InvalidRadius { .. }))
        ));

        // An out-of-range edge id fails as a dangling reference.
        let tree = vec![
            Feature::ExtrudeSketch {
                sketch: rectangle_sketch(4.0, 3.0),
                depth: 2.0,
            },
            Feature::Fillet {
                edge: EdgeId(u32::MAX),
                radius: 0.5,
            },
        ];
        assert_eq!(
            rebuild(&tree, Tol::STANDARD),
            Err(FeatureTreeError::Fillet(FilletError::DanglingReference))
        );

        // InvalidResult from any underlying op passes through unwrapped.
        let errors = vec![ValidateError::DanglingEdgeCurve {
            edge: EdgeId(0),
            curve: CurveId(0),
        }];
        assert_eq!(
            FeatureTreeError::from(SketchFeatureError::InvalidResult(errors.clone())),
            FeatureTreeError::InvalidResult(errors.clone())
        );
        assert_eq!(
            FeatureTreeError::from(FilletError::InvalidResult(errors.clone())),
            FeatureTreeError::InvalidResult(errors.clone())
        );
        assert_eq!(
            FeatureTreeError::from(ChamferError::InvalidResult(errors.clone())),
            FeatureTreeError::InvalidResult(errors)
        );
    }
}
