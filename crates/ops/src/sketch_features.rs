//! Sketch features (Phase 7 integration): turn a solved
//! [`plumb_sketch::Sketch`] into a solid by extracting its single closed
//! wire and dispatching on the wire kind.
//!
//! * [`Wire::Polygon`] profiles extrude along +Z ([`extrude_wire`]) and
//!   revolve a full turn about the sketch Y axis (`x = 0`) ([`revolve_wire`]).
//!   Arcs in the sketch already appear in the polygon as chords with sagitta
//!   at most `tol.len`, so curved polygon profiles are polygonal
//!   approximations, not analytic arc faces.
//! * [`Wire::Circle`] profiles extrude as exact analytic cylinders
//!   ([`plumb_topo::cylinder_brep`], translated so the sketch centre lands
//!   at `(cx, cy)` and the solid spans `z = 0..depth`).
//! * A lone `Circle` wire cannot revolve via [`revolve_sketch`]: that
//!   single-wire entry point only accepts polygons and rejects circles
//!   with [`SketchFeatureError::UnsupportedCircleRevolve`].
//!   [`revolve_sketch_holes`] does support circle wires: a circle through
//!   `(cx, cy)` with radius `r` becomes the analytic torus obtained by
//!   revolving its disk about the Y axis (major radius `cx`, minor
//!   radius `r`, centre `(0, cy, 0)`, axis `+Y`). A circle centred at
//!   negative `cx`, or one crossing the axis (`cx - r < -tol.len`), would
//!   give a spindle/self-intersecting torus and is rejected with
//!   [`SketchFeatureError::CircleCrossesAxis`].
//!
//! [`extrude_sketch_general`] additionally extrudes the single wire in an
//! arbitrary frame (see [`crate::features::sweep_wire`]): polygon wires are
//! swept by the full `displacement` vector, while a circle wire becomes a
//! right circular cylinder of the sketch radius along that displacement
//! (see its docs for the exact semantics/limits).
//!
//! Only one closed wire is supported by [`extrude_sketch`]/[`revolve_sketch`]
//! (see [`plumb_sketch::extract_wire`]); a holed sketch passed to either
//! fails with [`WireError::MultipleWires`]. [`extrude_sketch_holes`]
//! additionally handles multi-loop sketches (holes and disjoint outers,
//! classified by [`plumb_sketch::extract_wires`]) by extruding each outer,
//! subtracting its holes with through-extruded tools, and unioning the
//! per-outer solids. [`revolve_sketch_holes`] is the revolve analogue:
//! each outer is revolved, each hole is subtracted with its own revolved
//! tool, and the per-outer solids are unioned (see its docs for the exact
//! hole semantics and limits).
//!
//! The circle extrusion path inherits the primitive's own fixed model
//! tolerance and dimension limits (`cylinder_brep` does not take the
//! caller's [`Tol`]); only its wire extraction uses `tol.len` (as the
//! endpoint-clustering tolerance). The polygon paths pass `tol` through
//! to `extrude_wire`/`revolve_wire` unchanged.

use std::fmt;

use plumb_math::{Quat, Tol, Transform, Vec2, Vec3};
use plumb_sketch::{Sketch, Wire, WireError, extract_wire, extract_wires};
use plumb_topo::{Brep, TopoError, ValidateError, validate};

use crate::boolean::BooleanError;
use crate::bsp::{BooleanOp, boolean_solids};

use crate::features::{FeatureError, extrude_wire, sweep_wire, validate_sweep_frame};
use crate::revolve::{RevolveError, revolve_wire};

/// Hole-tool overshoot per end, as a fraction of the extrusion depth.
const HOLE_TOOL_DEPTH_FRACTION: f64 = 0.01; // numeric-const: hole tool overshoot is 1% of depth per end
/// Hole-tool overshoot per end, as a multiple of the model length tolerance.
const HOLE_TOOL_TOL_FACTOR: f64 = 10.0; // numeric-const: hole tool overshoot is at least 10x Tol::len per end
/// Axial hole-tool overshoot per end for revolved polygon holes, as a
/// fraction of the outer profile's axial (y) extent.
const REVOLVE_HOLE_TOOL_FRACTION: f64 = 0.01; // numeric-const: revolved hole overshoot is 1% of axial extent per end
/// Axial hole-tool overshoot per end for revolved polygon holes, as a
/// multiple of the model length tolerance.
const REVOLVE_HOLE_TOOL_TOL_FACTOR: f64 = 10.0; // numeric-const: revolved hole overshoot is at least 10x Tol::len per end

/// Why building a solid from a sketch failed.
#[derive(Clone, Debug, PartialEq)]
pub enum SketchFeatureError {
    /// The sketch did not contain exactly one extractable closed wire.
    Wire(WireError),
    /// Polygon extrusion failed ([`extrude_wire`]).
    Extrude(FeatureError),
    /// Polygon revolution failed ([`revolve_wire`]).
    Revolve(RevolveError),
    /// The analytic cylinder for a circle profile could not be built.
    Topology(TopoError),
    /// A hole subtraction or outer union boolean failed (for multi-loop
    /// extrusion, see [`extrude_sketch_holes`]).
    Boolean(BooleanError),
    /// The circle extrusion result failed validation.
    InvalidResult(Vec<ValidateError>),
    /// A full circle wire was asked to revolve; see the module docs.
    UnsupportedCircleRevolve {
        /// Centre of the circle wire in sketch coordinates.
        center: Vec2,
        /// Radius of the circle wire.
        radius: f64,
    },
    /// A circle wire asked to revolve in [`revolve_sketch_holes`] is
    /// centred at negative `x`, or crosses the revolution axis
    /// (`center.x - radius < -tol.len`): revolving its disk would give a
    /// mirrored or spindle/self-intersecting torus rather than a torus
    /// solid bounded by [`plumb_topo::torus_brep`].
    CircleCrossesAxis {
        /// Centre of the circle wire in sketch coordinates.
        center: Vec2,
        /// Radius of the circle wire.
        radius: f64,
    },
}

impl fmt::Display for SketchFeatureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Wire(error) => write!(f, "sketch wire extraction failed: {error}"),
            Self::Extrude(error) => write!(f, "sketch extrusion failed: {error}"),
            Self::Revolve(error) => write!(f, "sketch revolution failed: {error}"),
            Self::Topology(error) => write!(f, "topology construction failed: {error}"),
            Self::Boolean(error) => write!(f, "boolean combination failed: {error}"),
            Self::InvalidResult(errors) => {
                write!(f, "the extruded result is invalid: ")?;
                for (index, error) in errors.iter().enumerate() {
                    if index > 0 {
                        write!(f, "; ")?;
                    }
                    write!(f, "{error}")?;
                }
                Ok(())
            }
            Self::UnsupportedCircleRevolve { center, radius } => write!(
                f,
                "a full circle wire (centre {center:?}, radius {radius}) cannot be revolved \
                 in this slice; only polygon wires revolve"
            ),
            Self::CircleCrossesAxis { center, radius } => write!(
                f,
                "a full circle wire (centre {center:?}, radius {radius}) cannot be revolved \
                 about the sketch Y axis: it is centred at negative x or crosses the axis, \
                 so its solid would be a spindle/self-intersecting torus"
            ),
        }
    }
}

impl std::error::Error for SketchFeatureError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Wire(error) => Some(error),
            Self::Extrude(error) => Some(error),
            Self::Revolve(error) => Some(error),
            Self::Topology(error) => Some(error),
            Self::Boolean(error) => Some(error),
            Self::InvalidResult(_)
            | Self::UnsupportedCircleRevolve { .. }
            | Self::CircleCrossesAxis { .. } => None,
        }
    }
}

impl From<WireError> for SketchFeatureError {
    fn from(error: WireError) -> Self {
        Self::Wire(error)
    }
}

impl From<FeatureError> for SketchFeatureError {
    fn from(error: FeatureError) -> Self {
        Self::Extrude(error)
    }
}

impl From<RevolveError> for SketchFeatureError {
    fn from(error: RevolveError) -> Self {
        Self::Revolve(error)
    }
}

impl From<TopoError> for SketchFeatureError {
    fn from(error: TopoError) -> Self {
        Self::Topology(error)
    }
}

impl From<BooleanError> for SketchFeatureError {
    fn from(error: BooleanError) -> Self {
        Self::Boolean(error)
    }
}

/// Extrude the single closed wire of `sketch` along +Z by `depth`.
///
/// Polygon wires go through [`extrude_wire`]; a lone circle wire becomes an
/// analytic cylinder of the given radius and height whose axis is the line
/// `x = cx, y = cy`, spanning `z = 0..depth`. `tol.len` is the wire
/// extraction tolerance (endpoint clustering and arc sagitta) and, for
/// polygons, the extrusion tolerance.
///
/// # Errors
///
/// Returns [`SketchFeatureError`] when the sketch has no single closed
/// wire, when `depth` is not positive and finite, or when the resulting
/// solid fails construction or validation.
pub fn extrude_sketch(sketch: &Sketch, depth: f64, tol: Tol) -> Result<Brep, SketchFeatureError> {
    if !(depth.is_finite() && depth > 0.0) {
        return Err(FeatureError::InvalidDepth { value: depth }.into());
    }
    let wire = extract_wire(sketch, tol.len)?;
    let solid = solid_for_wire(&wire, depth, tol, 0.0)?;
    validate(&solid).map_err(SketchFeatureError::InvalidResult)?;
    Ok(solid)
}

/// Shortest-arc rotation taking unit `from` to unit `to`.
///
/// `plumb_math::Quat` has no from-to helper, so this composes
/// `Quat::from_axis_angle` with axis `from × to` and angle
/// `atan2(|from × to|, from · to)`. Exactly antiparallel inputs (zero
/// cross product, negative dot) rotate by π about an arbitrary axis
/// perpendicular to `from`; parallel inputs give the identity. Non-finite
/// or zero inputs also give the identity — callers validate beforehand.
fn quat_from_unit_vectors(from: Vec3, to: Vec3) -> Quat {
    let (Some(from), Some(to)) = (from.normalized(), to.normalized()) else {
        return Quat::IDENTITY;
    };
    let dot = from.dot(to).clamp(-1.0, 1.0);
    let cross = from.cross(to);
    if cross.length_squared() == 0.0 {
        if dot > 0.0 {
            return Quat::IDENTITY;
        }
        let helper = if from.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
        return Quat::from_axis_angle(from.cross(helper), std::f64::consts::PI);
    }
    Quat::from_axis_angle(cross, cross.length().atan2(dot))
}

/// Extrude the single closed wire of `sketch` in an arbitrary frame by the
/// full `displacement` vector.
///
/// Sketch coordinates `(x, y)` map to `origin + u_axis * x + v_axis * y`
/// (axes used as given: lengths scale/shear the profile, orthogonality is
/// not required) and the solid is swept by `displacement` exactly as in
/// [`sweep_wire`] — `displacement` is a vector, not a direction-plus-length
/// pair. Polygon wires go through [`sweep_wire`], so their volume is
/// `signed_area × (u_axis × v_axis) · displacement` and left-handed /
/// in-plane frames are rejected.
///
/// Circle wires become an exact *right* circular cylinder
/// ([`plumb_topo::cylinder_brep`]): radius is the sketch radius as given,
/// height is `|displacement|`, the axis points along `displacement`, and
/// the base centre is the mapped centre `origin + u_axis * cx + v_axis *
/// cy`. The cylinder (built around +Z spanning `0..|displacement|`) is
/// placed with `Transform::from_parts(quat_from_unit_vectors(+Z,
/// displacement-hat), mapped_centre, 1.0)`; the twist about the axis is
/// whatever that shortest-arc rotation gives, which does not affect the
/// solid region. Volume is therefore `π r² |displacement|`. This coincides
/// with a literal sweep of the mapped circle exactly when `u_axis`/`v_axis`
/// are unit and orthogonal and `displacement` is parallel to `u_axis ×
/// v_axis`; for oblique sweeps or scaled/sheared axes the circle path is a
/// right cylinder along `displacement` (caps perpendicular to
/// `displacement`, radius unscaled), *not* the oblique/elliptic prism the
/// polygon path produces — an elliptic-cylinder surface is not
/// representable with the analytic cylinder surface used here. The frame
/// handedness/degeneracy checks are the same as the polygon path.
///
/// With `origin = 0`, `u_axis = +X`, `v_axis = +Y` and
/// `displacement = +Z * depth` this is exactly [`extrude_sketch`].
/// Multi-loop (holed) sketches are not handled here; use
/// [`extrude_sketch_holes`] for the axis-aligned holed path.
///
/// # Errors
///
/// Returns [`SketchFeatureError`] when the frame is invalid
/// ([`FeatureError::InvalidSweep`], checked before wire extraction as the
/// depth check is in [`extrude_sketch`]), when the sketch has no single
/// closed wire, or when the resulting solid fails construction or
/// validation.
pub fn extrude_sketch_general(
    sketch: &Sketch,
    origin: Vec3,
    u_axis: Vec3,
    v_axis: Vec3,
    displacement: Vec3,
    tol: Tol,
) -> Result<Brep, SketchFeatureError> {
    let frame = validate_sweep_frame(origin, u_axis, v_axis, displacement, tol)?;
    let wire = extract_wire(sketch, tol.len)?;
    let solid = match &wire {
        Wire::Polygon(points) => sweep_wire(points, origin, u_axis, v_axis, displacement, tol)?,
        Wire::Circle { center, radius } => {
            let direction = displacement
                .normalized()
                .ok_or(FeatureError::InvalidSweep)?;
            let base_centre = origin + u_axis * center.x + v_axis * center.y;
            let rotation = quat_from_unit_vectors(Vec3::Z, direction);
            let cylinder = plumb_topo::cylinder_brep(*radius, frame.displacement_length)?;
            cylinder.transformed(Transform::from_parts(rotation, base_centre, 1.0))
        }
    };
    validate(&solid).map_err(SketchFeatureError::InvalidResult)?;
    Ok(solid)
}

/// Extrude a multi-loop sketch (outers with holes) along +Z by `depth`.
///
/// Wires come from [`extract_wires`]: each outer is extruded to a solid
/// spanning `z = 0..depth`, each of its holes is subtracted with a tool
/// extruded through the full depth and overshooting both caps by
/// `margin = max(depth * HOLE_TOOL_DEPTH_FRACTION, tol.len *
/// HOLE_TOOL_TOL_FACTOR)` per end (`z = -margin..depth + margin`, so no
/// tool face is coplanar with a cap), and the per-outer solids are then
/// unioned. Subtracting per outer (rather than unioning all outers first)
/// keeps islands correct: an island outer inside a hole is not removed by
/// its parent's hole tool. Every polygon/circle combination of outer and
/// hole works, through the same [`boolean_solids`] Difference/Union.
/// Disjoint outers therefore yield a multi-shell solid (one shell per
/// outer, including any island inside another outer's hole).
///
/// A sketch with a single wire and no holes behaves exactly like
/// [`extrude_sketch`]. For revolving holed sketches see
/// [`revolve_sketch_holes`].
///
/// # Errors
///
/// Returns [`SketchFeatureError`] when wire extraction fails, when `depth`
/// is not positive and finite, when a hole subtraction or outer union
/// boolean fails (including an empty result, e.g. a hole covering its
/// whole outer), or when the final solid fails validation.
pub fn extrude_sketch_holes(
    sketch: &Sketch,
    depth: f64,
    tol: Tol,
) -> Result<Brep, SketchFeatureError> {
    if !(depth.is_finite() && depth > 0.0) {
        return Err(FeatureError::InvalidDepth { value: depth }.into());
    }
    let set = extract_wires(sketch, tol.len)?;
    let margin = (depth * HOLE_TOOL_DEPTH_FRACTION).max(tol.len * HOLE_TOOL_TOL_FACTOR);
    let tool_depth = depth + 2.0 * margin;

    let mut combined: Option<Brep> = None;
    for (outer, holes) in set.outers.iter().zip(&set.holes) {
        let mut solid = solid_for_wire(outer, depth, tol, 0.0)?;
        for hole in holes {
            let tool = solid_for_wire(hole, tool_depth, tol, -margin)?;
            solid = boolean_solids(&solid, &tool, BooleanOp::Difference, tol)?;
        }
        combined = Some(match combined {
            None => solid,
            Some(previous) => boolean_solids(&previous, &solid, BooleanOp::Union, tol)?,
        });
    }
    let result = combined.ok_or(SketchFeatureError::Wire(WireError::Empty))?;
    validate(&result).map_err(SketchFeatureError::InvalidResult)?;
    Ok(result)
}

/// Build the extrusion solid of one wire spanning `z = z_min..z_min+depth`:
/// polygons via [`extrude_wire`] (then translated along Z), circles as an
/// analytic cylinder placed at the sketch centre.
fn solid_for_wire(
    wire: &Wire,
    depth: f64,
    tol: Tol,
    z_min: f64,
) -> Result<Brep, SketchFeatureError> {
    let solid = match wire {
        Wire::Polygon(points) => extrude_wire(points, depth, tol)?,
        Wire::Circle { center, radius } => {
            // `cylinder_brep` spans z = 0..height around the origin (it is
            // NOT centred on z = 0), so the placement translation is
            // (cx, cy, z_min) and the result spans z = z_min..z_min+depth,
            // matching the polygon extrusion range.
            let cylinder = plumb_topo::cylinder_brep(*radius, depth)?;
            cylinder.transformed(Transform::from_translation(Vec3::new(
                center.x, center.y, z_min,
            )))
        }
    };
    Ok(if z_min != 0.0 && matches!(wire, Wire::Polygon(_)) {
        solid.transformed(Transform::from_translation(Vec3::new(0.0, 0.0, z_min)))
    } else {
        solid
    })
}

/// Revolve the single closed wire of `sketch` a full 360 degrees about the
/// sketch Y axis (`x = 0`), where the profile `x` is the radius. See
/// [`revolve_wire`] for the polygon profile rules (counter-clockwise,
/// non-negative radius, axis points snapped within tolerance).
///
/// # Errors
///
/// Returns [`SketchFeatureError`] when the sketch has no single closed
/// wire, when the wire is a full circle
/// ([`SketchFeatureError::UnsupportedCircleRevolve`]), or when the
/// resulting solid fails construction or validation.
pub fn revolve_sketch(sketch: &Sketch, tol: Tol) -> Result<Brep, SketchFeatureError> {
    match extract_wire(sketch, tol.len)? {
        Wire::Polygon(points) => Ok(revolve_wire(&points, tol)?),
        Wire::Circle { center, radius } => {
            Err(SketchFeatureError::UnsupportedCircleRevolve { center, radius })
        }
    }
}

/// Axial (sketch `y`) range of a wire: `(y_min, y_max)`.
fn wire_axial_range(wire: &Wire) -> (f64, f64) {
    match wire {
        Wire::Polygon(points) => {
            let mut y_min = f64::INFINITY;
            let mut y_max = f64::NEG_INFINITY;
            for point in points {
                y_min = y_min.min(point.y);
                y_max = y_max.max(point.y);
            }
            (y_min, y_max)
        }
        Wire::Circle { center, radius } => (center.y - radius, center.y + radius),
    }
}

/// Revolve one circle wire into its analytic torus solid.
///
/// Sketch `(x, y)` maps to world `(x, y, 0)` and the revolution axis is
/// the world Y axis, so the torus centre is `(0, cy, 0)`, its axis is
/// `+Y`, the major radius is `cx` and the minor radius is `r`.
/// [`plumb_topo::torus_brep`] builds the torus about `+Z` at the origin,
/// so it is placed with the shortest-arc rotation `+Z -> +Y` and the
/// translation `(0, cy, 0)`.
fn revolve_circle_wire(center: Vec2, radius: f64, tol: Tol) -> Result<Brep, SketchFeatureError> {
    if center.x < 0.0 || center.x - radius < -tol.len {
        return Err(SketchFeatureError::CircleCrossesAxis { center, radius });
    }
    let torus = plumb_topo::torus_brep(center.x, radius)?;
    let rotation = quat_from_unit_vectors(Vec3::Z, Vec3::Y);
    Ok(torus.transformed(Transform::from_parts(
        rotation,
        Vec3::new(0.0, center.y, 0.0),
        1.0,
    )))
}

/// Revolve one wire (an outer, or a circle hole) into a solid.
fn revolve_solid_for_wire(wire: &Wire, tol: Tol) -> Result<Brep, SketchFeatureError> {
    match wire {
        Wire::Polygon(points) => Ok(revolve_wire(points, tol)?),
        Wire::Circle { center, radius } => revolve_circle_wire(*center, *radius, tol),
    }
}

/// Extend a polygon hole's extreme vertices axially past its outer.
///
/// Only vertices at the polygon's minimum `y` (within `tol.len`) move,
/// and only when that minimum touches or reaches beyond the outer's
/// minimum (within `tol.len`); they are set to `outer_y_min - margin`.
/// Symmetrically for the maximum. Interior vertices keep their
/// coordinates, so for a rectangle the side edges simply lengthen; for
/// a general polygon the result may self-intersect, in which case
/// [`revolve_wire`]'s own checks reject it and the caller sees a
/// [`SketchFeatureError::Revolve`] error.
fn extended_hole_polygon(
    points: &[Vec2],
    outer_y_min: f64,
    outer_y_max: f64,
    margin: f64,
    tol: Tol,
) -> Vec<Vec2> {
    let y_min = points.iter().map(|p| p.y).fold(f64::INFINITY, f64::min);
    let y_max = points.iter().map(|p| p.y).fold(f64::NEG_INFINITY, f64::max);
    let extend_low = y_min <= outer_y_min + tol.len;
    let extend_high = y_max >= outer_y_max - tol.len;
    if !extend_low && !extend_high {
        return points.to_vec();
    }
    points
        .iter()
        .map(|point| {
            if extend_low && point.y <= y_min + tol.len {
                Vec2::new(point.x, outer_y_min - margin)
            } else if extend_high && point.y >= y_max - tol.len {
                Vec2::new(point.x, outer_y_max + margin)
            } else {
                *point
            }
        })
        .collect()
}

/// Build the revolved subtraction tool for one hole of `outer`.
///
/// * Polygon holes strictly inside the outer's axial range are revolved
///   as-is: subtracting the tool leaves a blind (enclosed) toroidal
///   void, which is exactly the solid obtained by revolving the profile
///   region `outer - hole`.
/// * Polygon holes whose `y` range touches or reaches beyond the
///   outer's axial range are first extended axially by
///   [`extended_hole_polygon`] so the tool pokes past both outer caps
///   it reaches (no tool face coplanar with a cap), turning the void
///   into a through opening there. The extension moves only the
///   extreme vertices; if that makes the polygon self-intersecting the
///   revolve fails and the error propagates.
/// * Circle holes are revolved as-is (a torus tool about the sketch Y
///   axis). A circle hole tangent to an outer cap therefore stays
///   tangent in the tool, and the boolean may fail on the tangency.
fn revolve_hole_tool(outer: &Wire, hole: &Wire, tol: Tol) -> Result<Brep, SketchFeatureError> {
    match hole {
        Wire::Circle { .. } => revolve_solid_for_wire(hole, tol),
        Wire::Polygon(points) => {
            let (outer_y_min, outer_y_max) = wire_axial_range(outer);
            let axial_extent = outer_y_max - outer_y_min;
            let margin = (axial_extent * REVOLVE_HOLE_TOOL_FRACTION)
                .max(tol.len * REVOLVE_HOLE_TOOL_TOL_FACTOR);
            let extended = extended_hole_polygon(points, outer_y_min, outer_y_max, margin, tol);
            Ok(revolve_wire(&extended, tol)?)
        }
    }
}

/// Revolve a multi-loop sketch a full 360 degrees about the sketch Y
/// axis (`x = 0`), where the profile `x` is the radius.
///
/// Wires come from [`extract_wires`]: each outer is revolved to a solid
/// (polygon outers via [`revolve_wire`], circle outers as the analytic
/// torus described in the module docs), each of its holes is subtracted
/// with a revolved tool (see `revolve_hole_tool` for the exact hole
/// semantics: strictly interior holes leave a blind void, polygon holes
/// touching or crossing the outer's axial caps are extended past those
/// caps and so open through there, circle holes are subtracted as-is),
/// and the per-outer solids are unioned. Subtracting per outer (rather
/// than unioning all outers first) keeps islands correct: an island
/// outer inside a hole is not removed by its parent's hole tool.
/// Disjoint outers therefore yield a multi-shell solid (one shell per
/// outer, including any island inside another outer's hole).
///
/// A sketch with a single polygon wire and no holes behaves exactly like
/// [`revolve_sketch`]; a single circle wire (no holes) yields its torus
/// solid instead of [`revolve_sketch`]'s
/// [`SketchFeatureError::UnsupportedCircleRevolve`].
///
/// Limits, beyond those of [`revolve_wire`] and the boolean kernel:
///
/// * Hole classification is [`extract_wires`]'s. A *touching* bore
///   profile (a bore rectangle sharing a full edge segment with the
///   outer profile, drawn once per rectangle) merges into a single
///   outer wire — the C-shaped tube profile — and revolves directly,
///   with no hole tool. A shared edge drawn only once, a point-only
///   touch, or crossing wires still surface as
///   `SketchFeatureError::Wire` (`BranchingWire`); strictly interior
///   holes are unaffected.
/// * The axial extension of a polygon hole moves only its extreme
///   vertices; for non-convex holes that can self-intersect, which is
///   reported as a [`SketchFeatureError::Revolve`] error rather than
///   repaired.
/// * Circle wires crossing the axis (including any centred at negative
///   `x`) are rejected with [`SketchFeatureError::CircleCrossesAxis`];
///   circle holes tangent to an outer cap are subtracted as-is.
/// * The boolean kernel may reject an extended polygon tool whose
///   intersection circles land on an *annular* end face (a pipe profile
///   `x = r_in..r_out`): splitting that annulus face is currently
///   [`BooleanError::UnsupportedArrangement`], whereas the same tool
///   through a disk cap (a profile reaching the axis) works.
///
/// # Errors
///
/// Returns [`SketchFeatureError`] when wire extraction fails, when a
/// circle wire crosses the axis, when a revolve fails (including an
/// extended hole polygon that self-intersects), when a hole subtraction
/// or outer union boolean fails (including an empty result, e.g. a hole
/// covering its whole outer), or when the final solid fails validation.
pub fn revolve_sketch_holes(sketch: &Sketch, tol: Tol) -> Result<Brep, SketchFeatureError> {
    let set = extract_wires(sketch, tol.len)?;

    let mut combined: Option<Brep> = None;
    for (outer, holes) in set.outers.iter().zip(&set.holes) {
        let mut solid = revolve_solid_for_wire(outer, tol)?;
        for hole in holes {
            let tool = revolve_hole_tool(outer, hole, tol)?;
            solid = boolean_solids(&solid, &tool, BooleanOp::Difference, tol)?;
        }
        combined = Some(match combined {
            None => solid,
            Some(previous) => boolean_solids(&previous, &solid, BooleanOp::Union, tol)?,
        });
    }
    let result = combined.ok_or(SketchFeatureError::Wire(WireError::Empty))?;
    validate(&result).map_err(SketchFeatureError::InvalidResult)?;
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_sketch::{Constraint, Entity, PointRef, solve};
    use std::f64::consts::PI;

    fn line(x1: f64, y1: f64, x2: f64, y2: f64) -> Entity {
        Entity::Line {
            start: Vec2::new(x1, y1),
            end: Vec2::new(x2, y2),
        }
    }

    fn mass(brep: &Brep) -> plumb_topo::MassProperties {
        plumb_topo::validate(brep).expect("solid validates");
        plumb_topo::mass_properties(brep).expect("mass properties")
    }

    /// Sketch of raw (unsolved) rectangle-loop entities with corners
    /// `(x0, y0)`--`(x1, y1)`, appended to `sketch`.
    fn push_rect(sketch: &mut Sketch, x0: f64, y0: f64, x1: f64, y1: f64) {
        sketch.push(line(x0, y0, x1, y0));
        sketch.push(line(x1, y0, x1, y1));
        sketch.push(line(x1, y1, x0, y1));
        sketch.push(line(x0, y1, x0, y0));
    }

    fn assert_volume_rel(brep: &Brep, expected: f64) {
        let volume = mass(brep).volume;
        let rel_err = (volume - expected).abs() / expected;
        assert!(
            rel_err < 1e-7, // numeric-const: analytic volume bound for boolean-combined solids
            "volume {volume} vs analytic {expected} (rel err {rel_err})"
        );
    }

    /// Fully constrained 40 x 25 rectangle plate: 4 coincident corners,
    /// 2 horizontal + 2 vertical edges, width/height distances and an
    /// origin anchor pin the shape with no remaining DOF.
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

    #[test]
    fn bracket_rebuild_is_bit_deterministic_and_matches_analytic_plate() {
        // Perturbed start: every corner is off, coincident endpoints apart.
        let mut perturbed = Sketch::new();
        perturbed.push(line(0.4, -0.3, 40.6, 0.5));
        perturbed.push(line(39.5, 0.2, 40.4, 25.6));
        perturbed.push(line(40.7, 24.5, -0.5, 25.4));
        perturbed.push(line(0.3, 25.8, -0.4, -0.6));
        let constraints = plate_constraints();

        // Build the bracket twice by independent solves from the same
        // perturbed input, and extrude the first solved sketch twice.
        let (solved_a, report_a) = solve(&perturbed, &constraints).expect("plate solves");
        assert!(report_a.converged && report_a.iterations > 0);
        let (solved_b, report_b) = solve(&perturbed, &constraints).expect("plate re-solves");
        assert!(report_b.converged);

        // Deterministic solve: identical parameters, bit for bit.
        let bits_a: Vec<u64> = solved_a.params().iter().map(|v| v.to_bits()).collect();
        let bits_b: Vec<u64> = solved_b.params().iter().map(|v| v.to_bits()).collect();
        assert_eq!(bits_a, bits_b, "independent solves must be bit-identical");

        let depth = 6.0;
        let first = extrude_sketch(&solved_a, depth, Tol::STANDARD).expect("first extrude");
        let second = extrude_sketch(&solved_a, depth, Tol::STANDARD).expect("second extrude");
        let rebuilt = extrude_sketch(&solved_b, depth, Tol::STANDARD).expect("rebuilt extrude");

        // Identical rebuilds: exact volume equality, bit for bit.
        let volumes = [&first, &second, &rebuilt]
            .iter()
            .map(|brep| mass(brep).volume)
            .collect::<Vec<f64>>();
        assert_eq!(volumes[0], volumes[1]);
        assert_eq!(volumes[0].to_bits(), volumes[1].to_bits());
        assert_eq!(volumes[0].to_bits(), volumes[2].to_bits());

        // Analytic plate volume: 40 * 25 * 6. The solved corners carry
        // solver-residual error (far below Tol::STANDARD.len clustering),
        // so agreement is to a tight relative tolerance, not bitwise.
        let expected = 40.0 * 25.0 * depth;
        let rel_err = (volumes[0] - expected).abs() / expected;
        assert!(
            rel_err < 1e-7, // numeric-const: solved-corner residual bound for the analytic check
            "volume {} vs analytic {expected} (rel err {rel_err})",
            volumes[0]
        );
    }

    #[test]
    fn flange_circle_sketch_extrudes_to_exact_cylinder() {
        let mut sketch = Sketch::new();
        sketch.push(Entity::Circle {
            center: Vec2::new(3.0, -2.0),
            radius: 5.0,
        });
        let depth = 4.0;
        let brep = extrude_sketch(&sketch, depth, Tol::STANDARD).expect("flange extrudes");
        assert_eq!(brep.faces.len(), 3);

        let props = mass(&brep);
        let expected = PI * 25.0 * depth;
        assert!(
            (props.volume - expected).abs() / expected < 1e-12, // numeric-const: analytic cylinder quadrature bound
            "volume {} vs {expected}",
            props.volume
        );
        // Centre offset in the sketch plane, axis span z = 0..depth:
        // every (seam) vertex lies on the offset circle at z = 0 or z = depth.
        let mut zs: Vec<f64> = Vec::new();
        for vertex in &brep.vertices {
            let p = vertex.point;
            let radial = ((p.x - 3.0).powi(2) + (p.y + 2.0).powi(2)).sqrt();
            assert!(
                (radial - 5.0).abs() < 1e-9, // numeric-const: vertex placement bound
                "vertex {p:?} radial distance {radial}"
            );
            zs.push(p.z);
        }
        zs.sort_by(|a, b| a.total_cmp(b));
        assert_eq!(zs, vec![0.0, depth]);

        // The mass centroid shifts by exactly the placement translation
        // relative to the raw cylinder. (Absolute centroid values are not
        // asserted: `mass_properties` currently biases a cylinder
        // centroid by -radius along the surface e1 direction — observed
        // (0, -5, 2) for a raw r=5 cylinder — while volume/area are exact.
        // The bias is translation-invariant, so it cancels in the delta.)
        let raw = mass(&plumb_topo::cylinder_brep(5.0, depth).expect("raw cylinder"));
        let delta = props.centroid - raw.centroid;
        assert!((delta.x - 3.0).abs() < 1e-9, "{delta:?}"); // numeric-const: centroid placement bound
        assert!((delta.y + 2.0).abs() < 1e-9, "{delta:?}"); // numeric-const: centroid placement bound
        assert!(delta.z.abs() < 1e-9, "{delta:?}"); // numeric-const: centroid placement bound
    }

    #[test]
    fn polygon_sketch_revolves_about_sketch_y_axis() {
        // Rectangle on the axis: radius 0..2, height 0..3 along Y.
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 0.0));
        sketch.push(line(2.0, 0.0, 2.0, 3.0));
        sketch.push(line(2.0, 3.0, 0.0, 3.0));
        sketch.push(line(0.0, 3.0, 0.0, 0.0));
        let brep = revolve_sketch(&sketch, Tol::STANDARD).expect("revolve");
        let expected = PI * 4.0 * 3.0;
        let volume = mass(&brep).volume;
        assert!(
            (volume - expected).abs() / expected < 1e-12, // numeric-const: analytic cylinder quadrature bound
            "{volume} vs {expected}"
        );
    }

    #[test]
    fn circle_sketch_revolve_is_a_clear_error_not_a_faceted_torus() {
        let mut sketch = Sketch::new();
        sketch.push(Entity::Circle {
            center: Vec2::new(10.0, 0.0),
            radius: 3.0,
        });
        let error = revolve_sketch(&sketch, Tol::STANDARD).expect_err("circle revolve rejected");
        assert_eq!(
            error,
            SketchFeatureError::UnsupportedCircleRevolve {
                center: Vec2::new(10.0, 0.0),
                radius: 3.0,
            }
        );
        assert!(!format!("{error}").is_empty());
    }

    #[test]
    fn wire_and_depth_errors_are_preserved() {
        // Empty sketch.
        assert_eq!(
            extrude_sketch(&Sketch::new(), 1.0, Tol::STANDARD),
            Err(SketchFeatureError::Wire(WireError::Empty))
        );

        // Open chain: missing the fourth side.
        let mut open = Sketch::new();
        open.push(line(0.0, 0.0, 2.0, 0.0));
        open.push(line(2.0, 0.0, 2.0, 3.0));
        open.push(line(2.0, 3.0, 0.0, 3.0));
        assert_eq!(
            revolve_sketch(&open, Tol::STANDARD),
            Err(SketchFeatureError::Wire(WireError::OpenWire))
        );

        // Invalid depth is rejected before either wire path, circles too.
        let mut circle = Sketch::new();
        circle.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 1.0,
        });
        assert!(matches!(
            extrude_sketch(&circle, 0.0, Tol::STANDARD),
            Err(SketchFeatureError::Extrude(
                FeatureError::InvalidDepth { .. }
            ))
        ));
        assert!(matches!(
            extrude_sketch(&open, f64::NAN, Tol::STANDARD),
            Err(SketchFeatureError::Extrude(
                FeatureError::InvalidDepth { .. }
            ))
        ));
    }

    #[test]
    fn plate_with_circular_hole_extrudes_to_analytic_volume() {
        // 40x25 plate, circular through-hole r=3, depth 6 (raw entities).
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 0.0, 0.0, 40.0, 25.0);
        sketch.push(Entity::Circle {
            center: Vec2::new(20.0, 12.5),
            radius: 3.0,
        });
        let brep = extrude_sketch_holes(&sketch, 6.0, Tol::STANDARD).expect("plate extrudes");
        assert_eq!(brep.shells.len(), 1);
        assert_volume_rel(&brep, (1000.0 - PI * 9.0) * 6.0);
    }

    #[test]
    fn plate_with_rectangular_hole_extrudes_to_analytic_volume() {
        // 40x25 plate, 10x10 rectangular through-hole, depth 6.
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 0.0, 0.0, 40.0, 25.0);
        push_rect(&mut sketch, 10.0, 5.0, 20.0, 15.0);
        let brep = extrude_sketch_holes(&sketch, 6.0, Tol::STANDARD).expect("plate extrudes");
        assert_eq!(brep.shells.len(), 1);
        assert_volume_rel(&brep, (1000.0 - 100.0) * 6.0);
    }

    #[test]
    fn two_disjoint_squares_extrude_to_two_shells_with_summed_volume() {
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 0.0, 0.0, 10.0, 10.0);
        push_rect(&mut sketch, 20.0, 0.0, 30.0, 10.0);
        let brep = extrude_sketch_holes(&sketch, 2.0, Tol::STANDARD).expect("two squares");
        assert_eq!(brep.shells.len(), 2);
        assert_volume_rel(&brep, (100.0 + 100.0) * 2.0);
    }

    // Note: circle-outer + polygon-hole is covered at the wire level
    // (plumb-sketch classification tests). The equivalent ops boolean
    // (arrangement cylinder-minus-prism) is correct but takes over a minute
    // in a debug build, so it is not repeated as an ops test here.

    #[test]
    fn nested_island_survives_its_parents_hole() {
        // 40x40 outer, 30x30 hole, 20x20 island inside the hole, depth 1:
        // material = (1600 - 900) + 400, as two shells.
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 0.0, 0.0, 40.0, 40.0);
        push_rect(&mut sketch, 5.0, 5.0, 35.0, 35.0);
        push_rect(&mut sketch, 10.0, 10.0, 30.0, 30.0);
        let brep = extrude_sketch_holes(&sketch, 1.0, Tol::STANDARD).expect("nested extrudes");
        assert_eq!(brep.shells.len(), 2);
        assert_volume_rel(&brep, 700.0 + 400.0);
    }

    #[test]
    fn holed_extrude_agrees_with_plain_extrude_without_holes() {
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 0.0, 0.0, 40.0, 25.0);
        let plain = extrude_sketch(&sketch, 6.0, Tol::STANDARD).expect("plain extrude");
        let holed = extrude_sketch_holes(&sketch, 6.0, Tol::STANDARD).expect("holes extrude");
        assert_eq!(mass(&plain).volume, mass(&holed).volume);
        // Invalid depth is rejected before wire extraction, as in the
        // single-wire path.
        assert!(matches!(
            extrude_sketch_holes(&sketch, 0.0, Tol::STANDARD),
            Err(SketchFeatureError::Extrude(
                FeatureError::InvalidDepth { .. }
            ))
        ));
    }

    /// Pappus volume (2 * pi * centroid_radius * signed_area) of a CCW
    /// polygon profile, via the shoelace area and centroid formulas.
    fn polygon_pappus_volume(points: &[(f64, f64)]) -> f64 {
        let mut twice_area = 0.0;
        let mut cx_sum = 0.0;
        for (i, &(x0, y0)) in points.iter().enumerate() {
            let (x1, y1) = points[(i + 1) % points.len()];
            let cross = x0 * y1 - x1 * y0;
            twice_area += cross;
            cx_sum += (x0 + x1) * cross;
        }
        let area = twice_area * 0.5;
        let centroid_x = cx_sum / (6.0 * area);
        2.0 * PI * centroid_x * area
    }

    #[test]
    fn donut_circles_revolve_to_hollow_torus_shell() {
        // Outer circle centre (10, 0) r=4, coaxial bore circle r=2: the
        // profile region is the annulus between the two disks, so the
        // solid is torus(10, 4) minus torus(10, 2) as solids.
        let mut sketch = Sketch::new();
        sketch.push(Entity::Circle {
            center: Vec2::new(10.0, 0.0),
            radius: 4.0,
        });
        sketch.push(Entity::Circle {
            center: Vec2::new(10.0, 0.0),
            radius: 2.0,
        });
        let tol = Tol::new(1e-5, plumb_math::TOL_ANG); // numeric-const: loosest valid tolerance keeps the torus boolean fast
        let brep = revolve_sketch_holes(&sketch, tol).expect("donut revolves");
        let expected = 2.0 * PI * PI * 10.0 * (16.0 - 4.0);
        assert_volume_rel(&brep, expected);
    }

    #[test]
    fn circle_outer_alone_revolves_to_analytic_torus() {
        // Centre (10, 2) r=3: torus centre (0, 2, 0), axis +Y, major 10,
        // minor 3; volume 2*pi^2 * R * r^2.
        let mut sketch = Sketch::new();
        sketch.push(Entity::Circle {
            center: Vec2::new(10.0, 2.0),
            radius: 3.0,
        });
        let brep = revolve_sketch_holes(&sketch, Tol::STANDARD).expect("circle revolves");
        assert_volume_rel(&brep, 2.0 * PI * PI * 10.0 * 9.0);
        assert!(!brep.vertices.is_empty());
        for vertex in &brep.vertices {
            let p = vertex.point;
            let radial = (p.x * p.x + p.z * p.z).sqrt();
            let dist = ((radial - 10.0).powi(2) + (p.y - 2.0).powi(2)).sqrt();
            assert!(
                (dist - 3.0).abs() < 1e-9,
                "vertex {p:?} tube distance {dist}"
            ); // numeric-const: torus placement bound
        }
    }

    #[test]
    fn polygon_outer_with_rectangular_hole_revolves_to_pappus_difference() {
        // Outer rectangle x=2..6, y=0..5 with a strictly interior
        // rectangular hole x=3..5, y=1..4. The hole is subtracted as-is
        // (a blind toroidal void); volume is the Pappus difference.
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 2.0, 0.0, 6.0, 5.0);
        push_rect(&mut sketch, 3.0, 1.0, 5.0, 4.0);
        let brep = revolve_sketch_holes(&sketch, Tol::STANDARD).expect("holed profile revolves");
        let outer = polygon_pappus_volume(&[(2.0, 0.0), (6.0, 0.0), (6.0, 5.0), (2.0, 5.0)]);
        let hole = polygon_pappus_volume(&[(3.0, 1.0), (5.0, 1.0), (5.0, 4.0), (3.0, 4.0)]);
        assert_volume_rel(&brep, outer - hole);
    }

    #[test]
    fn polygon_hole_reaching_past_outer_cap_is_extended_through_it() {
        // Outer x=0..6, y=0..5 (a solid cylinder); hole x=3..5, y=-1..4
        // reaches past the bottom cap only. Its extreme (bottom)
        // vertices are moved to y = -margin, so the void opens through
        // the bottom cap and stays blind at the top (y=4). Material
        // removed is the tool intersected with the outer: profile
        // x=3..5, y=0..4.
        // Lines are pushed starting at the interior corner (5, 4) so
        // the hole wire's sample point classifies it as a hole.
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 0.0, 0.0, 6.0, 5.0);
        sketch.push(line(5.0, 4.0, 3.0, 4.0));
        sketch.push(line(3.0, 4.0, 3.0, -1.0));
        sketch.push(line(3.0, -1.0, 5.0, -1.0));
        sketch.push(line(5.0, -1.0, 5.0, 4.0));
        let brep = revolve_sketch_holes(&sketch, Tol::STANDARD).expect("extended hole revolves");
        let outer = polygon_pappus_volume(&[(0.0, 0.0), (6.0, 0.0), (6.0, 5.0), (0.0, 5.0)]);
        let removed = polygon_pappus_volume(&[(3.0, 0.0), (5.0, 0.0), (5.0, 4.0), (3.0, 4.0)]);
        assert_volume_rel(&brep, outer - removed);
    }

    #[test]
    fn single_polygon_revolve_holes_agrees_with_revolve_sketch() {
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 0.0, 0.0, 2.0, 3.0);
        let plain = revolve_sketch(&sketch, Tol::STANDARD).expect("plain revolve");
        let holed = revolve_sketch_holes(&sketch, Tol::STANDARD).expect("holes revolve");
        assert_eq!(mass(&plain).volume, mass(&holed).volume);
    }

    #[test]
    fn touching_bore_profile_revolves_as_merged_c_profile() {
        // Outer rectangle (2,0)-(12,20) with a bore rectangle
        // (5,0)-(9,11) sharing the bottom edge segment x in [5,9]
        // (drawn once per rectangle): extract_wires merges them into
        // the single C-shaped tube profile.
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 2.0, 0.0, 12.0, 20.0);
        push_rect(&mut sketch, 5.0, 0.0, 9.0, 11.0);
        let brep = revolve_sketch_holes(&sketch, Tol::STANDARD).expect("touching bore revolve");
        let merged = [
            (2.0, 0.0),
            (5.0, 0.0),
            (5.0, 11.0),
            (9.0, 11.0),
            (9.0, 0.0),
            (12.0, 0.0),
            (12.0, 20.0),
            (2.0, 20.0),
        ];
        assert_volume_rel(&brep, polygon_pappus_volume(&merged));
        // And it equals revolving the equivalent single C-polygon.
        let mut c_sketch = Sketch::new();
        for w in merged.windows(2) {
            c_sketch.push(line(w[0].0, w[0].1, w[1].0, w[1].1));
        }
        c_sketch.push(line(2.0, 20.0, 2.0, 0.0));
        let direct = revolve_sketch(&c_sketch, Tol::STANDARD).expect("C-profile revolve");
        assert_eq!(mass(&brep).volume, mass(&direct).volume);
    }

    #[test]
    fn touching_bore_profile_extrudes_as_merged_c_profile() {
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 2.0, 0.0, 12.0, 20.0);
        push_rect(&mut sketch, 5.0, 0.0, 9.0, 11.0);
        let depth = 3.0;
        let brep =
            extrude_sketch_holes(&sketch, depth, Tol::STANDARD).expect("touching bore extrude");
        // Merged profile area: outer 10x20 minus bore 4x11.
        let expected = (10.0 * 20.0 - 4.0 * 11.0) * depth;
        assert_volume_rel(&brep, expected);
    }

    #[test]
    fn circle_crossing_axis_is_rejected() {
        // Centred at negative x.
        let mut negative = Sketch::new();
        negative.push(Entity::Circle {
            center: Vec2::new(-10.0, 0.0),
            radius: 4.0,
        });
        assert_eq!(
            revolve_sketch_holes(&negative, Tol::STANDARD),
            Err(SketchFeatureError::CircleCrossesAxis {
                center: Vec2::new(-10.0, 0.0),
                radius: 4.0,
            })
        );
        // Centred on the positive side but crossing the axis (spindle).
        let mut spindle = Sketch::new();
        spindle.push(Entity::Circle {
            center: Vec2::new(2.0, 0.0),
            radius: 4.0,
        });
        assert!(matches!(
            revolve_sketch_holes(&spindle, Tol::STANDARD),
            Err(SketchFeatureError::CircleCrossesAxis { .. })
        ));
    }

    #[test]
    fn two_disjoint_polygon_outers_revolve_to_summed_volume() {
        // Radially disjoint profiles about the same axis: volumes add.
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 2.0, 0.0, 3.0, 2.0);
        push_rect(&mut sketch, 5.0, 0.0, 6.0, 2.0);
        let brep = revolve_sketch_holes(&sketch, Tol::STANDARD).expect("two outers revolve");
        assert_eq!(brep.shells.len(), 2);
        let first = polygon_pappus_volume(&[(2.0, 0.0), (3.0, 0.0), (3.0, 2.0), (2.0, 2.0)]);
        let second = polygon_pappus_volume(&[(5.0, 0.0), (6.0, 0.0), (6.0, 2.0), (5.0, 2.0)]);
        assert_volume_rel(&brep, first + second);
    }

    #[test]
    fn circle_general_frame_extrudes_to_exact_cylinder_along_displacement() {
        // Centre (1, 2), radius 2; frame origin (5, -1, 2) with u = +X,
        // v = +Y maps the centre to (6, 1, 2). Displacement (1, 2, 2) has
        // length 3, so the right cylinder volume is pi * 2^2 * 3.
        let mut sketch = Sketch::new();
        sketch.push(Entity::Circle {
            center: Vec2::new(1.0, 2.0),
            radius: 2.0,
        });
        let displacement = Vec3::new(1.0, 2.0, 2.0);
        let brep = extrude_sketch_general(
            &sketch,
            Vec3::new(5.0, -1.0, 2.0),
            Vec3::X,
            Vec3::Y,
            displacement,
            Tol::STANDARD,
        )
        .expect("general circle extrude");
        assert_eq!(brep.faces.len(), 3);
        let expected = PI * 4.0 * 3.0;
        let volume = mass(&brep).volume;
        assert!(
            (volume - expected).abs() / expected < 1e-12, // numeric-const: analytic cylinder quadrature bound
            "volume {volume} vs {expected}"
        );
        // Every vertex sits on the base/top circle: radial distance 2
        // from the axis through (6, 1, 2) along displacement, at axial
        // coordinate 0 or |displacement| = 3.
        let centre = Vec3::new(6.0, 1.0, 2.0);
        let axis = displacement.normalized().expect("unit displacement");
        assert!(!brep.vertices.is_empty());
        for vertex in &brep.vertices {
            let rel = vertex.point - centre;
            let axial = rel.dot(axis);
            let radial = (rel - axis * axial).length();
            assert!(
                (radial - 2.0).abs() < 1e-9, // numeric-const: vertex placement bound
                "vertex {:?} radial distance {radial}",
                vertex.point
            );
            assert!(
                axial.abs() < 1e-9 || (axial - 3.0).abs() < 1e-9, // numeric-const: vertex placement bound
                "vertex {:?} axial coordinate {axial}",
                vertex.point
            );
        }
    }

    #[test]
    fn polygon_general_frame_sweeps_and_matches_axis_aligned_extrude() {
        let mut sketch = Sketch::new();
        push_rect(&mut sketch, 0.0, 0.0, 2.0, 3.0);

        // Identity frame: exactly the plain extrusion, volume 2*3*4 = 24.
        let axis_aligned = extrude_sketch_general(
            &sketch,
            Vec3::ZERO,
            Vec3::X,
            Vec3::Y,
            Vec3::Z * 4.0,
            Tol::STANDARD,
        )
        .expect("axis-aligned general extrude");
        let plain = extrude_sketch(&sketch, 4.0, Tol::STANDARD).expect("plain extrude");
        assert_volume_rel(&axis_aligned, 24.0);
        assert_eq!(mass(&axis_aligned).volume, mass(&plain).volume);

        // XZ frame swept diagonally: area 6 * ((X x Z) . (1, -2, 0.5))
        // = 6 * 2 = 12.
        let diagonal = extrude_sketch_general(
            &sketch,
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::X,
            Vec3::Z,
            Vec3::new(1.0, -2.0, 0.5),
            Tol::STANDARD,
        )
        .expect("diagonal general extrude");
        assert_volume_rel(&diagonal, 12.0);
    }

    #[test]
    fn general_frame_left_handed_is_rejected_for_polygon_and_circle() {
        let mut rect = Sketch::new();
        push_rect(&mut rect, 0.0, 0.0, 2.0, 3.0);
        assert!(matches!(
            extrude_sketch_general(
                &rect,
                Vec3::ZERO,
                Vec3::X,
                Vec3::Y,
                Vec3::new(0.0, 0.0, -1.0),
                Tol::STANDARD
            ),
            Err(SketchFeatureError::Extrude(FeatureError::InvalidSweep))
        ));

        let mut circle = Sketch::new();
        circle.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 1.0,
        });
        assert!(matches!(
            extrude_sketch_general(
                &circle,
                Vec3::ZERO,
                Vec3::X,
                Vec3::Y,
                Vec3::new(0.0, 0.0, -1.0),
                Tol::STANDARD
            ),
            Err(SketchFeatureError::Extrude(FeatureError::InvalidSweep))
        ));
    }
}
