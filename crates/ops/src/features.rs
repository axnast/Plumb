//! Sketch-based features (Phase 7, first slice): linear extrusion of a
//! polygonal profile wire along the sketch normal.
//!
//! The profile is an ordered, counter-clockwise, simple polygon in the XY
//! plane. Extrusion produces the two caps and one planar side face per
//! profile edge, shared through the usual welded builder, so the result is
//! validated like every other solid this crate returns.
//!
//! [`sweep_wire`] generalises extrusion to an arbitrary profile frame:
//! profile coordinates `(x, y)` map to `origin + u_axis * x + v_axis * y`
//! and the solid is swept by a free `displacement` vector. The frame must
//! be positive-handed with respect to the sweep, i.e.
//! `(u_axis × v_axis) · displacement > 0` (well beyond tolerance);
//! [`extrude_wire`] is the axis-aligned special case.

use std::fmt;

use plumb_geom::{Line, Plane};
use plumb_math::{Sign, Tol, Vec2, Vec3, orient2d};
use plumb_topo::{Brep, BrepBuilder, EdgeId, TopoError, VertexId, validate};

/// Why extrusion failed.
#[derive(Clone, Debug, PartialEq)]
pub enum FeatureError {
    /// Fewer than three profile points, or a zero-length profile edge.
    DegenerateProfile,
    /// The profile winds clockwise (negative signed area).
    ClockwiseProfile,
    /// Non-adjacent profile edges cross.
    SelfIntersectingProfile,
    /// Extrusion depth was not positive and finite.
    InvalidDepth { value: f64 },
    /// The sweep frame is degenerate: a non-finite or near-zero axis or
    /// displacement, parallel profile axes, a sweep lying (nearly) in the
    /// profile plane, or a left-handed frame
    /// (`(u_axis × v_axis) · displacement <= 0` beyond tolerance).
    InvalidSweep,
    /// A topology construction failed.
    Topology(TopoError),
    /// The result failed validation.
    InvalidResult(Vec<plumb_topo::ValidateError>),
}

impl fmt::Display for FeatureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DegenerateProfile => write!(f, "degenerate profile polygon"),
            Self::ClockwiseProfile => {
                write!(f, "profile must be counter-clockwise in the sketch plane")
            }
            Self::SelfIntersectingProfile => write!(f, "profile polygon self-intersects"),
            Self::InvalidDepth { value } => {
                write!(f, "extrusion depth {value} must be positive and finite")
            }
            Self::InvalidSweep => write!(
                f,
                "invalid sweep frame: axes and displacement must be finite and \
                 non-degenerate, and (u_axis x v_axis) . displacement must be \
                 positive (right-handed, sweep not in the profile plane)"
            ),
            Self::Topology(error) => write!(f, "topology construction failed: {error}"),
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
        }
    }
}

impl std::error::Error for FeatureError {}

fn segments_cross(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> bool {
    fn opposite(p: Sign, q: Sign) -> bool {
        (p == Sign::Positive && q == Sign::Negative) || (p == Sign::Negative && q == Sign::Positive)
    }
    opposite(orient2d(a, b, c), orient2d(a, b, d)) && opposite(orient2d(c, d, a), orient2d(c, d, b))
}

/// Floor for the dimensionless frame-sine checks in
/// `validate_sweep_frame`: the profile axes must not be parallel and the
/// sweep must not lie in the profile plane. A caller's angular tolerance
/// can only raise this floor (`tol.sin_ang()`).
const MIN_SWEEP_FRAME_SINE: f64 = 1e-9; // numeric-const: frame sine floor, ~Tol::STANDARD.ang

/// A validated sweep frame: unit profile-plane normal (`u × v` direction)
/// and the displacement length.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SweepFrame {
    pub(crate) normal: Vec3,
    pub(crate) displacement_length: f64,
}

/// Validate a sweep frame (`origin`/`u_axis`/`v_axis`/`displacement`).
///
/// Rejects non-finite or near-zero (at most `tol.len`) axes/displacement,
/// (nearly) parallel profile axes, and sweeps whose sine against the
/// profile normal is not positive beyond the frame-sine floor — that last
/// check rejects both in-plane sweeps and left-handed frames
/// (`(u_axis × v_axis) · displacement <= 0`), for which the CCW profile
/// topology used here would wind inward.
pub(crate) fn validate_sweep_frame(
    origin: Vec3,
    u_axis: Vec3,
    v_axis: Vec3,
    displacement: Vec3,
    tol: Tol,
) -> Result<SweepFrame, FeatureError> {
    if !origin.is_finite()
        || !u_axis.is_finite()
        || !v_axis.is_finite()
        || !displacement.is_finite()
    {
        return Err(FeatureError::InvalidSweep);
    }
    let u_length = u_axis.length();
    let v_length = v_axis.length();
    let displacement_length = displacement.length();
    if !u_length.is_finite()
        || !v_length.is_finite()
        || !displacement_length.is_finite()
        || u_length <= tol.len
        || v_length <= tol.len
        || displacement_length <= tol.len
    {
        return Err(FeatureError::InvalidSweep);
    }
    let sine_floor = tol.sin_ang().max(MIN_SWEEP_FRAME_SINE);
    let cross = u_axis.cross(v_axis);
    let axis_sine = cross.length() / (u_length * v_length);
    if !axis_sine.is_finite() || axis_sine <= sine_floor {
        return Err(FeatureError::InvalidSweep);
    }
    let normal = cross.normalized().ok_or(FeatureError::InvalidSweep)?;
    let sweep_sine = normal.dot(displacement) / displacement_length;
    if !sweep_sine.is_finite() || sweep_sine <= sine_floor {
        return Err(FeatureError::InvalidSweep);
    }
    Ok(SweepFrame {
        normal,
        displacement_length,
    })
}

/// Extrude a counter-clockwise simple profile polygon (XY plane) along +Z by
/// `depth`.
///
/// This is [`sweep_wire`] with the identity frame (`origin = 0`, `u = +X`,
/// `v = +Y`, `displacement = +Z * depth`), so both paths share one
/// construction and winding.
///
/// # Errors
///
/// Returns [`FeatureError`] for degenerate, clockwise or self-intersecting
/// profiles, invalid depth, or a result that fails validation.
pub fn extrude_wire(points: &[Vec2], depth: f64, tol: Tol) -> Result<Brep, FeatureError> {
    if !(depth.is_finite() && depth > 0.0) {
        return Err(FeatureError::InvalidDepth { value: depth });
    }
    sweep_wire(points, Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::Z * depth, tol)
}

/// Sweep a counter-clockwise simple profile polygon along a free
/// `displacement` vector in an arbitrary profile frame.
///
/// Profile point `(x, y)` maps to `origin + u_axis * x + v_axis * y` — the
/// axes are used *as given*, so their lengths scale/shear the profile and
/// they need not be orthogonal. The solid is the prism between that mapped
/// polygon and its translate by `displacement` (used as given, not
/// normalised): `displacement` is a full displacement vector, not a
/// direction-plus-length pair. Because the sweep is linear, every side
/// face (profile edge × displacement) is planar even for oblique sweeps.
///
/// Orientation: the profile must be counter-clockwise in its local
/// `(u_axis, v_axis)` frame (positive signed area w.r.t. `u_axis × v_axis`)
/// and the frame must be right-handed w.r.t. the sweep,
/// `(u_axis × v_axis) · displacement > 0` beyond tolerance. Under that
/// condition the usual topology (start cap reversed, end cap forward, side
/// faces wound along the profile) has outward faces: the start cap faces
/// `-(u × v)`, the end cap faces `+(u × v)`, and each side face's outward
/// normal is `edge × displacement` normalised. Left-handed or in-plane
/// sweeps are rejected with [`FeatureError::InvalidSweep`] rather than
/// silently flipping windings.
///
/// Volume is `signed_area × (u_axis × v_axis) · displacement` (profile
/// area in local coordinates times the determinant-like factor), which for
/// unit orthogonal axes is the familiar `area × (displacement · n̂)`.
///
/// # Errors
///
/// Returns [`FeatureError::InvalidSweep`] for non-finite/near-zero axes or
/// displacement, parallel profile axes, or a left-handed/in-plane sweep;
/// [`FeatureError::DegenerateProfile`], [`FeatureError::ClockwiseProfile`]
/// or [`FeatureError::SelfIntersectingProfile`] for bad profiles; and
/// [`FeatureError::Topology`]/[`FeatureError::InvalidResult`] if the built
/// solid fails construction or validation.
pub fn sweep_wire(
    profile: &[Vec2],
    origin: Vec3,
    u_axis: Vec3,
    v_axis: Vec3,
    displacement: Vec3,
    tol: Tol,
) -> Result<Brep, FeatureError> {
    let frame = validate_sweep_frame(origin, u_axis, v_axis, displacement, tol)?;
    let points = profile;
    if points.iter().any(|point| !point.is_finite()) {
        return Err(FeatureError::DegenerateProfile);
    }
    let n = points.len();
    if n < 3 {
        return Err(FeatureError::DegenerateProfile);
    }
    for index in 0..n {
        if points[index] == points[(index + 1) % n] {
            return Err(FeatureError::DegenerateProfile);
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            // Adjacent edges share a vertex and may touch there.
            if j == i + 1 || (i == 0 && j == n - 1) {
                continue;
            }
            if segments_cross(
                points[i],
                points[(i + 1) % n],
                points[j],
                points[(j + 1) % n],
            ) {
                return Err(FeatureError::SelfIntersectingProfile);
            }
        }
    }

    let signed_area: f64 = (0..n)
        .map(|i| points[i].cross(points[(i + 1) % n]))
        .sum::<f64>()
        / 2.0;
    if signed_area == 0.0 {
        return Err(FeatureError::DegenerateProfile);
    }
    if signed_area < 0.0 {
        return Err(FeatureError::ClockwiseProfile);
    }

    // Start cap: profile mapped into the frame. End cap: start + displacement.
    let bottom = |index: usize| origin + u_axis * points[index].x + v_axis * points[index].y;
    let top = |index: usize| bottom(index) + displacement;

    let mut builder = BrepBuilder::new();
    let bottom_vertices: Vec<VertexId> = (0..n)
        .map(|i| builder.add_vertex(bottom(i), tol.len))
        .collect();
    let top_vertices: Vec<VertexId> = (0..n)
        .map(|i| builder.add_vertex(top(i), tol.len))
        .collect();

    let mut bottom_edges: Vec<EdgeId> = Vec::with_capacity(n);
    let mut top_edges: Vec<EdgeId> = Vec::with_capacity(n);
    let mut vertical_edges: Vec<EdgeId> = Vec::with_capacity(n);
    for i in 0..n {
        let next = (i + 1) % n;
        let bottom_curve = builder.add_curve(
            Line::new(bottom(i), bottom(next) - bottom(i))
                .ok_or(TopoError::DegenerateEdge)
                .map_err(FeatureError::Topology)?
                .into(),
        );
        bottom_edges.push(builder.add_edge(
            bottom_curve,
            bottom_vertices[i],
            bottom_vertices[next],
            0.0,
            bottom(i).distance(bottom(next)),
            tol.len,
        ));
        let top_curve = builder.add_curve(
            Line::new(top(i), top(next) - top(i))
                .ok_or(TopoError::DegenerateEdge)
                .map_err(FeatureError::Topology)?
                .into(),
        );
        top_edges.push(builder.add_edge(
            top_curve,
            top_vertices[i],
            top_vertices[next],
            0.0,
            top(i).distance(top(next)),
            tol.len,
        ));
        let vertical_curve = builder.add_curve(
            Line::new(bottom(i), displacement)
                .ok_or(TopoError::DegenerateEdge)
                .map_err(FeatureError::Topology)?
                .into(),
        );
        vertical_edges.push(builder.add_edge(
            vertical_curve,
            bottom_vertices[i],
            top_vertices[i],
            0.0,
            frame.displacement_length,
            tol.len,
        ));
    }

    let mut face_ids = Vec::with_capacity(n + 2);
    // Start cap (outward -(u x v)): ring traversed backwards.
    let bottom_surface = builder.add_surface(
        Plane::from_normal(bottom(0), -frame.normal)
            .ok_or(TopoError::DegenerateSurface)
            .map_err(FeatureError::Topology)?
            .into(),
    );
    // Start cap traversed clockwise seen from the +(u x v) side: edges in
    // reverse order.
    let bottom_uses: Vec<(EdgeId, bool)> = bottom_edges
        .iter()
        .rev()
        .map(|&edge| (edge, false))
        .collect();
    let bottom_loop = builder.add_loop(&bottom_uses);
    face_ids.push(builder.add_face(bottom_surface, true, &[bottom_loop], tol.len));
    // End cap (outward +(u x v)).
    let top_surface = builder.add_surface(
        Plane::from_normal(top(0), frame.normal)
            .ok_or(TopoError::DegenerateSurface)
            .map_err(FeatureError::Topology)?
            .into(),
    );
    let top_uses: Vec<(EdgeId, bool)> = top_edges.iter().map(|&edge| (edge, true)).collect();
    let top_loop = builder.add_loop(&top_uses);
    face_ids.push(builder.add_face(top_surface, true, &[top_loop], tol.len));
    // Side faces.
    for i in 0..n {
        let next = (i + 1) % n;
        // Outward side normal: perpendicular to both the mapped profile
        // edge and the sweep. For a CCW profile with
        // (u x v) . displacement > 0 this is `edge x displacement`
        // (in the axis-aligned case: (dy, -dx, 0) scaled by depth).
        let edge_direction = bottom(next) - bottom(i);
        let outward = edge_direction
            .cross(displacement)
            .normalized()
            .ok_or(FeatureError::DegenerateProfile)?;
        let surface = builder.add_surface(
            Plane::from_normal(bottom(i), outward)
                .ok_or(TopoError::DegenerateSurface)
                .map_err(FeatureError::Topology)?
                .into(),
        );
        let loop_ = builder.add_loop(&[
            (bottom_edges[i], true),
            (vertical_edges[next], true),
            (top_edges[i], false),
            (vertical_edges[i], false),
        ]);
        face_ids.push(builder.add_face(surface, true, &[loop_], tol.len));
    }

    builder.add_shell(&face_ids, true);
    let brep = builder.finish().map_err(FeatureError::Topology)?;
    validate(&brep).map_err(FeatureError::InvalidResult)?;
    Ok(brep)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn volume(brep: &Brep) -> f64 {
        plumb_topo::mass_properties(brep).expect("mass").volume
    }

    #[test]
    fn rectangle_extrudes_to_a_box() {
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(2.0, 3.0),
            Vec2::new(0.0, 3.0),
        ];
        let brep = extrude_wire(&profile, 4.0, Tol::STANDARD).expect("extrude");
        assert_eq!(brep.faces.len(), 6);
        assert!((volume(&brep) - 24.0).abs() < 1e-9, "{}", volume(&brep));
    }

    #[test]
    fn concave_profile_extrudes_with_exact_volume() {
        // L-shape: 3x3 square minus a 2x2 corner: area 5, depth 2.
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(3.0, 0.0),
            Vec2::new(3.0, 1.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(1.0, 3.0),
            Vec2::new(0.0, 3.0),
        ];
        let brep = extrude_wire(&profile, 2.0, Tol::STANDARD).expect("extrude");
        assert!((volume(&brep) - 10.0).abs() < 1e-9, "{}", volume(&brep));
        let mesh = plumb_topo::tessellate(&brep, Tol::STANDARD).expect("tessellate");
        assert!(mesh.is_watertight());
    }

    #[test]
    fn clockwise_and_self_intersecting_profiles_are_rejected() {
        let clockwise = [
            Vec2::new(0.0, 0.0),
            Vec2::new(0.0, 3.0),
            Vec2::new(2.0, 3.0),
            Vec2::new(2.0, 0.0),
        ];
        assert!(matches!(
            extrude_wire(&clockwise, 1.0, Tol::STANDARD),
            Err(FeatureError::ClockwiseProfile)
        ));
        let bowtie = [
            Vec2::new(0.0, 0.0),
            Vec2::new(2.0, 2.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(0.0, 2.0),
        ];
        assert!(matches!(
            extrude_wire(&bowtie, 1.0, Tol::STANDARD),
            Err(FeatureError::SelfIntersectingProfile)
        ));
        let square = [
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(0.0, 1.0),
        ];
        assert!(matches!(
            extrude_wire(&square, 0.0, Tol::STANDARD),
            Err(FeatureError::InvalidDepth { .. })
        ));
        assert!(matches!(
            extrude_wire(&square[..2], 1.0, Tol::STANDARD),
            Err(FeatureError::DegenerateProfile)
        ));
    }

    #[test]
    fn square_in_xz_plane_swept_diagonally_has_analytic_volume() {
        // Profile in the XZ plane at y = 2: local (x, y) -> (1 + x, 2, 3 + y).
        // u x v = X x Z = -Y, so area 2 * ((u x v) . displacement)
        // = 2 * 2 = 4 (signed area 2, displacement (1, -2, 0.5)).
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(2.0, 1.0),
            Vec2::new(0.0, 1.0),
        ];
        let brep = sweep_wire(
            &profile,
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::X,
            Vec3::Z,
            Vec3::new(1.0, -2.0, 0.5),
            Tol::STANDARD,
        )
        .expect("diagonal sweep");
        assert_eq!(brep.faces.len(), 6);
        assert!((volume(&brep) - 4.0).abs() < 1e-9, "{}", volume(&brep)); // numeric-const: analytic prism volume bound
        let mesh = plumb_topo::tessellate(&brep, Tol::STANDARD).expect("tessellate");
        assert!(mesh.is_watertight());
    }

    #[test]
    fn scaled_axes_scale_the_swept_volume() {
        // u is used as given (length 2): mapped profile area is 2, sweep
        // height along +Z is 3, so volume = 1 * ((2,0,0)x(0,1,0)) . (0,0,3) = 6.
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(0.0, 1.0),
        ];
        let brep = sweep_wire(
            &profile,
            Vec3::ZERO,
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::Y,
            Vec3::new(0.0, 0.0, 3.0),
            Tol::STANDARD,
        )
        .expect("scaled sweep");
        assert!((volume(&brep) - 6.0).abs() < 1e-9, "{}", volume(&brep)); // numeric-const: analytic prism volume bound

        // Sheared (non-orthogonal) axes are accepted too: v = X + Y gives
        // (u x v) = Z, so volume = 1 * ((X x (X+Y)) . (0,0,2)) = 2.
        let sheared = sweep_wire(
            &profile,
            Vec3::ZERO,
            Vec3::X,
            Vec3::new(1.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 2.0),
            Tol::STANDARD,
        )
        .expect("sheared sweep");
        assert!(
            (volume(&sheared) - 2.0).abs() < 1e-9,
            "{}",
            volume(&sheared)
        ); // numeric-const: analytic prism volume bound
    }

    #[test]
    fn sweep_wire_axis_aligned_matches_extrude_wire_volume() {
        let profile = [
            Vec2::new(0.0, 0.0),
            Vec2::new(2.0, 0.0),
            Vec2::new(2.0, 3.0),
            Vec2::new(0.0, 3.0),
        ];
        let swept = sweep_wire(
            &profile,
            Vec3::ZERO,
            Vec3::X,
            Vec3::Y,
            Vec3::Z * 4.0,
            Tol::STANDARD,
        )
        .expect("axis-aligned sweep");
        let extruded = extrude_wire(&profile, 4.0, Tol::STANDARD).expect("extrude");
        assert_eq!(swept.faces.len(), extruded.faces.len());
        assert!((volume(&swept) - 24.0).abs() < 1e-9, "{}", volume(&swept)); // numeric-const: analytic box volume bound
        assert!(
            (volume(&swept) - volume(&extruded)).abs() < 1e-9, // numeric-const: sweep/extrude equivalence bound
            "{} vs {}",
            volume(&swept),
            volume(&extruded)
        );
    }

    #[test]
    fn left_handed_and_degenerate_sweep_frames_are_rejected() {
        let square = [
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(0.0, 1.0),
        ];
        // Left-handed: (X x Y) . (-Z) < 0.
        assert!(matches!(
            sweep_wire(
                &square,
                Vec3::ZERO,
                Vec3::X,
                Vec3::Y,
                Vec3::new(0.0, 0.0, -1.0),
                Tol::STANDARD
            ),
            Err(FeatureError::InvalidSweep)
        ));
        // Sweep lying in the profile plane.
        assert!(matches!(
            sweep_wire(
                &square,
                Vec3::ZERO,
                Vec3::X,
                Vec3::Y,
                Vec3::new(1.0, 0.0, 0.0),
                Tol::STANDARD
            ),
            Err(FeatureError::InvalidSweep)
        ));
        // Zero and near-zero displacements.
        assert!(matches!(
            sweep_wire(
                &square,
                Vec3::ZERO,
                Vec3::X,
                Vec3::Y,
                Vec3::ZERO,
                Tol::STANDARD
            ),
            Err(FeatureError::InvalidSweep)
        ));
        assert!(matches!(
            sweep_wire(
                &square,
                Vec3::ZERO,
                Vec3::X,
                Vec3::Y,
                Vec3::Z * (Tol::STANDARD.len * 0.5),
                Tol::STANDARD
            ),
            Err(FeatureError::InvalidSweep)
        ));
        // Parallel profile axes and a zero axis.
        assert!(matches!(
            sweep_wire(
                &square,
                Vec3::ZERO,
                Vec3::X,
                Vec3::new(2.0, 0.0, 0.0),
                Vec3::Z,
                Tol::STANDARD
            ),
            Err(FeatureError::InvalidSweep)
        ));
        assert!(matches!(
            sweep_wire(
                &square,
                Vec3::ZERO,
                Vec3::ZERO,
                Vec3::Y,
                Vec3::Z,
                Tol::STANDARD
            ),
            Err(FeatureError::InvalidSweep)
        ));
        // A known-good frame still gives the box volume afterwards.
        let brep = sweep_wire(
            &square,
            Vec3::ZERO,
            Vec3::X,
            Vec3::Y,
            Vec3::Z,
            Tol::STANDARD,
        )
        .expect("unit sweep");
        assert!((volume(&brep) - 1.0).abs() < 1e-9, "{}", volume(&brep)); // numeric-const: analytic unit-box volume bound
    }
}
