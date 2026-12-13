//! BSP-tree booleans for planar-faced solids.
//!
//! This is the classic BSP CSG algorithm: each solid is a set of oriented
//! polygons; a BSP tree over those polygons can clip another polygon set to
//! the solid's boundary; union, difference and intersection are combinations
//! of `clip_to` and `invert`. The resulting polygon soup is then welded,
//! T-junctions are resolved, edges are shared between faces, and the result is
//! validated before it is returned (ADR-0007, ADR-0021).
//!
//! The side of a vertex against a splitting plane is decided by the exact
//! `orient3d` predicate. Only the split points themselves are computed in
//! floating point.

use std::collections::BTreeMap;

use plumb_geom::{CurveSamples, Line, Plane, Surface};
use plumb_math::{Sign, TOL_LEN_MAX, Tol, Vec3, orient3d};
use plumb_topo::{Brep, BrepBuilder, EdgeId, FaceId, SurfaceGeom, VertexId, validate};

use crate::boolean::{BooleanError, polygon_area};

/// Which boolean to perform.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BooleanOp {
    Union,
    Intersection,
    Difference,
}

/// A planar polygon with an outward normal.
#[derive(Clone, Debug)]
pub(crate) struct Polygon {
    pub(crate) vertices: Vec<Vec3>,
    pub(crate) normal: Vec3,
    /// The input surface this piece came from, as (input index, surface).
    pub(crate) surface: Option<(usize, plumb_topo::SurfaceId)>,
    /// The face sense when the caller already knows it; the stitch otherwise
    /// derives it from the normal at the piece centroid.
    pub(crate) same_sense: Option<bool>,
    /// Hole loops of this piece, each wound opposite to `vertices`.
    pub(crate) holes: Vec<Vec<Vec3>>,
}

impl Polygon {
    pub(crate) fn new(vertices: Vec<Vec3>, normal: Vec3) -> Option<Self> {
        if vertices.len() < 3 || !normal.is_finite() || normal.length_squared() == 0.0 {
            return None;
        }
        Some(Self {
            vertices,
            normal,
            surface: None,
            same_sense: None,
            holes: Vec::new(),
        })
    }

    fn flip(&mut self) {
        self.vertices.reverse();
        for hole in &mut self.holes {
            hole.reverse();
        }
        self.normal = -self.normal;
    }

    /// Newell's method: robust for slightly non-planar input.
    fn plane_normal(vertices: &[Vec3]) -> Vec3 {
        let mut normal = Vec3::ZERO;
        for (index, &current) in vertices.iter().enumerate() {
            let next = vertices[(index + 1) % vertices.len()];
            normal.x += (current.y - next.y) * (current.z + next.z);
            normal.y += (current.z - next.z) * (current.x + next.x);
            normal.z += (current.x - next.x) * (current.y + next.y);
        }
        normal
    }
}

/// A splitting plane with an exact side test.
#[derive(Clone, Copy, Debug)]
struct SplitPlane {
    a: Vec3,
    b: Vec3,
    c: Vec3,
    origin: Vec3,
    normal: Vec3,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    Front,
    Back,
    Coplanar,
}

impl SplitPlane {
    fn from_polygon(polygon: &Polygon) -> Option<Self> {
        let points = &polygon.vertices;
        let a = points[0];
        let b = *points.iter().skip(1).find(|&&p| p.distance(a) > 0.0)?;
        let c = *points
            .iter()
            .find(|&&p| (b - a).cross(p - a).length_squared() > 0.0)?;
        Some(Self {
            a,
            b,
            c,
            origin: a,
            normal: polygon.normal,
        })
    }

    /// Front is the side the normal points to. Points within `tol` of the
    /// plane are coplanar: split points are rounded, so an exact-only test
    /// would keep re-splitting a polygon by its own plane forever.
    fn side(&self, point: Vec3, tol: f64) -> Side {
        if self.distance(point).abs() <= tol {
            return Side::Coplanar;
        }
        match orient3d(self.a, self.b, self.c, point) {
            Sign::Negative => Side::Front,
            Sign::Positive => Side::Back,
            Sign::Zero => Side::Coplanar,
        }
    }

    fn distance(&self, point: Vec3) -> f64 {
        self.normal.dot(point - self.origin)
    }
}

/// One node of a BSP tree; `Empty` is a leaf.
#[derive(Clone, Debug, Default)]
struct Node {
    plane: Option<SplitPlane>,
    polygons: Vec<Polygon>,
    front: Option<Box<Node>>,
    back: Option<Box<Node>>,
}

impl Node {
    fn build(&mut self, polygons: Vec<Polygon>, tol: Tol) {
        self.build_at(polygons, tol, 0);
    }

    fn build_at(&mut self, polygons: Vec<Polygon>, tol: Tol, depth: u32) {
        if polygons.is_empty() {
            return;
        }
        // Recursion guard. With the near-plane classification below the tree
        // stays shallow; if this ever triggers, the dropped polygons make the
        // result fail validation rather than pass silently.
        if depth > 200 {
            return;
        }
        if self.plane.is_none() {
            // Splitting on the largest polygon keeps slivers out of the tree's
            // upper levels, where they would multiply.
            let splitter = polygons
                .iter()
                .max_by(|a, b| polygon_area(&a.vertices).total_cmp(&polygon_area(&b.vertices)))
                .expect("non-empty");
            let Some(plane) = SplitPlane::from_polygon(splitter) else {
                return;
            };
            self.plane = Some(plane);
        }
        let Some(plane) = self.plane else {
            return;
        };
        let mut front_polygons = Vec::new();
        let mut back_polygons = Vec::new();
        for polygon in polygons {
            let mut coplanar_front = Vec::new();
            let mut coplanar_back = Vec::new();
            split_polygon(
                &polygon,
                &plane,
                tol,
                &mut front_polygons,
                &mut back_polygons,
                &mut coplanar_front,
                &mut coplanar_back,
            );
            self.polygons.extend(coplanar_front);
            self.polygons.extend(coplanar_back);
        }
        // Slivers carry no area and would only seed ever-deeper near-coplanar
        // nodes; the tolerated boundary error is far below `tol`.
        let threshold = tol.len * tol.len;
        front_polygons.retain(|polygon| polygon_area(&polygon.vertices) > threshold);
        back_polygons.retain(|polygon| polygon_area(&polygon.vertices) > threshold);
        if !front_polygons.is_empty() {
            self.front
                .get_or_insert_with(Box::default)
                .build_at(front_polygons, tol, depth + 1);
        }
        if !back_polygons.is_empty() {
            self.back
                .get_or_insert_with(Box::default)
                .build_at(back_polygons, tol, depth + 1);
        }
    }

    fn invert(&mut self) {
        for polygon in &mut self.polygons {
            polygon.flip();
        }
        if let Some(plane) = &mut self.plane {
            plane.normal = -plane.normal;
            std::mem::swap(&mut plane.a, &mut plane.b);
        }
        if let Some(front) = &mut self.front {
            front.invert();
        }
        if let Some(back) = &mut self.back {
            back.invert();
        }
        std::mem::swap(&mut self.front, &mut self.back);
    }

    fn clip_polygons(&self, polygons: Vec<Polygon>, tol: Tol) -> Vec<Polygon> {
        let Some(plane) = self.plane else {
            return polygons;
        };
        let mut front = Vec::new();
        let mut back = Vec::new();
        let mut coplanar_front = Vec::new();
        let mut coplanar_back = Vec::new();
        for polygon in polygons {
            split_polygon(
                &polygon,
                &plane,
                tol,
                &mut front,
                &mut back,
                &mut coplanar_front,
                &mut coplanar_back,
            );
        }
        front.extend(coplanar_front);
        back.extend(coplanar_back);
        let mut front = match &self.front {
            Some(node) => node.clip_polygons(front, tol),
            None => front,
        };
        let back = match &self.back {
            Some(node) => node.clip_polygons(back, tol),
            None => Vec::new(),
        };
        front.extend(back);
        front
    }

    fn clip_to(&mut self, other: &Node, tol: Tol) {
        self.polygons = other.clip_polygons(std::mem::take(&mut self.polygons), tol);
        if let Some(front) = &mut self.front {
            front.clip_to(other, tol);
        }
        if let Some(back) = &mut self.back {
            back.clip_to(other, tol);
        }
    }

    fn all_polygons(&self) -> Vec<Polygon> {
        let mut all = self.polygons.clone();
        if let Some(front) = &self.front {
            all.extend(front.all_polygons());
        }
        if let Some(back) = &self.back {
            all.extend(back.all_polygons());
        }
        all
    }
}

fn split_polygon(
    polygon: &Polygon,
    plane: &SplitPlane,
    tol: Tol,
    front: &mut Vec<Polygon>,
    back: &mut Vec<Polygon>,
    coplanar_front: &mut Vec<Polygon>,
    coplanar_back: &mut Vec<Polygon>,
) {
    let sides: Vec<Side> = polygon
        .vertices
        .iter()
        .map(|&vertex| plane.side(vertex, tol.len))
        .collect();
    let has_front = sides.contains(&Side::Front);
    let has_back = sides.contains(&Side::Back);

    if !has_front && !has_back {
        if polygon.normal.dot(plane.normal) > 0.0 {
            coplanar_front.push(polygon.clone());
        } else {
            coplanar_back.push(polygon.clone());
        }
    } else if !has_back {
        front.push(polygon.clone());
    } else if !has_front {
        back.push(polygon.clone());
    } else {
        let mut front_vertices = Vec::new();
        let mut back_vertices = Vec::new();
        let n = polygon.vertices.len();
        for index in 0..n {
            let next = (index + 1) % n;
            let current = polygon.vertices[index];
            let following = polygon.vertices[next];
            let side_current = sides[index];
            let side_next = sides[next];
            if side_current != Side::Back {
                front_vertices.push(current);
            }
            if side_current != Side::Front {
                back_vertices.push(current);
            }
            if (side_current == Side::Front && side_next == Side::Back)
                || (side_current == Side::Back && side_next == Side::Front)
            {
                let d_current = plane.distance(current);
                let d_next = plane.distance(following);
                let denominator = d_current - d_next;
                if denominator != 0.0 {
                    let point = current.lerp(following, d_current / denominator);
                    let point = point - plane.normal * plane.distance(point);
                    front_vertices.push(point);
                    back_vertices.push(point);
                }
            }
        }
        if let Some(mut piece) = Polygon::new(front_vertices, polygon.normal) {
            piece.surface = polygon.surface;
            front.push(piece);
        }
        if let Some(mut piece) = Polygon::new(back_vertices, polygon.normal) {
            piece.surface = polygon.surface;
            back.push(piece);
        }
    }
}

fn solid_polygons(brep: &Brep, tol: Tol, source: usize) -> Result<Vec<Polygon>, BooleanError> {
    let mut polygons = Vec::with_capacity(brep.faces.len());
    for face in &brep.faces {
        let surface = brep
            .surface(face.surface)
            .ok_or(BooleanError::DanglingReference)?;
        let loop_ = brep
            .loop_(*face.loops.first().ok_or(BooleanError::OpenLoop)?)
            .ok_or(BooleanError::DanglingReference)?;
        let mut vertices = Vec::new();
        let mut coedge_id = *loop_.coedges.first().ok_or(BooleanError::OpenLoop)?;
        for _ in 0..loop_.coedges.len() {
            let coedge = brep
                .coedge(coedge_id)
                .ok_or(BooleanError::DanglingReference)?;
            let edge = brep
                .edge(coedge.edge)
                .ok_or(BooleanError::DanglingReference)?;
            let curve = brep
                .curve(edge.curve)
                .ok_or(BooleanError::DanglingReference)?;
            let mut samples = CurveSamples {
                curve,
                t_range: (edge.t0, edge.t1),
                max_chord_error: tol.len / 4.0,
            }
            .polyline();
            if !coedge.sense {
                samples.reverse();
            }
            if !vertices.is_empty() {
                samples.remove(0);
            }
            vertices.extend(samples);
            coedge_id = coedge.next;
        }
        if vertices.len() > 1 && vertices[0].distance(vertices[vertices.len() - 1]) <= tol.len {
            vertices.pop();
        }
        // Outward face normal: the plane normal, or the surface normal at the
        // first vertex for a curved face.
        let reference = match surface.as_plane() {
            Some(plane) => plane.normal(),
            None => {
                let uv = surface
                    .invert(vertices[0])
                    .unwrap_or_else(|| surface.closest_point(vertices[0]).0);
                surface.normal(uv).unwrap_or(Vec3::Z)
            }
        };
        let normal = if face.same_sense {
            reference
        } else {
            -reference
        };
        if Polygon::plane_normal(&vertices).dot(normal) < 0.0 {
            vertices.reverse();
        }
        if let Some(mut polygon) = Polygon::new(vertices, normal) {
            polygon.surface = Some((source, face.surface));
            polygons.push(polygon);
        }
    }
    Ok(polygons)
}

/// Boolean of two planar-faced solids.
///
/// # Errors
///
/// Returns [`BooleanError`] when a face is not planar, the result is empty, or
/// the stitched result fails validation.
/// Centre and radius when every face of `brep` lies on one sphere.
fn sphere_solid(brep: &Brep) -> Option<(Vec3, f64)> {
    let mut found: Option<(Vec3, f64)> = None;
    for face in &brep.faces {
        let surface = brep.surface(face.surface)?;
        let plumb_topo::SurfaceGeom::Sphere(sphere) = surface else {
            return None;
        };
        match found {
            None => found = Some((sphere.center, sphere.radius)),
            Some((center, radius)) if center == sphere.center && radius == sphere.radius => {}
            Some(_) => return None,
        }
    }
    found
}

/// Merge two B-reps into one with both solids' shells (ids of `b` offset).
fn merge_breps(a: &Brep, b: &Brep) -> Brep {
    use plumb_topo::{CoedgeId, CurveId, EdgeId, FaceId, LoopId, SurfaceId, VertexId};
    let vo = a.vertices.len() as u32;
    let co = a.curves.len() as u32;
    let so = a.surfaces.len() as u32;
    let eo = a.edges.len() as u32;
    let ceo = a.coedges.len() as u32;
    let lo = a.loops.len() as u32;
    let fo = a.faces.len() as u32;
    let mut out = a.clone();
    out.vertices.extend(b.vertices.iter().copied());
    out.curves.extend(b.curves.iter().copied());
    out.surfaces.extend(b.surfaces.iter().copied());
    out.edges
        .extend(b.edges.iter().map(|edge| plumb_topo::Edge {
            curve: CurveId(edge.curve.0 + co),
            v0: VertexId(edge.v0.0 + vo),
            v1: VertexId(edge.v1.0 + vo),
            t0: edge.t0,
            t1: edge.t1,
            tol: edge.tol,
        }));
    out.coedges
        .extend(b.coedges.iter().map(|coedge| plumb_topo::Coedge {
            edge: EdgeId(coedge.edge.0 + eo),
            next: CoedgeId(coedge.next.0 + ceo),
            prev: CoedgeId(coedge.prev.0 + ceo),
            partner: coedge.partner.map(|partner| CoedgeId(partner.0 + ceo)),
            sense: coedge.sense,
            pcurve: coedge.pcurve,
        }));
    out.loops.extend(b.loops.iter().map(|loop_| {
        plumb_topo::Loop {
            coedges: loop_
                .coedges
                .iter()
                .map(|id| CoedgeId(id.0 + ceo))
                .collect(),
        }
    }));
    out.faces
        .extend(b.faces.iter().map(|face| plumb_topo::Face {
            surface: SurfaceId(face.surface.0 + so),
            loops: face.loops.iter().map(|id| LoopId(id.0 + lo)).collect(),
            same_sense: face.same_sense,
            tol: face.tol,
        }));
    out.shells
        .extend(b.shells.iter().map(|shell| plumb_topo::Shell {
            faces: shell.faces.iter().map(|id| FaceId(id.0 + fo)).collect(),
            orientation: shell.orientation,
        }));
    out
}

pub fn boolean_solids(a: &Brep, b: &Brep, op: BooleanOp, tol: Tol) -> Result<Brep, BooleanError> {
    // Default weld radius is exactly `tol.len`, as in the historical
    // `stitch`: this wrapper changes no arithmetic on the default path.
    boolean_solids_with_weld_radius(a, b, op, tol, tol.len)
}

/// Boolean of two planar-faced solids with a widened stitch weld radius.
///
/// This is [`boolean_solids`] plus one opt-in stage: during the final
/// stitch, polygon vertices that lie within the effective weld radius are
/// welded onto a single representative vertex instead of only those within
/// `tol.len`. Classification, BSP splitting and marching all stay at `tol`;
/// only the post-boolean weld (and the T-junction radius floor derived from
/// it, plus the stored vertex tolerance stamps) widens. Coincident-but-not-
/// welded geometry beyond `tol.len` is otherwise rejected by validation, so
/// this accepts, for example, boxes sharing faces offset by a few
/// micrometres (beyond `tol.len`, within `merge_tol`).
///
/// The effective weld radius follows the clamp semantics of
/// `BrepBuilder::add_vertex` (`with_merge_tolerance` in `plumb_topo`), with
/// one addition: it never narrows below `tol.len`, and it is capped at
/// [`TOL_LEN_MAX`]. A non-positive or non-finite `merge_tol` disables
/// widening and is exactly the default path. The cap is not cosmetic:
/// welded vertices are stamped with the effective radius as their entity
/// tolerance, and `validate` rejects entity tolerances above
/// `TOL_LEN_MAX`, so a wider radius could weld but could never validate.
/// (The cap also assumes `tol.len <= TOL_LEN_MAX`, as for `Tol::STANDARD`;
/// edge and face stamps themselves stay at `tol.len`.) Curves are rebuilt
/// through the welded representatives, so no curve endpoint moves by more
/// than the weld radius and the raised vertex stamps cover that slack in
/// validation's endpoint-gap check.
///
/// This is a stitch-level merge, not proximity fusion: it creates no
/// geometry between the solids, so a union of genuinely disjoint solids
/// whose stitched polygons share no near-coincident vertices stays one
/// shell per solid. Conversely, disjoint solids whose result polygons do
/// carry vertices within the radius *will* be welded at those vertices;
/// callers must not read that as a fused volume.
///
/// Two stitch-level cleanups ride along, tolerant path only: faces the
/// widened weld collapses onto their neighbours (step/strip slivers a few
/// micrometres wide) are dropped, and coincident opposite face pairs —
/// the touching faces of face-to-face solids welded together — are both
/// dropped as internal walls that would otherwise overuse every perimeter
/// edge.
///
/// Limitations: the analytic tangent-sphere shortcut is unaffected
/// (`merge_tol` is irrelevant there), and non-planar inputs take the
/// arrangement path, whose stitch is not yet threaded with `merge_tol`
/// (see [`stitch_with_weld_radius`] for the hook); for those inputs this
/// function currently behaves exactly like [`boolean_solids`].
///
/// # Errors
///
/// As [`boolean_solids`].
pub fn boolean_solids_tolerant(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    tol: Tol,
    merge_tol: f64,
) -> Result<Brep, BooleanError> {
    let weld_radius = effective_weld_radius(tol, merge_tol);
    boolean_solids_with_weld_radius(a, b, op, tol, weld_radius)
}

/// Effective stitch weld radius for [`boolean_solids_tolerant`]: `merge_tol`
/// clamped up to `tol.len` (builder `add_vertex` semantics) and capped at
/// [`TOL_LEN_MAX`] (the validator's entity-tolerance cap).
/// Non-positive/non-finite input disables widening.
fn effective_weld_radius(tol: Tol, merge_tol: f64) -> f64 {
    if !merge_tol.is_finite() || merge_tol <= 0.0 {
        return tol.len;
    }
    merge_tol.max(tol.len).min(TOL_LEN_MAX)
}

fn boolean_solids_with_weld_radius(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    tol: Tol,
    weld_radius: f64,
) -> Result<Brep, BooleanError> {
    // Externally tangent sphere pair: the arrangement's marching trace
    // degenerates at the single contact point (no sign change to march
    // through), so handle it analytically. Tangency band is 1000x model
    // tolerance; a hairline overlap inside the band has a lens volume far
    // below any tolerance that matters here.
    if let (Some((center_a, radius_a)), Some((center_b, radius_b))) =
        (sphere_solid(a), sphere_solid(b))
    {
        let gap = center_a.distance(center_b) - (radius_a + radius_b);
        if gap.abs() <= tol.len * 1000.0 {
            return match op {
                BooleanOp::Union => {
                    let merged = merge_breps(a, b);
                    validate(&merged).map_err(BooleanError::InvalidResult)?;
                    Ok(merged)
                }
                BooleanOp::Intersection => Err(BooleanError::Empty),
                BooleanOp::Difference => Ok(a.clone()),
            };
        }
    }
    // The BSP is exact for planar faces; curved faces need the arrangement,
    // which splits them in parameter space and keeps their exact surfaces.
    let all_planar = |brep: &Brep| {
        brep.faces.iter().all(|face| {
            brep.surface(face.surface)
                .is_some_and(|surface| surface.as_plane().is_some())
        })
    };
    if !all_planar(a) || !all_planar(b) {
        // `weld_radius` is not threaded into the arrangement yet: its stitch
        // still welds at `tol.len` (see `boolean_solids_tolerant`).
        return crate::arrangement::boolean_arrangement(a, b, op, tol);
    }
    let polygons_a = solid_polygons(a, tol, 0)?;
    let polygons_b = solid_polygons(b, tol, 1)?;
    let mut tree_a = Node::default();
    tree_a.build(polygons_a, tol);
    let mut tree_b = Node::default();
    tree_b.build(polygons_b, tol);

    match op {
        BooleanOp::Union => {
            tree_a.clip_to(&tree_b, tol);
            tree_b.clip_to(&tree_a, tol);
            tree_b.invert();
            tree_b.clip_to(&tree_a, tol);
            tree_b.invert();
            tree_a.build(tree_b.all_polygons(), tol);
        }
        BooleanOp::Difference => {
            tree_a.invert();
            tree_a.clip_to(&tree_b, tol);
            tree_b.clip_to(&tree_a, tol);
            tree_b.invert();
            tree_b.clip_to(&tree_a, tol);
            tree_b.invert();
            tree_a.build(tree_b.all_polygons(), tol);
            tree_a.invert();
        }
        BooleanOp::Intersection => {
            tree_a.invert();
            tree_b.clip_to(&tree_a, tol);
            tree_b.invert();
            tree_a.clip_to(&tree_b, tol);
            tree_b.clip_to(&tree_a, tol);
            tree_a.build(tree_b.all_polygons(), tol);
            tree_a.invert();
        }
    }

    stitch_with_weld_radius(tree_a.all_polygons(), tol, &[a, b], weld_radius)
}

pub(crate) fn stitch(
    polygons: Vec<Polygon>,
    tol: Tol,
    sources: &[&Brep],
) -> Result<Brep, BooleanError> {
    // Default weld radius is exactly `tol.len`: bit-identical to the
    // historical stitch for every existing caller (arrangement, chamfer,
    // fillet).
    stitch_with_weld_radius(polygons, tol, sources, tol.len)
}

/// [`stitch`] with an explicit weld radius for polygon vertices.
///
/// Vertices within `weld_radius` of an already-kept representative are
/// welded onto it (greedy, in polygon order; no transitive chaining through
/// discarded points and no averaging, mirroring
/// `BrepBuilder::with_merge_tolerance`). The T-junction insertion radius is
/// raised to at least the weld radius, and created vertices are stamped
/// with `weld_radius` as their entity tolerance while edge and face stamps
/// stay at `tol.len`. When `weld_radius > tol.len`, rings collapsed by the
/// widened weld to consecutive duplicates are cleaned and dropped below
/// three ids, and coincident opposite outer-ring pairs are dropped as
/// internal faces; the default radius skips both cleanups.
///
/// Precondition: the caller clamps `weld_radius` (see
/// `effective_weld_radius`); in particular a radius above `TOL_LEN_MAX`
/// stamps vertices the validator rejects, and `stitch` would then fail
/// validation as before.
pub(crate) fn stitch_with_weld_radius(
    polygons: Vec<Polygon>,
    tol: Tol,
    sources: &[&Brep],
    weld_radius: f64,
) -> Result<Brep, BooleanError> {
    let mut welder = Welder::new(weld_radius);
    // Welded vertex ids per polygon: outer ring first, then each hole ring.
    let mut welded: Vec<Vec<Vec<u32>>> = polygons
        .iter()
        .map(|polygon| {
            std::iter::once(&polygon.vertices)
                .chain(polygon.holes.iter())
                .map(|ring| ring.iter().map(|&point| welder.weld(point)).collect())
                .collect()
        })
        .collect();
    if weld_radius > tol.len {
        // Tolerant path only (the default weld radius never triggers this):
        // widening the weld can collapse a ring — a step or strip face a few
        // micrometres wide welds pairwise onto its neighbours — leaving
        // consecutive duplicate ids. Left in, such a ring would emit the
        // same edge forward and back and overuse it at `finish`. Dropping
        // consecutive duplicates (cyclically) reduces a collapsed strip to
        // two ids, below the three a face needs, so the existing
        // degenerate-ring skip drops it and its boundary becomes the shared
        // edge its neighbours already carry.
        for rings in &mut welded {
            for ring in rings {
                *ring = dedup_consecutive(ring);
            }
        }
    }
    // Tolerant path only: coincident internal face pairs. Two boxes whose
    // faces are welded together (face-to-face with a micrometre gap) leave
    // both touching faces in the soup: same welded ring, opposite normals,
    // one now-internal face per solid. Kept, they share every perimeter
    // edge with the two side faces as well, so those edges end up with four
    // uses and `finish` rejects the stitch. Dropping both faces of such a
    // pair leaves the shared perimeter to the genuine boundary faces.
    // Pairs are matched on the welded outer ring as a vertex-id cycle
    // (reversed), bucketed by sorted vertex set; hole-carrying pieces are
    // not considered.
    let mut coincident_internal = vec![false; polygons.len()];
    if weld_radius > tol.len {
        let mut buckets: BTreeMap<Vec<u32>, Vec<usize>> = BTreeMap::new();
        for (index, (polygon, rings)) in polygons.iter().zip(&welded).enumerate() {
            if !polygon.holes.is_empty() || rings[0].len() < 3 {
                continue;
            }
            let mut sorted = rings[0].clone();
            sorted.sort_unstable();
            let distinct = sorted.windows(2).all(|pair| pair[0] != pair[1]);
            if distinct {
                buckets.entry(sorted).or_default().push(index);
            }
        }
        for bucket in buckets.values() {
            for (a, &i) in bucket.iter().enumerate() {
                if coincident_internal[i] {
                    continue;
                }
                for &j in &bucket[a + 1..] {
                    if coincident_internal[j]
                        || polygons[i].normal.dot(polygons[j].normal) >= 0.0
                        || !same_cycle_reversed(&welded[i][0], &welded[j][0])
                    {
                        continue;
                    }
                    coincident_internal[i] = true;
                    coincident_internal[j] = true;
                    break;
                }
            }
        }
    }
    let all_ids: Vec<u32> = {
        let mut ids: Vec<u32> = welded.iter().flatten().flatten().copied().collect();
        ids.sort_unstable();
        ids.dedup();
        ids
    };
    // Built once per stitch: welding is finished above, so `welder.points`
    // and `all_ids` never change while stitching (the builder never mutates
    // the welder), and every T-junction pass can reuse this grid.
    // The junction radius floors at the weld radius so vertices welded at
    // the wider radius are still found inside neighbouring edges. When the
    // weld radius does not exceed `tol.len` this is exactly the historical
    // `junction_tol(tol)`.
    let jtol = if weld_radius > tol.len {
        junction_tol(tol).max(weld_radius)
    } else {
        junction_tol(tol)
    };
    let mut junction_grid = JunctionGrid::new(&all_ids, &welder.points, jtol);
    // Deliberately not `BrepBuilder::with_merge_tolerance(weld_radius)`: the
    // `Welder` above has already collapsed every point within the radius, so
    // kept representatives are pairwise farther than the builder's radius
    // and its welding could never fire — it would only add a linear scan to
    // every `add_vertex`. (Letting it fire after the fact would also break
    // `ring_uses`, whose edge map is keyed by welded ids.) The clamp
    // semantics are borrowed instead; see `effective_weld_radius`.
    let mut builder = BrepBuilder::new();
    let mut edge_map: BTreeMap<(u32, u32), EdgeId> = BTreeMap::new();
    let mut vertex_map: BTreeMap<u32, VertexId> = BTreeMap::new();
    let mut face_ids: Vec<FaceId> = Vec::new();
    let mut face_edges: Vec<Vec<EdgeId>> = Vec::new();
    let mut surface_map: BTreeMap<(usize, plumb_topo::SurfaceId), plumb_topo::SurfaceId> =
        BTreeMap::new();

    for (polygon_index, (polygon, rings)) in polygons.iter().zip(&welded).enumerate() {
        if coincident_internal[polygon_index] {
            continue;
        }
        // Vertices of this polygon's other rings must not be T-inserted into
        // this ring: a hole vertex lying on the outer ring (seam crossing)
        // would pinch the face and break the shell Euler characteristic.
        // T-junctions are for vertices of *neighbouring* faces.
        let exclude_for = |ring_index: usize| -> Vec<u32> {
            let mut v: Vec<u32> = rings
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != ring_index)
                .flat_map(|(_, r)| r.iter().copied())
                .collect();
            v.sort_unstable();
            v.dedup();
            v
        };
        // Tolerant path only: a ring the widened weld collapsed below three
        // ids is a sliver onto its neighbours, not a face — skip it *before*
        // T-junction insertion, which would otherwise resurrect it by
        // inserting the very neighbours it collapsed onto (emitting the
        // shared edge forward and back in one loop).
        if weld_radius > tol.len && rings[0].len() < 3 {
            continue;
        }
        let ids = resolve_t_junctions(
            &rings[0],
            &all_ids,
            &welder.points,
            jtol,
            &exclude_for(0),
            &mut junction_grid,
        );
        if ids.len() < 3 {
            continue;
        }
        let centroid = ids
            .iter()
            .map(|&id| welder.points[id as usize])
            .fold(Vec3::ZERO, |sum, point| sum + point)
            / ids.len() as f64;
        // Reuse the input surface when the piece came from one: a curved face
        // stays curved in the result instead of being flattened to a plane.
        let (surface, same_sense) = match polygon.surface {
            Some((source, id)) => {
                let geometry = *sources
                    .get(source)
                    .and_then(|brep| brep.surface(id))
                    .ok_or(BooleanError::DanglingReference)?;
                let key = (source, id);
                let mapped = match surface_map.get(&key) {
                    Some(&mapped) => mapped,
                    None => {
                        let mapped = builder.add_surface(geometry);
                        surface_map.insert(key, mapped);
                        mapped
                    }
                };
                let same_sense = polygon.same_sense.unwrap_or_else(|| {
                    let reference = geometry
                        .invert(centroid)
                        .and_then(|uv| geometry.normal(uv))
                        .unwrap_or(polygon.normal);
                    reference.dot(polygon.normal) > 0.0
                });
                (mapped, same_sense)
            }
            None => {
                let plane = Plane::from_normal(welder.points[ids[0] as usize], polygon.normal)
                    .ok_or(BooleanError::DegenerateEdge)?;
                (builder.add_surface(SurfaceGeom::Plane(plane)), true)
            }
        };
        let mut loops = Vec::with_capacity(rings.len());
        let mut all_edges = Vec::new();
        for (ring_index, ring) in rings.iter().enumerate() {
            // Same collapsed-ring guard as above, for hole rings (tolerant
            // path only; the outer ring was already guarded before its
            // T-junction resolution).
            if weld_radius > tol.len && ring_index > 0 && ring.len() < 3 {
                continue;
            }
            // Ring 0 was already resolved above with identical arguments
            // (`welder.points`/`all_ids` are unchanged in between), so reuse
            // it instead of resolving the outer ring a second time.
            let ring_ids = if ring_index == 0 {
                ids.clone()
            } else {
                resolve_t_junctions(
                    ring,
                    &all_ids,
                    &welder.points,
                    jtol,
                    &exclude_for(ring_index),
                    &mut junction_grid,
                )
            };
            if ring_ids.len() < 3 && loops.is_empty() {
                // Degenerate outer ring: skip the whole piece.
                loops.clear();
                break;
            }
            let uses = ring_uses(
                &mut builder,
                &mut edge_map,
                &mut vertex_map,
                &welder.points,
                &ring_ids,
                tol,
                weld_radius,
            )?;
            if uses.len() < 3 {
                if loops.is_empty() {
                    // Degenerate outer ring: skip the whole piece.
                    loops.clear();
                    break;
                }
                continue;
            }
            all_edges.extend(uses.iter().map(|&(edge, _)| edge));
            loops.push(builder.add_loop(&uses));
        }
        if loops.is_empty() {
            continue;
        }
        face_edges.push(all_edges);
        face_ids.push(builder.add_face(surface, same_sense, &loops, tol.len));
    }

    if face_ids.is_empty() {
        return Err(BooleanError::Empty);
    }
    // One shell per edge-connected component: solids that only touch at a
    // vertex (or are disjoint, or form a cavity) are separate shells, which
    // is what the Euler check expects.
    let mut edge_faces: BTreeMap<plumb_topo::EdgeId, Vec<usize>> = BTreeMap::new();
    for (slot, edges) in face_edges.iter().enumerate() {
        for &edge in edges {
            edge_faces.entry(edge).or_default().push(slot);
        }
    }
    let mut visited = vec![false; face_ids.len()];
    for start in 0..face_ids.len() {
        if visited[start] {
            continue;
        }
        let mut component = Vec::new();
        let mut stack = vec![start];
        visited[start] = true;
        while let Some(slot) = stack.pop() {
            component.push(face_ids[slot]);
            for &edge in &face_edges[slot] {
                if let Some(neighbours) = edge_faces.get(&edge) {
                    for &neighbour in neighbours {
                        if !visited[neighbour] {
                            visited[neighbour] = true;
                            stack.push(neighbour);
                        }
                    }
                }
            }
        }
        builder.add_shell(&component, true);
    }
    let brep = builder.finish().map_err(|_| BooleanError::DegenerateEdge)?;
    if let Err(e) = validate(&brep) {
        return Err(BooleanError::InvalidResult(e));
    }
    Ok(brep)
}

/// Drop consecutive duplicate ids, cyclically (`[A, A, C, C]` -> `[A, C]`,
/// `[A, C, A]` -> `[A, C]`). Used only on the tolerant stitch path, where a
/// widened weld can collapse a narrow ring onto its neighbours.
fn dedup_consecutive(ids: &[u32]) -> Vec<u32> {
    let mut out: Vec<u32> = Vec::with_capacity(ids.len());
    for &id in ids {
        if out.last() != Some(&id) {
            out.push(id);
        }
    }
    while out.len() > 1 && out.first() == out.last() {
        out.pop();
    }
    out
}

/// Whether `b` traverses the same vertex-id cycle as `a` in the opposite
/// direction (any rotation). Both rings must have distinct ids.
fn same_cycle_reversed(a: &[u32], b: &[u32]) -> bool {
    let n = a.len();
    if n < 3 || b.len() != n {
        return false;
    }
    let Some(start) = b.iter().position(|&id| id == a[0]) else {
        return false;
    };
    (0..n).all(|k| a[k] == b[(start + n - k) % n])
}

/// Build `(edge, sense)` uses for one welded ring, sharing edges through
/// `edge_map` so neighbouring faces pair their coedges.
///
/// Created vertices are stamped with `vertex_tol` (the stitch weld radius,
/// `tol.len` on the default path); the created edge keeps the `tol.len`
/// stamp. Edge curves run through the welded representative points, so a
/// raised vertex stamp covers the slack between a representative and any
/// discarded near-coincident point in validation's endpoint-gap check.
fn ring_uses(
    builder: &mut BrepBuilder,
    edge_map: &mut BTreeMap<(u32, u32), EdgeId>,
    vertex_map: &mut BTreeMap<u32, VertexId>,
    points: &[Vec3],
    ids: &[u32],
    tol: Tol,
    vertex_tol: f64,
) -> Result<Vec<(EdgeId, bool)>, BooleanError> {
    let mut uses = Vec::with_capacity(ids.len());
    for index in 0..ids.len() {
        let from = ids[index];
        let to = ids[(index + 1) % ids.len()];
        if from == to {
            continue;
        }
        let key = (from.min(to), from.max(to));
        let edge = match edge_map.get(&key) {
            Some(&edge) => edge,
            None => {
                let p0 = points[key.0 as usize];
                let p1 = points[key.1 as usize];
                let line = Line::new(p0, p1 - p0).ok_or(BooleanError::DegenerateEdge)?;
                let curve = builder.add_curve(plumb_topo::CurveGeom::Line(line));
                let v0 = *vertex_map
                    .entry(key.0)
                    .or_insert_with(|| builder.add_vertex(p0, vertex_tol));
                let v1 = *vertex_map
                    .entry(key.1)
                    .or_insert_with(|| builder.add_vertex(p1, vertex_tol));
                let edge = builder.add_edge(curve, v0, v1, 0.0, p0.distance(p1), tol.len);
                edge_map.insert(key, edge);
                edge
            }
        };
        uses.push((edge, from < to));
    }
    Ok(uses)
}

/// Tolerance for T-junction insertion during stitching. Junction vertices
/// computed by independent face-pair traces lie on the neighbouring face's
/// chord only up to that chord's sagitta at marching scale (~1e-5 mm), far
/// above model tolerance but far below the marching error already present
/// in seam geometry. 100x model tolerance covers the sagitta without
/// risking insertion of genuinely distinct nearby vertices (loop sample
/// spacing at model tolerance is larger).
fn junction_tol(tol: Tol) -> f64 {
    tol.len * 10.0
}

/// Spatial hash over the welded points for T-junction candidate gathering,
/// built once per `stitch` call and reused across every ring and every
/// fixed-point pass (the welded points do not change within a stitch).
/// Each cell carries a stamp index into `stamps`; one generation value per
/// edge replaces the per-edge cell-seen set, so a cell already visited for
/// the current edge is skipped in O(1) instead of a tree insertion.
type JunctionCell = (u32, Vec<u32>);

struct JunctionGrid {
    cell: f64,
    /// Cell key -> (stamp index, point ids in the cell).
    cells: Option<std::collections::HashMap<(i64, i64, i64), JunctionCell>>,
    stamps: Vec<u32>,
    generation: u32,
}

impl JunctionGrid {
    fn new(all_ids: &[u32], points: &[Vec3], tol: f64) -> Self {
        // numeric-const: grid cell is 256x the junction tolerance (unchanged
        // from the per-pass construction this replaces).
        let cell = tol * 256.0;
        if all_ids.len() <= 8192 {
            return Self {
                cell,
                cells: None,
                stamps: Vec::new(),
                generation: 0,
            };
        }
        use std::collections::hash_map::Entry;
        let mut cells: std::collections::HashMap<(i64, i64, i64), (u32, Vec<u32>)> =
            std::collections::HashMap::new();
        let mut next_index = 0u32;
        for &id in all_ids {
            let p = points[id as usize];
            let key = (
                (p.x / cell).floor() as i64,
                (p.y / cell).floor() as i64,
                (p.z / cell).floor() as i64,
            );
            match cells.entry(key) {
                Entry::Occupied(mut entry) => entry.get_mut().1.push(id),
                Entry::Vacant(entry) => {
                    entry.insert((next_index, vec![id]));
                    next_index += 1;
                }
            }
        }
        Self {
            cell,
            stamps: vec![0; next_index as usize],
            generation: 0,
            cells: Some(cells),
        }
    }
}

/// Insert any welded vertex that lies strictly inside an edge, in order.
/// Vertices in `exclude` (another ring of the same face) are not inserted.
///
/// Iterates to a fixed point: at a junction where this ring spans a gap
/// between two traces with one long chord, only the trace points near the
/// chord's ends lie within tolerance of it on the first pass (the chord
/// cuts the corner at the junction). Once those are inserted, the
/// remaining trace points lie on the subdivided sub-chords, within
/// tolerance of them, so a second pass pairs the edges. Later passes only
/// insert vertices not already in the ring, so iteration terminates.
fn resolve_t_junctions(
    ids: &[u32],
    all_ids: &[u32],
    points: &[Vec3],
    tol: f64,
    exclude: &[u32],
    grid: &mut JunctionGrid,
) -> Vec<u32> {
    let mut current = ids.to_vec();
    let mut first = true;
    let mut passes = 0usize;
    loop {
        passes += 1;
        if passes > 64 {
            // Safety valve: return the current ring rather than iterating
            // forever when insertion trickles without converging (observed
            // on near-tangent seam/rim grazes, where each pass inserts only
            // the next sample along the graze).
            return current;
        }
        let pass_exclude: Vec<u32> = if first {
            exclude.to_vec()
        } else {
            let mut v = exclude.to_vec();
            v.extend(current.iter().copied());
            v.sort_unstable();
            v.dedup();
            v
        };
        let next = resolve_t_junctions_once(&current, all_ids, points, tol, &pass_exclude, grid);
        first = false;
        if next.len() == current.len() {
            return next;
        }
        current = next;
    }
}

fn resolve_t_junctions_once(
    ids: &[u32],
    all_ids: &[u32],
    points: &[Vec3],
    tol: f64,
    exclude: &[u32],
    grid: &mut JunctionGrid,
) -> Vec<u32> {
    // For large welded sets, gather candidates through the prebuilt spatial
    // grid instead of scanning every point for every edge. Candidates are
    // sorted and deduplicated before use, so hash iteration order cannot
    // leak into the output.
    let JunctionGrid {
        cell,
        cells,
        stamps,
        generation,
    } = grid;
    let cell = *cell;
    let cell_of = |p: Vec3| {
        (
            (p.x / cell).floor() as i64,
            (p.y / cell).floor() as i64,
            (p.z / cell).floor() as i64,
        )
    };

    let mut out = Vec::with_capacity(ids.len());
    for index in 0..ids.len() {
        let from = ids[index];
        let to = ids[(index + 1) % ids.len()];
        out.push(from);
        let p0 = points[from as usize];
        let p1 = points[to as usize];
        let direction = p1 - p0;
        let length_squared = direction.length_squared();
        if length_squared == 0.0 {
            continue;
        }
        // Candidate vertices: grid neighbourhood along the segment, or all.
        let mut candidates: Vec<u32> = Vec::new();
        let use_grid = match cells {
            Some(cells) => {
                // numeric-const: samples spaced at half a cell along the
                // edge (unchanged).
                let steps = (length_squared.sqrt() / (cell * 0.5)).ceil() as i64;
                if steps > all_ids.len() as i64 {
                    false
                } else {
                    // One generation per edge: `stamps[idx] == generation`
                    // marks a cell already gathered for this edge, exactly
                    // the set the former per-edge seen-set held. Absent
                    // cells have no stamp slot and are simply re-probed;
                    // they contribute no candidates either way.
                    *generation = generation.wrapping_add(1);
                    if *generation == 0 {
                        stamps.iter_mut().for_each(|stamp| *stamp = 0);
                        *generation = 1;
                    }
                    let generation = *generation;
                    for step in 0..=steps {
                        let sample = p0.lerp(p1, step as f64 / steps.max(1) as f64);
                        let (cx, cy, cz) = cell_of(sample);
                        for dx in -1..=1 {
                            for dy in -1..=1 {
                                for dz in -1..=1 {
                                    let key = (cx + dx, cy + dy, cz + dz);
                                    if let Some(&(index, ref ids_in_cell)) = cells.get(&key) {
                                        if stamps[index as usize] == generation {
                                            continue;
                                        }
                                        stamps[index as usize] = generation;
                                        candidates.extend(ids_in_cell.iter().copied());
                                    }
                                }
                            }
                        }
                    }
                    true
                }
            }
            None => false,
        };
        let candidate_ref: &[u32] = if use_grid {
            candidates.sort_unstable();
            candidates.dedup();
            &candidates
        } else {
            all_ids
        };
        let mut interior: Vec<(f64, u32)> = Vec::new();
        for &candidate in candidate_ref {
            if candidate == from || candidate == to || exclude.binary_search(&candidate).is_ok() {
                continue;
            }
            let point = points[candidate as usize];
            let t = (point - p0).dot(direction) / length_squared;
            if !(t > 0.0 && t < 1.0) {
                continue;
            }
            let projected = p0 + direction * t;
            if projected.distance(point) <= tol {
                interior.push((t, candidate));
            }
        }
        interior.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, id) in interior {
            if out.last() != Some(&id) {
                out.push(id);
            }
        }
    }
    // Drop the accidental closing duplicate.
    if out.len() > 1 && out[0] == out[out.len() - 1] {
        out.pop();
    }
    out
}

struct Welder {
    points: Vec<Vec3>,
    tol: f64,
    /// Spatial hash with cell size = tolerance: points within tolerance of
    /// each other always lie in the same or a neighbouring cell. Lookup order
    /// is fixed (cell offsets in a fixed sequence), so representative choice
    /// is deterministic.
    grid: std::collections::HashMap<(i64, i64, i64), Vec<u32>>,
}

impl Welder {
    fn new(tol: f64) -> Self {
        Self {
            points: Vec::new(),
            tol,
            grid: std::collections::HashMap::new(),
        }
    }

    fn cell(&self, point: Vec3) -> (i64, i64, i64) {
        (
            (point.x / self.tol).floor() as i64,
            (point.y / self.tol).floor() as i64,
            (point.z / self.tol).floor() as i64,
        )
    }

    fn weld(&mut self, point: Vec3) -> u32 {
        let (cx, cy, cz) = self.cell(point);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(candidates) = self.grid.get(&(cx + dx, cy + dy, cz + dz)) {
                        for &index in candidates {
                            if self.points[index as usize].distance(point) <= self.tol {
                                return index;
                            }
                        }
                    }
                }
            }
        }
        let id = self.points.len() as u32;
        self.points.push(point);
        self.grid.entry((cx, cy, cz)).or_default().push(id);
        id
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Tol;
    use plumb_topo::{box_brep, mass_properties, sphere_brep};

    fn boxed(size: Vec3, center: Vec3) -> Brep {
        let mut brep = box_brep(size).expect("valid box");
        for vertex in &mut brep.vertices {
            vertex.point += center;
        }
        for curve in &mut brep.curves {
            if let plumb_topo::CurveGeom::Line(line) = *curve {
                *curve = plumb_topo::CurveGeom::Line(
                    Line::new(line.origin + center, line.direction).expect("line"),
                );
            }
        }
        for surface in &mut brep.surfaces {
            if let SurfaceGeom::Plane(plane) = *surface {
                *surface = SurfaceGeom::Plane(
                    Plane::new(plane.origin + center, plane.u_axis, plane.v_axis).expect("plane"),
                );
            }
        }
        brep
    }

    fn volume(brep: &Brep) -> f64 {
        mass_properties(brep).expect("mass").volume
    }

    fn sphere_at(radius: f64, center: Vec3) -> Brep {
        sphere_brep(radius)
            .expect("valid sphere")
            .transformed(plumb_math::Transform::from_parts(
                plumb_math::Quat::IDENTITY,
                center,
                1.0,
            ))
    }

    #[test]
    fn tangent_spheres_union_is_two_shells_and_intersection_is_empty() {
        // Externally tangent at (2, 0, 0): centres 2 and 3 apart, radii 1+2.
        let a = sphere_at(1.0, Vec3::ZERO);
        let b = sphere_at(2.0, Vec3::new(3.0, 0.0, 0.0));
        let union = boolean_solids(&a, &b, BooleanOp::Union, Tol::STANDARD)
            .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(union.shells.len(), 2);
        let expected = 4.0 / 3.0 * std::f64::consts::PI * (1.0 + 8.0);
        assert!(
            (volume(&union) - expected).abs() / expected < 1e-9,
            "{} vs {expected}",
            volume(&union)
        );
        assert!(matches!(
            boolean_solids(&a, &b, BooleanOp::Intersection, Tol::STANDARD),
            Err(BooleanError::Empty)
        ));
        let difference = boolean_solids(&a, &b, BooleanOp::Difference, Tol::STANDARD)
            .unwrap_or_else(|e| panic!("{e}"));
        assert!((volume(&difference) - 4.0 / 3.0 * std::f64::consts::PI).abs() < 1e-9);
    }

    #[test]
    fn union_of_overlapping_boxes() {
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(1.0, 0.0, 0.0));
        let result = boolean_solids(&a, &b, BooleanOp::Union, Tol::STANDARD)
            .unwrap_or_else(|e| panic!("{e}"));
        // 8 + 8 - 4
        assert!(
            (volume(&result) - 12.0).abs() / 12.0 < 1e-9,
            "{}",
            volume(&result)
        );
    }

    #[test]
    fn difference_of_overlapping_boxes() {
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(1.0, 0.0, 0.0));
        let result = boolean_solids(&a, &b, BooleanOp::Difference, Tol::STANDARD)
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(
            (volume(&result) - 4.0).abs() / 4.0 < 1e-9,
            "{}",
            volume(&result)
        );
    }

    #[test]
    fn intersection_of_overlapping_boxes() {
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(1.0, 0.0, 0.0));
        let result = boolean_solids(&a, &b, BooleanOp::Intersection, Tol::STANDARD)
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(
            (volume(&result) - 4.0).abs() / 4.0 < 1e-9,
            "{}",
            volume(&result)
        );
    }

    #[test]
    fn union_of_disjoint_boxes_has_two_shells() {
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(10.0, 0.0, 0.0));
        let result = boolean_solids(&a, &b, BooleanOp::Union, Tol::STANDARD)
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(
            (volume(&result) - 16.0).abs() / 16.0 < 1e-9,
            "{}",
            volume(&result)
        );
    }

    #[test]
    fn boolean_identities_hold_for_box_pairs() {
        // V(A∪B) + V(A∩B) = V(A) + V(B) and V(A−B) = V(A) − V(A∩B).
        let pairs = [
            (Vec3::ZERO, Vec3::new(1.0, 0.0, 0.0)),
            (Vec3::ZERO, Vec3::new(0.5, 0.25, -0.75)),
            (Vec3::ZERO, Vec3::new(10.0, 0.0, 0.0)),
            (Vec3::ZERO, Vec3::new(0.25, 0.25, 0.25)),
        ];
        for (offset_a, offset_b) in pairs {
            let a = boxed(Vec3::splat(2.0), offset_a);
            let b = boxed(Vec3::splat(2.0), offset_b);
            let measure = |op| match boolean_solids(&a, &b, op, Tol::STANDARD) {
                Ok(result) => volume(&result),
                Err(BooleanError::Empty) => 0.0,
                Err(error) => panic!("{error}"),
            };
            let union = measure(BooleanOp::Union);
            let intersection = measure(BooleanOp::Intersection);
            let difference = measure(BooleanOp::Difference);
            assert!(
                (union + intersection - 16.0).abs() < 1e-9,
                "{union} {intersection}"
            );
            assert!(
                (difference - (8.0 - intersection)).abs() < 1e-9,
                "{difference} {intersection}"
            );
        }
    }

    #[test]
    fn identical_boxes_union_and_intersect_to_themselves() {
        let a = boxed(Vec3::new(2.0, 3.0, 4.0), Vec3::ZERO);
        let b = a.clone();
        let union =
            volume(&boolean_solids(&a, &b, BooleanOp::Union, Tol::STANDARD).expect("union"));
        let intersection = volume(
            &boolean_solids(&a, &b, BooleanOp::Intersection, Tol::STANDARD).expect("intersection"),
        );
        assert!((union - 24.0).abs() < 1e-9, "{union}");
        assert!((intersection - 24.0).abs() < 1e-9, "{intersection}");
    }

    fn rotated_box(size: Vec3, center: Vec3, angle: f64) -> Brep {
        let axis = Vec3::new(0.3, 0.5, 0.8).normalized().expect("axis");
        let rotation = plumb_math::Quat::from_axis_angle(axis, angle);
        box_brep(size)
            .expect("valid box")
            .transformed(plumb_math::Transform::from_parts(rotation, center, 1.0))
    }

    #[test]
    fn bsp_and_convex_engines_agree_on_rotated_boxes() {
        let a = boxed(Vec3::new(3.0, 2.0, 2.5), Vec3::ZERO);
        let b = rotated_box(Vec3::splat(2.0), Vec3::new(0.7, 0.3, 0.2), 0.6);
        let bsp =
            volume(&boolean_solids(&a, &b, BooleanOp::Intersection, Tol::STANDARD).expect("bsp"));
        let convex =
            volume(&crate::boolean::intersect_solids(&a, &b, Tol::STANDARD).expect("convex"));
        assert!(convex > 0.0);
        assert!((bsp - convex).abs() / convex < 1e-9, "{bsp} vs {convex}");
    }

    #[test]
    fn face_touching_boxes_never_produce_a_volume() {
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(2.0, 0.0, 0.0));
        // The intersection is a zero-volume square: it must be empty or rejected.
        match boolean_solids(&a, &b, BooleanOp::Intersection, Tol::STANDARD) {
            Err(_) => {}
            Ok(result) => {
                let mass = mass_properties(&result).expect("mass");
                assert!(mass.volume.abs() < 1e-12, "{}", mass.volume);
            }
        }
        let union =
            volume(&boolean_solids(&a, &b, BooleanOp::Union, Tol::STANDARD).expect("union"));
        assert!((union - 16.0).abs() < 1e-9, "{union}");
    }

    #[test]
    fn thin_overlap_keeps_the_identity() {
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(2.0 - 1e-4, 0.0, 0.0)); // numeric-const: thin-overlap test offset
        let intersection = volume(
            &boolean_solids(&a, &b, BooleanOp::Intersection, Tol::STANDARD).expect("intersection"),
        );
        let expected = 2.0 * 2.0 * 1e-4;
        assert!(
            (intersection - expected).abs() / expected < 1e-9,
            "{intersection}"
        );
        let union =
            volume(&boolean_solids(&a, &b, BooleanOp::Union, Tol::STANDARD).expect("union"));
        assert!((union - (16.0 - expected)).abs() < 1e-9, "{union}");
    }

    #[test]
    fn tolerant_union_welds_offset_overlapping_boxes() {
        // numeric-const: 3e-6 lateral offset is beyond Tol::STANDARD.len
        // (1e-6) but within the merge radius below (and within TOL_LEN_MAX).
        const OFFSET: f64 = 3e-6;
        // numeric-const: merge radius for the tolerant calls below.
        const MERGE_TOL: f64 = 5e-6;
        // numeric-const: tolerant-volume bound. Welded representatives snap
        // the offset faces onto each other, so the stitched volume deviates
        // from analytic by O(OFFSET * face area), far below this bound.
        const VOLUME_BOUND: f64 = 1e-4;
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(1.0, OFFSET, 0.0));
        // Analytic overlap of the two boxes: 1 x (2 - OFFSET) x 2.
        let overlap = 1.0 * (2.0 - OFFSET) * 2.0;

        assert!(
            boolean_solids(&a, &b, BooleanOp::Union, Tol::STANDARD).is_err(),
            "default stitch must reject the 3e-6 offset"
        );

        let union = boolean_solids_tolerant(&a, &b, BooleanOp::Union, Tol::STANDARD, MERGE_TOL)
            .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(union.shells.len(), 1);
        plumb_topo::validate(&union).expect("tolerant union must validate");
        let union_volume = volume(&union);
        assert!(
            (union_volume - (16.0 - overlap)).abs() < VOLUME_BOUND,
            "{union_volume} vs analytic {}",
            16.0 - overlap
        );
        assert!(
            union.vertices.iter().all(|vertex| vertex.tol == MERGE_TOL),
            "welded vertices must be stamped with the merge radius"
        );

        let difference =
            boolean_solids_tolerant(&a, &b, BooleanOp::Difference, Tol::STANDARD, MERGE_TOL)
                .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(difference.shells.len(), 1);
        let difference_volume = volume(&difference);
        assert!(
            (difference_volume - (8.0 - overlap)).abs() < VOLUME_BOUND,
            "{difference_volume}"
        );

        let intersection =
            boolean_solids_tolerant(&a, &b, BooleanOp::Intersection, Tol::STANDARD, MERGE_TOL)
                .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(intersection.shells.len(), 1);
        let intersection_volume = volume(&intersection);
        assert!(
            (intersection_volume - overlap).abs() < VOLUME_BOUND,
            "{intersection_volume}"
        );
    }

    #[test]
    fn tolerant_union_welds_face_gap_boxes_into_one_solid() {
        // numeric-const: 3e-6 face-to-face gap, beyond Tol::STANDARD.len.
        const GAP: f64 = 3e-6;
        // numeric-const: merge radius for the tolerant call below.
        const MERGE_TOL: f64 = 5e-6;
        // numeric-const: tolerant-volume bound (see previous test).
        const VOLUME_BOUND: f64 = 1e-4;
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(2.0 + GAP, 0.0, 0.0));

        let default = boolean_solids(&a, &b, BooleanOp::Union, Tol::STANDARD)
            .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(default.shells.len(), 2);
        assert!((volume(&default) - 16.0).abs() / 16.0 < 1e-9);

        let union = boolean_solids_tolerant(&a, &b, BooleanOp::Union, Tol::STANDARD, MERGE_TOL)
            .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(union.shells.len(), 1);
        plumb_topo::validate(&union).expect("tolerant union must validate");
        let union_volume = volume(&union);
        assert!((union_volume - 16.0).abs() < VOLUME_BOUND, "{union_volume}");
    }

    #[test]
    fn tolerant_merge_tol_is_clamped_like_builder_add_vertex() {
        // numeric-const: 5e-7 is below Tol::STANDARD.len and clamps up to it;
        // 5e-6 is the in-range merge radius; 1e-3 exceeds TOL_LEN_MAX.
        assert_eq!(
            effective_weld_radius(Tol::STANDARD, 5e-7),
            Tol::STANDARD.len
        );
        assert_eq!(effective_weld_radius(Tol::STANDARD, 5e-6), 5e-6);
        assert_eq!(
            effective_weld_radius(Tol::STANDARD, 1e-3),
            plumb_math::TOL_LEN_MAX
        );
        assert_eq!(effective_weld_radius(Tol::STANDARD, 0.0), Tol::STANDARD.len);
        assert_eq!(
            effective_weld_radius(Tol::STANDARD, -1.0),
            Tol::STANDARD.len
        );
        assert_eq!(
            effective_weld_radius(Tol::STANDARD, f64::NAN),
            Tol::STANDARD.len
        );

        // numeric-const: same 3e-6 offset geometry as the welding test.
        const OFFSET: f64 = 3e-6;
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(1.0, OFFSET, 0.0));
        assert!(
            boolean_solids_tolerant(&a, &b, BooleanOp::Union, Tol::STANDARD, 5e-7).is_err(),
            "a merge radius clamped to tol.len must behave like the default"
        );
        let capped = boolean_solids_tolerant(&a, &b, BooleanOp::Union, Tol::STANDARD, 1e-3)
            .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(capped.shells.len(), 1);
        assert!(
            capped
                .vertices
                .iter()
                .all(|vertex| vertex.tol == plumb_math::TOL_LEN_MAX),
            "an over-cap merge radius must stamp vertices at the cap"
        );
    }

    #[test]
    fn tolerant_union_of_disjoint_boxes_stays_two_shells() {
        // The boxes are separated in y by 1mm (their x faces are offset by
        // 3e-6): no stitch vertices across the solids lie within the merge
        // radius, so the tolerant stitch welds nothing between them. The
        // merge is stitch-level, not proximity fusion.
        // numeric-const: 3e-6 x offset, beyond Tol::STANDARD.len.
        const OFFSET_X: f64 = 3e-6;
        // numeric-const: merge radius for the tolerant call below.
        const MERGE_TOL: f64 = 5e-6;
        let a = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::new(2.0 + OFFSET_X, 3.0, 0.0));
        let union = boolean_solids_tolerant(&a, &b, BooleanOp::Union, Tol::STANDARD, MERGE_TOL)
            .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(union.shells.len(), 2);
        let union_volume = volume(&union);
        assert!((union_volume - 16.0).abs() / 16.0 < 1e-9, "{union_volume}");
    }

    #[test]
    fn tolerant_nonplanar_inputs_match_default_for_now() {
        // Overlapping spheres take the arrangement path, which is not yet
        // threaded with merge_tol (documented limitation): the tolerant
        // entry point must reproduce the default there.
        // numeric-const: merge radius for the tolerant call below.
        const MERGE_TOL: f64 = 5e-6;
        let a = sphere_at(1.0, Vec3::ZERO);
        let b = sphere_at(1.0, Vec3::new(1.0, 0.0, 0.0));
        let default = boolean_solids(&a, &b, BooleanOp::Union, Tol::STANDARD)
            .unwrap_or_else(|e| panic!("{e}"));
        let tolerant = boolean_solids_tolerant(&a, &b, BooleanOp::Union, Tol::STANDARD, MERGE_TOL)
            .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(tolerant.shells.len(), default.shells.len());
        assert_eq!(volume(&tolerant), volume(&default));
    }

    #[test]
    fn nested_difference_leaves_a_shell() {
        let a = boxed(Vec3::splat(4.0), Vec3::ZERO);
        let b = boxed(Vec3::splat(2.0), Vec3::ZERO);
        let result = boolean_solids(&a, &b, BooleanOp::Difference, Tol::STANDARD)
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(
            (volume(&result) - 56.0).abs() / 56.0 < 1e-9,
            "{}",
            volume(&result)
        );
    }
}

#[cfg(test)]
mod locate_tests {
    use super::*;
    use plumb_topo::box_brep;
    use plumb_topo::classify::{PointLocation, locate_point};
    use plumb_topo::mass_properties;

    #[test]
    fn difference_result_has_a_cavity() {
        let outer = box_brep(Vec3::splat(4.0)).expect("box");
        let inner = box_brep(Vec3::splat(2.0)).expect("box");
        let shell =
            boolean_solids(&outer, &inner, BooleanOp::Difference, Tol::STANDARD).expect("boolean");
        assert_eq!(
            locate_point(&shell, Vec3::new(1.5, 0.0, 0.0), Tol::STANDARD),
            Ok(PointLocation::Inside)
        );
        assert_eq!(
            locate_point(&shell, Vec3::ZERO, Tol::STANDARD),
            Ok(PointLocation::Outside)
        );
    }

    #[test]
    fn intersection_result_is_located_inside_both_inputs() {
        let a = box_brep(Vec3::splat(2.0)).expect("box");
        let b = box_brep(Vec3::splat(2.0)).expect("box").transformed(
            plumb_math::Transform::from_parts(
                plumb_math::Quat::from_axis_angle(Vec3::Z, 0.5),
                Vec3::new(0.5, 0.5, 0.5),
                1.0,
            ),
        );
        let common =
            boolean_solids(&a, &b, BooleanOp::Intersection, Tol::STANDARD).expect("boolean");
        let mass = mass_properties(&common).expect("mass");
        assert_eq!(
            locate_point(&common, mass.centroid, Tol::STANDARD),
            Ok(PointLocation::Inside)
        );
        // A point just outside the first box is outside the intersection too.
        assert_eq!(
            locate_point(&common, Vec3::new(3.0, 0.0, 0.0), Tol::STANDARD),
            Ok(PointLocation::Outside)
        );
    }
}
