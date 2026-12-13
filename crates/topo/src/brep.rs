//! The arena B-rep: entities, typed indices and the builder that links them.

use plumb_math::Vec3;

use crate::geom::{CurveGeom, SurfaceGeom};

macro_rules! id {
    ($(#[$doc:meta])* $name:ident) => {
        $(#[$doc])*
        #[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub struct $name(pub u32);

        impl $name {
            /// The arena index of this entity.
            #[must_use]
            pub const fn index(self) -> usize {
                self.0 as usize
            }
        }
    };
}

id!(/// Index of a [`Vertex`] in [`Brep::vertices`].
    VertexId);
id!(/// Index of an [`Edge`] in [`Brep::edges`].
    EdgeId);
id!(/// Index of a [`Coedge`] in [`Brep::coedges`].
    CoedgeId);
id!(/// Index of a [`Loop`] in [`Brep::loops`].
    LoopId);
id!(/// Index of a [`Face`] in [`Brep::faces`].
    FaceId);
id!(/// Index of a [`Shell`] in [`Brep::shells`].
    ShellId);
id!(/// Index of a [`SurfaceGeom`] in [`Brep::surfaces`].
    SurfaceId);
id!(/// Index of a [`CurveGeom`] in [`Brep::curves`].
    CurveId);

/// A topological vertex: a point with its tolerance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vertex {
    pub point: Vec3,
    pub tol: f64,
}

/// A topological edge: a curve segment between two vertices.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edge {
    pub curve: CurveId,
    pub v0: VertexId,
    pub v1: VertexId,
    /// Parameter of `v0` on the curve.
    pub t0: f64,
    /// Parameter of `v1` on the curve.
    pub t1: f64,
    pub tol: f64,
}

/// One oriented use of an edge by a loop.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Coedge {
    pub edge: EdgeId,
    pub next: CoedgeId,
    pub prev: CoedgeId,
    /// The other use of the same edge, once the builder has paired them.
    pub partner: Option<CoedgeId>,
    /// `true` when the loop traverses the edge from `t0` to `t1`.
    pub sense: bool,
    /// Optional curve of this coedge in the face's parameter space.
    pub pcurve: Option<CurveGeom>,
}

/// A closed cycle of coedges bounding a face. The first loop of a face is its
/// outer boundary; further loops are holes.
#[derive(Clone, Debug, PartialEq)]
pub struct Loop {
    pub coedges: Vec<CoedgeId>,
}

/// A face: a surface patch bounded by loops.
#[derive(Clone, Debug, PartialEq)]
pub struct Face {
    pub surface: SurfaceId,
    pub loops: Vec<LoopId>,
    /// `true` when the face normal agrees with the surface normal.
    pub same_sense: bool,
    pub tol: f64,
}

/// A connected set of faces.
#[derive(Clone, Debug, PartialEq)]
pub struct Shell {
    pub faces: Vec<FaceId>,
    /// `true` for an outward-oriented closed shell.
    pub orientation: bool,
}

/// An arena B-rep. One [`Brep`] is one solid (one or more shells).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Brep {
    pub vertices: Vec<Vertex>,
    pub edges: Vec<Edge>,
    pub coedges: Vec<Coedge>,
    pub loops: Vec<Loop>,
    pub faces: Vec<Face>,
    pub shells: Vec<Shell>,
    pub surfaces: Vec<SurfaceGeom>,
    pub curves: Vec<CurveGeom>,
}

impl Brep {
    /// Look up a vertex, or `None` if the index is out of range.
    #[must_use]
    pub fn vertex(&self, id: VertexId) -> Option<&Vertex> {
        self.vertices.get(id.index())
    }

    /// Look up an edge, or `None` if the index is out of range.
    #[must_use]
    pub fn edge(&self, id: EdgeId) -> Option<&Edge> {
        self.edges.get(id.index())
    }

    /// Look up a coedge, or `None` if the index is out of range.
    #[must_use]
    pub fn coedge(&self, id: CoedgeId) -> Option<&Coedge> {
        self.coedges.get(id.index())
    }

    /// Look up a loop, or `None` if the index is out of range.
    #[must_use]
    pub fn loop_(&self, id: LoopId) -> Option<&Loop> {
        self.loops.get(id.index())
    }

    /// Look up a face, or `None` if the index is out of range.
    #[must_use]
    pub fn face(&self, id: FaceId) -> Option<&Face> {
        self.faces.get(id.index())
    }

    /// Look up a shell, or `None` if the index is out of range.
    #[must_use]
    pub fn shell(&self, id: ShellId) -> Option<&Shell> {
        self.shells.get(id.index())
    }

    /// Look up a surface, or `None` if the index is out of range.
    #[must_use]
    pub fn surface(&self, id: SurfaceId) -> Option<&SurfaceGeom> {
        self.surfaces.get(id.index())
    }

    /// Look up a curve, or `None` if the index is out of range.
    #[must_use]
    pub fn curve(&self, id: CurveId) -> Option<&CurveGeom> {
        self.curves.get(id.index())
    }

    /// The edge attached to a coedge, if both indices are valid.
    #[must_use]
    pub fn coedge_edge(&self, id: CoedgeId) -> Option<&Edge> {
        self.coedge(id).and_then(|coedge| self.edge(coedge.edge))
    }

    /// A copy with every geometric entity moved by a rigid transform.
    ///
    /// Topology, indices, senses and tolerances are unchanged; only points,
    /// curve and surface frames move. Radii are preserved (the transform is
    /// rigid: rotation and translation).
    #[must_use]
    pub fn transformed(&self, transform: plumb_math::Transform) -> Self {
        let mut result = self.clone();
        for vertex in &mut result.vertices {
            vertex.point = transform.apply_point(vertex.point);
        }
        for curve in &mut result.curves {
            *curve = match *curve {
                CurveGeom::Line(line) => CurveGeom::Line(plumb_geom::Line {
                    origin: transform.apply_point(line.origin),
                    direction: transform.apply_vector(line.direction),
                }),
                CurveGeom::Circle(circle) => CurveGeom::Circle(plumb_geom::Circle {
                    center: transform.apply_point(circle.center),
                    u_axis: transform.apply_vector(circle.u_axis),
                    v_axis: transform.apply_vector(circle.v_axis),
                    radius: circle.radius,
                }),
                CurveGeom::Ellipse(ellipse) => CurveGeom::Ellipse(plumb_geom::Ellipse {
                    center: transform.apply_point(ellipse.center),
                    u_axis: transform.apply_vector(ellipse.u_axis),
                    v_axis: transform.apply_vector(ellipse.v_axis),
                    a: ellipse.a,
                    b: ellipse.b,
                }),
            };
        }
        for surface in &mut result.surfaces {
            *surface = match *surface {
                SurfaceGeom::Plane(plane) => SurfaceGeom::Plane(plumb_geom::Plane {
                    origin: transform.apply_point(plane.origin),
                    u_axis: transform.apply_vector(plane.u_axis),
                    v_axis: transform.apply_vector(plane.v_axis),
                }),
                SurfaceGeom::Cylinder(cylinder) => SurfaceGeom::Cylinder(plumb_geom::Cylinder {
                    origin: transform.apply_point(cylinder.origin),
                    axis: transform.apply_vector(cylinder.axis),
                    radius: cylinder.radius,
                    e1: transform.apply_vector(cylinder.e1),
                    e2: transform.apply_vector(cylinder.e2),
                }),
                SurfaceGeom::Cone(cone) => SurfaceGeom::Cone(plumb_geom::Cone {
                    apex: transform.apply_point(cone.apex),
                    axis: transform.apply_vector(cone.axis),
                    half_angle: cone.half_angle,
                    e1: transform.apply_vector(cone.e1),
                    e2: transform.apply_vector(cone.e2),
                }),
                SurfaceGeom::Sphere(sphere) => SurfaceGeom::Sphere(plumb_geom::Sphere {
                    center: transform.apply_point(sphere.center),
                    radius: sphere.radius,
                    e1: transform.apply_vector(sphere.e1),
                    e2: transform.apply_vector(sphere.e2),
                    axis: transform.apply_vector(sphere.axis),
                }),
                SurfaceGeom::Torus(torus) => SurfaceGeom::Torus(plumb_geom::Torus {
                    center: transform.apply_point(torus.center),
                    axis: transform.apply_vector(torus.axis),
                    major: torus.major,
                    minor: torus.minor,
                    e1: transform.apply_vector(torus.e1),
                    e2: transform.apply_vector(torus.e2),
                }),
            };
        }
        result
    }
}

/// Appends entities to a [`Brep`] and links their references.
///
/// Loops are created complete (next/prev links). Edge partners are paired by
/// [`BrepBuilder::finish`], once every face exists.
///
/// By default [`BrepBuilder::add_vertex`] always appends a new vertex, even
/// when the point coincides with an existing one. The opt-in tolerant merge
/// described on [`BrepBuilder::with_merge_tolerance`] widens that behaviour
/// only for builders that ask for it.
#[derive(Clone, Debug, Default)]
pub struct BrepBuilder {
    brep: Brep,
    /// Opt-in vertex-weld radius; `0.0` (the default) disables welding.
    merge_tol: f64,
}

impl BrepBuilder {
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Opt into tolerant vertex welding in [`BrepBuilder::add_vertex`].
    ///
    /// When `merge_tol` is positive and finite, a new point is welded onto
    /// an existing vertex instead of appended whenever it lies within the
    /// effective radius (see [`BrepBuilder::add_vertex`]). Setting this
    /// after some vertices were added only affects subsequent calls; there
    /// is no retroactive merge, and [`BrepBuilder::finish`] never merges.
    ///
    /// A non-positive or non-finite `merge_tol` disables welding, exactly
    /// like leaving it unset. The default (unset, i.e. `0.0`) preserves the
    /// historical behaviour bit-for-bit: every call appends a new vertex.
    ///
    /// Choosing `merge_tol` is the caller's responsibility. It may exceed
    /// the model `Tol::len`, and the builder does not bless the result:
    /// welding does not widen the kept vertex's tolerance or move any curve,
    /// so [`crate::validate`] still checks edge-endpoint gaps and entity
    /// tolerance caps against the stored per-entity tolerances. Callers
    /// whose curves end at the split (pre-merge) points must align that
    /// geometry (or their per-entity tolerances, within the validator's
    /// cap) themselves if the merged B-rep is to validate.
    #[must_use]
    pub fn with_merge_tolerance(mut self, merge_tol: f64) -> Self {
        self.merge_tol = merge_tol;
        self
    }

    /// The partially built B-rep.
    #[must_use]
    pub fn brep(&self) -> &Brep {
        &self.brep
    }

    pub fn add_surface(&mut self, surface: SurfaceGeom) -> SurfaceId {
        let id = SurfaceId(self.brep.surfaces.len() as u32);
        self.brep.surfaces.push(surface);
        id
    }

    pub fn add_curve(&mut self, curve: CurveGeom) -> CurveId {
        let id = CurveId(self.brep.curves.len() as u32);
        self.brep.curves.push(curve);
        id
    }

    /// Add a vertex at `point` with tolerance `tol` and return its id.
    ///
    /// Without merge tolerance (the default) this always appends a new
    /// vertex, even for a coincident point. With merge tolerance enabled
    /// via [`BrepBuilder::with_merge_tolerance`], points are instead welded
    /// at add time:
    ///
    /// * The effective weld radius for this call is
    ///   `max(merge_tol, tol)`, compared inclusively on squared distance.
    ///   A positive `merge_tol` smaller than this call's `tol` is therefore
    ///   clamped up to `tol`; enabling merging never narrows it below `tol`.
    /// * Only already-kept vertices are candidates. The nearest candidate
    ///   wins; an exact distance tie breaks to the lowest [`VertexId`]
    ///   (the scan replaces the best candidate only on a strictly smaller
    ///   squared distance, and vertices are scanned in id order).
    /// * The kept vertex is returned unchanged — its point and tolerance
    ///   are the first-created ones; the incoming point is discarded and
    ///   the incoming `tol` is not stored (it only feeds the clamp above).
    ///   Points are compared against kept vertices only, so welding is
    ///   greedy in insertion order with no transitive chaining through
    ///   discarded points and no averaging.
    ///
    /// The scan is linear in the number of kept vertices per call when
    /// merging is enabled, and is skipped entirely when it is not.
    pub fn add_vertex(&mut self, point: Vec3, tol: f64) -> VertexId {
        if self.merge_tol > 0.0 && self.merge_tol.is_finite() {
            let effective = self.merge_tol.max(tol);
            let limit_sq = effective * effective;
            let mut best: Option<(VertexId, f64)> = None;
            for (index, vertex) in self.brep.vertices.iter().enumerate() {
                let dist_sq = point.distance_squared(vertex.point);
                if dist_sq <= limit_sq && best.is_none_or(|(_, best_sq)| dist_sq < best_sq) {
                    best = Some((VertexId(index as u32), dist_sq));
                }
            }
            if let Some((id, _)) = best {
                return id;
            }
        }
        let id = VertexId(self.brep.vertices.len() as u32);
        self.brep.vertices.push(Vertex { point, tol });
        id
    }

    pub fn add_edge(
        &mut self,
        curve: CurveId,
        v0: VertexId,
        v1: VertexId,
        t0: f64,
        t1: f64,
        tol: f64,
    ) -> EdgeId {
        let id = EdgeId(self.brep.edges.len() as u32);
        self.brep.edges.push(Edge {
            curve,
            v0,
            v1,
            t0,
            t1,
            tol,
        });
        id
    }

    /// Add a loop from `(edge, sense)` uses and return its id.
    pub fn add_loop(&mut self, uses: &[(EdgeId, bool)]) -> LoopId {
        let id = LoopId(self.brep.loops.len() as u32);
        let base = self.brep.coedges.len() as u32;
        let count = uses.len() as u32;
        let mut coedges = Vec::with_capacity(uses.len());
        for (index, &(edge, sense)) in uses.iter().enumerate() {
            let coedge = CoedgeId(base + index as u32);
            let next = CoedgeId(base + (index as u32 + 1) % count);
            let prev = CoedgeId(base + (index as u32 + count - 1) % count);
            self.brep.coedges.push(Coedge {
                edge,
                next,
                prev,
                partner: None,
                sense,
                pcurve: None,
            });
            coedges.push(coedge);
        }
        self.brep.loops.push(Loop { coedges });
        id
    }

    pub fn add_face(
        &mut self,
        surface: SurfaceId,
        same_sense: bool,
        loops: &[LoopId],
        tol: f64,
    ) -> FaceId {
        let id = FaceId(self.brep.faces.len() as u32);
        self.brep.faces.push(Face {
            surface,
            loops: loops.to_vec(),
            same_sense,
            tol,
        });
        id
    }

    pub fn add_shell(&mut self, faces: &[FaceId], orientation: bool) -> ShellId {
        let id = ShellId(self.brep.shells.len() as u32);
        self.brep.shells.push(Shell {
            faces: faces.to_vec(),
            orientation,
        });
        id
    }

    /// Pair the two coedges of every edge and return the finished B-rep.
    ///
    /// # Errors
    ///
    /// Returns [`crate::TopoError::EdgeOverused`] when an edge has more than two
    /// coedges.
    pub fn finish(mut self) -> Result<Brep, crate::TopoError> {
        let mut uses: Vec<Vec<CoedgeId>> = vec![Vec::new(); self.brep.edges.len()];
        for (index, coedge) in self.brep.coedges.iter().enumerate() {
            let slot = coedge.edge.index();
            if let Some(list) = uses.get_mut(slot) {
                list.push(CoedgeId(index as u32));
            }
        }
        for (edge_index, list) in uses.iter().enumerate() {
            if list.len() > 2 {
                return Err(crate::TopoError::EdgeOverused {
                    edge: EdgeId(edge_index as u32),
                    count: list.len(),
                });
            }
            if let [a, b] = list.as_slice() {
                self.brep.coedges[a.index()].partner = Some(*b);
                self.brep.coedges[b.index()].partner = Some(*a);
            }
        }
        Ok(self.brep)
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use plumb_geom::{Line, Plane};
    use plumb_math::TOL_LEN;

    use super::*;
    use crate::geom::{CurveGeom, SurfaceGeom};

    #[test]
    fn default_builder_always_appends() {
        // Model tolerance is 1e-6 here; the gap below is 5e-6. Without an
        // opt-in merge tolerance the builder keeps both vertices.
        let tol = TOL_LEN;
        let mut builder = BrepBuilder::new();
        let first = builder.add_vertex(Vec3::ZERO, tol);
        // numeric-const: split point offset beyond the 1e-6 model tolerance
        let second = builder.add_vertex(Vec3::new(5e-6, 0.0, 0.0), tol);
        assert_ne!(first, second);
        assert_eq!(builder.brep().vertices.len(), 2);
        assert_eq!(builder.brep().vertices[first.index()].point, Vec3::ZERO);

        // An explicit zero merge tolerance is the same opt-out.
        let mut zero = BrepBuilder::new().with_merge_tolerance(0.0);
        let a = zero.add_vertex(Vec3::ZERO, tol);
        // numeric-const: coincident point, still appended without opt-in
        let b = zero.add_vertex(Vec3::new(5e-7, 0.0, 0.0), tol);
        assert_ne!(a, b);
        assert_eq!(zero.brep().vertices.len(), 2);
    }

    #[test]
    fn merge_tolerance_welds_beyond_model_tolerance() {
        let tol = TOL_LEN;
        // numeric-const: merge radius beyond the 1e-6 model tolerance
        let mut builder = BrepBuilder::new().with_merge_tolerance(1e-5);
        let first = builder.add_vertex(Vec3::ZERO, tol);
        // numeric-const: 5e-6 split is beyond model tol but within merge tol
        let split = builder.add_vertex(Vec3::new(5e-6, 0.0, 0.0), tol);
        assert_eq!(split, first);
        assert_eq!(builder.brep().vertices.len(), 1);
        // The first-created vertex wins, unchanged.
        assert_eq!(builder.brep().vertices[first.index()].point, Vec3::ZERO);
        assert_eq!(builder.brep().vertices[first.index()].tol, tol);

        // A point outside the merge radius is still appended.
        let far = builder.add_vertex(Vec3::new(1.0, 0.0, 0.0), tol);
        assert_ne!(far, first);
        assert_eq!(builder.brep().vertices.len(), 2);
    }

    #[test]
    fn merge_tolerance_below_vertex_tol_clamps_to_vertex_tol() {
        let tol = TOL_LEN;
        // numeric-const: merge radius below the per-call model tolerance
        let mut builder = BrepBuilder::new().with_merge_tolerance(5e-7);
        let first = builder.add_vertex(Vec3::ZERO, tol);
        // numeric-const: 8e-7 is beyond merge_tol but within tol, so the
        // clamp to tol still welds it
        let within_tol = builder.add_vertex(Vec3::new(8e-7, 0.0, 0.0), tol);
        assert_eq!(within_tol, first);
        // numeric-const: 5e-6 is beyond both, so it stays a new vertex
        let beyond = builder.add_vertex(Vec3::new(5e-6, 0.0, 0.0), tol);
        assert_ne!(beyond, first);
        assert_eq!(builder.brep().vertices.len(), 2);
    }

    #[test]
    fn merge_is_deterministic_first_created_and_pairwise() {
        let tol = TOL_LEN;
        // numeric-const: merge radius covering the pairwise offsets below
        let mut builder = BrepBuilder::new().with_merge_tolerance(1e-5);
        let first = builder.add_vertex(Vec3::ZERO, tol);
        // numeric-const: three points pairwise within the merge radius
        let p1 = Vec3::new(5e-6, 0.0, 0.0);
        // numeric-const: pairwise distances are 5e-6, 3e-6 and ~5.83e-6
        let p2 = Vec3::new(0.0, 3e-6, 0.0);
        assert_eq!(builder.add_vertex(p1, tol), first);
        assert_eq!(builder.add_vertex(p2, tol), first);
        assert_eq!(builder.brep().vertices.len(), 1);
        assert_eq!(builder.brep().vertices[first.index()].point, Vec3::ZERO);
    }

    #[test]
    fn merge_prefers_nearest_then_lowest_vertex_id_on_ties() {
        // Unit-scale geometry (merge 3, vertex tol 1) keeps every distance
        // exactly representable, so the tie below is exact.
        let mut builder = BrepBuilder::new().with_merge_tolerance(3.0);
        let a = builder.add_vertex(Vec3::ZERO, 1.0);
        // 4.0 apart: outside the merge radius, so this is a second vertex.
        let b = builder.add_vertex(Vec3::new(4.0, 0.0, 0.0), 1.0);
        assert_ne!(a, b);
        // Distance 3 to `a` (inclusive boundary) but 1 to `b`: nearest wins.
        assert_eq!(builder.add_vertex(Vec3::new(3.0, 0.0, 0.0), 1.0), b);
        // Distance 2 to both: the lowest VertexId wins the tie.
        assert_eq!(builder.add_vertex(Vec3::new(2.0, 0.0, 0.0), 1.0), a);
        assert_eq!(builder.brep().vertices.len(), 2);
    }

    #[test]
    fn split_corner_box_collapses_references_and_validates() {
        let tol = TOL_LEN;
        let half = 1.0;
        let corner = |index: u32| {
            Vec3::new(
                if index & 1 == 1 { half } else { -half },
                if index & 2 == 2 { half } else { -half },
                if index & 4 == 4 { half } else { -half },
            )
        };

        // numeric-const: merge radius for the deliberately split corners
        let mut builder = BrepBuilder::new().with_merge_tolerance(1e-5);
        let vertices: Vec<VertexId> = (0..8)
            .map(|index| builder.add_vertex(corner(index), tol))
            .collect();
        // Re-adding every corner from a split point (magnitude 5e-6, beyond
        // the model tolerance) must collapse onto the first-created vertex.
        // numeric-const: split-corner offset components, magnitude 5e-6
        let split_offset = Vec3::new(4e-6, 3e-6, 0.0);
        let split_ids: Vec<VertexId> = (0..8)
            .map(|index| builder.add_vertex(corner(index) + split_offset, tol))
            .collect();
        assert_eq!(split_ids, vertices);
        assert_eq!(builder.brep().vertices.len(), 8);

        // Edges alternate between the canonical and collapsed split ids;
        // curves run through the kept (canonical) corner points.
        let mut edges: BTreeMap<(u32, u32), EdgeId> = BTreeMap::new();
        for a in 0..8_u32 {
            for bit in [1, 2, 4] {
                let b = a ^ bit;
                if a >= b {
                    continue;
                }
                let (p0, p1) = (corner(a), corner(b));
                let line = Line::new(p0, p1 - p0).expect("box edge line");
                let curve = builder.add_curve(CurveGeom::Line(line));
                let v0 = if a % 2 == 0 {
                    split_ids[a as usize]
                } else {
                    vertices[a as usize]
                };
                let v1 = if b % 2 == 0 {
                    split_ids[b as usize]
                } else {
                    vertices[b as usize]
                };
                let edge = builder.add_edge(curve, v0, v1, 0.0, p0.distance(p1), tol);
                edges.insert((a, b), edge);
            }
        }

        let faces: [(Vec3, [u32; 4]); 6] = [
            (Vec3::X, [1, 3, 7, 5]),
            (-Vec3::X, [0, 4, 6, 2]),
            (Vec3::Y, [2, 6, 7, 3]),
            (-Vec3::Y, [0, 1, 5, 4]),
            (Vec3::Z, [4, 5, 7, 6]),
            (-Vec3::Z, [0, 2, 3, 1]),
        ];
        let mut face_ids: Vec<FaceId> = Vec::with_capacity(6);
        for (normal, cycle) in faces {
            let center = Vec3::new(normal.x * half, normal.y * half, normal.z * half);
            let plane = Plane::from_normal(center, normal).expect("box face plane");
            let surface = builder.add_surface(SurfaceGeom::Plane(plane));
            let mut uses = Vec::with_capacity(4);
            for k in 0..4_usize {
                let a = cycle[k];
                let b = cycle[(k + 1) % 4];
                let key = if a < b { (a, b) } else { (b, a) };
                let edge = *edges.get(&key).expect("box edge");
                uses.push((edge, a < b));
            }
            let loop_ = builder.add_loop(&uses);
            face_ids.push(builder.add_face(surface, true, &[loop_], tol));
        }
        builder.add_shell(&face_ids, true);

        let brep = builder.finish().expect("box finish");
        assert_eq!(brep.vertices.len(), 8);
        assert_eq!(brep.edges.len(), 12);
        assert_eq!(brep.faces.len(), 6);
        let referenced: std::collections::BTreeSet<VertexId> = brep
            .edges
            .iter()
            .flat_map(|edge| [edge.v0, edge.v1])
            .collect();
        assert_eq!(referenced.len(), 8);

        let validation = crate::validate::validate(&brep).expect("split-corner box validates");
        // Side length 2, hence volume 8.
        assert!(
            // numeric-const: volume assertion tolerance for the unit box
            (validation.mass.volume - 8.0).abs() < 1e-9,
            "volume {}",
            validation.mass.volume
        );
    }
}
