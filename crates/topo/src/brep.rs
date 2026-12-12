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
#[derive(Clone, Debug, Default)]
pub struct BrepBuilder {
    brep: Brep,
}

impl BrepBuilder {
    #[must_use]
    pub fn new() -> Self {
        Self::default()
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

    pub fn add_vertex(&mut self, point: Vec3, tol: f64) -> VertexId {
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
