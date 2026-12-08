//! The B-rep validator (ADR-0007).
//!
//! Checks, in order:
//!
//! 1. every reference is in range,
//! 2. coedge `next`/`prev` links are mutually consistent,
//! 3. every loop is a closed cycle of exactly its coedges,
//! 4. every edge is used by exactly two coedges, which are partners with
//!    opposite senses,
//! 5. edge endpoints coincide with their vertices within tolerance,
//! 6. entity tolerances are positive and capped at [`plumb_math::TOL_LEN_MAX`],
//! 7. each shell satisfies the generalised Euler–Poincaré formula with a
//!    non-negative genus,
//! 8. the solid has positive volume.
//!
//! Open shells are not supported yet: an edge must have two uses.

use std::collections::BTreeSet;
use std::fmt;

use plumb_geom::Curve;
use plumb_math::TOL_LEN_MAX;

use crate::brep::{Brep, CoedgeId, CurveId, EdgeId, FaceId, LoopId, ShellId, SurfaceId, VertexId};
use crate::mass::{MassError, MassProperties, mass_properties};

/// A structural or geometric problem found by [`validate`].
#[derive(Clone, Debug, PartialEq)]
pub enum ValidateError {
    DanglingEdgeCurve {
        edge: EdgeId,
        curve: CurveId,
    },
    DanglingEdgeVertex {
        edge: EdgeId,
        vertex: VertexId,
    },
    DanglingCoedgeEdge {
        coedge: CoedgeId,
        edge: EdgeId,
    },
    DanglingCoedgeLink {
        coedge: CoedgeId,
    },
    DanglingCoedgePartner {
        coedge: CoedgeId,
        partner: CoedgeId,
    },
    DanglingLoopCoedge {
        loop_: LoopId,
        coedge: CoedgeId,
    },
    DanglingFaceSurface {
        face: FaceId,
        surface: SurfaceId,
    },
    DanglingFaceLoop {
        face: FaceId,
        loop_: LoopId,
    },
    DanglingShellFace {
        shell: ShellId,
        face: FaceId,
    },
    BrokenCoedgeLink {
        coedge: CoedgeId,
    },
    LoopNotClosed {
        loop_: LoopId,
    },
    EdgeIncidence {
        edge: EdgeId,
        coedges: usize,
    },
    MissingPartner {
        edge: EdgeId,
    },
    OrientationClash {
        edge: EdgeId,
    },
    VertexGap {
        edge: EdgeId,
        at_start: bool,
        gap: f64,
    },
    ToleranceOutOfRange {
        entity: &'static str,
        index: usize,
        tol: f64,
    },
    EmptyShell {
        shell: ShellId,
    },
    EulerCharacteristic {
        shell: ShellId,
        characteristic: i64,
    },
    NegativeVolume {
        volume: f64,
    },
    MassFailure(MassError),
}

impl fmt::Display for ValidateError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DanglingEdgeCurve { edge, curve } => {
                write!(f, "edge {} references missing curve {}", edge.0, curve.0)
            }
            Self::DanglingEdgeVertex { edge, vertex } => {
                write!(f, "edge {} references missing vertex {}", edge.0, vertex.0)
            }
            Self::DanglingCoedgeEdge { coedge, edge } => {
                write!(f, "coedge {} references missing edge {}", coedge.0, edge.0)
            }
            Self::DanglingCoedgeLink { coedge } => {
                write!(f, "coedge {} has a missing next/prev link", coedge.0)
            }
            Self::DanglingCoedgePartner { coedge, partner } => write!(
                f,
                "coedge {} references missing partner {}",
                coedge.0, partner.0
            ),
            Self::DanglingLoopCoedge { loop_, coedge } => {
                write!(f, "loop {} references missing coedge {}", loop_.0, coedge.0)
            }
            Self::DanglingFaceSurface { face, surface } => {
                write!(
                    f,
                    "face {} references missing surface {}",
                    face.0, surface.0
                )
            }
            Self::DanglingFaceLoop { face, loop_ } => {
                write!(f, "face {} references missing loop {}", face.0, loop_.0)
            }
            Self::DanglingShellFace { shell, face } => {
                write!(f, "shell {} references missing face {}", shell.0, face.0)
            }
            Self::BrokenCoedgeLink { coedge } => {
                write!(f, "coedge {} has inconsistent next/prev links", coedge.0)
            }
            Self::LoopNotClosed { loop_ } => write!(f, "loop {} is not a closed cycle", loop_.0),
            Self::EdgeIncidence { edge, coedges } => write!(
                f,
                "edge {} is used by {coedges} coedge(s), expected exactly 2",
                edge.0
            ),
            Self::MissingPartner { edge } => {
                write!(f, "the two coedges of edge {} are not partners", edge.0)
            }
            Self::OrientationClash { edge } => {
                write!(f, "the two coedges of edge {} have the same sense", edge.0)
            }
            Self::VertexGap {
                edge,
                at_start,
                gap,
            } => write!(
                f,
                "edge {} endpoint {} is {gap:e} from its vertex",
                edge.0,
                if *at_start { "start" } else { "end" }
            ),
            Self::ToleranceOutOfRange { entity, index, tol } => write!(
                f,
                "{entity} {index} has tolerance {tol:e} outside (0, {TOL_LEN_MAX:e}]"
            ),
            Self::EmptyShell { shell } => write!(f, "shell {} has no faces", shell.0),
            Self::EulerCharacteristic {
                shell,
                characteristic,
            } => write!(
                f,
                "shell {} has Euler characteristic {characteristic}, impossible for a closed shell",
                shell.0
            ),
            Self::NegativeVolume { volume } => {
                write!(f, "solid volume is not positive: {volume:e}")
            }
            Self::MassFailure(error) => write!(f, "mass properties failed: {error}"),
        }
    }
}

impl std::error::Error for ValidateError {}

/// Per-shell counts from the Euler–Poincaré check.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ShellStats {
    pub shell: ShellId,
    pub vertices: usize,
    pub edges: usize,
    pub faces: usize,
    pub loops: usize,
    pub holes: usize,
    /// Connected components of the face graph.
    pub components: usize,
    /// `V − E + F − H`.
    pub characteristic: i64,
    /// `(2 · components − characteristic) / 2`.
    pub genus: i64,
}

/// What a successful validation measured.
#[derive(Clone, Debug, PartialEq)]
pub struct Validation {
    pub shells: Vec<ShellStats>,
    pub mass: MassProperties,
}

/// Validate a B-rep.
///
/// # Errors
///
/// Returns every [`ValidateError`] found.
pub fn validate(brep: &Brep) -> Result<Validation, Vec<ValidateError>> {
    let mut errors = Vec::new();
    check_references(brep, &mut errors);
    if !errors.is_empty() {
        return Err(errors);
    }
    check_links(brep, &mut errors);
    check_edges(brep, &mut errors);
    check_tolerances(brep, &mut errors);
    let shells = check_shells(brep, &mut errors);
    let mass = match mass_properties(brep) {
        Ok(mass) => {
            if mass.volume <= 0.0 {
                errors.push(ValidateError::NegativeVolume {
                    volume: mass.volume,
                });
            }
            Some(mass)
        }
        Err(error) => {
            errors.push(ValidateError::MassFailure(error));
            None
        }
    };
    match mass {
        Some(mass) if errors.is_empty() => Ok(Validation { shells, mass }),
        _ => Err(errors),
    }
}

fn check_references(brep: &Brep, errors: &mut Vec<ValidateError>) {
    for index in 0..brep.edges.len() {
        let edge = &brep.edges[index];
        let id = EdgeId(index as u32);
        if edge.curve.index() >= brep.curves.len() {
            errors.push(ValidateError::DanglingEdgeCurve {
                edge: id,
                curve: edge.curve,
            });
        }
        for vertex in [edge.v0, edge.v1] {
            if vertex.index() >= brep.vertices.len() {
                errors.push(ValidateError::DanglingEdgeVertex { edge: id, vertex });
            }
        }
    }
    for index in 0..brep.coedges.len() {
        let coedge = &brep.coedges[index];
        let id = CoedgeId(index as u32);
        if coedge.edge.index() >= brep.edges.len() {
            errors.push(ValidateError::DanglingCoedgeEdge {
                coedge: id,
                edge: coedge.edge,
            });
        }
        for link in [coedge.next, coedge.prev] {
            if link.index() >= brep.coedges.len() {
                errors.push(ValidateError::DanglingCoedgeLink { coedge: id });
            }
        }
        if let Some(partner) = coedge.partner
            && partner.index() >= brep.coedges.len()
        {
            errors.push(ValidateError::DanglingCoedgePartner {
                coedge: id,
                partner,
            });
        }
    }
    for index in 0..brep.loops.len() {
        for &coedge in &brep.loops[index].coedges {
            if coedge.index() >= brep.coedges.len() {
                errors.push(ValidateError::DanglingLoopCoedge {
                    loop_: LoopId(index as u32),
                    coedge,
                });
            }
        }
    }
    for index in 0..brep.faces.len() {
        let face = &brep.faces[index];
        let id = FaceId(index as u32);
        if face.surface.index() >= brep.surfaces.len() {
            errors.push(ValidateError::DanglingFaceSurface {
                face: id,
                surface: face.surface,
            });
        }
        for &loop_ in &face.loops {
            if loop_.index() >= brep.loops.len() {
                errors.push(ValidateError::DanglingFaceLoop { face: id, loop_ });
            }
        }
    }
    for index in 0..brep.shells.len() {
        for &face in &brep.shells[index].faces {
            if face.index() >= brep.faces.len() {
                errors.push(ValidateError::DanglingShellFace {
                    shell: ShellId(index as u32),
                    face,
                });
            }
        }
    }
}

fn check_links(brep: &Brep, errors: &mut Vec<ValidateError>) {
    for index in 0..brep.coedges.len() {
        let coedge = &brep.coedges[index];
        let next = &brep.coedges[coedge.next.index()];
        let prev = &brep.coedges[coedge.prev.index()];
        if next.prev != CoedgeId(index as u32) || prev.next != CoedgeId(index as u32) {
            errors.push(ValidateError::BrokenCoedgeLink {
                coedge: CoedgeId(index as u32),
            });
        }
    }
    for index in 0..brep.loops.len() {
        let loop_ = &brep.loops[index];
        let Some(&start) = loop_.coedges.first() else {
            errors.push(ValidateError::LoopNotClosed {
                loop_: LoopId(index as u32),
            });
            continue;
        };
        let mut current = start;
        let mut visited = 0;
        loop {
            visited += 1;
            if visited > loop_.coedges.len() {
                errors.push(ValidateError::LoopNotClosed {
                    loop_: LoopId(index as u32),
                });
                break;
            }
            current = brep.coedges[current.index()].next;
            if current == start {
                break;
            }
        }
        if visited != loop_.coedges.len() {
            errors.push(ValidateError::LoopNotClosed {
                loop_: LoopId(index as u32),
            });
        }
    }
}

fn check_edges(brep: &Brep, errors: &mut Vec<ValidateError>) {
    let mut uses: Vec<Vec<CoedgeId>> = vec![Vec::new(); brep.edges.len()];
    for (index, coedge) in brep.coedges.iter().enumerate() {
        if let Some(list) = uses.get_mut(coedge.edge.index()) {
            list.push(CoedgeId(index as u32));
        }
    }
    for (index, list) in uses.iter().enumerate() {
        let edge_id = EdgeId(index as u32);
        if list.len() != 2 {
            errors.push(ValidateError::EdgeIncidence {
                edge: edge_id,
                coedges: list.len(),
            });
            continue;
        }
        let (a, b) = (
            &brep.coedges[list[0].index()],
            &brep.coedges[list[1].index()],
        );
        if a.partner != Some(list[1]) || b.partner != Some(list[0]) {
            errors.push(ValidateError::MissingPartner { edge: edge_id });
        }
        if a.sense == b.sense {
            errors.push(ValidateError::OrientationClash { edge: edge_id });
        }
    }
    for index in 0..brep.edges.len() {
        let edge = &brep.edges[index];
        let curve = &brep.curves[edge.curve.index()];
        for (at_start, vertex, t) in [(true, edge.v0, edge.t0), (false, edge.v1, edge.t1)] {
            let point = &brep.vertices[vertex.index()];
            let gap = curve.eval(t).distance(point.point);
            if gap > edge.tol + point.tol {
                errors.push(ValidateError::VertexGap {
                    edge: EdgeId(index as u32),
                    at_start,
                    gap,
                });
            }
        }
    }
}

fn check_tolerances(brep: &Brep, errors: &mut Vec<ValidateError>) {
    let valid = |tol: f64| tol.is_finite() && tol > 0.0 && tol <= TOL_LEN_MAX;
    for (index, vertex) in brep.vertices.iter().enumerate() {
        if !valid(vertex.tol) {
            errors.push(ValidateError::ToleranceOutOfRange {
                entity: "vertex",
                index,
                tol: vertex.tol,
            });
        }
    }
    for (index, edge) in brep.edges.iter().enumerate() {
        if !valid(edge.tol) {
            errors.push(ValidateError::ToleranceOutOfRange {
                entity: "edge",
                index,
                tol: edge.tol,
            });
        }
    }
    for (index, face) in brep.faces.iter().enumerate() {
        if !valid(face.tol) {
            errors.push(ValidateError::ToleranceOutOfRange {
                entity: "face",
                index,
                tol: face.tol,
            });
        }
    }
}

fn check_shells(brep: &Brep, errors: &mut Vec<ValidateError>) -> Vec<ShellStats> {
    let mut stats = Vec::new();
    for (index, shell) in brep.shells.iter().enumerate() {
        let shell_id = ShellId(index as u32);
        if shell.faces.is_empty() {
            errors.push(ValidateError::EmptyShell { shell: shell_id });
            continue;
        }
        let mut faces = BTreeSet::new();
        let mut loops = BTreeSet::new();
        let mut edges = BTreeSet::new();
        let mut vertices = BTreeSet::new();
        // Face adjacency through shared edges, for the component count.
        let mut edge_faces: std::collections::BTreeMap<EdgeId, Vec<usize>> =
            std::collections::BTreeMap::new();
        let mut face_slots: std::collections::BTreeMap<FaceId, usize> =
            std::collections::BTreeMap::new();
        for &face_id in &shell.faces {
            faces.insert(face_id);
            let next_slot = face_slots.len();
            let slot = *face_slots.entry(face_id).or_insert(next_slot);
            let face = &brep.faces[face_id.index()];
            for &loop_id in &face.loops {
                loops.insert(loop_id);
                for &coedge_id in &brep.loops[loop_id.index()].coedges {
                    let coedge = &brep.coedges[coedge_id.index()];
                    edges.insert(coedge.edge);
                    edge_faces.entry(coedge.edge).or_default().push(slot);
                    let edge = &brep.edges[coedge.edge.index()];
                    vertices.insert(edge.v0);
                    vertices.insert(edge.v1);
                }
            }
        }
        let (v, e, f, l) = (vertices.len(), edges.len(), faces.len(), loops.len());
        let holes = l.saturating_sub(f);
        let characteristic = v as i64 - e as i64 + f as i64 - holes as i64;
        let mut parent: Vec<usize> = (0..f).collect();
        fn find(parent: &mut [usize], mut index: usize) -> usize {
            while parent[index] != index {
                parent[index] = parent[parent[index]];
                index = parent[index];
            }
            index
        }
        for slots in edge_faces.values() {
            for pair in slots.windows(2) {
                let (a, b) = (find(&mut parent, pair[0]), find(&mut parent, pair[1]));
                if a != b {
                    parent[a] = b;
                }
            }
        }
        let components = (0..f)
            .filter(|&index| find(&mut parent, index) == index)
            .count()
            .max(1);
        let expected = 2 * components as i64;
        if characteristic > expected || (expected - characteristic).rem_euclid(2) != 0 {
            errors.push(ValidateError::EulerCharacteristic {
                shell: shell_id,
                characteristic,
            });
            continue;
        }
        stats.push(ShellStats {
            shell: shell_id,
            vertices: v,
            edges: e,
            faces: f,
            loops: l,
            holes,
            components,
            characteristic,
            genus: (expected - characteristic) / 2,
        });
    }
    stats
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitives::box_brep;
    use plumb_math::Vec3;

    fn boxed() -> Brep {
        box_brep(Vec3::new(2.0, 3.0, 4.0)).expect("valid box")
    }

    #[test]
    fn valid_box_passes() {
        let validation = validate(&boxed()).expect("valid");
        assert_eq!(validation.shells[0].genus, 0);
        assert!(validation.mass.volume > 0.0);
    }

    #[test]
    fn flipped_coedge_senses_are_rejected() {
        let mut brep = boxed();
        for &coedge_id in &brep.loops[0].coedges {
            brep.coedges[coedge_id.index()].sense = !brep.coedges[coedge_id.index()].sense;
        }
        let errors = validate(&brep).expect_err("orientation clash");
        assert!(
            errors
                .iter()
                .any(|error| matches!(error, ValidateError::OrientationClash { .. })),
            "{errors:?}"
        );
    }

    #[test]
    fn moved_vertex_is_rejected() {
        let mut brep = boxed();
        brep.vertices[0].point += Vec3::new(1.0, 0.0, 0.0);
        let errors = validate(&brep).expect_err("vertex gap");
        assert!(
            errors
                .iter()
                .any(|error| matches!(error, ValidateError::VertexGap { .. })),
            "{errors:?}"
        );
    }

    #[test]
    fn face_missing_from_the_shell_is_rejected() {
        let mut brep = boxed();
        brep.shells[0].faces.pop();
        let errors = validate(&brep).expect_err("Euler mismatch");
        assert!(
            errors
                .iter()
                .any(|error| matches!(error, ValidateError::EulerCharacteristic { .. })),
            "{errors:?}"
        );
    }

    #[test]
    fn oversized_tolerance_is_rejected() {
        let mut brep = boxed();
        brep.vertices[0].tol = TOL_LEN_MAX * 10.0;
        let errors = validate(&brep).expect_err("tolerance cap");
        assert!(
            errors
                .iter()
                .any(|error| matches!(error, ValidateError::ToleranceOutOfRange { .. })),
            "{errors:?}"
        );
    }
}
