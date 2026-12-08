//! Wavefront OBJ export.

use plumb_geom::Mesh;

/// Write a mesh as Wavefront OBJ text.
///
/// Positions are always written; vertex normals are written when the mesh has
/// them, and faces reference them. Deterministic: same mesh, same text.
#[must_use]
pub fn write_obj(mesh: &Mesh) -> String {
    let mut out = String::with_capacity(mesh.positions.len() * 32 + mesh.indices.len() * 24);
    out.push_str("# Plumb OBJ export\n");
    out.push_str("o plumb\n");
    for p in &mesh.positions {
        out.push_str(&format!("v {} {} {}\n", p.x, p.y, p.z));
    }
    for n in &mesh.normals {
        out.push_str(&format!("vn {} {} {}\n", n.x, n.y, n.z));
    }
    for tri in &mesh.indices {
        let [a, b, c] = tri.map(|index| index + 1);
        if mesh.normals.is_empty() {
            out.push_str(&format!("f {a} {b} {c}\n"));
        } else {
            out.push_str(&format!("f {a}//{a} {b}//{b} {c}//{c}\n"));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Vec3;

    fn triangle() -> Mesh {
        Mesh::new(vec![Vec3::ZERO, Vec3::X, Vec3::Y], vec![[0, 1, 2]])
    }

    #[test]
    fn writes_positions_and_faces_one_based() {
        let text = write_obj(&triangle());
        assert_eq!(text.matches("\nv ").count(), 3);
        assert!(text.contains("f 1 2 3\n"));
    }

    #[test]
    fn normals_are_referenced_when_present() {
        let mesh = Mesh::with_normals(
            vec![Vec3::ZERO, Vec3::X, Vec3::Y],
            vec![Vec3::Z; 3],
            vec![[0, 1, 2]],
        );
        let text = write_obj(&mesh);
        assert_eq!(text.matches("\nvn ").count(), 3);
        assert!(text.contains("f 1//1 2//2 3//3\n"));
    }
}
