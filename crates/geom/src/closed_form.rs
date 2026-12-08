//! Closed-form intersections for lines and planes against the analytic
//! surfaces. The marching intersector in [`crate::intersect`] is the permanent
//! fallback and the reference these are validated against (ADR-0011).
//!
//! Degenerate cases are classified by exact arithmetic on the unit frames:
//! a zero denominator means parallel, a zero residual means coincident. A
//! caller that cares about near-degeneracy classifies the result with the
//! tolerance policy, never these routines.

use plumb_math::Vec3;

use crate::circle::Circle;
use crate::cone::Cone;
use crate::curve::Curve;
use crate::cylinder::Cylinder;
use crate::ellipse::Ellipse;
use crate::line::Line;
use crate::plane::Plane;
use crate::sphere::Sphere;

/// The result of an analytic intersection.
#[derive(Clone, Debug, PartialEq)]
pub enum IntersectionSet {
    /// No intersection.
    Empty,
    /// The two entities are the same set (or one contains the other).
    Coincident,
    /// A single point (tangency or a transversal crossing of one).
    Point(Vec3),
    /// Finitely many points, sorted along the first entity.
    Points(Vec<Vec3>),
    /// One line (plane–plane, or a plane parallel to a cylinder's axis).
    Line(Line),
    /// Two parallel lines.
    Lines(Vec<Line>),
    /// A circle.
    Circle(Circle),
    /// An ellipse.
    Ellipse(Ellipse),
}

fn line_points(line: &Line, mut ts: Vec<f64>) -> IntersectionSet {
    ts.sort_by(f64::total_cmp);
    ts.dedup_by(|a, b| (*a - *b).abs() <= f64::EPSILON * (1.0 + b.abs())); // numeric-const: identical roots
    let points: Vec<Vec3> = ts.into_iter().map(|t| line.eval(t)).collect();
    match points.len() {
        0 => IntersectionSet::Empty,
        1 => IntersectionSet::Point(points[0]),
        _ => IntersectionSet::Points(points),
    }
}

/// Real roots of `a t² + b t + c`, if any.
fn quadratic(a: f64, b: f64, c: f64) -> Option<(f64, f64)> {
    if a == 0.0 {
        if b == 0.0 {
            return None;
        }
        let root = -c / b;
        return Some((root, root));
    }
    let disc = b.mul_add(b, -4.0 * a * c);
    if disc < 0.0 {
        return None;
    }
    let root = disc.sqrt();
    let q = -0.5 * (b + if b >= 0.0 { root } else { -root });
    if q == 0.0 {
        return Some((0.0, 0.0));
    }
    let t1 = q / a;
    let t2 = c / q;
    Some((t1.min(t2), t1.max(t2)))
}

/// Line ∩ plane.
#[must_use]
pub fn line_plane(line: &Line, plane: &Plane) -> IntersectionSet {
    let normal = plane.normal();
    let denominator = line.direction.dot(normal);
    let offset = (plane.origin - line.origin).dot(normal);
    if denominator == 0.0 {
        return if offset == 0.0 {
            IntersectionSet::Coincident
        } else {
            IntersectionSet::Empty
        };
    }
    IntersectionSet::Point(line.eval(offset / denominator))
}

/// Line ∩ sphere.
#[must_use]
pub fn line_sphere(line: &Line, sphere: &Sphere) -> IntersectionSet {
    let rel = line.origin - sphere.center;
    let b = 2.0 * rel.dot(line.direction);
    let c = rel.length_squared() - sphere.radius * sphere.radius;
    match quadratic(1.0, b, c) {
        Some((t0, t1)) => line_points(line, vec![t0, t1]),
        None => IntersectionSet::Empty,
    }
}

/// Line ∩ infinite cylinder.
#[must_use]
pub fn line_cylinder(line: &Line, cylinder: &Cylinder) -> IntersectionSet {
    let rel = line.origin - cylinder.origin;
    let height = rel.dot(cylinder.axis);
    let radial = rel - cylinder.axis * height;
    let direction = line.direction - cylinder.axis * line.direction.dot(cylinder.axis);
    let a = direction.length_squared();
    let b = 2.0 * radial.dot(direction);
    let c = radial.length_squared() - cylinder.radius * cylinder.radius;
    if a == 0.0 {
        return if b == 0.0 {
            if c == 0.0 {
                IntersectionSet::Coincident
            } else {
                IntersectionSet::Empty
            }
        } else {
            // Parallel to the axis: either the line is on the surface or off it.
            if c == 0.0 {
                IntersectionSet::Coincident
            } else {
                IntersectionSet::Empty
            }
        };
    }
    match quadratic(a, b, c) {
        Some((t0, t1)) => line_points(line, vec![t0, t1]),
        None => IntersectionSet::Empty,
    }
}

/// Line ∩ cone (one nappe, `v ≥ 0`).
#[must_use]
pub fn line_cone(line: &Line, cone: &Cone) -> IntersectionSet {
    let (sin_h, cos_h) = cone.half_angle.sin_cos();
    let q = line.origin - cone.apex;
    let d = line.direction;
    let qa = q.dot(cone.axis);
    let da = d.dot(cone.axis);
    let a = cos_h * cos_h * d.length_squared() - da * da;
    let b = 2.0 * (cos_h * cos_h * q.dot(d) - qa * da);
    let c = cos_h * cos_h * q.length_squared() - qa * qa;
    if a == 0.0 {
        if b == 0.0 {
            return if c == 0.0 {
                IntersectionSet::Coincident
            } else {
                IntersectionSet::Empty
            };
        }
        let t = -c / b;
        return keep_nappe(line, vec![t], cone, sin_h);
    }
    match quadratic(a, b, c) {
        Some((t0, t1)) => keep_nappe(line, vec![t0, t1], cone, sin_h),
        None => IntersectionSet::Empty,
    }
}

fn keep_nappe(line: &Line, ts: Vec<f64>, cone: &Cone, sin_h: f64) -> IntersectionSet {
    let ts: Vec<f64> = ts
        .into_iter()
        .filter(|&t| (line.eval(t) - cone.apex).dot(cone.axis) / sin_h >= 0.0)
        .collect();
    line_points(line, ts)
}

/// Plane ∩ plane.
#[must_use]
pub fn plane_plane(a: &Plane, b: &Plane) -> IntersectionSet {
    let cross = a.normal().cross(b.normal());
    let length_squared = cross.length_squared();
    if length_squared == 0.0 {
        return if b.signed_distance(a.origin) == 0.0 {
            IntersectionSet::Coincident
        } else {
            IntersectionSet::Empty
        };
    }
    let d1 = a.normal().dot(a.origin);
    let d2 = b.normal().dot(b.origin);
    let point = (b.normal() * d1).cross(cross) + cross.cross(a.normal()) * d2;
    let point = point / length_squared;
    match Line::new(point, cross) {
        Some(line) => IntersectionSet::Line(line),
        None => IntersectionSet::Empty,
    }
}

/// Plane ∩ sphere.
#[must_use]
pub fn plane_sphere(plane: &Plane, sphere: &Sphere) -> IntersectionSet {
    let normal = plane.normal();
    let distance = plane.signed_distance(sphere.center);
    let center = sphere.center - normal * distance;
    if distance.abs() > sphere.radius {
        IntersectionSet::Empty
    } else if distance.abs() == sphere.radius {
        IntersectionSet::Point(center)
    } else {
        let chord = (sphere.radius * sphere.radius - distance * distance).sqrt();
        match Circle::new(center, normal, chord) {
            Some(circle) => IntersectionSet::Circle(circle),
            None => IntersectionSet::Empty,
        }
    }
}

/// Plane ∩ infinite cylinder.
#[must_use]
pub fn plane_cylinder(plane: &Plane, cylinder: &Cylinder) -> IntersectionSet {
    let normal = plane.normal();
    let offset = normal.dot(plane.origin);
    let along = normal.dot(cylinder.axis);

    if along.abs() == 1.0 {
        // Perpendicular to the axis: a circle centred on the axis.
        let center =
            cylinder.origin + cylinder.axis * ((offset - normal.dot(cylinder.origin)) / along);
        return match Circle::new(center, normal, cylinder.radius) {
            Some(circle) => IntersectionSet::Circle(circle),
            None => IntersectionSet::Empty,
        };
    }

    if along == 0.0 {
        // Parallel to the axis: zero, one or two lines.
        let signed = normal.dot(cylinder.origin) - offset;
        let squared = cylinder.radius * cylinder.radius - signed * signed;
        let foot = cylinder.origin - normal * signed;
        if squared < 0.0 {
            return IntersectionSet::Empty;
        }
        if squared == 0.0 {
            return match Line::new(foot, cylinder.axis) {
                Some(line) => IntersectionSet::Line(line),
                None => IntersectionSet::Empty,
            };
        }
        let shift = squared.sqrt();
        return match (
            Line::new(foot + normal * shift, cylinder.axis),
            Line::new(foot - normal * shift, cylinder.axis),
        ) {
            (Some(one), Some(two)) => IntersectionSet::Lines(vec![one, two]),
            _ => IntersectionSet::Empty,
        };
    }

    // Oblique: an ellipse. Work in the plane frame [u, v].
    let u_axis = plane.u_axis;
    let v_axis = plane.v_axis;
    let base = normal * offset;
    let q = base - cylinder.origin;
    let qa = q.dot(cylinder.axis);
    let ua = u_axis.dot(cylinder.axis);
    let va = v_axis.dot(cylinder.axis);
    // M = I − aaᵀ restricted to the plane, with a = (ua, va).
    let m00 = 1.0 - ua * ua;
    let m01 = -ua * va;
    let m11 = 1.0 - va * va;
    let linear = [
        2.0 * (q.dot(u_axis) - qa * ua),
        2.0 * (q.dot(v_axis) - qa * va),
    ];
    let constant = q.length_squared() - qa * qa - cylinder.radius * cylinder.radius;
    let determinant = m00 * m11 - m01 * m01;
    if determinant == 0.0 {
        return IntersectionSet::Empty;
    }
    let center = [
        -0.5 * (m11 * linear[0] - m01 * linear[1]) / determinant,
        -0.5 * (m00 * linear[1] - m01 * linear[0]) / determinant,
    ];
    // The conic is (x − c)ᵀ M (x − c) = κ, with κ = −f(c) ≥ 0.
    let f_center = center[0] * (m00 * center[0] + m01 * center[1])
        + center[1] * (m01 * center[0] + m11 * center[1])
        + linear[0] * center[0]
        + linear[1] * center[1]
        + constant;
    let kappa = -f_center;
    let center_3d = base + u_axis * center[0] + v_axis * center[1];
    if kappa < 0.0 {
        return IntersectionSet::Empty;
    }
    if kappa == 0.0 {
        return IntersectionSet::Point(center_3d);
    }
    let trace = m00 + m11;
    let root = ((m00 - m11) * (m00 - m11) + 4.0 * m01 * m01).sqrt();
    let lambda1 = 0.5 * (trace + root);
    let lambda2 = 0.5 * (trace - root);
    if !(lambda1 > 0.0 && lambda2 > 0.0) {
        return IntersectionSet::Empty;
    }
    // (M − λI) x = 0 with the first row gives x ∝ (m01, λ − m00).
    let direction = |lambda: f64| {
        if m01 != 0.0 {
            Vec3::new(m01, lambda - m00, 0.0)
        } else if (m00 - lambda).abs() <= (m11 - lambda).abs() {
            Vec3::X
        } else {
            Vec3::Y
        }
    };
    let axis1 = u_axis * direction(lambda1).x + v_axis * direction(lambda1).y;
    let axis2 = u_axis * direction(lambda2).x + v_axis * direction(lambda2).y;
    match (
        axis1.normalized(),
        axis2.normalized(),
        Ellipse::new(
            center_3d,
            normal,
            (kappa / lambda1).sqrt(),
            (kappa / lambda2).sqrt(),
        ),
    ) {
        (Some(u), Some(v), Some(mut ellipse)) => {
            // Keep the frame right-handed with the plane normal.
            if u.cross(v).dot(normal) < 0.0 {
                std::mem::swap(&mut ellipse.a, &mut ellipse.b);
                ellipse.u_axis = v;
                ellipse.v_axis = u;
            } else {
                ellipse.u_axis = u;
                ellipse.v_axis = v;
            }
            IntersectionSet::Ellipse(ellipse)
        }
        _ => IntersectionSet::Empty,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::intersect::{MarchSettings, intersect_surfaces};
    use crate::surface::Surface;
    use plumb_math::{Tol, Vec2};
    use std::f64::consts::{PI, TAU};

    fn line(origin: Vec3, direction: Vec3) -> Line {
        Line::new(origin, direction).expect("valid line")
    }

    fn assert_point_on_surface(point: Vec3, surface: &dyn Surface, tol: f64) {
        let (_, distance) = surface.closest_point(point);
        assert!(distance <= tol, "{point:?} is {distance} from the surface");
    }

    #[test]
    fn line_plane_cases() {
        let plane = Plane::from_normal(Vec3::ZERO, Vec3::Z).expect("plane");
        let crossing = line(Vec3::new(0.0, 0.0, 1.0), -Vec3::Z);
        assert_eq!(
            line_plane(&crossing, &plane),
            IntersectionSet::Point(Vec3::ZERO)
        );
        let parallel = line(Vec3::new(0.0, 0.0, 1.0), Vec3::X);
        assert_eq!(line_plane(&parallel, &plane), IntersectionSet::Empty);
        let on = line(Vec3::ZERO, Vec3::X);
        assert_eq!(line_plane(&on, &plane), IntersectionSet::Coincident);
    }

    #[test]
    fn line_sphere_cases() {
        let sphere = Sphere::new(Vec3::ZERO, 2.0).expect("sphere");
        let through = line(Vec3::new(-5.0, 0.0, 0.0), Vec3::X);
        match line_sphere(&through, &sphere) {
            IntersectionSet::Points(points) => {
                assert_eq!(points.len(), 2);
                assert!((points[0] - Vec3::new(-2.0, 0.0, 0.0)).length() < 1e-14);
                assert!((points[1] - Vec3::new(2.0, 0.0, 0.0)).length() < 1e-14);
            }
            other => panic!("{other:?}"),
        }
        let tangent = line(Vec3::new(-5.0, 2.0, 0.0), Vec3::X);
        match line_sphere(&tangent, &sphere) {
            IntersectionSet::Point(point) => {
                assert!((point - Vec3::new(0.0, 2.0, 0.0)).length() < 1e-14)
            }
            other => panic!("{other:?}"),
        }
        let miss = line(Vec3::new(-5.0, 3.0, 0.0), Vec3::X);
        assert_eq!(line_sphere(&miss, &sphere), IntersectionSet::Empty);
    }

    #[test]
    fn line_cylinder_cases() {
        let cylinder = Cylinder::new(Vec3::ZERO, Vec3::Z, 1.0).expect("cylinder");
        let crossing = line(Vec3::new(-3.0, 0.0, 0.5), Vec3::X);
        match line_cylinder(&crossing, &cylinder) {
            IntersectionSet::Points(points) => {
                assert_eq!(points.len(), 2);
                for point in points {
                    assert_point_on_surface(point, &cylinder, 1e-14);
                }
            }
            other => panic!("{other:?}"),
        }
        let parallel_off = line(Vec3::new(0.0, 2.0, 0.0), Vec3::Z);
        assert_eq!(
            line_cylinder(&parallel_off, &cylinder),
            IntersectionSet::Empty
        );
        let on_surface = line(Vec3::new(0.0, 1.0, 0.0), Vec3::Z);
        assert_eq!(
            line_cylinder(&on_surface, &cylinder),
            IntersectionSet::Coincident
        );
    }

    #[test]
    fn line_cone_cases() {
        let cone = Cone::new(Vec3::ZERO, Vec3::Z, std::f64::consts::FRAC_PI_4).expect("cone");
        let crossing = line(Vec3::new(-3.0, 0.0, 1.0), Vec3::X);
        match line_cone(&crossing, &cone) {
            IntersectionSet::Points(points) => {
                assert_eq!(points.len(), 2);
                for point in points {
                    assert_point_on_surface(point, &cone, 1e-13);
                    assert!(point.z >= 0.0);
                }
            }
            other => panic!("{other:?}"),
        }
        // Below the apex only the opposite nappe of the implicit cone exists.
        let through_apex = line(Vec3::new(0.0, 0.0, 2.0), -Vec3::Z);
        match line_cone(&through_apex, &cone) {
            IntersectionSet::Point(point) => assert!(point.length() < 1e-14),
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn plane_plane_cases() {
        let xy = Plane::from_normal(Vec3::ZERO, Vec3::Z).expect("plane");
        let yz = Plane::from_normal(Vec3::ZERO, Vec3::X).expect("plane");
        match plane_plane(&xy, &yz) {
            IntersectionSet::Line(line) => {
                assert!(line.origin.x.abs() < 1e-14);
                assert!(line.direction.cross(Vec3::Y).length() < 1e-14);
            }
            other => panic!("{other:?}"),
        }
        let parallel = Plane::from_normal(Vec3::new(0.0, 0.0, 1.0), Vec3::Z).expect("plane");
        assert_eq!(plane_plane(&xy, &parallel), IntersectionSet::Empty);
        assert_eq!(plane_plane(&xy, &xy), IntersectionSet::Coincident);
    }

    #[test]
    fn plane_sphere_cases() {
        let sphere = Sphere::new(Vec3::ZERO, 2.0).expect("sphere");
        let equator = Plane::from_normal(Vec3::ZERO, Vec3::Z).expect("plane");
        match plane_sphere(&equator, &sphere) {
            IntersectionSet::Circle(circle) => {
                assert!((circle.radius - 2.0).abs() < 1e-14);
                assert!(circle.center.length() < 1e-14);
            }
            other => panic!("{other:?}"),
        }
        let offset = Plane::from_normal(Vec3::new(0.0, 0.0, 1.0), Vec3::Z).expect("plane");
        match plane_sphere(&offset, &sphere) {
            IntersectionSet::Circle(circle) => {
                assert!((circle.radius - 3.0_f64.sqrt()).abs() < 1e-14);
                assert!((circle.center - Vec3::new(0.0, 0.0, 1.0)).length() < 1e-14);
            }
            other => panic!("{other:?}"),
        }
        let tangent = Plane::from_normal(Vec3::new(0.0, 0.0, 2.0), Vec3::Z).expect("plane");
        assert_eq!(
            plane_sphere(&tangent, &sphere),
            IntersectionSet::Point(Vec3::new(0.0, 0.0, 2.0))
        );
        let miss = Plane::from_normal(Vec3::new(0.0, 0.0, 3.0), Vec3::Z).expect("plane");
        assert_eq!(plane_sphere(&miss, &sphere), IntersectionSet::Empty);
    }

    #[test]
    fn plane_cylinder_cases() {
        let cylinder = Cylinder::new(Vec3::ZERO, Vec3::Z, 1.0).expect("cylinder");
        // Perpendicular: a circle.
        let horizontal = Plane::from_normal(Vec3::new(0.0, 0.0, 0.5), Vec3::Z).expect("plane");
        match plane_cylinder(&horizontal, &cylinder) {
            IntersectionSet::Circle(circle) => {
                assert!((circle.radius - 1.0).abs() < 1e-14);
                assert!((circle.center - Vec3::new(0.0, 0.0, 0.5)).length() < 1e-14);
            }
            other => panic!("{other:?}"),
        }
        // Parallel to the axis: two lines, one line, or none.
        let parallel = Plane::from_normal(Vec3::ZERO, Vec3::X).expect("plane");
        match plane_cylinder(&parallel, &cylinder) {
            IntersectionSet::Lines(lines) => assert_eq!(lines.len(), 2),
            other => panic!("{other:?}"),
        }
        let tangent = Plane::from_normal(Vec3::new(1.0, 0.0, 0.0), Vec3::X).expect("plane");
        match plane_cylinder(&tangent, &cylinder) {
            IntersectionSet::Line(_) => {}
            other => panic!("{other:?}"),
        }
        let miss = Plane::from_normal(Vec3::new(2.0, 0.0, 0.0), Vec3::X).expect("plane");
        assert_eq!(plane_cylinder(&miss, &cylinder), IntersectionSet::Empty);

        // Oblique: an ellipse whose points lie on both surfaces.
        let oblique = Plane::from_normal(Vec3::ZERO, Vec3::new(0.0, 0.5, 1.0)).expect("plane");
        match plane_cylinder(&oblique, &cylinder) {
            IntersectionSet::Ellipse(ellipse) => {
                for i in 0..32 {
                    let t = TAU * f64::from(i) / 32.0;
                    let point = ellipse.eval(t);
                    assert_point_on_surface(point, &cylinder, 1e-12);
                    assert!(oblique.signed_distance(point).abs() < 1e-12);
                }
            }
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn ellipse_agrees_with_the_marching_intersector() {
        let cylinder = Cylinder::new(Vec3::ZERO, Vec3::Z, 1.0).expect("cylinder");
        let plane = Plane::from_normal(Vec3::ZERO, Vec3::new(0.2, 0.3, 1.0)).expect("plane");
        let IntersectionSet::Ellipse(ellipse) = plane_cylinder(&plane, &cylinder) else {
            panic!("expected an ellipse");
        };
        let marched = intersect_surfaces(
            &plane,
            (Vec2::splat(-10.0), Vec2::splat(10.0)),
            &cylinder,
            (Vec2::new(-PI, -10.0), Vec2::new(PI, 10.0)),
            &MarchSettings::default(),
            Tol::STANDARD,
        );
        assert_eq!(marched.branches.len(), 1);
        let branch = &marched.branches[0];
        assert!(branch.closed);
        let mut worst = 0.0_f64;
        let mut worst_point = Vec3::ZERO;
        for point in &branch.points {
            // The marched point must lie on the analytic ellipse: solve its
            // nearest parameter by dense sampling.
            let nearest = (0..8192)
                .map(|i| ellipse.eval(TAU * f64::from(i) / 8192.0).distance(*point))
                .fold(f64::INFINITY, f64::min);
            if nearest > worst {
                worst = nearest;
                worst_point = *point;
            }
        }
        assert!(
            worst < 1e-3,
            "worst {worst} at {worst_point:?}: plane {} cylinder {}",
            plane.signed_distance(worst_point),
            cylinder.closest_point(worst_point).1
        );
    }
}
