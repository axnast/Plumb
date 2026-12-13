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
use crate::torus::Torus;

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
    /// Two concentric or separated circles (plane–torus sections).
    Circles(Vec<Circle>),
    /// An ellipse.
    Ellipse(Ellipse),
    /// The intersection exists but has no representation here (a hyperbola, a
    /// partial nappe, or a quartic plane–torus section); the caller must fall
    /// back to the marching intersector.
    Unsupported,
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
    // `Cone::half_angle` is measured from the radial plane (radius =
    // `v cos h`, height = `v sin h`), so the cosine of the angle between a
    // generatrix and the axis is `sin h`, not `cos h`. The implicit cone is
    // therefore `sin²h·|q|² − (q·axis)² = 0`.
    let sin_h = cone.half_angle.sin();
    let q = line.origin - cone.apex;
    let d = line.direction;
    let qa = q.dot(cone.axis);
    let da = d.dot(cone.axis);
    let a = sin_h * sin_h * d.length_squared() - da * da;
    let b = 2.0 * (sin_h * sin_h * q.dot(d) - qa * da);
    let c = sin_h * sin_h * q.length_squared() - qa * qa;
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

/// Line ∩ torus.
///
/// The implicit torus equation along the line is a quartic in the line
/// parameter: with `ρ²(t)` the squared radial distance from the torus axis
/// (a quadratic) and `S(t) = |q(t)|² + R² − r²`, the surface is
/// `S(t)² − 4R²ρ²(t) = 0`. Roots are isolated by sampling the quartic over
/// the line's intersection with the torus bounding sphere and refined by
/// bisection; interior local minima are also refined, so a near-tangent
/// root pair narrower than the sample step (a dip below zero with no sign
/// change at the samples) is still found, and a minimum at exactly zero is
/// the tangential (double) root, counted once. Missed root pairs would not
/// change crossing parity in any case; callers that need parity (point
/// classification) try several directions, so a single grazed direction is
/// outvoted rather than silently wrong everywhere.
#[must_use]
pub fn line_torus(line: &Line, torus: &Torus) -> IntersectionSet {
    let q0 = line.origin - torus.center;
    let d = line.direction;
    let axis = torus.axis;
    let s2 = d.length_squared();
    let s1 = 2.0 * q0.dot(d);
    let s0 = q0.length_squared() + torus.major * torus.major - torus.minor * torus.minor;
    // Radial quadratic ρ²(t) = a2 t² + a1 t + a0.
    let da = d.dot(axis);
    let qa = q0.dot(axis);
    let a2 = s2 - da * da;
    let a1 = s1 - 2.0 * qa * da;
    let a0 = q0.length_squared() - qa * qa;
    let four_r2 = 4.0 * torus.major * torus.major;
    let poly = |t: f64| -> f64 {
        let s = (s2 * t + s1) * t + s0;
        let rho2 = (a2 * t + a1) * t + a0;
        s * s - four_r2 * rho2
    };
    // Bounding-sphere interval: |q(t)|² <= (R + r)².
    let bound = torus.major + torus.minor;
    let c0 = q0.length_squared() - bound * bound;
    let Some((t_lo, t_hi)) = quadratic(s2, s1, c0) else {
        return IntersectionSet::Empty;
    };
    if t_hi.partial_cmp(&(t_lo)) != Some(std::cmp::Ordering::Greater) {
        return IntersectionSet::Empty;
    }
    const SAMPLES: usize = 512;
    let bisect = |mut lo: f64, mut hi: f64, mut flo: f64| -> f64 {
        for _ in 0..80 {
            let mid = (lo + hi) * 0.5;
            let fm = poly(mid);
            if flo * fm <= 0.0 {
                hi = mid;
            } else {
                lo = mid;
                flo = fm;
            }
        }
        (lo + hi) * 0.5
    };
    let mut roots: Vec<f64> = Vec::new();
    let mut ts: Vec<f64> = Vec::with_capacity(SAMPLES + 1);
    let mut fs: Vec<f64> = Vec::with_capacity(SAMPLES + 1);
    for step in 0..=SAMPLES {
        let t = t_lo + (t_hi - t_lo) * step as f64 / SAMPLES as f64;
        let f = poly(t);
        if f == 0.0 {
            roots.push(t);
        }
        ts.push(t);
        fs.push(f);
    }
    for pair in 1..fs.len() {
        if fs[pair - 1] * fs[pair] < 0.0 {
            roots.push(bisect(ts[pair - 1], ts[pair], fs[pair - 1]));
        }
    }
    // A near-tangent ray dips below zero between two samples without either
    // endpoint seeing a sign change (a root pair narrower than the sample
    // step). Refine each interior local minimum by ternary search; where
    // the refined minimum is negative the dip is real and IVT gives one
    // root on each side, and where it is exactly zero the touch is a
    // tangential (double) root, counted once.
    for index in 1..fs.len() - 1 {
        let (f_prev, f_mid, f_next) = (fs[index - 1], fs[index], fs[index + 1]);
        if !(f_prev > 0.0 && f_mid > 0.0 && f_next > 0.0 && f_mid < f_prev && f_mid < f_next) {
            continue;
        }
        let (mut lo, mut hi) = (ts[index - 1], ts[index + 1]);
        for _ in 0..80 {
            let m1 = lo + (hi - lo) / 3.0;
            let m2 = hi - (hi - lo) / 3.0;
            if poly(m1) < poly(m2) {
                hi = m2;
            } else {
                lo = m1;
            }
        }
        let t_star = (lo + hi) * 0.5;
        let f_star = poly(t_star);
        if f_star < 0.0 {
            roots.push(bisect(ts[index - 1], t_star, f_prev));
            roots.push(bisect(t_star, ts[index + 1], f_star));
        } else if f_star == 0.0 {
            roots.push(t_star);
        }
    }
    line_points(line, roots)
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

/// Plane ∩ cone (one nappe).
///
/// The section is a conic in the plane frame. Ellipses and the degenerate
/// apex cases (a point, or generatrix lines when the plane passes through the
/// apex) are returned directly; hyperbolas and ellipses only partly inside
/// the nappe are [`IntersectionSet::Unsupported`].
#[must_use]
pub fn plane_cone(plane: &Plane, cone: &Cone) -> IntersectionSet {
    // `Cone::half_angle` is measured from the radial plane, so the cosine of
    // the generatrix-to-axis angle is `sin(half_angle)` (see `line_cone`).
    let cos_h = cone.half_angle.sin();
    let cos2 = cos_h * cos_h;
    let u_axis = plane.u_axis;
    let v_axis = plane.v_axis;
    let q0 = plane.origin - cone.apex;
    let qa0 = q0.dot(cone.axis);
    let ua = u_axis.dot(cone.axis);
    let va = v_axis.dot(cone.axis);

    if plane.signed_distance(cone.apex) == 0.0 {
        // Generatrix lines through the apex in the plane: unit directions
        // d(θ) = cos θ·u + sin θ·v with d·axis = cos h.
        let amp = (ua * ua + va * va).sqrt();
        // Tangent band: `amp == cos_h` in exact arithmetic, but libm
        // last-bit differences across platforms put a tangent plane's
        // beta at ~1e-8 rather than 0. A relative band well above
        // rounding noise (and far below any genuine two-generatrix
        // angle in modelled geometry) classifies it as tangent.
        const TANGENT_REL_TOL: f64 = 1e-12; // numeric-const: relative tangency band for amp vs cos_h
        if amp < cos_h * (1.0 - TANGENT_REL_TOL) {
            return IntersectionSet::Point(cone.apex);
        }
        let alpha = va.atan2(ua);
        let ratio = cos_h / amp;
        let beta = ratio.clamp(-1.0, 1.0).acos();
        let direction = |theta: f64| u_axis * theta.cos() + v_axis * theta.sin();
        let one = direction(alpha + beta);
        if ratio >= 1.0 - TANGENT_REL_TOL {
            return match Line::new(cone.apex, one) {
                Some(line) => IntersectionSet::Line(line),
                None => IntersectionSet::Empty,
            };
        }
        let two = direction(alpha - beta);
        return match (Line::new(cone.apex, one), Line::new(cone.apex, two)) {
            (Some(first), Some(second)) => IntersectionSet::Lines(vec![first, second]),
            _ => IntersectionSet::Empty,
        };
    }

    let uq = u_axis.dot(q0);
    let vq = v_axis.dot(q0);
    // (q·axis)² − cos²h·|q|² = A x² + 2B xy + C y² + D x + E y + F0.
    let a = ua * ua - cos2;
    let b = ua * va;
    let c = va * va - cos2;
    let d = 2.0 * (qa0 * ua - cos2 * uq);
    let e = 2.0 * (qa0 * va - cos2 * vq);
    let f0 = qa0 * qa0 - cos2 * q0.length_squared();
    let det = a * c - b * b;
    if det <= 0.0 {
        // Hyperbola, parabola, or degenerate: not representable here.
        return IntersectionSet::Unsupported;
    }
    // Normalize the quadratic form to positive definite.
    let (a, b, c, d, e, f0) = if a + c < 0.0 {
        (-a, -b, -c, -d, -e, -f0)
    } else {
        (a, b, c, d, e, f0)
    };
    let center = [-0.5 * (c * d - b * e) / det, -0.5 * (a * e - b * d) / det];
    let f_center = center[0] * (a * center[0] + b * center[1])
        + center[1] * (b * center[0] + c * center[1])
        + d * center[0]
        + e * center[1]
        + f0;
    let kappa = -f_center;
    let center_3d = plane.origin + u_axis * center[0] + v_axis * center[1];
    if kappa < 0.0 {
        return IntersectionSet::Empty;
    }
    // Axial coordinate q·axis over the ellipse: centre value ± spread.
    let qa_center = qa0 + ua * center[0] + va * center[1];
    if kappa == 0.0 {
        return if qa_center >= 0.0 {
            IntersectionSet::Point(center_3d)
        } else {
            IntersectionSet::Empty
        };
    }
    let w = (c * ua * ua - 2.0 * b * ua * va + a * va * va) / det;
    let spread = (kappa * w).max(0.0).sqrt();
    if qa_center + spread < 0.0 {
        return IntersectionSet::Empty;
    }
    if qa_center - spread < 0.0 {
        return IntersectionSet::Unsupported;
    }
    let normal = plane.normal();
    let trace = a + c;
    let root = ((a - c) * (a - c) + 4.0 * b * b).sqrt();
    let lambda1 = 0.5 * (trace + root);
    let lambda2 = 0.5 * (trace - root);
    if !(lambda1 > 0.0 && lambda2 > 0.0) {
        return IntersectionSet::Unsupported;
    }
    let direction = |lambda: f64| {
        if b != 0.0 {
            Vec3::new(b, lambda - a, 0.0)
        } else if (a - lambda).abs() <= (c - lambda).abs() {
            Vec3::X
        } else {
            Vec3::Y
        }
    };
    let (axis1, axis2) = if root == 0.0 {
        // Circular section: eigenvalues coincide, any orthonormal frame works.
        (u_axis, v_axis)
    } else {
        (
            u_axis * direction(lambda1).x + v_axis * direction(lambda1).y,
            u_axis * direction(lambda2).x + v_axis * direction(lambda2).y,
        )
    };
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
        _ => IntersectionSet::Unsupported,
    }
}

/// Plane ∩ torus.
///
/// Only the representable sections are returned: planes perpendicular to the
/// axis (one or two concentric circles) and planes containing the axis (the
/// two tube circles). Oblique sections are quartics and return
/// [`IntersectionSet::Unsupported`].
#[must_use]
pub fn plane_torus(plane: &Plane, torus: &Torus) -> IntersectionSet {
    let normal = plane.normal();
    let along = normal.dot(torus.axis);
    if along.abs() == 1.0 {
        let h = (plane.origin - torus.center).dot(normal) / along;
        let center = torus.center + torus.axis * h;
        let disc = torus.minor * torus.minor - h * h;
        if disc < 0.0 {
            return IntersectionSet::Empty;
        }
        if disc == 0.0 {
            return match Circle::new(center, normal, torus.major) {
                Some(circle) => IntersectionSet::Circle(circle),
                None => IntersectionSet::Empty,
            };
        }
        let shift = disc.sqrt();
        let mut circles = Vec::new();
        for radius in [torus.major - shift, torus.major + shift] {
            if radius > 0.0 {
                if let Some(circle) = Circle::new(center, normal, radius) {
                    circles.push(circle);
                }
            }
        }
        return match circles.len() {
            1 => IntersectionSet::Circle(circles.pop().expect("one circle")),
            2 => IntersectionSet::Circles(circles),
            _ => IntersectionSet::Empty,
        };
    }
    if along == 0.0 && plane.signed_distance(torus.center) == 0.0 {
        let side = match torus.axis.cross(normal).normalized() {
            Some(side) => side,
            None => return IntersectionSet::Unsupported,
        };
        let circles: Vec<Circle> = [1.0, -1.0]
            .iter()
            .filter_map(|&sign| {
                Circle::new(
                    torus.center + side * (sign * torus.major),
                    normal,
                    torus.minor,
                )
            })
            .collect();
        if circles.len() == 2 {
            return IntersectionSet::Circles(circles);
        }
        return IntersectionSet::Unsupported;
    }
    IntersectionSet::Unsupported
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
        // Non-45° cone: sin/cos of the half-angle differ, so this pins the
        // half-angle convention (measured from the radial plane) against
        // `Cone::eval`. At 45° a swapped convention is invisible.
        let steep = Cone::new(Vec3::ZERO, Vec3::Z, 0.6).expect("cone");
        let crossing = line(Vec3::new(-3.0, 0.0, 1.0), Vec3::X);
        match line_cone(&crossing, &steep) {
            IntersectionSet::Points(points) => {
                assert_eq!(points.len(), 2);
                for point in points {
                    assert_point_on_surface(point, &steep, 1e-13);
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
    fn line_torus_cases() {
        let torus = Torus::new(Vec3::ZERO, Vec3::Z, 3.0, 1.0).expect("torus");
        // Through the tube on both sides: four crossings at x = -4, -2, 2, 4.
        let through = line(Vec3::new(-10.0, 0.0, 0.0), Vec3::X);
        match line_torus(&through, &torus) {
            IntersectionSet::Points(points) => {
                assert_eq!(points.len(), 4, "{points:?}");
                for point in &points {
                    assert_point_on_surface(*point, &torus, 1e-9);
                }
            }
            other => panic!("{other:?}"),
        }
        // Along the axis through the hole: no crossings.
        let axial = line(Vec3::new(0.0, 0.0, -10.0), Vec3::Z);
        assert_eq!(line_torus(&axial, &torus), IntersectionSet::Empty);
        // Parallel to the axis through the tube: two crossings.
        let tube = line(Vec3::new(2.5, 0.0, -10.0), Vec3::Z);
        match line_torus(&tube, &torus) {
            IntersectionSet::Points(points) => {
                assert_eq!(points.len(), 2, "{points:?}");
                for point in &points {
                    assert_point_on_surface(*point, &torus, 1e-9);
                }
            }
            other => panic!("{other:?}"),
        }
        // Above the tube entirely.
        let above = line(Vec3::new(-10.0, 0.0, 2.0), Vec3::X);
        assert_eq!(line_torus(&above, &torus), IntersectionSet::Empty);
        // Near-tangent clip over the top of the tube: the inner root pair
        // at x = 3 ± √(1-h²) ≈ 3 ± 0.0045 is narrower than the sampling
        // step over the bounding-sphere interval and falls between two
        // samples (both positive), so plain sign-change sampling misses
        // it; the local-minimum refinement must still find all four.
        let h = 0.999_99_f64;
        let graze = line(Vec3::new(-10.0 + 0.007_8, 0.0, h), Vec3::X);
        match line_torus(&graze, &torus) {
            IntersectionSet::Points(points) => {
                assert_eq!(points.len(), 4, "{points:?}");
                for point in &points {
                    assert_point_on_surface(*point, &torus, 1e-9);
                }
                assert!((points[0].x + 3.0).abs() < 0.01, "{points:?}");
                assert!((points[1].x + 3.0).abs() < 0.01, "{points:?}");
                assert!((points[2].x - 3.0).abs() < 0.01, "{points:?}");
                assert!((points[3].x - 3.0).abs() < 0.01, "{points:?}");
            }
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

    #[test]
    fn plane_cone_cases() {
        use std::f64::consts::FRAC_PI_4;
        let cone = Cone::new(Vec3::ZERO, Vec3::Z, FRAC_PI_4).expect("cone");
        // Perpendicular to the axis: an ellipse (a circle) at radius 2.
        let horizontal = Plane::from_normal(Vec3::new(0.0, 0.0, 2.0), Vec3::Z).expect("plane");
        match plane_cone(&horizontal, &cone) {
            IntersectionSet::Ellipse(ellipse) => {
                assert!((ellipse.a - 2.0).abs() < 1e-12, "{}", ellipse.a);
                assert!((ellipse.b - 2.0).abs() < 1e-12, "{}", ellipse.b);
                for i in 0..16 {
                    let point = ellipse.eval(TAU * f64::from(i) / 16.0);
                    assert_point_on_surface(point, &cone, 1e-12);
                    assert!(horizontal.signed_distance(point).abs() < 1e-12);
                }
            }
            other => panic!("{other:?}"),
        }
        // Non-45° cone at the same plane: radius is `z / tan(h)`, pinning the
        // half-angle convention against `Cone::eval`.
        let steep = Cone::new(Vec3::ZERO, Vec3::Z, 0.6).expect("cone");
        match plane_cone(&horizontal, &steep) {
            IntersectionSet::Ellipse(ellipse) => {
                let expected = 2.0 / 0.6_f64.tan();
                assert!(
                    (ellipse.a - expected).abs() < 1e-12,
                    "{} vs {expected}",
                    ellipse.a
                );
                assert!(
                    (ellipse.b - expected).abs() < 1e-12,
                    "{} vs {expected}",
                    ellipse.b
                );
            }
            other => panic!("{other:?}"),
        }
        // Oblique: an ellipse lying on the cone and in the plane.
        let oblique =
            Plane::from_normal(Vec3::new(0.0, 0.0, 3.0), Vec3::new(0.2, 0.1, 1.0)).expect("plane");
        match plane_cone(&oblique, &cone) {
            IntersectionSet::Ellipse(ellipse) => {
                for i in 0..32 {
                    let point = ellipse.eval(TAU * f64::from(i) / 32.0);
                    assert_point_on_surface(point, &cone, 1e-11);
                    assert!(oblique.signed_distance(point).abs() < 1e-11);
                }
            }
            other => panic!("{other:?}"),
        }
        // Below the apex: the double-cone section lies on the empty nappe.
        let below = Plane::from_normal(Vec3::new(0.0, 0.0, -1.0), Vec3::Z).expect("plane");
        assert_eq!(plane_cone(&below, &cone), IntersectionSet::Empty);
        // Vertical offset plane: hyperbola, not representable here.
        let vertical = Plane::from_normal(Vec3::new(2.0, 0.0, 0.0), Vec3::X).expect("plane");
        assert_eq!(plane_cone(&vertical, &cone), IntersectionSet::Unsupported);
        // Through the apex: two generatrix lines.
        let through = Plane::from_normal(Vec3::ZERO, Vec3::Y).expect("plane");
        match plane_cone(&through, &cone) {
            IntersectionSet::Lines(lines) => {
                assert_eq!(lines.len(), 2);
                for line in &lines {
                    assert_point_on_surface(line.eval(1.5), &cone, 1e-12);
                }
            }
            other => panic!("{other:?}"),
        }
        // Tangent plane through the apex: one generatrix line.
        let tangent = Plane::from_normal(Vec3::ZERO, Vec3::new(1.0, 0.0, -1.0)).expect("plane");
        match plane_cone(&tangent, &cone) {
            IntersectionSet::Line(line) => {
                assert_point_on_surface(line.eval(1.5), &cone, 1e-12);
            }
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn plane_torus_cases() {
        let torus = Torus::new(Vec3::ZERO, Vec3::Z, 3.0, 1.0).expect("torus");
        // Perpendicular through the centre: two concentric circles, radii 2, 4.
        let equator = Plane::from_normal(Vec3::ZERO, Vec3::Z).expect("plane");
        match plane_torus(&equator, &torus) {
            IntersectionSet::Circles(circles) => {
                assert_eq!(circles.len(), 2);
                let mut radii: Vec<f64> = circles.iter().map(|c| c.radius).collect();
                radii.sort_by(f64::total_cmp);
                assert!((radii[0] - 2.0).abs() < 1e-14);
                assert!((radii[1] - 4.0).abs() < 1e-14);
                for circle in &circles {
                    for i in 0..8 {
                        let point = circle.eval(TAU * f64::from(i) / 8.0);
                        assert_point_on_surface(point, &torus, 1e-12);
                    }
                }
            }
            other => panic!("{other:?}"),
        }
        // Tangent perpendicular plane: one circle of the major radius.
        let tangent = Plane::from_normal(Vec3::new(0.0, 0.0, 1.0), Vec3::Z).expect("plane");
        match plane_torus(&tangent, &torus) {
            IntersectionSet::Circle(circle) => {
                assert!((circle.radius - 3.0).abs() < 1e-14);
            }
            other => panic!("{other:?}"),
        }
        // Beyond the tube: empty. Oblique: quartic, unsupported.
        let miss = Plane::from_normal(Vec3::new(0.0, 0.0, 2.0), Vec3::Z).expect("plane");
        assert_eq!(plane_torus(&miss, &torus), IntersectionSet::Empty);
        let oblique = Plane::from_normal(Vec3::ZERO, Vec3::new(0.3, 0.2, 1.0)).expect("plane");
        assert_eq!(plane_torus(&oblique, &torus), IntersectionSet::Unsupported);
        // Through the axis: the two tube circles.
        let axial = Plane::from_normal(Vec3::ZERO, Vec3::Y).expect("plane");
        match plane_torus(&axial, &torus) {
            IntersectionSet::Circles(circles) => {
                assert_eq!(circles.len(), 2);
                for circle in &circles {
                    assert!((circle.radius - 1.0).abs() < 1e-14);
                    for i in 0..8 {
                        let point = circle.eval(TAU * f64::from(i) / 8.0);
                        assert_point_on_surface(point, &torus, 1e-12);
                    }
                }
            }
            other => panic!("{other:?}"),
        }
    }
}
