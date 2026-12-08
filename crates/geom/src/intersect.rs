//! Surface–surface intersection by residual-controlled marching.
//!
//! The intersection of two surfaces is the zero set of the signed distance
//! from the first surface to the second, seen in the first surface's parameter
//! domain. The algorithm:
//!
//! 1. sample that scalar field on a grid and seed every sign change (bisected
//!    to a zero),
//! 2. trace each seed along the zero contour, tangent to the perpendicular of
//!    the field gradient and Newton-projected back onto the zero set,
//! 3. in both directions, until the contour closes or leaves either patch.
//!
//! It is the permanent fallback of ADR-0011: every new surface works without a
//! closed form. It is residual-controlled and reports the largest distance
//! from the traced curve to the second surface.
//!
//! # Known limits
//!
//! Seeding is by sign change, so a purely tangential contact (a single point,
//! or a tiny loop inside one grid cell) can be missed. Branches are traced in
//! parameter space of the first surface; the step size is a fraction of that
//! domain, so very anisotropic parameterisations need a finer step.

use plumb_math::{Tol, Vec2, Vec3};

use crate::surface::Surface;

/// One traced component of the intersection of two surfaces.
#[derive(Clone, Debug, PartialEq)]
pub struct IntersectionBranch {
    /// Points on the intersection curve, in order.
    pub points: Vec<Vec3>,
    /// Parameters on the first surface.
    pub uv: Vec<Vec2>,
    /// Parameters on the second surface (its closest point to each sample).
    pub st: Vec<Vec2>,
    /// Whether the branch closes on itself.
    pub closed: bool,
    /// Largest distance from a branch point to the second surface.
    pub residual_max: f64,
}

/// The intersection of two surface patches.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SurfaceIntersection {
    /// Traced branches, in deterministic seed order.
    pub branches: Vec<IntersectionBranch>,
    /// Largest residual over all branches.
    pub residual_max: f64,
}

impl SurfaceIntersection {
    /// Total number of sampled points over all branches.
    #[must_use]
    pub fn point_count(&self) -> usize {
        self.branches.iter().map(|branch| branch.points.len()).sum()
    }
}

/// Marching controls. All are geometric/algorithmic, not model tolerances.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MarchSettings {
    /// Grid samples per parameter direction for seeding.
    pub grid: (usize, usize),
    /// Trace step as a fraction of the parameter-domain diagonal.
    pub step: f64,
    /// Maximum samples per traced direction.
    pub max_steps: usize,
    /// Maximum number of branches to return.
    pub max_branches: usize,
}

impl Default for MarchSettings {
    fn default() -> Self {
        Self {
            grid: (64, 64),
            step: 0.002,
            max_steps: 20_000,
            max_branches: 256,
        }
    }
}

struct Sampler<'a, S1: Surface + ?Sized, S2: Surface + ?Sized> {
    first: &'a S1,
    second: &'a S2,
}

impl<S1: Surface + ?Sized, S2: Surface + ?Sized> Sampler<'_, S1, S2> {
    /// Signed distance from the first surface at `uv` to the second surface,
    /// and the closest-point parameters on the second.
    fn at(&self, uv: Vec2) -> (f64, Vec2) {
        let p = self.first.eval(uv);
        let (st, distance) = self.second.closest_point(p);
        let normal = self.second.normal(st).unwrap_or(Vec3::ZERO);
        if normal.length_squared() > 0.0 {
            ((p - self.second.eval(st)).dot(normal), st)
        } else {
            (distance, st)
        }
    }
}

// Numerical conditioning constants, not model tolerances: they only decide
// when an iterative solve is considered converged or stalled.
const NEWTON_EPS: f64 = 1e-14; // numeric-const: Newton converged to f64 resolution
const STALL_FRACTION: f64 = 1e-3; // numeric-const: a step this small means the trace stalled
const MIN_GRAD_STEP: f64 = 1e-12; // numeric-const: finite-difference floor

fn in_range(range: (Vec2, Vec2), uv: Vec2, margin: f64) -> bool {
    uv.x >= range.0.x - margin
        && uv.x <= range.1.x + margin
        && uv.y >= range.0.y - margin
        && uv.y <= range.1.y + margin
}

fn clamp_to(range: (Vec2, Vec2), uv: Vec2) -> Vec2 {
    Vec2::new(
        uv.x.clamp(range.0.x, range.1.x),
        uv.y.clamp(range.0.y, range.1.y),
    )
}

fn gradient<S1: Surface + ?Sized, S2: Surface + ?Sized>(
    sampler: &Sampler<'_, S1, S2>,
    uv: Vec2,
    h: f64,
) -> Vec2 {
    let fx1 = sampler.at(Vec2::new(uv.x + h, uv.y)).0;
    let fx0 = sampler.at(Vec2::new(uv.x - h, uv.y)).0;
    let fy1 = sampler.at(Vec2::new(uv.x, uv.y + h)).0;
    let fy0 = sampler.at(Vec2::new(uv.x, uv.y - h)).0;
    Vec2::new((fx1 - fx0) / (2.0 * h), (fy1 - fy0) / (2.0 * h))
}

fn project<S1: Surface + ?Sized, S2: Surface + ?Sized>(
    sampler: &Sampler<'_, S1, S2>,
    mut uv: Vec2,
    range: (Vec2, Vec2),
    h: f64,
) -> Vec2 {
    for _ in 0..12 {
        let (f, _) = sampler.at(uv);
        let g = gradient(sampler, uv, h);
        let gg = g.length_squared();
        if gg == 0.0 {
            break;
        }
        let correction = g * (-f / gg);
        uv = clamp_to(range, uv + correction);
        if correction.length() <= NEWTON_EPS * (1.0 + uv.length()) {
            break;
        }
    }
    uv
}

struct Tracer<'a, S1: Surface + ?Sized, S2: Surface + ?Sized> {
    sampler: &'a Sampler<'a, S1, S2>,
    range1: (Vec2, Vec2),
    range2: (Vec2, Vec2),
    h_step: f64,
    h_grad: f64,
    max_steps: usize,
    tol: Tol,
}

impl<S1: Surface + ?Sized, S2: Surface + ?Sized> Tracer<'_, S1, S2> {
    fn direction(&self, seed: Vec2, direction: f64) -> (Vec<Vec2>, bool) {
        let mut out = vec![seed];
        let mut uv = seed;
        for _ in 0..self.max_steps {
            let g = gradient(self.sampler, uv, self.h_grad);
            let length = g.length();
            if length.is_nan() || length == 0.0 {
                break;
            }
            let tangent = Vec2::new(-g.y, g.x) / length;
            let target = uv + tangent * (direction * self.h_step);
            // Leaving the patch ends the branch: clamping would make the trace
            // bounce along the boundary and retrace itself.
            if !in_range(self.range1, target, 0.0) {
                break;
            }
            let next = project(self.sampler, target, self.range1, self.h_grad);
            if !in_range(self.range1, next, self.h_step) {
                break;
            }
            let (f, st) = self.sampler.at(next);
            if !in_range(self.range2, st, self.h_step) {
                break;
            }
            if out.len() > 8 && next.distance(seed) < self.h_step * 0.5 {
                return (out, true);
            }
            // Stuck (tangency or a numerical flat spot): stop instead of looping.
            if next.distance(uv) < self.h_step * STALL_FRACTION
                || !f.is_finite()
                || f.abs() > self.tol.len
            {
                break;
            }
            out.push(next);
            uv = next;
        }
        (out, false)
    }
}

/// Intersect two surface patches by marching.
///
/// The patch of `s1` is `range1` and the patch of `s2` is `range2`; a traced
/// point is kept only while its closest point on `s2` stays inside `range2`.
/// `tol` bounds the residual that a traced point may have before the trace
/// stops.
pub fn intersect_surfaces<S1, S2>(
    s1: &S1,
    range1: (Vec2, Vec2),
    s2: &S2,
    range2: (Vec2, Vec2),
    settings: &MarchSettings,
    tol: Tol,
) -> SurfaceIntersection
where
    S1: Surface + ?Sized,
    S2: Surface + ?Sized,
{
    let sampler = Sampler {
        first: s1,
        second: s2,
    };
    let (nu, nv) = (settings.grid.0.max(2), settings.grid.1.max(2));
    let du = (range1.1.x - range1.0.x) / nu as f64;
    let dv = (range1.1.y - range1.0.y) / nv as f64;
    let node =
        |i: usize, j: usize| Vec2::new(range1.0.x + du * i as f64, range1.0.y + dv * j as f64);

    let mut field = vec![vec![0.0_f64; nv + 1]; nu + 1];
    for (i, column) in field.iter_mut().enumerate() {
        for (j, value) in column.iter_mut().enumerate() {
            *value = sampler.at(node(i, j)).0;
        }
    }

    let diagonal = (range1.1 - range1.0).length();
    let h_step = (settings.step * diagonal).max(f64::MIN_POSITIVE);
    let h_grad = (h_step * 0.1).max(MIN_GRAD_STEP);
    let seed_tol = h_step * 0.5;

    let mut seeds: Vec<Vec2> = Vec::new();
    let push_seed = |seed: Vec2, seeds: &mut Vec<Vec2>| {
        if seeds.iter().all(|&other| other.distance(seed) > seed_tol) {
            seeds.push(seed);
        }
    };

    for (i, rows) in field.windows(2).enumerate() {
        for (j, (&f00, &f01)) in rows[0].iter().zip(rows[0].iter().skip(1)).enumerate() {
            let f10 = rows[1][j];
            let f11 = rows[1][j + 1];
            let corners = [
                (node(i, j), f00),
                (node(i + 1, j), f10),
                (node(i + 1, j + 1), f11),
                (node(i, j + 1), f01),
            ];
            for k in 0..4 {
                let (a, fa) = corners[k];
                let (b, fb) = corners[(k + 1) % 4];
                if fa == 0.0 {
                    push_seed(a, &mut seeds);
                } else if (fa < 0.0) != (fb < 0.0) && fb != 0.0 {
                    let (mut lo, mut hi) = (a, b);
                    let mut flo = fa;
                    for _ in 0..80 {
                        let mid = lo.lerp(hi, 0.5);
                        let fmid = sampler.at(mid).0;
                        if (fmid < 0.0) == (flo < 0.0) {
                            lo = mid;
                            flo = fmid;
                        } else {
                            hi = mid;
                        }
                    }
                    push_seed(lo.lerp(hi, 0.5), &mut seeds);
                }
            }
        }
    }

    let mut intersection = SurfaceIntersection::default();
    let mut traced: Vec<Vec2> = Vec::new();
    for seed in seeds {
        if intersection.branches.len() >= settings.max_branches {
            break;
        }
        if traced.iter().any(|&p| p.distance(seed) < h_step) {
            continue;
        }
        let tracer = Tracer {
            sampler: &sampler,
            range1,
            range2,
            h_step,
            h_grad,
            max_steps: settings.max_steps,
            tol,
        };
        let (forward, closed_forward) = tracer.direction(seed, 1.0);
        let (mut backward, closed_backward) = tracer.direction(seed, -1.0);
        // A closed contour is already complete in one direction; joining both
        // would trace it twice. An open one is the backward half (reversed,
        // without the duplicated seed) followed by the forward half.
        let (uv, closed) = if closed_forward {
            (forward, true)
        } else if closed_backward {
            backward.reverse();
            (backward, true)
        } else {
            backward.reverse();
            backward.pop();
            backward.extend(forward);
            (backward, false)
        };
        if uv.len() < 2 {
            continue;
        }
        let mut branch = IntersectionBranch {
            points: Vec::with_capacity(uv.len()),
            st: Vec::with_capacity(uv.len()),
            uv: Vec::with_capacity(uv.len()),
            closed,
            residual_max: 0.0,
        };
        for &param in &uv {
            let p = s1.eval(param);
            let (st, _) = s2.closest_point(p);
            let residual = p.distance(s2.eval(st));
            branch.residual_max = branch.residual_max.max(residual);
            branch.points.push(p);
            branch.uv.push(param);
            branch.st.push(st);
        }
        intersection.residual_max = intersection.residual_max.max(branch.residual_max);
        traced.extend(uv);
        intersection.branches.push(branch);
    }
    intersection
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cylinder::Cylinder;
    use crate::plane::Plane;
    use crate::sphere::Sphere;
    use crate::torus::Torus;
    use plumb_math::Tol;
    use std::f64::consts::{PI, TAU};

    fn plane_z(offset: f64) -> Plane {
        Plane::from_normal(Vec3::new(0.0, 0.0, offset), Vec3::Z).expect("valid plane")
    }

    fn wide() -> (Vec2, Vec2) {
        (Vec2::splat(-10.0), Vec2::splat(10.0))
    }

    /// The valid parameter patch of a [`Sphere`]: azimuth and latitude.
    fn sphere_range() -> (Vec2, Vec2) {
        (Vec2::new(-PI, -PI / 2.0), Vec2::new(PI, PI / 2.0))
    }

    fn settings() -> MarchSettings {
        MarchSettings {
            grid: (48, 48),
            step: 0.002,
            max_steps: 20_000,
            max_branches: 16,
        }
    }

    #[test]
    fn plane_through_sphere_center_is_one_closed_circle() {
        let plane = plane_z(0.0);
        let sphere = Sphere::new(Vec3::ZERO, 1.0).expect("valid sphere");
        let result = intersect_surfaces(
            &plane,
            wide(),
            &sphere,
            sphere_range(),
            &settings(),
            Tol::STANDARD,
        );
        assert_eq!(result.branches.len(), 1);
        let branch = &result.branches[0];
        assert!(branch.closed);
        assert!(result.residual_max < 1e-12);
        for &p in &branch.points {
            assert!((p.length() - 1.0).abs() < 1e-9);
            assert!(p.z.abs() < 1e-12);
        }
    }

    #[test]
    fn offset_plane_cuts_a_smaller_circle() {
        let plane = plane_z(0.5);
        let sphere = Sphere::new(Vec3::ZERO, 1.0).expect("valid sphere");
        let result = intersect_surfaces(
            &plane,
            wide(),
            &sphere,
            sphere_range(),
            &settings(),
            Tol::STANDARD,
        );
        assert_eq!(result.branches.len(), 1);
        let radius = 0.75_f64.sqrt();
        for &p in &result.branches[0].points {
            assert!((p.x.hypot(p.y) - radius).abs() < 1e-9);
        }
    }

    #[test]
    fn plane_parallel_to_cylinder_axis_is_two_lines() {
        let plane = Plane::from_normal(Vec3::ZERO, Vec3::X).expect("valid plane");
        let cylinder = Cylinder::new(Vec3::ZERO, Vec3::Z, 1.0).expect("valid cylinder");
        let result = intersect_surfaces(
            &plane,
            wide(),
            &cylinder,
            (Vec2::new(-PI, -10.0), Vec2::new(PI, 10.0)),
            &settings(),
            Tol::STANDARD,
        );
        assert_eq!(result.branches.len(), 2, "{:?}", result.branches);
        for branch in &result.branches {
            assert!(!branch.closed);
            for &p in &branch.points {
                assert!(p.x.abs() < 1e-12);
                assert!((p.y.abs() - 1.0).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn plane_cuts_torus_into_two_circles() {
        let torus = Torus::new(Vec3::ZERO, Vec3::Z, 2.0, 1.0).expect("valid torus");
        let plane = plane_z(0.5);
        let result = intersect_surfaces(
            &plane,
            wide(),
            &torus,
            (Vec2::splat(-PI), Vec2::new(PI, TAU)),
            &settings(),
            Tol::STANDARD,
        );
        assert_eq!(result.branches.len(), 2, "{:?}", result.branches.len());
        let offset = 0.75_f64.sqrt();
        let mut smallest = f64::INFINITY;
        let mut largest = 0.0_f64;
        for branch in &result.branches {
            for p in &branch.points {
                let radius = p.x.hypot(p.y);
                smallest = smallest.min(radius);
                largest = largest.max(radius);
            }
        }
        assert!((smallest - (2.0 - offset)).abs() < 1e-6, "{smallest}");
        assert!((largest - (2.0 + offset)).abs() < 1e-6, "{largest}");
    }

    #[test]
    fn sphere_sphere_intersection_is_a_circle() {
        let a = Sphere::new(Vec3::ZERO, 2.0).expect("valid sphere");
        let b = Sphere::new(Vec3::new(2.0, 0.0, 0.0), 2.0).expect("valid sphere");
        let result = intersect_surfaces(
            &a,
            sphere_range(),
            &b,
            sphere_range(),
            &settings(),
            Tol::STANDARD,
        );
        assert_eq!(
            result.branches.len(),
            1,
            "{:?}",
            result
                .branches
                .iter()
                .map(|b| (
                    b.closed,
                    b.points.len(),
                    b.uv.first().copied(),
                    b.uv.last().copied()
                ))
                .collect::<Vec<_>>()
        );
        assert!(result.branches[0].closed);
        for &p in &result.branches[0].points {
            // Both spheres have radius 2 and the circle is at x = 1.
            assert!((p.length() - 2.0).abs() < 1e-9);
            assert!((p.distance(Vec3::new(2.0, 0.0, 0.0)) - 2.0).abs() < 1e-9);
            assert!((p.x - 1.0).abs() < 1e-9);
        }
    }

    #[test]
    fn tangential_contact_is_a_documented_blind_spot() {
        // A plane tangent to a sphere touches at one point, with no sign
        // change anywhere: the sign-change seeding cannot see it.
        let plane = plane_z(1.0);
        let sphere = Sphere::new(Vec3::ZERO, 1.0).expect("valid sphere");
        let result = intersect_surfaces(
            &plane,
            wide(),
            &sphere,
            sphere_range(),
            &settings(),
            Tol::STANDARD,
        );
        assert!(result.branches.is_empty());
    }
}
