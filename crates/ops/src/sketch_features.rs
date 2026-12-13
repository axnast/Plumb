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
//! * A `Circle` wire cannot revolve in this slice: revolving the full
//!   circle outline about the Y axis would generate a torus (or a
//!   self-intersecting spindle torus when the circle crosses the axis),
//!   but [`revolve_wire`] only accepts polygons, so the case is rejected
//!   with [`SketchFeatureError::UnsupportedCircleRevolve`] rather than
//!   silently discretising the circle into a faceted profile.
//!
//! Only one closed wire is supported (see
//! [`plumb_sketch::extract_wire`]): sketches with holes, multiple disjoint
//! loops, open or branching contours, or a circle mixed with other
//! entities fail with a wire error before any solid is built.
//!
//! The circle extrusion path inherits the primitive's own fixed model
//! tolerance and dimension limits (`cylinder_brep` does not take the
//! caller's [`Tol`]); only its wire extraction uses `tol.len` (as the
//! endpoint-clustering tolerance). The polygon paths pass `tol` through
//! to `extrude_wire`/`revolve_wire` unchanged.

use std::fmt;

use plumb_math::{Tol, Transform, Vec2, Vec3};
use plumb_sketch::{Sketch, Wire, WireError, extract_wire};
use plumb_topo::{Brep, TopoError, ValidateError, validate};

use crate::features::{FeatureError, extrude_wire};
use crate::revolve::{RevolveError, revolve_wire};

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
    /// The circle extrusion result failed validation.
    InvalidResult(Vec<ValidateError>),
    /// A full circle wire was asked to revolve; see the module docs.
    UnsupportedCircleRevolve {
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
            Self::InvalidResult(_) | Self::UnsupportedCircleRevolve { .. } => None,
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
    match extract_wire(sketch, tol.len)? {
        Wire::Polygon(points) => Ok(extrude_wire(&points, depth, tol)?),
        Wire::Circle { center, radius } => {
            // `cylinder_brep` spans z = 0..height around the origin (it is
            // NOT centred on z = 0), so the placement translation is
            // (cx, cy, 0) and the result spans z = 0..depth, matching the
            // polygon extrusion range.
            let cylinder = plumb_topo::cylinder_brep(radius, depth)?;
            let placed = cylinder.transformed(Transform::from_translation(Vec3::new(
                center.x, center.y, 0.0,
            )));
            validate(&placed).map_err(SketchFeatureError::InvalidResult)?;
            Ok(placed)
        }
    }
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
}
