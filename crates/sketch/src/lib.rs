//! Plumb sketch: 2D entities, constraints, the LM solver and the feature tree.
//!
//! Phase 7 (this slice) adds the entity parameterisation, the constraint
//! model and residuals ([`constraints`]), and the Levenberg-Marquardt
//! solver with Jacobian-rank DOF analysis ([`solver`]). Angle constraints
//! and sketch regeneration are still to come.

#![forbid(unsafe_code)]

pub mod constraints;
pub mod solver;
pub mod wire;

pub use constraints::{Constraint, PointRef, SymmetricAxis};
pub use solver::{
    SolveError, SolveReport, SolverOptions, degrees_of_freedom, degrees_of_freedom_result, solve,
    solve_with_options,
};
pub use wire::{Wire, WireError, WireSet, extract_wire, extract_wires, wire_area};

use plumb_math::Vec2;

/// A 2D sketch entity, in sketch coordinates (millimetres).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Entity {
    Point(Vec2),
    Line {
        start: Vec2,
        end: Vec2,
    },
    Circle {
        center: Vec2,
        radius: f64,
    },
    Arc {
        center: Vec2,
        radius: f64,
        start_angle: f64,
        end_angle: f64,
    },
}

impl Entity {
    /// Axis-aligned bounds of the entity, or `None` if it is invalid.
    #[must_use]
    pub fn bounds(&self) -> Option<(Vec2, Vec2)> {
        match *self {
            Self::Point(p) => Some((p, p)),
            Self::Line { start, end } => Some((start.min(end), start.max(end))),
            Self::Circle { center, radius } => radius_bounds(center, radius),
            Self::Arc { center, radius, .. } => radius_bounds(center, radius),
        }
    }

    /// Whether the entity's parameters are finite and (for circles and arcs)
    /// the radius is positive.
    #[must_use]
    pub fn is_valid(&self) -> bool {
        match *self {
            Self::Point(p) => p.is_finite(),
            Self::Line { start, end } => start.is_finite() && end.is_finite(),
            Self::Circle { center, radius } => {
                center.is_finite() && radius.is_finite() && radius > 0.0
            }
            Self::Arc {
                center,
                radius,
                start_angle,
                end_angle,
            } => {
                center.is_finite()
                    && radius.is_finite()
                    && radius > 0.0
                    && start_angle.is_finite()
                    && end_angle.is_finite()
            }
        }
    }
}

fn radius_bounds(center: Vec2, radius: f64) -> Option<(Vec2, Vec2)> {
    if !center.is_finite() || !radius.is_finite() || radius < 0.0 {
        return None;
    }
    let r = Vec2::splat(radius);
    Some((center - r, center + r))
}

/// A collection of 2D entities.
#[derive(Clone, Debug, Default)]
pub struct Sketch {
    pub entities: Vec<Entity>,
}

impl Sketch {
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    pub fn push(&mut self, entity: Entity) {
        self.entities.push(entity);
    }

    #[must_use]
    pub fn entity_count(&self) -> usize {
        self.entities.len()
    }

    /// Combined bounds of all valid entities.
    #[must_use]
    pub fn bounds(&self) -> Option<(Vec2, Vec2)> {
        let mut min = Vec2::splat(f64::INFINITY);
        let mut max = Vec2::splat(f64::NEG_INFINITY);
        let mut any = false;
        for entity in &self.entities {
            if let Some((lo, hi)) = entity.bounds() {
                min = min.min(lo);
                max = max.max(hi);
                any = true;
            }
        }
        if any { Some((min, max)) } else { None }
    }

    /// All entities must be finite and non-degenerate.
    #[must_use]
    pub fn is_valid(&self) -> bool {
        self.entities.iter().all(Entity::is_valid)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounds_cover_all_entities() {
        let mut sketch = Sketch::new();
        sketch.push(Entity::Line {
            start: Vec2::new(-2.0, 0.0),
            end: Vec2::new(1.0, 3.0),
        });
        sketch.push(Entity::Circle {
            center: Vec2::new(5.0, 5.0),
            radius: 2.0,
        });
        let (min, max) = sketch.bounds().unwrap();
        assert_eq!(min, Vec2::new(-2.0, 0.0));
        assert_eq!(max, Vec2::new(7.0, 7.0));
        assert!(sketch.is_valid());
    }

    #[test]
    fn negative_radius_is_invalid() {
        let entity = Entity::Circle {
            center: Vec2::ZERO,
            radius: -1.0,
        };
        assert!(!entity.is_valid());
        assert!(entity.bounds().is_none());
    }
}
