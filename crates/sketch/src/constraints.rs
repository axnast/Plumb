//! Sketch entities' parameterisation and dimensional/topological constraints.
//!
//! # Parameter layout
//!
//! Every entity exposes its mutable parameters as a flat `f64` slice with a
//! fixed layout, in entity order for a [`Sketch`]:
//!
//! | Entity | Parameters |
//! | ------ | ---------- |
//! | `Point(p)` | `x, y` |
//! | `Line { start, end }` | `x1, y1, x2, y2` |
//! | `Circle { center, radius }` | `cx, cy, r` |
//! | `Arc { center, radius, start_angle, end_angle }` | `cx, cy, r, a0, a1` |
//!
//! [`Sketch::params`] concatenates the per-entity layouts above;
//! [`Sketch::param_offsets`] gives the start index of each entity in that
//! vector. [`Entity::set_params`] / [`Sketch::set_params`] require exactly
//! the layout length for the entity/kind involved.
//!
//! # Point references
//!
//! [`PointRef`] selects a point of an entity:
//!
//! | Entity | `Start` | `End` | `Center` |
//! | ------ | ------- | ----- | -------- |
//! | `Point` | the point itself | invalid | invalid |
//! | `Line` | `start` | `end` | invalid |
//! | `Circle` | invalid | invalid | `center` |
//! | `Arc` | derived arc start `center + r*(cos a0, sin a0)` | derived arc end | `center` |
//!
//! Invalid combinations are rejected by [`Constraint::validate`] with
//! [`SolveError::InvalidPointRef`]; they are never silently coerced.
//!
//! # Absolute positioning
//!
//! All of [`Constraint::Coincident`], [`Constraint::Horizontal`],
//! [`Constraint::Vertical`], [`Constraint::Distance`] and
//! [`Constraint::Radius`] are invariant under a global translation of the
//! sketch. Without an absolute anchor, a fully shaped sketch therefore
//! always retains at least the two translation degrees of freedom.
//! [`Constraint::Fix`] is provided for that purpose: it pins one referenced
//! point to absolute sketch coordinates, which is what makes a
//! zero-DOF sketch (and exact-coordinate solves) expressible at all.

use crate::solver::SolveError;
use crate::{Entity, Sketch};
use plumb_math::Vec2;

/// Selects a point of an entity. See the module-level validity table.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointRef {
    /// `Line.start`, an arc's derived start point, or a `Point` entity itself.
    Start,
    /// `Line.end`, or an arc's derived end point.
    End,
    /// `Circle.center` or `Arc.center`.
    Center,
}

impl PointRef {
    /// Whether this reference is meaningful for `entity`.
    #[must_use]
    pub fn is_valid_for(self, entity: &Entity) -> bool {
        point_position(entity, self).is_some()
    }
}

/// The stored position of `point_ref` on `entity`, or `None` if that
/// reference is invalid for the entity kind (see module table).
#[must_use]
pub fn point_position(entity: &Entity, point_ref: PointRef) -> Option<Vec2> {
    match (*entity, point_ref) {
        (Entity::Point(p), PointRef::Start) => Some(p),
        (Entity::Line { start, .. }, PointRef::Start) => Some(start),
        (Entity::Line { end, .. }, PointRef::End) => Some(end),
        (Entity::Circle { center, .. }, PointRef::Center) => Some(center),
        (Entity::Arc { center, .. }, PointRef::Center) => Some(center),
        (
            Entity::Arc {
                center,
                radius,
                start_angle,
                ..
            },
            PointRef::Start,
        ) => Some(arc_endpoint(center, radius, start_angle)),
        (
            Entity::Arc {
                center,
                radius,
                end_angle,
                ..
            },
            PointRef::End,
        ) => Some(arc_endpoint(center, radius, end_angle)),
        _ => None,
    }
}

fn arc_endpoint(center: Vec2, radius: f64, angle: f64) -> Vec2 {
    Vec2::new(
        center.x + radius * angle.cos(),
        center.y + radius * angle.sin(),
    )
}

/// Number of flat parameters of `entity` (see module layout table).
#[must_use]
pub fn entity_param_count(entity: &Entity) -> usize {
    match entity {
        Entity::Point(_) => 2,
        Entity::Line { .. } => 4,
        Entity::Circle { .. } => 3,
        Entity::Arc { .. } => 5,
    }
}

impl Entity {
    /// Number of flat parameters of this entity (layout: module docs).
    #[must_use]
    pub fn param_count(&self) -> usize {
        entity_param_count(self)
    }

    /// Alias of [`Entity::param_count`].
    #[must_use]
    pub fn parameter_count(&self) -> usize {
        self.param_count()
    }

    /// This entity's parameters as a freshly allocated flat vector, in the
    /// layout documented at module level.
    #[must_use]
    pub fn params(&self) -> Vec<f64> {
        match *self {
            Self::Point(p) => vec![p.x, p.y],
            Self::Line { start, end } => vec![start.x, start.y, end.x, end.y],
            Self::Circle { center, radius } => vec![center.x, center.y, radius],
            Self::Arc {
                center,
                radius,
                start_angle,
                end_angle,
            } => vec![center.x, center.y, radius, start_angle, end_angle],
        }
    }

    /// Copy this entity's parameters into `out`, which must have exactly
    /// [`Entity::param_count`] elements.
    ///
    /// # Errors
    /// Returns [`SolveError::InvalidParameterCount`] on a length mismatch.
    pub fn params_into(&self, out: &mut [f64]) -> Result<(), SolveError> {
        let expected = self.param_count();
        if out.len() != expected {
            return Err(SolveError::InvalidParameterCount {
                expected,
                actual: out.len(),
            });
        }
        match *self {
            Self::Point(p) => {
                out[0] = p.x;
                out[1] = p.y;
            }
            Self::Line { start, end } => {
                out[0] = start.x;
                out[1] = start.y;
                out[2] = end.x;
                out[3] = end.y;
            }
            Self::Circle { center, radius } => {
                out[0] = center.x;
                out[1] = center.y;
                out[2] = radius;
            }
            Self::Arc {
                center,
                radius,
                start_angle,
                end_angle,
            } => {
                out[0] = center.x;
                out[1] = center.y;
                out[2] = radius;
                out[3] = start_angle;
                out[4] = end_angle;
            }
        }
        Ok(())
    }

    /// Replace this entity's parameters from `params`, which must have
    /// exactly [`Entity::param_count`] elements (module layout table).
    ///
    /// # Errors
    /// Returns [`SolveError::InvalidParameterCount`] on a length mismatch.
    /// Finite-ness of the values is the caller's concern; see
    /// [`Entity::is_valid`].
    pub fn set_params(&mut self, params: &[f64]) -> Result<(), SolveError> {
        let expected = self.param_count();
        if params.len() != expected {
            return Err(SolveError::InvalidParameterCount {
                expected,
                actual: params.len(),
            });
        }
        match self {
            Self::Point(p) => *p = Vec2::new(params[0], params[1]),
            Self::Line { start, end } => {
                *start = Vec2::new(params[0], params[1]);
                *end = Vec2::new(params[2], params[3]);
            }
            Self::Circle { center, radius } => {
                *center = Vec2::new(params[0], params[1]);
                *radius = params[2];
            }
            Self::Arc {
                center,
                radius,
                start_angle,
                end_angle,
            } => {
                *center = Vec2::new(params[0], params[1]);
                *radius = params[2];
                *start_angle = params[3];
                *end_angle = params[4];
            }
        }
        Ok(())
    }
}

impl Sketch {
    /// Total number of flat parameters over all entities.
    #[must_use]
    pub fn total_param_count(&self) -> usize {
        self.entities.iter().map(entity_param_count).sum()
    }

    /// Start index of each entity's slice in [`Sketch::params`], in entity
    /// order. `offsets[i] + entities[i].param_count()` is the next offset
    /// (or the total parameter count for the last entity).
    #[must_use]
    pub fn param_offsets(&self) -> Vec<usize> {
        let mut offsets = Vec::with_capacity(self.entities.len());
        let mut next = 0usize;
        for entity in &self.entities {
            offsets.push(next);
            next += entity.param_count();
        }
        offsets
    }

    /// All entities' parameters concatenated in entity order (module layout).
    #[must_use]
    pub fn params(&self) -> Vec<f64> {
        let mut out = Vec::with_capacity(self.total_param_count());
        for entity in &self.entities {
            out.extend_from_slice(&entity.params());
        }
        out
    }

    /// Replace all entities' parameters from a flat vector laid out as by
    /// [`Sketch::params`]. `params.len()` must equal
    /// [`Sketch::total_param_count`].
    ///
    /// # Errors
    /// Returns [`SolveError::InvalidParameterCount`] on a length mismatch;
    /// the sketch is left unchanged in that case.
    pub fn set_params(&mut self, params: &[f64]) -> Result<(), SolveError> {
        let expected = self.total_param_count();
        if params.len() != expected {
            return Err(SolveError::InvalidParameterCount {
                expected,
                actual: params.len(),
            });
        }
        let offsets = self.param_offsets();
        for (entity, offset) in self.entities.iter_mut().zip(offsets) {
            let len = entity.param_count();
            entity.set_params(&params[offset..offset + len])?;
        }
        Ok(())
    }

    /// Parameters of the entity at `index`, in the module layout.
    ///
    /// # Errors
    /// Returns [`SolveError::DanglingEntity`] if `index` is out of range.
    pub fn entity_params(&self, index: usize) -> Result<Vec<f64>, SolveError> {
        self.entities
            .get(index)
            .map(Entity::params)
            .ok_or(SolveError::DanglingEntity { entity: index })
    }

    /// Replace the parameters of the entity at `index` from `params`, which
    /// must have exactly that entity's [`Entity::param_count`] elements.
    ///
    /// # Errors
    /// Returns [`SolveError::DanglingEntity`] if `index` is out of range, or
    /// [`SolveError::InvalidParameterCount`] on a length mismatch.
    pub fn set_entity_params(&mut self, index: usize, params: &[f64]) -> Result<(), SolveError> {
        let entity = self
            .entities
            .get_mut(index)
            .ok_or(SolveError::DanglingEntity { entity: index })?;
        entity.set_params(params)
    }
}

/// A sketch constraint. See [`Constraint::residual`] for the residual each
/// variant contributes to the solver.
///
/// Entity indices refer to positions in [`Sketch::entities`]. Angle
/// constraints are intentionally not part of this slice.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Constraint {
    /// Two referenced points coincide. Residuals: `(dx, dy)` (a minus b).
    Coincident {
        entity_a: usize,
        point_a: PointRef,
        entity_b: usize,
        point_b: PointRef,
    },
    /// The referenced line is horizontal. Residual: `y2 - y1`.
    Horizontal(usize),
    /// The referenced line is vertical. Residual: `x2 - x1`.
    Vertical(usize),
    /// Distance between two referenced points equals `value`.
    /// Residual: `hypot(dx, dy) - value`.
    Distance {
        entity_a: usize,
        point_a: PointRef,
        entity_b: usize,
        point_b: PointRef,
        value: f64,
    },
    /// Radius of the referenced circle/arc equals `value`.
    /// Residual: `r - value`.
    Radius { entity: usize, value: f64 },
    /// Pin a referenced point to absolute coordinates `(x, y)`.
    /// Residuals: `(px - x, py - y)`. See the module docs for why this
    /// anchor variant exists alongside the relative constraints.
    Fix {
        entity: usize,
        point: PointRef,
        x: f64,
        y: f64,
    },
}

impl Constraint {
    /// Number of scalar residuals this constraint contributes.
    #[must_use]
    pub fn residual_count(&self) -> usize {
        match self {
            Self::Coincident { .. } | Self::Fix { .. } => 2,
            Self::Horizontal(_)
            | Self::Vertical(_)
            | Self::Distance { .. }
            | Self::Radius { .. } => 1,
        }
    }

    /// Check that every entity index exists, every [`PointRef`] is valid
    /// for its entity kind, the entity kind suits the constraint (e.g.
    /// horizontal/vertical need a line, radius needs a circle or arc), and
    /// dimensional values are sane (finite; distance `>= 0`; radius `> 0`).
    ///
    /// # Errors
    /// Returns the appropriate [`SolveError`] variant on the first problem.
    pub fn validate(&self, sketch: &Sketch) -> Result<(), SolveError> {
        match *self {
            Self::Coincident {
                entity_a,
                point_a,
                entity_b,
                point_b,
            } => {
                check_point(sketch, entity_a, point_a)?;
                check_point(sketch, entity_b, point_b)?;
            }
            Self::Horizontal(entity) => {
                check_line(sketch, entity, "horizontal")?;
            }
            Self::Vertical(entity) => {
                check_line(sketch, entity, "vertical")?;
            }
            Self::Distance {
                entity_a,
                point_a,
                entity_b,
                point_b,
                value,
            } => {
                check_point(sketch, entity_a, point_a)?;
                check_point(sketch, entity_b, point_b)?;
                if !value.is_finite() || value < 0.0 {
                    return Err(SolveError::InvalidValue {
                        entity: entity_a,
                        constraint: "distance",
                        value,
                    });
                }
            }
            Self::Radius { entity, value } => {
                let kind = check_entity(sketch, entity)?;
                if !matches!(kind, Entity::Circle { .. } | Entity::Arc { .. }) {
                    return Err(SolveError::InvalidEntityKind {
                        entity,
                        constraint: "radius",
                    });
                }
                if !value.is_finite() || value <= 0.0 {
                    return Err(SolveError::InvalidValue {
                        entity,
                        constraint: "radius",
                        value,
                    });
                }
            }
            Self::Fix {
                entity,
                point,
                x,
                y,
            } => {
                check_point(sketch, entity, point)?;
                if !x.is_finite() {
                    return Err(SolveError::InvalidValue {
                        entity,
                        constraint: "fix-x",
                        value: x,
                    });
                }
                if !y.is_finite() {
                    return Err(SolveError::InvalidValue {
                        entity,
                        constraint: "fix-y",
                        value: y,
                    });
                }
            }
        }
        Ok(())
    }

    /// This constraint's residuals evaluated at `sketch`'s current entity
    /// parameters (see the per-variant definitions on [`Constraint`]).
    ///
    /// # Errors
    /// Same validation as [`Constraint::validate`]; an invalid constraint
    /// yields an error rather than a partial residual.
    pub fn residual(&self, sketch: &Sketch) -> Result<Vec<f64>, SolveError> {
        self.validate(sketch)?;
        match *self {
            Self::Coincident {
                entity_a,
                point_a,
                entity_b,
                point_b,
            } => {
                // Validation above guarantees these lookups succeed.
                let a = referenced_point(sketch, entity_a, point_a);
                let b = referenced_point(sketch, entity_b, point_b);
                Ok(match (a, b) {
                    (Some(a), Some(b)) => vec![a.x - b.x, a.y - b.y],
                    _ => Vec::new(),
                })
            }
            Self::Horizontal(entity) => Ok(vec![match sketch.entities[entity] {
                Entity::Line { start, end } => end.y - start.y,
                _ => f64::NAN,
            }]),
            Self::Vertical(entity) => Ok(vec![match sketch.entities[entity] {
                Entity::Line { start, end } => end.x - start.x,
                _ => f64::NAN,
            }]),
            Self::Distance {
                entity_a,
                point_a,
                entity_b,
                point_b,
                value,
            } => {
                let a = referenced_point(sketch, entity_a, point_a);
                let b = referenced_point(sketch, entity_b, point_b);
                Ok(match (a, b) {
                    (Some(a), Some(b)) => vec![a.distance(b) - value],
                    _ => Vec::new(),
                })
            }
            Self::Radius { entity, value } => Ok(vec![match sketch.entities[entity] {
                Entity::Circle { radius, .. } | Entity::Arc { radius, .. } => radius - value,
                _ => f64::NAN,
            }]),
            Self::Fix {
                entity,
                point,
                x,
                y,
            } => Ok(match referenced_point(sketch, entity, point) {
                Some(p) => vec![p.x - x, p.y - y],
                None => Vec::new(),
            }),
        }
    }
}

/// Total number of scalar residuals contributed by `constraints`.
#[must_use]
pub fn residual_count(constraints: &[Constraint]) -> usize {
    constraints.iter().map(Constraint::residual_count).sum()
}

/// Validate every constraint against `sketch` (see [`Constraint::validate`]).
///
/// # Errors
/// Returns the first validation error encountered.
pub fn validate_constraints(sketch: &Sketch, constraints: &[Constraint]) -> Result<(), SolveError> {
    for constraint in constraints {
        constraint.validate(sketch)?;
    }
    Ok(())
}

/// Concatenated residuals of all `constraints` at `sketch`'s current
/// parameters, in constraint order.
///
/// # Errors
/// Returns the first validation error encountered.
pub fn residuals(sketch: &Sketch, constraints: &[Constraint]) -> Result<Vec<f64>, SolveError> {
    let mut out = Vec::with_capacity(residual_count(constraints));
    for constraint in constraints {
        out.extend(constraint.residual(sketch)?);
    }
    Ok(out)
}

fn check_entity(sketch: &Sketch, index: usize) -> Result<&Entity, SolveError> {
    sketch
        .entities
        .get(index)
        .ok_or(SolveError::DanglingEntity { entity: index })
}

fn check_point(sketch: &Sketch, index: usize, point_ref: PointRef) -> Result<Vec2, SolveError> {
    let entity = check_entity(sketch, index)?;
    point_position(entity, point_ref).ok_or(SolveError::InvalidPointRef {
        entity: index,
        point_ref,
    })
}

fn check_line(sketch: &Sketch, index: usize, constraint: &'static str) -> Result<(), SolveError> {
    let entity = check_entity(sketch, index)?;
    if matches!(entity, Entity::Line { .. }) {
        Ok(())
    } else {
        Err(SolveError::InvalidEntityKind {
            entity: index,
            constraint,
        })
    }
}

fn referenced_point(sketch: &Sketch, index: usize, point_ref: PointRef) -> Option<Vec2> {
    sketch
        .entities
        .get(index)
        .and_then(|entity| point_position(entity, point_ref))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(x1: f64, y1: f64, x2: f64, y2: f64) -> Entity {
        Entity::Line {
            start: Vec2::new(x1, y1),
            end: Vec2::new(x2, y2),
        }
    }

    #[test]
    fn parameter_layout_round_trips_for_every_kind() {
        let entities = [
            Entity::Point(Vec2::new(1.0, 2.0)),
            line(1.0, 2.0, 3.0, 4.0),
            Entity::Circle {
                center: Vec2::new(5.0, 6.0),
                radius: 7.0,
            },
            Entity::Arc {
                center: Vec2::new(8.0, 9.0),
                radius: 10.0,
                start_angle: 0.5,
                end_angle: 1.5,
            },
        ];
        assert_eq!(entities[0].param_count(), 2);
        assert_eq!(entities[1].param_count(), 4);
        assert_eq!(entities[2].param_count(), 3);
        assert_eq!(entities[3].param_count(), 5);

        let mut sketch = Sketch::new();
        for entity in entities {
            sketch.push(entity);
        }
        // Offsets follow the documented per-kind layout.
        assert_eq!(sketch.param_offsets(), vec![0, 2, 6, 9]);
        assert_eq!(sketch.total_param_count(), 14);
        let params = sketch.params();
        assert_eq!(
            params,
            vec![
                1.0, 2.0, // Point
                1.0, 2.0, 3.0, 4.0, // Line
                5.0, 6.0, 7.0, // Circle
                8.0, 9.0, 10.0, 0.5, 1.5, // Arc
            ]
        );

        // Per-entity get/set.
        assert_eq!(
            sketch.entity_params(1).expect("line"),
            vec![1.0, 2.0, 3.0, 4.0]
        );
        sketch
            .set_entity_params(2, &[50.0, 60.0, 70.0])
            .expect("set circle");
        assert_eq!(
            sketch.entity_params(2).expect("circle"),
            vec![50.0, 60.0, 70.0]
        );

        // Whole-sketch round trip through a fresh copy.
        let mut copy = Sketch::new();
        for entity in entities {
            copy.push(entity);
        }
        copy.set_params(&sketch.params()).expect("set all");
        assert_eq!(
            copy.entity_params(3).expect("arc"),
            sketch.entity_params(3).expect("arc")
        );

        // Length mismatches and dangling indices are errors, not panics.
        assert!(matches!(
            copy.set_params(&[0.0; 3]),
            Err(SolveError::InvalidParameterCount {
                expected: 14,
                actual: 3
            })
        ));
        assert!(matches!(
            sketch.entity_params(99),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
        assert!(matches!(
            sketch.set_entity_params(99, &[0.0, 0.0]),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
    }

    #[test]
    fn point_ref_validity_per_kind() {
        let point = Entity::Point(Vec2::new(1.0, 2.0));
        assert_eq!(
            point_position(&point, PointRef::Start),
            Some(Vec2::new(1.0, 2.0))
        );
        assert_eq!(point_position(&point, PointRef::End), None);
        assert_eq!(point_position(&point, PointRef::Center), None);

        let ln = line(0.0, 0.0, 3.0, 4.0);
        assert_eq!(point_position(&ln, PointRef::Start), Some(Vec2::ZERO));
        assert_eq!(
            point_position(&ln, PointRef::End),
            Some(Vec2::new(3.0, 4.0))
        );
        assert_eq!(point_position(&ln, PointRef::Center), None);

        let circle = Entity::Circle {
            center: Vec2::new(1.0, 1.0),
            radius: 2.0,
        };
        assert_eq!(
            point_position(&circle, PointRef::Center),
            Some(Vec2::new(1.0, 1.0))
        );
        assert_eq!(point_position(&circle, PointRef::Start), None);
        assert_eq!(point_position(&circle, PointRef::End), None);

        // Arc endpoints are derived from centre/radius/angles.
        let arc = Entity::Arc {
            center: Vec2::new(1.0, 2.0),
            radius: 3.0,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        };
        let start = point_position(&arc, PointRef::Start).expect("arc start");
        let end = point_position(&arc, PointRef::End).expect("arc end");
        assert!((start - Vec2::new(4.0, 2.0)).length() < 1e-12);
        assert!((end - Vec2::new(1.0, 5.0)).length() < 1e-12);
        assert_eq!(
            point_position(&arc, PointRef::Center),
            Some(Vec2::new(1.0, 2.0))
        );
    }

    #[test]
    fn residuals_match_definitions() {
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 1.0, 3.0, 5.0)); // 0: slanted line
        sketch.push(Entity::Circle {
            center: Vec2::new(3.0, 5.0),
            radius: 2.0,
        }); // 1

        let coincident = Constraint::Coincident {
            entity_a: 0,
            point_a: PointRef::End,
            entity_b: 1,
            point_b: PointRef::Center,
        };
        assert_eq!(coincident.residual(&sketch).expect("ok"), vec![0.0, 0.0]);

        let horizontal = Constraint::Horizontal(0);
        assert_eq!(horizontal.residual(&sketch).expect("ok"), vec![4.0]);
        let vertical = Constraint::Vertical(0);
        assert_eq!(vertical.residual(&sketch).expect("ok"), vec![3.0]);

        let distance = Constraint::Distance {
            entity_a: 0,
            point_a: PointRef::Start,
            entity_b: 0,
            point_b: PointRef::End,
            value: 4.0,
        };
        // hypot(3, 4) - 4 = 1
        assert_eq!(distance.residual(&sketch).expect("ok"), vec![1.0]);

        let radius = Constraint::Radius {
            entity: 1,
            value: 2.5,
        };
        assert_eq!(radius.residual(&sketch).expect("ok"), vec![-0.5]);
    }

    #[test]
    fn invalid_constraints_are_errors_not_panics() {
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 1.0, 0.0)); // 0 line
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 1.0,
        }); // 1 circle

        let line_center = Constraint::Coincident {
            entity_a: 0,
            point_a: PointRef::Center,
            entity_b: 1,
            point_b: PointRef::Center,
        };
        assert!(matches!(
            line_center.validate(&sketch),
            Err(SolveError::InvalidPointRef {
                entity: 0,
                point_ref: PointRef::Center
            })
        ));

        let circle_start = Constraint::Distance {
            entity_a: 1,
            point_a: PointRef::Start,
            entity_b: 0,
            point_b: PointRef::Start,
            value: 1.0,
        };
        assert!(matches!(
            circle_start.validate(&sketch),
            Err(SolveError::InvalidPointRef {
                entity: 1,
                point_ref: PointRef::Start
            })
        ));

        assert!(matches!(
            Constraint::Horizontal(1).validate(&sketch),
            Err(SolveError::InvalidEntityKind { entity: 1, .. })
        ));
        assert!(matches!(
            Constraint::Radius {
                entity: 0,
                value: 1.0
            }
            .validate(&sketch),
            Err(SolveError::InvalidEntityKind { entity: 0, .. })
        ));
        assert!(matches!(
            Constraint::Vertical(42).validate(&sketch),
            Err(SolveError::DanglingEntity { entity: 42 })
        ));
    }
}
