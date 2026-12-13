//! Plumb sketch: 2D entities, constraints, the LM solver and the feature tree.
//!
//! Phase 7 (this slice) adds the entity parameterisation, the constraint
//! model and residuals ([`constraints`]), and the Levenberg-Marquardt
//! solver with Jacobian-rank DOF analysis ([`solver`]). Angle constraints
//! and sketch regeneration are still to come.
//!
//! Line endpoint helpers [`trim_line_to`] / [`extend_line_to`] perform
//! the geometric part of UI-level trim/extend edits on line entities
//! only; picking the target point (and any re-coinciding of endpoints
//! with neighbouring geometry) remains the caller's job.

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
use std::fmt;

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

/// Errors returned by [`trim_line_to`] and [`extend_line_to`]. On any
/// error the sketch is left unchanged.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TrimExtendError {
    /// `line_idx` does not exist in the sketch.
    DanglingEntity {
        /// The offending entity index.
        entity: usize,
    },
    /// The referenced entity is not of the kind the helper needs
    /// (line helpers need a line; arc helpers need an arc).
    InvalidEntityKind {
        /// The offending entity index.
        entity: usize,
    },
    /// The operation would produce a zero-length line: `new_end`
    /// coincides with the line's start, the projection of the target
    /// onto the line lands on its start, or (for [`extend_line_to`])
    /// the source line is already zero-length and has no direction
    /// to project onto.
    Degenerate {
        /// The line entity that would become/stay zero-length.
        entity: usize,
    },
    /// The new endpoint/target (or, for [`extend_line_to`], an
    /// existing line endpoint) is not finite.
    NonFinite {
        /// The line entity involved.
        entity: usize,
    },
}

impl fmt::Display for TrimExtendError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::DanglingEntity { entity } => {
                write!(f, "trim/extend references missing entity {entity}")
            }
            Self::InvalidEntityKind { entity } => {
                write!(
                    f,
                    "entity {entity} is not a line and cannot be trimmed/extended"
                )
            }
            Self::Degenerate { entity } => {
                write!(f, "trim/extend of entity {entity} would be degenerate")
            }
            Self::NonFinite { entity } => {
                write!(f, "trim/extend of entity {entity} has a non-finite point")
            }
        }
    }
}

impl std::error::Error for TrimExtendError {}

/// Move the `end` endpoint of the line at `line_idx` to `new_end`
/// (the geometric core of a trim edit; the start is untouched).
///
/// `new_end` is used exactly as given: it is *not* projected onto the
/// line and not clamped to the segment, so passing a point on the
/// line shortens it along its direction while passing any other
/// point re-aims the endpoint — choosing the on-line point (e.g. an
/// intersection picked in the UI) is the caller's job. No other
/// entity is adjusted, so endpoints coincident with this line's end
/// are not carried along.
///
/// # Errors
/// Returns [`TrimExtendError::DanglingEntity`] if `line_idx` is out of
/// range, [`TrimExtendError::InvalidEntityKind`] if it is not a line,
/// [`TrimExtendError::NonFinite`] if `new_end` (or the line's start)
/// is not finite, and [`TrimExtendError::Degenerate`] if `new_end`
/// coincides with the start. The sketch is unchanged on error.
pub fn trim_line_to(
    sketch: &mut Sketch,
    line_idx: usize,
    new_end: Vec2,
) -> Result<(), TrimExtendError> {
    let entity = sketch
        .entities
        .get_mut(line_idx)
        .ok_or(TrimExtendError::DanglingEntity { entity: line_idx })?;
    let Entity::Line { start, end } = entity else {
        return Err(TrimExtendError::InvalidEntityKind { entity: line_idx });
    };
    if !new_end.is_finite() || !start.is_finite() {
        return Err(TrimExtendError::NonFinite { entity: line_idx });
    }
    if new_end == *start {
        return Err(TrimExtendError::Degenerate { entity: line_idx });
    }
    *end = new_end;
    Ok(())
}

/// Extend (or otherwise reposition) the line at `line_idx` by
/// projecting `target` onto the line's direction and setting its
/// `end` to that projection: with `dir = end - start`, the new end
/// is `start + dir * ((target - start) . dir / |dir|^2)`. The start
/// and the line's direction are preserved; only the length along
/// the direction changes. This is a pure projection — the result
/// may be shorter than the current line, or lie on the opposite side
/// of `start`, if the projection of `target` does; the caller picks
/// a target projecting to the intended point. UI-level extend
/// semantics (casting to a neighbouring entity, carrying coincident
/// endpoints along) are the caller's job.
///
/// # Errors
/// Returns [`TrimExtendError::DanglingEntity`] if `line_idx` is out of
/// range, [`TrimExtendError::InvalidEntityKind`] if it is not a line,
/// [`TrimExtendError::NonFinite`] if `target` or a line endpoint is
/// not finite, and [`TrimExtendError::Degenerate`] if the current
/// line is zero-length (no direction to project onto) or the
/// projection lands exactly on `start`. The sketch is unchanged on
/// error.
pub fn extend_line_to(
    sketch: &mut Sketch,
    line_idx: usize,
    target: Vec2,
) -> Result<(), TrimExtendError> {
    let entity = sketch
        .entities
        .get_mut(line_idx)
        .ok_or(TrimExtendError::DanglingEntity { entity: line_idx })?;
    let Entity::Line { start, end } = entity else {
        return Err(TrimExtendError::InvalidEntityKind { entity: line_idx });
    };
    if !target.is_finite() || !start.is_finite() || !end.is_finite() {
        return Err(TrimExtendError::NonFinite { entity: line_idx });
    }
    let dir = *end - *start;
    let len_sq = dir.length_squared();
    if len_sq <= 0.0 || !len_sq.is_finite() {
        return Err(TrimExtendError::Degenerate { entity: line_idx });
    }
    let projected = *start + dir * ((target - *start).dot(dir) / len_sq);
    if !projected.is_finite() {
        return Err(TrimExtendError::NonFinite { entity: line_idx });
    }
    if projected == *start {
        return Err(TrimExtendError::Degenerate { entity: line_idx });
    }
    *end = projected;
    Ok(())
}

/// Set the start angle of the arc at `arc_idx` to `angle` (the
/// geometric core of an arc trim edit; the end is untouched).
///
/// Angles are used exactly as given (radians, directed sweep
/// `end_angle - start_angle` as stored): the resulting sweep must be
/// non-zero. No other entity is adjusted, so endpoints coincident
/// with this arc's start are not carried along.
///
/// # Errors
/// [`TrimExtendError::DanglingEntity`] if `arc_idx` is out of range,
/// [`TrimExtendError::InvalidEntityKind`] if it is not an arc,
/// [`TrimExtendError::NonFinite`] if `angle` or the arc centre is not
/// finite, and [`TrimExtendError::Degenerate`] if the resulting sweep
/// is zero. The sketch is unchanged on error.
pub fn trim_arc_start_to(
    sketch: &mut Sketch,
    arc_idx: usize,
    angle: f64,
) -> Result<(), TrimExtendError> {
    let entity = sketch
        .entities
        .get_mut(arc_idx)
        .ok_or(TrimExtendError::DanglingEntity { entity: arc_idx })?;
    let Entity::Arc {
        center,
        start_angle,
        end_angle,
        ..
    } = entity
    else {
        return Err(TrimExtendError::InvalidEntityKind { entity: arc_idx });
    };
    if !angle.is_finite() || !center.is_finite() || !end_angle.is_finite() {
        return Err(TrimExtendError::NonFinite { entity: arc_idx });
    }
    if *end_angle - angle == 0.0 {
        return Err(TrimExtendError::Degenerate { entity: arc_idx });
    }
    *start_angle = angle;
    Ok(())
}

/// Set the end angle of the arc at `arc_idx` to `angle`; the start is
/// untouched. See [`trim_arc_start_to`] for semantics and errors.
pub fn trim_arc_end_to(
    sketch: &mut Sketch,
    arc_idx: usize,
    angle: f64,
) -> Result<(), TrimExtendError> {
    let entity = sketch
        .entities
        .get_mut(arc_idx)
        .ok_or(TrimExtendError::DanglingEntity { entity: arc_idx })?;
    let Entity::Arc {
        center,
        start_angle,
        end_angle,
        ..
    } = entity
    else {
        return Err(TrimExtendError::InvalidEntityKind { entity: arc_idx });
    };
    if !angle.is_finite() || !center.is_finite() || !start_angle.is_finite() {
        return Err(TrimExtendError::NonFinite { entity: arc_idx });
    }
    if angle - *start_angle == 0.0 {
        return Err(TrimExtendError::Degenerate { entity: arc_idx });
    }
    *end_angle = angle;
    Ok(())
}

/// Extend/trim the arc at `arc_idx` so its end lies at the angle of
/// `target` seen from the arc centre (`atan2` principal value, used
/// exactly as given — the caller picks the representative closest to
/// the intended sweep). The start is untouched.
///
/// # Errors
/// As [`trim_arc_start_to`], plus
/// [`TrimExtendError::Degenerate`] if `target` coincides with the
/// centre (no angle) or the resulting sweep is zero.
pub fn extend_arc_end_to(
    sketch: &mut Sketch,
    arc_idx: usize,
    target: Vec2,
) -> Result<(), TrimExtendError> {
    let entity = sketch
        .entities
        .get_mut(arc_idx)
        .ok_or(TrimExtendError::DanglingEntity { entity: arc_idx })?;
    let Entity::Arc {
        center,
        start_angle,
        end_angle,
        ..
    } = entity
    else {
        return Err(TrimExtendError::InvalidEntityKind { entity: arc_idx });
    };
    if !target.is_finite() || !center.is_finite() || !start_angle.is_finite() {
        return Err(TrimExtendError::NonFinite { entity: arc_idx });
    }
    let rel = target - *center;
    if rel.length_squared() == 0.0 {
        return Err(TrimExtendError::Degenerate { entity: arc_idx });
    }
    let angle = rel.y.atan2(rel.x);
    if angle - *start_angle == 0.0 {
        return Err(TrimExtendError::Degenerate { entity: arc_idx });
    }
    *end_angle = angle;
    Ok(())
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

    fn line_entity(start: Vec2, end: Vec2) -> Entity {
        Entity::Line { start, end }
    }

    #[test]
    fn trim_line_to_moves_end_and_rejects_degenerate() {
        let mut sketch = Sketch::new();
        sketch.push(line_entity(Vec2::new(0.0, 0.0), Vec2::new(4.0, 0.0)));
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 1.0,
        });

        trim_line_to(&mut sketch, 0, Vec2::new(2.0, 0.0)).expect("trim along line");
        assert_eq!(
            sketch.entities[0],
            line_entity(Vec2::new(0.0, 0.0), Vec2::new(2.0, 0.0))
        );
        // The endpoint is used exactly as given (no projection).
        trim_line_to(&mut sketch, 0, Vec2::new(3.0, 1.0)).expect("trim re-aims end");
        assert_eq!(
            sketch.entities[0],
            line_entity(Vec2::new(0.0, 0.0), Vec2::new(3.0, 1.0))
        );

        // Degenerate, non-finite, wrong-kind and dangling errors all
        // leave the sketch unchanged.
        let before = sketch.entities.clone();
        assert_eq!(
            trim_line_to(&mut sketch, 0, Vec2::new(0.0, 0.0)),
            Err(TrimExtendError::Degenerate { entity: 0 })
        );
        assert_eq!(
            trim_line_to(&mut sketch, 0, Vec2::new(f64::NAN, 0.0)),
            Err(TrimExtendError::NonFinite { entity: 0 })
        );
        assert_eq!(
            trim_line_to(&mut sketch, 1, Vec2::new(2.0, 0.0)),
            Err(TrimExtendError::InvalidEntityKind { entity: 1 })
        );
        assert_eq!(
            trim_line_to(&mut sketch, 99, Vec2::new(2.0, 0.0)),
            Err(TrimExtendError::DanglingEntity { entity: 99 })
        );
        assert_eq!(sketch.entities, before);
    }

    #[test]
    fn extend_line_to_projects_target_onto_direction() {
        const COORD_TOL: f64 = 1e-12; // numeric-const: projected endpoint must match the exact projection
        let mut sketch = Sketch::new();
        sketch.push(line_entity(Vec2::new(0.0, 0.0), Vec2::new(2.0, 0.0))); // east
        sketch.push(line_entity(Vec2::new(1.0, 1.0), Vec2::new(2.0, 2.0))); // diagonal y = x, shifted
        sketch.push(line_entity(Vec2::new(1.0, 1.0), Vec2::new(1.0, 1.0))); // zero-length
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 1.0,
        });

        // Off-axis target projects onto the east line at (5, 0).
        extend_line_to(&mut sketch, 0, Vec2::new(5.0, 3.0)).expect("extend east");
        assert_eq!(
            sketch.entities[0],
            line_entity(Vec2::new(0.0, 0.0), Vec2::new(5.0, 0.0))
        );
        // Diagonal: target (5, 1) projects to (3, 3) on the line
        // through (1, 1) with direction (1, 1).
        extend_line_to(&mut sketch, 1, Vec2::new(5.0, 1.0)).expect("extend diagonal");
        let Entity::Line { start, end } = sketch.entities[1] else {
            panic!("expected line");
        };
        assert_eq!(start, Vec2::new(1.0, 1.0));
        assert!(
            (end - Vec2::new(3.0, 3.0)).length() < COORD_TOL,
            "projected end {end:?}"
        );

        // Zero-length source line has no direction to project onto.
        let before = sketch.entities.clone();
        assert_eq!(
            extend_line_to(&mut sketch, 2, Vec2::new(5.0, 5.0)),
            Err(TrimExtendError::Degenerate { entity: 2 })
        );
        // Projection of (0, 4) onto the east line lands on its start.
        assert_eq!(
            extend_line_to(&mut sketch, 0, Vec2::new(0.0, 4.0)),
            Err(TrimExtendError::Degenerate { entity: 0 })
        );
        assert_eq!(
            extend_line_to(&mut sketch, 0, Vec2::new(f64::INFINITY, 0.0)),
            Err(TrimExtendError::NonFinite { entity: 0 })
        );
        assert_eq!(
            extend_line_to(&mut sketch, 3, Vec2::new(5.0, 0.0)),
            Err(TrimExtendError::InvalidEntityKind { entity: 3 })
        );
        assert_eq!(
            extend_line_to(&mut sketch, 99, Vec2::new(5.0, 0.0)),
            Err(TrimExtendError::DanglingEntity { entity: 99 })
        );
        assert_eq!(sketch.entities, before);
        for error in [
            TrimExtendError::DanglingEntity { entity: 0 },
            TrimExtendError::InvalidEntityKind { entity: 0 },
            TrimExtendError::Degenerate { entity: 0 },
            TrimExtendError::NonFinite { entity: 0 },
        ] {
            assert!(!format!("{error}").is_empty());
        }
    }

    fn arc_entity(center: Vec2, radius: f64, start: f64, end: f64) -> Entity {
        Entity::Arc {
            center,
            radius,
            start_angle: start,
            end_angle: end,
        }
    }

    #[test]
    fn trim_arc_angles_move_and_reject_degenerate() {
        let mut sketch = Sketch::new();
        sketch.push(arc_entity(Vec2::new(1.0, 1.0), 2.0, 0.0, 1.5));
        sketch.push(line_entity(Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0)));
        trim_arc_start_to(&mut sketch, 0, 0.25).expect("trim start");
        trim_arc_end_to(&mut sketch, 0, 2.0).expect("trim end");
        let Entity::Arc {
            start_angle,
            end_angle,
            ..
        } = sketch.entities[0]
        else {
            panic!("arc expected");
        };
        assert_eq!((start_angle, end_angle), (0.25, 2.0));
        // Zero sweep, centre target, wrong kind, dangling, non-finite:
        // all errors leave the sketch unchanged.
        let before = sketch.entities.clone();
        assert_eq!(
            trim_arc_end_to(&mut sketch, 0, 0.25),
            Err(TrimExtendError::Degenerate { entity: 0 })
        );
        assert_eq!(
            extend_arc_end_to(&mut sketch, 0, Vec2::new(1.0, 1.0)),
            Err(TrimExtendError::Degenerate { entity: 0 })
        );
        assert_eq!(
            trim_arc_start_to(&mut sketch, 1, 0.0),
            Err(TrimExtendError::InvalidEntityKind { entity: 1 })
        );
        assert_eq!(
            trim_arc_end_to(&mut sketch, 9, 0.0),
            Err(TrimExtendError::DanglingEntity { entity: 9 })
        );
        assert_eq!(
            extend_arc_end_to(&mut sketch, 0, Vec2::new(f64::NAN, 0.0)),
            Err(TrimExtendError::NonFinite { entity: 0 })
        );
        assert_eq!(sketch.entities, before);
    }

    #[test]
    fn extend_arc_end_to_point_angle() {
        let mut sketch = Sketch::new();
        sketch.push(arc_entity(Vec2::ZERO, 3.0, 0.0, 0.5));
        extend_arc_end_to(&mut sketch, 0, Vec2::new(0.0, 3.0)).expect("extend to +y");
        let Entity::Arc { end_angle, .. } = sketch.entities[0] else {
            panic!("arc expected");
        };
        assert!((end_angle - std::f64::consts::FRAC_PI_2).abs() < 1e-12); // numeric-const: principal atan2 axis angle
    }
}
