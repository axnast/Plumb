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
//! [`Constraint::Vertical`], [`Constraint::Distance`],
//! [`Constraint::DistanceX`], [`Constraint::DistanceY`],
//! [`Constraint::Radius`], [`Constraint::Angle`],
//! [`Constraint::Parallel`], [`Constraint::Perpendicular`],
//! [`Constraint::Equal`], [`Constraint::PointOnObject`] and
//! [`Constraint::Symmetric`] are invariant under a
//! global translation of the sketch. Without an absolute anchor, a fully
//! shaped sketch therefore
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

/// Wrap an angle in radians to `(-pi, pi]`.
fn wrap_to_pi(angle: f64) -> f64 {
    // `(pi - angle) mod 2pi` maps the branch cut to `+pi` rather than
    // `-pi`, giving the half-open interval `(-pi, pi]`.
    std::f64::consts::PI - (std::f64::consts::PI - angle).rem_euclid(std::f64::consts::TAU)
}

/// Normalize an angle in degrees to `(-180, 180]` (so `-180` maps to
/// `180`). Non-finite input is returned unchanged.
///
/// This is a helper for callers constructing an [`Constraint::Angle`]:
/// [`Constraint::validate`] *rejects* a stored target outside
/// `[-180, 180]` with [`SolveError::InvalidValue`] rather than silently
/// rewriting it (validation takes `&self`), so normalize first — e.g.
/// `270.0` becomes `-90.0` — or use [`Constraint::normalized`].
#[must_use]
pub fn normalize_angle_degrees(degrees: f64) -> f64 {
    if !degrees.is_finite() {
        return degrees;
    }
    let mut normalized = degrees % 360.0; // numeric-const: full turn in degrees
    if normalized <= -180.0 {
        // numeric-const: half turn in degrees; branch cut endpoint
        normalized += 360.0; // numeric-const: full turn in degrees
    } else if normalized > 180.0 {
        // numeric-const: half turn in degrees; branch cut endpoint
        normalized -= 360.0; // numeric-const: full turn in degrees
    }
    normalized
}

/// Endpoints of a line entity, or `None` for any other kind.
fn line_endpoints(entity: &Entity) -> Option<(Vec2, Vec2)> {
    match *entity {
        Entity::Line { start, end } => Some((start, end)),
        _ => None,
    }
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

/// Mirror axis for [`Constraint::Symmetric`]: the line or centre point
/// across which the two constrained points must be mirror images.
/// See the variant docs for the exact residuals.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SymmetricAxis {
    /// Mirror across the infinite line through the referenced line
    /// entity (not clamped to the segment). The entity must be a line
    /// (see [`Constraint::validate`]).
    Line(usize),
    /// Mirror across (point symmetry about) the referenced entity's
    /// unique point: a `Point` entity itself, or the centre of a
    /// `Circle`/`Arc` entity. A `Line` entity has two endpoints and
    /// no stored [`PointRef`] to choose between them, so it is
    /// rejected by validation as a point axis.
    Point(usize),
}

/// A sketch constraint. See [`Constraint::residual`] for the residual each
/// variant contributes to the solver.
///
/// Entity indices refer to positions in [`Sketch::entities`].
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
    /// Signed horizontal distance between two referenced points:
    /// `b.x - a.x` equals `value`. Residual: `(b.x - a.x) - value`.
    /// Unlike [`Constraint::Distance`], `value` is signed (any finite
    /// value is accepted), so `b` may lie to the left of `a`.
    DistanceX {
        /// First point: entity plus which-point selector.
        a: (usize, PointRef),
        /// Second point: entity plus which-point selector.
        b: (usize, PointRef),
        /// Signed target `b.x - a.x`.
        value: f64,
    },
    /// Signed vertical distance between two referenced points:
    /// `b.y - a.y` equals `value`. Residual: `(b.y - a.y) - value`.
    /// Unlike [`Constraint::Distance`], `value` is signed (any finite
    /// value is accepted), so `b` may lie below `a`.
    DistanceY {
        /// First point: entity plus which-point selector.
        a: (usize, PointRef),
        /// Second point: entity plus which-point selector.
        b: (usize, PointRef),
        /// Signed target `b.y - a.y`.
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
    /// Signed smallest angle from line `entity_a`'s direction
    /// (`start -> end`) to line `entity_b`'s direction, in degrees.
    /// Residual (in radians):
    /// `wrap_to_pi(atan2(cross(a, b), dot(a, b)) - degrees.to_radians())`,
    /// wrapped to `(-pi, pi]`. Positive is counterclockwise from A to B.
    /// Both entities must be lines and `degrees` must be finite with
    /// `|degrees| <= 180` (see [`Constraint::validate`]);
    /// [`normalize_angle_degrees`] maps any finite target into
    /// `(-180, 180]` for callers holding e.g. `270`.
    Angle {
        /// First line (direction `start -> end`).
        entity_a: usize,
        /// Second line (direction `start -> end`).
        entity_b: usize,
        /// Target signed angle from A to B, in degrees.
        degrees: f64,
    },
    /// Lines `a` and `b` are parallel (directions `start -> end`).
    /// Residual: `cross(dir_a, dir_b) / (|dir_a| * |dir_b|)`, i.e. the
    /// z-component of the cross product of the unit directions
    /// (`sin` of the angle from A to B). Both entities must be lines
    /// (see [`Constraint::validate`]), as for [`Constraint::Angle`].
    Parallel {
        /// First line (direction `start -> end`).
        a: usize,
        /// Second line (direction `start -> end`).
        b: usize,
    },
    /// Lines `a` and `b` are perpendicular (directions `start -> end`).
    /// Residual: `dot(dir_a, dir_b) / (|dir_a| * |dir_b|)`, i.e. the
    /// dot product of the unit directions (`cos` of the angle from A
    /// to B). Both entities must be lines (see
    /// [`Constraint::validate`]), as for [`Constraint::Angle`].
    Perpendicular {
        /// First line (direction `start -> end`).
        a: usize,
        /// Second line (direction `start -> end`).
        b: usize,
    },
    /// The measured size of `a` equals that of `b`: line length for
    /// two lines, radius for two circles, or radius for two arcs.
    /// Residual: `size(a) - size(b)`. The two entities must be of the
    /// same kind (line/line, circle/circle or arc/arc); mixed kinds
    /// (e.g. a line and a circle) and `Point` entities are rejected by
    /// [`Constraint::validate`] — there is no line-length/circle-radius
    /// comparison.
    Equal {
        /// First entity.
        a: usize,
        /// Second entity, of the same kind as `a`.
        b: usize,
    },
    /// The referenced point lies on `object`. The point side mirrors
    /// [`Constraint::Coincident`] / [`Constraint::Fix`]: `entity` plus
    /// a which-point selector `point` (a `Point` entity itself, a line
    /// endpoint, a circle/arc centre, or an arc endpoint — any valid
    /// [`PointRef`] for the entity, see the module table).
    /// `object` must be a line, circle or arc; a `Point` object (or
    /// any other kind) is rejected by [`Constraint::validate`].
    ///
    /// Semantics per object kind:
    ///
    /// * Line: signed distance from the point to the *infinite* line
    ///   through the segment, `cross(unit_dir, p - a)` (z-component;
    ///   unit direction `start -> end`, `a` is `start`). The point
    ///   may lie on the line's extension beyond the segment; it is
    ///   not clamped to the segment. A zero-length line has no
    ///   direction: the residual is then `NaN`, as for
    ///   [`Constraint::Parallel`].
    /// * Circle: `|p - centre| - radius`.
    /// * Arc: as for a circle — the *full* circle, not clamped to
    ///   the arc's angular range (`start_angle`/`end_angle` do not
    ///   enter the residual or its Jacobian).
    PointOnObject {
        /// Entity holding the constrained point.
        entity: usize,
        /// Which point of `entity` (see [`PointRef`]).
        point: PointRef,
        /// Line, circle or arc the point must lie on.
        object: usize,
    },
    /// Points `a` and `b` are mirror images across `axis`. The point
    /// side mirrors [`Constraint::Coincident`] / [`Constraint::Fix`]:
    /// each of `a` and `b` is an entity index plus a which-point
    /// selector (a `Point` entity itself, a line endpoint, a
    /// circle/arc centre, or an arc endpoint — any valid [`PointRef`]
    /// for the entity, see the module table), validated via
    /// `check_point` exactly as for `Coincident`.
    ///
    /// Semantics per axis (both residuals are 2-vectors):
    ///
    /// * [`SymmetricAxis::Line`]: with `m` the reflection of `a`
    ///   across the infinite line through the axis line entity
    ///   (unclamped to the segment; see [`Constraint::PointOnObject`]
    ///   for the same infinite-line convention), the residual is
    ///   `(m.x - b.x, m.y - b.y)`. A zero-length axis line has no
    ///   direction: both residuals are then `NaN`, as for
    ///   [`Constraint::PointOnObject`] on a zero-length line, and its
    ///   Jacobian rows are empty.
    /// * [`SymmetricAxis::Point`]: with `c` the axis entity's unique
    ///   point (see [`SymmetricAxis`]), the residual is
    ///   `(a.x + b.x - 2*c.x, a.y + b.y - 2*c.y)`, i.e. `b = 2c - a`
    ///   (the midpoint of `a` and `b` is `c`).
    Symmetric {
        /// First mirrored point: entity plus which-point selector.
        a: (usize, PointRef),
        /// Second mirrored point: entity plus which-point selector.
        b: (usize, PointRef),
        /// Line or centre point across which `a`/`b` mirror.
        axis: SymmetricAxis,
    },
}

impl Constraint {
    /// Number of scalar residuals this constraint contributes.
    #[must_use]
    pub fn residual_count(&self) -> usize {
        match self {
            Self::Coincident { .. } | Self::Fix { .. } | Self::Symmetric { .. } => 2,
            Self::Horizontal(_)
            | Self::Vertical(_)
            | Self::Distance { .. }
            | Self::DistanceX { .. }
            | Self::DistanceY { .. }
            | Self::Radius { .. }
            | Self::Angle { .. }
            | Self::Parallel { .. }
            | Self::Perpendicular { .. }
            | Self::Equal { .. }
            | Self::PointOnObject { .. } => 1,
        }
    }

    /// A copy of this constraint with an [`Constraint::Angle`] target
    /// normalized to `(-180, 180]` degrees (see
    /// [`normalize_angle_degrees`]); other variants are returned as-is.
    /// E.g. an angle target of `270` degrees becomes `-90`.
    #[must_use]
    pub fn normalized(&self) -> Self {
        match *self {
            Self::Angle {
                entity_a,
                entity_b,
                degrees,
            } => Self::Angle {
                entity_a,
                entity_b,
                degrees: normalize_angle_degrees(degrees),
            },
            other => other,
        }
    }

    /// Check that every entity index exists, every [`PointRef`] is valid
    /// for its entity kind, the entity kind suits the constraint (e.g.
    /// horizontal/vertical/angle/parallel/perpendicular need a line,
    /// radius needs a circle or arc, equal needs two entities of the
    /// same kind: line/line, circle/circle or arc/arc, point-on-object
    /// needs a line, circle or arc as its object, symmetric needs a
    /// line axis / a point-entity-or-centre point axis), and dimensional
    /// values are sane (finite; distance `>= 0`; signed distance-x/y
    /// finite with any sign; radius `> 0`; angle `|degrees| <= 180`).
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
            Self::DistanceX { a, b, value } => {
                // Mirrors `Distance` point validation; only the value
                // check differs: signed offsets may be negative, so
                // only finiteness is required.
                check_point(sketch, a.0, a.1)?;
                check_point(sketch, b.0, b.1)?;
                if !value.is_finite() {
                    return Err(SolveError::InvalidValue {
                        entity: a.0,
                        constraint: "distance-x",
                        value,
                    });
                }
            }
            Self::DistanceY { a, b, value } => {
                check_point(sketch, a.0, a.1)?;
                check_point(sketch, b.0, b.1)?;
                if !value.is_finite() {
                    return Err(SolveError::InvalidValue {
                        entity: a.0,
                        constraint: "distance-y",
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
            Self::Angle {
                entity_a,
                entity_b,
                degrees,
            } => {
                check_line(sketch, entity_a, "angle")?;
                check_line(sketch, entity_b, "angle")?;
                if !degrees.is_finite() || degrees.abs() > 180.0 {
                    // numeric-const: half turn in degrees; stored targets
                    // outside [-180, 180] are rejected, not rewritten --
                    // use `normalize_angle_degrees`/`normalized` first.
                    return Err(SolveError::InvalidValue {
                        entity: entity_a,
                        constraint: "angle",
                        value: degrees,
                    });
                }
            }
            Self::Parallel { a, b } => {
                check_line(sketch, a, "parallel")?;
                check_line(sketch, b, "parallel")?;
            }
            Self::Perpendicular { a, b } => {
                check_line(sketch, a, "perpendicular")?;
                check_line(sketch, b, "perpendicular")?;
            }
            Self::Equal { a, b } => {
                let kind_a = check_entity(sketch, a)?;
                let kind_b = check_entity(sketch, b)?;
                // Only same-kind pairs compare: line lengths, circle
                // radii or arc radii. A mixed pair (line/circle,
                // circle/arc, ...) or a point has no common size, so
                // it is rejected rather than compared across kinds.
                let same_kind = matches!(
                    (kind_a, kind_b),
                    (Entity::Line { .. }, Entity::Line { .. })
                        | (Entity::Circle { .. }, Entity::Circle { .. })
                        | (Entity::Arc { .. }, Entity::Arc { .. })
                );
                if !same_kind {
                    // Report the point entity if either is a point,
                    // otherwise the second entity mismatching the first.
                    let entity = if matches!(kind_a, Entity::Point(_)) {
                        a
                    } else {
                        b
                    };
                    return Err(SolveError::InvalidEntityKind {
                        entity,
                        constraint: "equal",
                    });
                }
            }
            Self::PointOnObject {
                entity,
                point,
                object,
            } => {
                check_point(sketch, entity, point)?;
                let kind = check_entity(sketch, object)?;
                if !matches!(
                    kind,
                    Entity::Line { .. } | Entity::Circle { .. } | Entity::Arc { .. }
                ) {
                    return Err(SolveError::InvalidEntityKind {
                        entity: object,
                        constraint: "point-on-object",
                    });
                }
            }
            Self::Symmetric { a, b, axis } => {
                check_point(sketch, a.0, a.1)?;
                check_point(sketch, b.0, b.1)?;
                match axis {
                    SymmetricAxis::Line(entity) => {
                        check_line(sketch, entity, "symmetric")?;
                    }
                    SymmetricAxis::Point(entity) => {
                        let kind = check_entity(sketch, entity)?;
                        if symmetric_axis_point_ref(kind).is_none() {
                            return Err(SolveError::InvalidEntityKind {
                                entity,
                                constraint: "symmetric",
                            });
                        }
                    }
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
            Self::DistanceX { a, b, value } => {
                let pa = referenced_point(sketch, a.0, a.1);
                let pb = referenced_point(sketch, b.0, b.1);
                Ok(match (pa, pb) {
                    (Some(pa), Some(pb)) => vec![pb.x - pa.x - value],
                    _ => Vec::new(),
                })
            }
            Self::DistanceY { a, b, value } => {
                let pa = referenced_point(sketch, a.0, a.1);
                let pb = referenced_point(sketch, b.0, b.1);
                Ok(match (pa, pb) {
                    (Some(pa), Some(pb)) => vec![pb.y - pa.y - value],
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
            Self::Angle {
                entity_a,
                entity_b,
                degrees,
            } => {
                let a = sketch
                    .entities
                    .get(entity_a)
                    .and_then(line_endpoints)
                    .map(|(start, end)| end - start);
                let b = sketch
                    .entities
                    .get(entity_b)
                    .and_then(line_endpoints)
                    .map(|(start, end)| end - start);
                Ok(match (a, b) {
                    // Signed smallest angle from A to B. A zero-length
                    // line has no direction; `atan2(0, 0)` yields 0
                    // there, matching the zero analytic Jacobian row
                    // (and the ~0 central-difference estimate).
                    (Some(a), Some(b)) => {
                        let signed = a.cross(b).atan2(a.dot(b));
                        let target = normalize_angle_degrees(degrees).to_radians();
                        vec![wrap_to_pi(signed - target)]
                    }
                    _ => vec![f64::NAN],
                })
            }
            Self::Parallel { a, b } => {
                let dir_a = sketch
                    .entities
                    .get(a)
                    .and_then(line_endpoints)
                    .map(|(start, end)| end - start);
                let dir_b = sketch
                    .entities
                    .get(b)
                    .and_then(line_endpoints)
                    .map(|(start, end)| end - start);
                Ok(match (dir_a, dir_b) {
                    // Normalised cross product: `sin` of the angle from
                    // A to B. A zero-length line has no direction; the
                    // quotient is then NaN, matching the empty analytic
                    // Jacobian row (undefined derivative there).
                    (Some(dir_a), Some(dir_b)) => {
                        vec![dir_a.cross(dir_b) / (dir_a.length() * dir_b.length())]
                    }
                    _ => vec![f64::NAN],
                })
            }
            Self::Perpendicular { a, b } => {
                let dir_a = sketch
                    .entities
                    .get(a)
                    .and_then(line_endpoints)
                    .map(|(start, end)| end - start);
                let dir_b = sketch
                    .entities
                    .get(b)
                    .and_then(line_endpoints)
                    .map(|(start, end)| end - start);
                Ok(match (dir_a, dir_b) {
                    // Normalised dot product: `cos` of the angle from
                    // A to B. Zero-length lines give NaN, as above.
                    (Some(dir_a), Some(dir_b)) => {
                        vec![dir_a.dot(dir_b) / (dir_a.length() * dir_b.length())]
                    }
                    _ => vec![f64::NAN],
                })
            }
            Self::Equal { a, b } => Ok(vec![match (sketch.entities[a], sketch.entities[b]) {
                // Validation above guarantees same-kind pairs.
                (
                    Entity::Line {
                        start: s_a,
                        end: e_a,
                    },
                    Entity::Line {
                        start: s_b,
                        end: e_b,
                    },
                ) => (e_a - s_a).length() - (e_b - s_b).length(),
                (Entity::Circle { radius: r_a, .. }, Entity::Circle { radius: r_b, .. }) => {
                    r_a - r_b
                }
                (Entity::Arc { radius: r_a, .. }, Entity::Arc { radius: r_b, .. }) => r_a - r_b,
                _ => f64::NAN,
            }]),
            Self::PointOnObject {
                entity,
                point,
                object,
            } => {
                let p = referenced_point(sketch, entity, point);
                Ok(match (p, sketch.entities[object]) {
                    // Infinite line: signed distance along the unit
                    // normal, unclamped to the segment. A zero-length
                    // line divides by zero here (NaN), as for
                    // `Parallel`; its Jacobian row is empty.
                    (Some(p), Entity::Line { start, end }) => {
                        let dir = end - start;
                        vec![(dir.cross(p - start) / dir.length())]
                    }
                    // Circle, and arc as its full circle (no angular
                    // clamping; see the variant docs).
                    (Some(p), Entity::Circle { center, radius })
                    | (Some(p), Entity::Arc { center, radius, .. }) => {
                        vec![p.distance(center) - radius]
                    }
                    _ => vec![f64::NAN],
                })
            }
            Self::Symmetric { a, b, axis } => {
                let pa = referenced_point(sketch, a.0, a.1);
                let pb = referenced_point(sketch, b.0, b.1);
                Ok(match (pa, pb, axis) {
                    // Reflection of `a` across the infinite axis line,
                    // minus `b`. A zero-length axis line has no
                    // direction: NaN, as for `PointOnObject` above.
                    (Some(pa), Some(pb), SymmetricAxis::Line(entity)) => {
                        match sketch.entities[entity] {
                            Entity::Line { start, end } => {
                                match reflect_across_line(pa, start, end) {
                                    Some(m) => vec![m.x - pb.x, m.y - pb.y],
                                    None => vec![f64::NAN, f64::NAN],
                                }
                            }
                            _ => vec![f64::NAN, f64::NAN],
                        }
                    }
                    // `a + b - 2c`: the midpoint of `a` and `b` is the
                    // axis entity's unique point `c`.
                    (Some(pa), Some(pb), SymmetricAxis::Point(entity)) => {
                        let c_ref = symmetric_axis_point_ref(&sketch.entities[entity]);
                        let c =
                            c_ref.and_then(|point_ref| referenced_point(sketch, entity, point_ref));
                        match c {
                            Some(c) => {
                                vec![pa.x + pb.x - 2.0 * c.x, pa.y + pb.y - 2.0 * c.y]
                            }
                            None => vec![f64::NAN, f64::NAN],
                        }
                    }
                    _ => vec![f64::NAN, f64::NAN],
                })
            }
        }
    }

    /// Analytic sparse Jacobian row `residual_index` of this constraint,
    /// evaluated at the flat parameter vector `params` (layout:
    /// [`Sketch::params`]; `params` may differ from `sketch`'s current
    /// entity values, which is how the solver evaluates rows at trial
    /// points -- entity kind/layout are taken from `sketch`, values
    /// from `params`).
    ///
    /// Returns sparse `(param_index, derivative)` pairs sorted by
    /// `param_index`, with duplicate indices merged (summed) and exact
    /// zeros dropped. Returns an empty row (all-zero derivative) when
    /// `residual_index` is out of range, a referenced entity/point is
    /// invalid, `params` has the wrong length, or the derivative is
    /// undefined at `params` -- a `Distance` between coincident points,
    /// a `PointOnObject` on a circle/arc whose centre coincides with
    /// the point, or a direction-based constraint (`Angle`, `Parallel`,
    /// `Perpendicular`, line `Equal`, line `PointOnObject`, line-axis
    /// `Symmetric`) involving
    /// a zero-length line (the same points at which a
    /// central-difference estimate also yields ~0). Callers
    /// that need validation errors should call
    /// [`Constraint::validate`] first, as the solver does.
    #[must_use]
    pub fn jacobian_row(
        &self,
        sketch: &Sketch,
        params: &[f64],
        residual_index: usize,
    ) -> Vec<(usize, f64)> {
        if residual_index >= self.residual_count() {
            return Vec::new();
        }
        match *self {
            Self::Coincident {
                entity_a,
                point_a,
                entity_b,
                point_b,
            } => {
                let a = point_value_and_derivs(sketch, params, entity_a, point_a);
                let b = point_value_and_derivs(sketch, params, entity_b, point_b);
                match (a, b) {
                    (Some((_, derivs_a)), Some((_, derivs_b))) => {
                        // Row 0 is the x-residual, row 1 the y-residual.
                        let (mut pairs, derivs_b_projected) = if residual_index == 0 {
                            (x_derivs(&derivs_a), x_derivs(&derivs_b))
                        } else {
                            (y_derivs(&derivs_a), y_derivs(&derivs_b))
                        };
                        pairs.extend(
                            derivs_b_projected
                                .into_iter()
                                .map(|(index, value)| (index, -value)),
                        );
                        sparse_merge(pairs)
                    }
                    _ => Vec::new(),
                }
            }
            Self::Horizontal(entity) => match entity_at_params(sketch, params, entity) {
                Some((Entity::Line { .. }, offset)) => {
                    sparse_merge(vec![(offset + 1, -1.0), (offset + 3, 1.0)])
                }
                _ => Vec::new(),
            },
            Self::Vertical(entity) => match entity_at_params(sketch, params, entity) {
                Some((Entity::Line { .. }, offset)) => {
                    sparse_merge(vec![(offset, -1.0), (offset + 2, 1.0)])
                }
                _ => Vec::new(),
            },
            Self::Distance {
                entity_a,
                point_a,
                entity_b,
                point_b,
                ..
            } => {
                let a = point_value_and_derivs(sketch, params, entity_a, point_a);
                let b = point_value_and_derivs(sketch, params, entity_b, point_b);
                match (a, b) {
                    (Some((pos_a, derivs_a)), Some((pos_b, derivs_b))) => {
                        let delta = pos_a - pos_b;
                        let len_sq = delta.length_squared();
                        if len_sq <= 0.0 || !len_sq.is_finite() {
                            return Vec::new();
                        }
                        let len = len_sq.sqrt();
                        let unit = Vec2::new(delta.x / len, delta.y / len);
                        let mut pairs = projected_derivs(&derivs_a, unit);
                        pairs.extend(
                            projected_derivs(&derivs_b, unit)
                                .into_iter()
                                .map(|(index, value)| (index, -value)),
                        );
                        sparse_merge(pairs)
                    }
                    _ => Vec::new(),
                }
            }
            Self::DistanceX { a, b, .. } => signed_axis_distance_row(sketch, params, a, b, true),
            Self::DistanceY { a, b, .. } => signed_axis_distance_row(sketch, params, a, b, false),
            Self::Radius { entity, .. } => match entity_at_params(sketch, params, entity) {
                Some((Entity::Circle { .. } | Entity::Arc { .. }, offset)) => {
                    vec![(offset + 2, 1.0)]
                }
                _ => Vec::new(),
            },
            Self::Fix { entity, point, .. } => {
                match point_value_and_derivs(sketch, params, entity, point) {
                    Some((_, derivs)) => {
                        let pairs = if residual_index == 0 {
                            x_derivs(&derivs)
                        } else {
                            y_derivs(&derivs)
                        };
                        sparse_merge(pairs)
                    }
                    _ => Vec::new(),
                }
            }
            Self::Angle {
                entity_a, entity_b, ..
            } => {
                let a = entity_at_params(sketch, params, entity_a);
                let b = entity_at_params(sketch, params, entity_b);
                match (a, b) {
                    (
                        Some((
                            Entity::Line {
                                start: start_a,
                                end: end_a,
                            },
                            offset_a,
                        )),
                        Some((
                            Entity::Line {
                                start: start_b,
                                end: end_b,
                            },
                            offset_b,
                        )),
                    ) => {
                        let u = end_a - start_a;
                        let v = end_b - start_b;
                        let len_u_sq = u.length_squared();
                        let len_v_sq = v.length_squared();
                        if len_u_sq <= 0.0
                            || len_v_sq <= 0.0
                            || !len_u_sq.is_finite()
                            || !len_v_sq.is_finite()
                        {
                            return Vec::new();
                        }
                        // Direction-angle gradient: d(phi_w)/dw =
                        // perp(w) / |w|^2 with perp(w) = (-w.y, w.x);
                        // theta = phi_v - phi_u.
                        let grad_u = Vec2::new(-u.y / len_u_sq, u.x / len_u_sq);
                        let grad_v = Vec2::new(-v.y / len_v_sq, v.x / len_v_sq);
                        sparse_merge(vec![
                            (offset_a, grad_u.x),
                            (offset_a + 1, grad_u.y),
                            (offset_a + 2, -grad_u.x),
                            (offset_a + 3, -grad_u.y),
                            (offset_b, -grad_v.x),
                            (offset_b + 1, -grad_v.y),
                            (offset_b + 2, grad_v.x),
                            (offset_b + 3, grad_v.y),
                        ])
                    }
                    _ => Vec::new(),
                }
            }
            Self::Parallel { a, b } => {
                direction_residual_row(sketch, params, a, b, DirectionResidual::Parallel)
            }
            Self::Perpendicular { a, b } => {
                direction_residual_row(sketch, params, a, b, DirectionResidual::Perpendicular)
            }
            Self::Equal { a, b } => {
                let entity_a = entity_at_params(sketch, params, a);
                let entity_b = entity_at_params(sketch, params, b);
                match (entity_a, entity_b) {
                    (
                        Some((
                            Entity::Line {
                                start: start_a,
                                end: end_a,
                            },
                            offset_a,
                        )),
                        Some((
                            Entity::Line {
                                start: start_b,
                                end: end_b,
                            },
                            offset_b,
                        )),
                    ) => {
                        let u = end_a - start_a;
                        let v = end_b - start_b;
                        let len_u_sq = u.length_squared();
                        let len_v_sq = v.length_squared();
                        if len_u_sq <= 0.0
                            || len_v_sq <= 0.0
                            || !len_u_sq.is_finite()
                            || !len_v_sq.is_finite()
                        {
                            return Vec::new();
                        }
                        // r = |u| - |v|: d|w|/dw = w/|w|; a line's
                        // start contributes the negated end gradient.
                        let unit_u = Vec2::new(u.x / len_u_sq.sqrt(), u.y / len_u_sq.sqrt());
                        let unit_v = Vec2::new(v.x / len_v_sq.sqrt(), v.y / len_v_sq.sqrt());
                        sparse_merge(vec![
                            (offset_a, -unit_u.x),
                            (offset_a + 1, -unit_u.y),
                            (offset_a + 2, unit_u.x),
                            (offset_a + 3, unit_u.y),
                            (offset_b, unit_v.x),
                            (offset_b + 1, unit_v.y),
                            (offset_b + 2, -unit_v.x),
                            (offset_b + 3, -unit_v.y),
                        ])
                    }
                    (
                        Some((Entity::Circle { .. }, offset_a)),
                        Some((Entity::Circle { .. }, offset_b)),
                    )
                    | (
                        Some((Entity::Arc { .. }, offset_a)),
                        Some((Entity::Arc { .. }, offset_b)),
                    ) => {
                        // r = r_a - r_b: radius is param offset + 2 for
                        // both circles and arcs.
                        sparse_merge(vec![(offset_a + 2, 1.0), (offset_b + 2, -1.0)])
                    }
                    _ => Vec::new(),
                }
            }
            Self::PointOnObject {
                entity,
                point,
                object,
            } => point_on_object_row(sketch, params, entity, point, object),
            Self::Symmetric { a, b, axis } => {
                symmetric_row(sketch, params, a, b, axis, residual_index)
            }
        }
    }

    /// Analytic sparse Jacobian rows of this constraint: one sparse row
    /// (see [`Constraint::jacobian_row`]) per residual, in residual
    /// order. The returned length is always
    /// [`Constraint::residual_count`]; every current variant provides
    /// analytic rows, so the solver only falls back to finite
    /// differences for a row-count mismatch (a future variant without
    /// an analytic row) or when analytic Jacobians are disabled via
    /// `SolverOptions::use_analytic_jacobian`.
    #[must_use]
    pub fn jacobian_rows(&self, sketch: &Sketch, params: &[f64]) -> Vec<Vec<(usize, f64)>> {
        (0..self.residual_count())
            .map(|row| self.jacobian_row(sketch, params, row))
            .collect()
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

/// Entity `index` with its parameters replaced by the corresponding
/// slice of the flat `params` vector, plus its offset in `params`.
/// `None` if the index is out of range or `params` has the wrong length.
fn entity_at_params(sketch: &Sketch, params: &[f64], index: usize) -> Option<(Entity, usize)> {
    let entity = sketch.entities.get(index)?;
    let offset = *sketch.param_offsets().get(index)?;
    let len = entity.param_count();
    let slice = params.get(offset..offset + len)?;
    let mut replaced = *entity;
    replaced.set_params(slice).ok()?;
    Some((replaced, offset))
}

/// Sort sparse `(param_index, value)` pairs by index, merging duplicates
/// by summation and dropping exact zeros.
fn sparse_merge(mut pairs: Vec<(usize, f64)>) -> Vec<(usize, f64)> {
    pairs.sort_by_key(|(index, _)| *index);
    let mut merged: Vec<(usize, f64)> = Vec::with_capacity(pairs.len());
    for (index, value) in pairs {
        match merged.last_mut() {
            Some((last_index, last_value)) if *last_index == index => {
                *last_value += value;
            }
            _ => merged.push((index, value)),
        }
    }
    merged.retain(|(_, value)| *value != 0.0);
    merged
}

/// Value and parameter derivatives of a referenced point, read from the
/// flat `params` vector: `(position, [(param_index, d(position)/d(param))])`.
/// Arc endpoints use `d/dr = (cos a, sin a)` and
/// `d/da = r * (-sin a, cos a)`.
fn point_value_and_derivs(
    sketch: &Sketch,
    params: &[f64],
    index: usize,
    point_ref: PointRef,
) -> Option<(Vec2, Vec<(usize, Vec2)>)> {
    let (entity, offset) = entity_at_params(sketch, params, index)?;
    let position = point_position(&entity, point_ref)?;
    let derivs = match (entity, point_ref) {
        (Entity::Point(_), PointRef::Start)
        | (Entity::Circle { .. }, PointRef::Center)
        | (Entity::Arc { .. }, PointRef::Center) => {
            vec![
                (offset, Vec2::new(1.0, 0.0)),
                (offset + 1, Vec2::new(0.0, 1.0)),
            ]
        }
        (Entity::Line { .. }, PointRef::Start) => vec![
            (offset, Vec2::new(1.0, 0.0)),
            (offset + 1, Vec2::new(0.0, 1.0)),
        ],
        (Entity::Line { .. }, PointRef::End) => vec![
            (offset + 2, Vec2::new(1.0, 0.0)),
            (offset + 3, Vec2::new(0.0, 1.0)),
        ],
        (
            Entity::Arc {
                radius,
                start_angle,
                ..
            },
            PointRef::Start,
        ) => vec![
            (offset, Vec2::new(1.0, 0.0)),
            (offset + 1, Vec2::new(0.0, 1.0)),
            (offset + 2, Vec2::new(start_angle.cos(), start_angle.sin())),
            (
                offset + 3,
                Vec2::new(-radius * start_angle.sin(), radius * start_angle.cos()),
            ),
        ],
        (
            Entity::Arc {
                radius, end_angle, ..
            },
            PointRef::End,
        ) => vec![
            (offset, Vec2::new(1.0, 0.0)),
            (offset + 1, Vec2::new(0.0, 1.0)),
            (offset + 2, Vec2::new(end_angle.cos(), end_angle.sin())),
            (
                offset + 4,
                Vec2::new(-radius * end_angle.sin(), radius * end_angle.cos()),
            ),
        ],
        _ => return None,
    };
    Some((position, derivs))
}

fn x_derivs(derivs: &[(usize, Vec2)]) -> Vec<(usize, f64)> {
    derivs
        .iter()
        .map(|(index, value)| (*index, value.x))
        .collect()
}

fn y_derivs(derivs: &[(usize, Vec2)]) -> Vec<(usize, f64)> {
    derivs
        .iter()
        .map(|(index, value)| (*index, value.y))
        .collect()
}

/// Which direction-based residual a [`direction_residual_row`] call
/// differentiates: `Parallel` is `sin(delta)`, `Perpendicular` is
/// `cos(delta)`, for `delta = phi_b - phi_a` the direction angles.
#[derive(Clone, Copy)]
enum DirectionResidual {
    Parallel,
    Perpendicular,
}

/// Analytic Jacobian row for [`Constraint::Parallel`] /
/// [`Constraint::Perpendicular`] between lines `a` and `b` at `params`.
///
/// Derivation: with `phi_w` the direction angle of vector `w`,
/// `theta = phi_v - phi_u`, `d(phi_w)/dw = perp(w) / |w|^2` (as in the
/// `Angle` row, with `perp(w) = (-w.y, w.x)`), and `d(theta) =
/// d(phi_v) - d(phi_u)`. `Parallel` differentiates `sin(theta)`,
/// giving gradients `-cos(theta) * perp(u)/|u|^2` (w.r.t. `u`) and
/// `+cos(theta) * perp(v)/|v|^2` (w.r.t. `v`); `Perpendicular`
/// differentiates `cos(theta)`, giving `+sin(theta) * perp(u)/|u|^2`
/// and `-sin(theta) * perp(v)/|v|^2`. A line's start parameter
/// contributes the negated gradient of its direction vector, its end
/// the gradient itself. Empty when either entity is not a line at
/// `params`, `params` has the wrong length, or a line is zero-length
/// (direction undefined, as for `Angle`).
fn direction_residual_row(
    sketch: &Sketch,
    params: &[f64],
    a: usize,
    b: usize,
    kind: DirectionResidual,
) -> Vec<(usize, f64)> {
    let (Some((entity_a, offset_a)), Some((entity_b, offset_b))) = (
        entity_at_params(sketch, params, a),
        entity_at_params(sketch, params, b),
    ) else {
        return Vec::new();
    };
    let (Some((start_a, end_a)), Some((start_b, end_b))) =
        (line_endpoints(&entity_a), line_endpoints(&entity_b))
    else {
        return Vec::new();
    };
    let u = end_a - start_a;
    let v = end_b - start_b;
    let len_u_sq = u.length_squared();
    let len_v_sq = v.length_squared();
    if len_u_sq <= 0.0 || len_v_sq <= 0.0 || !len_u_sq.is_finite() || !len_v_sq.is_finite() {
        return Vec::new();
    }
    let len_product = len_u_sq.sqrt() * len_v_sq.sqrt();
    let (factor_u, factor_v) = match kind {
        // d(sin theta): -cos(theta) for u, +cos(theta) for v.
        DirectionResidual::Parallel => {
            let cos_theta = u.dot(v) / len_product;
            (-cos_theta, cos_theta)
        }
        // d(cos theta): +sin(theta) for u, -sin(theta) for v.
        DirectionResidual::Perpendicular => {
            let sin_theta = u.cross(v) / len_product;
            (sin_theta, -sin_theta)
        }
    };
    let grad_u = u.perp() * (factor_u / len_u_sq);
    let grad_v = v.perp() * (factor_v / len_v_sq);
    sparse_merge(vec![
        (offset_a, -grad_u.x),
        (offset_a + 1, -grad_u.y),
        (offset_a + 2, grad_u.x),
        (offset_a + 3, grad_u.y),
        (offset_b, -grad_v.x),
        (offset_b + 1, -grad_v.y),
        (offset_b + 2, grad_v.x),
        (offset_b + 3, grad_v.y),
    ])
}

/// Analytic Jacobian row for [`Constraint::PointOnObject`] at `params`.
///
/// Line object: with `u = end - start`, `L = |u|`, unit direction
/// `unit = u / L`, unit normal `n = perp(unit)`, `w = p - start` and
/// `s = w . unit` (position of `p` projected along the line), the
/// residual is `n . w`. Its gradient w.r.t. `p` is `n`; w.r.t. the
/// direction `u` it is `-(s / L) * n` (differentiating `n` w.r.t. `u`
/// against `w` collapses to that term: the component of `perp(w)`
/// along `unit` cancels), so w.r.t. `end` it is `-(s / L) * n` and
/// w.r.t. `start` the negation of that plus the `-n` from `w` itself.
///
/// Circle/arc object: with `d = p - centre`, the residual is
/// `|d| - radius`; gradients are `d / |d|` w.r.t. `p` (projected
/// through the point reference's own derivatives), `-d / |d|` w.r.t.
/// the centre and `-1` w.r.t. the radius. Arc angles never enter
/// (full-circle semantics). Empty when the point reference or object
/// is invalid at `params`, `params` has the wrong length, the line
/// is zero-length, or `p` coincides with the centre (all undefined,
/// as for `Distance` on coincident points). Point and object landing
/// on the same parameters (e.g. a line's own endpoint on that line)
/// merge by summation in [`sparse_merge`].
fn point_on_object_row(
    sketch: &Sketch,
    params: &[f64],
    entity: usize,
    point: PointRef,
    object: usize,
) -> Vec<(usize, f64)> {
    let Some((p, derivs)) = point_value_and_derivs(sketch, params, entity, point) else {
        return Vec::new();
    };
    let Some((object_entity, offset)) = entity_at_params(sketch, params, object) else {
        return Vec::new();
    };
    match object_entity {
        Entity::Line { start, end } => {
            let dir = end - start;
            let len_sq = dir.length_squared();
            if len_sq <= 0.0 || !len_sq.is_finite() {
                return Vec::new();
            }
            let len = len_sq.sqrt();
            let unit = Vec2::new(dir.x / len, dir.y / len);
            let normal = unit.perp();
            let s = (p - start).dot(unit);
            let grad_dir = normal * (-s / len);
            let mut pairs = projected_derivs(&derivs, normal);
            pairs.extend([
                (offset, -grad_dir.x - normal.x),
                (offset + 1, -grad_dir.y - normal.y),
                (offset + 2, grad_dir.x),
                (offset + 3, grad_dir.y),
            ]);
            sparse_merge(pairs)
        }
        Entity::Circle { center, .. } | Entity::Arc { center, .. } => {
            let delta = p - center;
            let dist_sq = delta.length_squared();
            if dist_sq <= 0.0 || !dist_sq.is_finite() {
                return Vec::new();
            }
            let dist = dist_sq.sqrt();
            let unit = Vec2::new(delta.x / dist, delta.y / dist);
            let mut pairs = projected_derivs(&derivs, unit);
            pairs.extend([
                (offset, -unit.x),
                (offset + 1, -unit.y),
                (offset + 2, -1.0), // radius: offset + 2 for circle and arc
            ]);
            sparse_merge(pairs)
        }
        _ => Vec::new(),
    }
}

/// The unique point of a [`SymmetricAxis::Point`] entity (see the
/// enum docs): a `Point` itself, the centre of a `Circle`/`Arc`, and
/// `None` for a `Line` (two endpoints, no stored [`PointRef`] to
/// choose between them).
fn symmetric_axis_point_ref(entity: &Entity) -> Option<PointRef> {
    match entity {
        Entity::Point(_) => Some(PointRef::Start),
        Entity::Circle { .. } | Entity::Arc { .. } => Some(PointRef::Center),
        Entity::Line { .. } => None,
    }
}

/// Reflection of `p` across the infinite line through `start`/`end`,
/// or `None` for a zero-length (or non-finite) line. With unit
/// direction `u` and `w = p - start`, the reflection is
/// `start + R w` for the reflection matrix `R = 2 u u^T - I`.
fn reflect_across_line(p: Vec2, start: Vec2, end: Vec2) -> Option<Vec2> {
    let dir = end - start;
    let len_sq = dir.length_squared();
    if len_sq <= 0.0 || !len_sq.is_finite() {
        return None;
    }
    let len = len_sq.sqrt();
    let unit = Vec2::new(dir.x / len, dir.y / len);
    let w = p - start;
    Some(start + unit * (2.0 * unit.dot(w)) - w)
}

/// Analytic Jacobian row `residual_index` (0 = x, 1 = y) for
/// [`Constraint::Symmetric`] at `params`.
///
/// Point axis: the residual is `a + b - 2c`, so each row is the
/// corresponding component of the `a`/`b` point derivatives (through
/// [`point_value_and_derivs`]) plus `-2` times that of `c`.
///
/// Line axis: with `m` the reflection of `a` across the axis line,
/// `u` its unit direction, `R = 2 u u^T - I` and `w = a - start`
/// (`m = start + R w`), differentiating gives: w.r.t. `a`,
/// `R * da`; w.r.t. `b`, `-db`; and w.r.t. the line endpoints, for
/// a variation `ds` of `start` and `dv` of the direction vector
/// `end - start`, `dm = ds + R (da - ds) + 2 (du (u . w) + u (du . w))`
/// with `da = 0` and `du = (I - u u^T) dv / |end - start|` (the
/// derivative `dR w` of `R = 2 u u^T - I`). The endpoint parameters
/// are the four basis variations (`ds = +/-e_i` at `start`,
/// `dv = e_i` at `end`). Empty when a point reference or the axis is
/// invalid at `params` (including a `Line` point axis),
/// `params` has the wrong length, or the axis line is zero-length
/// (direction undefined, as for `PointOnObject`).
fn symmetric_row(
    sketch: &Sketch,
    params: &[f64],
    a: (usize, PointRef),
    b: (usize, PointRef),
    axis: SymmetricAxis,
    residual_index: usize,
) -> Vec<(usize, f64)> {
    let component = |value: Vec2| {
        if residual_index == 0 {
            value.x
        } else {
            value.y
        }
    };
    let Some((pos_a, derivs_a)) = point_value_and_derivs(sketch, params, a.0, a.1) else {
        return Vec::new();
    };
    let Some((_, derivs_b)) = point_value_and_derivs(sketch, params, b.0, b.1) else {
        return Vec::new();
    };
    match axis {
        SymmetricAxis::Point(entity) => {
            let Some((axis_entity, _)) = entity_at_params(sketch, params, entity) else {
                return Vec::new();
            };
            let Some(point_ref) = symmetric_axis_point_ref(&axis_entity) else {
                return Vec::new();
            };
            let Some((_, derivs_c)) = point_value_and_derivs(sketch, params, entity, point_ref)
            else {
                return Vec::new();
            };
            let mut pairs: Vec<(usize, f64)> =
                derivs_a.iter().map(|(i, d)| (*i, component(*d))).collect();
            pairs.extend(derivs_b.iter().map(|(i, d)| (*i, component(*d))));
            pairs.extend(derivs_c.iter().map(|(i, d)| (*i, -2.0 * component(*d))));
            sparse_merge(pairs)
        }
        SymmetricAxis::Line(entity) => {
            let Some((axis_entity, offset)) = entity_at_params(sketch, params, entity) else {
                return Vec::new();
            };
            let Entity::Line { start, end } = axis_entity else {
                return Vec::new();
            };
            let dir = end - start;
            let len_sq = dir.length_squared();
            if len_sq <= 0.0 || !len_sq.is_finite() {
                return Vec::new();
            }
            let len = len_sq.sqrt();
            let unit = Vec2::new(dir.x / len, dir.y / len);
            // Reflection matrix `R = 2 u u^T - I` applied to a vector.
            let reflect = |value: Vec2| unit * (2.0 * unit.dot(value)) - value;
            let w = pos_a - start;
            let mut pairs: Vec<(usize, f64)> = derivs_a
                .iter()
                .map(|(i, d)| (*i, component(reflect(*d))))
                .collect();
            pairs.extend(derivs_b.iter().map(|(i, d)| (*i, -component(*d))));
            // Endpoint basis variations: `(param, ds, dv)` with `dv`
            // the variation of `end - start`.
            for (index, ds, dv) in [
                (offset, Vec2::X, -Vec2::X),
                (offset + 1, Vec2::Y, -Vec2::Y),
                (offset + 2, Vec2::ZERO, Vec2::X),
                (offset + 3, Vec2::ZERO, Vec2::Y),
            ] {
                let du = (dv - unit * unit.dot(dv)) / len;
                let dm = ds + reflect(-ds) + du * (2.0 * unit.dot(w)) + unit * (2.0 * du.dot(w));
                pairs.push((index, component(dm)));
            }
            sparse_merge(pairs)
        }
    }
}

/// Analytic Jacobian row for [`Constraint::DistanceX`] (`use_x`) /
/// [`Constraint::DistanceY`]: the residual is `b - a` along one axis,
/// so the row is the corresponding component derivatives of `b`
/// (through [`point_value_and_derivs`]) minus those of `a`, merged by
/// [`sparse_merge`] (points sharing parameters, e.g. both endpoints
/// of one line or one arc, sum). Empty when either point reference is
/// invalid at `params` or `params` has the wrong length; unlike
/// `Distance` there is no coincident-point singularity, since the
/// signed axis offset stays smooth at zero.
fn signed_axis_distance_row(
    sketch: &Sketch,
    params: &[f64],
    a: (usize, PointRef),
    b: (usize, PointRef),
    use_x: bool,
) -> Vec<(usize, f64)> {
    let project = |derivs: &[(usize, Vec2)]| {
        if use_x {
            x_derivs(derivs)
        } else {
            y_derivs(derivs)
        }
    };
    let derivs_a = point_value_and_derivs(sketch, params, a.0, a.1);
    let derivs_b = point_value_and_derivs(sketch, params, b.0, b.1);
    match (derivs_a, derivs_b) {
        (Some((_, derivs_a)), Some((_, derivs_b))) => {
            let mut pairs: Vec<(usize, f64)> = project(&derivs_a)
                .into_iter()
                .map(|(i, v)| (i, -v))
                .collect();
            pairs.extend(project(&derivs_b));
            sparse_merge(pairs)
        }
        _ => Vec::new(),
    }
}

/// `unit . d(position)/d(param)` per parameter, for `Distance` rows.
fn projected_derivs(derivs: &[(usize, Vec2)], unit: Vec2) -> Vec<(usize, f64)> {
    derivs
        .iter()
        .map(|(index, value)| (*index, unit.dot(*value)))
        .collect()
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

    #[test]
    fn angle_residual_sign_wrap_and_validation() {
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 1.0, 0.0)); // 0: east
        sketch.push(line(0.0, 0.0, 1.0, 1.0)); // 1: northeast (+45 deg)
        sketch.push(line(0.0, 0.0, 1.0, -1.0)); // 2: southeast (-45 deg)
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 1.0,
        }); // 3

        let angle = |entity_b: usize, degrees: f64| Constraint::Angle {
            entity_a: 0,
            entity_b,
            degrees,
        };
        // East -> northeast is +45 deg (counterclockwise), east ->
        // southeast is -45 deg; residuals are in radians.
        let r = angle(1, 45.0).residual(&sketch).expect("ok");
        assert_eq!(r.len(), 1);
        assert!(r[0].abs() < 1e-12, "residual {r:?}");
        let r = angle(1, 30.0).residual(&sketch).expect("ok");
        assert!(
            (r[0] - 15.0f64.to_radians()).abs() < 1e-12,
            "residual {r:?}"
        );
        let r = angle(2, -45.0).residual(&sketch).expect("ok");
        assert!(r[0].abs() < 1e-12, "residual {r:?}");
        assert_eq!(angle(1, 45.0).residual_count(), 1);

        // Wrap across the +-180 deg branch cut: directions at +170 and
        // -170 deg differ by the signed smallest angle +20 deg.
        let mut wrapped = Sketch::new();
        let (a170, b170) = (170.0f64.to_radians(), (-170.0f64).to_radians());
        wrapped.push(line(0.0, 0.0, a170.cos(), a170.sin()));
        wrapped.push(line(0.0, 0.0, b170.cos(), b170.sin()));
        let across = Constraint::Angle {
            entity_a: 0,
            entity_b: 1,
            degrees: 20.0,
        };
        let r = across.residual(&wrapped).expect("ok");
        assert!(r[0].abs() < 1e-12, "wrapped residual {r:?}");

        // Wrong entity kinds and out-of-range / non-finite targets are
        // validation errors, not panics.
        assert!(matches!(
            angle(3, 45.0).validate(&sketch),
            Err(SolveError::InvalidEntityKind { entity: 3, .. })
        ));
        assert!(matches!(
            Constraint::Angle {
                entity_a: 3,
                entity_b: 0,
                degrees: 45.0,
            }
            .validate(&sketch),
            Err(SolveError::InvalidEntityKind { entity: 3, .. })
        ));
        for bad in [270.0, -270.0, f64::NAN, f64::INFINITY] {
            assert!(
                matches!(
                    angle(1, bad).validate(&sketch),
                    Err(SolveError::InvalidValue { value, .. }) if value == bad || (bad.is_nan() && value.is_nan())
                ),
                "target {bad} must be rejected"
            );
        }
        // The +-180 endpoints themselves are accepted.
        assert!(angle(1, 180.0).validate(&sketch).is_ok());
        assert!(angle(1, -180.0).validate(&sketch).is_ok());
        assert!(matches!(
            Constraint::Angle {
                entity_a: 0,
                entity_b: 99,
                degrees: 10.0,
            }
            .validate(&sketch),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
    }

    #[test]
    fn angle_target_270_rejected_but_normalizes_to_minus_90() {
        // Spec decision (see `normalize_angle_degrees`): a stored target
        // outside [-180, 180] is rejected by `validate`; callers holding
        // e.g. 270 degrees normalize it (270 -> -90) explicitly.
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 1.0, 0.0)); // east
        sketch.push(line(0.0, 0.0, 0.0, -1.0)); // south: -90 deg from east

        let raw = Constraint::Angle {
            entity_a: 0,
            entity_b: 1,
            degrees: 270.0,
        };
        assert!(matches!(
            raw.validate(&sketch),
            Err(SolveError::InvalidValue { value, .. }) if value == 270.0
        ));
        assert_eq!(normalize_angle_degrees(270.0), -90.0);
        assert_eq!(normalize_angle_degrees(-270.0), 90.0);
        assert_eq!(normalize_angle_degrees(180.0), 180.0);
        assert_eq!(normalize_angle_degrees(-180.0), 180.0);

        let normalized = raw.normalized();
        assert_eq!(
            normalized,
            Constraint::Angle {
                entity_a: 0,
                entity_b: 1,
                degrees: -90.0,
            }
        );
        assert!(normalized.validate(&sketch).is_ok());
        let r = normalized.residual(&sketch).expect("ok");
        assert!(r[0].abs() < 1e-12, "residual {r:?}");
    }

    #[test]
    fn parallel_perpendicular_equal_residuals_and_validation() {
        const TOL: f64 = 1e-12; // numeric-const: residual/Jacobian spot-check agreement
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 0.0)); // 0: east, length 2
        sketch.push(line(0.0, 0.0, 1.0, 1.0)); // 1: northeast, length sqrt(2)
        sketch.push(line(0.0, 0.0, 0.0, 3.0)); // 2: north, length 3
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 2.0,
        }); // 3
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 2.5,
        }); // 4
        sketch.push(Entity::Arc {
            center: Vec2::ZERO,
            radius: 4.0,
            start_angle: 0.0,
            end_angle: 1.0,
        }); // 5
        sketch.push(Entity::Arc {
            center: Vec2::ZERO,
            radius: 4.5,
            start_angle: 0.0,
            end_angle: 1.0,
        }); // 6
        sketch.push(line(0.0, 0.0, -1.0, 0.0)); // 7: west (anti-parallel to east)
        sketch.push(Entity::Point(Vec2::ZERO)); // 8

        let residual = |constraint: Constraint| constraint.residual(&sketch).expect("ok")[0];
        // Parallel is sin(delta): east->northeast = sin(45deg),
        // east->north = 1, east->west (anti-parallel) = 0.
        let sin45 = (45.0f64.to_radians()).sin();
        assert!(
            (residual(Constraint::Parallel { a: 0, b: 1 }) - sin45).abs() < TOL,
            "parallel east->northeast"
        );
        assert!((residual(Constraint::Parallel { a: 0, b: 2 }) - 1.0).abs() < TOL);
        assert!(residual(Constraint::Parallel { a: 0, b: 7 }).abs() < TOL);
        assert!(
            (residual(Constraint::Parallel { a: 0, b: 0 })).abs() < TOL,
            "a line is parallel to itself"
        );
        // Perpendicular is cos(delta): east->north = 0,
        // east->northeast = cos(45deg), east->west = -1.
        assert!(residual(Constraint::Perpendicular { a: 0, b: 2 }).abs() < TOL);
        assert!(
            (residual(Constraint::Perpendicular { a: 0, b: 1 }) - sin45).abs() < TOL,
            "cos(45deg) == sin(45deg)"
        );
        assert!((residual(Constraint::Perpendicular { a: 0, b: 7 }) + 1.0).abs() < TOL);
        assert_eq!(Constraint::Parallel { a: 0, b: 1 }.residual_count(), 1);
        assert_eq!(Constraint::Perpendicular { a: 0, b: 1 }.residual_count(), 1);
        assert_eq!(Constraint::Equal { a: 0, b: 1 }.residual_count(), 1);

        // Normalisation: scaling a line must not scale the residual.
        let mut scaled = Sketch::new();
        scaled.push(line(0.0, 0.0, 10.0, 0.0));
        scaled.push(line(5.0, 5.0, 5.0, 105.0));
        let r = Constraint::Parallel { a: 0, b: 1 }
            .residual(&scaled)
            .expect("ok");
        assert!((r[0] - 1.0).abs() < TOL, "scaled parallel residual {r:?}");

        // Equal: line lengths, circle radii and arc radii.
        assert!((residual(Constraint::Equal { a: 0, b: 2 }) + 1.0).abs() < TOL);
        assert!(
            (residual(Constraint::Equal { a: 0, b: 1 }) - (2.0 - std::f64::consts::SQRT_2)).abs()
                < TOL
        );
        assert!((residual(Constraint::Equal { a: 3, b: 4 }) + 0.5).abs() < TOL);
        assert!((residual(Constraint::Equal { a: 5, b: 6 }) + 0.5).abs() < TOL);
        assert!(residual(Constraint::Equal { a: 3, b: 3 }).abs() < TOL);

        // Parallel/Perpendicular require lines on both sides (like
        // Angle): circles and arcs are validation errors.
        for constraint in [
            Constraint::Parallel { a: 0, b: 3 },
            Constraint::Parallel { a: 3, b: 0 },
            Constraint::Perpendicular { a: 0, b: 5 },
            Constraint::Perpendicular { a: 5, b: 0 },
        ] {
            assert!(
                matches!(
                    constraint.validate(&sketch),
                    Err(SolveError::InvalidEntityKind { .. })
                ),
                "{constraint:?} must be rejected"
            );
        }
        assert!(matches!(
            Constraint::Parallel { a: 0, b: 3 }.validate(&sketch),
            Err(SolveError::InvalidEntityKind {
                entity: 3,
                constraint: "parallel"
            })
        ));
        assert!(matches!(
            Constraint::Perpendicular { a: 0, b: 5 }.validate(&sketch),
            Err(SolveError::InvalidEntityKind {
                entity: 5,
                constraint: "perpendicular"
            })
        ));
        assert!(matches!(
            Constraint::Parallel { a: 0, b: 99 }.validate(&sketch),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));

        // Equal rejects mixed kinds (line/circle, circle/arc, ...) and
        // points: only line/line, circle/circle, arc/arc compare.
        for (a, b) in [(0, 3), (3, 0), (0, 5), (3, 5), (5, 3), (8, 0), (0, 8)] {
            assert!(
                matches!(
                    Constraint::Equal { a, b }.validate(&sketch),
                    Err(SolveError::InvalidEntityKind {
                        constraint: "equal",
                        ..
                    })
                ),
                "Equal {{ a: {a}, b: {b} }} must be rejected"
            );
        }
        assert!(matches!(
            Constraint::Equal { a: 0, b: 3 }.validate(&sketch),
            Err(SolveError::InvalidEntityKind {
                entity: 3,
                constraint: "equal"
            })
        ));
        assert!(matches!(
            Constraint::Equal { a: 8, b: 0 }.validate(&sketch),
            Err(SolveError::InvalidEntityKind {
                entity: 8,
                constraint: "equal"
            })
        ));
        assert!(Constraint::Equal { a: 0, b: 2 }.validate(&sketch).is_ok());
        assert!(Constraint::Equal { a: 3, b: 4 }.validate(&sketch).is_ok());
        assert!(Constraint::Equal { a: 5, b: 6 }.validate(&sketch).is_ok());
        assert!(matches!(
            Constraint::Equal { a: 0, b: 99 }.validate(&sketch),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
        // Residuals surface the same validation errors.
        assert!(matches!(
            Constraint::Parallel { a: 0, b: 3 }.residual(&sketch),
            Err(SolveError::InvalidEntityKind { entity: 3, .. })
        ));
    }

    #[test]
    fn parallel_perpendicular_equal_jacobian_rows_spot_check() {
        const TOL: f64 = 1e-12; // numeric-const: Jacobian spot-check agreement
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 0.0)); // 0: east, length 2 (params 0..4)
        sketch.push(line(0.0, 0.0, 0.0, 3.0)); // 1: north, length 3 (params 4..8)
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 2.0,
        }); // 2: radius param 10
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 5.0,
        }); // 3: radius param 13
        let params = sketch.params();

        let assert_row = |constraint: Constraint, expected: &[(usize, f64)]| {
            let row = constraint.jacobian_row(&sketch, &params, 0);
            assert_eq!(row.len(), expected.len(), "{constraint:?} row {row:?}");
            for ((index, value), (expected_index, expected_value)) in
                row.iter().zip(expected.iter())
            {
                assert_eq!(index, expected_index, "{constraint:?}");
                assert!(
                    (value - expected_value).abs() < TOL,
                    "{constraint:?} entry {index}: {value} vs {expected_value}"
                );
            }
        };

        // Perpendicular at delta=90deg: cos row gradients are
        // sin(delta)*perp(u)/|u|^2 = (0, 1/2) for A and
        // -sin(delta)*perp(v)/|v|^2 = (1/3, 0) for B.
        assert_row(
            Constraint::Perpendicular { a: 0, b: 1 },
            &[(1, -0.5), (3, 0.5), (4, -1.0 / 3.0), (6, 1.0 / 3.0)],
        );
        // Parallel at delta=90deg: cos(delta)=0 kills both gradients.
        assert!(
            Constraint::Parallel { a: 0, b: 1 }
                .jacobian_row(&sketch, &params, 0)
                .is_empty()
        );
        // Equal lines: unit deltas (1, 0) and (0, 1), negated at starts.
        assert_row(
            Constraint::Equal { a: 0, b: 1 },
            &[(0, -1.0), (2, 1.0), (5, 1.0), (7, -1.0)],
        );
        // Equal circles: +1 / -1 on the radius params only.
        assert_row(Constraint::Equal { a: 2, b: 3 }, &[(10, 1.0), (13, -1.0)]);
        // Out-of-range row -> empty (zero) row.
        assert!(
            Constraint::Perpendicular { a: 0, b: 1 }
                .jacobian_row(&sketch, &params, 4)
                .is_empty()
        );
    }

    #[test]
    fn point_on_object_residuals_and_validation() {
        const TOL: f64 = 1e-12; // numeric-const: residual spot-check agreement
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 0.0)); // 0: east line (the x-axis)
        sketch.push(Entity::Point(Vec2::new(1.0, 1.0))); // 1: one above the x-axis
        sketch.push(line(0.0, 0.0, 2.0, 2.0)); // 2: diagonal y = x
        sketch.push(Entity::Point(Vec2::new(3.0, 3.0))); // 3: on y = x, past the segment end
        sketch.push(Entity::Point(Vec2::new(3.0, 4.0))); // 4: signed distance 1/sqrt(2) from y = x
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 2.0,
        }); // 5
        sketch.push(Entity::Arc {
            center: Vec2::ZERO,
            radius: 2.0,
            start_angle: 0.0,
            end_angle: 1.0,
        }); // 6: angles 0..1 rad only
        // 7: on the full circle of arc 6 (angle 2 rad, outside its range)
        sketch.push(Entity::Point(Vec2::new(
            2.0 * 2.0f64.cos(),
            2.0 * 2.0f64.sin(),
        )));
        sketch.push(line(3.0, 4.0, 3.0, 5.0)); // 8: line whose start is point 4's position

        let on = |entity: usize, point: PointRef, object: usize| Constraint::PointOnObject {
            entity,
            point,
            object,
        };
        let residual = |constraint: Constraint| constraint.residual(&sketch).expect("ok")[0];

        // Line object: signed distance to the infinite line.
        assert!((residual(on(1, PointRef::Start, 0)) - 1.0).abs() < TOL);
        // On the extension beyond the segment still counts as on the
        // (infinite) line: no segment clamping.
        assert!(residual(on(3, PointRef::Start, 2)).abs() < TOL);
        assert!((residual(on(4, PointRef::Start, 2)) - 1.0 / std::f64::consts::SQRT_2).abs() < TOL);
        // A line endpoint as the point side (Coincident-style reference).
        assert!((residual(on(8, PointRef::Start, 2)) - 1.0 / std::f64::consts::SQRT_2).abs() < TOL);
        // Circle object: |p - centre| - radius.
        assert!(
            (residual(on(1, PointRef::Start, 5)) - (std::f64::consts::SQRT_2 - 2.0)).abs() < TOL
        );
        // Arc object: the full circle, not the arc's angular range.
        assert!(residual(on(7, PointRef::Start, 6)).abs() < TOL);
        assert_eq!(on(1, PointRef::Start, 0).residual_count(), 1);

        // Object must be a line, circle or arc: a Point object is rejected.
        assert!(matches!(
            on(1, PointRef::Start, 3).validate(&sketch),
            Err(SolveError::InvalidEntityKind {
                entity: 3,
                constraint: "point-on-object"
            })
        ));
        assert!(matches!(
            on(1, PointRef::Start, 3).residual(&sketch),
            Err(SolveError::InvalidEntityKind { entity: 3, .. })
        ));
        // Dangling point entity and dangling object.
        assert!(matches!(
            on(99, PointRef::Start, 0).validate(&sketch),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
        assert!(matches!(
            on(1, PointRef::Start, 99).validate(&sketch),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
        // Invalid point references on the point side.
        assert!(matches!(
            on(1, PointRef::End, 0).validate(&sketch),
            Err(SolveError::InvalidPointRef {
                entity: 1,
                point_ref: PointRef::End
            })
        ));
        assert!(matches!(
            on(0, PointRef::Center, 5).validate(&sketch),
            Err(SolveError::InvalidPointRef {
                entity: 0,
                point_ref: PointRef::Center
            })
        ));
        assert!(on(1, PointRef::Start, 0).validate(&sketch).is_ok());
        assert!(on(8, PointRef::End, 5).validate(&sketch).is_ok());
        assert!(on(7, PointRef::Start, 6).validate(&sketch).is_ok());
    }

    #[test]
    fn point_on_object_jacobian_rows_spot_check() {
        const TOL: f64 = 1e-12; // numeric-const: Jacobian spot-check agreement
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(1.0, 1.0))); // 0: params 0..2
        sketch.push(line(0.0, 0.0, 2.0, 0.0)); // 1: params 2..6, east, length 2
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 2.0,
        }); // 2: params 6..9
        sketch.push(line(1.0, 1.0, 1.0, 1.0)); // 3: zero-length line, params 9..13
        let params = sketch.params();

        let assert_row = |constraint: Constraint, expected: &[(usize, f64)]| {
            let row = constraint.jacobian_row(&sketch, &params, 0);
            assert_eq!(row.len(), expected.len(), "{constraint:?} row {row:?}");
            for ((index, value), (expected_index, expected_value)) in
                row.iter().zip(expected.iter())
            {
                assert_eq!(index, expected_index, "{constraint:?}");
                assert!(
                    (value - expected_value).abs() < TOL,
                    "{constraint:?} entry {index}: {value} vs {expected_value}"
                );
            }
        };

        // Point on the east line: unit (1, 0), normal (0, 1), s = 1,
        // L = 2, so grad wrt direction = -(s/L)*n = (0, -1/2): the
        // point's y gets +1, start's y gets +1/2 - 1 = -1/2, end's y -1/2.
        assert_row(
            Constraint::PointOnObject {
                entity: 0,
                point: PointRef::Start,
                object: 1,
            },
            &[(1, 1.0), (3, -0.5), (5, -0.5)],
        );
        // Point on the circle: radial unit (1/sqrt(2), 1/sqrt(2)) at the
        // point, negated at the centre, -1 on the radius param.
        let radial = 1.0 / std::f64::consts::SQRT_2;
        assert_row(
            Constraint::PointOnObject {
                entity: 0,
                point: PointRef::Start,
                object: 2,
            },
            &[
                (0, radial),
                (1, radial),
                (6, -radial),
                (7, -radial),
                (8, -1.0),
            ],
        );
        // Zero-length line object: undefined direction, empty row.
        assert!(
            Constraint::PointOnObject {
                entity: 0,
                point: PointRef::Start,
                object: 3,
            }
            .jacobian_row(&sketch, &params, 0)
            .is_empty()
        );
        // Point coincident with the circle centre: undefined radial
        // direction, empty row (as for coincident-point Distance).
        let centred = {
            let mut s = Sketch::new();
            s.push(Entity::Point(Vec2::ZERO));
            s.push(Entity::Circle {
                center: Vec2::ZERO,
                radius: 2.0,
            });
            s
        };
        assert!(
            Constraint::PointOnObject {
                entity: 0,
                point: PointRef::Start,
                object: 1,
            }
            .jacobian_row(&centred, &centred.params(), 0)
            .is_empty()
        );
        // Out-of-range row -> empty (zero) row.
        assert!(
            Constraint::PointOnObject {
                entity: 0,
                point: PointRef::Start,
                object: 1,
            }
            .jacobian_row(&sketch, &params, 4)
            .is_empty()
        );
    }

    #[test]
    fn symmetric_residuals_and_validation() {
        const TOL: f64 = 1e-12; // numeric-const: residual spot-check agreement
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 2.0)); // 0: diagonal y = x (line axis)
        sketch.push(Entity::Point(Vec2::new(1.0, 3.0))); // 1: a
        sketch.push(Entity::Point(Vec2::new(3.0, 1.0))); // 2: mirror of a across y = x and about (2, 2)
        sketch.push(Entity::Point(Vec2::new(3.0, 2.0))); // 3: shifted b
        sketch.push(Entity::Point(Vec2::new(2.0, 2.0))); // 4: centre point
        sketch.push(Entity::Circle {
            center: Vec2::new(2.0, 2.0),
            radius: 5.0,
        }); // 5: centre as a point axis
        sketch.push(line(1.0, 1.0, 1.0, 1.0)); // 6: zero-length line axis
        sketch.push(Entity::Point(Vec2::new(2.0, 2.0))); // 7: coincides with line 0's end

        let symmetric = |a: (usize, PointRef), b: (usize, PointRef), axis: SymmetricAxis| {
            Constraint::Symmetric { a, b, axis }
        };
        let residual = |constraint: Constraint| constraint.residual(&sketch).expect("ok");

        // Line axis (y = x swaps coordinates): a=(1,3) reflects to
        // (3,1)=b, so the residual vanishes; the shifted b=(3,2)
        // leaves reflection(a) - b = (3,1) - (3,2) = (0,-1).
        let line_axis = symmetric(
            (1, PointRef::Start),
            (2, PointRef::Start),
            SymmetricAxis::Line(0),
        );
        assert_eq!(line_axis.residual_count(), 2);
        let r = residual(line_axis);
        assert!(
            r[0].abs() < TOL && r[1].abs() < TOL,
            "mirror residual {r:?}"
        );
        let r = residual(symmetric(
            (1, PointRef::Start),
            (3, PointRef::Start),
            SymmetricAxis::Line(0),
        ));
        assert!(
            (r[0]).abs() < TOL && (r[1] + 1.0).abs() < TOL,
            "shifted {r:?}"
        );
        // Line-endpoint point references (Coincident-style) work too:
        // line 0's end (2,2) lies on y = x, so it mirrors to itself.
        assert!(
            symmetric(
                (0, PointRef::End),
                (7, PointRef::Start),
                SymmetricAxis::Line(0),
            )
            .validate(&sketch)
            .is_ok()
        );

        // Point axis: a + b - 2c = (1+3-4, 3+1-4) = 0 for the mirror
        // pair about c=(2,2); for the shifted b it is (0, 1). A circle
        // centre as the point axis gives the same centre (2, 2).
        let point_axis = symmetric(
            (1, PointRef::Start),
            (2, PointRef::Start),
            SymmetricAxis::Point(4),
        );
        assert_eq!(point_axis.residual_count(), 2);
        let r = residual(point_axis);
        assert!(
            r[0].abs() < TOL && r[1].abs() < TOL,
            "point-mirror residual {r:?}"
        );
        let r = residual(symmetric(
            (1, PointRef::Start),
            (3, PointRef::Start),
            SymmetricAxis::Point(4),
        ));
        assert!(
            r[0].abs() < TOL && (r[1] - 1.0).abs() < TOL,
            "shifted {r:?}"
        );
        let r = residual(symmetric(
            (1, PointRef::Start),
            (2, PointRef::Start),
            SymmetricAxis::Point(5),
        ));
        assert!(
            r[0].abs() < TOL && r[1].abs() < TOL,
            "circle-centre axis {r:?}"
        );

        // Zero-length line axis: no direction, NaN residuals.
        let r = residual(symmetric(
            (1, PointRef::Start),
            (2, PointRef::Start),
            SymmetricAxis::Line(6),
        ));
        assert_eq!(r.len(), 2);
        assert!(r.iter().all(|v| v.is_nan()), "zero-length axis {r:?}");

        // Validation mirrors Coincident: a/b via check_point.
        assert!(matches!(
            symmetric(
                (1, PointRef::End),
                (2, PointRef::Start),
                SymmetricAxis::Line(0),
            )
            .validate(&sketch),
            Err(SolveError::InvalidPointRef {
                entity: 1,
                point_ref: PointRef::End
            })
        ));
        assert!(matches!(
            symmetric(
                (1, PointRef::Start),
                (2, PointRef::Center),
                SymmetricAxis::Point(4),
            )
            .validate(&sketch),
            Err(SolveError::InvalidPointRef {
                entity: 2,
                point_ref: PointRef::Center
            })
        ));
        assert!(matches!(
            symmetric(
                (99, PointRef::Start),
                (2, PointRef::Start),
                SymmetricAxis::Line(0),
            )
            .validate(&sketch),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
        assert!(matches!(
            symmetric(
                (1, PointRef::Start),
                (99, PointRef::Start),
                SymmetricAxis::Line(0),
            )
            .validate(&sketch),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
        // Line axis must be a line entity (a circle is rejected).
        assert!(matches!(
            symmetric(
                (1, PointRef::Start),
                (2, PointRef::Start),
                SymmetricAxis::Line(5),
            )
            .validate(&sketch),
            Err(SolveError::InvalidEntityKind {
                entity: 5,
                constraint: "symmetric"
            })
        ));
        assert!(matches!(
            symmetric(
                (1, PointRef::Start),
                (2, PointRef::Start),
                SymmetricAxis::Line(99),
            )
            .validate(&sketch),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
        // Point axis must exist and have a unique point: dangling and
        // line entities are rejected.
        assert!(matches!(
            symmetric(
                (1, PointRef::Start),
                (2, PointRef::Start),
                SymmetricAxis::Point(99),
            )
            .validate(&sketch),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
        assert!(matches!(
            symmetric(
                (1, PointRef::Start),
                (2, PointRef::Start),
                SymmetricAxis::Point(0),
            )
            .validate(&sketch),
            Err(SolveError::InvalidEntityKind {
                entity: 0,
                constraint: "symmetric"
            })
        ));
        // Residuals surface the same validation errors.
        assert!(matches!(
            symmetric(
                (1, PointRef::Start),
                (2, PointRef::Start),
                SymmetricAxis::Line(5),
            )
            .residual(&sketch),
            Err(SolveError::InvalidEntityKind { entity: 5, .. })
        ));
    }

    #[test]
    fn symmetric_jacobian_rows_spot_check() {
        const TOL: f64 = 1e-12; // numeric-const: Jacobian spot-check agreement
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(1.0, 3.0))); // 0: a, params 0..2
        sketch.push(Entity::Point(Vec2::new(3.0, -3.0))); // 1: b, params 2..4
        sketch.push(line(0.0, 0.0, 2.0, 0.0)); // 2: x-axis line, params 4..8
        sketch.push(Entity::Point(Vec2::new(2.0, 2.0))); // 3: centre c, params 8..10
        sketch.push(line(1.0, 1.0, 1.0, 1.0)); // 4: zero-length line, params 10..14
        let params = sketch.params();

        let assert_row = |constraint: Constraint, row_index: usize, expected: &[(usize, f64)]| {
            let row = constraint.jacobian_row(&sketch, &params, row_index);
            assert_eq!(row.len(), expected.len(), "{constraint:?} row {row:?}");
            for ((index, value), (expected_index, expected_value)) in
                row.iter().zip(expected.iter())
            {
                assert_eq!(index, expected_index, "{constraint:?}");
                assert!(
                    (value - expected_value).abs() < TOL,
                    "{constraint:?} entry {index}: {value} vs {expected_value}"
                );
            }
        };

        // Line axis (the x-axis): R = diag(1, -1), w = a - start =
        // (1, 3). Row 0: a.x +1, b.x -1, start.y -3, end.y +3 (the
        // start/end x entries vanish by symmetry). Row 1: a.y -1
        // (reflected), b.y -1, start.y/end.y +1.
        let line_axis = Constraint::Symmetric {
            a: (0, PointRef::Start),
            b: (1, PointRef::Start),
            axis: SymmetricAxis::Line(2),
        };
        assert_row(line_axis, 0, &[(0, 1.0), (2, -1.0), (5, -3.0), (7, 3.0)]);
        assert_row(line_axis, 1, &[(1, -1.0), (3, -1.0), (5, 1.0), (7, 1.0)]);

        // Point axis: a + b - 2c componentwise.
        let point_axis = Constraint::Symmetric {
            a: (0, PointRef::Start),
            b: (1, PointRef::Start),
            axis: SymmetricAxis::Point(3),
        };
        assert_row(point_axis, 0, &[(0, 1.0), (2, 1.0), (8, -2.0)]);
        assert_row(point_axis, 1, &[(1, 1.0), (3, 1.0), (9, -2.0)]);

        // Zero-length line axis: undefined direction, empty rows.
        let zero_axis = Constraint::Symmetric {
            a: (0, PointRef::Start),
            b: (1, PointRef::Start),
            axis: SymmetricAxis::Line(4),
        };
        assert!(zero_axis.jacobian_row(&sketch, &params, 0).is_empty());
        assert!(zero_axis.jacobian_row(&sketch, &params, 1).is_empty());
        // Out-of-range row -> empty (zero) row.
        assert!(line_axis.jacobian_row(&sketch, &params, 2).is_empty());
    }

    #[test]
    fn analytic_jacobian_rows_spot_check() {
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 0.0)); // 0: east, length 2
        sketch.push(line(0.0, 0.0, 0.0, 3.0)); // 1: north, length 3
        sketch.push(Entity::Circle {
            center: Vec2::new(1.0, 2.0),
            radius: 4.0,
        }); // 2
        let params = sketch.params();

        // Angle A(east)->B(north): grads perp(u)/|u|^2 = (0, 1/2) for A
        // and perp(v)/|v|^2 = (-1/3, 0) for B; pairs listed in
        // `jacobian_row` docs order, zeros dropped by the merge.
        let angle = Constraint::Angle {
            entity_a: 0,
            entity_b: 1,
            degrees: 90.0,
        };
        let row = angle.jacobian_row(&sketch, &params, 0);
        let expected = [(1usize, 0.5f64), (3, -0.5), (4, 1.0 / 3.0), (6, -1.0 / 3.0)];
        assert_eq!(row.len(), expected.len(), "row {row:?}");
        for ((index, value), (expected_index, expected_value)) in row.iter().zip(expected.iter()) {
            assert_eq!(index, expected_index);
            assert!(
                (value - expected_value).abs() < 1e-12,
                "entry {index}: {value} vs {expected_value}"
            );
        }

        assert_eq!(
            Constraint::Horizontal(0).jacobian_row(&sketch, &params, 0),
            vec![(1, -1.0), (3, 1.0)]
        );
        assert_eq!(
            Constraint::Radius {
                entity: 2,
                value: 9.0
            }
            .jacobian_row(&sketch, &params, 0),
            vec![(10, 1.0)] // circle radius is param offset 8 + 2
        );
        // Out-of-range row / wrong params length -> empty (zero) row.
        assert!(angle.jacobian_row(&sketch, &params, 5).is_empty());
        assert!(angle.jacobian_rows(&sketch, &[0.0; 3])[0].is_empty());
    }

    #[test]
    fn distance_x_y_residuals_validation_and_jacobian_rows() {
        const TOL: f64 = 1e-12; // numeric-const: residual/Jacobian spot-check agreement
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(1.0, 3.0))); // 0: a, params 0..2
        sketch.push(line(0.0, 0.0, 2.0, 5.0)); // 1: params 2..6, end at (2, 5)
        sketch.push(Entity::Arc {
            center: Vec2::new(10.0, 10.0),
            radius: 2.0,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        }); // 2: params 6..11, start (12, 10), end (10, 12)
        let params = sketch.params();

        let dist_x = |a: (usize, PointRef), b: (usize, PointRef), value: f64| {
            Constraint::DistanceX { a, b, value }
        };
        let dist_y = |a: (usize, PointRef), b: (usize, PointRef), value: f64| {
            Constraint::DistanceY { a, b, value }
        };
        let residual = |constraint: Constraint| constraint.residual(&sketch).expect("ok");

        // Signed residuals: (b.x - a.x) - value = (2 - 1) - 0.5,
        // (b.y - a.y) - value = (5 - 3) - 3.
        let r = residual(dist_x((0, PointRef::Start), (1, PointRef::End), 0.5));
        assert_eq!(r.len(), 1);
        assert!((r[0] - 0.5).abs() < TOL, "distance-x residual {r:?}");
        let r = residual(dist_y((0, PointRef::Start), (1, PointRef::End), 3.0));
        assert!((r[0] + 1.0).abs() < TOL, "distance-y residual {r:?}");
        // Negative signed targets are valid and satisfied in reverse.
        assert!(
            dist_x((1, PointRef::End), (0, PointRef::Start), -1.0)
                .validate(&sketch)
                .is_ok()
        );
        let r = residual(dist_x((1, PointRef::End), (0, PointRef::Start), -1.0));
        assert!(r[0].abs() < TOL, "reversed distance-x residual {r:?}");
        let r = residual(dist_y((1, PointRef::End), (0, PointRef::Start), -2.0));
        assert!(r[0].abs() < TOL, "reversed distance-y residual {r:?}");
        assert_eq!(
            dist_x((0, PointRef::Start), (1, PointRef::End), 0.0).residual_count(),
            1
        );
        assert_eq!(
            dist_y((0, PointRef::Start), (1, PointRef::End), 0.0).residual_count(),
            1
        );

        // Validation mirrors Distance (check_point on both sides),
        // except the signed value may be negative; non-finite is not.
        for bad_ref in [
            dist_x((0, PointRef::Center), (1, PointRef::End), 1.0),
            dist_y((1, PointRef::Center), (0, PointRef::Start), 1.0),
            dist_x((0, PointRef::Start), (1, PointRef::Center), 1.0),
            dist_y((0, PointRef::End), (1, PointRef::End), 1.0),
        ] {
            assert!(
                matches!(
                    bad_ref.validate(&sketch),
                    Err(SolveError::InvalidPointRef { .. })
                ),
                "{bad_ref:?} must be rejected"
            );
            assert!(matches!(
                bad_ref.residual(&sketch),
                Err(SolveError::InvalidPointRef { .. })
            ));
        }
        assert!(matches!(
            dist_x((0, PointRef::Center), (1, PointRef::End), 1.0).validate(&sketch),
            Err(SolveError::InvalidPointRef {
                entity: 0,
                point_ref: PointRef::Center
            })
        ));
        for constraint in [
            dist_x((99, PointRef::Start), (1, PointRef::End), 1.0),
            dist_y((0, PointRef::Start), (99, PointRef::Start), 1.0),
        ] {
            assert!(matches!(
                constraint.validate(&sketch),
                Err(SolveError::DanglingEntity { entity: 99 })
            ));
        }
        for (constraint, expected_name) in [
            (
                dist_x((0, PointRef::Start), (1, PointRef::End), f64::NAN),
                "distance-x",
            ),
            (
                dist_x((0, PointRef::Start), (1, PointRef::End), f64::INFINITY),
                "distance-x",
            ),
            (
                dist_y((0, PointRef::Start), (1, PointRef::End), f64::NEG_INFINITY),
                "distance-y",
            ),
        ] {
            match constraint.validate(&sketch) {
                Err(SolveError::InvalidValue {
                    entity: 0,
                    constraint: reported,
                    ..
                }) => assert_eq!(reported, expected_name),
                other => panic!("expected InvalidValue for {constraint:?}, got {other:?}"),
            }
        }

        // Jacobian rows: b-component minus a-component.
        let assert_row = |constraint: Constraint, expected: &[(usize, f64)]| {
            assert_eq!(constraint.residual_count(), 1, "{constraint:?}");
            let row = constraint.jacobian_row(&sketch, &params, 0);
            assert_eq!(row.len(), expected.len(), "{constraint:?} row {row:?}");
            for ((index, value), (expected_index, expected_value)) in
                row.iter().zip(expected.iter())
            {
                assert_eq!(index, expected_index, "{constraint:?}");
                assert!(
                    (value - expected_value).abs() < TOL,
                    "{constraint:?} entry {index}: {value} vs {expected_value}"
                );
            }
        };
        assert_row(
            dist_x((0, PointRef::Start), (1, PointRef::End), 0.0),
            &[(0, -1.0), (4, 1.0)],
        );
        assert_row(
            dist_y((0, PointRef::Start), (1, PointRef::End), 0.0),
            &[(1, -1.0), (5, 1.0)],
        );
        // Arc endpoints through point_value_and_derivs: start x is
        // cx + r (angle derivative 0 at angle 0), end x is cx + r*cos
        // and its angle derivative is -r*sin(pi/2) = -2, so the b-a
        // row is -1 on the radius param and -2 on the end angle;
        // the centre-x entries cancel and drop out of the merge.
        assert_row(
            dist_x((2, PointRef::Start), (2, PointRef::End), 0.0),
            &[(8, -1.0), (10, -2.0)],
        );
        // Same point on both sides: derivatives cancel, row is empty.
        assert!(
            dist_x((1, PointRef::End), (1, PointRef::End), 0.0)
                .jacobian_row(&sketch, &params, 0)
                .is_empty()
        );
        // Out-of-range row -> empty (zero) row.
        assert!(
            dist_y((0, PointRef::Start), (1, PointRef::End), 0.0)
                .jacobian_row(&sketch, &params, 1)
                .is_empty()
        );
    }
}
