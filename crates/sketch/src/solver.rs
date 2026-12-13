//! Levenberg-Marquardt constraint solver over the flat parameter vector
//! defined in [`crate::constraints`], plus Jacobian-rank DOF analysis.
//!
//! # Method
//!
//! The solver minimises the sum of squares of all constraint residuals
//! (see [`Constraint::residual`]) over the flat `f64` parameter vector.
//! Each iteration:
//!
//! 1. builds the Jacobian from analytic sparse rows
//!    ([`Constraint::jacobian_rows`]) assembled into a dense matrix;
//!    with `SolverOptions::use_analytic_jacobian = false` (or if a
//!    constraint variant ever lacks an analytic row) it falls back to
//!    central finite differences (`(f(p+h) - f(p-h)) / 2h`,
//!    `h = STEP * max(1, |p_j|)`);
//! 2. forms the normal equations `J^T J` and `J^T r`;
//! 3. solves `(J^T J + lambda I) delta = -J^T r` by Gaussian elimination
//!    with partial pivoting, increasing `lambda` (x10) whenever a trial
//!    step does not strictly reduce the residual norm, and decreasing it
//!    (x0.1, floored) after an accepted step.
//!
//! Iteration stops when the Euclidean (L2) residual norm is at most
//! [`RESIDUAL_TOLERANCE`], when no damped step improves the residual
//! (a stall), or when [`SolverOptions::max_iterations`] accepted steps
//! have been taken.
//!
//! # Success / failure semantics
//!
//! [`solve`] takes the sketch by reference and never mutates it. On
//! convergence it returns `Ok((solved_sketch, report))` with
//! `report.converged == true`. On a stall or iteration exhaustion it
//! returns `Err(SolveError::NotConverged { .. })` — no best-effort sketch
//! is returned, so callers can never mistake a non-solution for a solved
//! sketch; the input sketch is trivially unchanged. Validation failures
//! (dangling entity, invalid point reference/kind/value) and a singular
//! damped normal-equations solve likewise return `Err` before/instead of
//! any step being applied.
//!
//! # Cost / limits
//!
//! Dense and small-system oriented, as specified for this slice: the
//! analytic Jacobian costs one sparse-row evaluation per constraint
//! per iteration, while the numeric fallback costs `2n` residual
//! evaluations per iteration (each `O(m)` residuals over a cloned
//! sketch); the normal equations cost `O(m n^2)`, and each linear
//! solve `O(n^3)`, for `n` parameters and `m` residuals. Sparse fills
//! of the normal equations remain future work. Both Jacobians share
//! the usual blind spot at a non-smooth residual (e.g. a `Distance`
//! between already-coincident points, whose gradient is undefined
//! there and is taken/estimated as ~0).

use crate::constraints::{residual_count, residuals, validate_constraints};
use crate::{Constraint, PointRef, Sketch};
use std::fmt;

/// Convergence tolerance on the Euclidean residual norm.
pub const RESIDUAL_TOLERANCE: f64 = 1e-10; // numeric-const: LM convergence tolerance on the L2 residual norm
/// Alias kept short for call sites that prefer it.
pub const DEFAULT_TOLERANCE: f64 = RESIDUAL_TOLERANCE;
/// Default cap on accepted LM iterations.
pub const DEFAULT_MAX_ITERATIONS: usize = 100;
/// Initial Levenberg damping factor.
pub const INITIAL_LAMBDA: f64 = 1e-3; // numeric-const: initial LM damping, small enough to act like Gauss-Newton near a solution
const LAMBDA_MIN: f64 = 1e-12; // numeric-const: damping floor, effectively Gauss-Newton
const LAMBDA_MAX: f64 = 1e12; // numeric-const: damping ceiling before declaring a stall
const LAMBDA_INCREASE: f64 = 10.0; // numeric-const: damping growth factor on a rejected step
const LAMBDA_DECREASE: f64 = 0.1; // numeric-const: damping shrink factor on an accepted step
const FINITE_DIFFERENCE_STEP: f64 = 1e-6; // numeric-const: central-difference step, relative to max(1, |p_j|)
const PIVOT_REL_TOLERANCE: f64 = 1e-12; // numeric-const: linear-solve pivot threshold relative to the largest matrix entry
const RANK_REL_TOLERANCE: f64 = 1e-10; // numeric-const: DOF rank threshold relative to the largest Jacobian entry (max pivot scale)

/// Errors returned by constraint validation and by the solver.
#[derive(Clone, Debug, PartialEq)]
pub enum SolveError {
    /// An entity index does not exist in the sketch.
    DanglingEntity {
        /// The offending entity index.
        entity: usize,
    },
    /// A [`PointRef`] is not valid for the referenced entity kind.
    InvalidPointRef {
        /// The offending entity index.
        entity: usize,
        /// The invalid point reference.
        point_ref: PointRef,
    },
    /// The entity kind does not suit the constraint (e.g. `Horizontal` on a
    /// circle, `Radius` on a line).
    InvalidEntityKind {
        /// The offending entity index.
        entity: usize,
        /// Name of the constraint that rejects this kind.
        constraint: &'static str,
    },
    /// A dimensional value is non-finite or out of its valid range
    /// (negative distance, non-positive radius).
    InvalidValue {
        /// The entity the constraint references.
        entity: usize,
        /// Name of the constraint carrying the bad value.
        constraint: &'static str,
        /// The offending value.
        value: f64,
    },
    /// A parameter slice has the wrong length for its entity/sketch.
    InvalidParameterCount {
        /// Expected number of parameters.
        expected: usize,
        /// Supplied number of parameters.
        actual: usize,
    },
    /// The damped normal equations could not be solved at any tried
    /// damping level (all pivots below the relative threshold).
    Singular,
    /// Iteration stopped (stall or iteration cap) with the residual still
    /// above tolerance; typically an inconsistent/over-constrained system.
    NotConverged {
        /// Accepted iterations performed.
        iterations: usize,
        /// Euclidean residual norm at the point iteration stopped.
        final_residual_norm: f64,
    },
}

impl fmt::Display for SolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DanglingEntity { entity } => {
                write!(f, "constraint references missing entity {entity}")
            }
            Self::InvalidPointRef { entity, point_ref } => write!(
                f,
                "point reference {point_ref:?} is invalid for entity {entity}"
            ),
            Self::InvalidEntityKind { entity, constraint } => write!(
                f,
                "entity {entity} has the wrong kind for a {constraint} constraint"
            ),
            Self::InvalidValue {
                entity,
                constraint,
                value,
            } => write!(
                f,
                "{constraint} constraint on entity {entity} has invalid value {value}"
            ),
            Self::InvalidParameterCount { expected, actual } => write!(
                f,
                "parameter count mismatch: expected {expected}, got {actual}"
            ),
            Self::Singular => {
                write!(f, "damped normal equations are singular")
            }
            Self::NotConverged {
                iterations,
                final_residual_norm,
            } => write!(
                f,
                "solver did not converge after {iterations} iterations \
                 (residual norm {final_residual_norm})"
            ),
        }
    }
}

impl std::error::Error for SolveError {}

/// Outcome of a successful [`solve`] call (failures carry their numbers
/// inside [`SolveError::NotConverged`] instead).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolveReport {
    /// Accepted LM iterations performed (0 if the input already satisfied
    /// every constraint within tolerance).
    pub iterations: usize,
    /// Euclidean norm of the residual vector at the returned sketch.
    pub final_residual_norm: f64,
    /// Always `true` in a returned report: non-convergence is reported as
    /// [`SolveError::NotConverged`], never as a `converged: false` report.
    pub converged: bool,
}

/// Tunables for [`solve_with_options`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolverOptions {
    /// Stop when the Euclidean residual norm reaches this value.
    pub tolerance: f64,
    /// Cap on accepted LM iterations.
    pub max_iterations: usize,
    /// Initial Levenberg damping factor.
    pub initial_lambda: f64,
    /// Use analytic sparse Jacobian rows ([`Constraint::jacobian_rows`])
    /// instead of central finite differences. Defaults to `true`;
    /// every current constraint variant has an analytic row, so
    /// `false` selects the numeric Jacobian only for comparison /
    /// fallback. If a future variant lacks an analytic row the solver
    /// falls back to the numeric Jacobian for the whole system.
    pub use_analytic_jacobian: bool,
}

impl Default for SolverOptions {
    fn default() -> Self {
        Self {
            tolerance: RESIDUAL_TOLERANCE,
            max_iterations: DEFAULT_MAX_ITERATIONS,
            initial_lambda: INITIAL_LAMBDA,
            use_analytic_jacobian: true,
        }
    }
}

/// Solve `constraints` against `sketch` with default [`SolverOptions`].
///
/// The input is not mutated. On success returns the solved (cloned and
/// adjusted) sketch plus a [`SolveReport`]; on failure returns a
/// [`SolveError`] and no sketch (see the module-level semantics).
///
/// # Errors
/// See module docs: validation errors, [`SolveError::Singular`], or
/// [`SolveError::NotConverged`].
pub fn solve(
    sketch: &Sketch,
    constraints: &[Constraint],
) -> Result<(Sketch, SolveReport), SolveError> {
    solve_with_options(sketch, constraints, &SolverOptions::default())
}

/// Solve `constraints` against `sketch` with explicit `options`.
/// Semantics are identical to [`solve`] apart from the tunables.
///
/// # Errors
/// See [`solve`].
pub fn solve_with_options(
    sketch: &Sketch,
    constraints: &[Constraint],
    options: &SolverOptions,
) -> Result<(Sketch, SolveReport), SolveError> {
    validate_constraints(sketch, constraints)?;

    let tolerance = if options.tolerance.is_finite() && options.tolerance > 0.0 {
        options.tolerance
    } else {
        RESIDUAL_TOLERANCE
    };
    let mut lambda = if options.initial_lambda.is_finite() && options.initial_lambda > 0.0 {
        options.initial_lambda.min(LAMBDA_MAX)
    } else {
        INITIAL_LAMBDA
    };

    let mut params = sketch.params();
    let mut current = residual_vector(sketch, constraints, &params)?;
    let mut norm = residual_norm(&current);
    if norm <= tolerance {
        return Ok((
            sketch.clone(),
            SolveReport {
                iterations: 0,
                final_residual_norm: norm,
                converged: true,
            },
        ));
    }
    if params.is_empty() {
        return Err(SolveError::NotConverged {
            iterations: 0,
            final_residual_norm: norm,
        });
    }

    let mut iterations = 0usize;

    while iterations < options.max_iterations {
        let jacobian = jacobian(sketch, constraints, &params, options.use_analytic_jacobian)?;
        let (j_t_j, j_t_r) = normal_equations(&jacobian, &current);

        // Try damped steps, growing lambda until one strictly improves
        // the residual or the damping ceiling is reached.
        let mut accepted: Option<(Vec<f64>, Vec<f64>, f64)> = None;
        let mut any_singular = false;
        let mut any_solve = false;
        while lambda <= LAMBDA_MAX {
            let mut matrix = j_t_j.clone();
            for (i, row) in matrix.iter_mut().enumerate() {
                row[i] += lambda;
            }
            let rhs: Vec<f64> = j_t_r.iter().map(|v| -v).collect();
            let Some(delta) = solve_linear_system(matrix, rhs) else {
                any_singular = true;
                lambda *= LAMBDA_INCREASE;
                continue;
            };
            any_solve = true;
            let trial: Vec<f64> = params.iter().zip(&delta).map(|(p, d)| p + d).collect();
            if trial.iter().any(|v| !v.is_finite()) {
                lambda *= LAMBDA_INCREASE;
                continue;
            }
            let trial_residuals = residual_vector(sketch, constraints, &trial)?;
            let trial_norm = residual_norm(&trial_residuals);
            if trial_norm < norm {
                accepted = Some((trial, trial_residuals, trial_norm));
                break;
            }
            lambda *= LAMBDA_INCREASE;
        }

        let Some((trial_params, trial_residuals, trial_norm)) = accepted else {
            // No damped step improved the residual: either every linear
            // solve failed (singular) or we are at a (local) minimum of
            // the residual norm above tolerance — the usual signature of
            // an inconsistent, over-constrained system.
            if any_singular && !any_solve {
                return Err(SolveError::Singular);
            }
            break;
        };

        params = trial_params;
        current = trial_residuals;
        norm = trial_norm;
        iterations += 1;
        lambda = (lambda * LAMBDA_DECREASE).max(LAMBDA_MIN);

        if norm <= tolerance {
            return Ok((
                sketch_with_params(sketch, &params),
                SolveReport {
                    iterations,
                    final_residual_norm: norm,
                    converged: true,
                },
            ));
        }
    }

    Err(SolveError::NotConverged {
        iterations,
        final_residual_norm: norm,
    })
}

/// Degrees of freedom: `total_params - rank(J)`, with `J` the analytic
/// Jacobian at the sketch's current parameters (numeric fallback as in
/// [`solve`]) and the rank computed by
/// Gaussian elimination with partial pivoting at a scale-aware threshold
/// (largest Jacobian entry times [`RANK_REL_TOLERANCE`]-equivalent 1e-10
/// relative tolerance).
///
/// Returns `None` if any constraint is invalid for this sketch (see
/// [`Constraint::validate`]); use [`degrees_of_freedom_result`] to get
/// the specific [`SolveError`].
#[must_use]
pub fn degrees_of_freedom(sketch: &Sketch, constraints: &[Constraint]) -> Option<i32> {
    degrees_of_freedom_result(sketch, constraints).ok()
}

/// [`degrees_of_freedom`] with the validation error preserved.
///
/// # Errors
/// Returns the first constraint validation error, if any.
pub fn degrees_of_freedom_result(
    sketch: &Sketch,
    constraints: &[Constraint],
) -> Result<i32, SolveError> {
    validate_constraints(sketch, constraints)?;
    let params = sketch.params();
    let total = params.len();
    if total == 0 || constraints.is_empty() {
        return Ok(i32::try_from(total).unwrap_or(i32::MAX));
    }
    let jacobian = jacobian(sketch, constraints, &params, true)?;
    let rank = matrix_rank(&jacobian);
    let free = total - rank.min(total);
    Ok(i32::try_from(free).unwrap_or(i32::MAX))
}

fn sketch_with_params(template: &Sketch, params: &[f64]) -> Sketch {
    let mut sketch = template.clone();
    // Internal invariant: `params` was produced from this template, so
    // the length matches; if it somehow does not, keep the template
    // rather than panicking.
    if sketch.set_params(params).is_err() {
        return template.clone();
    }
    sketch
}

fn residual_vector(
    template: &Sketch,
    constraints: &[Constraint],
    params: &[f64],
) -> Result<Vec<f64>, SolveError> {
    let sketch = sketch_with_params(template, params);
    residuals(&sketch, constraints)
}

fn residual_norm(residuals: &[f64]) -> f64 {
    residuals.iter().fold(0.0f64, |acc, v| acc.hypot(*v))
}

/// Jacobian `m x n` row-major: analytic sparse rows assembled densely
/// when `use_analytic` is set and every constraint provides analytic
/// rows, otherwise the central-difference Jacobian.
fn jacobian(
    template: &Sketch,
    constraints: &[Constraint],
    params: &[f64],
    use_analytic: bool,
) -> Result<Vec<Vec<f64>>, SolveError> {
    if use_analytic {
        if let Some(analytic) = analytic_jacobian(template, constraints, params) {
            return Ok(analytic);
        }
    }
    numeric_jacobian(template, constraints, params)
}

/// Dense `m x n` row-major Jacobian assembled from each constraint's
/// analytic sparse rows ([`Constraint::jacobian_rows`]). Returns
/// `None` if any constraint's row count does not match its
/// [`Constraint::residual_count`] (i.e. a variant without an analytic
/// row) or a sparse index is out of range, signalling the numeric
/// fallback. Constraints are assumed already validated.
fn analytic_jacobian(
    template: &Sketch,
    constraints: &[Constraint],
    params: &[f64],
) -> Option<Vec<Vec<f64>>> {
    let n = params.len();
    let m = residual_count(constraints);
    let mut dense = vec![vec![0.0; n]; m];
    let mut row_offset = 0usize;
    for constraint in constraints {
        let rows = constraint.jacobian_rows(template, params);
        if rows.len() != constraint.residual_count() {
            return None;
        }
        for (row, sparse) in rows.iter().enumerate() {
            for &(col, value) in sparse {
                if col >= n {
                    return None;
                }
                dense[row_offset + row][col] += value;
            }
        }
        row_offset += constraint.residual_count();
    }
    Some(dense)
}

/// Central-difference Jacobian, `m x n` row-major (`jacobian[row][col]`).
/// Kept as the fallback behind `SolverOptions::use_analytic_jacobian`
/// and for analytic-vs-numeric comparison in tests.
fn numeric_jacobian(
    template: &Sketch,
    constraints: &[Constraint],
    params: &[f64],
) -> Result<Vec<Vec<f64>>, SolveError> {
    let mut perturbed = params.to_vec();
    // Column-major scratch: columns[j] is d(residuals)/d(params[j]).
    let mut columns: Vec<Vec<f64>> = Vec::with_capacity(params.len());
    for (j, p) in params.iter().enumerate() {
        let h = FINITE_DIFFERENCE_STEP * p.abs().max(1.0);
        perturbed[j] = p + h;
        let plus = residual_vector(template, constraints, &perturbed)?;
        perturbed[j] = p - h;
        let minus = residual_vector(template, constraints, &perturbed)?;
        perturbed[j] = *p;
        let mut column = Vec::with_capacity(plus.len());
        for (a, b) in plus.iter().zip(&minus) {
            column.push((a - b) / (2.0 * h));
        }
        columns.push(column);
    }
    let rows = columns.first().map_or(0, Vec::len);
    let mut jacobian = vec![vec![0.0; params.len()]; rows];
    for (j, column) in columns.iter().enumerate() {
        for (i, value) in column.iter().enumerate() {
            jacobian[i][j] = *value;
        }
    }
    Ok(jacobian)
}

/// `(J^T J, J^T r)` for a row-major Jacobian.
fn normal_equations(jacobian: &[Vec<f64>], residuals: &[f64]) -> (Vec<Vec<f64>>, Vec<f64>) {
    let n = jacobian.first().map_or(0, Vec::len);
    let mut j_t_j = vec![vec![0.0; n]; n];
    let mut j_t_r = vec![0.0; n];
    for (row, residual) in jacobian.iter().zip(residuals) {
        for (j, entry_j) in row.iter().enumerate() {
            j_t_r[j] += entry_j * residual;
            for (k, entry_k) in row.iter().enumerate() {
                j_t_j[j][k] += entry_j * entry_k;
            }
        }
    }
    (j_t_j, j_t_r)
}

/// Gaussian elimination with partial pivoting for a dense square system.
/// Returns `None` when a pivot falls below the scale-relative threshold
/// (or the system contains non-finite values).
fn solve_linear_system(matrix: Vec<Vec<f64>>, rhs: Vec<f64>) -> Option<Vec<f64>> {
    let n = rhs.len();
    if n == 0 {
        return Some(Vec::new());
    }
    let scale = matrix
        .iter()
        .flat_map(|row| row.iter())
        .fold(0.0f64, |acc, v| acc.max(v.abs()));
    if !scale.is_finite() || scale <= 0.0 {
        return None;
    }
    let pivot_tol = scale * PIVOT_REL_TOLERANCE;

    // Augmented matrix rows: [A | b].
    let mut aug: Vec<Vec<f64>> = matrix
        .into_iter()
        .zip(rhs)
        .map(|(row, b)| {
            let mut extended = row;
            extended.push(b);
            extended
        })
        .collect();

    for col in 0..n {
        // Partial pivot: largest magnitude entry in this column at/below
        // the diagonal.
        let mut pivot_row = col;
        let mut pivot_abs = aug[col][col].abs();
        for (row_index, row_values) in aug.iter().enumerate().skip(col + 1) {
            let candidate = row_values[col].abs();
            if candidate > pivot_abs {
                pivot_abs = candidate;
                pivot_row = row_index;
            }
        }
        if pivot_abs <= pivot_tol || !pivot_abs.is_finite() {
            return None;
        }
        if pivot_row != col {
            aug.swap(col, pivot_row);
        }
        let pivot = aug[col][col];
        let pivot_row_values = aug[col].clone();
        for row in aug.iter_mut().skip(col + 1) {
            let factor = row[col] / pivot;
            if factor != 0.0 {
                for (entry, pivot_entry) in row
                    .iter_mut()
                    .skip(col)
                    .zip(pivot_row_values.iter().skip(col))
                {
                    *entry -= factor * pivot_entry;
                }
            }
        }
    }

    let mut solution = vec![0.0; n];
    for i in (0..n).rev() {
        let mut sum = aug[i][n];
        for j in (i + 1)..n {
            sum -= aug[i][j] * solution[j];
        }
        solution[i] = sum / aug[i][i];
    }
    if solution.iter().any(|v| !v.is_finite()) {
        None
    } else {
        Some(solution)
    }
}

/// Rank by Gaussian elimination with partial pivoting. The pivot
/// threshold is scale-aware: the largest absolute Jacobian entry times
/// `RANK_REL_TOLERANCE` (the "max pivot * 1e-10 relative" rule).
fn matrix_rank(jacobian: &[Vec<f64>]) -> usize {
    let rows = jacobian.len();
    let cols = jacobian.first().map_or(0, Vec::len);
    if rows == 0 || cols == 0 {
        return 0;
    }
    let scale = jacobian
        .iter()
        .flat_map(|row| row.iter())
        .fold(0.0f64, |acc, v| acc.max(v.abs()));
    if !scale.is_finite() || scale <= 0.0 {
        return 0;
    }
    let tol = scale * RANK_REL_TOLERANCE;

    let mut a = jacobian.to_vec();
    let mut rank = 0usize;
    let mut row = 0usize;
    for col in 0..cols {
        if row >= rows {
            break;
        }
        // Partial pivot in this column at/below `row`.
        let mut pivot_row = row;
        let mut pivot_abs = a[row][col].abs();
        for (r_index, r_values) in a.iter().enumerate().skip(row + 1) {
            let candidate = r_values[col].abs();
            if candidate > pivot_abs {
                pivot_abs = candidate;
                pivot_row = r_index;
            }
        }
        if pivot_abs <= tol || !pivot_abs.is_finite() {
            continue;
        }
        a.swap(row, pivot_row);
        let pivot = a[row][col];
        let pivot_row_values = a[row].clone();
        for candidate_row in a.iter_mut().skip(row + 1) {
            let factor = candidate_row[col] / pivot;
            if factor != 0.0 {
                for (entry, pivot_entry) in candidate_row
                    .iter_mut()
                    .skip(col)
                    .zip(pivot_row_values.iter().skip(col))
                {
                    *entry -= factor * pivot_entry;
                }
            }
        }
        rank += 1;
        row += 1;
    }
    rank
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constraints::SymmetricAxis;
    use crate::{Entity, PointRef};
    use plumb_math::Vec2;

    fn line(x1: f64, y1: f64, x2: f64, y2: f64) -> Entity {
        Entity::Line {
            start: Vec2::new(x1, y1),
            end: Vec2::new(x2, y2),
        }
    }

    fn close_point(a: Vec2, b: Vec2, tol: f64) -> bool {
        (a - b).length() <= tol
    }

    /// 4 lines: bottom, right, top, left (counterclockwise), endpoints
    /// coincident at the corners.
    fn rectangle_lines(corners: [(f64, f64); 4]) -> Sketch {
        let p = corners.map(|(x, y)| Vec2::new(x, y));
        let mut sketch = Sketch::new();
        sketch.push(line(p[0].x, p[0].y, p[1].x, p[1].y)); // bottom 0
        sketch.push(line(p[1].x, p[1].y, p[2].x, p[2].y)); // right 1
        sketch.push(line(p[2].x, p[2].y, p[3].x, p[3].y)); // top 2
        sketch.push(line(p[3].x, p[3].y, p[0].x, p[0].y)); // left 3
        sketch
    }

    fn rectangle_constraints(width: f64, height: f64) -> Vec<Constraint> {
        use PointRef::{End, Start};
        vec![
            // Coincident corners.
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
            // Orientation.
            Constraint::Horizontal(0),
            Constraint::Horizontal(2),
            Constraint::Vertical(1),
            Constraint::Vertical(3),
            // Size.
            Constraint::Distance {
                entity_a: 0,
                point_a: Start,
                entity_b: 0,
                point_b: End,
                value: width,
            },
            Constraint::Distance {
                entity_a: 1,
                point_a: Start,
                entity_b: 1,
                point_b: End,
                value: height,
            },
            // Anchor the bottom-left corner at the origin.
            Constraint::Fix {
                entity: 0,
                point: Start,
                x: 0.0,
                y: 0.0,
            },
        ]
    }

    #[test]
    fn rectangle_converges_from_perturbed_start() {
        // Target: (0,0)-(10,0)-(10,6)-(0,6). Perturbed start is a skewed
        // quadrilateral near it; every line endpoint is perturbed
        // independently so coincident corners start apart.
        let mut sketch = Sketch::new();
        sketch.push(line(0.4, -0.3, 10.6, 0.5));
        sketch.push(line(9.5, 0.2, 10.4, 6.6));
        sketch.push(line(10.7, 5.5, -0.5, 6.4));
        sketch.push(line(0.3, 6.8, -0.4, -0.6));

        let constraints = rectangle_constraints(10.0, 6.0);
        let (solved, report) = solve(&sketch, &constraints).expect("rectangle solves");
        assert!(report.converged);
        assert!(
            report.final_residual_norm < 1e-9,
            "residual {}",
            report.final_residual_norm
        );
        assert!(report.iterations > 0);

        let expected = [
            Vec2::new(0.0, 0.0),
            Vec2::new(10.0, 0.0),
            Vec2::new(10.0, 6.0),
            Vec2::new(0.0, 6.0),
        ];
        for (i, entity) in solved.entities.iter().enumerate() {
            let Entity::Line { start, end } = entity else {
                panic!("expected line {i}");
            };
            assert!(
                close_point(*start, expected[i], 1e-7),
                "line {i} start {start:?}"
            );
            assert!(
                close_point(*end, expected[(i + 1) % 4], 1e-7),
                "line {i} end {end:?}"
            );
        }

        // Input sketch untouched by the solve.
        assert_eq!(
            sketch.entity_params(0).expect("input"),
            vec![0.4, -0.3, 10.6, 0.5]
        );
    }

    #[test]
    fn dof_unconstrained_horizontal_and_fully_constrained_square() {
        let mut one = Sketch::new();
        one.push(line(0.0, 0.0, 1.0, 1.0));
        assert_eq!(degrees_of_freedom(&one, &[]), Some(4));
        assert_eq!(
            degrees_of_freedom(&one, &[Constraint::Horizontal(0)]),
            Some(3)
        );

        // Fully constrained square: 4 lines (16 params), coincident
        // corners + 2H + 2V + width/height + origin anchor = 0 DOF.
        let square = rectangle_lines([(0.0, 0.0), (5.0, 0.0), (5.0, 5.0), (0.0, 5.0)]);
        let constraints = rectangle_constraints(5.0, 5.0);
        assert_eq!(degrees_of_freedom(&square, &constraints), Some(0));

        // Without the anchor the same shape keeps the 2 translation DOF.
        let unanchored: Vec<Constraint> = constraints
            .iter()
            .filter(|c| !matches!(c, Constraint::Fix { .. }))
            .copied()
            .collect();
        assert_eq!(degrees_of_freedom(&square, &unanchored), Some(2));
    }

    #[test]
    fn circle_center_coincident_and_radius_solve() {
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(3.0, 4.0))); // 0
        sketch.push(Entity::Circle {
            center: Vec2::new(0.0, 0.0),
            radius: 1.0,
        }); // 1
        let constraints = [
            Constraint::Coincident {
                entity_a: 0,
                point_a: PointRef::Start,
                entity_b: 1,
                point_b: PointRef::Center,
            },
            Constraint::Radius {
                entity: 1,
                value: 3.0,
            },
            Constraint::Fix {
                entity: 0,
                point: PointRef::Start,
                x: 1.0,
                y: 2.0,
            },
        ];
        let (solved, report) = solve(&sketch, &constraints).expect("circle solves");
        assert!(report.converged);
        assert!(report.final_residual_norm < 1e-9);
        let Entity::Point(p) = solved.entities[0] else {
            panic!("expected point");
        };
        let Entity::Circle { center, radius } = solved.entities[1] else {
            panic!("expected circle");
        };
        assert!(close_point(p, Vec2::new(1.0, 2.0), 1e-7), "point {p:?}");
        assert!(close_point(center, p, 1e-9), "center coincides with point");
        assert!((radius - 3.0).abs() < 1e-9, "radius {radius}");
    }

    #[test]
    fn invalid_point_ref_and_dangling_entity_error() {
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 1.0, 0.0));
        let bad = [Constraint::Coincident {
            entity_a: 0,
            point_a: PointRef::Center,
            entity_b: 0,
            point_b: PointRef::Start,
        }];
        assert!(matches!(
            solve(&sketch, &bad),
            Err(SolveError::InvalidPointRef {
                entity: 0,
                point_ref: PointRef::Center
            })
        ));
        // DOF reports None (and the detailed error via the _result API).
        assert_eq!(degrees_of_freedom(&sketch, &bad), None);
        assert!(matches!(
            degrees_of_freedom_result(&sketch, &bad),
            Err(SolveError::InvalidPointRef { .. })
        ));

        let dangling = [Constraint::Horizontal(7)];
        assert!(matches!(
            solve(&sketch, &dangling),
            Err(SolveError::DanglingEntity { entity: 7 })
        ));
        assert_eq!(degrees_of_freedom(&sketch, &dangling), None);
    }

    #[test]
    fn conflicting_distances_yield_not_converged_not_panic() {
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 1.0, 0.0));
        let before = sketch.params();
        let constraints = [
            Constraint::Fix {
                entity: 0,
                point: PointRef::Start,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Distance {
                entity_a: 0,
                point_a: PointRef::Start,
                entity_b: 0,
                point_b: PointRef::End,
                value: 10.0,
            },
            // Same pair, incompatible value: no configuration satisfies both.
            Constraint::Distance {
                entity_a: 0,
                point_a: PointRef::Start,
                entity_b: 0,
                point_b: PointRef::End,
                value: 20.0,
            },
        ];
        match solve(&sketch, &constraints) {
            Err(SolveError::NotConverged {
                final_residual_norm,
                ..
            }) => {
                // Best compromise splits the error: residuals -5 and +5.
                assert!(final_residual_norm > 1.0, "norm {final_residual_norm}");
            }
            other => panic!("expected NotConverged, got {other:?}"),
        }
        // Input unchanged on failure.
        assert_eq!(sketch.params(), before);
    }

    #[test]
    fn unconstrained_and_already_satisfied_solve_immediately() {
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 0.0));
        let (solved, report) = solve(&sketch, &[]).expect("no constraints");
        assert!(report.converged && report.iterations == 0);
        assert_eq!(solved.params(), sketch.params());

        let (solved, report) =
            solve(&sketch, &[Constraint::Horizontal(0)]).expect("already horizontal");
        assert!(report.converged && report.iterations == 0);
        assert_eq!(solved.params(), sketch.params());
    }

    #[test]
    fn angle_constraint_solves_two_lines_to_45_degrees() {
        // Line A pinned horizontally by its two fixed endpoints; line B
        // starts at the origin (fixed) with length 2 (distance) and
        // must end up at a signed +45 deg from A. All movable points
        // start perturbed off their targets.
        let mut sketch = Sketch::new();
        sketch.push(line(0.2, -0.1, 2.1, 0.3)); // 0: A, perturbed
        sketch.push(line(-0.2, 0.1, 1.2, 1.4)); // 1: B, perturbed
        let constraints = [
            Constraint::Fix {
                entity: 0,
                point: PointRef::Start,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Fix {
                entity: 0,
                point: PointRef::End,
                x: 2.0,
                y: 0.0,
            },
            Constraint::Fix {
                entity: 1,
                point: PointRef::Start,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Distance {
                entity_a: 1,
                point_a: PointRef::Start,
                entity_b: 1,
                point_b: PointRef::End,
                value: 2.0,
            },
            Constraint::Angle {
                entity_a: 0,
                entity_b: 1,
                degrees: 45.0,
            },
        ];
        let options = SolverOptions {
            tolerance: 1e-13, // numeric-const: tighter than default to assert residual < 1e-12 below
            ..SolverOptions::default()
        };
        let (solved, report) =
            solve_with_options(&sketch, &constraints, &options).expect("angle solves");
        assert!(report.converged);
        assert!(
            report.final_residual_norm < 1e-12,
            "residual {}",
            report.final_residual_norm
        );

        let Entity::Line {
            start: start_a,
            end: end_a,
        } = solved.entities[0]
        else {
            panic!("expected line A");
        };
        let Entity::Line {
            start: start_b,
            end: end_b,
        } = solved.entities[1]
        else {
            panic!("expected line B");
        };
        let dir_a = end_a - start_a;
        let dir_b = end_b - start_b;
        let cos_angle = (dir_a.dot(dir_b) / (dir_a.length() * dir_b.length())).clamp(-1.0, 1.0);
        let angle_degrees = cos_angle.acos().to_degrees();
        assert!(
            (angle_degrees - 45.0).abs() < 1e-9,
            "acos angle {angle_degrees}"
        );
        // Signed direction is +45 deg (counterclockwise), not -45.
        assert!(dir_a.cross(dir_b) > 0.0, "cross {}", dir_a.cross(dir_b));

        // The numeric-Jacobian fallback (flag off) solves it too.
        let numeric_options = SolverOptions {
            use_analytic_jacobian: false,
            ..SolverOptions::default()
        };
        let (_, numeric_report) = solve_with_options(&sketch, &constraints, &numeric_options)
            .expect("numeric fallback solves");
        assert!(numeric_report.final_residual_norm < 1e-9);
    }

    #[test]
    fn parallel_and_perpendicular_solve_rectangle_to_exact_corners() {
        const COORD_TOL: f64 = 1e-9; // numeric-const: solved coordinates must match the target rectangle
        const RESIDUAL_TOL: f64 = 1e-12; // numeric-const: tighter than default solver tolerance, so coordinates land within COORD_TOL
        use PointRef::{End, Start};
        // Target: (0,0)-(10,0)-(10,6)-(0,6). Perturbed start is a skewed
        // quadrilateral near it; every line endpoint is perturbed
        // independently so coincident corners start apart.
        let mut sketch = Sketch::new();
        sketch.push(line(0.4, -0.3, 10.6, 0.5)); // bottom 0
        sketch.push(line(9.5, 0.2, 10.4, 6.6)); // right 1
        sketch.push(line(10.7, 5.5, -0.5, 6.4)); // top 2
        sketch.push(line(0.3, 6.8, -0.4, -0.6)); // left 3
        let constraints = vec![
            // Coincident corners.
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
            // Opposite sides parallel, one corner perpendicular: a
            // parallelogram with a right angle is a rectangle.
            Constraint::Parallel { a: 0, b: 2 },
            Constraint::Parallel { a: 1, b: 3 },
            Constraint::Perpendicular { a: 0, b: 1 },
            // Height, plus anchors fixing the bottom side to lie along
            // the x-axis from the origin (removes translation and the
            // remaining global rotation; bottom length then follows).
            Constraint::Distance {
                entity_a: 1,
                point_a: Start,
                entity_b: 1,
                point_b: End,
                value: 6.0,
            },
            Constraint::Fix {
                entity: 0,
                point: Start,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Fix {
                entity: 0,
                point: End,
                x: 10.0,
                y: 0.0,
            },
        ];
        let options = SolverOptions {
            tolerance: RESIDUAL_TOL,
            ..SolverOptions::default()
        };
        let (solved, report) = solve_with_options(&sketch, &constraints, &options)
            .expect("parallel/perpendicular solves");
        assert!(report.converged);
        assert!(
            report.final_residual_norm < 1e-9, // numeric-const: solved residual must be at coordinate tolerance scale
            "residual {}",
            report.final_residual_norm
        );
        let expected = [
            Vec2::new(0.0, 0.0),
            Vec2::new(10.0, 0.0),
            Vec2::new(10.0, 6.0),
            Vec2::new(0.0, 6.0),
        ];
        for (i, entity) in solved.entities.iter().enumerate() {
            let Entity::Line { start, end } = entity else {
                panic!("expected line {i}");
            };
            assert!(
                close_point(*start, expected[i], COORD_TOL),
                "line {i} start {start:?}"
            );
            assert!(
                close_point(*end, expected[(i + 1) % 4], COORD_TOL),
                "line {i} end {end:?}"
            );
        }
    }

    #[test]
    fn equal_length_constraints_solve_square_rectangle() {
        const COORD_TOL: f64 = 1e-9; // numeric-const: solved coordinates must match the target square
        const RESIDUAL_TOL: f64 = 1e-12; // numeric-const: tighter than default solver tolerance, so coordinates land within COORD_TOL
        use PointRef::{End, Start};
        // Target square (0,0)-(5,0)-(5,5)-(0,5). Sizes come from one
        // Distance (bottom = right = 5) plus Equal constraints tying
        // the top and left sides to the bottom, so the Equal rows —
        // not redundant H/V pairs — are what close the far corner.
        let mut sketch = Sketch::new();
        sketch.push(line(0.3, -0.4, 5.5, 0.3)); // bottom 0
        sketch.push(line(4.6, 0.4, 5.4, 5.6)); // right 1
        sketch.push(line(5.6, 4.5, -0.4, 5.4)); // top 2
        sketch.push(line(0.4, 5.7, -0.3, -0.5)); // left 3
        let constraints = vec![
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
            Constraint::Fix {
                entity: 0,
                point: Start,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Distance {
                entity_a: 0,
                point_a: Start,
                entity_b: 0,
                point_b: End,
                value: 5.0,
            },
            Constraint::Horizontal(0),
            Constraint::Distance {
                entity_a: 1,
                point_a: Start,
                entity_b: 1,
                point_b: End,
                value: 5.0,
            },
            Constraint::Vertical(1),
            // The Equal rows under test: left and top match the bottom.
            Constraint::Equal { a: 3, b: 0 },
            Constraint::Equal { a: 2, b: 0 },
        ];
        let options = SolverOptions {
            tolerance: RESIDUAL_TOL,
            ..SolverOptions::default()
        };
        let (solved, report) = solve_with_options(&sketch, &constraints, &options)
            .expect("equal-length rectangle solves");
        assert!(report.converged);
        assert!(
            report.final_residual_norm < 1e-9, // numeric-const: solved residual must be at coordinate tolerance scale
            "residual {}",
            report.final_residual_norm
        );
        let expected = [
            Vec2::new(0.0, 0.0),
            Vec2::new(5.0, 0.0),
            Vec2::new(5.0, 5.0),
            Vec2::new(0.0, 5.0),
        ];
        for (i, entity) in solved.entities.iter().enumerate() {
            let Entity::Line { start, end } = entity else {
                panic!("expected line {i}");
            };
            assert!(
                close_point(*start, expected[i], COORD_TOL),
                "line {i} start {start:?}"
            );
            assert!(
                close_point(*end, expected[(i + 1) % 4], COORD_TOL),
                "line {i} end {end:?}"
            );
        }
        // Side lengths really are all equal in the solution.
        let lengths: Vec<f64> = solved
            .entities
            .iter()
            .map(|entity| match *entity {
                Entity::Line { start, end } => (end - start).length(),
                _ => panic!("expected line"),
            })
            .collect();
        for length in &lengths {
            assert!(
                (length - 5.0).abs() < COORD_TOL, // numeric-const: side length must match the 5-unit square
                "side length {length}"
            );
        }
    }

    #[test]
    fn analytic_jacobian_matches_numeric_on_fixed_sketch() {
        // Fixed non-degenerate sketch exercising every constraint
        // variant and every point-derivative kind (Point, Line ends,
        // Circle centre, Arc centre/start/end via derived endpoints).
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(1.3, -0.7))); // 0
        sketch.push(line(0.2, 0.4, 3.1, 1.2)); // 1: line A
        sketch.push(line(-0.5, 2.0, 1.7, 0.3)); // 2: line B
        sketch.push(Entity::Circle {
            center: Vec2::new(2.5, -1.1),
            radius: 1.7,
        }); // 3
        sketch.push(Entity::Arc {
            center: Vec2::new(-1.2, -0.4),
            radius: 2.3,
            start_angle: 0.7,
            end_angle: 2.1,
        }); // 4
        sketch.push(Entity::Circle {
            center: Vec2::new(-0.6, 1.9),
            radius: 0.9,
        }); // 5: second circle, for Equal
        sketch.push(Entity::Arc {
            center: Vec2::new(0.8, 0.6),
            radius: 3.1,
            start_angle: -0.4,
            end_angle: 1.2,
        }); // 6: second arc, for Equal
        let constraints = [
            Constraint::Coincident {
                entity_a: 1,
                point_a: PointRef::End,
                entity_b: 3,
                point_b: PointRef::Center,
            },
            Constraint::Coincident {
                entity_a: 4,
                point_a: PointRef::Start,
                entity_b: 0,
                point_b: PointRef::Start,
            },
            Constraint::Horizontal(1),
            Constraint::Vertical(2),
            Constraint::Distance {
                entity_a: 4,
                point_a: PointRef::End,
                entity_b: 2,
                point_b: PointRef::Start,
                value: 2.0,
            },
            Constraint::Distance {
                entity_a: 0,
                point_a: PointRef::Start,
                entity_b: 3,
                point_b: PointRef::Center,
                value: 1.0,
            },
            // Signed axis distances through every point-derivative
            // kind (arc end/start, line ends, circle centres, point),
            // including a negative target; the analytic-vs-numeric
            // comparison below is their finite-difference check.
            Constraint::DistanceX {
                a: (4, PointRef::End),
                b: (2, PointRef::Start),
                value: 2.0,
            },
            Constraint::DistanceY {
                a: (0, PointRef::Start),
                b: (3, PointRef::Center),
                value: -1.0,
            },
            Constraint::DistanceX {
                a: (5, PointRef::Center),
                b: (6, PointRef::Start),
                value: 0.5,
            },
            Constraint::DistanceY {
                a: (1, PointRef::End),
                b: (6, PointRef::End),
                value: 3.0,
            },
            Constraint::Radius {
                entity: 3,
                value: 2.0,
            },
            Constraint::Radius {
                entity: 4,
                value: 1.0,
            },
            Constraint::Fix {
                entity: 4,
                point: PointRef::End,
                x: 0.5,
                y: -0.5,
            },
            Constraint::Angle {
                entity_a: 1,
                entity_b: 2,
                degrees: -50.0,
            },
            Constraint::Parallel { a: 1, b: 2 },
            Constraint::Perpendicular { a: 1, b: 2 },
            Constraint::Equal { a: 1, b: 2 },
            Constraint::Equal { a: 3, b: 5 },
            Constraint::Equal { a: 4, b: 6 },
            // PointOnObject: Point entity on a line, a line endpoint
            // on an arc, an arc endpoint on a circle, a line endpoint
            // on the second circle, and an arc endpoint on a line.
            Constraint::PointOnObject {
                entity: 0,
                point: PointRef::Start,
                object: 1,
            },
            Constraint::PointOnObject {
                entity: 1,
                point: PointRef::End,
                object: 4,
            },
            Constraint::PointOnObject {
                entity: 4,
                point: PointRef::Start,
                object: 3,
            },
            Constraint::PointOnObject {
                entity: 2,
                point: PointRef::Start,
                object: 5,
            },
            Constraint::PointOnObject {
                entity: 6,
                point: PointRef::End,
                object: 1,
            },
            // Symmetric: Point vs line-end across a line, arc-start
            // vs circle-centre about a second circle's centre
            // (canonical point axis), and arc-end vs line-start about
            // a Point entity. Together these exercise the reflection
            // Jacobian through every point-derivative kind.
            Constraint::Symmetric {
                a: (0, PointRef::Start),
                b: (1, PointRef::End),
                axis: SymmetricAxis::Line(2),
            },
            Constraint::Symmetric {
                a: (4, PointRef::Start),
                b: (3, PointRef::Center),
                axis: SymmetricAxis::Point(5),
            },
            Constraint::Symmetric {
                a: (6, PointRef::End),
                b: (2, PointRef::Start),
                axis: SymmetricAxis::Point(0),
            },
        ];
        let params = sketch.params();
        let analytic =
            analytic_jacobian(&sketch, &constraints, &params).expect("analytic rows exist");
        let numeric = numeric_jacobian(&sketch, &constraints, &params).expect("numeric jacobian");
        assert_eq!(analytic.len(), numeric.len());
        assert_eq!(
            analytic.len(),
            crate::constraints::residual_count(&constraints)
        );

        const REL_TOLERANCE: f64 = 1e-6; // numeric-const: analytic-vs-central-difference agreement, relative per row
        for (row, (analytic_row, numeric_row)) in analytic.iter().zip(&numeric).enumerate() {
            assert_eq!(analytic_row.len(), numeric_row.len(), "row {row}");
            let scale = analytic_row
                .iter()
                .chain(numeric_row.iter())
                .fold(1.0f64, |acc, v| acc.max(v.abs()));
            for (col, (a, n)) in analytic_row.iter().zip(numeric_row.iter()).enumerate() {
                assert!(
                    (a - n).abs() <= REL_TOLERANCE * scale,
                    "row {row} col {col}: analytic {a} vs numeric {n} (scale {scale})"
                );
            }
        }
    }

    #[test]
    fn dof_drops_by_one_with_angle_constraint() {
        // Two lines (8 params). Fixing line 0 fully (both endpoints)
        // removes 4 DOF; adding an angle constraint between the lines
        // must remove exactly one more (line 1's rotation, while its
        // position/length stay free).
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 0.5));
        sketch.push(line(0.5, 1.0, 2.5, 3.0));
        let fully_fix_line_0 = [
            Constraint::Fix {
                entity: 0,
                point: PointRef::Start,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Fix {
                entity: 0,
                point: PointRef::End,
                x: 2.0,
                y: 0.5,
            },
        ];
        assert_eq!(degrees_of_freedom(&sketch, &fully_fix_line_0), Some(4));

        let mut with_angle = fully_fix_line_0.to_vec();
        with_angle.push(Constraint::Angle {
            entity_a: 0,
            entity_b: 1,
            degrees: 30.0,
        });
        assert_eq!(degrees_of_freedom(&sketch, &with_angle), Some(3));
    }

    #[test]
    fn dof_drops_by_one_with_parallel_perpendicular_and_equal() {
        // Two lines (8 params); fixing line 0 fully removes 4 DOF.
        // Each new constraint must remove exactly one more at a
        // generic (non-degenerate, non-special-angle) position.
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 0.5));
        sketch.push(line(0.5, 1.0, 2.5, 3.0));
        let fully_fix_line_0 = [
            Constraint::Fix {
                entity: 0,
                point: PointRef::Start,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Fix {
                entity: 0,
                point: PointRef::End,
                x: 2.0,
                y: 0.5,
            },
        ];
        assert_eq!(degrees_of_freedom(&sketch, &fully_fix_line_0), Some(4));
        for extra in [
            Constraint::Parallel { a: 0, b: 1 },
            Constraint::Perpendicular { a: 0, b: 1 },
            Constraint::Equal { a: 0, b: 1 },
        ] {
            let mut with_extra = fully_fix_line_0.to_vec();
            with_extra.push(extra);
            assert_eq!(
                degrees_of_freedom(&sketch, &with_extra),
                Some(3),
                "{extra:?} must remove exactly one DOF"
            );
        }

        // Equal circles: two circles (6 params), radii tied -> 5 DOF.
        let mut circles = Sketch::new();
        circles.push(Entity::Circle {
            center: Vec2::new(0.0, 0.0),
            radius: 1.0,
        });
        circles.push(Entity::Circle {
            center: Vec2::new(3.0, 1.0),
            radius: 2.0,
        });
        assert_eq!(
            degrees_of_freedom(&circles, &[Constraint::Equal { a: 0, b: 1 }]),
            Some(5)
        );
    }

    #[test]
    fn point_on_object_drags_point_onto_diagonal_line_and_circle() {
        const COORD_TOL: f64 = 1e-9; // numeric-const: solved coordinates must match the projected point on the object
        const RESIDUAL_TOL: f64 = 1e-12; // numeric-const: tighter than default solver tolerance, so coordinates land within COORD_TOL

        // Diagonal line y = x, held fixed by its endpoints; the free
        // point starts at (2, 0) and must be dragged onto the line at
        // its projection (1, 1). A Distance to the line's start pins
        // the along-line DOF (otherwise any point of the line is a
        // solution and the landing spot is path-dependent).
        let mut sketch = Sketch::new();
        sketch.push(line(0.2, -0.1, 1.9, 2.2)); // 0: diagonal, perturbed
        sketch.push(Entity::Point(Vec2::new(2.0, 0.0))); // 1: off the line
        let constraints = [
            Constraint::Fix {
                entity: 0,
                point: PointRef::Start,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Fix {
                entity: 0,
                point: PointRef::End,
                x: 2.0,
                y: 2.0,
            },
            Constraint::PointOnObject {
                entity: 1,
                point: PointRef::Start,
                object: 0,
            },
            Constraint::Distance {
                entity_a: 1,
                point_a: PointRef::Start,
                entity_b: 0,
                point_b: PointRef::Start,
                value: std::f64::consts::SQRT_2,
            },
        ];
        let options = SolverOptions {
            tolerance: RESIDUAL_TOL,
            ..SolverOptions::default()
        };
        let (solved, report) =
            solve_with_options(&sketch, &constraints, &options).expect("point-on-line solves");
        assert!(report.converged);
        assert!(
            report.final_residual_norm < 1e-9, // numeric-const: solved residual must be at coordinate tolerance scale
            "residual {}",
            report.final_residual_norm
        );
        let Entity::Point(p) = solved.entities[1] else {
            panic!("expected point");
        };
        assert!(
            close_point(p, Vec2::new(1.0, 1.0), COORD_TOL),
            "point dragged to its projection on y = x, got {p:?}"
        );

        // Circle centred at the origin with radius 2, held fixed; the
        // free point starts inside it at (1, 0) and must be dragged
        // out onto the circle at (2, 0). A Distance to a second fixed
        // point at (0, 3) (value sqrt(13) = |(2,0)-(0,3)|) pins the
        // around-the-circle DOF, as in the line scenario.
        let mut sketch = Sketch::new();
        sketch.push(Entity::Circle {
            center: Vec2::new(0.3, -0.2),
            radius: 1.0,
        }); // 0: circle, perturbed
        sketch.push(Entity::Point(Vec2::new(1.0, 0.0))); // 1: inside the circle
        sketch.push(Entity::Point(Vec2::new(2.5, 2.5))); // 2: reference point, perturbed
        let constraints = [
            Constraint::Fix {
                entity: 0,
                point: PointRef::Center,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Radius {
                entity: 0,
                value: 2.0,
            },
            Constraint::PointOnObject {
                entity: 1,
                point: PointRef::Start,
                object: 0,
            },
            Constraint::Fix {
                entity: 2,
                point: PointRef::Start,
                x: 0.0,
                y: 3.0,
            },
            Constraint::Distance {
                entity_a: 1,
                point_a: PointRef::Start,
                entity_b: 2,
                point_b: PointRef::Start,
                value: 13.0f64.sqrt(),
            },
        ];
        let (solved, report) =
            solve_with_options(&sketch, &constraints, &options).expect("point-on-circle solves");
        assert!(report.converged);
        assert!(
            report.final_residual_norm < 1e-9, // numeric-const: solved residual must be at coordinate tolerance scale
            "residual {}",
            report.final_residual_norm
        );
        let Entity::Point(p) = solved.entities[1] else {
            panic!("expected point");
        };
        let Entity::Circle { center, radius } = solved.entities[0] else {
            panic!("expected circle");
        };
        assert!(
            close_point(p, Vec2::new(2.0, 0.0), COORD_TOL),
            "point dragged onto the circle at (2, 0), got {p:?}"
        );
        assert!(
            (p.distance(center) - radius).abs() < COORD_TOL, // numeric-const: point must lie on the circle within coordinate tolerance
            "point-circle distance {} vs radius {radius}",
            p.distance(center)
        );
    }

    #[test]
    fn point_on_object_validation_errors() {
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(1.0, 1.0))); // 0
        sketch.push(line(0.0, 0.0, 2.0, 0.0)); // 1

        // Object is a Point entity: rejected.
        let bad_object = [Constraint::PointOnObject {
            entity: 0,
            point: PointRef::Start,
            object: 0,
        }];
        assert!(matches!(
            solve(&sketch, &bad_object),
            Err(SolveError::InvalidEntityKind {
                entity: 0,
                constraint: "point-on-object"
            })
        ));
        assert_eq!(degrees_of_freedom(&sketch, &bad_object), None);
        assert!(matches!(
            degrees_of_freedom_result(&sketch, &bad_object),
            Err(SolveError::InvalidEntityKind { .. })
        ));

        // Dangling object and dangling point entity.
        let dangling_object = [Constraint::PointOnObject {
            entity: 0,
            point: PointRef::Start,
            object: 99,
        }];
        assert!(matches!(
            solve(&sketch, &dangling_object),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
        let dangling_point = [Constraint::PointOnObject {
            entity: 99,
            point: PointRef::Start,
            object: 1,
        }];
        assert!(matches!(
            solve(&sketch, &dangling_point),
            Err(SolveError::DanglingEntity { entity: 99 })
        ));
        assert_eq!(degrees_of_freedom(&sketch, &dangling_object), None);
    }

    #[test]
    fn dof_drops_by_one_with_point_on_object() {
        // Point + line (6 params): point-on-line removes exactly one
        // DOF at a generic position.
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(1.0, 1.0)));
        sketch.push(line(0.0, 0.0, 2.0, 0.5));
        assert_eq!(degrees_of_freedom(&sketch, &[]), Some(6));
        assert_eq!(
            degrees_of_freedom(
                &sketch,
                &[Constraint::PointOnObject {
                    entity: 0,
                    point: PointRef::Start,
                    object: 1,
                }]
            ),
            Some(5)
        );

        // Point + circle (5 params): point-on-circle removes one.
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(1.0, 1.0)));
        sketch.push(Entity::Circle {
            center: Vec2::ZERO,
            radius: 2.0,
        });
        assert_eq!(
            degrees_of_freedom(
                &sketch,
                &[Constraint::PointOnObject {
                    entity: 0,
                    point: PointRef::Start,
                    object: 1,
                }]
            ),
            Some(4)
        );
    }

    #[test]
    fn symmetric_about_diagonal_pins_square_and_about_point_drags_mirror() {
        const COORD_TOL: f64 = 1e-9; // numeric-const: solved coordinates must match the target square / mirror point
        const RESIDUAL_TOL: f64 = 1e-12; // numeric-const: tighter than default solver tolerance, so coordinates land within COORD_TOL
        use PointRef::{End, Start};

        // Target square (0,0)-(4,0)-(4,4)-(0,4) plus a separate
        // diagonal axis line (0,0)-(4,4), all perturbed. The bottom
        // side is anchored and sized; H/V + coincident corners leave
        // a rectangle (w, h) free, and the Symmetric row between the
        // bottom-right corner (4, 0) and the top-left corner (0, 4)
        // across the diagonal y = x (reflection swaps the corners,
        // forcing w = h) is what pins it to the square.
        let mut sketch = Sketch::new();
        sketch.push(line(0.2, -0.1, 3.9, 4.2)); // 0: diagonal axis
        sketch.push(line(0.3, -0.2, 4.2, 0.3)); // 1: bottom
        sketch.push(line(3.9, 0.2, 4.3, 4.1)); // 2: right
        sketch.push(line(4.2, 3.9, -0.3, 4.3)); // 3: top
        sketch.push(line(0.2, 4.2, -0.2, 0.2)); // 4: left
        let constraints = vec![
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
                entity_b: 4,
                point_b: Start,
            },
            Constraint::Coincident {
                entity_a: 4,
                point_a: End,
                entity_b: 1,
                point_b: Start,
            },
            Constraint::Fix {
                entity: 0,
                point: Start,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Fix {
                entity: 0,
                point: End,
                x: 4.0,
                y: 4.0,
            },
            Constraint::Fix {
                entity: 1,
                point: Start,
                x: 0.0,
                y: 0.0,
            },
            Constraint::Horizontal(1),
            Constraint::Horizontal(3),
            Constraint::Vertical(2),
            Constraint::Vertical(4),
            Constraint::Distance {
                entity_a: 1,
                point_a: Start,
                entity_b: 1,
                point_b: End,
                value: 4.0,
            },
            // Bottom-right and top-left corners mirror across y = x.
            Constraint::Symmetric {
                a: (1, End),
                b: (3, End),
                axis: SymmetricAxis::Line(0),
            },
        ];
        let options = SolverOptions {
            tolerance: RESIDUAL_TOL,
            ..SolverOptions::default()
        };
        let (solved, report) =
            solve_with_options(&sketch, &constraints, &options).expect("symmetric square solves");
        assert!(report.converged);
        assert!(
            report.final_residual_norm < 1e-9, // numeric-const: solved residual must be at coordinate tolerance scale
            "residual {}",
            report.final_residual_norm
        );
        let expected_diag_start = Vec2::new(0.0, 0.0);
        let expected_diag_end = Vec2::new(4.0, 4.0);
        let corners = [
            (Vec2::new(0.0, 0.0), Vec2::new(4.0, 0.0)), // bottom
            (Vec2::new(4.0, 0.0), Vec2::new(4.0, 4.0)), // right
            (Vec2::new(4.0, 4.0), Vec2::new(0.0, 4.0)), // top
            (Vec2::new(0.0, 4.0), Vec2::new(0.0, 0.0)), // left
        ];
        let Entity::Line { start, end } = solved.entities[0] else {
            panic!("expected diagonal line");
        };
        assert!(
            close_point(start, expected_diag_start, COORD_TOL),
            "diag {start:?}"
        );
        assert!(
            close_point(end, expected_diag_end, COORD_TOL),
            "diag {end:?}"
        );
        for (i, entity) in solved.entities.iter().enumerate().skip(1) {
            let Entity::Line { start, end } = entity else {
                panic!("expected line {i}");
            };
            let (expected_start, expected_end) = corners[i - 1];
            assert!(
                close_point(*start, expected_start, COORD_TOL),
                "line {i} start {start:?}"
            );
            assert!(
                close_point(*end, expected_end, COORD_TOL),
                "line {i} end {end:?}"
            );
        }

        // Point axis: b must land at the mirror of fixed a=(4,0)
        // about fixed centre c=(2,2), i.e. at 2c - a = (0, 4).
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(4.3, -0.2))); // 0: a, perturbed
        sketch.push(Entity::Point(Vec2::new(1.8, 2.3))); // 1: c, perturbed
        sketch.push(Entity::Point(Vec2::new(0.2, 5.0))); // 2: b, perturbed
        let constraints = [
            Constraint::Fix {
                entity: 0,
                point: Start,
                x: 4.0,
                y: 0.0,
            },
            Constraint::Fix {
                entity: 1,
                point: Start,
                x: 2.0,
                y: 2.0,
            },
            Constraint::Symmetric {
                a: (0, Start),
                b: (2, Start),
                axis: SymmetricAxis::Point(1),
            },
        ];
        let (solved, report) =
            solve_with_options(&sketch, &constraints, &options).expect("point-symmetric solves");
        assert!(report.converged);
        assert!(
            report.final_residual_norm < 1e-9, // numeric-const: solved residual must be at coordinate tolerance scale
            "residual {}",
            report.final_residual_norm
        );
        let Entity::Point(b) = solved.entities[2] else {
            panic!("expected point");
        };
        assert!(
            close_point(b, Vec2::new(0.0, 4.0), COORD_TOL),
            "b mirrored to (0, 4), got {b:?}"
        );
    }

    #[test]
    fn dof_drops_by_two_with_symmetric() {
        // Line axis: two points + a line (8 params); the 2-vector
        // mirror residual removes exactly two DOF at a generic
        // position.
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(1.0, 3.0))); // a
        sketch.push(Entity::Point(Vec2::new(4.0, 0.0))); // b
        sketch.push(line(0.0, 0.0, 2.0, 2.0)); // diagonal axis
        assert_eq!(degrees_of_freedom(&sketch, &[]), Some(8));
        assert_eq!(
            degrees_of_freedom(
                &sketch,
                &[Constraint::Symmetric {
                    a: (0, PointRef::Start),
                    b: (1, PointRef::Start),
                    axis: SymmetricAxis::Line(2),
                }]
            ),
            Some(6)
        );

        // Point axis: three points (6 params) -> 4 DOF.
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(1.0, 3.0))); // a
        sketch.push(Entity::Point(Vec2::new(4.0, -1.0))); // b
        sketch.push(Entity::Point(Vec2::new(2.0, 1.0))); // c
        assert_eq!(degrees_of_freedom(&sketch, &[]), Some(6));
        assert_eq!(
            degrees_of_freedom(
                &sketch,
                &[Constraint::Symmetric {
                    a: (0, PointRef::Start),
                    b: (1, PointRef::Start),
                    axis: SymmetricAxis::Point(2),
                }]
            ),
            Some(4)
        );
    }

    #[test]
    fn symmetric_validation_errors() {
        let mut sketch = Sketch::new();
        sketch.push(Entity::Point(Vec2::new(1.0, 3.0))); // 0: a
        sketch.push(Entity::Point(Vec2::new(3.0, 1.0))); // 1: b
        sketch.push(line(0.0, 0.0, 2.0, 2.0)); // 2: diagonal line
        sketch.push(Entity::Circle {
            center: Vec2::new(2.0, 2.0),
            radius: 1.0,
        }); // 3: circle

        // Invalid point reference on a (Coincident-style check_point).
        let bad_a = [Constraint::Symmetric {
            a: (0, PointRef::End),
            b: (1, PointRef::Start),
            axis: SymmetricAxis::Line(2),
        }];
        assert!(matches!(
            solve(&sketch, &bad_a),
            Err(SolveError::InvalidPointRef {
                entity: 0,
                point_ref: PointRef::End
            })
        ));
        assert_eq!(degrees_of_freedom(&sketch, &bad_a), None);

        // Dangling b, dangling axes.
        for constraint in [
            Constraint::Symmetric {
                a: (0, PointRef::Start),
                b: (99, PointRef::Start),
                axis: SymmetricAxis::Line(2),
            },
            Constraint::Symmetric {
                a: (0, PointRef::Start),
                b: (1, PointRef::Start),
                axis: SymmetricAxis::Line(99),
            },
            Constraint::Symmetric {
                a: (0, PointRef::Start),
                b: (1, PointRef::Start),
                axis: SymmetricAxis::Point(99),
            },
        ] {
            assert!(matches!(
                solve(&sketch, &[constraint]),
                Err(SolveError::DanglingEntity { entity: 99 })
            ));
            assert_eq!(degrees_of_freedom(&sketch, &[constraint]), None);
        }

        // Line axis on a circle, and point axis on a line.
        let bad_line_axis = [Constraint::Symmetric {
            a: (0, PointRef::Start),
            b: (1, PointRef::Start),
            axis: SymmetricAxis::Line(3),
        }];
        assert!(matches!(
            solve(&sketch, &bad_line_axis),
            Err(SolveError::InvalidEntityKind {
                entity: 3,
                constraint: "symmetric"
            })
        ));
        let bad_point_axis = [Constraint::Symmetric {
            a: (0, PointRef::Start),
            b: (1, PointRef::Start),
            axis: SymmetricAxis::Point(2),
        }];
        assert!(matches!(
            solve(&sketch, &bad_point_axis),
            Err(SolveError::InvalidEntityKind {
                entity: 2,
                constraint: "symmetric"
            })
        ));
        assert!(matches!(
            degrees_of_freedom_result(&sketch, &bad_point_axis),
            Err(SolveError::InvalidEntityKind { .. })
        ));
    }

    #[test]
    fn distance_x_pins_rectangle_width_and_distance_y_height() {
        const COORD_TOL: f64 = 1e-9; // numeric-const: solved coordinates must match the target rectangle
        const RESIDUAL_TOL: f64 = 1e-12; // numeric-const: tighter than default solver tolerance, so coordinates land within COORD_TOL
        use PointRef::{End, Start};
        // Target: (0,0)-(10,0)-(10,6)-(0,6). Width comes only from a
        // signed DistanceX (ordered end -> start, so the target is
        // -10) and height only from a DistanceY; no Distance rows.
        let mut sketch = Sketch::new();
        sketch.push(line(0.4, -0.3, 10.6, 0.5)); // bottom 0
        sketch.push(line(9.5, 0.2, 10.4, 6.6)); // right 1
        sketch.push(line(10.7, 5.5, -0.5, 6.4)); // top 2
        sketch.push(line(0.3, 6.8, -0.4, -0.6)); // left 3
        let constraints = vec![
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
            // Width: start.x - end.x = -10 (signed, negative target).
            Constraint::DistanceX {
                a: (0, End),
                b: (0, Start),
                value: -10.0,
            },
            // Height: end.y - start.y = 6 along the right side.
            Constraint::DistanceY {
                a: (1, Start),
                b: (1, End),
                value: 6.0,
            },
            Constraint::Fix {
                entity: 0,
                point: Start,
                x: 0.0,
                y: 0.0,
            },
        ];
        let options = SolverOptions {
            tolerance: RESIDUAL_TOL,
            ..SolverOptions::default()
        };
        let (solved, report) =
            solve_with_options(&sketch, &constraints, &options).expect("distance-x/y rectangle");
        assert!(report.converged);
        assert!(
            report.final_residual_norm < 1e-9, // numeric-const: solved residual must be at coordinate tolerance scale
            "residual {}",
            report.final_residual_norm
        );
        let expected = [
            Vec2::new(0.0, 0.0),
            Vec2::new(10.0, 0.0),
            Vec2::new(10.0, 6.0),
            Vec2::new(0.0, 6.0),
        ];
        for (i, entity) in solved.entities.iter().enumerate() {
            let Entity::Line { start, end } = entity else {
                panic!("expected line {i}");
            };
            assert!(
                close_point(*start, expected[i], COORD_TOL),
                "line {i} start {start:?}"
            );
            assert!(
                close_point(*end, expected[(i + 1) % 4], COORD_TOL),
                "line {i} end {end:?}"
            );
        }
    }

    #[test]
    fn distance_x_y_validation_errors_and_dof() {
        let mut sketch = Sketch::new();
        sketch.push(line(0.0, 0.0, 2.0, 3.0)); // 0
        sketch.push(Entity::Point(Vec2::new(1.0, 1.0))); // 1

        // Bad point references (mirroring Distance): Center on a line,
        // End on a point entity.
        for constraint in [
            Constraint::DistanceX {
                a: (0, PointRef::Center),
                b: (0, PointRef::End),
                value: 1.0,
            },
            Constraint::DistanceY {
                a: (1, PointRef::Start),
                b: (1, PointRef::End),
                value: 1.0,
            },
        ] {
            assert!(matches!(
                solve(&sketch, &[constraint]),
                Err(SolveError::InvalidPointRef { .. })
            ));
            assert_eq!(degrees_of_freedom(&sketch, &[constraint]), None);
        }
        // Dangling entities on either side.
        for constraint in [
            Constraint::DistanceX {
                a: (99, PointRef::Start),
                b: (0, PointRef::End),
                value: 1.0,
            },
            Constraint::DistanceY {
                a: (0, PointRef::Start),
                b: (99, PointRef::Start),
                value: 1.0,
            },
        ] {
            assert!(matches!(
                solve(&sketch, &[constraint]),
                Err(SolveError::DanglingEntity { entity: 99 })
            ));
            assert!(matches!(
                degrees_of_freedom_result(&sketch, &[constraint]),
                Err(SolveError::DanglingEntity { entity: 99 })
            ));
        }
        // Non-finite signed values are rejected; negative finite ones
        // are accepted (signed offsets), unlike Distance.
        for (constraint, reported) in [
            (
                Constraint::DistanceX {
                    a: (0, PointRef::Start),
                    b: (0, PointRef::End),
                    value: f64::NAN,
                },
                "distance-x",
            ),
            (
                Constraint::DistanceY {
                    a: (0, PointRef::Start),
                    b: (0, PointRef::End),
                    value: f64::INFINITY,
                },
                "distance-y",
            ),
        ] {
            assert!(matches!(
                solve(&sketch, &[constraint]),
                Err(SolveError::InvalidValue { entity: 0, constraint: c, .. }) if c == reported
            ));
        }
        assert!(
            Constraint::DistanceX {
                a: (0, PointRef::Start),
                b: (0, PointRef::End),
                value: -2.0,
            }
            .validate(&sketch)
            .is_ok()
        );

        // Each signed axis row removes exactly one DOF (line + point
        // is 6 params): X -> 5, X+Y -> 4.
        let both = [
            Constraint::DistanceX {
                a: (0, PointRef::Start),
                b: (0, PointRef::End),
                value: 2.0,
            },
            Constraint::DistanceY {
                a: (0, PointRef::Start),
                b: (0, PointRef::End),
                value: 3.0,
            },
        ];
        assert_eq!(degrees_of_freedom(&sketch, &both[..1]), Some(5));
        assert_eq!(degrees_of_freedom(&sketch, &both), Some(4));
    }

    #[test]
    fn error_display_is_populated() {
        let errors = [
            SolveError::DanglingEntity { entity: 3 },
            SolveError::InvalidPointRef {
                entity: 1,
                point_ref: PointRef::End,
            },
            SolveError::InvalidEntityKind {
                entity: 2,
                constraint: "horizontal",
            },
            SolveError::InvalidValue {
                entity: 2,
                constraint: "radius",
                value: -1.0,
            },
            SolveError::InvalidParameterCount {
                expected: 4,
                actual: 3,
            },
            SolveError::Singular,
            SolveError::NotConverged {
                iterations: 100,
                final_residual_norm: 7.07,
            },
        ];
        for error in &errors {
            assert!(!format!("{error}").is_empty());
            let _: &dyn std::error::Error = error;
        }
    }
}
