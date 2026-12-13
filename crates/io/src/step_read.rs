//! STEP AP214 import for the analytic subset written by [`super::step`].
//!
//! The reader tokenises an ISO-10303-21 file, indexes its `DATA` entities
//! by id, and interprets only the entity chain reachable from a
//! `MANIFOLD_SOLID_BREP`: closed shell → advanced faces → face bounds →
//! edge loops → oriented edges → edge curves → vertices and
//! line/circle/ellipse curves, and plane/cylindrical/conical/spherical/toroidal
//! surfaces. `EDGE_CURVE`s may also reference a `SURFACE_CURVE` or
//! `SEAM_CURVE` wrapper (as OCCT writes for almost every edge): the
//! wrapper's master curve (argument 1) is used and its pcurve list and
//! curve-equality enumeration are ignored. A `VERTEX_LOOP` bound is
//! handled two ways, determined by inspecting real OCCT output: beside
//! an `EDGE_LOOP` bound it is dropped (a single-vertex loop bounds no
//! area), and as the *sole* bound of a spherical face — OCCT's whole
//! sphere, one face whose only bound is a vertex loop at a pole, with
//! no edge loop at all — the face is expanded to the eight octant faces
//! of the same sphere (see `whole_sphere_faces`). Product,
//! representation and unit scaffolding entities are ignored. Anything
//! reachable that falls outside that subset (other surface or curve
//! types, open shells) is reported as [`StepReadError::Unsupported`].
//!
//! Sense conventions mirror the writer (see `docs/STEP.md`):
//!
//! - `EDGE_CURVE(edge_start, edge_end, curve, same_sense)` becomes a
//!   Plumb edge with `v0 = edge_start`, `v1 = edge_end`, `t0` the curve
//!   parameter of `v0` and `t1` that of `v1`; `same_sense` records
//!   whether the parameter increases from `v0` to `v1`, and for circles
//!   and ellipses it selects the sign of the eccentric-angle sweep from
//!   `v0` to `v1`.
//! - An `ORIENTED_EDGE` with orientation `.T.` traverses its edge curve
//!   from `edge_start` to `edge_end`, i.e. from Plumb `v0` to `v1` —
//!   exactly Plumb's coedge sense. (The `EDGE_CURVE` `same_sense` plays
//!   no role here: it relates the edge direction to the *curve*
//!   parameter, whereas both the oriented edge and the Plumb coedge
//!   relate a loop traversal to the *edge* direction.)
//! - A `FACE_BOUND` orientation of `.F.` means the `EDGE_LOOP` traversal
//!   as listed runs *opposite* to Plumb's loop convention for the face
//!   (outer loop counter-clockwise, hole loop clockwise, both about the
//!   effective face normal), so the loop is reversed (order reversed,
//!   every coedge sense flipped). This is not hypothetical: OCCT writes
//!   e.g. a box face with `same_sense` `.F.` and bound orientation `.F.`
//!   whose listed traversal is counter-clockwise about the *surface*
//!   normal — clockwise about the outward normal — and only the reversal
//!   makes neighbouring faces traverse their shared edge oppositely.
//!   (Orientation `.T.` keeps the listed traversal, for outer and hole
//!   bounds alike.)
//! - `ADVANCED_FACE(..., same_sense)` passes `same_sense` through.
//!   Bound orientation is not needed again: Plumb stores every loop in
//!   loop order, with the outer loop first.
//!
//! The resulting B-rep is validated before it is returned; a file whose
//! geometry does not form a valid solid yields
//! [`StepReadError::Invalid`], never a silently invalid B-rep.

use std::collections::{BTreeMap, HashMap};
use std::fmt;

use plumb_geom::{Circle, Cone, Cylinder, Ellipse, Line, Plane, Sphere, Torus};
use plumb_math::{Tol, Vec3};
use plumb_topo::{
    Brep, BrepBuilder, CurveGeom, CurveId, EdgeId, FaceId, LoopId, SurfaceGeom, SurfaceId,
    VertexId, validate,
};

/// Errors produced by the STEP reader.
#[derive(Clone, Debug, PartialEq)]
pub enum StepReadError {
    /// The input is not well-formed ISO-10303-21.
    Parse {
        /// 1-based line at which parsing failed.
        line: usize,
        /// What went wrong.
        message: String,
    },
    /// A reachable entity is outside the supported AP214 subset.
    Unsupported {
        /// The entity, e.g. `#42 TOROIDAL_SURFACE`.
        entity: String,
    },
    /// An entity references an `#id` the file never defines.
    DanglingReference {
        /// The undefined entity id.
        id: u32,
    },
    /// The entities parse but do not form a supported, valid solid
    /// (bad arguments, inconsistent senses, failed validation, ...).
    Invalid {
        /// What is wrong.
        message: String,
    },
}

impl fmt::Display for StepReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Parse { line, message } => {
                write!(f, "STEP parse error at line {line}: {message}")
            }
            Self::Unsupported { entity } => write!(f, "unsupported STEP entity: {entity}"),
            Self::DanglingReference { id } => {
                write!(f, "STEP entity #{id} is referenced but not defined")
            }
            Self::Invalid { message } => write!(f, "invalid STEP solid: {message}"),
        }
    }
}

impl std::error::Error for StepReadError {}

fn invalid(message: impl Into<String>) -> StepReadError {
    StepReadError::Invalid {
        message: message.into(),
    }
}

fn unsupported(entity: impl Into<String>) -> StepReadError {
    StepReadError::Unsupported {
        entity: entity.into(),
    }
}

// ---------------------------------------------------------------------------
// Tokeniser
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq)]
enum TokenKind {
    Ident(String),
    Str(String),
    Number(f64),
    Ref(u32),
    /// `.NAME.` (enumerations such as `.T.`).
    Enum(String),
    LParen,
    RParen,
    Comma,
    Semi,
    Eq,
    Star,
    Dollar,
}

#[derive(Clone, Debug)]
struct Token {
    kind: TokenKind,
    line: usize,
}

fn parse_err(line: usize, message: impl Into<String>) -> StepReadError {
    StepReadError::Parse {
        line,
        message: message.into(),
    }
}

fn tokenize(input: &str) -> Result<Vec<Token>, StepReadError> {
    let chars: Vec<char> = input.chars().collect();
    let mut tokens = Vec::new();
    let mut i = 0_usize;
    let mut line = 1_usize;
    while i < chars.len() {
        let c = chars[i];
        match c {
            '\n' => {
                line += 1;
                i += 1;
            }
            c if c.is_whitespace() => i += 1,
            '/' if chars.get(i + 1) == Some(&'*') => {
                // Block comment; STEP comments do not nest.
                i += 2;
                let mut closed = false;
                while i < chars.len() {
                    if chars[i] == '\n' {
                        line += 1;
                    }
                    if chars[i] == '*' && chars.get(i + 1) == Some(&'/') {
                        i += 2;
                        closed = true;
                        break;
                    }
                    i += 1;
                }
                if !closed {
                    return Err(parse_err(line, "unterminated comment"));
                }
            }
            '(' => {
                tokens.push(Token {
                    kind: TokenKind::LParen,
                    line,
                });
                i += 1;
            }
            ')' => {
                tokens.push(Token {
                    kind: TokenKind::RParen,
                    line,
                });
                i += 1;
            }
            ',' => {
                tokens.push(Token {
                    kind: TokenKind::Comma,
                    line,
                });
                i += 1;
            }
            ';' => {
                tokens.push(Token {
                    kind: TokenKind::Semi,
                    line,
                });
                i += 1;
            }
            '=' => {
                tokens.push(Token {
                    kind: TokenKind::Eq,
                    line,
                });
                i += 1;
            }
            '*' => {
                tokens.push(Token {
                    kind: TokenKind::Star,
                    line,
                });
                i += 1;
            }
            '$' => {
                tokens.push(Token {
                    kind: TokenKind::Dollar,
                    line,
                });
                i += 1;
            }
            '\'' => {
                let start_line = line;
                i += 1;
                let mut text = String::new();
                let mut closed = false;
                while i < chars.len() {
                    if chars[i] == '\n' {
                        line += 1;
                    }
                    if chars[i] == '\'' {
                        if chars.get(i + 1) == Some(&'\'') {
                            text.push('\'');
                            i += 2;
                        } else {
                            i += 1;
                            closed = true;
                            break;
                        }
                    } else {
                        text.push(chars[i]);
                        i += 1;
                    }
                }
                if !closed {
                    return Err(parse_err(start_line, "unterminated string literal"));
                }
                tokens.push(Token {
                    kind: TokenKind::Str(text),
                    line: start_line,
                });
            }
            '#' | '@' => {
                let start_line = line;
                i += 1;
                let mut digits = String::new();
                while let Some(&d) = chars.get(i) {
                    if d.is_ascii_digit() {
                        digits.push(d);
                        i += 1;
                    } else {
                        break;
                    }
                }
                let id: u32 = digits
                    .parse()
                    .map_err(|_| parse_err(start_line, "malformed entity reference"))?;
                tokens.push(Token {
                    kind: TokenKind::Ref(id),
                    line: start_line,
                });
            }
            '.' if chars.get(i + 1).is_some_and(|d| d.is_ascii_digit()) => {
                let (value, next) = scan_number(&chars, i, line)?;
                tokens.push(Token {
                    kind: TokenKind::Number(value),
                    line,
                });
                i = next;
            }
            '.' => {
                // Enumeration literal: .NAME.
                let start_line = line;
                i += 1;
                let mut name = String::new();
                while let Some(&d) = chars.get(i) {
                    if d.is_ascii_alphanumeric() || d == '_' || d == '-' {
                        name.push(d);
                        i += 1;
                    } else {
                        break;
                    }
                }
                if name.is_empty() || chars.get(i) != Some(&'.') {
                    return Err(parse_err(start_line, "malformed enumeration literal"));
                }
                i += 1;
                tokens.push(Token {
                    kind: TokenKind::Enum(name),
                    line: start_line,
                });
            }
            c if c.is_ascii_digit()
                || ((c == '-' || c == '+')
                    && chars
                        .get(i + 1)
                        .is_some_and(|d| d.is_ascii_digit() || *d == '.')) =>
            {
                let (value, next) = scan_number(&chars, i, line)?;
                tokens.push(Token {
                    kind: TokenKind::Number(value),
                    line,
                });
                i = next;
            }
            c if c.is_ascii_alphabetic() || c == '_' => {
                let start_line = line;
                let mut name = String::new();
                while let Some(&d) = chars.get(i) {
                    if d.is_ascii_alphanumeric() || d == '_' {
                        name.push(d);
                        i += 1;
                    } else if d == '-'
                        && chars.get(i + 1).is_some_and(|n| n.is_ascii_alphanumeric())
                    {
                        name.push(d);
                        i += 1;
                    } else {
                        break;
                    }
                }
                tokens.push(Token {
                    kind: TokenKind::Ident(name),
                    line: start_line,
                });
            }
            other => {
                return Err(parse_err(line, format!("unexpected character {other:?}")));
            }
        }
    }
    Ok(tokens)
}

/// Scan a Part 21 number starting at `start`; returns the value and the
/// index just past it.
fn scan_number(chars: &[char], start: usize, line: usize) -> Result<(f64, usize), StepReadError> {
    let mut i = start;
    let mut text = String::new();
    if matches!(chars.get(i), Some('-' | '+')) {
        text.push(chars[i]);
        i += 1;
    }
    while chars.get(i).is_some_and(|c| c.is_ascii_digit()) {
        text.push(chars[i]);
        i += 1;
    }
    if chars.get(i) == Some(&'.') {
        text.push('.');
        i += 1;
        while chars.get(i).is_some_and(|c| c.is_ascii_digit()) {
            text.push(chars[i]);
            i += 1;
        }
    }
    if matches!(chars.get(i), Some('E' | 'e')) {
        text.push('E');
        i += 1;
        if matches!(chars.get(i), Some('-' | '+')) {
            text.push(chars[i]);
            i += 1;
        }
        let mut digits = 0_usize;
        while chars.get(i).is_some_and(|c| c.is_ascii_digit()) {
            text.push(chars[i]);
            i += 1;
            digits += 1;
        }
        if digits == 0 {
            return Err(parse_err(line, "malformed exponent in number"));
        }
    }
    text.parse::<f64>()
        .map(|value| (value, i))
        .map_err(|_| parse_err(line, format!("malformed number {text:?}")))
}

// ---------------------------------------------------------------------------
// Parser: token stream -> generic entity values
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq)]
enum Value {
    Ref(u32),
    Number(f64),
    Str(String),
    Bool(bool),
    Enum(String),
    Ident(String),
    /// `*` (derived) or `$` (omitted optional argument).
    Omitted,
    List(Vec<Value>),
    /// A nested typed value such as `LENGTH_MEASURE(1.0)`.
    Call(String, Vec<Value>),
}

#[derive(Clone, Debug)]
struct RawEntity {
    /// One entry for a simple entity, several for a complex `( A() B() )`.
    calls: Vec<(String, Vec<Value>)>,
}

struct Parser {
    tokens: Vec<Token>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.pos)
    }

    fn here(&self) -> usize {
        self.peek()
            .map_or_else(|| self.tokens.last().map_or(1, |t| t.line), |t| t.line)
    }

    fn bump(&mut self) -> Option<Token> {
        let token = self.tokens.get(self.pos).cloned();
        if token.is_some() {
            self.pos += 1;
        }
        token
    }

    fn err(&self, message: impl Into<String>) -> StepReadError {
        parse_err(self.here(), message)
    }

    fn expect(&mut self, kind: &TokenKind, what: &str) -> Result<(), StepReadError> {
        match self.bump() {
            Some(token) if &token.kind == kind => Ok(()),
            _ => Err(self.err(format!("expected {what}"))),
        }
    }

    /// Parse the `DATA` section into an id → entity map. Header content
    /// before `DATA` is skipped.
    fn parse_data(&mut self) -> Result<BTreeMap<u32, RawEntity>, StepReadError> {
        let data_index = self
            .tokens
            .iter()
            .position(|t| matches!(&t.kind, TokenKind::Ident(name) if name == "DATA"));
        let Some(data_index) = data_index else {
            return Err(parse_err(1, "missing DATA section"));
        };
        self.pos = data_index + 1;
        let _ = self.bump_if_semi();
        let mut entities = BTreeMap::new();
        loop {
            match self.peek().map(|t| &t.kind) {
                None => {
                    return Err(self.err("truncated input: DATA section is not terminated"));
                }
                Some(TokenKind::Ident(name)) if name == "ENDSEC" => {
                    self.pos += 1;
                    break;
                }
                Some(TokenKind::Ref(id)) => {
                    let id = *id;
                    self.pos += 1;
                    self.expect(&TokenKind::Eq, "'=' after entity id")?;
                    let calls = self.parse_rhs()?;
                    self.expect(&TokenKind::Semi, "';' after entity")?;
                    if entities.insert(id, RawEntity { calls }).is_some() {
                        return Err(parse_err(self.here(), format!("duplicate entity #{id}")));
                    }
                }
                Some(other) => {
                    return Err(self.err(format!(
                        "expected entity definition or ENDSEC, found {other:?}"
                    )));
                }
            }
        }
        Ok(entities)
    }

    fn bump_if_semi(&mut self) -> Result<(), StepReadError> {
        if matches!(self.peek().map(|t| &t.kind), Some(TokenKind::Semi)) {
            self.pos += 1;
            Ok(())
        } else {
            Err(self.err("expected ';' after DATA"))
        }
    }

    fn parse_rhs(&mut self) -> Result<Vec<(String, Vec<Value>)>, StepReadError> {
        match self.peek().map(|t| t.kind.clone()) {
            Some(TokenKind::Ident(_)) => Ok(vec![self.parse_call()?]),
            Some(TokenKind::LParen) => {
                self.pos += 1;
                let mut calls = Vec::new();
                loop {
                    match self.peek().map(|t| &t.kind) {
                        None => {
                            return Err(self.err("truncated input: unterminated complex entity"));
                        }
                        Some(TokenKind::RParen) => {
                            self.pos += 1;
                            break;
                        }
                        Some(TokenKind::Ident(_)) => calls.push(self.parse_call()?),
                        Some(other) => {
                            return Err(self.err(format!(
                                "expected entity type in complex entity, found {other:?}"
                            )));
                        }
                    }
                }
                if calls.is_empty() {
                    return Err(self.err("empty complex entity"));
                }
                Ok(calls)
            }
            _ => Err(self.err("expected entity type after '='")),
        }
    }

    fn parse_call(&mut self) -> Result<(String, Vec<Value>), StepReadError> {
        let name = match self.bump() {
            Some(Token {
                kind: TokenKind::Ident(name),
                ..
            }) => name,
            _ => return Err(self.err("expected entity type name")),
        };
        self.expect(&TokenKind::LParen, "'(' after entity type")?;
        let args = self.parse_args()?;
        Ok((name, args))
    }

    /// Parse comma-separated values up to and including the closing `)`.
    fn parse_args(&mut self) -> Result<Vec<Value>, StepReadError> {
        let mut args = Vec::new();
        if matches!(self.peek().map(|t| &t.kind), Some(TokenKind::RParen)) {
            self.pos += 1;
            return Ok(args);
        }
        loop {
            args.push(self.parse_value(0)?);
            match self.peek().map(|t| &t.kind) {
                Some(TokenKind::Comma) => self.pos += 1,
                Some(TokenKind::RParen) => {
                    self.pos += 1;
                    return Ok(args);
                }
                None => return Err(self.err("truncated input: expected ',' or ')'")),
                Some(other) => {
                    return Err(self.err(format!(
                        "expected ',' or ')' in argument list, found {other:?}"
                    )));
                }
            }
        }
    }

    fn parse_value(&mut self, depth: usize) -> Result<Value, StepReadError> {
        if depth > 256 {
            return Err(self.err("argument nesting is too deep"));
        }
        let Some(token) = self.bump() else {
            return Err(self.err("truncated input: expected a value"));
        };
        match token.kind {
            TokenKind::Ref(id) => Ok(Value::Ref(id)),
            TokenKind::Number(value) => Ok(Value::Number(value)),
            TokenKind::Str(text) => Ok(Value::Str(text)),
            TokenKind::Enum(name) if name == "T" => Ok(Value::Bool(true)),
            TokenKind::Enum(name) if name == "F" => Ok(Value::Bool(false)),
            TokenKind::Enum(name) => Ok(Value::Enum(name)),
            TokenKind::Star | TokenKind::Dollar => Ok(Value::Omitted),
            TokenKind::LParen => {
                let mut items = Vec::new();
                if matches!(self.peek().map(|t| &t.kind), Some(TokenKind::RParen)) {
                    self.pos += 1;
                    return Ok(Value::List(items));
                }
                loop {
                    items.push(self.parse_value(depth + 1)?);
                    match self.peek().map(|t| &t.kind) {
                        Some(TokenKind::Comma) => self.pos += 1,
                        Some(TokenKind::RParen) => {
                            self.pos += 1;
                            return Ok(Value::List(items));
                        }
                        None => return Err(self.err("truncated input: unterminated list")),
                        Some(other) => {
                            return Err(
                                self.err(format!("expected ',' or ')' in list, found {other:?}"))
                            );
                        }
                    }
                }
            }
            TokenKind::Ident(name) => {
                if matches!(self.peek().map(|t| &t.kind), Some(TokenKind::LParen)) {
                    self.pos += 1;
                    let args = self.parse_args()?;
                    Ok(Value::Call(name, args))
                } else {
                    Ok(Value::Ident(name))
                }
            }
            other => Err(parse_err(
                token.line,
                format!("unexpected token {other:?} where a value was expected"),
            )),
        }
    }
}

fn parse_entities(input: &str) -> Result<BTreeMap<u32, RawEntity>, StepReadError> {
    let tokens = tokenize(input)?;
    Parser { tokens, pos: 0 }.parse_data()
}

// ---------------------------------------------------------------------------
// Value accessors
// ---------------------------------------------------------------------------

fn ref_of(value: &Value) -> Option<u32> {
    match value {
        Value::Ref(id) => Some(*id),
        _ => None,
    }
}

fn number_of(value: &Value) -> Option<f64> {
    match value {
        Value::Number(n) => Some(*n),
        Value::Call(_, args) if args.len() == 1 => number_of(&args[0]),
        _ => None,
    }
}

fn coords_of(value: &Value, what: &str) -> Result<Vec3, StepReadError> {
    let Value::List(items) = value else {
        return Err(invalid(format!("{what}: expected a coordinate list")));
    };
    let mut coords = [0.0_f64; 3];
    if !(2..=3).contains(&items.len()) {
        return Err(invalid(format!(
            "{what}: expected 2 or 3 coordinates, got {}",
            items.len()
        )));
    }
    for (slot, item) in coords.iter_mut().zip(items) {
        *slot =
            number_of(item).ok_or_else(|| invalid(format!("{what}: non-numeric coordinate")))?;
    }
    let point = Vec3::new(coords[0], coords[1], coords[2]);
    if !point.is_finite() {
        return Err(invalid(format!("{what}: non-finite coordinates")));
    }
    Ok(point)
}

fn refs_of(value: &Value, what: &str) -> Result<Vec<u32>, StepReadError> {
    let Value::List(items) = value else {
        return Err(invalid(format!("{what}: expected a list of references")));
    };
    items
        .iter()
        .map(|item| {
            ref_of(item).ok_or_else(|| invalid(format!("{what}: expected an entity reference")))
        })
        .collect()
}

fn last_bool(args: &[Value], what: &str) -> Result<bool, StepReadError> {
    args.iter()
        .rev()
        .find_map(|arg| match arg {
            Value::Bool(b) => Some(*b),
            _ => None,
        })
        .ok_or_else(|| invalid(format!("{what}: missing boolean argument")))
}

fn arg_at<'a>(args: &'a [Value], index: usize, what: &str) -> Result<&'a Value, StepReadError> {
    args.get(index)
        .ok_or_else(|| invalid(format!("{what}: missing argument {index}")))
}

fn ref_arg(args: &[Value], index: usize, what: &str) -> Result<u32, StepReadError> {
    ref_of(arg_at(args, index, what)?).ok_or_else(|| {
        invalid(format!(
            "{what}: argument {index} is not an entity reference"
        ))
    })
}

// ---------------------------------------------------------------------------
// Interpretation
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct Frame {
    location: Vec3,
    /// Local x-axis (the STEP ref_direction), orthonormalised.
    x: Vec3,
    /// Local y-axis: `z × x`.
    y: Vec3,
    /// Local z-axis (the STEP axis).
    z: Vec3,
}

/// `(t0, t1)` for a circle/ellipse edge from `p0` to `p1` in the frame
/// `centre + u*a*cos t + v*b*sin t` (a circle is `a == b == radius`): `t`
/// is the eccentric angle, recovered by the scaled `atan2`, unwrapped by
/// `+2π`/`−2π` against `same_sense` — including a whole turn when the
/// edge is closed (`closed`, i.e. `v0 == v1`).
#[allow(clippy::too_many_arguments)]
fn eccentric_range(
    center: Vec3,
    u_axis: Vec3,
    v_axis: Vec3,
    a: f64,
    b: f64,
    p0: Vec3,
    p1: Vec3,
    closed: bool,
    same_sense: bool,
) -> (f64, f64) {
    let angle = |p: Vec3| {
        let rel = p - center;
        (rel.dot(v_axis) / b).atan2(rel.dot(u_axis) / a)
    };
    let a0 = angle(p0);
    if closed {
        let delta = if same_sense {
            std::f64::consts::TAU
        } else {
            -std::f64::consts::TAU
        };
        (a0, a0 + delta)
    } else {
        let a1 = angle(p1);
        let ccw = (a1 - a0).rem_euclid(std::f64::consts::TAU);
        let delta = if ccw == 0.0 {
            if same_sense {
                std::f64::consts::TAU
            } else {
                -std::f64::consts::TAU
            }
        } else if same_sense {
            ccw
        } else {
            ccw - std::f64::consts::TAU
        };
        (a0, a0 + delta)
    }
}

#[derive(Clone, Copy, Debug)]
struct EdgeInfo {
    id: EdgeId,
    p0: Vec3,
    p1: Vec3,
}

#[derive(Clone, Copy, Debug)]
struct BoundInfo {
    outer_typed: bool,
    /// The loop entity (`EDGE_LOOP` or `VERTEX_LOOP`) this bound names.
    loop_ref: u32,
    /// `Some` for an `EDGE_LOOP`; `None` for a `VERTEX_LOOP`, whose single
    /// vertex is kept in `vertex` instead.
    loop_id: Option<LoopId>,
    vertex: Option<VertexId>,
    area: f64,
}

#[derive(Debug)]
struct Reader {
    entities: BTreeMap<u32, RawEntity>,
    tol: Tol,
    builder: BrepBuilder,
    vertices: HashMap<u32, VertexId>,
    /// Welded vertex points, parallel to `builder.brep().vertices`.
    welded: Vec<Vec3>,
    curves: HashMap<u32, (CurveId, CurveGeom)>,
    surfaces: HashMap<u32, SurfaceId>,
    edges: HashMap<u32, EdgeInfo>,
    loops: HashMap<u32, LoopId>,
    /// The `(edge, sense)` uses of each `EDGE_LOOP` as listed, so a bound
    /// with orientation `.F.` can build the reversed loop as its own loop.
    loop_uses: HashMap<u32, Vec<(EdgeId, bool)>>,
    loop_points: HashMap<u32, Vec<Vec3>>,
    /// STEP face id → the Plumb face(s) it became. Usually one; a
    /// whole-sphere face expands to eight octant faces.
    faces: HashMap<u32, Vec<FaceId>>,
}

impl Reader {
    fn entity(&self, id: u32) -> Result<&RawEntity, StepReadError> {
        self.entities
            .get(&id)
            .ok_or(StepReadError::DanglingReference { id })
    }

    /// The arguments of the call named by one of `expected`, for entity
    /// `#id`; a different single type is `Unsupported`.
    fn args_for(&self, id: u32, expected: &[&str]) -> Result<(String, Vec<Value>), StepReadError> {
        let entity = self.entity(id)?;
        for (name, args) in &entity.calls {
            if expected.contains(&name.as_str()) {
                return Ok((name.clone(), args.clone()));
            }
        }
        let found = entity.calls.first().map_or("?", |c| c.0.as_str());
        Err(unsupported(format!("#{id} {found}")))
    }

    fn type_name(&self, id: u32) -> Result<String, StepReadError> {
        Ok(self
            .entity(id)?
            .calls
            .first()
            .map_or_else(|| "?".to_string(), |c| c.0.clone()))
    }

    fn point(&self, id: u32) -> Result<Vec3, StepReadError> {
        let (_, args) = self.args_for(id, &["CARTESIAN_POINT"])?;
        coords_of(
            arg_at(&args, 1, &format!("CARTESIAN_POINT #{id}"))?,
            &format!("CARTESIAN_POINT #{id}"),
        )
    }

    fn direction(&self, id: u32) -> Result<Vec3, StepReadError> {
        let (_, args) = self.args_for(id, &["DIRECTION"])?;
        let raw = coords_of(
            arg_at(&args, 1, &format!("DIRECTION #{id}"))?,
            &format!("DIRECTION #{id}"),
        )?;
        raw.normalized()
            .ok_or_else(|| invalid(format!("DIRECTION #{id} is the zero vector")))
    }

    /// A `VECTOR` (direction × magnitude) or a bare `DIRECTION`.
    fn vector(&self, id: u32) -> Result<Vec3, StepReadError> {
        let (name, args) = self.args_for(id, &["VECTOR", "DIRECTION"])?;
        if name == "DIRECTION" {
            return self.direction(id);
        }
        let dir_ref = ref_arg(&args, 1, &format!("VECTOR #{id}"))?;
        let magnitude = match args.get(2) {
            Some(value) => number_of(value)
                .ok_or_else(|| invalid(format!("VECTOR #{id}: missing magnitude")))?,
            None => 1.0,
        };
        if !magnitude.is_finite() || magnitude < 0.0 {
            return Err(invalid(format!("VECTOR #{id} has an invalid magnitude")));
        }
        Ok(self.direction(dir_ref)? * magnitude)
    }

    fn placement(&self, id: u32) -> Result<Frame, StepReadError> {
        let (_, args) = self.args_for(id, &["AXIS2_PLACEMENT_3D"])?;
        let what = format!("AXIS2_PLACEMENT_3D #{id}");
        let location = match args.get(1) {
            Some(Value::Ref(point)) => self.point(*point)?,
            Some(Value::List(_)) => coords_of(&args[1], &what)?,
            _ => Vec3::ZERO,
        };
        let z = match args.get(2) {
            Some(Value::Ref(axis)) => self.direction(*axis)?,
            _ => Vec3::Z,
        };
        let reference = match args.get(3) {
            Some(Value::Ref(dir)) => Some(self.direction(*dir)?),
            _ => None,
        };
        let x = match reference {
            Some(raw) => {
                let projected = raw - z * raw.dot(z);
                match projected.normalized() {
                    Some(unit) => unit,
                    None => z.orthonormal_basis().map_or(Vec3::X, |(u, _, _)| u),
                }
            }
            None => z.orthonormal_basis().map_or(Vec3::X, |(u, _, _)| u),
        };
        let y = z.cross(x);
        if !location.is_finite() || !x.is_finite() || !y.is_finite() || !z.is_finite() {
            return Err(invalid(format!("{what} has non-finite or degenerate axes")));
        }
        Ok(Frame { location, x, y, z })
    }

    /// The welded vertex for `point`, creating one if no existing vertex
    /// is coincident within `tol.len`. The builder does not weld; merging
    /// coincident points (including reader-synthesised ones, e.g. the
    /// poles/equator points of an expanded whole sphere) happens here.
    fn vertex_at(&mut self, point: Vec3) -> VertexId {
        if let Some(index) = self
            .welded
            .iter()
            .position(|existing| self.tol.same_point(point, *existing))
        {
            return VertexId(index as u32);
        }
        let fresh = self.builder.add_vertex(point, self.tol.len);
        debug_assert_eq!(fresh.index(), self.welded.len());
        self.welded.push(point);
        fresh
    }

    fn vertex(&mut self, id: u32) -> Result<VertexId, StepReadError> {
        if let Some(existing) = self.vertices.get(&id) {
            return Ok(*existing);
        }
        let (_, args) = self.args_for(id, &["VERTEX_POINT"])?;
        let point_ref = ref_arg(&args, 1, &format!("VERTEX_POINT #{id}"))?;
        let point = self.point(point_ref)?;
        let vertex_id = self.vertex_at(point);
        self.vertices.insert(id, vertex_id);
        Ok(vertex_id)
    }

    fn curve(&mut self, id: u32) -> Result<(CurveId, CurveGeom), StepReadError> {
        self.curve_inner(id, 0)
    }

    fn curve_inner(
        &mut self,
        id: u32,
        depth: usize,
    ) -> Result<(CurveId, CurveGeom), StepReadError> {
        if let Some(existing) = self.curves.get(&id) {
            return Ok(*existing);
        }
        if depth > 32 {
            return Err(invalid(format!(
                "curve entity #{id}: SURFACE_CURVE/SEAM_CURVE wrapping is nested too deeply"
            )));
        }
        let (name, args) = self.args_for(
            id,
            &["LINE", "CIRCLE", "ELLIPSE", "SURFACE_CURVE", "SEAM_CURVE"],
        )?;
        if name == "SURFACE_CURVE" || name == "SEAM_CURVE" {
            // `SURFACE_CURVE('', master_curve, (pcurve, ...), equality)`:
            // OCCT wraps almost every EDGE_CURVE geometry (and every seam)
            // this way. Use the master (3D) curve and ignore the pcurves
            // and the equality enumeration (`.PCURVE_S1.` etc.); edge ranges
            // are recovered from the 3D curve and the edge vertices, as for
            // a bare LINE/CIRCLE/ELLIPSE. Wrappers may nest, hence the recursion.
            let inner_ref = ref_arg(&args, 1, &format!("{name} #{id}"))?;
            let resolved = self.curve_inner(inner_ref, depth + 1)?;
            self.curves.insert(id, resolved);
            return Ok(resolved);
        }
        let geom = match name.as_str() {
            "LINE" => {
                let what = format!("LINE #{id}");
                let origin_ref = ref_arg(&args, 1, &what)?;
                let origin = self.point(origin_ref)?;
                let vector_ref = ref_arg(&args, 2, &what)?;
                let raw = self.vector(vector_ref)?;
                let direction = raw
                    .normalized()
                    .ok_or_else(|| invalid(format!("{what} has a zero direction")))?;
                CurveGeom::Line(Line { origin, direction })
            }
            "CIRCLE" => {
                let what = format!("CIRCLE #{id}");
                let placement_ref = ref_arg(&args, 1, &what)?;
                let frame = self.placement(placement_ref)?;
                let radius = number_of(arg_at(&args, 2, &what)?)
                    .ok_or_else(|| invalid(format!("{what}: missing radius")))?;
                if !radius.is_finite() || radius <= 0.0 {
                    return Err(invalid(format!("{what} has an invalid radius")));
                }
                CurveGeom::Circle(Circle {
                    center: frame.location,
                    u_axis: frame.x,
                    v_axis: frame.y,
                    radius,
                })
            }
            "ELLIPSE" => {
                // `ELLIPSE('', placement, semi_axis_a, semi_axis_b)`: the
                // placement ref_direction (unit) is the u-axis direction
                // and the radii are separate, so `a` runs along
                // `frame.x` and `b` along `frame.y = axis × ref_direction`.
                let what = format!("ELLIPSE #{id}");
                let placement_ref = ref_arg(&args, 1, &what)?;
                let frame = self.placement(placement_ref)?;
                let a = number_of(arg_at(&args, 2, &what)?)
                    .ok_or_else(|| invalid(format!("{what}: missing semi-axis a")))?;
                let b = number_of(arg_at(&args, 3, &what)?)
                    .ok_or_else(|| invalid(format!("{what}: missing semi-axis b")))?;
                if !a.is_finite() || a <= 0.0 || !b.is_finite() || b <= 0.0 {
                    return Err(invalid(format!("{what} has invalid semi-axes")));
                }
                CurveGeom::Ellipse(Ellipse {
                    center: frame.location,
                    u_axis: frame.x,
                    v_axis: frame.y,
                    a,
                    b,
                })
            }
            _ => unreachable!("args_for restricts the type"),
        };
        let curve_id = self.builder.add_curve(geom);
        self.curves.insert(id, (curve_id, geom));
        Ok((curve_id, geom))
    }

    fn surface(&mut self, id: u32) -> Result<SurfaceId, StepReadError> {
        if let Some(existing) = self.surfaces.get(&id) {
            return Ok(*existing);
        }
        let (name, args) = self.args_for(
            id,
            &[
                "PLANE",
                "CYLINDRICAL_SURFACE",
                "CONICAL_SURFACE",
                "SPHERICAL_SURFACE",
                "TOROIDAL_SURFACE",
            ],
        )?;
        let geom = match name.as_str() {
            "PLANE" => {
                let what = format!("PLANE #{id}");
                let placement_ref = ref_arg(&args, 1, &what)?;
                let frame = self.placement(placement_ref)?;
                SurfaceGeom::Plane(Plane {
                    origin: frame.location,
                    u_axis: frame.x,
                    v_axis: frame.y,
                })
            }
            "CYLINDRICAL_SURFACE" => {
                let what = format!("CYLINDRICAL_SURFACE #{id}");
                let placement_ref = ref_arg(&args, 1, &what)?;
                let frame = self.placement(placement_ref)?;
                let radius = number_of(arg_at(&args, 2, &what)?)
                    .ok_or_else(|| invalid(format!("{what}: missing radius")))?;
                if !radius.is_finite() || radius <= 0.0 {
                    return Err(invalid(format!("{what} has an invalid radius")));
                }
                SurfaceGeom::Cylinder(Cylinder {
                    origin: frame.location,
                    axis: frame.z,
                    radius,
                    e1: frame.x,
                    e2: frame.y,
                })
            }
            "CONICAL_SURFACE" => {
                let what = format!("CONICAL_SURFACE #{id}");
                let placement_ref = ref_arg(&args, 1, &what)?;
                let frame = self.placement(placement_ref)?;
                let radius = number_of(arg_at(&args, 2, &what)?)
                    .ok_or_else(|| invalid(format!("{what}: missing radius")))?;
                let semi_angle = number_of(arg_at(&args, 3, &what)?)
                    .ok_or_else(|| invalid(format!("{what}: missing semi-angle")))?;
                if !radius.is_finite() || radius <= 0.0 {
                    return Err(invalid(format!("{what} has an invalid radius")));
                }
                if !semi_angle.is_finite()
                    || semi_angle <= 0.0
                    || semi_angle >= std::f64::consts::FRAC_PI_2
                {
                    return Err(invalid(format!("{what} has an invalid semi-angle")));
                }
                // STEP: the placement origin lies on the axis, `radius` is
                // the radius in the placement plane and the semi-angle is
                // measured from the axis (which points away from the apex,
                // in the direction of increasing radius). The apex is
                // therefore radius/tan(semi_angle) behind the origin.
                // Plumb measures half_angle from the radial plane, so
                // half_angle = pi/2 - semi_angle (radius = axial * cot(h)
                // = axial * tan(semi_angle)).
                let axial = radius / semi_angle.tan();
                let apex = frame.location - frame.z * axial;
                if !apex.is_finite() {
                    return Err(invalid(format!("{what} has a non-finite apex")));
                }
                SurfaceGeom::Cone(Cone {
                    apex,
                    axis: frame.z,
                    half_angle: std::f64::consts::FRAC_PI_2 - semi_angle,
                    e1: frame.x,
                    e2: frame.y,
                })
            }
            "SPHERICAL_SURFACE" => {
                let what = format!("SPHERICAL_SURFACE #{id}");
                let placement_ref = ref_arg(&args, 1, &what)?;
                let frame = self.placement(placement_ref)?;
                let radius = number_of(arg_at(&args, 2, &what)?)
                    .ok_or_else(|| invalid(format!("{what}: missing radius")))?;
                if !radius.is_finite() || radius <= 0.0 {
                    return Err(invalid(format!("{what} has an invalid radius")));
                }
                SurfaceGeom::Sphere(Sphere {
                    center: frame.location,
                    radius,
                    e1: frame.x,
                    e2: frame.y,
                    axis: frame.z,
                })
            }
            "TOROIDAL_SURFACE" => {
                let what = format!("TOROIDAL_SURFACE #{id}");
                let placement_ref = ref_arg(&args, 1, &what)?;
                let frame = self.placement(placement_ref)?;
                let major = number_of(arg_at(&args, 2, &what)?)
                    .ok_or_else(|| invalid(format!("{what}: missing major radius")))?;
                let minor = number_of(arg_at(&args, 3, &what)?)
                    .ok_or_else(|| invalid(format!("{what}: missing minor radius")))?;
                if !major.is_finite() || major <= 0.0 || !minor.is_finite() || minor <= 0.0 {
                    return Err(invalid(format!("{what} has invalid radii")));
                }
                SurfaceGeom::Torus(Torus {
                    center: frame.location,
                    axis: frame.z,
                    major,
                    minor,
                    e1: frame.x,
                    e2: frame.y,
                })
            }
            _ => unreachable!("args_for restricts the type"),
        };
        let surface_id = self.builder.add_surface(geom);
        self.surfaces.insert(id, surface_id);
        Ok(surface_id)
    }

    fn edge(&mut self, id: u32) -> Result<EdgeInfo, StepReadError> {
        if let Some(existing) = self.edges.get(&id) {
            return Ok(*existing);
        }
        let (_, args) = self.args_for(id, &["EDGE_CURVE"])?;
        let what = format!("EDGE_CURVE #{id}");
        if args.len() < 5 {
            return Err(invalid(format!("{what}: expected 5 arguments")));
        }
        let start_ref = ref_arg(&args, 1, &what)?;
        let end_ref = ref_arg(&args, 2, &what)?;
        let curve_ref = ref_arg(&args, 3, &what)?;
        let same_sense = last_bool(&args, &what)?;
        let v0 = self.vertex(start_ref)?;
        let v1 = self.vertex(end_ref)?;
        let p0 = self.welded[v0.index()];
        let p1 = self.welded[v1.index()];
        let (curve_id, geom) = self.curve(curve_ref)?;
        let (t0, t1) = match geom {
            CurveGeom::Line(line) => {
                let t0 = (p0 - line.origin).dot(line.direction);
                let t1 = (p1 - line.origin).dot(line.direction);
                let delta = t1 - t0;
                if delta.abs() <= self.tol.len {
                    return Err(invalid(format!(
                        "{what}: endpoints coincide along the line"
                    )));
                }
                if (delta > 0.0) != same_sense {
                    return Err(invalid(format!(
                        "{what}: same_sense disagrees with the line direction"
                    )));
                }
                (t0, t1)
            }
            CurveGeom::Circle(circle) => eccentric_range(
                circle.center,
                circle.u_axis,
                circle.v_axis,
                circle.radius,
                circle.radius,
                p0,
                p1,
                v0 == v1,
                same_sense,
            ),
            CurveGeom::Ellipse(ellipse) => eccentric_range(
                ellipse.center,
                ellipse.u_axis,
                ellipse.v_axis,
                ellipse.a,
                ellipse.b,
                p0,
                p1,
                v0 == v1,
                same_sense,
            ),
        };
        let edge_id = self
            .builder
            .add_edge(curve_id, v0, v1, t0, t1, self.tol.len);
        let info = EdgeInfo {
            id: edge_id,
            p0,
            p1,
        };
        self.edges.insert(id, info);
        Ok(info)
    }

    /// An oriented edge use: the builder edge id, Plumb coedge sense and
    /// the traversal start point (for loop area estimation).
    fn oriented_edge(&mut self, id: u32) -> Result<(EdgeId, bool, Vec3), StepReadError> {
        let (_, args) = self.args_for(id, &["ORIENTED_EDGE"])?;
        let what = format!("ORIENTED_EDGE #{id}");
        let orientation = last_bool(&args, &what)?;
        // The referenced EDGE_CURVE is argument 3 in well-formed files;
        // fall back to the first reference naming an EDGE_CURVE.
        let mut edge_ref = args.get(3).and_then(ref_of);
        if edge_ref.is_none() {
            for arg in &args {
                if let Some(candidate) = ref_of(arg)
                    && matches!(self.type_name(candidate), Ok(name) if name == "EDGE_CURVE")
                {
                    edge_ref = Some(candidate);
                    break;
                }
            }
        }
        let Some(edge_ref) = edge_ref else {
            return Err(invalid(format!("{what}: no EDGE_CURVE reference")));
        };
        let info = self.edge(edge_ref)?;
        // Orientation relates the traversal to the edge direction
        // (edge_start -> edge_end == Plumb v0 -> v1), which is exactly
        // the Plumb coedge sense; the EDGE_CURVE same_sense (relation
        // to the curve parameter) is already encoded in (t0, t1).
        let start = if orientation { info.p0 } else { info.p1 };
        Ok((info.id, orientation, start))
    }

    /// The `(edge, sense)` uses of an `EDGE_LOOP` as listed, resolving
    /// edges and recording traversal start points, without yet adding a
    /// loop to the builder. A bound may keep the listed loop or ask for
    /// its reversal; only the chosen one is built, since an orphan loop
    /// would leave its coedges counting against the edge-use limit.
    fn edge_loop_uses(&mut self, id: u32) -> Result<Vec<(EdgeId, bool)>, StepReadError> {
        if let Some(existing) = self.loop_uses.get(&id) {
            return Ok(existing.clone());
        }
        let (_, args) = self.args_for(id, &["EDGE_LOOP"])?;
        let what = format!("EDGE_LOOP #{id}");
        let refs = refs_of(arg_at(&args, 1, &what)?, &what)?;
        if refs.is_empty() {
            return Err(invalid(format!("{what} has no oriented edges")));
        }
        let mut uses = Vec::with_capacity(refs.len());
        let mut points = Vec::with_capacity(refs.len());
        for edge_ref in refs {
            let (edge_id, sense, start) = self.oriented_edge(edge_ref)?;
            uses.push((edge_id, sense));
            points.push(start);
        }
        self.loop_uses.insert(id, uses.clone());
        self.loop_points.insert(id, points);
        Ok(uses)
    }

    fn loop_(&mut self, id: u32) -> Result<LoopId, StepReadError> {
        if let Some(existing) = self.loops.get(&id) {
            return Ok(*existing);
        }
        let uses = self.edge_loop_uses(id)?;
        let loop_id = self.builder.add_loop(&uses);
        self.loops.insert(id, loop_id);
        Ok(loop_id)
    }

    fn bound(&mut self, id: u32) -> Result<BoundInfo, StepReadError> {
        let name = self.type_name(id)?;
        let outer_typed = match name.as_str() {
            "FACE_OUTER_BOUND" => true,
            "FACE_BOUND" => false,
            other => return Err(unsupported(format!("#{id} {other}"))),
        };
        let (_, args) = self.args_for(id, &["FACE_BOUND", "FACE_OUTER_BOUND"])?;
        let what = format!("{name} #{id}");
        let loop_ref = ref_arg(&args, 1, &what)?;
        // Bound orientation `.F.` means the listed EDGE_LOOP traversal
        // runs opposite to Plumb's convention for this face (see the
        // module docs); `.T.` keeps it. The ADVANCED_FACE same_sense is
        // carried separately by `face`.
        let orientation = last_bool(&args, &what)?;
        match self.type_name(loop_ref)?.as_str() {
            "EDGE_LOOP" => {
                let loop_id = if orientation {
                    self.loop_(loop_ref)?
                } else {
                    // Build only the reversed loop (order flipped, senses
                    // flipped); the listed loop is never added, so its
                    // coedges do not orphan-count against its edges.
                    let uses = self.edge_loop_uses(loop_ref)?;
                    let reversed: Vec<(EdgeId, bool)> = uses
                        .iter()
                        .rev()
                        .map(|(edge, sense)| (*edge, !sense))
                        .collect();
                    self.builder.add_loop(&reversed)
                };
                let points = self.loop_points.get(&loop_ref).cloned().unwrap_or_default();
                Ok(BoundInfo {
                    outer_typed,
                    loop_ref,
                    loop_id: Some(loop_id),
                    vertex: None,
                    area: polygon_area(&points),
                })
            }
            "VERTEX_LOOP" => {
                // `VERTEX_LOOP('', vertex)`: a degenerate single-vertex
                // loop. Register the vertex (so a whole-sphere expansion
                // welds to it) but build no loop; `face` decides whether
                // to drop it (beside an EDGE_LOOP) or expand the face.
                let (_, loop_args) = self.args_for(loop_ref, &["VERTEX_LOOP"])?;
                let vertex_ref = ref_arg(&loop_args, 1, &format!("VERTEX_LOOP #{loop_ref}"))?;
                let vertex = self.vertex(vertex_ref)?;
                Ok(BoundInfo {
                    outer_typed,
                    loop_ref,
                    loop_id: None,
                    vertex: Some(vertex),
                    area: 0.0,
                })
            }
            other => Err(unsupported(format!("#{loop_ref} {other}"))),
        }
    }

    /// Expand a whole-sphere `ADVANCED_FACE` — OCCT writes one spherical
    /// face whose sole bound is a `VERTEX_LOOP` at a pole and which has no
    /// edges at all — into the eight octant faces of the same sphere,
    /// mirroring `plumb_topo::sphere_brep`: two poles and four equator
    /// points in the sphere's own frame, one equator circle and four
    /// meridian circles, each octant a spherical triangle. All eight
    /// faces share the imported spherical surface; their edges are shared
    /// pairwise, so the shell stays manifold. Loop order is as in
    /// `sphere_brep` (counter-clockwise about the outward normal); a face
    /// with `same_sense == false` reverses every loop.
    fn whole_sphere_faces(
        &mut self,
        surface_id: SurfaceId,
        sphere: Sphere,
        same_sense: bool,
    ) -> Vec<FaceId> {
        let quarter = std::f64::consts::FRAC_PI_2;
        let equator_dir = |index: usize| {
            let angle = quarter * index as f64;
            let (sin, cos) = angle.sin_cos();
            sphere.e1 * cos + sphere.e2 * sin
        };
        let equator_point = |index: usize| sphere.center + equator_dir(index) * sphere.radius;
        let north = self.vertex_at(sphere.center + sphere.axis * sphere.radius);
        let south = self.vertex_at(sphere.center - sphere.axis * sphere.radius);
        let equator_vertices: Vec<VertexId> =
            (0..4).map(|i| self.vertex_at(equator_point(i))).collect();

        let equator_curve = self.builder.add_curve(CurveGeom::Circle(Circle {
            center: sphere.center,
            u_axis: sphere.e1,
            v_axis: sphere.e2,
            radius: sphere.radius,
        }));
        // Create every edge once, up front, so neighbouring octants share
        // edge ids (as in `sphere_brep`); creating the "next" meridian
        // inside the face loop would duplicate it and leave the shell open.
        let mut equator_edges = Vec::with_capacity(4);
        let mut north_edges = Vec::with_capacity(4);
        let mut south_edges = Vec::with_capacity(4);
        for index in 0..4 {
            let next = (index + 1) % 4;
            let start = quarter * index as f64;
            equator_edges.push(self.builder.add_edge(
                equator_curve,
                equator_vertices[index],
                equator_vertices[next],
                start,
                start + quarter,
                self.tol.len,
            ));
            let meridian_curve = self.builder.add_curve(CurveGeom::Circle(Circle {
                center: sphere.center,
                u_axis: equator_dir(index),
                v_axis: sphere.axis,
                radius: sphere.radius,
            }));
            north_edges.push(self.builder.add_edge(
                meridian_curve,
                equator_vertices[index],
                north,
                0.0,
                quarter,
                self.tol.len,
            ));
            south_edges.push(self.builder.add_edge(
                meridian_curve,
                south,
                equator_vertices[index],
                3.0 * quarter,
                std::f64::consts::TAU,
                self.tol.len,
            ));
        }
        let reverse = |uses: &[(EdgeId, bool)]| -> Vec<(EdgeId, bool)> {
            uses.iter()
                .rev()
                .map(|(edge, sense)| (*edge, !sense))
                .collect()
        };
        let mut faces = Vec::with_capacity(8);
        for index in 0..4 {
            let next = (index + 1) % 4;
            let north_uses = [
                (equator_edges[index], true),
                (north_edges[next], true),
                (north_edges[index], false),
            ];
            let south_uses = [
                (south_edges[index], false),
                (south_edges[next], true),
                (equator_edges[index], false),
            ];
            let (north_uses, south_uses) = if same_sense {
                (north_uses.to_vec(), south_uses.to_vec())
            } else {
                (reverse(&north_uses), reverse(&south_uses))
            };
            let north_loop = self.builder.add_loop(&north_uses);
            let south_loop = self.builder.add_loop(&south_uses);
            faces.push(
                self.builder
                    .add_face(surface_id, same_sense, &[north_loop], self.tol.len),
            );
            faces.push(
                self.builder
                    .add_face(surface_id, same_sense, &[south_loop], self.tol.len),
            );
        }
        faces
    }

    /// The Plumb face(s) for STEP face `#id`: one face normally, eight
    /// octant faces for a whole-sphere face (sole `VERTEX_LOOP` bound on a
    /// spherical surface, as OCCT writes an untrimmed sphere).
    fn face(&mut self, id: u32) -> Result<Vec<FaceId>, StepReadError> {
        if let Some(existing) = self.faces.get(&id) {
            return Ok(existing.clone());
        }
        let (_, args) = self.args_for(id, &["ADVANCED_FACE"])?;
        let what = format!("ADVANCED_FACE #{id}");
        if args.len() < 4 {
            return Err(invalid(format!("{what}: expected 4 arguments")));
        }
        let bound_refs = refs_of(arg_at(&args, 1, &what)?, &what)?;
        if bound_refs.is_empty() {
            return Err(invalid(format!("{what} has no bounds")));
        }
        let surface_ref = ref_arg(&args, 2, &what)?;
        let same_sense = last_bool(&args, &what)?;
        let surface_id = self.surface(surface_ref)?;
        let mut bounds = Vec::with_capacity(bound_refs.len());
        for bound_ref in bound_refs {
            bounds.push(self.bound(bound_ref)?);
        }
        // A VERTEX_LOOP beside an EDGE_LOOP bounds no area (a lone vertex,
        // e.g. a pole a trimmed spherical face touches but does not loop
        // around): drop it and keep only the edge-loop bounds. With no
        // edge loop at all the face is an untrimmed surface; only the
        // whole-sphere case is expanded, everything else is Unsupported.
        let edge_bounds: Vec<&BoundInfo> = bounds
            .iter()
            .filter(|bound| bound.loop_id.is_some())
            .collect();
        let face_ids = if !edge_bounds.is_empty() {
            // Plumb stores the outer loop first. Prefer the single
            // FACE_OUTER_BOUND; otherwise the largest loop is the outer one.
            let typed_outer: Vec<usize> = edge_bounds
                .iter()
                .enumerate()
                .filter(|(_, bound)| bound.outer_typed)
                .map(|(index, _)| index)
                .collect();
            let outer_index = if typed_outer.len() == 1 {
                typed_outer[0]
            } else {
                edge_bounds
                    .iter()
                    .enumerate()
                    .fold(0_usize, |best, (index, bound)| {
                        if bound.area > edge_bounds[best].area {
                            index
                        } else {
                            best
                        }
                    })
            };
            let mut loop_ids = Vec::with_capacity(edge_bounds.len());
            loop_ids.push(edge_bounds[outer_index].loop_id.expect("edge bound"));
            for (index, bound) in edge_bounds.iter().enumerate() {
                if index != outer_index {
                    loop_ids.push(bound.loop_id.expect("edge bound"));
                }
            }
            vec![
                self.builder
                    .add_face(surface_id, same_sense, &loop_ids, self.tol.len),
            ]
        } else {
            // Sole VERTEX_LOOP bound(s): the whole-sphere expansion needs
            // exactly one vertex loop on a spherical surface, with the
            // vertex on the sphere.
            let first = &bounds[0];
            let sphere = match self.builder.brep().surfaces[surface_id.index()] {
                SurfaceGeom::Sphere(sphere) => sphere,
                _ => {
                    return Err(unsupported(format!("#{0} VERTEX_LOOP", first.loop_ref)));
                }
            };
            if bounds.len() != 1 {
                return Err(unsupported(format!("#{0} VERTEX_LOOP", first.loop_ref)));
            }
            let vertex = first.vertex.expect("vertex-loop bound");
            let point = self.welded[vertex.index()];
            let off = (point - sphere.center).length() - sphere.radius;
            let tolerance = self.tol.len.max(sphere.radius * 1e-9); // numeric-const: relative on-sphere tolerance for vertex loops
            if !off.is_finite() || off.abs() > tolerance {
                return Err(invalid(format!(
                    "VERTEX_LOOP #{0} vertex is not on the spherical surface (off by {off})",
                    first.loop_ref
                )));
            }
            self.whole_sphere_faces(surface_id, sphere, same_sense)
        };
        self.faces.insert(id, face_ids.clone());
        Ok(face_ids)
    }

    fn shell_faces(&mut self, id: u32) -> Result<Vec<FaceId>, StepReadError> {
        let name = self.type_name(id)?;
        match name.as_str() {
            "CLOSED_SHELL" => {
                let (_, args) = self.args_for(id, &["CLOSED_SHELL"])?;
                let refs = refs_of(
                    arg_at(&args, 1, &format!("CLOSED_SHELL #{id}"))?,
                    &format!("CLOSED_SHELL #{id}"),
                )?;
                if refs.is_empty() {
                    return Err(invalid(format!("CLOSED_SHELL #{id} has no faces")));
                }
                let mut faces = Vec::with_capacity(refs.len());
                for face_ref in refs {
                    faces.extend(self.face(face_ref)?);
                }
                Ok(faces)
            }
            other => Err(unsupported(format!("#{id} {other}"))),
        }
    }
}

/// Area of the 3D polygon through `points`, by Newell's method.
fn polygon_area(points: &[Vec3]) -> f64 {
    if points.len() < 3 {
        return 0.0;
    }
    let mut normal = Vec3::ZERO;
    for index in 0..points.len() {
        normal += points[index].cross(points[(index + 1) % points.len()]);
    }
    normal.length() * 0.5
}

/// Read a STEP AP214 file (ISO-10303-21 text) for the analytic subset:
/// plane, cylindrical, conical, spherical and toroidal surfaces, line
/// and circle edges (bare, or wrapped in `SURFACE_CURVE`/`SEAM_CURVE`
/// whose pcurves are ignored), closed manifold solids. A face whose
/// sole bound is a `VERTEX_LOOP` must be a whole sphere and is expanded
/// to eight octant faces; a `VERTEX_LOOP` beside an `EDGE_LOOP` bound is
/// dropped. `tol.len` is used to weld
/// coincident vertices and
/// as the tolerance recorded on the imported entities.
///
/// Multiple `MANIFOLD_SOLID_BREP`s (one per shell, as the writer emits)
/// become multiple shells of the returned B-rep. Scaffolding entities
/// (product, representation, units, ...) are ignored; reachable
/// geometry outside the subset is [`StepReadError::Unsupported`]. The
/// returned B-rep has passed [`plumb_topo::validate`].
pub fn read_step(input: &str, tol: Tol) -> Result<Brep, StepReadError> {
    if !tol.len.is_finite() || tol.len <= 0.0 || !tol.ang.is_finite() || tol.ang < 0.0 {
        return Err(invalid(format!(
            "invalid tolerance (len {}, ang {})",
            tol.len, tol.ang
        )));
    }
    let entities = parse_entities(input)?;
    let mut reader = Reader {
        entities,
        tol,
        builder: BrepBuilder::new(),
        vertices: HashMap::new(),
        welded: Vec::new(),
        curves: HashMap::new(),
        surfaces: HashMap::new(),
        edges: HashMap::new(),
        loops: HashMap::new(),
        loop_uses: HashMap::new(),
        loop_points: HashMap::new(),
        faces: HashMap::new(),
    };

    // Solids first; fall back to bare closed shells for files that omit
    // the MANIFOLD_SOLID_BREP wrapper.
    let solid_ids: Vec<u32> = reader
        .entities
        .iter()
        .filter(|(_, entity)| {
            entity
                .calls
                .iter()
                .any(|(name, _)| name == "MANIFOLD_SOLID_BREP")
        })
        .map(|(id, _)| *id)
        .collect();
    let shell_ids: Vec<u32> = if solid_ids.is_empty() {
        reader
            .entities
            .iter()
            .filter(|(_, entity)| entity.calls.iter().any(|(name, _)| name == "CLOSED_SHELL"))
            .map(|(id, _)| *id)
            .collect()
    } else {
        Vec::new()
    };
    if solid_ids.is_empty() && shell_ids.is_empty() {
        return Err(invalid(
            "no MANIFOLD_SOLID_BREP or CLOSED_SHELL entity found",
        ));
    }

    let mut targets: Vec<u32> = Vec::new();
    for solid_id in &solid_ids {
        let (_, args) = reader.args_for(*solid_id, &["MANIFOLD_SOLID_BREP"])?;
        let what = format!("MANIFOLD_SOLID_BREP #{solid_id}");
        let shell_ref = match args.get(1).and_then(ref_of) {
            Some(reference) => reference,
            None => args
                .iter()
                .find_map(ref_of)
                .ok_or_else(|| invalid(format!("{what}: no shell reference")))?,
        };
        targets.push(shell_ref);
    }
    targets.extend(shell_ids);

    for shell_ref in targets {
        let faces = reader.shell_faces(shell_ref)?;
        reader.builder.add_shell(&faces, true);
    }

    let brep = reader
        .builder
        .finish()
        .map_err(|error| invalid(format!("builder failed to finish the B-rep: {error}")))?;
    if brep.shells.is_empty() {
        return Err(invalid("the file contains no shells"));
    }
    validate(&brep)
        .map_err(|errors| invalid(format!("the imported B-rep failed validation: {errors:?}")))?;
    Ok(brep)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step::write_step;
    use plumb_math::{Quat, Transform, Vec2, Vec3};
    use plumb_topo::{box_brep, cone_brep, cylinder_brep, sphere_brep, torus_brep, validate};

    fn round_trip(brep: &Brep) -> Brep {
        let mut out = Vec::new();
        write_step(brep, Tol::STANDARD, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        read_step(&text, Tol::STANDARD).unwrap()
    }

    #[test]
    fn box_round_trip_preserves_volume() {
        let brep = box_brep(Vec3::new(20.0, 30.0, 40.0)).unwrap();
        let imported = round_trip(&brep);
        let validation = validate(&imported).unwrap();
        let expected = 24_000.0_f64;
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "volume {} vs {expected}",
            validation.mass.volume
        );
        assert_eq!(imported.faces.len(), 6);
        assert_eq!(imported.shells.len(), 1);
    }

    #[test]
    fn filleted_box_round_trip_preserves_volume() {
        // Fillet output contains `same_sense = false` faces; the writer's
        // bound orientation must not mislead the reader into reversing
        // their loops (regression: bound orientation was emitted as
        // `same_sense` instead of the always-`.T.` listed-loop convention).
        let brep = box_brep(Vec3::new(10.0, 10.0, 10.0)).unwrap();
        let mut target = None;
        for (index, edge) in brep.edges.iter().enumerate() {
            let p0 = brep.vertices[edge.v0.index()].point;
            let p1 = brep.vertices[edge.v1.index()].point;
            if (p1 - p0).abs().x < 1e-12 && (p1 - p0).abs().y < 1e-12 {
                target = Some(plumb_topo::EdgeId(index as u32));
                break;
            }
        }
        let filleted =
            plumb_ops::fillet_edge(&brep, target.expect("vertical edge"), 1.0, Tol::STANDARD)
                .unwrap();
        let expected = plumb_topo::mass_properties(&filleted).unwrap().volume;
        let imported = round_trip(&filleted);
        let validation = validate(&imported).unwrap();
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "volume {} vs {expected}",
            validation.mass.volume
        );
    }

    #[test]
    fn slanted_fillet_round_trip_preserves_volume() {
        // Mirrors the slanted-end prism fixture in plumb-ops' fillet
        // tests: a 2x2 square prism extruded along Z, intersected with
        // a slab rotated 45 degrees about X (faces `z - y = ±2√2`), so
        // the long edge at (1, 1) ends on slanted faces. Filleting it
        // must survive STEP export/import.
        let profile = [
            Vec2::new(-1.0, -1.0),
            Vec2::new(1.0, -1.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(-1.0, 1.0),
        ];
        let prism = plumb_ops::extrude_wire(&profile, 10.0, Tol::STANDARD)
            .unwrap()
            .transformed(Transform::from_parts(
                Quat::IDENTITY,
                Vec3::new(0.0, 0.0, -5.0),
                1.0,
            ));
        let slab = box_brep(Vec3::new(8.0, 8.0, 4.0))
            .unwrap()
            .transformed(Transform::from_parts(
                Quat::from_axis_angle(Vec3::X, std::f64::consts::FRAC_PI_4),
                Vec3::ZERO,
                1.0,
            ));
        let brep = plumb_ops::boolean_solids(
            &prism,
            &slab,
            plumb_ops::BooleanOp::Intersection,
            Tol::STANDARD,
        )
        .unwrap();
        let dz = 2.0 * std::f64::consts::SQRT_2;
        let a = Vec3::new(1.0, 1.0, 1.0 - dz);
        let b = Vec3::new(1.0, 1.0, 1.0 + dz);
        let target = brep
            .edges
            .iter()
            .position(|edge| {
                let p = brep.vertices[edge.v0.index()].point;
                let q = brep.vertices[edge.v1.index()].point;
                (p.distance(a) < 1e-9 && q.distance(b) < 1e-9)
                    || (p.distance(b) < 1e-9 && q.distance(a) < 1e-9)
            })
            .expect("long slanted-prism edge");
        let filleted =
            plumb_ops::fillet_edge(&brep, plumb_topo::EdgeId(target as u32), 0.2, Tol::STANDARD)
                .unwrap();
        let expected = plumb_topo::mass_properties(&filleted).unwrap().volume;
        let imported = round_trip(&filleted);
        let validation = validate(&imported).unwrap();
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "volume {} vs {expected}",
            validation.mass.volume
        );
    }

    /// A circular cylinder (radius 2, axis Z) capped below by `z = 0`
    /// and above by the plane `z = 5 - x`: the slanted top cuts the
    /// lateral surface in an ellipse (centre `(0,0,5)`, semi-major
    /// `2√2` along `(-√2/2, 0, √2/2)`, semi-minor 2 along `(0,-1,0)`),
    /// carried by two bounded semicircle edges. Volume is
    /// `∫(5 - x) dA = 5·π·2² = 20π` over the base disk; area is
    /// lateral `20π` + elliptical top `π·2√2·2` + base `4π`.
    fn slanted_top_cylinder() -> Brep {
        use plumb_geom::Curve as _;
        let radius = 2.0_f64;
        let tol = Tol::STANDARD.len;
        let (s, c) = std::f64::consts::FRAC_PI_4.sin_cos();
        let centre = Vec3::new(0.0, 0.0, 5.0);
        let ellipse = Ellipse {
            center: centre,
            u_axis: Vec3::new(-c, 0.0, s),
            v_axis: Vec3::new(0.0, -1.0, 0.0),
            a: radius / c,
            b: radius,
        };
        let bottom_circle = Circle::new(Vec3::ZERO, Vec3::Z, radius).unwrap();
        // Seam endpoints from the curves themselves (frame conventions
        // of `Circle::new`/`Ellipse` eval need not be second-guessed):
        // bottom t=0 and t=π, top eccentric angles 3π/2 and π/2.
        let a_bottom = bottom_circle.eval(0.0);
        let b_bottom = bottom_circle.eval(std::f64::consts::PI);
        let a_top = ellipse.eval(3.0 * std::f64::consts::FRAC_PI_2);
        let b_top = ellipse.eval(std::f64::consts::FRAC_PI_2);
        assert!(
            (a_top - Vec3::new(0.0, 2.0, 5.0)).length() < 1e-12,
            "{a_top:?}"
        );
        assert!(
            (b_top - Vec3::new(0.0, -2.0, 5.0)).length() < 1e-12,
            "{b_top:?}"
        );

        let mut builder = BrepBuilder::new();
        let va_bottom = builder.add_vertex(a_bottom, tol);
        let vb_bottom = builder.add_vertex(b_bottom, tol);
        let va_top = builder.add_vertex(a_top, tol);
        let vb_top = builder.add_vertex(b_top, tol);
        let bottom_curve = builder.add_curve(CurveGeom::Circle(bottom_circle));
        let top_curve = builder.add_curve(CurveGeom::Ellipse(ellipse));
        let seam_a_curve =
            builder.add_curve(CurveGeom::Line(Line::new(a_bottom, Vec3::Z).unwrap()));
        let seam_b_curve =
            builder.add_curve(CurveGeom::Line(Line::new(b_bottom, Vec3::Z).unwrap()));
        let pi = std::f64::consts::PI;
        let bottom_arc1 = builder.add_edge(bottom_curve, va_bottom, vb_bottom, 0.0, pi, tol);
        let bottom_arc2 = builder.add_edge(bottom_curve, vb_bottom, va_bottom, pi, 2.0 * pi, tol);
        let top_arc1 = builder.add_edge(
            top_curve,
            vb_top,
            va_top,
            std::f64::consts::FRAC_PI_2,
            3.0 * std::f64::consts::FRAC_PI_2,
            tol,
        );
        let top_arc2 = builder.add_edge(
            top_curve,
            va_top,
            vb_top,
            3.0 * std::f64::consts::FRAC_PI_2,
            5.0 * std::f64::consts::FRAC_PI_2,
            tol,
        );
        let seam_height = a_bottom.distance(a_top);
        let seam_a = builder.add_edge(seam_a_curve, va_bottom, va_top, 0.0, seam_height, tol);
        let seam_b = builder.add_edge(seam_b_curve, vb_bottom, vb_top, 0.0, seam_height, tol);

        let lateral1 = builder.add_loop(&[
            (bottom_arc1, true),
            (seam_b, true),
            (top_arc2, false),
            (seam_a, false),
        ]);
        let lateral2 = builder.add_loop(&[
            (bottom_arc2, true),
            (seam_a, true),
            (top_arc1, false),
            (seam_b, false),
        ]);
        let bottom_loop = builder.add_loop(&[(bottom_arc1, false), (bottom_arc2, false)]);
        let top_loop = builder.add_loop(&[(top_arc1, true), (top_arc2, true)]);

        let lateral_surface = builder.add_surface(SurfaceGeom::Cylinder(
            Cylinder::new(Vec3::ZERO, Vec3::Z, radius).unwrap(),
        ));
        let bottom_surface = builder.add_surface(SurfaceGeom::Plane(
            Plane::from_normal(Vec3::ZERO, -Vec3::Z).unwrap(),
        ));
        let top_surface = builder.add_surface(SurfaceGeom::Plane(
            Plane::from_normal(centre, Vec3::new(s, 0.0, c)).unwrap(),
        ));
        let face1 = builder.add_face(lateral_surface, true, &[lateral1], tol);
        let face2 = builder.add_face(lateral_surface, true, &[lateral2], tol);
        let bottom = builder.add_face(bottom_surface, true, &[bottom_loop], tol);
        let top = builder.add_face(top_surface, true, &[top_loop], tol);
        builder.add_shell(&[face1, face2, bottom, top], true);
        builder.finish().unwrap()
    }

    #[test]
    fn bounded_ellipse_edges_round_trip() {
        let brep = slanted_top_cylinder();
        let volume = 20.0 * std::f64::consts::PI;
        let area = std::f64::consts::PI * (24.0 + 4.0 * std::f64::consts::SQRT_2);
        assert_mass(&brep, volume, area);

        let mut out = Vec::new();
        write_step(&brep, Tol::STANDARD, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert_eq!(text.matches("ELLIPSE(").count(), 1, "{text}");

        let imported = read_step(&text, Tol::STANDARD).unwrap();
        assert_mass(&imported, volume, area);
        assert_eq!(imported.faces.len(), 4);
        // The imported ellipse keeps the STEP semi-axes and frame: `a`
        // along the placement ref_direction, `b` along `axis × ref`.
        let ellipses: Vec<&Ellipse> = imported
            .curves
            .iter()
            .filter_map(|curve| match curve {
                CurveGeom::Ellipse(ellipse) => Some(ellipse),
                _ => None,
            })
            .collect();
        assert_eq!(ellipses.len(), 1);
        let ellipse = ellipses[0];
        let expected_a = 2.0 * std::f64::consts::SQRT_2;
        assert!((ellipse.a - expected_a).abs() < 1e-12, "a = {}", ellipse.a);
        assert!((ellipse.b - 2.0).abs() < 1e-12, "b = {}", ellipse.b);
        assert!(
            (ellipse.center - Vec3::new(0.0, 0.0, 5.0)).length() < 1e-12,
            "centre {:?}",
            ellipse.center
        );
        assert!(
            ellipse.u_axis.cross(ellipse.v_axis).dot(Vec3::new(
                std::f64::consts::FRAC_1_SQRT_2,
                0.0,
                std::f64::consts::FRAC_1_SQRT_2,
            )) > 1.0 - 1e-12,
            "ellipse normal {:?}",
            ellipse.u_axis.cross(ellipse.v_axis)
        );
        // Both bounded top arcs survive with a half-turn sweep whose
        // endpoints land on the seam vertices (validate already checks
        // the endpoint gaps).
        let sweeps: Vec<f64> = imported
            .edges
            .iter()
            .filter_map(|edge| match &imported.curves[edge.curve.index()] {
                CurveGeom::Ellipse(_) => Some((edge.t1 - edge.t0).abs()),
                _ => None,
            })
            .collect();
        assert_eq!(sweeps.len(), 2, "{sweeps:?}");
        for sweep in sweeps {
            assert!(
                (sweep - std::f64::consts::PI).abs() < 1e-9,
                "ellipse sweep {sweep}"
            );
        }
    }

    #[test]
    fn cylinder_round_trip_preserves_volume() {
        let brep = cylinder_brep(2.0, 5.0).unwrap();
        let imported = round_trip(&brep);
        let validation = validate(&imported).unwrap();
        let expected = std::f64::consts::PI * 4.0 * 5.0;
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "volume {} vs {expected}",
            validation.mass.volume
        );
        assert_eq!(imported.faces.len(), 3);
        assert_eq!(imported.vertices.len(), 2);
    }

    fn assert_mass(brep: &Brep, volume: f64, area: f64) {
        let validation = validate(brep).unwrap();
        assert!(
            (validation.mass.volume - volume).abs() / volume < 1e-9,
            "volume {} vs {volume}",
            validation.mass.volume
        );
        assert!(
            (validation.mass.area - area).abs() / area < 1e-9,
            "area {} vs {area}",
            validation.mass.area
        );
    }

    #[test]
    fn cone_round_trip_preserves_volume() {
        // Widening (axis +z) and narrowing (axis -z, apex above the top
        // circle) frustums exercise both signs of the apex reconstruction.
        for (r1, r2, height) in [(1.0, 2.0, 3.0_f64), (2.5, 0.7, 4.0)] {
            let brep = cone_brep(r1, r2, height).unwrap();
            let imported = round_trip(&brep);
            let volume = std::f64::consts::PI * height / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2);
            let slant = (height * height + (r1 - r2) * (r1 - r2)).sqrt();
            let area = std::f64::consts::PI * (r1 + r2) * slant
                + std::f64::consts::PI * (r1 * r1 + r2 * r2);
            assert_mass(&imported, volume, area);
            assert_eq!(imported.faces.len(), brep.faces.len());
            assert_eq!(imported.shells.len(), brep.shells.len());
            assert_eq!(imported.vertices.len(), brep.vertices.len());
        }
    }

    #[test]
    fn sphere_round_trip_preserves_volume() {
        let radius = 2.0_f64;
        let brep = sphere_brep(radius).unwrap();
        let imported = round_trip(&brep);
        let volume = 4.0 / 3.0 * std::f64::consts::PI * radius.powi(3);
        let area = 4.0 * std::f64::consts::PI * radius * radius;
        assert_mass(&imported, volume, area);
        assert_eq!(imported.faces.len(), brep.faces.len());
        assert_eq!(imported.shells.len(), brep.shells.len());
        assert_eq!(imported.vertices.len(), brep.vertices.len());
    }

    #[test]
    fn torus_round_trip_preserves_volume() {
        let (major, minor) = (3.0_f64, 1.0_f64);
        let brep = torus_brep(major, minor).unwrap();
        let imported = round_trip(&brep);
        let volume = 2.0 * std::f64::consts::PI * std::f64::consts::PI * major * minor * minor;
        let area = 4.0 * std::f64::consts::PI * std::f64::consts::PI * major * minor;
        assert_mass(&imported, volume, area);
        assert_eq!(imported.faces.len(), brep.faces.len());
        assert_eq!(imported.shells.len(), brep.shells.len());
        assert_eq!(imported.vertices.len(), brep.vertices.len());
    }

    #[test]
    fn truncated_input_is_an_error_not_a_panic() {
        let brep = box_brep(Vec3::new(20.0, 30.0, 40.0)).unwrap();
        let mut out = Vec::new();
        write_step(&brep, Tol::STANDARD, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let truncated = &text[..text.len() / 2];
        let err = read_step(truncated, Tol::STANDARD).unwrap_err();
        assert!(
            matches!(err, StepReadError::Parse { .. }),
            "expected Parse, got {err:?}"
        );
        assert!(matches!(
            read_step("", Tol::STANDARD),
            Err(StepReadError::Parse { .. })
        ));
        assert!(matches!(
            read_step(
                "ISO-10303-21; DATA; #1 = CARTESIAN_POINT('',(1.0,2.0);",
                Tol::STANDARD
            ),
            Err(StepReadError::Parse { .. })
        ));
    }

    #[test]
    fn extra_scaffolding_entities_are_ignored() {
        // The writer itself emits PRODUCT/representation/unit entities;
        // add one more dangling PRODUCT entity and confirm the import
        // still succeeds (scaffolding is never resolved).
        let brep = box_brep(Vec3::new(20.0, 30.0, 40.0)).unwrap();
        let mut out = Vec::new();
        write_step(&brep, Tol::STANDARD, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let text = text.replace(
            "ENDSEC;\nEND-ISO-10303-21;",
            "#9001 = PRODUCT('extra','extra','',(#9002));\nENDSEC;\nEND-ISO-10303-21;",
        );
        assert!(text.contains("#9001"));
        let imported = read_step(&text, Tol::STANDARD).unwrap();
        let validation = validate(&imported).unwrap();
        assert!((validation.mass.volume - 24_000.0).abs() / 24_000.0 < 1e-9);
    }

    #[test]
    fn unsupported_surface_type_is_reported() {
        let brep = cylinder_brep(2.0, 5.0).unwrap();
        let mut out = Vec::new();
        write_step(&brep, Tol::STANDARD, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let text = text.replace("CYLINDRICAL_SURFACE(", "B_SPLINE_SURFACE(");
        let err = read_step(&text, Tol::STANDARD).unwrap_err();
        assert!(
            matches!(&err, StepReadError::Unsupported { entity } if entity.contains("B_SPLINE_SURFACE")),
            "{err:?}"
        );
    }

    #[test]
    fn dangling_reference_is_reported() {
        let text = "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n\
                    #1 = MANIFOLD_SOLID_BREP('',#999);\nENDSEC;\nEND-ISO-10303-21;\n";
        let err = read_step(text, Tol::STANDARD).unwrap_err();
        assert_eq!(err, StepReadError::DanglingReference { id: 999 });
    }

    // -- C3 corpus: STEP files written by OCCT itself (eval/gen_c3.py) ------
    //
    // The manifest records each shape's OCCT BRepGProp volume/area. Every
    // file in eval/c3 must appear in the manifest and in the expected
    // outcome table below: importing successfully means volume and area
    // match OCCT within 1e-6 relative; a file that is still unsupported
    // must assert the specific Unsupported entity, never be skipped, and
    // a file whose mass properties are known to disagree (docs/C3.md)
    // must assert that mismatch explicitly via `MassMismatch`.

    enum C3Expected {
        Imports,
        Unsupported(&'static str),
        /// Imports and validates, but the mass properties disagree with
        /// OCCT by more than 1e-2 relative: a documented blocker in
        /// `docs/C3.md`, asserted exactly (never skipped) so that fixing
        /// the underlying mass integration fails here and promotes the
        /// file to `Imports`.
        MassMismatch,
    }

    fn c3_expected(file: &str) -> C3Expected {
        match file {
            "box.step"
            | "cylinder.step"
            | "cone.step"
            | "sphere.step"
            | "torus.step"
            | "box_minus_cylinder.step"
            | "sphere_intersect_box.step"
            | "box_union_cylinder.step"
            | "box_intersect_cylinder.step"
            | "sphere_minus_box.step"
            | "cylinder_intersect_sphere.step"
            | "torus_minus_box.step"
            | "torus_intersect_box.step"
            | "tilted_cylinder_intersect_box.step"
            | "rotated_box.step"
            | "tilted_cylinder.step"
            | "rotated_torus.step"
            | "translated_cone.step"
            | "filleted_box.step"
            | "chamfered_box.step" => C3Expected::Imports,
            "cylinder_minus_sphere.step" => C3Expected::Unsupported("B_SPLINE_CURVE_WITH_KNOTS"),
            "cone_intersect_box.step" => C3Expected::Unsupported("HYPERBOLA"),
            "cone_minus_cylinder.step" => C3Expected::Unsupported("B_SPLINE_CURVE_WITH_KNOTS"),
            // Spherical segment faces bounded by one full circle in a box
            // face: see docs/C3.md (mass-integration blocker, not a
            // reader entity gap).
            "sphere_union_box.step" | "box_minus_sphere.step" => C3Expected::MassMismatch,
            other => panic!("no expected outcome recorded for C3 corpus file {other}"),
        }
    }

    fn json_string_field<'a>(line: &'a str, key: &str) -> &'a str {
        let needle = format!("\"{key}\":");
        let start = line
            .find(&needle)
            .unwrap_or_else(|| panic!("{key} missing in {line:?}"))
            + needle.len();
        let rest = line[start..].trim_start();
        assert!(rest.starts_with('"'), "{key} is not a string in {line:?}");
        let rest = &rest[1..];
        let end = rest.find('"').expect("unterminated JSON string");
        &rest[..end]
    }

    fn json_number_field(line: &str, key: &str) -> f64 {
        let needle = format!("\"{key}\":");
        let start = line
            .find(&needle)
            .unwrap_or_else(|| panic!("{key} missing in {line:?}"))
            + needle.len();
        let rest = line[start..].trim_start();
        let end = rest
            .find(|c: char| !(c.is_ascii_digit() || matches!(c, '-' | '+' | '.' | 'e' | 'E')))
            .unwrap_or(rest.len());
        rest[..end]
            .parse()
            .unwrap_or_else(|_| panic!("{key} is not a number in {line:?}"))
    }

    #[test]
    fn occt_c3_corpus_imports_with_occt_mass() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../eval/c3");
        let manifest_text =
            std::fs::read_to_string(dir.join("manifest.jsonl")).expect("eval/c3/manifest.jsonl");
        let mut entries: Vec<(String, f64, f64)> = Vec::new();
        for line in manifest_text.lines().filter(|line| !line.trim().is_empty()) {
            entries.push((
                json_string_field(line, "file").to_string(),
                json_number_field(line, "volume"),
                json_number_field(line, "area"),
            ));
        }
        assert!(!entries.is_empty(), "C3 manifest is empty");

        // The manifest and the directory must agree exactly.
        let mut on_disk: Vec<String> = std::fs::read_dir(&dir)
            .expect("eval/c3 directory")
            .filter_map(|entry| {
                let path = entry.ok()?.path();
                if path.extension().is_some_and(|ext| ext == "step") {
                    path.file_name()
                        .map(|name| name.to_string_lossy().into_owned())
                } else {
                    None
                }
            })
            .collect();
        on_disk.sort();
        let mut in_manifest: Vec<String> =
            entries.iter().map(|(file, _, _)| file.clone()).collect();
        in_manifest.sort();
        assert_eq!(in_manifest, on_disk, "manifest and eval/c3/*.step disagree");
        assert!(on_disk.len() < 32, "C3 corpus must stay small");

        for (file, volume, area) in &entries {
            let text =
                std::fs::read_to_string(dir.join(file)).unwrap_or_else(|e| panic!("{file}: {e}"));
            match (c3_expected(file), read_step(&text, Tol::STANDARD)) {
                (C3Expected::Imports, Ok(brep)) => {
                    let validation = validate(&brep).unwrap_or_else(|errors| {
                        panic!("{file}: imported B-rep invalid: {errors:?}")
                    });
                    let rel_volume = (validation.mass.volume - volume).abs() / volume;
                    let rel_area = (validation.mass.area - area).abs() / area;
                    assert!(
                        rel_volume < 1e-6 && rel_area < 1e-6,
                        "{file}: volume {} vs OCCT {volume} (rel {rel_volume:e}), \
                         area {} vs OCCT {area} (rel {rel_area:e})",
                        validation.mass.volume,
                        validation.mass.area
                    );
                    println!(
                        "{file}: faces={} shells={} volume={:.15} rel_volume_err={rel_volume:e} \
                         area={:.15} rel_area_err={rel_area:e}",
                        brep.faces.len(),
                        brep.shells.len(),
                        validation.mass.volume,
                        validation.mass.area
                    );
                }
                (C3Expected::Imports, Err(error)) => {
                    panic!("{file}: expected a successful import, got {error}")
                }
                (C3Expected::Unsupported(want), Err(StepReadError::Unsupported { entity }))
                    if entity.contains(want) =>
                {
                    // Documented unsupported corpus file: exact entity asserted.
                }
                (C3Expected::Unsupported(want), other) => {
                    panic!("{file}: expected Unsupported containing {want:?}, got {other:?}")
                }
                (C3Expected::MassMismatch, Ok(brep)) => {
                    let validation = validate(&brep).unwrap_or_else(|errors| {
                        panic!("{file}: imported B-rep invalid: {errors:?}")
                    });
                    let rel_volume = (validation.mass.volume - volume).abs() / volume;
                    let rel_area = (validation.mass.area - area).abs() / area;
                    assert!(
                        rel_volume > 1e-2 || rel_area > 1e-2,
                        "{file}: documented mass mismatch no longer occurs \
                         (rel_volume={rel_volume:e}); promote to Imports"
                    );
                    println!(
                        "{file}: KNOWN MASS MISMATCH (docs/C3.md) faces={} \
                         volume={:.15} vs OCCT {volume} (rel {rel_volume:e}), \
                         area={:.15} vs OCCT {area} (rel {rel_area:e})",
                        brep.faces.len(),
                        validation.mass.volume,
                        validation.mass.area
                    );
                }
                (C3Expected::MassMismatch, Err(error)) => {
                    panic!("{file}: expected an import with mass mismatch, got {error}")
                }
            }
        }
    }

    fn written_cylinder_text() -> String {
        let brep = cylinder_brep(2.0, 5.0).unwrap();
        let mut out = Vec::new();
        write_step(&brep, Tol::STANDARD, &mut out).unwrap();
        String::from_utf8(out).unwrap()
    }

    fn first_vertex_entity(text: &str) -> u32 {
        for line in text.lines() {
            if line.contains("= VERTEX_POINT(") {
                let id = line
                    .trim_start_matches('#')
                    .split('=')
                    .next()
                    .unwrap()
                    .trim()
                    .parse()
                    .expect("vertex entity id");
                return id;
            }
        }
        panic!("no VERTEX_POINT entity in written STEP");
    }

    /// Append a lone `VERTEX_LOOP` entity (#9002) naming `vertex_id`, and
    /// return the new text. Callers also splice in a bound referencing it.
    fn with_vertex_loop_entity(text: &str, vertex_id: u32) -> String {
        assert!(!text.contains("#9002"), "test entity ids must be fresh");
        text.replace(
            "ENDSEC;\nEND-ISO-10303-21;",
            &format!("#9002 = VERTEX_LOOP('',#{vertex_id});\nENDSEC;\nEND-ISO-10303-21;"),
        )
    }

    #[test]
    fn vertex_loop_beside_edge_loop_is_dropped() {
        // Real OCCT trimmed spherical faces may carry a pole VERTEX_LOOP
        // next to their EDGE_LOOP; it bounds no area and must not change
        // the import.
        let text = written_cylinder_text();
        let vertex_id = first_vertex_entity(&text);
        let mut text = with_vertex_loop_entity(&text, vertex_id);
        text = text.replace(
            "ENDSEC;\nEND-ISO-10303-21;",
            "#9001 = FACE_BOUND('',#9002,.T.);\nENDSEC;\nEND-ISO-10303-21;",
        );
        // Add #9001 to the first ADVANCED_FACE bound list.
        let face_start = text.find("ADVANCED_FACE('',(").expect("advanced face");
        let list_close = text[face_start..]
            .find("),#")
            .map(|offset| face_start + offset)
            .expect("face bound list");
        text.insert_str(list_close, ",#9001");
        let imported = read_step(&text, Tol::STANDARD).unwrap();
        let validation = validate(&imported).unwrap();
        let expected = std::f64::consts::PI * 4.0 * 5.0;
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "volume {} vs {expected}",
            validation.mass.volume
        );
    }

    #[test]
    fn sole_vertex_loop_on_non_sphere_is_unsupported() {
        // Only a whole sphere (spherical surface) expands; a sole
        // VERTEX_LOOP on e.g. a plane face is reported, not dropped into
        // a faceless face.
        let text = written_cylinder_text();
        let vertex_id = first_vertex_entity(&text);
        let mut text = with_vertex_loop_entity(&text, vertex_id);
        let bound_start = text.find("= FACE_OUTER_BOUND('',#").expect("outer bound");
        let digits_start = bound_start + "= FACE_OUTER_BOUND('',#".len();
        let digits_end = text[digits_start..]
            .find(',')
            .map(|offset| digits_start + offset)
            .expect("bound argument separator");
        text.replace_range(digits_start..digits_end, "9002");
        let err = read_step(&text, Tol::STANDARD).unwrap_err();
        assert!(
            matches!(&err, StepReadError::Unsupported { entity } if entity.contains("VERTEX_LOOP")),
            "expected Unsupported VERTEX_LOOP, got {err:?}"
        );
    }
}
