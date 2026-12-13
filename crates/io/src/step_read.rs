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
//! curve-equality enumeration are ignored. `B_SPLINE_CURVE` /
//! `B_SPLINE_CURVE_WITH_KNOTS` (optionally rational) and `HYPERBOLA`
//! master curves — which OCCT writes for intersection edges — have no
//! kernel curve type, so such an edge is subdivided into a chain of
//! line edges between sampled points (recursive subdivision until the
//! midpoint deviation is at most `tol.len / 4`, capped at 4096 segments
//! per edge; endpoints are the original vertices, interior sample
//! points become new welded vertices). `B_SPLINE_SURFACE_WITH_KNOTS`
//! (optionally rational, simple or complex-entity form) likewise has no
//! kernel surface type: a face on such a surface whose single outer
//! boundary is a parameter-rectangle (every boundary vertex inverts
//! onto the rectangle, every boundary edge runs along one side, and the
//! corners are present) is imported as a structured grid of planar quad
//! facets (recursive cell subdivision until the deviation from the
//! bilinear corner patch is at most `tol.len / 4`, capped at 4096 cells
//! per face). The grid lines include every boundary-edge endpoint
//! parameter, and each boundary edge is re-chained into line segments
//! between consecutive grid-line parameters *before* any face loop is
//! built (see `Reader::prepare_bspline_face`), so neighbouring faces
//! expand the same refined chain and the shell stays watertight. A
//! single outer loop that is not parameter-rectangle-aligned is also
//! supported when its parameter-space polygon (every boundary edge
//! sampled and inverted onto the surface) is convex, every edge is a
//! line or B-spline master curve monotone in `u` or `v`, and every
//! clipped boundary point lies on its master curve: grid cells are
//! clipped by the loop polygon (Sutherland–Hodgman in parameter
//! space), boundary sub-segments are re-chained at grid-line crossings
//! exactly as for rectangles, and interior sub-segments are shared
//! through a per-face edge cache, so the shell stays watertight. A
//! B-spline face with holes, a non-convex or otherwise
//! unrechainable boundary (a conflicting chain was already consumed
//! by an earlier loop, or the edge is not a line / B-spline master
//! curve lying on the surface) is `Unsupported` with the surface
//! entity named. A `VERTEX_LOOP` bound is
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
                // ISO 10303-21 string literal: `''` decodes to `'` and
                // `\\` to `\` (mirroring `fmt_step_string` in `step.rs`).
                // A lone `\` before any other character is kept literally,
                // so `\X\...` hex escapes pass through raw and undecoded.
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
                    } else if chars[i] == '\\' && chars.get(i + 1) == Some(&'\\') {
                        text.push('\\');
                        i += 2;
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
                    if d.is_ascii_alphanumeric()
                        || d == '_'
                        || (d == '-' && chars.get(i + 1).is_some_and(|n| n.is_ascii_alphanumeric()))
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

fn numbers_of(value: &Value, what: &str) -> Result<Vec<f64>, StepReadError> {
    let Value::List(items) = value else {
        return Err(invalid(format!("{what}: expected a list of numbers")));
    };
    items
        .iter()
        .map(|item| {
            number_of(item).ok_or_else(|| invalid(format!("{what}: non-numeric list entry")))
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

/// Maximum number of line segments a subdivided (B-spline/hyperbola)
/// master curve may contribute to one edge. // numeric-const: cap on
/// reader-synthesised segments per edge, keeping imports bounded.
const MAX_SEGMENTS_PER_EDGE: usize = 4096;
/// Coarse scan resolution used to invert a B-spline parameter.
// numeric-const: inversion scan steps for sampled master curves.
const INVERSION_SCAN_STEPS: usize = 512;
/// Golden-section iterations refining a B-spline parameter inversion.
// numeric-const: inversion refinement iterations.
const INVERSION_REFINEMENT_STEPS: usize = 80;
/// Maximum recursion depth when subdividing a sampled master curve.
// numeric-const: subdivision recursion depth cap.
const MAX_SUBDIVISION_DEPTH: usize = 40;
/// Maximum number of planar facet cells synthesised for one B-spline
/// surface face. // numeric-const: cap on reader-synthesised facet cells
/// per face, keeping imports bounded.
const MAX_BSPLINE_FACE_CELLS: usize = 4096;
/// Coarse scan divisions per axis when inverting a point on a B-spline
/// surface. // numeric-const: inversion scan divisions for sampled surfaces.
const SURFACE_INVERSION_SCAN_DIVISIONS: usize = 32;
/// Pattern-search iterations refining a B-spline surface inversion.
// numeric-const: inversion refinement iterations for sampled surfaces.
const SURFACE_INVERSION_REFINEMENT_STEPS: usize = 200;
/// Probe fractions across a B-spline surface cell for the subdivision
/// deviation test. // numeric-const: cell probe fractions (ends included).
const CELL_SAMPLE_FRACTIONS: [f64; 5] = [0.0, 0.25, 0.5, 0.75, 1.0];

/// De Boor evaluation in homogeneous coordinates. Callers validate
/// `control.len() > degree` and the knot count, so the span indices are
/// in range.
fn de_boor_homogeneous(knots: &[f64], degree: usize, control: &[[f64; 4]], t_raw: f64) -> [f64; 4] {
    let lo = knots[degree];
    let hi = knots[control.len()];
    let t = t_raw.clamp(lo, hi);
    let n = control.len();
    // Span k: largest index in [degree, n-1] with knots[k] <= t.
    let mut span = n - 1;
    if t < hi {
        span = degree;
        let upto = knots[degree..n].iter().take_while(|&&v| v <= t).count();
        if upto > 0 {
            span = degree + upto - 1;
        }
    }
    // d[offset] corresponds to control index (span - degree + offset).
    let mut d: Vec<[f64; 4]> = (span - degree..=span).map(|index| control[index]).collect();
    for r in 1..=degree {
        for j in (span - degree + r..=span).rev() {
            let denom = knots[j + degree - r + 1] - knots[j];
            let alpha = if denom == 0.0 {
                0.0
            } else {
                (t - knots[j]) / denom
            };
            let offset = j - (span - degree);
            let prev = d[offset - 1];
            let cur = d[offset];
            d[offset] = [
                prev[0] + alpha * (cur[0] - prev[0]),
                prev[1] + alpha * (cur[1] - prev[1]),
                prev[2] + alpha * (cur[2] - prev[2]),
                prev[3] + alpha * (cur[3] - prev[3]),
            ];
        }
    }
    d[degree]
}

fn homogeneous_point(point: [f64; 4]) -> Vec3 {
    if point[3] == 0.0 {
        Vec3::new(point[0], point[1], point[2])
    } else {
        Vec3::new(
            point[0] / point[3],
            point[1] / point[3],
            point[2] / point[3],
        )
    }
}

/// Expanded knot vector from distinct knots and multiplicities.
fn expand_knot_vector(
    multiplicities: &[f64],
    distinct: &[f64],
    what: &str,
) -> Result<Vec<f64>, StepReadError> {
    if multiplicities.len() != distinct.len() {
        return Err(invalid(format!(
            "{what}: {} knot multiplicities for {} knots",
            multiplicities.len(),
            distinct.len()
        )));
    }
    let mut expanded = Vec::new();
    for (mult, knot) in multiplicities.iter().zip(distinct) {
        if !mult.is_finite() || mult.fract() != 0.0 || *mult < 1.0 || !knot.is_finite() {
            return Err(invalid(format!("{what}: invalid knot multiplicity")));
        }
        for _ in 0..*mult as usize {
            expanded.push(*knot);
        }
    }
    Ok(expanded)
}

/// A non-rational or rational B-spline curve in homogeneous coordinates:
/// `control[i] = (w_i * P_i, w_i)` (`w_i = 1` when unweighted), with the
/// fully expanded knot vector.
#[derive(Clone, Debug)]
struct BSplineCurve {
    degree: usize,
    knots: Vec<f64>,
    control: Vec<[f64; 4]>,
}

impl BSplineCurve {
    fn domain(&self) -> (f64, f64) {
        // Callers validate `control.len() > degree`, so both knot
        // indices are in range.
        (self.knots[self.degree], self.knots[self.control.len()])
    }

    /// Evaluate by de Boor's algorithm in homogeneous coordinates.
    fn eval(&self, t_raw: f64) -> Vec3 {
        let point = de_boor_homogeneous(&self.knots, self.degree, &self.control, t_raw);
        homogeneous_point(point)
    }

    /// Invert the curve at `point`: coarse scan over the domain plus
    /// golden-section refinement of the squared-distance minimum.
    fn param_of(&self, point: Vec3) -> f64 {
        let (lo, hi) = self.domain();
        let dist2 = |t: f64| self.eval(t).distance_squared(point);
        let step = (hi - lo) / INVERSION_SCAN_STEPS as f64;
        let mut best = 0_usize;
        let mut best_dist = f64::INFINITY;
        for index in 0..=INVERSION_SCAN_STEPS {
            let d = dist2(lo + step * index as f64);
            if d < best_dist {
                best_dist = d;
                best = index;
            }
        }
        let mut a = lo + step * best.saturating_sub(1) as f64;
        let mut b = lo + step * (best + 1).min(INVERSION_SCAN_STEPS) as f64;
        // Golden-section search on [a, b].
        const INV_PHI: f64 = 0.618_033_988_749_894_9; // numeric-const: 1/phi
        let mut c = b - INV_PHI * (b - a);
        let mut d = a + INV_PHI * (b - a);
        let mut fc = dist2(c);
        let mut fd = dist2(d);
        for _ in 0..INVERSION_REFINEMENT_STEPS {
            if fc < fd {
                b = d;
                d = c;
                fd = fc;
                c = b - INV_PHI * (b - a);
                fc = dist2(c);
            } else {
                a = c;
                c = d;
                fc = fd;
                d = a + INV_PHI * (b - a);
                fd = dist2(d);
            }
        }
        0.5 * (a + b)
    }
}

/// A non-rational or rational B-spline surface in homogeneous
/// coordinates: `control[u][v] = (w * P, w)` (`w = 1` unweighted), with
/// fully expanded knot vectors. The outer control-list index is `u`
/// (STEP Part 42: `u_upper = SIZEOF(control_points_list) - 1`).
#[derive(Clone, Debug)]
struct BSplineSurface {
    u_degree: usize,
    v_degree: usize,
    u_knots: Vec<f64>,
    v_knots: Vec<f64>,
    control: Vec<Vec<[f64; 4]>>,
}

impl BSplineSurface {
    fn domain(&self) -> (f64, f64, f64, f64) {
        // Callers validate the control dimensions, so indices are in range.
        (
            self.u_knots[self.u_degree],
            self.u_knots[self.control.len()],
            self.v_knots[self.v_degree],
            self.v_knots[self.control[0].len()],
        )
    }

    /// Tensor-product de Boor evaluation: along `v` for every `u` row,
    /// then along `u` over the results, all in homogeneous coordinates.
    fn eval(&self, u: f64, v: f64) -> Vec3 {
        let rows: Vec<[f64; 4]> = self
            .control
            .iter()
            .map(|row| de_boor_homogeneous(&self.v_knots, self.v_degree, row, v))
            .collect();
        homogeneous_point(de_boor_homogeneous(&self.u_knots, self.u_degree, &rows, u))
    }

    /// Invert the surface at `target`: coarse scan over the domain plus
    /// pattern-search refinement. Returns `(u, v, distance)`.
    fn invert(&self, target: Vec3) -> (f64, f64, f64) {
        let (u_lo, u_hi, v_lo, v_hi) = self.domain();
        let span_u = u_hi - u_lo;
        let span_v = v_hi - v_lo;
        let dist = |u: f64, v: f64| self.eval(u, v).distance(target);
        let divisions = SURFACE_INVERSION_SCAN_DIVISIONS as f64;
        let mut best_u = u_lo;
        let mut best_v = v_lo;
        let mut best = f64::INFINITY;
        for iu in 0..=SURFACE_INVERSION_SCAN_DIVISIONS {
            let u = u_lo + span_u * iu as f64 / divisions;
            for iv in 0..=SURFACE_INVERSION_SCAN_DIVISIONS {
                let v = v_lo + span_v * iv as f64 / divisions;
                let d = dist(u, v);
                if d < best {
                    best = d;
                    best_u = u;
                    best_v = v;
                }
            }
        }
        let mut step_u = span_u / divisions;
        let mut step_v = span_v / divisions;
        for _ in 0..SURFACE_INVERSION_REFINEMENT_STEPS {
            let mut improved = false;
            for du in [-1.0_f64, 0.0, 1.0] {
                for dv in [-1.0_f64, 0.0, 1.0] {
                    if du == 0.0 && dv == 0.0 {
                        continue;
                    }
                    let u = (best_u + du * step_u).clamp(u_lo, u_hi);
                    let v = (best_v + dv * step_v).clamp(v_lo, v_hi);
                    let d = dist(u, v);
                    if d < best {
                        best = d;
                        best_u = u;
                        best_v = v;
                        improved = true;
                    }
                }
            }
            if !improved {
                step_u *= 0.5;
                step_v *= 0.5;
                let stop_u = span_u * 1e-12; // numeric-const: inversion stop at parameter round-off scale
                let stop_v = span_v * 1e-12; // numeric-const: inversion stop at parameter round-off scale
                if step_u <= stop_u && step_v <= stop_v {
                    break;
                }
            }
        }
        (best_u, best_v, best)
    }
}

/// Maximum deviation of a B-spline surface cell from the bilinear patch
/// through its corners, probed at [`CELL_SAMPLE_FRACTIONS`], plus the
/// distance of the fourth corner from the plane of the other three
/// (the planarity error a quad facet would carry).
fn bspline_cell_deviation(surface: &BSplineSurface, u0: f64, u1: f64, v0: f64, v1: f64) -> f64 {
    let c00 = surface.eval(u0, v0);
    let c10 = surface.eval(u1, v0);
    let c01 = surface.eval(u0, v1);
    let c11 = surface.eval(u1, v1);
    let mut deviation = 0.0_f64;
    let normal = (c10 - c00).cross(c01 - c00);
    if let Some(unit) = normal.normalized() {
        deviation = deviation.max((c11 - c00).dot(unit).abs());
    }
    for &s in &CELL_SAMPLE_FRACTIONS {
        for &t in &CELL_SAMPLE_FRACTIONS {
            let bilinear = c00 * ((1.0 - s) * (1.0 - t))
                + c10 * (s * (1.0 - t))
                + c01 * ((1.0 - s) * t)
                + c11 * (s * t);
            let point = surface.eval(u0 + s * (u1 - u0), v0 + t * (v1 - v0));
            deviation = deviation.max(point.distance(bilinear));
        }
    }
    deviation
}

/// Structured grid lines over a parameter rectangle: start from the
/// mandatory lines (rectangle bounds plus boundary-edge endpoint
/// parameters) and repeatedly insert the midlines of the worst cell
/// while its deviation exceeds `dev_tol`, capped at
/// [`MAX_BSPLINE_FACE_CELLS`] cells.
fn bspline_grid_lines(
    surface: &BSplineSurface,
    u_lines_in: &[f64],
    v_lines_in: &[f64],
    dev_tol: f64,
) -> (Vec<f64>, Vec<f64>) {
    fn cleaned(mut lines: Vec<f64>) -> Vec<f64> {
        lines.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        lines.dedup();
        lines
    }
    let mut u_lines = cleaned(u_lines_in.to_vec());
    let mut v_lines = cleaned(v_lines_in.to_vec());
    loop {
        let nu = u_lines.len().saturating_sub(1);
        let nv = v_lines.len().saturating_sub(1);
        if nu == 0 || nv == 0 {
            break;
        }
        let mut worst = 0.0_f64;
        let mut worst_cell = (0_usize, 0_usize);
        for j in 0..nv {
            for i in 0..nu {
                let d = bspline_cell_deviation(
                    surface,
                    u_lines[i],
                    u_lines[i + 1],
                    v_lines[j],
                    v_lines[j + 1],
                );
                if d > worst {
                    worst = d;
                    worst_cell = (i, j);
                }
            }
        }
        if worst.partial_cmp(&dev_tol) != Some(std::cmp::Ordering::Greater) {
            break;
        }
        let (wi, wj) = worst_cell;
        let mid_u = 0.5 * (u_lines[wi] + u_lines[wi + 1]);
        let mid_v = 0.5 * (v_lines[wj] + v_lines[wj + 1]);
        let can_u = mid_u > u_lines[wi] && mid_u < u_lines[wi + 1];
        let can_v = mid_v > v_lines[wj] && mid_v < v_lines[wj + 1];
        let cells = nu * nv;
        // Prefer splitting both axes; fall back to one axis at the cap.
        let (split_u, split_v) = if can_u && can_v && (nu + 1) * (nv + 1) <= MAX_BSPLINE_FACE_CELLS
        {
            (true, true)
        } else if can_u && cells + nv <= MAX_BSPLINE_FACE_CELLS {
            (true, false)
        } else if can_v && cells + nu <= MAX_BSPLINE_FACE_CELLS {
            (false, true)
        } else {
            break;
        };
        if split_u {
            u_lines.push(mid_u);
            u_lines = cleaned(u_lines);
        }
        if split_v {
            v_lines.push(mid_v);
            v_lines = cleaned(v_lines);
        }
    }
    (u_lines, v_lines)
}

/// Sample a straight (LINE) master edge into parameter-space points:
/// `out` already holds `uv_a`; appends `uv_b`. The midpoint is inverted
/// onto the surface and the segment subdivides while the surface point
/// over the parameter chord deviates from the 3D midpoint by more than
/// `tol_len / 4`, so the polyline in `(u, v)` tracks the true edge.
#[allow(clippy::too_many_arguments)]
fn sample_straight_edge_uv(
    surface: &BSplineSurface,
    pa: Vec3,
    pb: Vec3,
    uv_a: (f64, f64),
    uv_b: (f64, f64),
    tol_len: f64,
    depth: usize,
    out: &mut Vec<(f64, f64)>,
) {
    let pm = (pa + pb) * 0.5;
    let (mu, mv, dist) = surface.invert(pm);
    let depth_cap = 12_usize; // numeric-const: recursion depth cap for straight-edge uv sampling
    if depth >= depth_cap || !dist.is_finite() {
        out.push(uv_b);
        return;
    }
    let du = uv_b.0 - uv_a.0;
    let dv = uv_b.1 - uv_a.1;
    let len2 = du * du + dv * dv;
    let frac = if len2 > 0.0 {
        (((mu - uv_a.0) * du + (mv - uv_a.1) * dv) / len2).clamp(0.0, 1.0)
    } else {
        0.0 // numeric-const: degenerate parameter chord projects to its start
    };
    let chord = (uv_a.0 + frac * du, uv_a.1 + frac * dv);
    let on_surface = surface.eval(chord.0, chord.1);
    if on_surface.distance(pm) <= tol_len / 4.0 {
        out.push(uv_b);
        return;
    }
    sample_straight_edge_uv(surface, pa, pm, uv_a, (mu, mv), tol_len, depth + 1, out);
    sample_straight_edge_uv(surface, pm, pb, (mu, mv), uv_b, tol_len, depth + 1, out);
}

/// Signed double area of a parameter-space polygon.
fn uv_polygon_area2(polygon: &[(f64, f64)]) -> f64 {
    let mut area2 = 0.0_f64;
    for index in 0..polygon.len() {
        let (ua, va) = polygon[index];
        let (ub, vb) = polygon[(index + 1) % polygon.len()];
        area2 += ua * vb - ub * va;
    }
    area2
}

/// Clip a parameter-space polygon by the half-plane left of the directed
/// edge `a -> b` (Sutherland–Hodgman for one convex clip edge). Points
/// with cross product at least `-eps` count as inside.
fn clip_uv_half_plane(
    polygon: &[(f64, f64)],
    a: (f64, f64),
    b: (f64, f64),
    eps: f64,
) -> Vec<(f64, f64)> {
    if polygon.is_empty() {
        return Vec::new();
    }
    let edge = (b.0 - a.0, b.1 - a.1);
    let cross = |p: (f64, f64)| edge.0 * (p.1 - a.1) - edge.1 * (p.0 - a.0);
    let mut out = Vec::with_capacity(polygon.len() + 1);
    for index in 0..polygon.len() {
        let current = polygon[index];
        let previous = polygon[(index + polygon.len() - 1) % polygon.len()];
        let (cur_in, prev_in) = (cross(current) >= -eps, cross(previous) >= -eps);
        if cur_in != prev_in {
            let (cp, cc) = (cross(previous), cross(current));
            let frac = if cc != cp { cp / (cp - cc) } else { 0.0 }; // numeric-const: fallback crossing fraction
            out.push((
                previous.0 + frac * (current.0 - previous.0),
                previous.1 + frac * (current.1 - previous.1),
            ));
        }
        if cur_in {
            out.push(current);
        }
    }
    out
}

/// Which side of a parameter rectangle a boundary segment lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RectSide {
    Bottom,
    Top,
    Left,
    Right,
}

/// One refined boundary segment of a B-spline face.
#[derive(Clone, Copy, Debug)]
struct BoundarySegmentInfo {
    side: RectSide,
    /// Segment index along the side, in increasing parameter.
    index: usize,
    /// Whether the segment edge runs in increasing parameter.
    ascending: bool,
}

/// Trimmed-boundary data for a prepared B-spline surface face whose
/// single loop is not a parameter rectangle: the convex loop polygon
/// in parameter space (counter-clockwise), the re-chained boundary
/// segment edges keyed by sorted endpoint vertex indices, and every
/// boundary chain point with its vertex (for snapping clipped facet
/// corners onto the shared chain vertices).
#[derive(Clone, Debug)]
struct TrimmedBsplinePrep {
    polygon_uv: Vec<(f64, f64)>,
    /// Axis-aligned rectangular holes (u0, u1, v0, v1) strictly inside
    /// the outer polygon; grid cells centred inside are skipped.
    holes_uv: Vec<(f64, f64, f64, f64)>,
    boundary_edges: HashMap<(u32, u32), EdgeId>,
    boundary_points: Vec<((f64, f64), VertexId)>,
}

/// A prepared B-spline surface face: parsed surface, structured grid
/// lines, and the refined boundary segment edges (already inserted in
/// the reader's edge cache, before any loop was built).
#[derive(Clone, Debug)]
struct BsplineFacePrep {
    surface: BSplineSurface,
    /// `#id B_SPLINE_SURFACE_WITH_KNOTS`, for `Unsupported` reports.
    surface_label: String,
    u_lines: Vec<f64>,
    v_lines: Vec<f64>,
    segments: HashMap<EdgeId, BoundarySegmentInfo>,
    /// `Some` for a trimmed (non-rectangular convex loop) face; the
    /// rectangle `segments` are then unused.
    trimmed: Option<TrimmedBsplinePrep>,
}

/// A master curve with no kernel `CurveGeom` counterpart, imported by
/// subdivision into line segments (see `Reader::sampled_edge_chain`).
#[derive(Clone, Debug)]
enum SampledCurve {
    BSpline(Box<BSplineCurve>),
    Hyperbola {
        centre: Vec3,
        x_axis: Vec3,
        y_axis: Vec3,
        semi_major: f64,
        semi_minor: f64,
    },
}

/// A `SampledCurve` prepared for one edge: hyperbola branch fixed from
/// the edge endpoints (`point = centre + branch*a*cosh(t)*x + b*sinh(t)*y`
/// on that branch).
#[derive(Clone, Debug)]
enum PreparedCurve {
    BSpline(Box<BSplineCurve>),
    Hyperbola {
        centre: Vec3,
        x_axis: Vec3,
        y_axis: Vec3,
        semi_major: f64,
        semi_minor: f64,
        branch: f64,
    },
}

impl PreparedCurve {
    fn eval(&self, t: f64) -> Vec3 {
        match self {
            Self::BSpline(curve) => curve.eval(t),
            Self::Hyperbola {
                centre,
                x_axis,
                y_axis,
                semi_major,
                semi_minor,
                branch,
            } => {
                *centre
                    + *x_axis * (*branch * semi_major * t.cosh())
                    + *y_axis * (*semi_minor * t.sinh())
            }
        }
    }

    fn domain(&self) -> Option<(f64, f64)> {
        match self {
            Self::BSpline(curve) => Some(curve.domain()),
            Self::Hyperbola { .. } => None,
        }
    }

    fn param_of(&self, point: Vec3, what: &str) -> Result<f64, StepReadError> {
        match self {
            Self::BSpline(curve) => Ok(curve.param_of(point)),
            Self::Hyperbola {
                centre,
                x_axis,
                y_axis,
                semi_major,
                semi_minor,
                branch,
            } => {
                let rel = point - *centre;
                let u = rel.dot(*x_axis);
                let v = rel.dot(*y_axis);
                if !u.is_finite() || u * branch <= 0.0 {
                    return Err(invalid(format!(
                        "{what}: point is not on the hyperbola branch in use"
                    )));
                }
                let _ = semi_major;
                Ok((v / semi_minor).asinh())
            }
        }
    }
}

/// Distance from `p` to the segment `a`--`b` (the sagitta estimate used
/// by the subdivision criterion).
fn point_segment_distance(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let ab = b - a;
    let len2 = ab.length_squared();
    if len2 == 0.0 {
        return p.distance(a);
    }
    let t = ((p - a).dot(ab) / len2).clamp(0.0, 1.0);
    p.distance(a + ab * t)
}

/// Recursively subdivide the parameter interval `[ta, tb]` into sample
/// points (appended to `out`, which must already hold `eval(ta)`),
/// stopping when the midpoint deviation from the chord is at most
/// `dev_tol`, the depth cap is hit, or this subtree's segment budget
/// (`budget` leaves) is exhausted.
#[allow(clippy::too_many_arguments)]
fn subdivide_sampled(
    curve: &PreparedCurve,
    ta: f64,
    pa: Vec3,
    tb: f64,
    pb: Vec3,
    dev_tol: f64,
    budget: usize,
    depth: usize,
    out: &mut Vec<Vec3>,
) {
    let tm = 0.5 * (ta + tb);
    if budget <= 1 || depth >= MAX_SUBDIVISION_DEPTH || !(tm > ta && tm < tb) {
        out.push(pb);
        return;
    }
    let pm = curve.eval(tm);
    if point_segment_distance(pm, pa, pb) <= dev_tol {
        out.push(pb);
        return;
    }
    let left = budget / 2;
    subdivide_sampled(curve, ta, pa, tm, pm, dev_tol, left, depth + 1, out);
    subdivide_sampled(
        curve,
        tm,
        pm,
        tb,
        pb,
        dev_tol,
        budget - left,
        depth + 1,
        out,
    );
}

/// Expanded oriented-edge uses: `(edge, sense)` pairs in traversal
/// order and the traversal start point of each use.
type OrientedUses = (Vec<(EdgeId, bool)>, Vec<Vec3>);

#[derive(Clone, Debug)]
struct EdgeInfo {
    /// Plumb edges from `p0` to `p1` in order: one for an analytic
    /// curve, a chain of line segments for a subdivided master curve.
    chain: Vec<EdgeId>,
    /// Points along the edge from `p0` to `p1` inclusive, one per
    /// chain vertex (`chain.len() + 1` entries).
    points: Vec<Vec3>,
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
    /// Parsed B-spline/hyperbola master curves, by (unwrapped) entity id.
    sampled_curves: HashMap<u32, SampledCurve>,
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
    /// Prepared B-spline surface faces (grid + refined boundary chains),
    /// by STEP face id. Populated before any face of a shell is built.
    bspline_preps: HashMap<u32, BsplineFacePrep>,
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

    /// Unwrap `SURFACE_CURVE`/`SEAM_CURVE` wrappers to the master curve
    /// entity id (the curve itself when unwrapped).
    fn master_curve_ref(&self, id: u32, depth: usize) -> Result<u32, StepReadError> {
        if depth > 32 {
            return Err(invalid(format!(
                "curve entity #{id}: SURFACE_CURVE/SEAM_CURVE wrapping is nested too deeply"
            )));
        }
        let name = self.type_name(id)?;
        if name == "SURFACE_CURVE" || name == "SEAM_CURVE" {
            let (_, args) = self.args_for(id, &[&name])?;
            let inner = ref_arg(&args, 1, &format!("{name} #{id}"))?;
            self.master_curve_ref(inner, depth + 1)
        } else {
            Ok(id)
        }
    }

    /// Parse a `B_SPLINE_CURVE_WITH_KNOTS`/`B_SPLINE_CURVE` entity (simple
    /// or complex-entity form, optionally rational) into a `BSplineCurve`.
    fn parse_bspline(
        &mut self,
        id: u32,
        calls: &[(String, Vec<Value>)],
    ) -> Result<BSplineCurve, StepReadError> {
        let what = format!("B_SPLINE_CURVE #{id}");
        let find = |name: &str| calls.iter().find(|(n, _)| n == name).map(|(_, a)| a);
        let bspline_args = find("B_SPLINE_CURVE");
        let knots_args = find("B_SPLINE_CURVE_WITH_KNOTS");
        let rational_args = calls
            .iter()
            .find(|(n, _)| {
                n == "RATIONAL_B_SPLINE_CURVE" || n == "RATIONAL_B_SPLINE_CURVE_WITH_KNOTS"
            })
            .map(|(_, a)| a);
        // Degree and control points: a complex entity carries them in
        // `B_SPLINE_CURVE(degree, controls, ...)`; a simple
        // `B_SPLINE_CURVE_WITH_KNOTS('', degree, controls, ...)` carries
        // them flattened at arguments 1 and 2.
        let (degree_value, control_value): (&Value, &Value) = if let Some(args) = bspline_args {
            match args.first() {
                Some(Value::Number(_)) => (arg_at(args, 0, &what)?, arg_at(args, 1, &what)?),
                Some(Value::Str(_)) => (arg_at(args, 1, &what)?, arg_at(args, 2, &what)?),
                _ => return Err(invalid(format!("{what}: malformed B_SPLINE_CURVE"))),
            }
        } else if let Some(args) = knots_args {
            (arg_at(args, 1, &what)?, arg_at(args, 2, &what)?)
        } else {
            return Err(invalid(format!("{what}: no B_SPLINE_CURVE component")));
        };
        let degree_f =
            number_of(degree_value).ok_or_else(|| invalid(format!("{what}: missing degree")))?;
        if !degree_f.is_finite() || degree_f < 1.0 || degree_f.fract() != 0.0 {
            return Err(invalid(format!("{what}: invalid degree {degree_f}")));
        }
        let degree = degree_f as usize;
        let control_refs = refs_of(control_value, &what)?;
        let n = control_refs.len();
        if n <= degree {
            return Err(invalid(format!(
                "{what}: {n} control points for degree {degree}"
            )));
        }
        // Knot vector: from `B_SPLINE_CURVE_WITH_KNOTS` (complex form:
        // `(multiplicities, knots, spec)`; flattened simple form:
        // arguments 6 and 7), or uniform `0, 1, 2, ...` for a bare
        // `B_SPLINE_CURVE`.
        let knots: Vec<f64> = if let Some(args) = knots_args {
            let (mult_value, knot_value) = if bspline_args.is_some() {
                (arg_at(args, 0, &what)?, arg_at(args, 1, &what)?)
            } else {
                (arg_at(args, 6, &what)?, arg_at(args, 7, &what)?)
            };
            let multiplicities = numbers_of(mult_value, &what)?;
            let distinct = numbers_of(knot_value, &what)?;
            expand_knot_vector(&multiplicities, &distinct, &what)?
        } else {
            (0..=(n + degree)).map(|i| i as f64).collect()
        };
        if knots.len() != n + degree + 1 {
            return Err(invalid(format!(
                "{what}: {} knots for {n} control points of degree {degree}",
                knots.len()
            )));
        }
        if knots.windows(2).any(|w| w[1] < w[0]) {
            return Err(invalid(format!("{what}: knots are not non-decreasing")));
        }
        let weights: Vec<f64> = if let Some(args) = rational_args {
            numbers_of(arg_at(args, 0, &what)?, &what)?
        } else {
            vec![1.0; n]
        };
        if weights.len() != n {
            return Err(invalid(format!(
                "{what}: {} weights for {n} control points",
                weights.len()
            )));
        }
        let mut control = Vec::with_capacity(n);
        for (reference, weight) in control_refs.iter().zip(&weights) {
            if !weight.is_finite() || *weight <= 0.0 {
                return Err(invalid(format!("{what}: invalid weight {weight}")));
            }
            let point = self.point(*reference)?;
            control.push([
                point.x * weight,
                point.y * weight,
                point.z * weight,
                *weight,
            ]);
        }
        Ok(BSplineCurve {
            degree,
            knots,
            control,
        })
    }

    fn is_bspline_surface_id(&self, id: u32) -> bool {
        match self.entities.get(&id) {
            Some(entity) => entity.calls.iter().any(|(name, _)| {
                matches!(
                    name.as_str(),
                    "B_SPLINE_SURFACE"
                        | "B_SPLINE_SURFACE_WITH_KNOTS"
                        | "RATIONAL_B_SPLINE_SURFACE"
                        | "RATIONAL_B_SPLINE_SURFACE_WITH_KNOTS"
                )
            }),
            None => false,
        }
    }

    fn bspline_surface_label(&self, id: u32) -> String {
        match self.entities.get(&id) {
            Some(entity) => {
                let name = entity
                    .calls
                    .iter()
                    .find(|(name, _)| name.contains("WITH_KNOTS"))
                    .or_else(|| entity.calls.first())
                    .map_or("B_SPLINE_SURFACE_WITH_KNOTS", |call| call.0.as_str());
                format!("#{id} {name}")
            }
            None => format!("#{id} B_SPLINE_SURFACE_WITH_KNOTS"),
        }
    }

    /// Parse a `B_SPLINE_SURFACE_WITH_KNOTS` entity (simple or
    /// complex-entity form, optionally rational) into a
    /// [`BSplineSurface`]. A B-spline surface without a knots component
    /// has no knot vector to evaluate against and is `Unsupported`.
    fn parse_bspline_surface(&self, id: u32) -> Result<BSplineSurface, StepReadError> {
        let what = format!("B_SPLINE_SURFACE #{id}");
        let calls = &self.entity(id)?.calls;
        let find = |name: &str| calls.iter().find(|(n, _)| n == name).map(|(_, a)| a);
        let bspline_args = find("B_SPLINE_SURFACE");
        let knots_args = find("B_SPLINE_SURFACE_WITH_KNOTS");
        let rational_args = calls
            .iter()
            .find(|(n, _)| {
                n == "RATIONAL_B_SPLINE_SURFACE" || n == "RATIONAL_B_SPLINE_SURFACE_WITH_KNOTS"
            })
            .map(|(_, a)| a);
        let Some(knots_args) = knots_args else {
            let found = calls.first().map_or("?", |c| c.0.as_str());
            return Err(unsupported(format!("#{id} {found}")));
        };
        // Degrees and control grid: a complex entity carries them in
        // `B_SPLINE_SURFACE(u_degree, v_degree, grid, ...)`; a simple
        // `B_SPLINE_SURFACE_WITH_KNOTS('', u_degree, v_degree, grid, ...)`
        // carries them flattened at arguments 1..4.
        let (u_degree_value, v_degree_value, grid_value): (&Value, &Value, &Value) =
            if let Some(args) = bspline_args {
                match args.first() {
                    Some(Value::Number(_)) => (
                        arg_at(args, 0, &what)?,
                        arg_at(args, 1, &what)?,
                        arg_at(args, 2, &what)?,
                    ),
                    Some(Value::Str(_)) => (
                        arg_at(args, 1, &what)?,
                        arg_at(args, 2, &what)?,
                        arg_at(args, 3, &what)?,
                    ),
                    _ => return Err(invalid(format!("{what}: malformed B_SPLINE_SURFACE"))),
                }
            } else {
                (
                    arg_at(knots_args, 1, &what)?,
                    arg_at(knots_args, 2, &what)?,
                    arg_at(knots_args, 3, &what)?,
                )
            };
        let degree_of = |value: &Value, axis: &str| -> Result<usize, StepReadError> {
            let degree_f = number_of(value)
                .ok_or_else(|| invalid(format!("{what}: missing {axis} degree")))?;
            if !degree_f.is_finite() || degree_f < 1.0 || degree_f.fract() != 0.0 {
                return Err(invalid(format!("{what}: invalid {axis} degree {degree_f}")));
            }
            Ok(degree_f as usize)
        };
        let u_degree = degree_of(u_degree_value, "u")?;
        let v_degree = degree_of(v_degree_value, "v")?;
        // Knot vectors: complex form `(u_mults, v_mults, u_knots, v_knots,
        // spec)`; flattened simple form either argument 4..8 in the short
        // spelling, or arguments 8..12 in the full AP214 spelling
        // `(name, u_deg, v_deg, grid, form, u_closed, v_closed,
        // self_intersect, u_mults, v_mults, u_knots, v_knots, spec)` that
        // OCCT writes (argument 4 is then an enumeration, not a list).
        let (u_mult_value, v_mult_value, u_knot_value, v_knot_value): (
            &Value,
            &Value,
            &Value,
            &Value,
        ) = if bspline_args.is_some() {
            (
                arg_at(knots_args, 0, &what)?,
                arg_at(knots_args, 1, &what)?,
                arg_at(knots_args, 2, &what)?,
                arg_at(knots_args, 3, &what)?,
            )
        } else if matches!(arg_at(knots_args, 4, &what)?, Value::List(_)) {
            (
                arg_at(knots_args, 4, &what)?,
                arg_at(knots_args, 5, &what)?,
                arg_at(knots_args, 6, &what)?,
                arg_at(knots_args, 7, &what)?,
            )
        } else {
            (
                arg_at(knots_args, 8, &what)?,
                arg_at(knots_args, 9, &what)?,
                arg_at(knots_args, 10, &what)?,
                arg_at(knots_args, 11, &what)?,
            )
        };
        let u_knots = expand_knot_vector(
            &numbers_of(u_mult_value, &what)?,
            &numbers_of(u_knot_value, &what)?,
            &what,
        )?;
        let v_knots = expand_knot_vector(
            &numbers_of(v_mult_value, &what)?,
            &numbers_of(v_knot_value, &what)?,
            &what,
        )?;
        if u_knots.len() <= u_degree || v_knots.len() <= v_degree {
            return Err(invalid(format!("{what}: knot vector too short")));
        }
        let nu = u_knots.len() - u_degree - 1;
        let nv = v_knots.len() - v_degree - 1;
        if u_knots.windows(2).any(|w| w[1] < w[0]) || v_knots.windows(2).any(|w| w[1] < w[0]) {
            return Err(invalid(format!("{what}: knots are not non-decreasing")));
        }
        let Value::List(rows) = grid_value else {
            return Err(invalid(format!("{what}: expected a control point grid")));
        };
        let mut grid_refs: Vec<Vec<u32>> = Vec::with_capacity(rows.len());
        for row in rows {
            grid_refs.push(refs_of(row, &what)?);
        }
        if grid_refs.len() != nu || grid_refs.iter().any(|row| row.len() != nv) {
            return Err(invalid(format!(
                "{what}: control grid is {}x{} for degrees ({u_degree}, {v_degree}) with {} u-knots and {} v-knots",
                grid_refs.len(),
                grid_refs.first().map_or(0, |row| row.len()),
                u_knots.len(),
                v_knots.len()
            )));
        }
        let weights: Vec<Vec<f64>> = if let Some(args) = rational_args {
            let Value::List(weight_rows) = arg_at(args, 0, &what)? else {
                return Err(invalid(format!(
                    "{what}: expected a weight grid in RATIONAL_B_SPLINE_SURFACE"
                )));
            };
            let mut parsed = Vec::with_capacity(weight_rows.len());
            for row in weight_rows {
                parsed.push(numbers_of(row, &what)?);
            }
            parsed
        } else {
            vec![vec![1.0; nv]; nu]
        };
        if weights.len() != nu || weights.iter().any(|row| row.len() != nv) {
            return Err(invalid(format!(
                "{what}: weight grid does not match the {}x{nv} control grid",
                weights.len()
            )));
        }
        let mut control = Vec::with_capacity(nu);
        for u in 0..nu {
            let mut row = Vec::with_capacity(nv);
            for v in 0..nv {
                let weight = weights[u][v];
                if !weight.is_finite() || weight <= 0.0 {
                    return Err(invalid(format!(
                        "{what}: invalid weight {weight} at ({u}, {v})"
                    )));
                }
                let point = self.point(grid_refs[u][v])?;
                row.push([point.x * weight, point.y * weight, point.z * weight, weight]);
            }
            control.push(row);
        }
        Ok(BSplineSurface {
            u_degree,
            v_degree,
            u_knots,
            v_knots,
            control,
        })
    }

    /// The parsed sampled master curve for entity `#id`, when it is a
    /// B-spline or hyperbola; `None` for analytic/unsupported curves
    /// (the analytic path then reports them as before).
    fn sampled_curve(&mut self, id: u32) -> Result<Option<SampledCurve>, StepReadError> {
        if let Some(existing) = self.sampled_curves.get(&id) {
            return Ok(Some(existing.clone()));
        }
        let calls = self.entity(id)?.calls.clone();
        let parsed = if calls.iter().any(|(name, _)| name == "HYPERBOLA") {
            let (_, args) = self.args_for(id, &["HYPERBOLA"])?;
            let what = format!("HYPERBOLA #{id}");
            let placement_ref = ref_arg(&args, 1, &what)?;
            let frame = self.placement(placement_ref)?;
            // `HYPERBOLA('', placement, semi_major_axis, semi_minor_axis)`.
            let semi_major = number_of(arg_at(&args, 2, &what)?)
                .ok_or_else(|| invalid(format!("{what}: missing semi-major axis")))?;
            let semi_minor = number_of(arg_at(&args, 3, &what)?)
                .ok_or_else(|| invalid(format!("{what}: missing semi-minor axis")))?;
            if !semi_major.is_finite()
                || semi_major <= 0.0
                || !semi_minor.is_finite()
                || semi_minor <= 0.0
            {
                return Err(invalid(format!("{what}: invalid semi-axes")));
            }
            // STEP parametrisation on one branch:
            // `centre + branch*a*cosh(t)*x + b*sinh(t)*y`.
            Some(SampledCurve::Hyperbola {
                centre: frame.location,
                x_axis: frame.x,
                y_axis: frame.y,
                semi_major,
                semi_minor,
            })
        } else if calls
            .iter()
            .any(|(name, _)| name == "B_SPLINE_CURVE_WITH_KNOTS" || name == "B_SPLINE_CURVE")
        {
            Some(SampledCurve::BSpline(Box::new(
                self.parse_bspline(id, &calls)?,
            )))
        } else {
            None
        };
        if let Some(parsed) = &parsed {
            self.sampled_curves.insert(id, parsed.clone());
        }
        Ok(parsed)
    }

    /// The sampled master curve for `master_id` prepared for the edge
    /// from `p0` to `p1` (hyperbola branch fixed by the endpoints).
    fn prepared_sampled(
        &mut self,
        master_id: u32,
        p0: Vec3,
        p1: Vec3,
        what: &str,
    ) -> Result<Option<PreparedCurve>, StepReadError> {
        let Some(raw) = self.sampled_curve(master_id)? else {
            return Ok(None);
        };
        let prepared = match raw {
            SampledCurve::BSpline(curve) => PreparedCurve::BSpline(curve),
            SampledCurve::Hyperbola {
                centre,
                x_axis,
                y_axis,
                semi_major,
                semi_minor,
            } => {
                let u0 = (p0 - centre).dot(x_axis);
                let u1 = (p1 - centre).dot(x_axis);
                if !u0.is_finite()
                    || !u1.is_finite()
                    || u0 == 0.0
                    || u1 == 0.0
                    || (u0 > 0.0) != (u1 > 0.0)
                {
                    return Err(invalid(format!(
                        "{what}: endpoints are not on a single hyperbola branch"
                    )));
                }
                PreparedCurve::Hyperbola {
                    centre,
                    x_axis,
                    y_axis,
                    semi_major,
                    semi_minor,
                    branch: if u0 > 0.0 { 1.0 } else { -1.0 },
                }
            }
        };
        Ok(Some(prepared))
    }

    /// Build an edge chain for a subdivided master curve: sample the
    /// curve between the parameters of `p0` and `p1` by recursive
    /// subdivision (midpoint deviation at most `tol.len / 4`, at most
    /// [`MAX_SEGMENTS_PER_EDGE`] segments), then connect consecutive
    /// sample points with line edges. Endpoints are the original edge
    /// vertices exactly; interior points become new welded vertices.
    #[allow(clippy::too_many_arguments)]
    fn sampled_edge_chain(
        &mut self,
        what: &str,
        curve: PreparedCurve,
        v0: VertexId,
        v1: VertexId,
        p0: Vec3,
        p1: Vec3,
        same_sense: bool,
    ) -> Result<EdgeInfo, StepReadError> {
        let closed = v0 == v1;
        let (ta, tb, descending) = if closed {
            let Some((lo, hi)) = curve.domain() else {
                return Err(invalid(format!(
                    "{what}: closed edge on a curve without a bounded domain"
                )));
            };
            (lo, hi, !same_sense)
        } else {
            let ta = curve.param_of(p0, what)?;
            let tb = curve.param_of(p1, what)?;
            (ta, tb, tb < ta)
        };
        let (lo_t, hi_t) = if descending { (tb, ta) } else { (ta, tb) };
        if !lo_t.is_finite() || !hi_t.is_finite() || hi_t <= lo_t {
            return Err(invalid(format!(
                "{what}: degenerate parameter range {lo_t}..{hi_t}"
            )));
        }
        // Sagitta budget: midpoint deviation at most tol.len/4.
        let dev_tol = self.tol.len / 4.0;
        let start = curve.eval(lo_t);
        let mut points = vec![start];
        subdivide_sampled(
            &curve,
            lo_t,
            start,
            hi_t,
            curve.eval(hi_t),
            dev_tol,
            MAX_SEGMENTS_PER_EDGE,
            0,
            &mut points,
        );
        if descending {
            points.reverse();
        }
        // Endpoints are the original vertices exactly.
        points[0] = p0;
        if let Some(last) = points.last_mut() {
            *last = p1;
        }
        if points.len() < 2 {
            return Err(invalid(format!(
                "{what}: sampled curve produced no segments"
            )));
        }
        let mut pairs: Vec<(VertexId, Vec3)> = vec![(v0, p0)];
        for point in &points[1..points.len() - 1] {
            let vertex = self.vertex_at(*point);
            if pairs.last().is_some_and(|(last, _)| *last != vertex) {
                pairs.push((vertex, *point));
            }
        }
        if pairs.last().is_some_and(|(last, _)| *last != v1) {
            pairs.push((v1, p1));
        }
        let mut chain = Vec::new();
        let mut chain_points = vec![pairs[0].1];
        for window in pairs.windows(2) {
            let ((va, pa), (vb, pb)) = (window[0], window[1]);
            let delta = pb - pa;
            let len = delta.length();
            if va == vb || len == 0.0 {
                continue;
            }
            let direction = delta / len;
            let curve_id = self.builder.add_curve(CurveGeom::Line(Line {
                origin: pa,
                direction,
            }));
            chain.push(
                self.builder
                    .add_edge(curve_id, va, vb, 0.0, len, self.tol.len),
            );
            chain_points.push(pb);
        }
        if chain.is_empty() {
            return Err(invalid(format!(
                "{what}: sampled curve produced no segments"
            )));
        }
        Ok(EdgeInfo {
            chain,
            points: chain_points,
        })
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
            return Ok(existing.clone());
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
        // A B-spline/hyperbola master curve (possibly under a
        // SURFACE_CURVE/SEAM_CURVE wrapper) becomes a chain of line
        // edges; the chain is cached on this EDGE_CURVE so every loop
        // using the edge shares the same segment edges.
        let master_ref = self.master_curve_ref(curve_ref, 0)?;
        if let Some(prepared) = self.prepared_sampled(master_ref, p0, p1, &what)? {
            let info = self.sampled_edge_chain(&what, prepared, v0, v1, p0, p1, same_sense)?;
            self.edges.insert(id, info.clone());
            return Ok(info);
        }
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
            chain: vec![edge_id],
            points: vec![p0, p1],
        };
        self.edges.insert(id, info.clone());
        Ok(info)
    }

    /// An oriented edge use expanded to Plumb uses: builder edge ids with
    /// coedge senses (a subdivided edge contributes its whole chain,
    /// reversed segment-by-segment when the orientation flips) and the
    /// traversal start point of each use (for loop area estimation).
    /// `(EDGE_CURVE reference, orientation)` of an `ORIENTED_EDGE`.
    fn oriented_edge_ref(&self, id: u32) -> Result<(u32, bool), StepReadError> {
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
        Ok((edge_ref, orientation))
    }

    fn oriented_edge(&mut self, id: u32) -> Result<OrientedUses, StepReadError> {
        let (edge_ref, orientation) = self.oriented_edge_ref(id)?;
        let info = self.edge(edge_ref)?;
        // Orientation relates the traversal to the edge direction
        // (edge_start -> edge_end == Plumb v0 -> v1), which is exactly
        // the Plumb coedge sense; the EDGE_CURVE same_sense (relation
        // to the curve parameter) is already encoded in (t0, t1). A
        // subdivided edge splices in its segment chain in traversal
        // order, each segment flipped when the orientation flips.
        if orientation {
            let starts = info.points[..info.points.len() - 1].to_vec();
            let uses = info.chain.iter().map(|edge| (*edge, true)).collect();
            Ok((uses, starts))
        } else {
            let starts: Vec<Vec3> = info.points[1..].iter().rev().copied().collect();
            let uses = info.chain.iter().rev().map(|edge| (*edge, false)).collect();
            Ok((uses, starts))
        }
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
            let (mut edge_uses, mut starts) = self.oriented_edge(edge_ref)?;
            uses.append(&mut edge_uses);
            points.append(&mut starts);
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

    /// Prepare a B-spline surface face for faceted import: parse its
    /// surface, require a single parameter-rectangle outer boundary,
    /// choose structured grid lines, and re-chain every boundary edge
    /// into segments between consecutive grid lines (inserted into the
    /// edge cache). This must run before any loop of the shell is built
    /// so neighbouring faces expand the refined chains. Returns `false`
    /// when the face surface is not a B-spline surface. A non-rectangular
    /// or otherwise unrechainable boundary is `Unsupported` naming the
    /// surface entity.
    fn prepare_bspline_face(&mut self, face_id: u32) -> Result<bool, StepReadError> {
        #[derive(Clone, Debug)]
        struct Desc {
            edge_curve_id: u32,
            v0: VertexId,
            v1: VertexId,
            p0: Vec3,
            p1: Vec3,
            curve_ref: u32,
        }
        #[derive(Clone, Copy, Debug)]
        struct Plan {
            desc_index: usize,
            side: RectSide,
            ascending: bool,
            start_param: f64,
            end_param: f64,
        }

        let (_, args) = self.args_for(face_id, &["ADVANCED_FACE"])?;
        let what = format!("ADVANCED_FACE #{face_id}");
        if args.len() < 4 {
            return Err(invalid(format!("{what}: expected 4 arguments")));
        }
        let bound_refs = refs_of(arg_at(&args, 1, &what)?, &what)?;
        let surface_ref = ref_arg(&args, 2, &what)?;
        if !self.is_bspline_surface_id(surface_ref) {
            return Ok(false);
        }
        if self.bspline_preps.contains_key(&face_id) {
            return Ok(true);
        }
        let label = self.bspline_surface_label(surface_ref);
        let surface = self.parse_bspline_surface(surface_ref)?;
        if bound_refs.is_empty() {
            return Err(unsupported(label));
        }
        // Bounds in listed order: exactly one outer bound (or the sole
        // bound), the rest holes. The rectangle path below requires a
        // single bound; the trimmed path accepts rectangular holes.
        let mut bound_loops: Vec<(bool, Vec<u32>)> = Vec::with_capacity(bound_refs.len());
        let mut outer_seen = false;
        for &bound_ref in &bound_refs {
            let bound_name = self.type_name(bound_ref)?;
            if bound_name != "FACE_BOUND" && bound_name != "FACE_OUTER_BOUND" {
                return Err(unsupported(label.clone()));
            }
            let is_outer = bound_name == "FACE_OUTER_BOUND" || bound_refs.len() == 1;
            if is_outer && outer_seen {
                return Err(unsupported(label.clone()));
            }
            outer_seen |= is_outer;
            let (_, bound_args) = self.args_for(bound_ref, &["FACE_BOUND", "FACE_OUTER_BOUND"])?;
            let loop_ref = ref_arg(&bound_args, 1, &format!("{bound_name} #{bound_ref}"))?;
            if self.type_name(loop_ref)? != "EDGE_LOOP" {
                return Err(unsupported(label.clone()));
            }
            let (_, loop_args) = self.args_for(loop_ref, &["EDGE_LOOP"])?;
            let oriented_refs = refs_of(
                arg_at(&loop_args, 1, &format!("EDGE_LOOP #{loop_ref}"))?,
                &format!("EDGE_LOOP #{loop_ref}"),
            )?;
            if oriented_refs.is_empty() {
                return Err(unsupported(label.clone()));
            }
            bound_loops.push((is_outer, oriented_refs));
        }
        if !outer_seen {
            return Err(unsupported(label));
        }
        let outer_pos = bound_loops
            .iter()
            .position(|(is_outer, _)| *is_outer)
            .expect("outer checked");
        let has_holes = bound_loops.len() > 1;
        let mut descs: Vec<Desc> = Vec::new();
        // Listed loop traversals per bound: `(desc index, EDGE_CURVE
        // direction)` in listed order (the trimmed path needs the loop
        // order; the rectangle path does not).
        let mut loop_orders: Vec<Vec<(usize, bool)>> = Vec::with_capacity(bound_loops.len());
        let mut loop_repeat = false;
        for (_, oriented_refs) in &bound_loops {
            let mut loop_order: Vec<(usize, bool)> = Vec::with_capacity(oriented_refs.len());
            for oriented_ref in oriented_refs {
                let oriented_ref = *oriented_ref;
                let (edge_curve_id, orientation) = self.oriented_edge_ref(oriented_ref)?;
                let desc_index = if let Some(existing) = descs
                    .iter()
                    .position(|desc| desc.edge_curve_id == edge_curve_id)
                {
                    existing
                } else {
                    let (_, edge_args) = self.args_for(edge_curve_id, &["EDGE_CURVE"])?;
                    let edge_what = format!("EDGE_CURVE #{edge_curve_id}");
                    let start_ref = ref_arg(&edge_args, 1, &edge_what)?;
                    let end_ref = ref_arg(&edge_args, 2, &edge_what)?;
                    let curve_ref = ref_arg(&edge_args, 3, &edge_what)?;
                    let v0 = self.vertex(start_ref)?;
                    let v1 = self.vertex(end_ref)?;
                    descs.push(Desc {
                        edge_curve_id,
                        v0,
                        v1,
                        p0: self.welded[v0.index()],
                        p1: self.welded[v1.index()],
                        curve_ref,
                    });
                    descs.len() - 1
                };
                if loop_order.iter().any(|(index, _)| *index == desc_index) {
                    loop_repeat = true;
                }
                loop_order.push((desc_index, orientation));
            }
            loop_orders.push(loop_order);
        }
        let loop_order = loop_orders[outer_pos].clone();
        if descs.is_empty() {
            return Err(unsupported(label));
        }
        // Invert every distinct boundary endpoint onto the surface.
        let mut endpoints: Vec<(VertexId, f64, f64)> = Vec::new();
        for desc in &descs {
            for vertex in [desc.v0, desc.v1] {
                if endpoints.iter().any(|(existing, _, _)| *existing == vertex) {
                    continue;
                }
                let (u, v, dist) = surface.invert(self.welded[vertex.index()]);
                if !dist.is_finite() || dist > self.tol.len {
                    return Err(unsupported(label));
                }
                endpoints.push((vertex, u, v));
            }
        }
        let uv_of = |vertex: VertexId| {
            endpoints
                .iter()
                .find(|(existing, _, _)| *existing == vertex)
                .map(|(_, u, v)| (*u, *v))
        };
        let u0 = endpoints
            .iter()
            .map(|(_, u, _)| *u)
            .fold(f64::INFINITY, f64::min);
        let u1 = endpoints
            .iter()
            .map(|(_, u, _)| *u)
            .fold(f64::NEG_INFINITY, f64::max);
        let v0 = endpoints
            .iter()
            .map(|(_, _, v)| *v)
            .fold(f64::INFINITY, f64::min);
        let v1 = endpoints
            .iter()
            .map(|(_, _, v)| *v)
            .fold(f64::NEG_INFINITY, f64::max);
        if !(u1 > u0 && v1 > v0) {
            return Err(unsupported(label));
        }
        // Parameter tolerance for "on the rectangle side": the length
        // tolerance converted through the local parameter scale.
        let param_eps = |axis_u: bool| -> f64 {
            let span = if axis_u { u1 - u0 } else { v1 - v0 };
            let frac = 0.001; // numeric-const: finite-difference fraction of span
            let (lo, hi, mid_fixed) = if axis_u {
                let mid = 0.5 * (v0 + v1);
                (
                    (0.5 * (u0 + u1) - frac * span).max(u0),
                    (0.5 * (u0 + u1) + frac * span).min(u1),
                    mid,
                )
            } else {
                let mid = 0.5 * (u0 + u1);
                (
                    (0.5 * (v0 + v1) - frac * span).max(v0),
                    (0.5 * (v0 + v1) + frac * span).min(v1),
                    mid,
                )
            };
            if hi <= lo {
                return span * 1e-6; // numeric-const: fallback parameter tolerance fraction of span
            }
            let pa = if axis_u {
                surface.eval(lo, mid_fixed)
            } else {
                surface.eval(mid_fixed, lo)
            };
            let pb = if axis_u {
                surface.eval(hi, mid_fixed)
            } else {
                surface.eval(mid_fixed, hi)
            };
            let scale = (pb - pa).length() / (hi - lo);
            if scale > 0.0 {
                (self.tol.len / scale).max(span * 1e-9) // numeric-const: parameter round-off floor, fraction of span
            } else {
                span * 1e-6 // numeric-const: fallback parameter tolerance fraction of span
            }
        };
        let eps_u = param_eps(true);
        let eps_v = param_eps(false);
        // Rectangle test: all four corners present, every endpoint on
        // the rectangle, and every boundary edge along one side. A
        // failed test falls through to the trimmed-convex path below
        // (and finally to `Unsupported` there).
        let corners_present = [(u0, v0), (u0, v1), (u1, v0), (u1, v1)]
            .iter()
            .all(|(cu, cv)| {
                endpoints
                    .iter()
                    .any(|(_, u, v)| (u - cu).abs() <= eps_u && (v - cv).abs() <= eps_v)
            });
        let endpoints_on_rect = endpoints.iter().all(|(_, u, v)| {
            (u - u0).abs() <= eps_u
                || (u - u1).abs() <= eps_u
                || (v - v0).abs() <= eps_v
                || (v - v1).abs() <= eps_v
        });
        let mut rect_plans: Option<Vec<Plan>> =
            if !has_holes && corners_present && endpoints_on_rect {
                Some(Vec::with_capacity(descs.len()))
            } else {
                None
            };
        if rect_plans.is_some() {
            for (desc_index, desc) in descs.iter().enumerate() {
                let Some((ua, va)) = uv_of(desc.v0) else {
                    rect_plans = None;
                    break;
                };
                let Some((ub, vb)) = uv_of(desc.v1) else {
                    rect_plans = None;
                    break;
                };
                let side_params = if (va - v0).abs() <= eps_v && (vb - v0).abs() <= eps_v {
                    Some((RectSide::Bottom, ua, ub))
                } else if (va - v1).abs() <= eps_v && (vb - v1).abs() <= eps_v {
                    Some((RectSide::Top, ua, ub))
                } else if (ua - u0).abs() <= eps_u && (ub - u0).abs() <= eps_u {
                    Some((RectSide::Left, va, vb))
                } else if (ua - u1).abs() <= eps_u && (ub - u1).abs() <= eps_u {
                    Some((RectSide::Right, va, vb))
                } else {
                    None
                };
                let Some((side, start_param, end_param)) = side_params else {
                    rect_plans = None;
                    break;
                };
                let eps_axis = if matches!(side, RectSide::Bottom | RectSide::Top) {
                    eps_u
                } else {
                    eps_v
                };
                if (end_param - start_param).abs() <= eps_axis {
                    rect_plans = None;
                    break;
                }
                if let Some(plans) = rect_plans.as_mut() {
                    plans.push(Plan {
                        desc_index,
                        side,
                        ascending: end_param > start_param,
                        start_param,
                        end_param,
                    });
                }
            }
        }
        if rect_plans.is_none() {
            // Trimmed path: a single convex loop (in parameter space)
            // whose edges are line / B-spline master curves, each
            // monotone in `u` or `v`. Anything else is `Unsupported`.
            if loop_repeat || loop_order.len() < 3 || descs.iter().any(|desc| desc.v0 == desc.v1) {
                return Err(unsupported(label));
            }
            let traversal: Vec<(VertexId, VertexId)> = loop_order
                .iter()
                .map(|&(desc_index, orientation)| {
                    let desc = &descs[desc_index];
                    if orientation {
                        (desc.v0, desc.v1)
                    } else {
                        (desc.v1, desc.v0)
                    }
                })
                .collect();
            let chained = traversal.windows(2).all(|w| w[0].1 == w[1].0)
                && traversal
                    .last()
                    .is_some_and(|last| last.1 == traversal[0].0);
            if !chained {
                return Err(unsupported(label));
            }
            #[derive(Clone)]
            enum TrimKind {
                Line,
                BSpline(BSplineCurve),
            }
            // Parameter-space samples of every boundary edge, in
            // EDGE_CURVE direction (`v0 -> v1`).
            let mut edge_uv: Vec<Vec<(f64, f64)>> = Vec::with_capacity(descs.len());
            let mut edge_kind: Vec<TrimKind> = Vec::with_capacity(descs.len());
            for desc in &descs {
                let Some(uv_a) = uv_of(desc.v0) else {
                    return Err(unsupported(label.clone()));
                };
                let Some(uv_b) = uv_of(desc.v1) else {
                    return Err(unsupported(label.clone()));
                };
                let master_ref = self.master_curve_ref(desc.curve_ref, 0)?;
                let master_name = self.type_name(master_ref)?;
                let mut uv_samples: Vec<(f64, f64)>;
                let kind = match master_name.as_str() {
                    "LINE" => {
                        uv_samples = vec![uv_a];
                        sample_straight_edge_uv(
                            &surface,
                            desc.p0,
                            desc.p1,
                            uv_a,
                            uv_b,
                            self.tol.len,
                            0,
                            &mut uv_samples,
                        );
                        TrimKind::Line
                    }
                    "B_SPLINE_CURVE"
                    | "B_SPLINE_CURVE_WITH_KNOTS"
                    | "RATIONAL_B_SPLINE_CURVE"
                    | "RATIONAL_B_SPLINE_CURVE_WITH_KNOTS" => {
                        let Some(SampledCurve::BSpline(curve)) = self.sampled_curve(master_ref)?
                        else {
                            return Err(unsupported(label.clone()));
                        };
                        let curve = (*curve).clone();
                        let prepared = PreparedCurve::BSpline(Box::new(curve.clone()));
                        let ta = curve.param_of(desc.p0);
                        let tb = curve.param_of(desc.p1);
                        if !ta.is_finite() || !tb.is_finite() || ta == tb {
                            return Err(unsupported(label.clone()));
                        }
                        let descending = tb < ta;
                        let (lo, hi) = if descending { (tb, ta) } else { (ta, tb) };
                        let start_point = prepared.eval(lo);
                        let mut points = vec![start_point];
                        subdivide_sampled(
                            &prepared,
                            lo,
                            start_point,
                            hi,
                            prepared.eval(hi),
                            self.tol.len / 4.0,
                            MAX_SEGMENTS_PER_EDGE / 4,
                            0,
                            &mut points,
                        );
                        if descending {
                            points.reverse();
                        }
                        if points.len() < 2 {
                            return Err(unsupported(label.clone()));
                        }
                        points[0] = desc.p0;
                        if let Some(last) = points.last_mut() {
                            *last = desc.p1;
                        }
                        uv_samples = Vec::with_capacity(points.len());
                        for (index, point) in points.iter().enumerate() {
                            if index == 0 {
                                uv_samples.push(uv_a);
                            } else if index + 1 == points.len() {
                                uv_samples.push(uv_b);
                            } else {
                                let (u, v, dist) = surface.invert(*point);
                                if !dist.is_finite() || dist > self.tol.len {
                                    return Err(unsupported(label.clone()));
                                }
                                uv_samples.push((u, v));
                            }
                        }
                        TrimKind::BSpline(curve)
                    }
                    other => {
                        eprintln!(
                            "UNSUPPORTED-ARM master={other} curve_ref={}",
                            desc.curve_ref
                        );
                        return Err(unsupported(label.clone()));
                    }
                };
                let u_inc = uv_samples.windows(2).all(|w| w[1].0 >= w[0].0 - eps_u);
                let u_dec = uv_samples.windows(2).all(|w| w[1].0 <= w[0].0 + eps_u);
                let v_inc = uv_samples.windows(2).all(|w| w[1].1 >= w[0].1 - eps_v);
                let v_dec = uv_samples.windows(2).all(|w| w[1].1 <= w[0].1 + eps_v);
                if !(u_inc || u_dec || v_inc || v_dec) {
                    return Err(unsupported(label.clone()));
                }
                // The parameter chords between samples must track the
                // master curve on the surface, or the clipped facets
                // would not lie on the true boundary.
                for window in uv_samples.windows(2) {
                    // numeric-const: chord probe fractions between samples
                    for &frac in &[0.25_f64, 0.5, 0.75] {
                        let point = surface.eval(
                            window[0].0 + frac * (window[1].0 - window[0].0),
                            window[0].1 + frac * (window[1].1 - window[0].1),
                        );
                        let on_master = match &kind {
                            TrimKind::Line => {
                                point_segment_distance(point, desc.p0, desc.p1) <= self.tol.len
                            }
                            TrimKind::BSpline(curve) => {
                                curve.eval(curve.param_of(point)).distance(point) <= self.tol.len
                            }
                        };
                        if !on_master {
                            return Err(unsupported(label.clone()));
                        }
                    }
                }
                edge_uv.push(uv_samples);
                edge_kind.push(kind);
            }
            // Loop polygon in listed traversal order, normalised to
            // counter-clockwise in parameter space.
            let mut polygon_uv: Vec<(f64, f64)> = Vec::new();
            for &(desc_index, orientation) in &loop_order {
                let samples = &edge_uv[desc_index];
                if orientation {
                    polygon_uv.extend_from_slice(&samples[..samples.len() - 1]);
                } else {
                    let mut reversed: Vec<(f64, f64)> = samples.iter().rev().copied().collect();
                    reversed.pop();
                    polygon_uv.extend(reversed);
                }
            }
            let mut deduped: Vec<(f64, f64)> = Vec::with_capacity(polygon_uv.len());
            for point in polygon_uv {
                let duplicate = deduped.last().is_some_and(|last: &(f64, f64)| {
                    (last.0 - point.0).abs() <= eps_u && (last.1 - point.1).abs() <= eps_v
                });
                if !duplicate {
                    deduped.push(point);
                }
            }
            if deduped.len() > 1
                && (deduped[0].0 - deduped.last().map_or(0.0, |p| p.0)).abs() <= eps_u
                && (deduped[0].1 - deduped.last().map_or(0.0, |p| p.1)).abs() <= eps_v
            {
                deduped.pop();
            }
            let mut polygon_uv = deduped;
            if polygon_uv.len() < 3 {
                return Err(unsupported(label));
            }
            let area2 = uv_polygon_area2(&polygon_uv);
            if !area2.is_finite() || area2 == 0.0 {
                return Err(unsupported(label));
            }
            if area2 < 0.0 {
                polygon_uv.reverse();
            }
            let pu0 = polygon_uv.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
            let pu1 = polygon_uv
                .iter()
                .map(|p| p.0)
                .fold(f64::NEG_INFINITY, f64::max);
            let pv0 = polygon_uv.iter().map(|p| p.1).fold(f64::INFINITY, f64::min);
            let pv1 = polygon_uv
                .iter()
                .map(|p| p.1)
                .fold(f64::NEG_INFINITY, f64::max);
            if !(pu1 > pu0 && pv1 > pv0) {
                return Err(unsupported(label));
            }
            // Convexity (counter-clockwise turns only, collinearity
            // allowed): Sutherland–Hodgman cell clipping by half-planes
            // is only valid for a convex clip polygon.
            let cross_eps = 1e-9_f64 * (pu1 - pu0) * (pv1 - pv0); // numeric-const: convexity tolerance, fraction of bbox area
            let n_poly = polygon_uv.len();
            for index in 0..n_poly {
                let a = polygon_uv[(index + n_poly - 1) % n_poly];
                let b = polygon_uv[index];
                let c = polygon_uv[(index + 1) % n_poly];
                let cross = (b.0 - a.0) * (c.1 - b.1) - (b.1 - a.1) * (c.0 - b.0);
                if !cross.is_finite() || cross < -cross_eps {
                    return Err(unsupported(label));
                }
            }
            // Rectangular holes: each hole loop must be chained,
            // axis-aligned in (u, v), and strictly inside the outer
            // bbox; mandatory grid lines at its vertex parameters then
            // align cells with its edges (centred cells inside are
            // skipped at faceting time).
            let mut holes_rects: Vec<(f64, f64, f64, f64)> = Vec::new();
            for (bi, hole_order) in loop_orders.iter().enumerate() {
                if bi == outer_pos {
                    continue;
                }
                let hole_traversal: Vec<(VertexId, VertexId)> = hole_order
                    .iter()
                    .map(|&(desc_index, orientation)| {
                        let desc = &descs[desc_index];
                        if orientation {
                            (desc.v0, desc.v1)
                        } else {
                            (desc.v1, desc.v0)
                        }
                    })
                    .collect();
                let hole_chained = hole_traversal.windows(2).all(|w| w[0].1 == w[1].0)
                    && hole_traversal
                        .last()
                        .is_some_and(|last| last.1 == hole_traversal[0].0);
                if !hole_chained || hole_traversal.len() < 4 {
                    return Err(unsupported(label.clone()));
                }
                let mut hu0 = f64::INFINITY;
                let mut hu1 = f64::NEG_INFINITY;
                let mut hv0 = f64::INFINITY;
                let mut hv1 = f64::NEG_INFINITY;
                for &(desc_index, _) in hole_order {
                    let desc = &descs[desc_index];
                    let Some((ua, va)) = uv_of(desc.v0) else {
                        return Err(unsupported(label.clone()));
                    };
                    let Some((ub, vb)) = uv_of(desc.v1) else {
                        return Err(unsupported(label.clone()));
                    };
                    if (ua - ub).abs() > eps_u && (va - vb).abs() > eps_v {
                        return Err(unsupported(label.clone()));
                    }
                    hu0 = hu0.min(ua.min(ub));
                    hu1 = hu1.max(ua.max(ub));
                    hv0 = hv0.min(va.min(vb));
                    hv1 = hv1.max(va.max(vb));
                }
                if !(hu1 > hu0 && hv1 > hv0)
                    || hu0 <= pu0 + eps_u
                    || hu1 >= pu1 - eps_u
                    || hv0 <= pv0 + eps_v
                    || hv1 >= pv1 - eps_v
                {
                    return Err(unsupported(label.clone()));
                }
                if holes_rects
                    .iter()
                    .any(|&(a0, a1, b0, b1)| hu0 < a1 && hu1 > a0 && hv0 < b1 && hv1 > b0)
                {
                    return Err(unsupported(label.clone()));
                }
                holes_rects.push((hu0, hu1, hv0, hv1));
            }
            // Mandatory grid lines: loop bbox plus every boundary
            // vertex parameter, then deviation subdivision as usual.
            let mut u_lines_trim: Vec<f64> = vec![pu0, pu1];
            let mut v_lines_trim: Vec<f64> = vec![pv0, pv1];
            for (_, u, v) in &endpoints {
                u_lines_trim.push(*u);
                v_lines_trim.push(*v);
            }
            let (u_lines_trim, v_lines_trim) =
                bspline_grid_lines(&surface, &u_lines_trim, &v_lines_trim, self.tol.len / 4.0);
            // Re-chain every boundary edge at sample points and at
            // crossings with grid lines, so each clipped facet boundary
            // sub-segment is exactly one chain segment.
            let mut boundary_edges: HashMap<(u32, u32), EdgeId> = HashMap::new();
            let mut boundary_points: Vec<((f64, f64), VertexId)> = Vec::new();
            for (desc_index, desc) in descs.iter().enumerate() {
                let samples = &edge_uv[desc_index];
                let mut keyed: Vec<(usize, f64, (f64, f64))> = Vec::new();
                for (seg, sample) in samples.iter().enumerate() {
                    keyed.push((seg, 0.0, *sample)); // numeric-const: segment start fraction
                }
                for seg in 0..samples.len() - 1 {
                    let (a, b) = (samples[seg], samples[seg + 1]);
                    if a.0 != b.0 {
                        let (lo, hi) = if a.0 < b.0 { (a.0, b.0) } else { (b.0, a.0) };
                        for &line in &u_lines_trim {
                            if line > lo && line < hi {
                                let frac = (line - a.0) / (b.0 - a.0);
                                keyed.push((seg, frac, (line, a.1 + frac * (b.1 - a.1))));
                            }
                        }
                    }
                    if a.1 != b.1 {
                        let (lo, hi) = if a.1 < b.1 { (a.1, b.1) } else { (b.1, a.1) };
                        for &line in &v_lines_trim {
                            if line > lo && line < hi {
                                let frac = (line - a.1) / (b.1 - a.1);
                                keyed.push((seg, frac, (a.0 + frac * (b.0 - a.0), line)));
                            }
                        }
                    }
                }
                if let Some(last) = samples.last() {
                    keyed.push((samples.len() - 1, 1.0, *last)); // numeric-const: segment end fraction
                }
                keyed.sort_by(|x, y| {
                    x.0.cmp(&y.0)
                        .then_with(|| x.1.partial_cmp(&y.1).unwrap_or(std::cmp::Ordering::Equal))
                });
                let mut chain_uv: Vec<(f64, f64)> = Vec::new();
                for (_, _, uv) in keyed {
                    let duplicate = chain_uv.last().is_some_and(|last: &(f64, f64)| {
                        (last.0 - uv.0).abs() <= eps_u && (last.1 - uv.1).abs() <= eps_v
                    });
                    if !duplicate {
                        chain_uv.push(uv);
                    }
                }
                if let (Some(first), Some(sample_first)) = (chain_uv.first_mut(), samples.first()) {
                    *first = *sample_first;
                }
                if let (Some(last), Some(sample_last)) = (chain_uv.last_mut(), samples.last()) {
                    *last = *sample_last;
                }
                if chain_uv.len() < 2 {
                    return Err(unsupported(label.clone()));
                }
                let count = chain_uv.len();
                let mut chain_points: Vec<Vec3> = Vec::with_capacity(count);
                for (position, uv) in chain_uv.iter().enumerate() {
                    let point = if position == 0 {
                        desc.p0
                    } else if position + 1 == count {
                        desc.p1
                    } else {
                        surface.eval(uv.0, uv.1)
                    };
                    chain_points.push(point);
                }
                for point in &chain_points[1..count - 1] {
                    let on_master = match &edge_kind[desc_index] {
                        TrimKind::Line => {
                            point_segment_distance(*point, desc.p0, desc.p1) <= self.tol.len
                        }
                        TrimKind::BSpline(curve) => {
                            curve.eval(curve.param_of(*point)).distance(*point) <= self.tol.len
                        }
                    };
                    if !on_master {
                        return Err(unsupported(label.clone()));
                    }
                }
                let mut vertices: Vec<VertexId> = Vec::with_capacity(count);
                for (position, point) in chain_points.iter().enumerate() {
                    let vertex = if position == 0 {
                        desc.v0
                    } else if position + 1 == count {
                        desc.v1
                    } else {
                        self.vertex_at(*point)
                    };
                    vertices.push(vertex);
                }
                for (uv, vertex) in chain_uv.iter().zip(vertices.iter()) {
                    boundary_points.push((*uv, *vertex));
                }
                let chain_edges: Vec<EdgeId> = if let Some(existing) =
                    self.edges.get(&desc.edge_curve_id).cloned()
                {
                    let used_by_loop = existing
                        .chain
                        .iter()
                        .any(|edge| self.builder.brep().coedges.iter().any(|c| c.edge == *edge));
                    if used_by_loop || existing.points != chain_points {
                        return Err(unsupported(label.clone()));
                    }
                    existing.chain
                } else {
                    let mut fresh = Vec::with_capacity(count - 1);
                    let mut fresh_points = vec![chain_points[0]];
                    for position in 0..count - 1 {
                        let (va, vb) = (vertices[position], vertices[position + 1]);
                        let (pa, pb) = (chain_points[position], chain_points[position + 1]);
                        let delta = pb - pa;
                        let len = delta.length();
                        if va == vb || len == 0.0 {
                            return Err(unsupported(label.clone()));
                        }
                        let curve_id = self.builder.add_curve(CurveGeom::Line(Line {
                            origin: pa,
                            direction: delta / len,
                        }));
                        fresh.push(
                            self.builder
                                .add_edge(curve_id, va, vb, 0.0, len, self.tol.len),
                        );
                        fresh_points.push(pb);
                    }
                    self.edges.insert(
                        desc.edge_curve_id,
                        EdgeInfo {
                            chain: fresh.clone(),
                            points: fresh_points,
                        },
                    );
                    fresh
                };
                if chain_edges.len() + 1 != vertices.len() {
                    return Err(unsupported(label.clone()));
                }
                for (position, seg_edge) in chain_edges.iter().enumerate() {
                    let (va, vb) = (vertices[position], vertices[position + 1]);
                    let key = (
                        va.index().min(vb.index()) as u32,
                        va.index().max(vb.index()) as u32,
                    );
                    boundary_edges.insert(key, *seg_edge);
                }
            }
            self.bspline_preps.insert(
                face_id,
                BsplineFacePrep {
                    surface,
                    surface_label: label,
                    u_lines: u_lines_trim,
                    v_lines: v_lines_trim,
                    segments: HashMap::new(),
                    trimmed: Some(TrimmedBsplinePrep {
                        polygon_uv,
                        holes_uv: holes_rects,
                        boundary_edges,
                        boundary_points,
                    }),
                },
            );
            return Ok(true);
        }
        let plans = rect_plans.ok_or_else(|| {
            invalid(format!(
                "ADVANCED_FACE #{face_id}: B-spline boundary was neither rectangular nor trimmed"
            ))
        })?;
        // Mandatory grid lines: rectangle bounds plus every boundary
        // endpoint parameter along its side.
        let mut u_lines: Vec<f64> = vec![u0, u1];
        let mut v_lines: Vec<f64> = vec![v0, v1];
        for plan in &plans {
            match plan.side {
                RectSide::Bottom | RectSide::Top => {
                    u_lines.push(plan.start_param);
                    u_lines.push(plan.end_param);
                }
                RectSide::Left | RectSide::Right => {
                    v_lines.push(plan.start_param);
                    v_lines.push(plan.end_param);
                }
            }
        }
        let (u_lines, v_lines) =
            bspline_grid_lines(&surface, &u_lines, &v_lines, self.tol.len / 4.0);
        let mut segments: HashMap<EdgeId, BoundarySegmentInfo> = HashMap::new();
        for plan in &plans {
            let desc = descs[plan.desc_index].clone();
            let (lines, eps_axis): (&[f64], f64) = match plan.side {
                RectSide::Bottom | RectSide::Top => (&u_lines, eps_u),
                RectSide::Left | RectSide::Right => (&v_lines, eps_v),
            };
            let lo_param = plan.start_param.min(plan.end_param);
            let hi_param = plan.start_param.max(plan.end_param);
            let mut params: Vec<f64> = lines
                .iter()
                .copied()
                .filter(|param| *param >= lo_param - eps_axis && *param <= hi_param + eps_axis)
                .collect();
            if params
                .first()
                .is_none_or(|first| (first - lo_param).abs() > eps_axis)
            {
                return Err(unsupported(label.clone()));
            }
            if params
                .last()
                .is_none_or(|last| (last - hi_param).abs() > eps_axis)
            {
                return Err(unsupported(label.clone()));
            }
            params.dedup();
            let side_point = |param: f64| match plan.side {
                RectSide::Bottom => surface.eval(param, v0),
                RectSide::Top => surface.eval(param, v1),
                RectSide::Left => surface.eval(u0, param),
                RectSide::Right => surface.eval(u1, param),
            };
            let mut ascending_points: Vec<Vec3> =
                params.iter().map(|param| side_point(*param)).collect();
            // Endpoints are the original vertices exactly.
            ascending_points[0] = if plan.ascending { desc.p0 } else { desc.p1 };
            let last_index = ascending_points.len() - 1;
            ascending_points[last_index] = if plan.ascending { desc.p1 } else { desc.p0 };
            #[derive(Clone, Copy, PartialEq)]
            enum Kind {
                Line,
                BSpline,
                Circle,
            }
            let master_ref = self.master_curve_ref(desc.curve_ref, 0)?;
            let master_name = self.type_name(master_ref)?;
            let kind = match master_name.as_str() {
                "LINE" => Kind::Line,
                "B_SPLINE_CURVE"
                | "B_SPLINE_CURVE_WITH_KNOTS"
                | "RATIONAL_B_SPLINE_CURVE"
                | "RATIONAL_B_SPLINE_CURVE_WITH_KNOTS" => Kind::BSpline,
                "CIRCLE" | "ELLIPSE" => Kind::Circle,
                _ => return Err(unsupported(label.clone())),
            };
            match kind {
                Kind::Line => {
                    for point in &ascending_points {
                        if point_segment_distance(*point, desc.p0, desc.p1) > self.tol.len {
                            return Err(unsupported(label.clone()));
                        }
                    }
                }
                Kind::BSpline => match self.sampled_curve(master_ref)? {
                    Some(SampledCurve::BSpline(curve)) => {
                        for point in &ascending_points[1..ascending_points.len() - 1] {
                            let on_curve = curve.eval(curve.param_of(*point));
                            if on_curve.distance(*point) > self.tol.len {
                                return Err(unsupported(label.clone()));
                            }
                        }
                    }
                    _ => return Err(unsupported(label.clone())),
                },
                Kind::Circle => {
                    if params.len() != 2 {
                        return Err(unsupported(label.clone()));
                    }
                }
            }
            let mut edge_points = ascending_points.clone();
            if !plan.ascending {
                edge_points.reverse();
            }
            // A chain already cached for this edge (an earlier prep, or a
            // loop already built from it) can only be reused if it is
            // unused and its points match the refined points exactly;
            // replacing a used chain would orphan its coedges.
            if let Some(existing) = self.edges.get(&desc.edge_curve_id).cloned() {
                let used_by_loop = existing
                    .chain
                    .iter()
                    .any(|edge| self.builder.brep().coedges.iter().any(|c| c.edge == *edge));
                if used_by_loop || existing.points != edge_points {
                    return Err(unsupported(label.clone()));
                }
                for (position, seg_edge) in existing.chain.iter().enumerate() {
                    let interval = if plan.ascending {
                        position
                    } else {
                        existing.chain.len() - 1 - position
                    };
                    let Some(index) = lines
                        .iter()
                        .position(|param| (param - params[interval]).abs() <= eps_axis)
                    else {
                        return Err(unsupported(label.clone()));
                    };
                    segments.insert(
                        *seg_edge,
                        BoundarySegmentInfo {
                            side: plan.side,
                            index,
                            ascending: plan.ascending,
                        },
                    );
                }
                continue;
            }
            match kind {
                Kind::Circle => {
                    let info = self.edge(desc.edge_curve_id)?;
                    let Some(index) = lines
                        .iter()
                        .position(|param| (param - params[0]).abs() <= eps_axis)
                    else {
                        return Err(unsupported(label.clone()));
                    };
                    for seg_edge in info.chain {
                        segments.insert(
                            seg_edge,
                            BoundarySegmentInfo {
                                side: plan.side,
                                index,
                                ascending: plan.ascending,
                            },
                        );
                    }
                }
                Kind::Line | Kind::BSpline => {
                    let mut ordered_params = params.clone();
                    let mut ordered_points = ascending_points.clone();
                    if !plan.ascending {
                        ordered_params.reverse();
                        ordered_points.reverse();
                    }
                    let count = ordered_points.len();
                    let mut vertices: Vec<VertexId> = Vec::with_capacity(count);
                    for (position, point) in ordered_points.iter().enumerate() {
                        let vertex = if position == 0 {
                            desc.v0
                        } else if position + 1 == count {
                            desc.v1
                        } else {
                            self.vertex_at(*point)
                        };
                        vertices.push(vertex);
                    }
                    let mut chain = Vec::new();
                    let mut chain_points = vec![ordered_points[0]];
                    for position in 0..count - 1 {
                        let (va, vb) = (vertices[position], vertices[position + 1]);
                        let (pa, pb) = (ordered_points[position], ordered_points[position + 1]);
                        let delta = pb - pa;
                        let len = delta.length();
                        if va == vb || len == 0.0 {
                            return Err(unsupported(label.clone()));
                        }
                        let curve_id = self.builder.add_curve(CurveGeom::Line(Line {
                            origin: pa,
                            direction: delta / len,
                        }));
                        let seg_edge =
                            self.builder
                                .add_edge(curve_id, va, vb, 0.0, len, self.tol.len);
                        chain.push(seg_edge);
                        chain_points.push(pb);
                        let lo = ordered_params[position].min(ordered_params[position + 1]);
                        let Some(index) = lines
                            .iter()
                            .position(|param| (param - lo).abs() <= eps_axis)
                        else {
                            return Err(unsupported(label.clone()));
                        };
                        segments.insert(
                            seg_edge,
                            BoundarySegmentInfo {
                                side: plan.side,
                                index,
                                ascending: plan.ascending,
                            },
                        );
                    }
                    self.edges.insert(
                        desc.edge_curve_id,
                        EdgeInfo {
                            chain,
                            points: chain_points,
                        },
                    );
                }
            }
        }
        self.bspline_preps.insert(
            face_id,
            BsplineFacePrep {
                surface,
                surface_label: label,
                u_lines,
                v_lines,
                segments,
                trimmed: None,
            },
        );
        Ok(true)
    }

    /// Build the planar facet faces for a prepared B-spline surface
    /// face. The original boundary loop is never added: boundary cells
    /// reuse the refined boundary segment edges from the prep, interior
    /// grid edges are shared by the two adjacent cells, and each cell
    /// loop runs counter-clockwise about the outward normal (the
    /// parametric order when `same_sense`, reversed otherwise). The
    /// listed bound orientation is cross-checked against `same_sense`
    /// in parameter space.
    fn bspline_grid_faces(
        &mut self,
        face_id: u32,
        prep: &BsplineFacePrep,
        same_sense: bool,
        bound_refs: &[u32],
    ) -> Result<Vec<FaceId>, StepReadError> {
        let what = format!("ADVANCED_FACE #{face_id}");
        // Trimmed faces (including rectangular holes) route before the
        // single-bound rectangle checks below.
        if prep.trimmed.is_some() {
            return self.bspline_trimmed_faces(face_id, prep, same_sense);
        }
        if bound_refs.len() != 1 {
            return Err(unsupported(prep.surface_label.clone()));
        }
        let bound_ref = bound_refs[0];
        let (_, bound_args) = self.args_for(bound_ref, &["FACE_BOUND", "FACE_OUTER_BOUND"])?;
        let bound_what = format!("FACE_BOUND #{bound_ref}");
        let loop_ref = ref_arg(&bound_args, 1, &bound_what)?;
        let orientation = last_bool(&bound_args, &bound_what)?;
        // Resolving the listed loop expands the refined boundary chains
        // (and caches their traversal points) without building a loop.
        let _uses = self.edge_loop_uses(loop_ref)?;
        let points = self.loop_points.get(&loop_ref).cloned().unwrap_or_default();
        if points.len() < 3 {
            return Err(invalid(format!(
                "{what}: degenerate B-spline boundary loop"
            )));
        }
        let mut uv_points: Vec<(f64, f64)> = Vec::with_capacity(points.len());
        for point in &points {
            let (u, v, _) = prep.surface.invert(*point);
            uv_points.push((u, v));
        }
        let mut area2 = 0.0_f64;
        for index in 0..uv_points.len() {
            let (u_a, v_a) = uv_points[index];
            let (u_b, v_b) = uv_points[(index + 1) % uv_points.len()];
            area2 += u_a * v_b - u_b * v_a;
        }
        let expected_sign = if orientation == same_sense { 1.0 } else { -1.0 };
        if area2.signum() != expected_sign {
            return Err(invalid(format!(
                "{what}: B-spline bound orientation is inconsistent with the face same_sense"
            )));
        }
        let nu = prep.u_lines.len().saturating_sub(1);
        let nv = prep.v_lines.len().saturating_sub(1);
        if nu == 0 || nv == 0 {
            return Err(invalid(format!("{what}: empty B-spline grid")));
        }
        // Grid vertices, welded (boundary points coincide with the
        // refined boundary chain vertices).
        let mut grid: Vec<Vec<VertexId>> = Vec::with_capacity(nv + 1);
        for j in 0..=nv {
            let mut row = Vec::with_capacity(nu + 1);
            for i in 0..=nu {
                let point = prep.surface.eval(prep.u_lines[i], prep.v_lines[j]);
                row.push(self.vertex_at(point));
            }
            grid.push(row);
        }
        let boundary_edge = |side: RectSide, index: usize| {
            prep.segments.iter().find_map(|(edge, info)| {
                (info.side == side && info.index == index).then_some(*edge)
            })
        };
        let mut horiz_edges: HashMap<(usize, usize), EdgeId> = HashMap::new();
        let mut vert_edges: HashMap<(usize, usize), EdgeId> = HashMap::new();
        let mut faces = Vec::with_capacity(nu * nv);
        for j in 0..nv {
            for i in 0..nu {
                let corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
                let order: [usize; 4] = if same_sense {
                    [0, 1, 2, 3]
                } else {
                    [0, 3, 2, 1]
                };
                let ordered: Vec<(usize, usize)> =
                    order.iter().map(|&corner| corners[corner]).collect();
                let mut uses: Vec<(EdgeId, bool)> = Vec::with_capacity(4);
                for position in 0..4 {
                    let (ia, ja) = ordered[position];
                    let (ib, jb) = ordered[(position + 1) % 4];
                    let va = grid[ja][ia];
                    let edge_id = if ia == ib {
                        let jmin = ja.min(jb);
                        if ia == 0 {
                            boundary_edge(RectSide::Left, jmin)
                        } else if ia == nu {
                            boundary_edge(RectSide::Right, jmin)
                        } else if let Some(existing) = vert_edges.get(&(ia, jmin)) {
                            Some(*existing)
                        } else {
                            let (v_lo, v_hi) = (grid[jmin][ia], grid[jmin + 1][ia]);
                            let (pa, pb) = (self.welded[v_lo.index()], self.welded[v_hi.index()]);
                            let delta = pb - pa;
                            let len = delta.length();
                            if len == 0.0 || v_lo == v_hi {
                                return Err(invalid(format!("{what}: degenerate grid edge")));
                            }
                            let curve_id = self.builder.add_curve(CurveGeom::Line(Line {
                                origin: pa,
                                direction: delta / len,
                            }));
                            let fresh =
                                self.builder
                                    .add_edge(curve_id, v_lo, v_hi, 0.0, len, self.tol.len);
                            vert_edges.insert((ia, jmin), fresh);
                            Some(fresh)
                        }
                    } else {
                        let imin = ia.min(ib);
                        if ja == 0 {
                            boundary_edge(RectSide::Bottom, imin)
                        } else if ja == nv {
                            boundary_edge(RectSide::Top, imin)
                        } else if let Some(existing) = horiz_edges.get(&(ja, imin)) {
                            Some(*existing)
                        } else {
                            let (v_lo, v_hi) = (grid[ja][imin], grid[ja][imin + 1]);
                            let (pa, pb) = (self.welded[v_lo.index()], self.welded[v_hi.index()]);
                            let delta = pb - pa;
                            let len = delta.length();
                            if len == 0.0 || v_lo == v_hi {
                                return Err(invalid(format!("{what}: degenerate grid edge")));
                            }
                            let curve_id = self.builder.add_curve(CurveGeom::Line(Line {
                                origin: pa,
                                direction: delta / len,
                            }));
                            let fresh =
                                self.builder
                                    .add_edge(curve_id, v_lo, v_hi, 0.0, len, self.tol.len);
                            horiz_edges.insert((ja, imin), fresh);
                            Some(fresh)
                        }
                    };
                    let Some(edge_id) = edge_id else {
                        return Err(invalid(format!(
                            "{what}: missing boundary segment for a grid cell"
                        )));
                    };
                    let intrinsic_v0 = self.builder.brep().edges[edge_id.index()].v0;
                    // A boundary segment's recorded direction must agree
                    // with the cell traversal along its side.
                    if let Some(info) = prep.segments.get(&edge_id) {
                        let traversal_increasing = if ia == ib { jb > ja } else { ib > ia };
                        if (va == intrinsic_v0) != (traversal_increasing == info.ascending) {
                            return Err(invalid(format!(
                                "{what}: boundary segment direction disagrees with the grid cell"
                            )));
                        }
                    }
                    uses.push((edge_id, va == intrinsic_v0));
                }
                let corner_point =
                    |corner: (usize, usize)| self.welded[grid[corner.1][corner.0].index()];
                let p0 = corner_point(ordered[0]);
                let p1 = corner_point(ordered[1]);
                let p3 = corner_point(ordered[3]);
                let plane = Plane::new(p0, p1 - p0, p3 - p0)
                    .ok_or_else(|| invalid(format!("{what}: degenerate planar facet cell")))?;
                let surface_id = self.builder.add_surface(SurfaceGeom::Plane(plane));
                let loop_id = self.builder.add_loop(&uses);
                faces.push(
                    self.builder
                        .add_face(surface_id, true, &[loop_id], self.tol.len),
                );
            }
        }
        Ok(faces)
    }

    /// Build the planar facet faces for a prepared trimmed B-spline
    /// surface face: clip every grid cell (counter-clockwise in
    /// parameter space) by the convex loop polygon, evaluate the
    /// clipped corners on the surface, and emit one planar facet per
    /// surviving clipped polygon. Boundary sub-segments reuse the
    /// re-chained segment edges from the prep; interior sub-segments
    /// along grid lines are shared between neighbouring cells through
    /// a vertex-pair edge cache, so the shell stays watertight. Loop
    /// order is counter-clockwise in parameter space when
    /// `same_sense`, reversed otherwise (mirroring the rectangle grid).
    fn bspline_trimmed_faces(
        &mut self,
        face_id: u32,
        prep: &BsplineFacePrep,
        same_sense: bool,
    ) -> Result<Vec<FaceId>, StepReadError> {
        let what = format!("ADVANCED_FACE #{face_id}");
        let trimmed = prep
            .trimmed
            .clone()
            .ok_or_else(|| invalid(format!("{what}: B-spline face has no trimmed prep")))?;
        let polygon = trimmed.polygon_uv.clone();
        let pu0 = polygon.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
        let pu1 = polygon
            .iter()
            .map(|p| p.0)
            .fold(f64::NEG_INFINITY, f64::max);
        let pv0 = polygon.iter().map(|p| p.1).fold(f64::INFINITY, f64::min);
        let pv1 = polygon
            .iter()
            .map(|p| p.1)
            .fold(f64::NEG_INFINITY, f64::max);
        let span_u = pu1 - pu0;
        let span_v = pv1 - pv0;
        let cross_eps = 1e-9_f64 * span_u * span_v; // numeric-const: clip tolerance, fraction of bbox area
        let snap_u = span_u * 1e-7; // numeric-const: snapped boundary-point tolerance, fraction of span
        let snap_v = span_v * 1e-7; // numeric-const: snapped boundary-point tolerance, fraction of span
        let nu = prep.u_lines.len().saturating_sub(1);
        let nv = prep.v_lines.len().saturating_sub(1);
        if nu == 0 || nv == 0 {
            return Err(invalid(format!("{what}: empty B-spline grid")));
        }
        let mut shared_edges: HashMap<(u32, u32), EdgeId> = HashMap::new();
        let mut faces: Vec<FaceId> = Vec::new();
        for j in 0..nv {
            for i in 0..nu {
                let (cu0, cu1) = (prep.u_lines[i], prep.u_lines[i + 1]);
                let (cv0, cv1) = (prep.v_lines[j], prep.v_lines[j + 1]);
                // Hole interiors: grid lines include every hole vertex
                // parameter, so hole-tiling cells never straddle a hole
                // edge — skip cells centred inside a rectangular hole.
                let centre_u = (cu0 + cu1) * 0.5;
                let centre_v = (cv0 + cv1) * 0.5;
                if trimmed.holes_uv.iter().any(|&(hu0, hu1, hv0, hv1)| {
                    centre_u > hu0 && centre_u < hu1 && centre_v > hv0 && centre_v < hv1
                }) {
                    continue;
                }
                let mut clipped = vec![(cu0, cv0), (cu1, cv0), (cu1, cv1), (cu0, cv1)];
                for index in 0..polygon.len() {
                    let a = polygon[index];
                    let b = polygon[(index + 1) % polygon.len()];
                    clipped = clip_uv_half_plane(&clipped, a, b, cross_eps);
                    if clipped.is_empty() {
                        break;
                    }
                }
                if clipped.len() < 3 {
                    continue;
                }
                let mut deduped: Vec<(f64, f64)> = Vec::with_capacity(clipped.len());
                for point in clipped {
                    let duplicate = deduped.last().is_some_and(|last: &(f64, f64)| {
                        (last.0 - point.0).abs() <= snap_u && (last.1 - point.1).abs() <= snap_v
                    });
                    if !duplicate {
                        deduped.push(point);
                    }
                }
                if deduped.len() > 1
                    && (deduped[0].0 - deduped.last().map_or(0.0, |p| p.0)).abs() <= snap_u
                    && (deduped[0].1 - deduped.last().map_or(0.0, |p| p.1)).abs() <= snap_v
                {
                    deduped.pop();
                }
                if deduped.len() < 3 || uv_polygon_area2(&deduped).abs() <= cross_eps {
                    continue;
                }
                let mut vertices: Vec<VertexId> = Vec::with_capacity(deduped.len());
                for uv in &deduped {
                    let snapped = trimmed
                        .boundary_points
                        .iter()
                        .find(|(buv, _)| {
                            (buv.0 - uv.0).abs() <= snap_u && (buv.1 - uv.1).abs() <= snap_v
                        })
                        .map(|(_, vertex)| *vertex);
                    let vertex = match snapped {
                        Some(vertex) => vertex,
                        None => {
                            let point = prep.surface.eval(uv.0, uv.1);
                            self.vertex_at(point)
                        }
                    };
                    if vertices.last() != Some(&vertex) {
                        vertices.push(vertex);
                    }
                }
                if vertices.len() > 1 && vertices[0] == vertices[vertices.len() - 1] {
                    vertices.pop();
                }
                if vertices.len() < 3 {
                    continue;
                }
                let ordered: Vec<VertexId> = if same_sense {
                    vertices.clone()
                } else {
                    vertices.iter().rev().copied().collect()
                };
                let ordered_points: Vec<Vec3> = ordered
                    .iter()
                    .map(|vertex| self.welded[vertex.index()])
                    .collect();
                let mut plane = None;
                'plane_search: for second in 1..ordered_points.len() {
                    for third in 0..ordered_points.len() {
                        if third == second || third == 0 {
                            continue;
                        }
                        if let Some(candidate) = Plane::new(
                            ordered_points[0],
                            ordered_points[second] - ordered_points[0],
                            ordered_points[third] - ordered_points[0],
                        ) {
                            plane = Some(candidate);
                            break 'plane_search;
                        }
                    }
                }
                let plane = plane
                    .ok_or_else(|| invalid(format!("{what}: degenerate planar facet cell")))?;
                let mut uses: Vec<(EdgeId, bool)> = Vec::with_capacity(ordered.len());
                for position in 0..ordered.len() {
                    let va = ordered[position];
                    let vb = ordered[(position + 1) % ordered.len()];
                    if va == vb {
                        return Err(invalid(format!("{what}: degenerate clipped facet")));
                    }
                    let key = (
                        va.index().min(vb.index()) as u32,
                        va.index().max(vb.index()) as u32,
                    );
                    let edge_id = if let Some(edge) = trimmed.boundary_edges.get(&key) {
                        *edge
                    } else if let Some(edge) = shared_edges.get(&key) {
                        *edge
                    } else {
                        let (pa, pb) = (self.welded[va.index()], self.welded[vb.index()]);
                        let delta = pb - pa;
                        let len = delta.length();
                        if len == 0.0 {
                            return Err(invalid(format!("{what}: degenerate clipped facet edge")));
                        }
                        let curve_id = self.builder.add_curve(CurveGeom::Line(Line {
                            origin: pa,
                            direction: delta / len,
                        }));
                        let fresh = self
                            .builder
                            .add_edge(curve_id, va, vb, 0.0, len, self.tol.len);
                        shared_edges.insert(key, fresh);
                        fresh
                    };
                    let intrinsic_v0 = self.builder.brep().edges[edge_id.index()].v0;
                    uses.push((edge_id, va == intrinsic_v0));
                }
                let surface_id = self.builder.add_surface(SurfaceGeom::Plane(plane));
                let loop_id = self.builder.add_loop(&uses);
                faces.push(
                    self.builder
                        .add_face(surface_id, true, &[loop_id], self.tol.len),
                );
            }
        }
        if faces.is_empty() {
            return Err(invalid(format!(
                "{what}: trimmed B-spline face has no facets"
            )));
        }
        Ok(faces)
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
        // B-spline surface faces become grids of planar facets (see
        // `prepare_bspline_face`); the prep normally already ran in
        // `shell_faces`, before any loop of the shell was built.
        if self.bspline_preps.contains_key(&id) || self.is_bspline_surface_id(surface_ref) {
            if !self.bspline_preps.contains_key(&id) {
                self.prepare_bspline_face(id)?;
            }
            let prep = self
                .bspline_preps
                .get(&id)
                .cloned()
                .ok_or_else(|| invalid(format!("{what}: B-spline face was not prepared")))?;
            let face_ids = self.bspline_grid_faces(id, &prep, same_sense, &bound_refs)?;
            self.faces.insert(id, face_ids.clone());
            return Ok(face_ids);
        }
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
                // Prepare B-spline surface faces first: their boundary
                // edges are re-chained at grid resolution before any
                // neighbouring face loop consumes them.
                for face_ref in &refs {
                    self.prepare_bspline_face(*face_ref)?;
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
/// whose pcurves are ignored), B-spline and hyperbola master edges
/// (subdivided into line chains; see the module docs), parameter-
/// rectangular B-spline surface faces (faceted into planar quad grids;
/// see the module docs), closed manifold
/// solids. A face whose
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
        sampled_curves: HashMap::new(),
        surfaces: HashMap::new(),
        edges: HashMap::new(),
        loops: HashMap::new(),
        loop_uses: HashMap::new(),
        loop_points: HashMap::new(),
        faces: HashMap::new(),
        bspline_preps: HashMap::new(),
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
    fn bspline_eval_matches_bezier_formulas() {
        // Cubic Bezier segment: knots [0,0,0,0,1,1,1,1].
        let cubic = BSplineCurve {
            degree: 3,
            knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            control: [
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(1.0, 2.0, 0.0),
                Vec3::new(3.0, 2.0, 0.0),
                Vec3::new(4.0, 0.0, 0.0),
            ]
            .iter()
            .map(|p| [p.x, p.y, p.z, 1.0])
            .collect(),
        };
        // At t=0.25 Bernstein weights are (27,27,9,1)/64.
        let expected = Vec3::new(
            (27.0 * 0.0 + 27.0 * 1.0 + 9.0 * 3.0 + 1.0 * 4.0) / 64.0,
            (27.0 * 0.0 + 27.0 * 2.0 + 9.0 * 2.0 + 1.0 * 0.0) / 64.0,
            0.0,
        );
        let got = cubic.eval(0.25);
        assert!(
            (got - expected).length() < 1e-12,
            "cubic eval {got:?} vs {expected:?}"
        );
        assert!((cubic.eval(0.0) - Vec3::new(0.0, 0.0, 0.0)).length() < 1e-12);
        assert!((cubic.eval(1.0) - Vec3::new(4.0, 0.0, 0.0)).length() < 1e-12);
        // Inversion recovers the parameter of an evaluated point.
        let point = cubic.eval(0.37);
        let recovered = cubic.param_of(point);
        assert!(
            (recovered - 0.37).abs() < 1e-6,
            "param_of {recovered} vs 0.37"
        );

        // Rational quadratic Bezier, weights (1, 2, 1): at t=0.5 the
        // point is (P0 + 4*P1 + P2) / 6 in homogeneous terms, i.e.
        // (0.25*P0 + 1.0*P1 + 0.25*P2) / 1.5.
        let rational = BSplineCurve {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control: [
                (Vec3::new(0.0, 0.0, 0.0), 1.0),
                (Vec3::new(1.0, 1.0, 0.0), 2.0),
                (Vec3::new(2.0, 0.0, 0.0), 1.0),
            ]
            .iter()
            .map(|(p, w)| [p.x * w, p.y * w, p.z * w, *w])
            .collect(),
        };
        let expected = Vec3::new(1.0, 2.0 / 3.0, 0.0);
        let got = rational.eval(0.5);
        assert!(
            (got - expected).length() < 1e-12,
            "rational eval {got:?} vs {expected:?}"
        );
    }

    // -- Synthetic B-spline surface box -------------------------------------
    //
    // A 10x10x10 box whose top face (z = 10) is a degree-3x3 B-spline
    // surface over the unit square (x = 10u, y = 10v). The other five
    // faces are planes; every edge is a straight LINE edge between the
    // eight corners. `lift` raises the single interior control point
    // (1, 1); `top_triangle` replaces the top loop by a triangle cut
    // across the rectangle (a non-rectangular boundary).

    fn synth_num(value: f64) -> String {
        if value.fract() == 0.0 {
            format!("{value:.1}")
        } else {
            format!("{value}")
        }
    }

    struct SynthStep {
        entities: Vec<String>,
        next: u32,
    }

    impl SynthStep {
        fn new() -> Self {
            Self {
                entities: Vec::new(),
                next: 0,
            }
        }

        fn add(&mut self, body: String) -> u32 {
            self.next += 1;
            let id = self.next;
            self.entities.push(format!("#{id} = {body};"));
            id
        }

        fn point(&mut self, x: f64, y: f64, z: f64) -> u32 {
            self.add(format!(
                "CARTESIAN_POINT('',({},{},{}))",
                synth_num(x),
                synth_num(y),
                synth_num(z)
            ))
        }

        fn direction(&mut self, x: f64, y: f64, z: f64) -> u32 {
            self.add(format!(
                "DIRECTION('',({},{},{}))",
                synth_num(x),
                synth_num(y),
                synth_num(z)
            ))
        }

        fn vertex(&mut self, corner: [f64; 3]) -> u32 {
            let point = self.point(corner[0], corner[1], corner[2]);
            self.add(format!("VERTEX_POINT('',#{point})"))
        }

        fn plane_surface(&mut self, origin: [f64; 3], axis: [f64; 3], reference: [f64; 3]) -> u32 {
            let location = self.point(origin[0], origin[1], origin[2]);
            let axis_ref = self.direction(axis[0], axis[1], axis[2]);
            let ref_ref = self.direction(reference[0], reference[1], reference[2]);
            let placement = self.add(format!(
                "AXIS2_PLACEMENT_3D('',#{location},#{axis_ref},#{ref_ref})"
            ));
            self.add(format!("PLANE('',#{placement})"))
        }

        fn line_edge(&mut self, start: [f64; 3], end: [f64; 3], v_start: u32, v_end: u32) -> u32 {
            let origin = self.point(start[0], start[1], start[2]);
            let delta = [end[0] - start[0], end[1] - start[1], end[2] - start[2]];
            let len = (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt();
            let dir_ref = self.direction(delta[0] / len, delta[1] / len, delta[2] / len);
            let vector_ref = self.add(format!("VECTOR('',#{dir_ref},1.0)"));
            let line = self.add(format!("LINE('',#{origin},#{vector_ref})"));
            self.add(format!("EDGE_CURVE('',#{v_start},#{v_end},#{line},.T.)"))
        }

        fn face(&mut self, uses: &[(u32, bool)], surface: u32) -> u32 {
            let mut oriented = Vec::with_capacity(uses.len());
            for &(edge, sense) in uses {
                let flag = if sense { ".T." } else { ".F." };
                oriented.push(self.add(format!("ORIENTED_EDGE('',*,*,#{edge},{flag})")));
            }
            let loop_refs: Vec<String> = oriented.iter().map(|id| format!("#{id}")).collect();
            let loop_id = self.add(format!("EDGE_LOOP('',({}))", loop_refs.join(",")));
            let bound = self.add(format!("FACE_OUTER_BOUND('',#{loop_id},.T.)"));
            self.add(format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)"))
        }
    }

    fn bspline_box_surface(lift: f64) -> BSplineSurface {
        let control: Vec<Vec<[f64; 4]>> = (0..4)
            .map(|i| {
                (0..4)
                    .map(|j| {
                        let z = 10.0 + if i == 1 && j == 1 { lift } else { 0.0 };
                        [i as f64 * 10.0 / 3.0, j as f64 * 10.0 / 3.0, z, 1.0]
                    })
                    .collect()
            })
            .collect();
        BSplineSurface {
            u_degree: 3,
            v_degree: 3,
            u_knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            v_knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            control,
        }
    }

    fn bspline_box_step(lift: f64, top_triangle: bool, rational_complex: bool) -> String {
        let corners: [[f64; 3]; 8] = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 10.0],
            [10.0, 10.0, 10.0],
            [0.0, 10.0, 10.0],
        ];
        let mut synth = SynthStep::new();
        let vertices: Vec<u32> = corners.iter().map(|corner| synth.vertex(*corner)).collect();
        let edge = |synth: &mut SynthStep, a: usize, b: usize| {
            synth.line_edge(corners[a], corners[b], vertices[a], vertices[b])
        };
        let bottom_front = edge(&mut synth, 0, 1);
        let bottom_right = edge(&mut synth, 1, 2);
        let bottom_back = edge(&mut synth, 2, 3);
        let bottom_left = edge(&mut synth, 3, 0);
        let top_front = edge(&mut synth, 4, 5);
        let top_right = edge(&mut synth, 5, 6);
        let top_back = edge(&mut synth, 6, 7);
        let top_left = edge(&mut synth, 7, 4);
        let vert0 = edge(&mut synth, 0, 4);
        let vert1 = edge(&mut synth, 1, 5);
        let vert2 = edge(&mut synth, 2, 6);
        let vert3 = edge(&mut synth, 3, 7);
        let diagonal = edge(&mut synth, 6, 4);

        let bottom_surface = synth.plane_surface(corners[0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let front_surface = synth.plane_surface(corners[0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let back_surface = synth.plane_surface(corners[3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let left_surface = synth.plane_surface(corners[0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let right_surface = synth.plane_surface(corners[1], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);

        // Top control grid, outer list along u (x), inner along v (y).
        let mut grid_rows: Vec<String> = Vec::new();
        for i in 0..4 {
            let mut row_refs = Vec::new();
            for j in 0..4 {
                let z = 10.0 + if i == 1 && j == 1 { lift } else { 0.0 };
                let point = synth.point(i as f64 * 10.0 / 3.0, j as f64 * 10.0 / 3.0, z);
                row_refs.push(format!("#{point}"));
            }
            grid_rows.push(format!("({})", row_refs.join(",")));
        }
        let grid = grid_rows.join(",");
        let top_surface = if rational_complex {
            let weights = ["(1.0,1.0,1.0,1.0)"; 4].join(",");
            synth.add(format!(
                "(BOUNDED_SURFACE() B_SPLINE_SURFACE(3,3,({grid}),.UNSPECIFIED.,.F.,.F.,.F.) \
                 B_SPLINE_SURFACE_WITH_KNOTS((4,4),(4,4),(0.0,1.0),(0.0,1.0),.UNSPECIFIED.) \
                 GEOMETRIC_REPRESENTATION_ITEM() \
                 RATIONAL_B_SPLINE_SURFACE(({weights})) SURFACE())"
            ))
        } else {
            synth.add(format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({grid}),.UNSPECIFIED.,.F.,.F.,.F.,\
                 (4,4),(4,4),(0.0,1.0),(0.0,1.0),.UNSPECIFIED.)"
            ))
        };

        let top_uses: Vec<(u32, bool)> = if top_triangle {
            vec![(top_front, true), (top_right, true), (diagonal, true)]
        } else {
            vec![
                (top_front, true),
                (top_right, true),
                (top_back, true),
                (top_left, true),
            ]
        };
        // Top face first in the shell: the prep must refine its boundary
        // edges before the side faces consume them.
        let top_face = synth.face(&top_uses, top_surface);
        let bottom_face = synth.face(
            &[
                (bottom_left, false),
                (bottom_back, false),
                (bottom_right, false),
                (bottom_front, false),
            ],
            bottom_surface,
        );
        let front_face = synth.face(
            &[
                (bottom_front, true),
                (vert1, true),
                (top_front, false),
                (vert0, false),
            ],
            front_surface,
        );
        let back_face = synth.face(
            &[
                (bottom_back, true),
                (vert3, true),
                (top_back, false),
                (vert2, false),
            ],
            back_surface,
        );
        let left_face = synth.face(
            &[
                (bottom_left, true),
                (vert0, true),
                (top_left, false),
                (vert3, false),
            ],
            left_surface,
        );
        let right_face = synth.face(
            &[
                (bottom_right, true),
                (vert2, true),
                (top_right, false),
                (vert1, false),
            ],
            right_surface,
        );
        let face_refs: Vec<String> = [
            top_face,
            bottom_face,
            front_face,
            back_face,
            left_face,
            right_face,
        ]
        .iter()
        .map(|id| format!("#{id}"))
        .collect();
        let shell = synth.add(format!("CLOSED_SHELL('',({}))", face_refs.join(",")));
        let _ = synth.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        format!(
            "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n{}\nENDSEC;\nEND-ISO-10303-21;\n",
            synth.entities.join("\n")
        )
    }

    /// A 10x10x10 box whose top (z = 10) is a planar B-spline surface
    /// trimmed to the diamond inscribed in the top square: the diamond
    /// meets each top square edge at its midpoint, the four corner
    /// triangles of the top square are plane faces, and the side walls
    /// are pentagons using the split top edges. The solid is the exact
    /// box, so volume must be 1000.
    fn bspline_diamond_box_step(bspline_edges: bool) -> String {
        let points: [[f64; 3]; 12] = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 10.0],
            [10.0, 10.0, 10.0],
            [0.0, 10.0, 10.0],
            [5.0, 0.0, 10.0],
            [10.0, 5.0, 10.0],
            [5.0, 10.0, 10.0],
            [0.0, 5.0, 10.0],
        ];
        let mut synth = SynthStep::new();
        let vertices: Vec<u32> = points.iter().map(|point| synth.vertex(*point)).collect();
        let edge = |synth: &mut SynthStep, a: usize, b: usize| {
            synth.line_edge(points[a], points[b], vertices[a], vertices[b])
        };
        let bottom_front = edge(&mut synth, 0, 1);
        let bottom_right = edge(&mut synth, 1, 2);
        let bottom_back = edge(&mut synth, 2, 3);
        let bottom_left = edge(&mut synth, 3, 0);
        let vert0 = edge(&mut synth, 0, 4);
        let vert1 = edge(&mut synth, 1, 5);
        let vert2 = edge(&mut synth, 2, 6);
        let vert3 = edge(&mut synth, 3, 7);
        let a_s = edge(&mut synth, 4, 8);
        let s_b = edge(&mut synth, 8, 5);
        let b_e = edge(&mut synth, 5, 9);
        let e_c = edge(&mut synth, 9, 6);
        let c_n = edge(&mut synth, 6, 10);
        let n_d = edge(&mut synth, 10, 7);
        let d_w = edge(&mut synth, 7, 11);
        let w_a = edge(&mut synth, 11, 4);
        // Diamond edges optionally as degree-1 B-spline master curves
        // (the form OCCT writes for trimmed edges) instead of lines.
        let bspline_edge = |synth: &mut SynthStep, a: usize, b: usize| {
            let pa = synth.point(points[a][0], points[a][1], points[a][2]);
            let pb = synth.point(points[b][0], points[b][1], points[b][2]);
            let curve = synth.add(format!(
                "(B_SPLINE_CURVE(1,(#{pa},#{pb})) \
                 B_SPLINE_CURVE_WITH_KNOTS((2,2),(0.0,1.0),.UNSPECIFIED.))"
            ));
            synth.add(format!(
                "EDGE_CURVE('',#{},#{},#{curve},.T.)",
                vertices[a], vertices[b]
            ))
        };
        let s_e = if bspline_edges {
            bspline_edge(&mut synth, 8, 9)
        } else {
            edge(&mut synth, 8, 9)
        };
        let e_n = if bspline_edges {
            bspline_edge(&mut synth, 9, 10)
        } else {
            edge(&mut synth, 9, 10)
        };
        let n_w = if bspline_edges {
            bspline_edge(&mut synth, 10, 11)
        } else {
            edge(&mut synth, 10, 11)
        };
        let w_s = if bspline_edges {
            bspline_edge(&mut synth, 11, 8)
        } else {
            edge(&mut synth, 11, 8)
        };

        let bottom_surface = synth.plane_surface(points[0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let front_surface = synth.plane_surface(points[0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let back_surface = synth.plane_surface(points[3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let left_surface = synth.plane_surface(points[0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let right_surface = synth.plane_surface(points[1], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let corner_surface = synth.plane_surface(points[4], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);

        let mut grid_rows: Vec<String> = Vec::new();
        for i in 0..4 {
            let mut row_refs = Vec::new();
            for j in 0..4 {
                let point = synth.point(i as f64 * 10.0 / 3.0, j as f64 * 10.0 / 3.0, 10.0);
                row_refs.push(format!("#{point}"));
            }
            grid_rows.push(format!("({})", row_refs.join(",")));
        }
        let grid = grid_rows.join(",");
        let top_surface = synth.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({grid}),.UNSPECIFIED.,.F.,.F.,.F.,\
             (4,4),(4,4),(0.0,1.0),(0.0,1.0),.UNSPECIFIED.)"
        ));

        let top_face = synth.face(
            &[(s_e, true), (e_n, true), (n_w, true), (w_s, true)],
            top_surface,
        );
        let corner_front_right =
            synth.face(&[(s_b, true), (b_e, true), (s_e, false)], corner_surface);
        let corner_back_right =
            synth.face(&[(e_c, true), (c_n, true), (e_n, false)], corner_surface);
        let corner_back_left =
            synth.face(&[(n_d, true), (d_w, true), (n_w, false)], corner_surface);
        let corner_front_left =
            synth.face(&[(w_a, true), (a_s, true), (w_s, false)], corner_surface);
        let bottom_face = synth.face(
            &[
                (bottom_left, false),
                (bottom_back, false),
                (bottom_right, false),
                (bottom_front, false),
            ],
            bottom_surface,
        );
        let front_face = synth.face(
            &[
                (bottom_front, true),
                (vert1, true),
                (s_b, false),
                (a_s, false),
                (vert0, false),
            ],
            front_surface,
        );
        let back_face = synth.face(
            &[
                (bottom_back, true),
                (vert3, true),
                (n_d, false),
                (c_n, false),
                (vert2, false),
            ],
            back_surface,
        );
        let left_face = synth.face(
            &[
                (bottom_left, true),
                (vert0, true),
                (w_a, false),
                (d_w, false),
                (vert3, false),
            ],
            left_surface,
        );
        let right_face = synth.face(
            &[
                (bottom_right, true),
                (vert2, true),
                (e_c, false),
                (b_e, false),
                (vert1, false),
            ],
            right_surface,
        );
        let face_refs: Vec<String> = [
            top_face,
            corner_front_right,
            corner_back_right,
            corner_back_left,
            corner_front_left,
            bottom_face,
            front_face,
            back_face,
            left_face,
            right_face,
        ]
        .iter()
        .map(|id| format!("#{id}"))
        .collect();
        let shell = synth.add(format!("CLOSED_SHELL('',({}))", face_refs.join(",")));
        let _ = synth.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        format!(
            "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n{}\nENDSEC;\nEND-ISO-10303-21;\n",
            synth.entities.join("\n")
        )
    }

    #[test]
    fn bspline_surface_eval_matches_tensor_bezier() {
        // Bicubic Bezier patch over control points (i, j, i*j).
        let surface = BSplineSurface {
            u_degree: 3,
            v_degree: 3,
            u_knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            v_knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            control: (0..4)
                .map(|i| {
                    (0..4)
                        .map(|j| [i as f64, j as f64, (i * j) as f64, 1.0])
                        .collect()
                })
                .collect(),
        };
        let bernstein3 = |t: f64, i: usize| -> f64 {
            // (1-t)^3, 3t(1-t)^2, 3t^2(1-t), t^3 by index.
            [
                (1.0 - t).powi(3),
                3.0 * t * (1.0 - t).powi(2),
                3.0 * t.powi(2) * (1.0 - t),
                t.powi(3),
            ][i]
        };
        let (u, v) = (0.25_f64, 0.5_f64);
        let mut expected = Vec3::ZERO;
        for i in 0..4 {
            for j in 0..4 {
                expected += Vec3::new(i as f64, j as f64, (i * j) as f64)
                    * (bernstein3(u, i) * bernstein3(v, j));
            }
        }
        let got = surface.eval(u, v);
        assert!(
            (got - expected).length() < 1e-12,
            "surface eval {got:?} vs {expected:?}"
        );
        assert!((surface.eval(0.0, 0.0) - Vec3::new(0.0, 0.0, 0.0)).length() < 1e-12);
        assert!((surface.eval(1.0, 1.0) - Vec3::new(3.0, 3.0, 9.0)).length() < 1e-12);
        // Inversion recovers the parameters of an evaluated point.
        let (ru, rv, dist) = surface.invert(surface.eval(0.37, 0.62));
        assert!(
            (ru - 0.37).abs() < 1e-6 && (rv - 0.62).abs() < 1e-6 && dist < 1e-9,
            "invert -> ({ru}, {rv}, {dist})"
        );

        // Rational quadratic patch, centre weight 2: at (0.5, 0.5) the
        // homogeneous weights are the tensor Bernstein weights times w.
        let weights = [[1.0, 1.0, 1.0], [1.0, 2.0, 1.0], [1.0, 1.0, 1.0]];
        let rational = BSplineSurface {
            u_degree: 2,
            v_degree: 2,
            u_knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            v_knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control: (0..3)
                .map(|i| {
                    (0..3)
                        .map(|j| {
                            let p = Vec3::new(i as f64 * 2.0, j as f64 * 2.0, 0.0);
                            let w = weights[i][j];
                            [p.x * w, p.y * w, p.z * w, w]
                        })
                        .collect()
                })
                .collect(),
        };
        // Bernstein(0.5) = (0.25, 0.5, 0.25); centre weight doubles its
        // tensor term, pulling the point toward the centre control point
        // weight share 0.25*... computed directly:
        let quad = [0.25_f64, 0.5, 0.25];
        let mut numerator = Vec3::ZERO;
        let mut denominator = 0.0_f64;
        for i in 0..3 {
            for j in 0..3 {
                let w = quad[i] * quad[j] * weights[i][j];
                numerator += Vec3::new(i as f64 * 2.0, j as f64 * 2.0, 0.0) * w;
                denominator += w;
            }
        }
        let expected = numerator / denominator;
        let got = rational.eval(0.5, 0.5);
        assert!(
            (got - expected).length() < 1e-12,
            "rational surface eval {got:?} vs {expected:?}"
        );
    }

    #[test]
    fn planar_bspline_top_box_imports_with_exact_volume() {
        // Rational complex-entity form, all weights 1, control points
        // coplanar: deviation is zero, so the top is a single facet and
        // the volume is the exact box volume.
        let text = bspline_box_step(0.0, false, true);
        let imported = read_step(&text, Tol::STANDARD).unwrap();
        let validation = validate(&imported).unwrap();
        let expected = 1000.0_f64;
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "volume {} vs {expected}",
            validation.mass.volume
        );
        assert_eq!(imported.faces.len(), 6, "planar top must be one facet");
        assert_eq!(imported.shells.len(), 1);
    }

    #[test]
    fn curved_bspline_top_box_imports_with_faceted_volume() {
        let lift = 0.1_f64;
        let text = bspline_box_step(lift, false, false);
        let imported = read_step(&text, Tol::STANDARD).unwrap();
        let validation = validate(&imported).unwrap();
        // Fine-grid reference: midpoint integration of the exact
        // surface's height over the 10x10 footprint.
        let surface = bspline_box_surface(lift);
        let divisions = 200_usize;
        let mut height_sum = 0.0_f64;
        for iu in 0..divisions {
            for iv in 0..divisions {
                let u = (iu as f64 + 0.5) / divisions as f64;
                let v = (iv as f64 + 0.5) / divisions as f64;
                height_sum += surface.eval(u, v).z;
            }
        }
        let reference = height_sum * 100.0 / (divisions * divisions) as f64;
        let rel = (validation.mass.volume - reference).abs() / reference;
        assert!(
            rel < 1e-3,
            "faceted volume {} vs fine-grid reference {reference} (rel {rel:e}); faces={}",
            validation.mass.volume,
            imported.faces.len()
        );
        assert!(
            imported.faces.len() > 6,
            "curved top must be subdivided, faces={}",
            imported.faces.len()
        );
        eprintln!(
            "curved bspline top: faces={} volume={} reference={reference}",
            imported.faces.len(),
            validation.mass.volume
        );
    }

    #[test]
    fn diamond_trimmed_bspline_top_box_imports_with_exact_volume() {
        // Planar top trimmed to the inscribed diamond: mandatory grid
        // lines at u/v = 0, 0.5, 1 give four square cells clipped to
        // four triangles, each sharing its hypotenuse segment with a
        // corner plane face. The solid is the exact 10x10x10 box.
        let text = bspline_diamond_box_step(false);
        let imported = read_step(&text, Tol::STANDARD).unwrap();
        let validation = validate(&imported).unwrap();
        let expected = 1000.0_f64;
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "volume {} vs {expected}",
            validation.mass.volume
        );
        // 4 diamond facets + 4 corner triangles + bottom + 4 side walls.
        assert_eq!(imported.faces.len(), 13);
        assert_eq!(imported.shells.len(), 1);
    }

    #[test]
    fn diamond_trimmed_bspline_edges_box_imports_with_exact_volume() {
        // Same diamond top, but its four edges are B-spline master
        // curves (OCCT's usual trimmed-edge form): the trimmed path
        // must sample and re-chain them exactly like line edges.
        let text = bspline_diamond_box_step(true);
        let imported = read_step(&text, Tol::STANDARD).unwrap();
        let validation = validate(&imported).unwrap();
        let expected = 1000.0_f64;
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "volume {} vs {expected}",
            validation.mass.volume
        );
        assert_eq!(imported.faces.len(), 13);
        assert_eq!(imported.shells.len(), 1);
    }

    #[test]
    fn triangular_bspline_boundary_open_solid_is_rejected() {
        // Triangular top boundary (diagonal cut): the trimmed triangle
        // imports as facets, but this synthetic solid is missing the
        // other half of its top, so the shell is open. The reader must
        // reject it as invalid, never emit a non-watertight shell.
        let text = bspline_box_step(0.0, true, false);
        let err = read_step(&text, Tol::STANDARD).unwrap_err();
        assert!(
            matches!(err, StepReadError::Invalid { .. }),
            "expected Invalid for the open synthetic solid, got {err:?}"
        );
    }

    #[test]
    fn hyperbola_param_inverts_eval() {
        let curve = PreparedCurve::Hyperbola {
            centre: Vec3::new(1.0, 2.0, 3.0),
            x_axis: Vec3::Z,
            y_axis: Vec3::X,
            semi_major: 18.285_714_285_714,
            semi_minor: 8.0,
            branch: -1.0,
        };
        for t in [-0.8_f64, -0.17, 0.0, 0.42, 1.1] {
            let point = curve.eval(t);
            let recovered = curve.param_of(point, "HYPERBOLA test").unwrap();
            assert!((recovered - t).abs() < 1e-12, "t {t} recovered {recovered}");
            // The unused axis direction stays on the centre plane.
            assert!((point.y - 2.0).abs() < 1e-12, "{point:?}");
        }
        // A point on the opposite branch is rejected.
        let opposite = PreparedCurve::Hyperbola {
            centre: Vec3::new(1.0, 2.0, 3.0),
            x_axis: Vec3::Z,
            y_axis: Vec3::X,
            semi_major: 18.285_714_285_714,
            semi_minor: 8.0,
            branch: 1.0,
        };
        assert!(
            opposite
                .param_of(curve.eval(0.3), "HYPERBOLA test")
                .is_err()
        );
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
            "#900001 = PRODUCT('extra','extra','',(#900002));\nENDSEC;\nEND-ISO-10303-21;",
        );
        assert!(text.contains("#900001"));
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
    // must assert the specific Unsupported entity, never be skipped.

    enum C3Expected {
        Imports,
        #[allow(dead_code)] // kept for future corpus additions
        Unsupported(&'static str),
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
            | "chamfered_box.step"
            // B-spline/hyperbola master edges, subdivided into line
            // chains by the reader (see module docs).
            | "cone_intersect_box.step"
            | "cone_minus_cylinder.step" => C3Expected::Imports,
            // Spherical segment faces bounded by one full circle in a box
            // face: mass integration now evaluates the complement segment
            // (see docs/C3.md blocker 3, fixed in mass.rs).
            | "sphere_union_box.step"
            | "box_minus_sphere.step" => C3Expected::Imports,
            // Imports and validates. The former area mismatch was an
            // OCCT manifest reference error (recomputed with tighter
            // GProp quadrature; Plumb matches analytic geometry —
            // docs/C3.md blocker 4).
            "cylinder_minus_sphere.step" => C3Expected::Imports,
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

    /// Append a lone `VERTEX_LOOP` entity (#900002) naming `vertex_id`, and
    /// return the new text. Callers also splice in a bound referencing it.
    fn with_vertex_loop_entity(text: &str, vertex_id: u32) -> String {
        assert!(!text.contains("#900002"), "test entity ids must be fresh");
        text.replace(
            "ENDSEC;\nEND-ISO-10303-21;",
            &format!("#900002 = VERTEX_LOOP('',#{vertex_id});\nENDSEC;\nEND-ISO-10303-21;"),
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
            "#900001 = FACE_BOUND('',#900002,.T.);\nENDSEC;\nEND-ISO-10303-21;",
        );
        // Add #900001 to the first ADVANCED_FACE bound list.
        let face_start = text.find("ADVANCED_FACE('',(").expect("advanced face");
        let list_close = text[face_start..]
            .find("),#")
            .map(|offset| face_start + offset)
            .expect("face bound list");
        text.insert_str(list_close, ",#900001");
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
        text.replace_range(digits_start..digits_end, "900002");
        let err = read_step(&text, Tol::STANDARD).unwrap_err();
        assert!(
            matches!(&err, StepReadError::Unsupported { entity } if entity.contains("VERTEX_LOOP")),
            "expected Unsupported VERTEX_LOOP, got {err:?}"
        );
    }

    fn first_string_token(input: &str) -> String {
        tokenize(input)
            .unwrap()
            .into_iter()
            .find_map(|token| match token.kind {
                TokenKind::Str(text) => Some(text),
                _ => None,
            })
            .expect("a string token")
    }

    #[test]
    fn string_literals_decode_doubled_apostrophe_and_backslash() {
        // Encodings below are what `fmt_step_string` (step.rs) emits:
        // `'` -> `''` and `\` -> `\\` inside the apostrophe-wrapped literal.
        assert_eq!(first_string_token("'a''b\\\\c'"), "a'b\\c");
        assert_eq!(first_string_token("'PlainSolid1'"), "PlainSolid1");
        assert_eq!(first_string_token("''"), "");
        // Doubled apostrophe at the end, then the closing apostrophe.
        assert_eq!(first_string_token("'a'''"), "a'");
        // Symmetric writer cases, including a trailing escaped backslash.
        assert_eq!(first_string_token("'''\\\\'"), "'\\");
        assert_eq!(first_string_token("'a\\\\'"), "a\\");
    }

    #[test]
    fn string_literals_keep_lone_backslash_literal() {
        // A `\` not followed by another `\` stays literal, including the
        // `\X\...` hex-escape introducer: it passes through raw and is
        // not decoded (no such sequences occur in the C3 corpus).
        assert_eq!(first_string_token(r"'a\b'"), r"a\b");
        assert_eq!(first_string_token(r"'a\'"), r"a\");
        assert_eq!(first_string_token(r"'\X\41\'"), r"\X\41\");
    }

    #[test]
    fn unterminated_string_literal_is_parse_error() {
        for input in ["'abc", "'abc\\", "'abc\\\\"] {
            let err = tokenize(input).unwrap_err();
            assert!(
                matches!(&err, StepReadError::Parse { message, .. } if message == "unterminated string literal"),
                "input {input:?}: expected unterminated string error, got {err:?}"
            );
        }
    }

    #[test]
    fn product_name_with_apostrophe_and_backslash_decodes() {
        // Synthetic STEP text (the writer only emits `PlumbSolid<N>`
        // names, so a name needing escapes is exercised through the
        // reader directly): `'a''b\\c'` must decode to `a'b\c`.
        let text = "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n\
             #1 = PRODUCT('a''b\\\\c','',(),());\n\
             ENDSEC;\nEND-ISO-10303-21;\n";
        let entities = parse_entities(text).unwrap();
        let entity = entities.get(&1).expect("entity #1");
        assert_eq!(entity.calls.len(), 1);
        let (name, args) = &entity.calls[0];
        assert_eq!(name, "PRODUCT");
        assert_eq!(args[0], Value::Str("a'b\\c".to_string()));
    }
    /// Face with an outer bound plus hole bounds (SynthStep::face is
    /// single-bound; this mirrors its emission with FACE_BOUND holes).
    fn face_multi(synth: &mut SynthStep, loops: &[&[(u32, bool)]], surface: u32) -> u32 {
        face_multi_sense(synth, loops, surface, true)
    }

    fn face_multi_sense(
        synth: &mut SynthStep,
        loops: &[&[(u32, bool)]],
        surface: u32,
        same_sense: bool,
    ) -> u32 {
        let mut bound_refs: Vec<u32> = Vec::new();
        for (index, uses) in loops.iter().enumerate() {
            let mut oriented = Vec::with_capacity(uses.len());
            for &(edge, sense) in *uses {
                let flag = if sense { ".T." } else { ".F." };
                oriented.push(synth.add(format!("ORIENTED_EDGE('',*,*,#{edge},{flag})")));
            }
            let loop_refs: Vec<String> = oriented.iter().map(|id| format!("#{id}")).collect();
            let loop_id = synth.add(format!("EDGE_LOOP('',({}))", loop_refs.join(",")));
            let bound_type = if index == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bound_refs.push(synth.add(format!("{bound_type}('',#{loop_id},.T.)")));
        }
        let bounds: Vec<String> = bound_refs.iter().map(|b| format!("#{b}")).collect();
        let sense = if same_sense { ".T." } else { ".F." };
        synth.add(format!(
            "ADVANCED_FACE('',({}),#{surface},{sense})",
            bounds.join(",")
        ))
    }

    /// Planar B-spline control grid at height `z` over the 10x10 square.
    fn bspline_grid_surface(synth: &mut SynthStep, z: f64) -> u32 {
        let mut grid_rows: Vec<String> = Vec::new();
        for i in 0..4 {
            let mut row_refs = Vec::new();
            for j in 0..4 {
                let point = synth.point(i as f64 * 10.0 / 3.0, j as f64 * 10.0 / 3.0, z);
                row_refs.push(format!("#{point}"));
            }
            grid_rows.push(format!("({})", row_refs.join(",")));
        }
        let grid = grid_rows.join(",");
        synth.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({grid}),.UNSPECIFIED.,.F.,.F.,.F.,\
             (4,4),(4,4),(0.0,1.0),(0.0,1.0),.UNSPECIFIED.)"
        ))
    }

    /// A 10x10x10 box with a centred 4x4 square through-hole: planar
    /// B-spline top and bottom rings (outer square + rectangular
    /// hole each), plane outer and inner walls. Exact volume 840.
    fn bspline_tube_step() -> String {
        let outer: [[f64; 3]; 8] = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 10.0],
            [10.0, 10.0, 10.0],
            [0.0, 10.0, 10.0],
        ];
        let hole_b: [[f64; 3]; 4] = [
            [3.0, 3.0, 0.0],
            [7.0, 3.0, 0.0],
            [7.0, 7.0, 0.0],
            [3.0, 7.0, 0.0],
        ];
        let hole_t: [[f64; 3]; 4] = [
            [3.0, 3.0, 10.0],
            [7.0, 3.0, 10.0],
            [7.0, 7.0, 10.0],
            [3.0, 7.0, 10.0],
        ];
        let mut synth = SynthStep::new();
        let ov: Vec<u32> = outer.iter().map(|c| synth.vertex(*c)).collect();
        let hb: Vec<u32> = hole_b.iter().map(|c| synth.vertex(*c)).collect();
        let ht: Vec<u32> = hole_t.iter().map(|c| synth.vertex(*c)).collect();
        let edge = |synth: &mut SynthStep, a_pt: [f64; 3], b_pt: [f64; 3], va: u32, vb: u32| {
            synth.line_edge(a_pt, b_pt, va, vb)
        };
        let ob01 = edge(&mut synth, outer[0], outer[1], ov[0], ov[1]);
        let ob12 = edge(&mut synth, outer[1], outer[2], ov[1], ov[2]);
        let ob23 = edge(&mut synth, outer[2], outer[3], ov[2], ov[3]);
        let ob30 = edge(&mut synth, outer[3], outer[0], ov[3], ov[0]);
        let ot45 = edge(&mut synth, outer[4], outer[5], ov[4], ov[5]);
        let ot56 = edge(&mut synth, outer[5], outer[6], ov[5], ov[6]);
        let ot67 = edge(&mut synth, outer[6], outer[7], ov[6], ov[7]);
        let ot74 = edge(&mut synth, outer[7], outer[4], ov[7], ov[4]);
        let ov0 = edge(&mut synth, outer[0], outer[4], ov[0], ov[4]);
        let ov1 = edge(&mut synth, outer[1], outer[5], ov[1], ov[5]);
        let ov2 = edge(&mut synth, outer[2], outer[6], ov[2], ov[6]);
        let ov3 = edge(&mut synth, outer[3], outer[7], ov[3], ov[7]);
        let hb01 = edge(&mut synth, hole_b[0], hole_b[1], hb[0], hb[1]);
        let hb12 = edge(&mut synth, hole_b[1], hole_b[2], hb[1], hb[2]);
        let hb23 = edge(&mut synth, hole_b[2], hole_b[3], hb[2], hb[3]);
        let hb30 = edge(&mut synth, hole_b[3], hole_b[0], hb[3], hb[0]);
        let ht01 = edge(&mut synth, hole_t[0], hole_t[1], ht[0], ht[1]);
        let ht12 = edge(&mut synth, hole_t[1], hole_t[2], ht[1], ht[2]);
        let ht23 = edge(&mut synth, hole_t[2], hole_t[3], ht[2], ht[3]);
        let ht30 = edge(&mut synth, hole_t[3], hole_t[0], ht[3], ht[0]);
        let hv0 = edge(&mut synth, hole_b[0], hole_t[0], hb[0], ht[0]);
        let hv1 = edge(&mut synth, hole_b[1], hole_t[1], hb[1], ht[1]);
        let hv2 = edge(&mut synth, hole_b[2], hole_t[2], hb[2], ht[2]);
        let hv3 = edge(&mut synth, hole_b[3], hole_t[3], hb[3], ht[3]);

        let top_surface = bspline_grid_surface(&mut synth, 10.0);
        let bottom_surface = bspline_grid_surface(&mut synth, 0.0);
        let front_surface = synth.plane_surface(outer[0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let back_surface = synth.plane_surface(outer[3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let left_surface = synth.plane_surface(outer[0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let right_surface = synth.plane_surface(outer[1], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let inner_x_hi = synth.plane_surface(hole_b[0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let inner_x_lo = synth.plane_surface(hole_b[1], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let inner_y_lo = synth.plane_surface(hole_b[0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let inner_y_hi = synth.plane_surface(hole_b[3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);

        // Top ring: outer CCW from above, hole CW from above.
        let top_face = face_multi(
            &mut synth,
            &[
                &[(ot45, true), (ot56, true), (ot67, true), (ot74, true)],
                &[(ht30, false), (ht23, false), (ht12, false), (ht01, false)],
            ],
            top_surface,
        );
        // Bottom ring: outer CW from above, hole CCW from above; the
        // B-spline parametrization normal is +Z, so same_sense is .F.
        let bottom_face = face_multi_sense(
            &mut synth,
            &[
                &[(ob30, false), (ob23, false), (ob12, false), (ob01, false)],
                &[(hb01, true), (hb12, true), (hb23, true), (hb30, true)],
            ],
            bottom_surface,
            false,
        );
        let front_face = synth.face(
            &[(ob01, true), (ov1, true), (ot45, false), (ov0, false)],
            front_surface,
        );
        let back_face = synth.face(
            &[(ob23, true), (ov3, true), (ot67, false), (ov2, false)],
            back_surface,
        );
        let left_face = synth.face(
            &[(ob30, true), (ov0, true), (ot74, false), (ov3, false)],
            left_surface,
        );
        let right_face = synth.face(
            &[(ob12, true), (ov2, true), (ot56, false), (ov1, false)],
            right_surface,
        );
        let inner_x_lo_face = synth.face(
            &[(hb30, false), (hv3, true), (ht30, true), (hv0, false)],
            inner_x_hi,
        );
        let inner_x_hi_face = synth.face(
            &[(hb12, false), (hv1, true), (ht12, true), (hv2, false)],
            inner_x_lo,
        );
        let inner_y_lo_face = synth.face(
            &[(hb01, false), (hv0, true), (ht01, true), (hv1, false)],
            inner_y_lo,
        );
        let inner_y_hi_face = synth.face(
            &[(hb23, false), (hv2, true), (ht23, true), (hv3, false)],
            inner_y_hi,
        );
        let face_refs: Vec<String> = [
            top_face,
            bottom_face,
            front_face,
            back_face,
            left_face,
            right_face,
            inner_x_lo_face,
            inner_x_hi_face,
            inner_y_lo_face,
            inner_y_hi_face,
        ]
        .iter()
        .map(|id| format!("#{id}"))
        .collect();
        let shell = synth.add(format!("CLOSED_SHELL('',({}))", face_refs.join(",")));
        let _ = synth.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        format!(
            "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n{}\nENDSEC;\nEND-ISO-10303-21;\n",
            synth.entities.join("\n")
        )
    }

    #[test]
    fn bspline_tube_with_rectangular_holes_imports_with_exact_volume() {
        let text = bspline_tube_step();
        let imported = read_step(&text, Tol::STANDARD).unwrap();
        let validation = validate(&imported).unwrap();
        let expected = 840.0_f64;
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "volume {} vs {expected}",
            validation.mass.volume
        );
        assert_eq!(imported.shells.len(), 1);
    }
}
