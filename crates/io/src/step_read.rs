//! STEP AP214 import for the analytic subset written by [`super::step`].
//!
//! The reader tokenises an ISO-10303-21 file, indexes its `DATA` entities
//! by id, and interprets only the entity chain reachable from a
//! `MANIFOLD_SOLID_BREP`: closed shell → advanced faces → face bounds →
//! edge loops → oriented edges → edge curves → vertices and
//! line/circle curves, and plane/cylindrical/conical/spherical/toroidal
//! surfaces. Product,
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
//!   it selects the sign of the angular sweep from `v0` to `v1`.
//! - An `ORIENTED_EDGE` with orientation `.T.` traverses its edge curve
//!   from `edge_start` to `edge_end`, i.e. from Plumb `v0` to `v1` —
//!   exactly Plumb's coedge sense. (The `EDGE_CURVE` `same_sense` plays
//!   no role here: it relates the edge direction to the *curve*
//!   parameter, whereas both the oriented edge and the Plumb coedge
//!   relate a loop traversal to the *edge* direction.)
//! - `ADVANCED_FACE(..., same_sense)` passes `same_sense` through.
//!   Bound orientation is not needed again: Plumb stores every loop in
//!   loop order, with the outer loop first.
//!
//! The resulting B-rep is validated before it is returned; a file whose
//! geometry does not form a valid solid yields
//! [`StepReadError::Invalid`], never a silently invalid B-rep.

use std::collections::{BTreeMap, HashMap};
use std::fmt;

use plumb_geom::{Circle, Cone, Cylinder, Line, Plane, Sphere, Torus};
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

#[derive(Clone, Copy, Debug)]
struct EdgeInfo {
    id: EdgeId,
    p0: Vec3,
    p1: Vec3,
}

#[derive(Clone, Copy, Debug)]
struct BoundInfo {
    outer_typed: bool,
    loop_id: LoopId,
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
    loop_points: HashMap<u32, Vec<Vec3>>,
    faces: HashMap<u32, FaceId>,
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

    fn vertex(&mut self, id: u32) -> Result<VertexId, StepReadError> {
        if let Some(existing) = self.vertices.get(&id) {
            return Ok(*existing);
        }
        let (_, args) = self.args_for(id, &["VERTEX_POINT"])?;
        let point_ref = ref_arg(&args, 1, &format!("VERTEX_POINT #{id}"))?;
        let point = self.point(point_ref)?;
        // The builder does not weld; merge coincident points here.
        let welded_id = self
            .welded
            .iter()
            .position(|existing| self.tol.same_point(point, *existing));
        let vertex_id = match welded_id {
            Some(index) => VertexId(index as u32),
            None => {
                let fresh = self.builder.add_vertex(point, self.tol.len);
                debug_assert_eq!(fresh.index(), self.welded.len());
                self.welded.push(point);
                fresh
            }
        };
        self.vertices.insert(id, vertex_id);
        Ok(vertex_id)
    }

    fn curve(&mut self, id: u32) -> Result<(CurveId, CurveGeom), StepReadError> {
        if let Some(existing) = self.curves.get(&id) {
            return Ok(*existing);
        }
        let (name, args) = self.args_for(id, &["LINE", "CIRCLE"])?;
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
            CurveGeom::Circle(circle) => {
                let angle = |p: Vec3| {
                    let rel = p - circle.center;
                    rel.dot(circle.v_axis).atan2(rel.dot(circle.u_axis))
                };
                let a0 = angle(p0);
                if v0 == v1 {
                    // Full-circle edge: one whole turn, signed by same_sense.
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
            CurveGeom::Ellipse(_) => {
                return Err(unsupported(format!("#{curve_ref} ELLIPSE")));
            }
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

    fn loop_(&mut self, id: u32) -> Result<LoopId, StepReadError> {
        if let Some(existing) = self.loops.get(&id) {
            return Ok(*existing);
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
        let loop_id = self.builder.add_loop(&uses);
        self.loops.insert(id, loop_id);
        self.loop_points.insert(id, points);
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
        let loop_id = self.loop_(loop_ref)?;
        let points = self.loop_points.get(&loop_ref).cloned().unwrap_or_default();
        // Orientation is implied by the loop order Plumb stores; the
        // writer sets it equal to the face same_sense, which the
        // ADVANCED_FACE carries separately.
        Ok(BoundInfo {
            outer_typed,
            loop_id,
            area: polygon_area(&points),
        })
    }

    fn face(&mut self, id: u32) -> Result<FaceId, StepReadError> {
        if let Some(existing) = self.faces.get(&id) {
            return Ok(*existing);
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
        // Plumb stores the outer loop first. Prefer the single
        // FACE_OUTER_BOUND; otherwise the largest loop is the outer one.
        let typed_outer: Vec<usize> = bounds
            .iter()
            .enumerate()
            .filter(|(_, bound)| bound.outer_typed)
            .map(|(index, _)| index)
            .collect();
        let outer_index = if typed_outer.len() == 1 {
            typed_outer[0]
        } else {
            bounds
                .iter()
                .enumerate()
                .fold(0_usize, |best, (index, bound)| {
                    if bound.area > bounds[best].area {
                        index
                    } else {
                        best
                    }
                })
        };
        let mut loop_ids = Vec::with_capacity(bounds.len());
        loop_ids.push(bounds[outer_index].loop_id);
        for (index, bound) in bounds.iter().enumerate() {
            if index != outer_index {
                loop_ids.push(bound.loop_id);
            }
        }
        let face_id = self
            .builder
            .add_face(surface_id, same_sense, &loop_ids, self.tol.len);
        self.faces.insert(id, face_id);
        Ok(face_id)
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
                    faces.push(self.face(face_ref)?);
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
/// and circle edges, closed manifold solids. `tol.len` is used to weld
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
    use plumb_math::Vec3;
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
}
