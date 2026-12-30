//! Corpus runner for the Phase 5 gate (5.7).
//!
//! Reads cases in the `eval/gen_cases.py` JSON-lines format, builds each
//! primitive pair, runs the boolean, and writes one JSON-lines result per
//! case: `{"id", "status", "volume", "error"}`. Status is `ok`, `empty`
//! (the boolean legitimately produced no solid) or `error`.
//!
//! Usage: `corpus_runner <cases.jsonl> <out.jsonl> [--stride N] [--limit K]`

use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, Write};
use std::path::PathBuf;

use plumb_math::{Quat, Tol, Transform, Vec3};
use plumb_ops::{BooleanError, BooleanOp, boolean_solids};
use plumb_topo::{
    Brep, box_brep, cone_brep, cylinder_brep, mass_properties, sphere_brep, torus_brep,
};

// ---------------------------------------------------------------------------
// Minimal JSON parser for the generator's fixed schema.

#[derive(Clone, Debug)]
#[allow(dead_code)] // Bool payload is parsed but only structurally needed.
enum Json {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    Arr(Vec<Json>),
    Obj(BTreeMap<String, Json>),
}

impl Json {
    fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Json::Obj(map) => map.get(key),
            _ => None,
        }
    }

    fn as_f64(&self) -> Option<f64> {
        match self {
            Json::Num(value) => Some(*value),
            _ => None,
        }
    }

    fn as_str(&self) -> Option<&str> {
        match self {
            Json::Str(value) => Some(value),
            _ => None,
        }
    }

    fn as_vec3(&self) -> Option<Vec3> {
        match self {
            Json::Arr(items) if items.len() == 3 => {
                let x = items[0].as_f64()?;
                let y = items[1].as_f64()?;
                let z = items[2].as_f64()?;
                Some(Vec3::new(x, y, z))
            }
            _ => None,
        }
    }
}

struct Parser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> Parser<'a> {
    fn parse(text: &'a str) -> Result<Json, String> {
        let mut parser = Parser {
            bytes: text.as_bytes(),
            pos: 0,
        };
        let value = parser.value()?;
        parser.skip_ws();
        if parser.pos != parser.bytes.len() {
            return Err("trailing characters".to_string());
        }
        Ok(value)
    }

    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len()
            && matches!(self.bytes[self.pos], b' ' | b'\t' | b'\n' | b'\r')
        {
            self.pos += 1;
        }
    }

    fn peek(&mut self) -> Result<u8, String> {
        self.skip_ws();
        self.bytes
            .get(self.pos)
            .copied()
            .ok_or_else(|| "unexpected end of input".to_string())
    }

    fn value(&mut self) -> Result<Json, String> {
        match self.peek()? {
            b'{' => self.object(),
            b'[' => self.array(),
            b'"' => Ok(Json::Str(self.string()?)),
            b't' => self.literal("true", Json::Bool(true)),
            b'f' => self.literal("false", Json::Bool(false)),
            b'n' => self.literal("null", Json::Null),
            _ => self.number(),
        }
    }

    fn literal(&mut self, text: &str, value: Json) -> Result<Json, String> {
        if self.bytes[self.pos..].starts_with(text.as_bytes()) {
            self.pos += text.len();
            Ok(value)
        } else {
            Err(format!("expected {text}"))
        }
    }

    fn number(&mut self) -> Result<Json, String> {
        let start = self.pos;
        while self.pos < self.bytes.len()
            && matches!(
                self.bytes[self.pos],
                b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E'
            )
        {
            self.pos += 1;
        }
        let text = std::str::from_utf8(&self.bytes[start..self.pos])
            .map_err(|_| "invalid number".to_string())?;
        text.parse::<f64>()
            .map(Json::Num)
            .map_err(|_| format!("invalid number {text}"))
    }

    fn string(&mut self) -> Result<String, String> {
        // Opening quote is at pos.
        self.pos += 1;
        let mut out = String::new();
        loop {
            let byte = *self.bytes.get(self.pos).ok_or("unterminated string")?;
            self.pos += 1;
            match byte {
                b'"' => return Ok(out),
                b'\\' => {
                    let escaped = *self.bytes.get(self.pos).ok_or("unterminated escape")?;
                    self.pos += 1;
                    match escaped {
                        b'n' => out.push('\n'),
                        b't' => out.push('\t'),
                        b'r' => out.push('\r'),
                        b'u' => {
                            let hex = self.bytes.get(self.pos..self.pos + 4).ok_or("bad \\u")?;
                            let digits = std::str::from_utf8(hex).map_err(|_| "bad \\u")?;
                            let code = u32::from_str_radix(digits, 16).map_err(|_| "bad \\u")?;
                            out.push(char::from_u32(code).ok_or("bad \\u")?);
                            self.pos += 4;
                        }
                        other => out.push(other as char),
                    }
                }
                _ => {
                    // Copy the full UTF-8 sequence starting at byte.
                    let start = self.pos - 1;
                    let len = utf8_len(byte);
                    let end = start + len;
                    let chunk = self.bytes.get(start..end).ok_or("bad utf-8")?;
                    out.push_str(std::str::from_utf8(chunk).map_err(|_| "bad utf-8")?);
                    self.pos = end;
                }
            }
        }
    }

    fn array(&mut self) -> Result<Json, String> {
        self.pos += 1; // '['
        let mut items = Vec::new();
        if self.peek()? == b']' {
            self.pos += 1;
            return Ok(Json::Arr(items));
        }
        loop {
            items.push(self.value()?);
            match self.peek()? {
                b',' => self.pos += 1,
                b']' => {
                    self.pos += 1;
                    return Ok(Json::Arr(items));
                }
                other => return Err(format!("expected ',' or ']', got {}", other as char)),
            }
        }
    }

    fn object(&mut self) -> Result<Json, String> {
        self.pos += 1; // '{'
        let mut map = BTreeMap::new();
        if self.peek()? == b'}' {
            self.pos += 1;
            return Ok(Json::Obj(map));
        }
        loop {
            self.peek()?;
            let key = self.string()?;
            if self.peek()? != b':' {
                return Err("expected ':'".to_string());
            }
            self.pos += 1;
            let value = self.value()?;
            map.insert(key, value);
            match self.peek()? {
                b',' => self.pos += 1,
                b'}' => {
                    self.pos += 1;
                    return Ok(Json::Obj(map));
                }
                other => return Err(format!("expected ',' or '}}', got {}", other as char)),
            }
        }
    }
}

fn utf8_len(first: u8) -> usize {
    if first < 0x80 {
        1
    } else if first >= 0xF0 {
        4
    } else if first >= 0xE0 {
        3
    } else {
        2
    }
}

// ---------------------------------------------------------------------------
// Case building.

fn translate(brep: Brep, offset: Vec3) -> Brep {
    brep.transformed(Transform::from_parts(Quat::IDENTITY, offset, 1.0))
}

fn build_primitive(spec: &Json) -> Result<Brep, String> {
    let kind = spec.get("type").and_then(Json::as_str).unwrap_or("");
    let params = spec.get("params").ok_or("missing params")?;
    let param = |name: &str| -> Result<f64, String> {
        params
            .get(name)
            .and_then(Json::as_f64)
            .ok_or_else(|| format!("missing param {name}"))
    };
    let brep = match kind {
        "box" => box_brep(Vec3::new(param("dx")?, param("dy")?, param("dz")?)),
        "cylinder" => {
            let (r, h) = (param("r")?, param("h")?);
            cylinder_brep(r, h).map(|b| translate(b, Vec3::new(0.0, 0.0, -h / 2.0)))
        }
        "cone" => {
            let (r1, r2, h) = (param("r1")?, param("r2")?, param("h")?);
            cone_brep(r1, r2, h).map(|b| translate(b, Vec3::new(0.0, 0.0, -h / 2.0)))
        }
        "sphere" => sphere_brep(param("r")?),
        "torus" => torus_brep(param("R")?, param("r")?),
        other => return Err(format!("unknown primitive {other}")),
    }
    .map_err(|error| error.to_string())?;

    match spec.get("transform") {
        None => Ok(brep),
        Some(transform) => {
            let scale = transform.get("scale").and_then(Json::as_f64).unwrap_or(1.0);
            if scale != 1.0 {
                return Err(format!("non-unit scale {scale} is not supported"));
            }
            let translation = transform
                .get("translation")
                .and_then(Json::as_vec3)
                .unwrap_or(Vec3::ZERO);
            let axis = transform
                .get("axis")
                .and_then(Json::as_vec3)
                .unwrap_or(Vec3::Z);
            let angle = transform.get("angle").and_then(Json::as_f64).unwrap_or(0.0);
            let rotation = Quat::from_axis_angle(axis, angle);
            Ok(brep.transformed(Transform::from_parts(rotation, translation, 1.0)))
        }
    }
}

fn run_case(case: &Json) -> (String, &'static str, Option<f64>, String) {
    let id = case
        .get("id")
        .and_then(Json::as_str)
        .unwrap_or("<missing id>")
        .to_string();
    let fail = |message: String| (id.clone(), "error", None, message);
    let a = match case
        .get("a")
        .ok_or_else(|| "missing a".to_string())
        .and_then(|spec| build_primitive(spec).map_err(|message| format!("a: {message}")))
    {
        Ok(brep) => brep,
        Err(message) => return fail(message),
    };
    let b = match case
        .get("b")
        .ok_or_else(|| "missing b".to_string())
        .and_then(|spec| build_primitive(spec).map_err(|message| format!("b: {message}")))
    {
        Ok(brep) => brep,
        Err(message) => return fail(message),
    };
    let op = match case.get("boolean").and_then(Json::as_str) {
        Some("union") => BooleanOp::Union,
        Some("subtract") => BooleanOp::Difference,
        Some("intersect") => BooleanOp::Intersection,
        other => return fail(format!("unknown boolean {other:?}")),
    };
    match boolean_solids(&a, &b, op, Tol::STANDARD) {
        Ok(result) => match mass_properties(&result) {
            Ok(mass) => (id, "ok", Some(mass.volume), String::new()),
            Err(error) => fail(format!("mass failed: {error}")),
        },
        Err(BooleanError::Empty) => (id, "empty", Some(0.0), String::new()),
        Err(error) => fail(error.to_string()),
    }
}

fn json_escape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for ch in text.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            ch if ch.is_control() => out.push_str(&format!("\\u{:04x}", ch as u32)),
            ch => out.push(ch),
        }
    }
    out
}

fn main() {
    let mut args = std::env::args().skip(1);
    let input = PathBuf::from(
        args.next()
            .expect("usage: corpus_runner <cases.jsonl> <out.jsonl>"),
    );
    let output = PathBuf::from(
        args.next()
            .expect("usage: corpus_runner <cases.jsonl> <out.jsonl>"),
    );
    let mut stride = 1_usize;
    let mut limit = usize::MAX;
    let mut offset = 0_usize;
    while let Some(flag) = args.next() {
        match flag.as_str() {
            "--stride" => stride = args.next().expect("--stride N").parse().expect("stride"),
            "--limit" => limit = args.next().expect("--limit K").parse().expect("limit"),
            "--offset" => offset = args.next().expect("--offset M").parse().expect("offset"),
            other => panic!("unknown flag {other}"),
        }
    }

    let file = std::fs::File::open(&input).expect("open cases");
    let reader = BufReader::new(file);
    let mut writer = std::io::BufWriter::new(std::fs::File::create(&output).expect("create out"));

    let (mut seen, mut done) = (0_usize, 0_usize);
    for line in reader.lines() {
        let line = line.expect("read line");
        if line.trim().is_empty() {
            continue;
        }
        let index = seen;
        seen += 1;
        if index < offset || !(index - offset).is_multiple_of(stride) || done >= limit {
            continue;
        }
        done += 1;
        let (id, status, volume, error) = match Parser::parse(&line) {
            Ok(case) => run_case(&case),
            Err(message) => ("<unparseable>".to_string(), "error", None, message),
        };
        let volume_text = volume.map_or_else(|| "null".to_string(), |v| format!("{v:e}"));
        writeln!(
            writer,
            "{{\"id\": \"{}\", \"status\": \"{}\", \"volume\": {}, \"error\": \"{}\"}}",
            json_escape(&id),
            json_escape(status),
            volume_text,
            json_escape(&error)
        )
        .expect("write result");
        // Flush per case so a pathological case is visible immediately.
        writer.flush().expect("flush per case");
        eprintln!("done {} ({})", id, status);
    }
    writer.flush().expect("flush");
    eprintln!("ran {done} of {seen} cases");
}
