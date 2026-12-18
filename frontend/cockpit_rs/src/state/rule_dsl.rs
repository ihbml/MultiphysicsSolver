//! Live editable spatial boundary-rule DSL adapted from `CAEVisOpus55Max.txt` (`rules/dsl.rs`).
//! Supports predicates like:
//! - `normal.x < -0.995 and abs(x - bbox.x_min) < 1e-4`
//! - `cyl_radius_yz(0, 0) in [0.018, 0.022]`
//! - `step_tag ~ "Leading_*"`
//! - `inside_box(x0, y0, z0, x1, y1, z1)`

use glam::Vec3;
use thiserror::Error;

#[derive(Debug, Error)]
#[error("{msg} (at byte {pos})")]
pub struct RuleDslError {
    pub msg: String,
    pub pos: usize,
}

fn dsl_err<T>(msg: impl Into<String>, pos: usize) -> Result<T, RuleDslError> {
    Err(RuleDslError {
        msg: msg.into(),
        pos,
    })
}

#[derive(Clone, Debug, PartialEq)]
enum Val {
    Num(f32),
    Bool(bool),
    Str(String),
    Vec(Vec3),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Op {
    Or,
    And,
    Lt,
    Le,
    Gt,
    Ge,
    Eq,
    Ne,
    Add,
    Sub,
    Mul,
    Div,
}

#[derive(Clone, Debug)]
enum Ast {
    Num(f32),
    Str(String),
    Var(String),
    Bbox { axis: usize, max: bool },
    Member(Box<Ast>, usize),
    Vec3(Box<[Ast; 3]>),
    Neg(Box<Ast>),
    Not(Box<Ast>),
    Bin(Op, Box<Ast>, Box<Ast>),
    In(Box<Ast>, Box<Ast>, Box<Ast>),
    Glob(Box<Ast>, String),
    Call(String, Vec<Ast>),
}

#[derive(Clone, Debug, PartialEq)]
enum Tok {
    Num(f32),
    Id(String),
    Str(String),
    Op(&'static str),
}

fn lex(s: &str) -> Result<Vec<(Tok, usize)>, RuleDslError> {
    const OPS: [&str; 18] = [
        "<=", ">=", "==", "!=", "&&", "||", "<", ">", "+", "-", "*", "/", "(", ")", "[", "]", ",",
        ".",
    ];
    let b = s.as_bytes();
    let (mut i, mut out) = (0usize, Vec::new());
    while i < b.len() {
        let c = b[i] as char;
        if c.is_whitespace() {
            i += 1;
            continue;
        }
        if c.is_ascii_digit() || (c == '.' && b.get(i + 1).is_some_and(|d| d.is_ascii_digit())) {
            let st = i;
            while i < b.len()
                && (b[i].is_ascii_digit()
                    || b[i] == b'.'
                    || b[i] == b'e'
                    || b[i] == b'E'
                    || ((b[i] == b'-' || b[i] == b'+')
                        && i > st
                        && (b[i - 1] == b'e' || b[i - 1] == b'E')))
            {
                i += 1;
            }
            let val = s[st..i]
                .parse::<f32>()
                .map_err(|_| RuleDslError {
                    msg: "invalid number".into(),
                    pos: st,
                })?;
            out.push((Tok::Num(val), st));
        } else if c.is_ascii_alphabetic() || c == '_' {
            let st = i;
            while i < b.len() && (b[i].is_ascii_alphanumeric() || b[i] == b'_') {
                i += 1;
            }
            out.push((Tok::Id(s[st..i].to_string()), st));
        } else if c == '"' {
            let Some(rel_end) = s[i + 1..].find('"') else {
                return dsl_err("unterminated string", i);
            };
            let end = i + 1 + rel_end;
            out.push((Tok::Str(s[i + 1..end].to_string()), i));
            i = end + 1;
        } else if c == '~' {
            out.push((Tok::Op("~"), i));
            i += 1;
        } else if let Some(op) = OPS.iter().find(|o| s[i..].starts_with(**o)) {
            out.push((Tok::Op(op), i));
            i += op.len();
        } else {
            return dsl_err(format!("unexpected character '{c}'"), i);
        }
    }
    Ok(out)
}

struct Parser<'t> {
    toks: &'t [(Tok, usize)],
    i: usize,
    len: usize,
}

impl Parser<'_> {
    fn pos(&self) -> usize {
        self.toks.get(self.i).map_or(self.len, |t| t.1)
    }
    fn kw(&mut self, k: &str) -> bool {
        if matches!(self.toks.get(self.i), Some((Tok::Id(s), _)) if s == k) {
            self.i += 1;
            true
        } else {
            false
        }
    }
    fn op(&mut self, o: &str) -> bool {
        if matches!(self.toks.get(self.i), Some((Tok::Op(s), _)) if *s == o) {
            self.i += 1;
            true
        } else {
            false
        }
    }
    fn expect(&mut self, o: &str) -> Result<(), RuleDslError> {
        if self.op(o) {
            Ok(())
        } else {
            dsl_err(format!("expected '{o}'"), self.pos())
        }
    }
    fn parse_or(&mut self) -> Result<Ast, RuleDslError> {
        let mut a = self.parse_and()?;
        while self.kw("or") || self.op("||") {
            a = Ast::Bin(Op::Or, Box::new(a), Box::new(self.parse_and()?));
        }
        Ok(a)
    }
    fn parse_and(&mut self) -> Result<Ast, RuleDslError> {
        let mut a = self.parse_not()?;
        while self.kw("and") || self.op("&&") {
            a = Ast::Bin(Op::And, Box::new(a), Box::new(self.parse_not()?));
        }
        Ok(a)
    }
    fn parse_not(&mut self) -> Result<Ast, RuleDslError> {
        if self.kw("not") {
            Ok(Ast::Not(Box::new(self.parse_not()?)))
        } else {
            self.parse_cmp()
        }
    }
    fn parse_cmp(&mut self) -> Result<Ast, RuleDslError> {
        let a = self.parse_sum()?;
        for (o, op) in [
            ("<=", Op::Le),
            (">=", Op::Ge),
            ("==", Op::Eq),
            ("!=", Op::Ne),
            ("<", Op::Lt),
            (">", Op::Gt),
        ] {
            if self.op(o) {
                return Ok(Ast::Bin(op, Box::new(a), Box::new(self.parse_sum()?)));
            }
        }
        if self.kw("in") {
            self.expect("[")?;
            let lo = self.parse_sum()?;
            self.expect(",")?;
            let hi = self.parse_sum()?;
            self.expect("]")?;
            return Ok(Ast::In(Box::new(a), Box::new(lo), Box::new(hi)));
        }
        if self.op("~") {
            return match self.toks.get(self.i) {
                Some((Tok::Str(s), _)) => {
                    self.i += 1;
                    Ok(Ast::Glob(Box::new(a), s.clone()))
                }
                _ => dsl_err("'~' expects a quoted glob pattern", self.pos()),
            };
        }
        Ok(a)
    }
    fn parse_sum(&mut self) -> Result<Ast, RuleDslError> {
        let mut a = self.parse_prod()?;
        loop {
            if self.op("+") {
                a = Ast::Bin(Op::Add, Box::new(a), Box::new(self.parse_prod()?));
            } else if self.op("-") {
                a = Ast::Bin(Op::Sub, Box::new(a), Box::new(self.parse_prod()?));
            } else {
                return Ok(a);
            }
        }
    }
    fn parse_prod(&mut self) -> Result<Ast, RuleDslError> {
        let mut a = self.parse_unary()?;
        loop {
            if self.op("*") {
                a = Ast::Bin(Op::Mul, Box::new(a), Box::new(self.parse_unary()?));
            } else if self.op("/") {
                a = Ast::Bin(Op::Div, Box::new(a), Box::new(self.parse_unary()?));
            } else {
                return Ok(a);
            }
        }
    }
    fn parse_unary(&mut self) -> Result<Ast, RuleDslError> {
        if self.op("-") {
            Ok(Ast::Neg(Box::new(self.parse_unary()?)))
        } else {
            self.parse_postfix()
        }
    }
    fn parse_postfix(&mut self) -> Result<Ast, RuleDslError> {
        let mut a = self.parse_primary()?;
        while self.op(".") {
            let pos = self.pos();
            let Some((Tok::Id(f), _)) = self.toks.get(self.i).cloned() else {
                return dsl_err("expected member name", pos);
            };
            self.i += 1;
            a = match (&a, f.as_str()) {
                (Ast::Var(b), m) if b == "bbox" || b == "cad" => {
                    let axis = match m.chars().next() {
                        Some('x') => 0usize,
                        Some('y') => 1usize,
                        Some('z') => 2usize,
                        _ => return dsl_err(format!("unknown bbox field '{m}'"), pos),
                    };
                    Ast::Bbox {
                        axis,
                        max: m.ends_with("max"),
                    }
                }
                (_, "x") => Ast::Member(Box::new(a), 0),
                (_, "y") => Ast::Member(Box::new(a), 1),
                (_, "z") => Ast::Member(Box::new(a), 2),
                _ => return dsl_err(format!("unknown member '.{f}'"), pos),
            };
        }
        Ok(a)
    }
    fn parse_primary(&mut self) -> Result<Ast, RuleDslError> {
        let pos = self.pos();
        let Some((t, _)) = self.toks.get(self.i).cloned() else {
            return dsl_err("unexpected end of rule", pos);
        };
        self.i += 1;
        match t {
            Tok::Num(v) => Ok(Ast::Num(v)),
            Tok::Str(s) => Ok(Ast::Str(s)),
            Tok::Op("(") => {
                let a = self.parse_or()?;
                if self.op(",") {
                    let b = self.parse_or()?;
                    self.expect(",")?;
                    let c = self.parse_or()?;
                    self.expect(")")?;
                    return Ok(Ast::Vec3(Box::new([a, b, c])));
                }
                self.expect(")")?;
                Ok(a)
            }
            Tok::Id(id) if self.op("(") => {
                let mut args = Vec::new();
                if !self.op(")") {
                    loop {
                        args.push(self.parse_or()?);
                        if self.op(")") {
                            break;
                        }
                        self.expect(",")?;
                    }
                }
                Ok(Ast::Call(id, args))
            }
            Tok::Id(id) => Ok(Ast::Var(id)),
            Tok::Op(o) => dsl_err(format!("unexpected '{o}'"), pos),
        }
    }
}

#[derive(Clone, Debug)]
pub struct CompiledRule {
    pub src: String,
    ast: Ast,
}

struct EvalCtx<'a> {
    pos: Vec3,
    normal: Vec3,
    tag: &'a str,
    area: f32,
    bbox_min: Vec3,
    bbox_max: Vec3,
}

fn num(v: Val) -> Result<f32, RuleDslError> {
    match v {
        Val::Num(x) => Ok(x),
        _ => dsl_err("expected number", 0),
    }
}
fn vec3(v: Val) -> Result<Vec3, RuleDslError> {
    match v {
        Val::Vec(x) => Ok(x),
        _ => dsl_err("expected vector", 0),
    }
}
fn glob_match(s: &str, pat: &str) -> bool {
    match pat.split_once('*') {
        None => s == pat,
        Some((pre, rest)) => {
            s.starts_with(pre)
                && (rest.is_empty()
                    || (0..=(s.len() - pre.len())).any(|k| glob_match(&s[pre.len() + k..], rest)))
        }
    }
}

fn eval_ast(a: &Ast, ctx: &EvalCtx<'_>) -> Result<Val, RuleDslError> {
    Ok(match a {
        Ast::Num(v) => Val::Num(*v),
        Ast::Str(v) => Val::Str(v.clone()),
        Ast::Var(v) => match v.as_str() {
            "x" => Val::Num(ctx.pos.x),
            "y" => Val::Num(ctx.pos.y),
            "z" => Val::Num(ctx.pos.z),
            "nx" => Val::Num(ctx.normal.x),
            "ny" => Val::Num(ctx.normal.y),
            "nz" => Val::Num(ctx.normal.z),
            "pos" => Val::Vec(ctx.pos),
            "normal" => Val::Vec(ctx.normal),
            "r_yz" => Val::Num(ctx.pos.y.hypot(ctx.pos.z)),
            "r_xz" => Val::Num(ctx.pos.x.hypot(ctx.pos.z)),
            "r_xy" => Val::Num(ctx.pos.x.hypot(ctx.pos.y)),
            "step_tag" => Val::Str(ctx.tag.to_string()),
            "area" => Val::Num(ctx.area),
            _ => return dsl_err(format!("unknown identifier '{v}'"), 0),
        },
        Ast::Bbox { axis, max } => {
            Val::Num(if *max { ctx.bbox_max[*axis] } else { ctx.bbox_min[*axis] })
        }
        Ast::Member(v, k) => Val::Num(vec3(eval_ast(v, ctx)?)?[*k]),
        Ast::Vec3(c) => Val::Vec(Vec3::new(
            num(eval_ast(&c[0], ctx)?)?,
            num(eval_ast(&c[1], ctx)?)?,
            num(eval_ast(&c[2], ctx)?)?,
        )),
        Ast::Neg(v) => match eval_ast(v, ctx)? {
            Val::Num(x) => Val::Num(-x),
            Val::Vec(x) => Val::Vec(-x),
            _ => return dsl_err("cannot negate value", 0),
        },
        Ast::Not(v) => Val::Bool(!matches!(eval_ast(v, ctx)?, Val::Bool(true))),
        Ast::In(v, lo, hi) => {
            let x = num(eval_ast(v, ctx)?)?;
            Val::Bool(x >= num(eval_ast(lo, ctx)?)? && x <= num(eval_ast(hi, ctx)?)?)
        }
        Ast::Glob(v, pat) => match eval_ast(v, ctx)? {
            Val::Str(t) => Val::Bool(glob_match(&t, pat)),
            _ => return dsl_err("'~' expects a string", 0),
        },
        Ast::Bin(Op::And, l, r) => Val::Bool(
            matches!(eval_ast(l, ctx)?, Val::Bool(true))
                && matches!(eval_ast(r, ctx)?, Val::Bool(true)),
        ),
        Ast::Bin(Op::Or, l, r) => Val::Bool(
            matches!(eval_ast(l, ctx)?, Val::Bool(true))
                || matches!(eval_ast(r, ctx)?, Val::Bool(true)),
        ),
        Ast::Bin(op, l, r) => {
            let (x, y) = (eval_ast(l, ctx)?, eval_ast(r, ctx)?);
            match op {
                Op::Eq => Val::Bool(x == y),
                Op::Ne => Val::Bool(x != y),
                _ => {
                    let (a, b) = (num(x)?, num(y)?);
                    match op {
                        Op::Lt => Val::Bool(a < b),
                        Op::Le => Val::Bool(a <= b),
                        Op::Gt => Val::Bool(a > b),
                        Op::Ge => Val::Bool(a >= b),
                        Op::Add => Val::Num(a + b),
                        Op::Sub => Val::Num(a - b),
                        Op::Mul => Val::Num(a * b),
                        Op::Div => Val::Num(a / b),
                        _ => unreachable!(),
                    }
                }
            }
        }
        Ast::Call(f, args) => {
            let vals: Vec<Val> = args
                .iter()
                .map(|x| eval_ast(x, ctx))
                .collect::<Result<_, _>>()?;
            let n = |idx: usize| num(vals[idx].clone());
            match (f.as_str(), vals.len()) {
                ("abs", 1) => Val::Num(n(0)?.abs()),
                ("sqrt", 1) => Val::Num(n(0)?.sqrt()),
                ("min", 2) => Val::Num(n(0)?.min(n(1)?)),
                ("max", 2) => Val::Num(n(0)?.max(n(1)?)),
                ("dot", 2) => Val::Num(vec3(vals[0].clone())?.dot(vec3(vals[1].clone())?)),
                ("mag", 1) => Val::Num(vec3(vals[0].clone())?.length()),
                ("cyl_radius_yz", 2) => Val::Num((ctx.pos.y - n(0)?).hypot(ctx.pos.z - n(1)?)),
                ("cyl_radius_xz", 2) => Val::Num((ctx.pos.x - n(0)?).hypot(ctx.pos.z - n(1)?)),
                ("cyl_radius_xy", 2) => Val::Num((ctx.pos.x - n(0)?).hypot(ctx.pos.y - n(1)?)),
                ("inside_box", 6) => {
                    let bmin = Vec3::new(n(0)?, n(1)?, n(2)?);
                    let bmax = Vec3::new(n(3)?, n(4)?, n(5)?);
                    Val::Bool(ctx.pos.cmpge(bmin).all() && ctx.pos.cmple(bmax).all())
                }
                _ => return dsl_err(format!("unknown function '{f}/{}'", vals.len()), 0),
            }
        }
    })
}

impl CompiledRule {
    pub fn compile(src: &str) -> Result<Self, RuleDslError> {
        let trimmed = src.trim();
        if trimmed.is_empty() {
            return dsl_err("empty rule", 0);
        }
        let toks = lex(trimmed)?;
        let mut p = Parser {
            toks: &toks,
            i: 0,
            len: trimmed.len(),
        };
        let ast = p.parse_or()?;
        if p.i < toks.len() {
            return dsl_err("unexpected trailing token", toks[p.i].1);
        }
        Ok(Self {
            src: trimmed.to_string(),
            ast,
        })
    }

    pub fn matches_face(
        &self,
        pos: Vec3,
        normal: Vec3,
        tag: &str,
        area: f32,
        bbox_min: Vec3,
        bbox_max: Vec3,
    ) -> Result<bool, RuleDslError> {
        let ctx = EvalCtx {
            pos,
            normal,
            tag,
            area,
            bbox_min,
            bbox_max,
        };
        match eval_ast(&self.ast, &ctx)? {
            Val::Bool(b) => Ok(b),
            _ => dsl_err("rule must evaluate to a boolean", 0),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compiles_and_evaluates_normal_bbox_cyl_and_glob_rules() {
        let bmin = Vec3::new(-0.03, -0.07, -0.01);
        let bmax = Vec3::new(0.03, 0.07, 0.01);

        let r1 = CompiledRule::compile("normal.x < -0.995 and abs(x - bbox.x_min) < 1e-4")
            .expect("rule 1 compiles");
        assert!(r1
            .matches_face(Vec3::new(-0.03, 0.0, 0.0), Vec3::NEG_X, "Inlet", 1e-4, bmin, bmax)
            .unwrap());
        assert!(!r1
            .matches_face(Vec3::new(0.03, 0.0, 0.0), Vec3::X, "Outlet", 1e-4, bmin, bmax)
            .unwrap());

        let r2 = CompiledRule::compile("cyl_radius_yz(0, 0) in [0.018, 0.022]")
            .expect("rule 2 compiles");
        assert!(r2
            .matches_face(Vec3::new(0.0, 0.02, 0.0), Vec3::Y, "Fillet", 1e-4, bmin, bmax)
            .unwrap());

        let r3 = CompiledRule::compile("step_tag ~ \"Leading_*\"").expect("rule 3 compiles");
        assert!(r3
            .matches_face(Vec3::ZERO, Vec3::X, "Leading_Edge_Inlet", 1e-4, bmin, bmax)
            .unwrap());
        assert!(!r3
            .matches_face(Vec3::ZERO, Vec3::X, "Blade_Wall", 1e-4, bmin, bmax)
            .unwrap());

        let r4 = CompiledRule::compile("inside_box(-0.04, -0.08, -0.02, 0.04, 0.08, 0.02)")
            .expect("rule 4 compiles");
        assert!(r4
            .matches_face(Vec3::ZERO, Vec3::Y, "Any", 1e-4, bmin, bmax)
            .unwrap());
        assert!(CompiledRule::compile("normal.x < ").is_err());
    }
}
