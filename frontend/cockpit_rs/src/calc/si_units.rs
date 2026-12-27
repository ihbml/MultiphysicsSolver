//! 7-exponent SI dimension propagation and derived-field evaluator.
//!
//! Expressions are parsed and dimensionally checked **before** any output
//! vertex or cell buffer is allocated. Every AST node carries a 7-element
//! exponent vector `[kg, m, s, K, mol, A, cd]`.

use std::collections::HashMap;
use std::fmt;

use thiserror::Error;

pub const BASE_UNITS: [&str; 7] = ["kg", "m", "s", "K", "mol", "A", "cd"];

const EPS_F32: f32 = 1.0e-9_f32;
pub(super) const P: Dim = Dim([1.0_f32, -1.0_f32, -2.0_f32, 0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]);
const KE: Dim = Dim([0.0_f32, 2.0_f32, -2.0_f32, 0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]);
const U: Dim = Dim([0.0_f32, 1.0_f32, -1.0_f32, 0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]);
const RHO: Dim = Dim([1.0_f32, -3.0_f32, 0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]);
const MU: Dim = Dim([1.0_f32, -1.0_f32, -1.0_f32, 0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]);
const KAPPA: Dim = Dim([1.0_f32, 1.0_f32, -3.0_f32, -1.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]);
const TEMP: Dim = Dim([0.0_f32, 0.0_f32, 0.0_f32, 1.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]);
const LENGTH: Dim = Dim([0.0_f32, 1.0_f32, 0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]);
const R_GAS: Dim = Dim([0.0_f32, 2.0_f32, -2.0_f32, -1.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]);

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dim(pub [f32; 7]);

impl Dim {
    pub const ZERO: Dim = Dim([0.0_f32; 7]);

    pub fn is_zero(&self) -> bool {
        self.0.iter().all(|e| e.abs() < EPS_F32)
    }

    pub fn is_close(&self, other: &Dim) -> bool {
        self.0
            .iter()
            .zip(other.0.iter())
            .all(|(a, b)| (a - b).abs() < EPS_F32)
    }

    pub fn add(&self, rhs: &Dim) -> Dim {
        let mut d = [0.0_f32; 7];
        for i in 0..7 {
            d[i] = self.0[i] + rhs.0[i];
        }
        Dim(d)
    }

    pub fn sub(&self, rhs: &Dim) -> Dim {
        let mut d = [0.0_f32; 7];
        for i in 0..7 {
            d[i] = self.0[i] - rhs.0[i];
        }
        Dim(d)
    }

    pub fn scale(&self, s: f32) -> Dim {
        let mut d = [0.0_f32; 7];
        for i in 0..7 {
            d[i] = self.0[i] * s;
        }
        Dim(d)
    }

    pub fn superscript(&self) -> String {
        let sup = |v: f32| -> String {
            if (v.round() - v).abs() < 1.0e-6_f32 {
                script_number(v.round() as i32)
            } else {
                format!("{v:.1}").replace('-', "⁻").replace('.', "·")
            }
        };
        let mut parts = Vec::new();
        for (i, e) in self.0.iter().enumerate() {
            if e.abs() < EPS_F32 {
                continue;
            }
            let ex = if (*e - 1.0_f32).abs() < EPS_F32 {
                String::new()
            } else {
                sup(*e)
            };
            parts.push(format!("{}{}", BASE_UNITS[i], ex));
        }
        if parts.is_empty() {
            "1".to_string()
        } else {
            parts.join("·")
        }
    }
}

fn script_number(n: i32) -> String {
    const SUPER: [&str; 10] = ["⁰", "¹", "²", "³", "⁴", "⁵", "⁶", "⁷", "⁸", "⁹"];
    let mut out = String::new();
    let v = n.unsigned_abs();
    if n < 0 {
        out.push('⁻');
    }
    for ch in v.to_string().chars() {
        out.push_str(SUPER[ch.to_digit(10).unwrap_or(0) as usize]);
    }
    out
}

impl fmt::Display for Dim {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "[{}]", self.superscript())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    Scalar,
    Vector,
    Any,
}

impl fmt::Display for Shape {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let s = match self {
            Shape::Scalar => "scalar",
            Shape::Vector => "vector",
            Shape::Any => "numeric constant",
        };
        write!(f, "{s}")
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Typed {
    pub dim: Dim,
    pub shape: Shape,
    /// Numeric literals are dimension-polymorphic scale factors.
    pub literal: bool,
}

impl Typed {
    pub fn scalar(dim: Dim) -> Self {
        Self {
            dim,
            shape: Shape::Scalar,
            literal: false,
        }
    }

    pub fn vector(dim: Dim) -> Self {
        Self {
            dim,
            shape: Shape::Vector,
            literal: false,
        }
    }

    pub fn literal() -> Self {
        Self {
            dim: Dim::ZERO,
            shape: Shape::Any,
            literal: true,
        }
    }

    pub fn quantity(&self) -> &'static str {
        if self.literal {
            "Numeric constant"
        } else {
            quantity_name(&self.dim)
        }
    }
}

pub fn quantity_name(dim: &Dim) -> &'static str {
    const TABLE: [(Dim, &str); 13] = [
        (P, "Pressure"),
        (RHO, "Density"),
        (U, "Velocity"),
        (Dim([0.0_f32, 0.0_f32, -1.0_f32, 0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]), "Rate"),
        (MU, "Dynamic viscosity"),
        (KE, "Specific kinetic energy"),
        (Dim([1.0_f32, 2.0_f32, -3.0_f32, 0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]), "Power"),
        (KAPPA, "Thermal conductivity"),
        (R_GAS, "Specific gas constant"),
        (Dim([1.0_f32, -1.0_f32, -3.0_f32, -1.0_f32, 0.0_f32, 0.0_f32, 0.0_f32]), "Volumetric entropy generation"),
        (LENGTH, "Length"),
        (TEMP, "Temperature"),
        (Dim::ZERO, "Dimensionless"),
    ];
    TABLE
        .iter()
        .find(|(d, _)| d.is_close(dim))
        .map(|(_, name)| *name)
        .unwrap_or("Derived quantity")
}

#[derive(Clone, Debug)]
pub struct Symbol {
    pub typed: Typed,
    pub unit: &'static str,
    pub label: &'static str,
}

#[derive(Clone, Debug)]
pub struct UnitRegistry {
    pub symbols: HashMap<String, Symbol>,
}

impl Default for UnitRegistry {
    fn default() -> Self {
        let mut symbols = HashMap::new();
        let mut add = |name: &str, typed: Typed, unit: &'static str, label: &'static str| {
            symbols.insert(name.to_string(), Symbol { typed, unit, label });
        };
        add("p", Typed::scalar(P), "Pa", "Static pressure");
        add("rho", Typed::scalar(RHO), "kg·m⁻³", "Density");
        add("U", Typed::vector(U), "m·s⁻¹", "Velocity vector");
        add("T", Typed::scalar(TEMP), "K", "Static temperature");
        add("mu", Typed::scalar(MU), "Pa·s", "Dynamic viscosity");
        add("kappa", Typed::scalar(KAPPA), "W·m⁻¹·K⁻¹", "Thermal conductivity");
        add("R_air", Typed::scalar(R_GAS), "J·kg⁻¹·K⁻¹", "Dry-air gas constant");
        add("gamma", Typed::scalar(Dim::ZERO), "—", "Ratio of specific heats");
        add("yPlus", Typed::scalar(Dim::ZERO), "—", "Wall y+");
        add("x", Typed::scalar(LENGTH), "m", "Axial coordinate");
        add("y", Typed::scalar(LENGTH), "m", "Radial coordinate");
        add("z", Typed::scalar(LENGTH), "m", "Spanwise coordinate");
        Self { symbols }
    }
}

#[derive(Error, Debug, Clone)]
pub enum UnitError {
    #[error("Cannot {op} {left} and {right} — {hint}")]
    Mismatch {
        op: &'static str,
        left: String,
        right: String,
        hint: String,
    },
    #[error("Unknown field “{0}”")]
    Unknown(String),
    #[error("Vector magnitude required: {0}")]
    Shape(String),
    #[error("Parse error: {0}")]
    Parse(String),
    #[error("Function {0}() is not registered")]
    Function(String),
    #[error("Result is a {shape} field, not a scalar — wrap it in mag() or dot()")]
    NonScalarResult { shape: Shape },
}

fn describe(t: &Typed) -> String {
    format!("{} {}", t.quantity(), t.dim)
}

fn mismatch_hint(left: &Dim, right: &Dim) -> String {
    if (left.is_close(&P) && right.is_close(&KE)) || (left.is_close(&KE) && right.is_close(&P)) {
        "multiply by Density rho [kg·m⁻³]".to_string()
    } else {
        "make both operands dimensionally identical".to_string()
    }
}

pub(super) fn strip_assignment(source: &str) -> &str {
    let trimmed = source.trim();
    if let Some((lhs, rhs)) = trimmed.split_once('=') {
        let name = lhs.trim();
        let body = rhs.trim();
        let is_ident = !name.is_empty()
            && name
                .chars()
                .next()
                .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
            && name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
        if is_ident && !body.is_empty() {
            return body;
        }
    }
    trimmed
}

#[derive(Clone, Debug, PartialEq)]
enum Token {
    Number(f64),
    Ident(String),
    Op(char),
}

fn lex(source: &str) -> Result<Vec<Token>, UnitError> {
    let chars: Vec<char> = source.chars().collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        if c.is_whitespace() {
            i += 1;
            continue;
        }
        if c.is_ascii_digit() || c == '.' {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '.') {
                i += 1;
            }
            if i < chars.len() && (chars[i] == 'e' || chars[i] == 'E') {
                i += 1;
                if i < chars.len() && (chars[i] == '-' || chars[i] == '+') {
                    i += 1;
                }
                while i < chars.len() && chars[i].is_ascii_digit() {
                    i += 1;
                }
            }
            let raw: String = chars[start..i].iter().collect();
            let v = raw
                .parse::<f64>()
                .map_err(|_| UnitError::Parse(format!("invalid number “{raw}”")))?;
            out.push(Token::Number(v));
            continue;
        }
        if c.is_ascii_alphabetic() || c == '_' {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_alphanumeric() || chars[i] == '_') {
                i += 1;
            }
            out.push(Token::Ident(chars[start..i].iter().collect()));
            continue;
        }
        if "+-*/^(),".contains(c) {
            out.push(Token::Op(c));
            i += 1;
            continue;
        }
        return Err(UnitError::Parse(format!("unexpected character “{c}”")));
    }
    Ok(out)
}

#[derive(Clone, Debug)]
pub(super) enum Ast {
    Number(f64),
    Var(String),
    Neg(Box<Ast>),
    Bin { op: char, a: Box<Ast>, b: Box<Ast> },
    Call { name: String, args: Vec<Ast> },
}

pub(super) struct Parser {
    tokens: Vec<Token>,
    pos: usize,
}

impl Parser {
    pub(super) fn new(source: &str) -> Result<Self, UnitError> {
        Ok(Self {
            tokens: lex(source)?,
            pos: 0,
        })
    }

    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.pos)
    }

    fn op(&mut self, want: char) -> Option<char> {
        match self.peek() {
            Some(Token::Op(c)) if *c == want => {
                self.pos += 1;
                Some(want)
            }
            _ => None,
        }
    }

    pub(super) fn parse(mut self) -> Result<Ast, UnitError> {
        let ast = self.expr()?;
        if self.pos != self.tokens.len() {
            return Err(UnitError::Parse(format!("unexpected token at {}", self.pos)));
        }
        Ok(ast)
    }

    fn expr(&mut self) -> Result<Ast, UnitError> {
        let mut a = self.term()?;
        while let Some(c @ ('+' | '-')) = self.peek().and_then(|t| match t {
            Token::Op(c) => Some(*c),
            _ => None,
        }) {
            self.pos += 1;
            let b = self.term()?;
            a = Ast::Bin {
                op: c,
                a: Box::new(a),
                b: Box::new(b),
            };
        }
        Ok(a)
    }

    fn term(&mut self) -> Result<Ast, UnitError> {
        let mut a = self.unary()?;
        while let Some(c @ ('*' | '/')) = self.peek().and_then(|t| match t {
            Token::Op(c) => Some(*c),
            _ => None,
        }) {
            self.pos += 1;
            let b = self.unary()?;
            a = Ast::Bin {
                op: c,
                a: Box::new(a),
                b: Box::new(b),
            };
        }
        Ok(a)
    }

    fn unary(&mut self) -> Result<Ast, UnitError> {
        if self.op('-').is_some() {
            return Ok(Ast::Neg(Box::new(self.unary()?)));
        }
        if self.op('+').is_some() {
            return self.unary();
        }
        self.power()
    }

    fn power(&mut self) -> Result<Ast, UnitError> {
        let a = self.atom()?;
        if self.op('^').is_some() {
            let b = self.unary()?;
            return Ok(Ast::Bin {
                op: '^',
                a: Box::new(a),
                b: Box::new(b),
            });
        }
        Ok(a)
    }

    fn atom(&mut self) -> Result<Ast, UnitError> {
        let token = self
            .peek()
            .cloned()
            .ok_or_else(|| UnitError::Parse("unexpected end of expression".to_string()))?;
        match token {
            Token::Number(v) => {
                self.pos += 1;
                Ok(Ast::Number(v))
            }
            Token::Ident(name) => {
                self.pos += 1;
                if self.op('(').is_some() {
                    let mut args = Vec::new();
                    if self.peek() != Some(&Token::Op(')')) {
                        args.push(self.expr()?);
                        while self.op(',').is_some() {
                            args.push(self.expr()?);
                        }
                    }
                    if self.op(')').is_none() {
                        return Err(UnitError::Parse(format!("missing ) after {name}(")));
                    }
                    Ok(Ast::Call { name, args })
                } else {
                    Ok(Ast::Var(name))
                }
            }
            Token::Op('(') => {
                self.pos += 1;
                let a = self.expr()?;
                if self.op(')').is_none() {
                    return Err(UnitError::Parse("missing )".to_string()));
                }
                Ok(a)
            }
            other => Err(UnitError::Parse(format!("unexpected token {other:?}"))),
        }
    }
}

fn const_scalar(ast: &Ast) -> Option<f64> {
    match ast {
        Ast::Number(v) => Some(*v),
        Ast::Neg(inner) => const_scalar(inner).map(|v| -v),
        _ => None,
    }
}

fn expect_arity(name: &str, args: &[Typed], want: usize) -> Result<(), UnitError> {
    if args.len() != want {
        return Err(UnitError::Parse(format!(
            "{name}() expects {want} argument(s), got {}",
            args.len()
        )));
    }
    Ok(())
}

fn check_ast(ast: &Ast, reg: &UnitRegistry) -> Result<Typed, UnitError> {
    match ast {
        Ast::Number(_) => Ok(Typed::literal()),
        Ast::Var(name) => reg
            .symbols
            .get(name)
            .map(|s| s.typed)
            .ok_or_else(|| UnitError::Unknown(name.clone())),
        Ast::Neg(a) => check_ast(a, reg),
        Ast::Bin { op, a, b } => {
            let left = check_ast(a, reg)?;
            let right = check_ast(b, reg)?;
            match *op {
                '+' | '-' => {
                    if (left.shape == Shape::Vector && right.shape != Shape::Vector)
                        || (right.shape == Shape::Vector && left.shape != Shape::Vector)
                    {
                        return Err(UnitError::Shape(format!(
                            "cannot {} {} and {}",
                            if *op == '+' { "add" } else { "subtract" },
                            left.shape,
                            right.shape
                        )));
                    }
                    if !left.literal && !right.literal && !left.dim.is_close(&right.dim) {
                        return Err(UnitError::Mismatch {
                            op: if *op == '+' { "add" } else { "subtract" },
                            left: describe(&left),
                            right: describe(&right),
                            hint: mismatch_hint(&left.dim, &right.dim),
                        });
                    }
                    Ok(if left.literal { right } else { left })
                }
                '*' => {
                    if left.shape == Shape::Vector && right.shape == Shape::Vector {
                        return Err(UnitError::Shape(
                            "ambiguous vector multiplication; use dot(a, b)".to_string(),
                        ));
                    }
                    let dim = if left.literal && right.literal {
                        Dim::ZERO
                    } else if left.literal {
                        right.dim
                    } else if right.literal {
                        left.dim
                    } else {
                        left.dim.add(&right.dim)
                    };
                    let shape = match (left.shape, right.shape) {
                        (Shape::Any, other) | (other, Shape::Any) => other,
                        (Shape::Vector, _) | (_, Shape::Vector) => Shape::Vector,
                        _ => Shape::Scalar,
                    };
                    Ok(Typed {
                        dim,
                        shape,
                        literal: left.literal && right.literal,
                    })
                }
                '/' => {
                    if right.shape == Shape::Vector {
                        return Err(UnitError::Shape("cannot divide by a vector".to_string()));
                    }
                    let dim = if left.literal && right.literal {
                        Dim::ZERO
                    } else if left.literal {
                        right.dim.scale(-1.0_f32)
                    } else if right.literal {
                        left.dim
                    } else {
                        left.dim.sub(&right.dim)
                    };
                    let shape = if left.shape == Shape::Any {
                        right.shape
                    } else {
                        left.shape
                    };
                    Ok(Typed {
                        dim,
                        shape,
                        literal: left.literal && right.literal,
                    })
                }
                '^' => {
                    if left.shape == Shape::Vector {
                        return Err(UnitError::Shape(
                            "cannot raise a vector to a power; use dot(v, v) or mag(v)^2"
                                .to_string(),
                        ));
                    }
                    if right.shape == Shape::Vector {
                        return Err(UnitError::Shape("exponent must be a scalar".to_string()));
                    }
                    if !right.literal && !right.dim.is_zero() {
                        return Err(UnitError::Mismatch {
                            op: "raise",
                            left: describe(&left),
                            right: describe(&right),
                            hint: "exponent must be dimensionless".to_string(),
                        });
                    }
                    let dim = if let Some(exp) = const_scalar(b) {
                        if left.literal {
                            Dim::ZERO
                        } else {
                            left.dim.scale(exp as f32)
                        }
                    } else if left.literal || left.dim.is_zero() {
                        Dim::ZERO
                    } else {
                        return Err(UnitError::Mismatch {
                            op: "raise",
                            left: describe(&left),
                            right: describe(&right),
                            hint: "exponent of a dimensional quantity must be a numeric constant"
                                .to_string(),
                        });
                    };
                    Ok(Typed {
                        dim,
                        shape: Shape::Scalar,
                        literal: left.literal && right.literal,
                    })
                }
                other => Err(UnitError::Parse(format!("unknown operator {other}"))),
            }
        }
        Ast::Call { name, args } => {
            let typed: Vec<Typed> = args
                .iter()
                .map(|a| check_ast(a, reg))
                .collect::<Result<_, _>>()?;
            match name.as_str() {
                "dot" => {
                    expect_arity("dot", &typed, 2)?;
                    if typed[0].shape != Shape::Vector || typed[1].shape != Shape::Vector {
                        return Err(UnitError::Shape(
                            "dot() requires two vector fields".to_string(),
                        ));
                    }
                    Ok(Typed::scalar(typed[0].dim.add(&typed[1].dim)))
                }
                "mag" => {
                    expect_arity("mag", &typed, 1)?;
                    if typed[0].shape != Shape::Vector {
                        return Err(UnitError::Shape("mag() expects a vector".to_string()));
                    }
                    Ok(Typed::scalar(typed[0].dim))
                }
                "sqrt" => {
                    expect_arity("sqrt", &typed, 1)?;
                    if typed[0].shape == Shape::Vector {
                        return Err(UnitError::Shape("sqrt() expects a scalar".to_string()));
                    }
                    Ok(Typed {
                        dim: if typed[0].literal {
                            Dim::ZERO
                        } else {
                            typed[0].dim.scale(0.5_f32)
                        },
                        shape: Shape::Scalar,
                        literal: typed[0].literal,
                    })
                }
                "abs" => {
                    expect_arity("abs", &typed, 1)?;
                    if typed[0].shape == Shape::Vector {
                        return Err(UnitError::Shape(
                            "abs() expects a scalar; use mag() for vectors".to_string(),
                        ));
                    }
                    Ok(typed[0])
                }
                "ln" | "exp" | "sin" | "cos" => {
                    expect_arity(name, &typed, 1)?;
                    if typed[0].shape == Shape::Vector {
                        return Err(UnitError::Shape(format!("{name}() expects a scalar")));
                    }
                    if !typed[0].literal && !typed[0].dim.is_zero() {
                        return Err(UnitError::Mismatch {
                            op: "apply",
                            left: name.clone(),
                            right: describe(&typed[0]),
                            hint: "argument must be dimensionless".to_string(),
                        });
                    }
                    Ok(Typed::scalar(Dim::ZERO))
                }
                "min" | "max" => {
                    expect_arity(name, &typed, 2)?;
                    if typed[0].shape == Shape::Vector || typed[1].shape == Shape::Vector {
                        return Err(UnitError::Shape(format!("{name}() expects scalar arguments")));
                    }
                    if !typed[0].literal
                        && !typed[1].literal
                        && !typed[0].dim.is_close(&typed[1].dim)
                    {
                        return Err(UnitError::Mismatch {
                            op: "compare",
                            left: describe(&typed[0]),
                            right: describe(&typed[1]),
                            hint: mismatch_hint(&typed[0].dim, &typed[1].dim),
                        });
                    }
                    Ok(if typed[0].literal { typed[1] } else { typed[0] })
                }
                other => Err(UnitError::Function(other.to_string())),
            }
        }
    }
}

/// Parses and SI-type-checks a scalar field expression against `reg`.
pub fn check_expression(src: &str, reg: &UnitRegistry) -> Result<Typed, UnitError> {
    let body = strip_assignment(src);
    let ast = Parser::new(body)?.parse()?;
    let typed = check_ast(&ast, reg)?;
    if !typed.literal && typed.shape != Shape::Scalar {
        return Err(UnitError::NonScalarResult { shape: typed.shape });
    }
    Ok(typed)
}
