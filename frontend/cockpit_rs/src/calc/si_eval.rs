//! Evaluator and tests for SI-type-checked derived scalar fields.

use std::f64::consts::PI;

use super::si_units::{check_expression, strip_assignment, Ast, Parser, Typed, UnitError, UnitRegistry};
#[cfg(test)]
use super::si_units::{Shape, P};

#[derive(Clone, Copy, Debug)]
struct DomainSpan {
    min: [f64; 3],
    inv_span: [f64; 3],
}

impl DomainSpan {
    fn from_aabb(aabb_min: [f64; 3], aabb_max: [f64; 3]) -> Self {
        Self {
            min: aabb_min,
            inv_span: [
                1.0_f64 / (aabb_max[0] - aabb_min[0]).max(1.0e-6_f64),
                1.0_f64 / (aabb_max[1] - aabb_min[1]).max(1.0e-6_f64),
                1.0_f64 / (aabb_max[2] - aabb_min[2]).max(1.0e-6_f64),
            ],
        }
    }

    fn unit_coords(&self, pos: [f64; 3]) -> (f64, f64, f64) {
        (
            ((pos[0] - self.min[0]) * self.inv_span[0]).clamp(0.0_f64, 1.0_f64),
            ((pos[1] - self.min[1]) * self.inv_span[1]).clamp(0.0_f64, 1.0_f64),
            ((pos[2] - self.min[2]) * self.inv_span[2]).clamp(0.0_f64, 1.0_f64),
        )
    }
}

#[derive(Clone, Copy, Debug)]
enum Val {
    Scalar(f64),
    Vector([f64; 3]),
}

impl Val {
    fn into_scalar(self) -> Result<f64, UnitError> {
        match self {
            Val::Scalar(v) => Ok(v),
            Val::Vector(_) => Err(UnitError::Shape("expected scalar value".to_string())),
        }
    }

    fn into_vector(self) -> Result<[f64; 3], UnitError> {
        match self {
            Val::Vector(v) => Ok(v),
            Val::Scalar(_) => Err(UnitError::Shape("expected vector value".to_string())),
        }
    }
}

fn eval_var(name: &str, pos: [f64; 3], span: &DomainSpan) -> Result<Val, UnitError> {
    let (ux, uy, uz) = span.unit_coords(pos);
    match name {
        "rho" => Ok(Val::Scalar(1.08_f64)),
        "p" => Ok(Val::Scalar(
            101325.0_f64 + 18000.0_f64 * (ux * PI).sin() + 4500.0_f64 * (uz - 0.5_f64),
        )),
        "U" => Ok(Val::Vector([
            45.0_f64 + 65.0_f64 * ux + 10.0_f64 * (uz * PI).sin(),
            4.0_f64 * (uy - 0.5_f64),
            12.0_f64 * (uz - 0.5_f64),
        ])),
        "T" => Ok(Val::Scalar(
            1115.0_f64 + 280.0_f64 * (1.0_f64 - ux) * (0.5_f64 + 0.5_f64 * uz),
        )),
        "mu" => Ok(Val::Scalar(3.7e-5_f64)),
        "kappa" => Ok(Val::Scalar(0.068_f64)),
        "R_air" => Ok(Val::Scalar(287.05_f64)),
        "gamma" => Ok(Val::Scalar(1.4_f64)),
        "yPlus" => Ok(Val::Scalar(0.9_f64)),
        "x" => Ok(Val::Scalar(pos[0])),
        other => Err(UnitError::Unknown(other.to_string())),
    }
}

fn eval_ast(ast: &Ast, pos: [f64; 3], span: &DomainSpan) -> Result<Val, UnitError> {
    match ast {
        Ast::Number(v) => Ok(Val::Scalar(*v)),
        Ast::Var(name) => eval_var(name, pos, span),
        Ast::Neg(a) => match eval_ast(a, pos, span)? {
            Val::Scalar(v) => Ok(Val::Scalar(-v)),
            Val::Vector(v) => Ok(Val::Vector([-v[0], -v[1], -v[2]])),
        },
        Ast::Bin { op, a, b } => {
            let lv = eval_ast(a, pos, span)?;
            let rv = eval_ast(b, pos, span)?;
            match (*op, lv, rv) {
                ('+', Val::Scalar(l), Val::Scalar(r)) => Ok(Val::Scalar(l + r)),
                ('+', Val::Vector(l), Val::Vector(r)) => {
                    Ok(Val::Vector([l[0] + r[0], l[1] + r[1], l[2] + r[2]]))
                }
                ('-', Val::Scalar(l), Val::Scalar(r)) => Ok(Val::Scalar(l - r)),
                ('-', Val::Vector(l), Val::Vector(r)) => {
                    Ok(Val::Vector([l[0] - r[0], l[1] - r[1], l[2] - r[2]]))
                }
                ('*', Val::Scalar(l), Val::Scalar(r)) => Ok(Val::Scalar(l * r)),
                ('*', Val::Scalar(s), Val::Vector(v))
                | ('*', Val::Vector(v), Val::Scalar(s)) => {
                    Ok(Val::Vector([s * v[0], s * v[1], s * v[2]]))
                }
                ('/', Val::Scalar(l), Val::Scalar(r)) => Ok(Val::Scalar(l / r)),
                ('/', Val::Vector(v), Val::Scalar(s)) => {
                    Ok(Val::Vector([v[0] / s, v[1] / s, v[2] / s]))
                }
                ('^', Val::Scalar(l), Val::Scalar(r)) => Ok(Val::Scalar(l.powf(r))),
                _ => Err(UnitError::Shape(format!("invalid operands for '{op}'"))),
            }
        }
        Ast::Call { name, args } => match name.as_str() {
            "dot" => {
                let a = eval_ast(&args[0], pos, span)?.into_vector()?;
                let b = eval_ast(&args[1], pos, span)?.into_vector()?;
                Ok(Val::Scalar(a[0] * b[0] + a[1] * b[1] + a[2] * b[2]))
            }
            "mag" => {
                let v = eval_ast(&args[0], pos, span)?.into_vector()?;
                Ok(Val::Scalar((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()))
            }
            "sqrt" => Ok(Val::Scalar(
                eval_ast(&args[0], pos, span)?.into_scalar()?.sqrt(),
            )),
            "abs" => Ok(Val::Scalar(
                eval_ast(&args[0], pos, span)?.into_scalar()?.abs(),
            )),
            "min" => {
                let a = eval_ast(&args[0], pos, span)?.into_scalar()?;
                let b = eval_ast(&args[1], pos, span)?.into_scalar()?;
                Ok(Val::Scalar(a.min(b)))
            }
            "max" => {
                let a = eval_ast(&args[0], pos, span)?.into_scalar()?;
                let b = eval_ast(&args[1], pos, span)?.into_scalar()?;
                Ok(Val::Scalar(a.max(b)))
            }
            other => Err(UnitError::Function(other.to_string())),
        },
    }
}

/// Validates `src` via [`check_expression`] before allocating output buffers,
/// then evaluates the expression on every vertex and triangle centroid of `surf`.
pub fn evaluate_derived_field(
    src: &str,
    surf: &crate::io::SurfaceRenderData,
) -> Result<(Typed, Vec<f32>, Vec<f32>), UnitError> {
    let reg = UnitRegistry::default();
    let typed = check_expression(src, &reg)?;
    let ast = Parser::new(strip_assignment(src))?.parse()?;
    let span = DomainSpan::from_aabb(surf.aabb_min, surf.aabb_max);

    let mut vert_scalars = Vec::with_capacity(surf.positions_f64.len());
    for &pos in &surf.positions_f64 {
        vert_scalars.push(eval_ast(&ast, pos, &span)?.into_scalar()? as f32);
    }

    let tri_count = surf.indices.len() / 3;
    let mut cell_scalars = Vec::with_capacity(tri_count);
    for tri in surf.indices.chunks_exact(3) {
        let p0 = *surf
            .positions_f64
            .get(tri[0] as usize)
            .ok_or_else(|| UnitError::Parse("triangle index out of range".to_string()))?;
        let p1 = *surf
            .positions_f64
            .get(tri[1] as usize)
            .ok_or_else(|| UnitError::Parse("triangle index out of range".to_string()))?;
        let p2 = *surf
            .positions_f64
            .get(tri[2] as usize)
            .ok_or_else(|| UnitError::Parse("triangle index out of range".to_string()))?;
        let centroid = [
            (p0[0] + p1[0] + p2[0]) / 3.0_f64,
            (p0[1] + p1[1] + p2[1]) / 3.0_f64,
            (p0[2] + p1[2] + p2[2]) / 3.0_f64,
        ];
        cell_scalars.push(eval_ast(&ast, centroid, &span)?.into_scalar()? as f32);
    }

    Ok((typed, vert_scalars, cell_scalars))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_pressure_plus_kinetic_energy_without_density() {
        let reg = UnitRegistry::default();
        let err = check_expression("p + 0.5 * dot(U, U)", &reg).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("Pressure"));
        assert!(msg.contains("Specific kinetic energy"));
        assert!(msg.contains("multiply by Density rho"));
        assert!(msg.contains("kg·m⁻¹·s⁻²"));
        assert!(msg.contains("m²·s⁻²"));

        let surf = crate::io::build_demo_turbine_blade();
        let eval_err = evaluate_derived_field("p + 0.5 * dot(U, U)", &surf).unwrap_err();
        assert!(eval_err.to_string().contains("multiply by Density rho"));

        let vec_err = check_expression("U", &reg).unwrap_err();
        assert!(matches!(
            vec_err,
            UnitError::NonScalarResult {
                shape: Shape::Vector
            }
        ));
    }

    #[test]
    fn evaluates_total_pressure_with_si_check() {
        let reg = UnitRegistry::default();
        let mach = check_expression("mag(U) / sqrt(gamma * R_air * T)", &reg).unwrap();
        assert!(mach.dim.is_zero());
        assert_eq!(mach.shape, Shape::Scalar);

        let surf = crate::io::build_demo_turbine_blade();
        let (_, p_vert, p_cell) = evaluate_derived_field("p", &surf).unwrap();
        let (typed, pt_vert, pt_cell) =
            evaluate_derived_field("p + 0.5 * rho * dot(U, U)", &surf).unwrap();

        assert_eq!(typed.quantity(), "Pressure");
        assert!(typed.dim.is_close(&P));
        assert_eq!(typed.shape, Shape::Scalar);
        assert_eq!(pt_vert.len(), surf.positions_f64.len());
        assert_eq!(pt_cell.len(), surf.indices.len() / 3);
        assert!(pt_vert.iter().zip(p_vert.iter()).all(|(pt, p)| pt.is_finite() && pt > p));
        assert!(pt_cell.iter().zip(p_cell.iter()).all(|(pt, p)| pt.is_finite() && pt > p));
    }
}
