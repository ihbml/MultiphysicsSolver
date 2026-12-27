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

struct EvalCtx<'a> {
    span: DomainSpan,
    loaded_name: &'a str,
    loaded_cell_scalars: &'a [f32],
    loaded_vert_scalars: &'a [f32],
    loaded_cell_vectors: &'a [[f32; 3]],
    loaded_vert_vectors: &'a [[f32; 3]],
    used_real: bool,
}

fn eval_var(
    name: &str,
    pos: [f64; 3],
    elem_idx: usize,
    is_cell: bool,
    ctx: &mut EvalCtx<'_>,
) -> Result<Val, UnitError> {
    if !ctx.loaded_name.is_empty()
        && (name.eq_ignore_ascii_case("T") || name.eq_ignore_ascii_case("p"))
        && name.eq_ignore_ascii_case(ctx.loaded_name)
    {
        let src = if is_cell { ctx.loaded_cell_scalars } else { ctx.loaded_vert_scalars };
        if let Some(&val) = src.get(elem_idx) {
            ctx.used_real = true;
            return Ok(Val::Scalar(f64::from(val)));
        }
    }
    if name == "U" {
        let src = if is_cell { ctx.loaded_cell_vectors } else { ctx.loaded_vert_vectors };
        if let Some(&v) = src.get(elem_idx) {
            ctx.used_real = true;
            return Ok(Val::Vector([f64::from(v[0]), f64::from(v[1]), f64::from(v[2])]));
        }
    }
    let (ux, uy, uz) = ctx.span.unit_coords(pos);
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
        "y" => Ok(Val::Scalar(pos[1])),
        "z" => Ok(Val::Scalar(pos[2])),
        other => Err(UnitError::Unknown(other.to_string())),
    }
}

fn eval_ast(
    ast: &Ast,
    pos: [f64; 3],
    elem_idx: usize,
    is_cell: bool,
    ctx: &mut EvalCtx<'_>,
) -> Result<Val, UnitError> {
    match ast {
        Ast::Number(v) => Ok(Val::Scalar(*v)),
        Ast::Var(name) => eval_var(name, pos, elem_idx, is_cell, ctx),
        Ast::Neg(a) => match eval_ast(a, pos, elem_idx, is_cell, ctx)? {
            Val::Scalar(v) => Ok(Val::Scalar(-v)),
            Val::Vector(v) => Ok(Val::Vector([-v[0], -v[1], -v[2]])),
        },
        Ast::Bin { op, a, b } => {
            let lv = eval_ast(a, pos, elem_idx, is_cell, ctx)?;
            let rv = eval_ast(b, pos, elem_idx, is_cell, ctx)?;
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
                let a = eval_ast(&args[0], pos, elem_idx, is_cell, ctx)?.into_vector()?;
                let b = eval_ast(&args[1], pos, elem_idx, is_cell, ctx)?.into_vector()?;
                Ok(Val::Scalar(a[0] * b[0] + a[1] * b[1] + a[2] * b[2]))
            }
            "mag" => {
                let v = eval_ast(&args[0], pos, elem_idx, is_cell, ctx)?.into_vector()?;
                Ok(Val::Scalar((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()))
            }
            "sqrt" => Ok(Val::Scalar(
                eval_ast(&args[0], pos, elem_idx, is_cell, ctx)?.into_scalar()?.sqrt(),
            )),
            "abs" => Ok(Val::Scalar(
                eval_ast(&args[0], pos, elem_idx, is_cell, ctx)?.into_scalar()?.abs(),
            )),
            "ln" => Ok(Val::Scalar(
                eval_ast(&args[0], pos, elem_idx, is_cell, ctx)?.into_scalar()?.ln(),
            )),
            "exp" => Ok(Val::Scalar(
                eval_ast(&args[0], pos, elem_idx, is_cell, ctx)?.into_scalar()?.exp(),
            )),
            "sin" => Ok(Val::Scalar(
                eval_ast(&args[0], pos, elem_idx, is_cell, ctx)?.into_scalar()?.sin(),
            )),
            "cos" => Ok(Val::Scalar(
                eval_ast(&args[0], pos, elem_idx, is_cell, ctx)?.into_scalar()?.cos(),
            )),
            "min" => {
                let a = eval_ast(&args[0], pos, elem_idx, is_cell, ctx)?.into_scalar()?;
                let b = eval_ast(&args[1], pos, elem_idx, is_cell, ctx)?.into_scalar()?;
                Ok(Val::Scalar(a.min(b)))
            }
            "max" => {
                let a = eval_ast(&args[0], pos, elem_idx, is_cell, ctx)?.into_scalar()?;
                let b = eval_ast(&args[1], pos, elem_idx, is_cell, ctx)?.into_scalar()?;
                Ok(Val::Scalar(a.max(b)))
            }
            other => Err(UnitError::Function(other.to_string())),
        },
    }
}

fn avg_cell_scalars_to_verts(indices: &[u32], n_verts: usize, cell_scalars: &[f32]) -> Vec<f32> {
    let mut sums = vec![0.0_f64; n_verts];
    let mut counts = vec![0u32; n_verts];
    for (ti, tri) in indices.chunks_exact(3).enumerate() {
        let Some(&val) = cell_scalars.get(ti) else { break };
        if !val.is_finite() {
            continue;
        }
        for &vi_u32 in tri {
            let vi = vi_u32 as usize;
            if let (Some(s), Some(c)) = (sums.get_mut(vi), counts.get_mut(vi)) {
                *s += f64::from(val);
                *c += 1;
            }
        }
    }
    (0..n_verts)
        .map(|i| if counts[i] > 0 { (sums[i] / f64::from(counts[i])) as f32 } else { 0.0_f32 })
        .collect()
}

fn avg_cell_vectors_to_verts(indices: &[u32], n_verts: usize, cell_vectors: &[[f32; 3]]) -> Vec<[f32; 3]> {
    let mut sums = vec![[0.0_f64; 3]; n_verts];
    let mut counts = vec![0u32; n_verts];
    for (ti, tri) in indices.chunks_exact(3).enumerate() {
        let Some(&v) = cell_vectors.get(ti) else { break };
        if !v[0].is_finite() || !v[1].is_finite() || !v[2].is_finite() {
            continue;
        }
        for &vi_u32 in tri {
            let vi = vi_u32 as usize;
            if let (Some(s), Some(c)) = (sums.get_mut(vi), counts.get_mut(vi)) {
                s[0] += f64::from(v[0]);
                s[1] += f64::from(v[1]);
                s[2] += f64::from(v[2]);
                *c += 1;
            }
        }
    }
    (0..n_verts)
        .map(|i| {
            if counts[i] > 0 {
                let inv = 1.0_f64 / f64::from(counts[i]);
                [(sums[i][0] * inv) as f32, (sums[i][1] * inv) as f32, (sums[i][2] * inv) as f32]
            } else {
                [0.0_f32; 3]
            }
        })
        .collect()
}

/// Validates `src` via [`check_expression`] before allocating output buffers,
/// sampling real loaded cell scalars/vectors when names and lengths match `surf`.
/// Returns `(typed, vert_scalars, cell_scalars, used_real_data)`.
pub fn evaluate_derived_field_with_loaded(
    src: &str,
    surf: &crate::io::SurfaceRenderData,
    loaded_name: &str,
    loaded_cell_scalars: &[f32],
    loaded_cell_vectors: &[[f32; 3]],
) -> Result<(Typed, Vec<f32>, Vec<f32>, bool), UnitError> {
    let reg = UnitRegistry::default();
    let typed = check_expression(src, &reg)?;
    let ast = Parser::new(strip_assignment(src))?.parse()?;
    let span = DomainSpan::from_aabb(surf.aabb_min, surf.aabb_max);
    let n_verts = surf.positions_f64.len();
    let tri_count = surf.indices.len() / 3;

    let use_real_s = !loaded_name.is_empty() && tri_count > 0 && loaded_cell_scalars.len() == tri_count;
    let use_real_v = tri_count > 0 && loaded_cell_vectors.len() == tri_count;
    let vert_avg_s = if use_real_s {
        avg_cell_scalars_to_verts(&surf.indices, n_verts, loaded_cell_scalars)
    } else {
        Vec::new()
    };
    let vert_avg_v = if use_real_v {
        avg_cell_vectors_to_verts(&surf.indices, n_verts, loaded_cell_vectors)
    } else {
        Vec::new()
    };

    let mut ctx = EvalCtx {
        span,
        loaded_name,
        loaded_cell_scalars: if use_real_s { loaded_cell_scalars } else { &[] },
        loaded_vert_scalars: &vert_avg_s,
        loaded_cell_vectors: if use_real_v { loaded_cell_vectors } else { &[] },
        loaded_vert_vectors: &vert_avg_v,
        used_real: false,
    };

    let mut vert_scalars = Vec::with_capacity(n_verts);
    for (vi, &pos) in surf.positions_f64.iter().enumerate() {
        vert_scalars.push(eval_ast(&ast, pos, vi, false, &mut ctx)?.into_scalar()? as f32);
    }

    let mut cell_scalars = Vec::with_capacity(tri_count);
    for (ti, tri) in surf.indices.chunks_exact(3).enumerate() {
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
        cell_scalars.push(eval_ast(&ast, centroid, ti, true, &mut ctx)?.into_scalar()? as f32);
    }

    Ok((typed, vert_scalars, cell_scalars, ctx.used_real))
}

/// Validates `src` via [`check_expression`] before allocating output buffers,
/// then evaluates the expression on every vertex and triangle centroid of `surf`.
pub fn evaluate_derived_field(
    src: &str,
    surf: &crate::io::SurfaceRenderData,
) -> Result<(Typed, Vec<f32>, Vec<f32>), UnitError> {
    let (typed, vert, cell, _used_real) =
        evaluate_derived_field_with_loaded(src, surf, "", &[], &[])?;
    Ok((typed, vert, cell))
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

    #[test]
    fn precedence_dimensional_exponent_vector_add_and_functions() {
        let reg = UnitRegistry::default();
        let surf = crate::io::build_demo_turbine_blade();

        let (_, _, neg_pow) = evaluate_derived_field("-2^2", &surf).unwrap();
        assert!((neg_pow[0] - (-4.0_f32)).abs() < 1e-6);

        let (_, _, neg_exp) = evaluate_derived_field("2^-3", &surf).unwrap();
        assert!((neg_exp[0] - 0.125_f32).abs() < 1e-6);

        let (_, _, right_assoc) = evaluate_derived_field("2^3^2", &surf).unwrap();
        assert!((right_assoc[0] - 512.0_f32).abs() < 1e-4);

        let dim_exp_err = check_expression("2^T", &reg).unwrap_err();
        assert!(matches!(dim_exp_err, UnitError::Mismatch { op: "raise", .. }));
        assert!(dim_exp_err.to_string().contains("dimensionless"));

        assert!(matches!(check_expression("U + 3", &reg), Err(UnitError::Shape(_))));
        assert!(matches!(check_expression("3 + U", &reg), Err(UnitError::Shape(_))));
        assert!(matches!(check_expression("U - 3", &reg), Err(UnitError::Shape(_))));

        let (_, _, trig) = evaluate_derived_field("ln(exp(1.0)) + cos(0.0) + sin(0.0)", &surf).unwrap();
        assert!((trig[0] - 2.0_f32).abs() < 1e-5);
        assert!(check_expression("sin(T)", &reg).is_err());
        assert!(check_expression("y + z", &reg).is_ok());
    }

    #[test]
    fn evaluate_derived_field_with_loaded_samples_real_temperature() {
        let surf = crate::io::build_demo_turbine_blade();
        let tri_count = surf.indices.len() / 3;
        let real_t: Vec<f32> = (0..tri_count).map(|i| 500.0_f32 + (i % 10) as f32).collect();

        let (typed, vert, cell, used_real) =
            evaluate_derived_field_with_loaded("T * 2.0", &surf, "t", &real_t, &[]).unwrap();
        assert!(used_real);
        assert_eq!(typed.quantity(), "Temperature");
        assert_eq!(cell.len(), tri_count);
        assert!((cell[0] - 1000.0_f32).abs() < 1e-4);
        assert!((cell[1] - 1002.0_f32).abs() < 1e-4);
        assert!(vert.iter().all(|&v| v.is_finite() && v >= 999.0_f32 && v <= 1019.0_f32));

        let (_, _, _, used_real_p) =
            evaluate_derived_field_with_loaded("p", &surf, "T", &real_t, &[]).unwrap();
        assert!(!used_real_p);
    }
}
