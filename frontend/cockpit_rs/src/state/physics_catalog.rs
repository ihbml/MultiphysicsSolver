//! Built-in Ansys-inspired 17-module physics catalog and block default hydration helpers.

use std::collections::BTreeMap;

use serde_json::{json, Value};

use crate::ipc::{ModuleSchema, ParameterSchema, VisibleIf};
use crate::state::{ActivePhysicsBlock, ParamValue};

#[derive(Clone)]
pub(super) struct Ctx<'a> { tab: &'a str, group: &'a str, vis: Option<VisibleIf> }

impl<'a> Ctx<'a> {
    pub(super) fn new(tab: &'a str, group: &'a str) -> Self { Self { tab, group, vis: None } }
    pub(super) fn vis(tab: &'a str, group: &'a str, vis: VisibleIf) -> Self { Self { tab, group, vis: Some(vis) } }
}

pub(super) fn vis_var_in(items: &[&str]) -> VisibleIf {
    VisibleIf { variant_in: items.iter().map(|s| (*s).into()).collect(), ..Default::default() }
}

pub(super) fn vis_var_not(items: &[&str]) -> VisibleIf {
    VisibleIf { variant_not_in: items.iter().map(|s| (*s).into()).collect(), ..Default::default() }
}

pub(super) fn vis_param_in(key: &str, vals: &[&str]) -> VisibleIf {
    let mut param_in = BTreeMap::new();
    param_in.insert(key.into(), vals.iter().map(|s| (*s).into()).collect());
    VisibleIf { param_in, ..Default::default() }
}

pub(super) fn vis_bool(key: &str) -> VisibleIf {
    VisibleIf { param_bool_true: vec![key.into()], ..Default::default() }
}

pub(super) fn vis_var_not_bool(not_vars: &[&str], bool_key: &str) -> VisibleIf {
    VisibleIf {
        variant_not_in: not_vars.iter().map(|s| (*s).into()).collect(),
        param_bool_true: vec![bool_key.into()],
        ..Default::default()
    }
}

#[allow(clippy::too_many_arguments)]
fn ins(
    m: &mut BTreeMap<String, ParameterSchema>,
    c: &Ctx<'_>,
    k: &str,
    ty: &str,
    label: &str,
    desc: &str,
    default: Value,
    bounds: Option<(f64, f64, &str)>,
    options: &[&str],
) {
    let (min, max, unit) = match bounds {
        Some((lo, hi, u)) => (Some(lo), Some(hi), Some(u.into())),
        None => (None, None, None),
    };
    m.insert(k.into(), ParameterSchema {
        param_type: ty.into(),
        label: label.into(),
        description: desc.into(),
        default,
        min,
        max,
        unit_si: unit.clone(),
        display_unit_default: unit,
        options: options.iter().map(|s| (*s).into()).collect(),
        visible_if: c.vis.clone(),
        group: Some(c.group.into()),
        tab: Some(c.tab.into()),
        support_status: None,
    });
}

#[allow(clippy::too_many_arguments)]
pub(super) fn pf(m: &mut BTreeMap<String, ParameterSchema>, c: &Ctx<'_>, k: &str, l: &str, d: &str, def: f64, lo: f64, hi: f64, u: &str) {
    ins(m, c, k, "float", l, d, json!(def), Some((lo, hi, u)), &[]);
}

#[allow(clippy::too_many_arguments)]
pub(super) fn pi(m: &mut BTreeMap<String, ParameterSchema>, c: &Ctx<'_>, k: &str, l: &str, d: &str, def: i64, lo: f64, hi: f64, u: &str) {
    ins(m, c, k, "int", l, d, json!(def), Some((lo, hi, u)), &[]);
}

pub(super) fn pb(m: &mut BTreeMap<String, ParameterSchema>, c: &Ctx<'_>, k: &str, l: &str, d: &str, def: bool) {
    ins(m, c, k, "bool", l, d, json!(def), None, &[]);
}

pub(super) fn ps(m: &mut BTreeMap<String, ParameterSchema>, c: &Ctx<'_>, k: &str, l: &str, d: &str, opts: &[&str], def: &str) {
    ins(m, c, k, "select", l, d, json!(def), None, opts);
}

pub(super) fn pt(m: &mut BTreeMap<String, ParameterSchema>, c: &Ctx<'_>, k: &str, l: &str, d: &str, def: &str) {
    ins(m, c, k, "text", l, d, json!(def), None, &[]);
}

#[allow(clippy::too_many_arguments)]
pub(super) fn mk(id: &str, name: &str, cat: &str, desc: &str, vars: &[&str], def: &str, req: &[&str], parameters: BTreeMap<String, ParameterSchema>) -> ModuleSchema {
    ModuleSchema {
        module_id: id.into(),
        display_name: name.into(),
        ui_category: cat.into(),
        description: desc.into(),
        variants: vars.iter().map(|s| (*s).into()).collect(),
        default_variant: def.into(),
        requires_modules: req.iter().map(|s| (*s).into()).collect(),
        parameters,
        support_status: None,
    }
}

fn param_default_value(p: &ParameterSchema) -> ParamValue {
    match p.param_type.as_str() {
        "float" | "int" => ParamValue::Float(p.default.as_f64().unwrap_or(0.0)),
        "bool" => ParamValue::Bool(p.default.as_bool().unwrap_or(false)),
        _ => ParamValue::Text(
            p.default.as_str().map(ToOwned::to_owned).unwrap_or_else(|| p.options.first().cloned().unwrap_or_default()),
        ),
    }
}

/// Inserts missing parameter defaults from the matching catalog schema without overwriting user values.
pub fn hydrate_block_defaults(block: &mut ActivePhysicsBlock) {
    let Some(schema) = build_fallback_schemas().into_iter().find(|s| s.module_id == block.module_id) else { return };
    if block.variant.is_empty() { block.variant = schema.default_variant; }
    for (k, p) in &schema.parameters {
        block.values.entry(k.clone()).or_insert_with(|| param_default_value(p));
    }
}

/// Restores `variant` and all parameter values of `block` to catalog defaults.
pub fn reset_block_defaults(block: &mut ActivePhysicsBlock) {
    let Some(schema) = build_fallback_schemas().into_iter().find(|s| s.module_id == block.module_id) else { return };
    block.variant = schema.default_variant;
    block.values.clear();
    for (k, p) in &schema.parameters {
        block.values.insert(k.clone(), param_default_value(p));
    }
}

/// Restores only parameters belonging to `tab_name` back to catalog defaults without changing other tabs or `variant`.
pub fn reset_block_tab_defaults(block: &mut ActivePhysicsBlock, tab_name: &str) {
    let Some(schema) = build_fallback_schemas().into_iter().find(|s| s.module_id == block.module_id) else { return };
    for (k, p) in &schema.parameters {
        if p.tab.as_deref().unwrap_or("Model & Options") == tab_name {
            block.values.insert(k.clone(), param_default_value(p));
        }
    }
}

fn viscous_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let turb = ["Inviscid", "Laminar"];
    let c_in = Ctx::vis("Model & Options", "Inlet Turbulence", vis_var_not(&turb));
    pf(&mut p, &c_in, "turbulence_intensity_pct", "Turbulence Intensity", "Inlet turbulence intensity I.", 5.0, 0.01, 50.0, "%");
    pf(&mut p, &c_in, "turbulent_length_scale_m", "Turbulent Length Scale", "Characteristic eddy length scale at inlet.", 0.01, 1e-6, 100.0, "m");

    let c_nw = Ctx::vis("Model & Options", "Near-Wall & Options", vis_var_not(&turb));
    let c_vw = Ctx::vis("Model & Options", "Near-Wall & Options", vis_var_not(&["Inviscid"]));
    pf(&mut p, &c_nw, "target_y_plus", "Target y+", "Target dimensionless wall distance for BL sizing.", 0.9, 0.05, 300.0, "-");
    ps(&mut p, &c_nw, "near_wall_treatment", "Near-Wall Treatment", "Wall function or low-Re resolution strategy.", &["correlation", "lowRe_yPlus1", "enhancedWallTreatment", "standardWallFn", "scalableWallFn"], "correlation");
    pb(&mut p, &c_nw, "low_re_corrections", "Low-Re Corrections", "Enable damping functions for low-Re boundary layers.", false);
    pb(&mut p, &c_vw, "viscous_work", "Viscous Heating", "Include viscous dissipation term in energy equation.", false);
    ps(&mut p, &c_nw, "transition_model", "Transition Model", "Boundary-layer transition formulation.", &["none", "gamma-ReTheta", "intermittency"], "none");

    let c_co = Ctx::vis("Model & Options", "Corrections", vis_var_not(&turb));
    let c_cc = Ctx::vis("Model & Options", "Corrections", vis_var_not_bool(&turb, "curvature_correction"));
    let c_cf = Ctx::vis("Model & Options", "Corrections", vis_var_not_bool(&turb, "corner_flow_correction"));
    pb(&mut p, &c_co, "curvature_correction", "Curvature Correction", "Streamline curvature and rotation sensitizer.", true);
    pf(&mut p, &c_cc, "ccurv", "Ccurv Factor", "Empirical multiplier for curvature correction.", 1.0, 0.0, 10.0, "-");
    pb(&mut p, &c_co, "corner_flow_correction", "Corner Flow Correction", "Anisotropic correction for secondary corner vortices.", true);
    pf(&mut p, &c_cf, "ccorner", "Ccorner Factor", "Empirical multiplier for corner flow correction.", 1.0, 0.0, 10.0, "-");
    pb(&mut p, &c_co, "production_kato_launder", "Production Kato-Launder", "Suppress stagnation TKE spike via strain-vorticity product.", true);
    pb(&mut p, &c_co, "production_limiter", "Production Limiter", "Clip excessive TKE production near stagnation zones.", true);

    let kw_vars = ["k-omega SST", "SST k-omega", "k-omega Standard", "k-omega GEKO", "k-omega BSL", "Transition SST (4 eqn)"];
    let c_k = Ctx::vis("Model Constants", "k-omega SST Constants", vis_var_in(&kw_vars));
    pf(&mut p, &c_k, "alpha_star_inf", "Alpha*_inf", "High-Re damping coefficient alpha*_inf.", 1.0, 0.01, 5.0, "-");
    pf(&mut p, &c_k, "alpha_inf", "Alpha_inf", "Asymptotic omega-production coefficient alpha_inf.", 0.52, 0.01, 5.0, "-");
    pf(&mut p, &c_k, "beta_star_inf", "Beta*_inf", "High-Re TKE dissipation constant beta*_inf.", 0.09, 0.001, 1.0, "-");
    pf(&mut p, &c_k, "a1", "a1 (SST Limiter)", "Bradshaw stress-limiter structure parameter a1.", 0.31, 0.01, 2.0, "-");
    pf(&mut p, &c_k, "beta_i_inner", "Beta_i (Inner)", "Inner blending dissipation constant beta_i,1.", 0.075, 0.001, 1.0, "-");
    pf(&mut p, &c_k, "beta_i_outer", "Beta_i (Outer)", "Outer blending dissipation constant beta_i,2.", 0.0828, 0.001, 1.0, "-");
    pf(&mut p, &c_k, "tke_inner_prandtl", "TKE (Inner) Prandtl #", "Inner turbulent Prandtl number sigma_k1.", 1.176, 0.1, 10.0, "-");
    pf(&mut p, &c_k, "tke_outer_prandtl", "TKE (Outer) Prandtl #", "Outer turbulent Prandtl number sigma_k2.", 1.0, 0.1, 10.0, "-");
    pf(&mut p, &c_k, "sdr_inner_prandtl", "SDR (Inner) Prandtl #", "Inner turbulent Prandtl number sigma_w1.", 2.0, 0.1, 10.0, "-");
    pf(&mut p, &c_k, "sdr_outer_prandtl", "SDR (Outer) Prandtl #", "Outer turbulent Prandtl number sigma_w2.", 1.168, 0.1, 10.0, "-");
    pf(&mut p, &c_k, "energy_prandtl", "Energy Prandtl #", "Turbulent Prandtl number Pr_t for energy transport.", 0.85, 0.1, 5.0, "-");
    pf(&mut p, &c_k, "wall_prandtl", "Wall Prandtl #", "Wall-adjacent turbulent Prandtl number.", 0.85, 0.1, 5.0, "-");
    pf(&mut p, &c_k, "prod_limiter_clip", "Production Limiter Clip Factor", "Multiplier clipping Pk <= C_lim * epsilon.", 10.0, 1.0, 100.0, "-");

    let c_ke = Ctx::vis("Model Constants", "k-epsilon Constants", vis_var_in(&["k-epsilon (2 eqn)"]));
    ps(&mut p, &c_ke, "ke_variant", "k-epsilon Sub-Model", "Two-equation k-epsilon closure formulation.", &["Standard", "RNG", "Realizable"], "Standard");
    pf(&mut p, &c_ke, "c_mu", "C_mu", "Eddy-viscosity proportionality constant C_mu.", 0.09, 0.01, 0.5, "-");
    pf(&mut p, &c_ke, "c1_epsilon", "C1-epsilon", "Epsilon production coefficient C1e.", 1.44, 0.5, 3.0, "-");
    pf(&mut p, &c_ke, "c2_epsilon", "C2-epsilon", "Epsilon destruction coefficient C2e.", 1.92, 0.5, 4.0, "-");
    pf(&mut p, &c_ke, "sigma_k_eps", "TKE Prandtl # (sigma_k)", "Turbulent Prandtl number for k.", 1.0, 0.1, 5.0, "-");
    pf(&mut p, &c_ke, "sigma_eps", "Epsilon Prandtl # (sigma_eps)", "Turbulent Prandtl number for epsilon.", 1.3, 0.1, 5.0, "-");

    let c_sa = Ctx::vis("Model Constants", "Spalart-Allmaras Constants", vis_var_in(&["Spalart-Allmaras (1 eqn)"]));
    pf(&mut p, &c_sa, "sa_cb1", "C_b1", "SA production constant Cb1.", 0.1355, 0.01, 1.0, "-");
    pf(&mut p, &c_sa, "sa_cb2", "C_b2", "SA cross-diffusion constant Cb2.", 0.622, 0.05, 2.0, "-");
    pf(&mut p, &c_sa, "sa_cv1", "C_v1", "SA viscous damping constant Cv1.", 7.1, 1.0, 20.0, "-");
    pf(&mut p, &c_sa, "sa_sigma", "Sigma", "SA turbulent Prandtl number.", 0.6667, 0.1, 5.0, "-");
    pf(&mut p, &c_sa, "sa_cw2", "C_w2", "SA wall-destruction constant Cw2.", 0.3, 0.05, 2.0, "-");
    pf(&mut p, &c_sa, "sa_cw3", "C_w3", "SA wall-destruction exponent constant Cw3.", 2.0, 0.5, 10.0, "-");

    let c_tr = Ctx::vis("Model Constants", "Transition Constants", vis_var_in(&["Transition SST (4 eqn)", "Transition k-kl-omega (3 eqn)"]));
    pf(&mut p, &c_tr, "trans_ca1", "C_a1", "Intermittency production constant Ca1.", 2.0, 0.1, 10.0, "-");
    pf(&mut p, &c_tr, "trans_ce1", "C_e1", "Intermittency destruction constant Ce1.", 1.0, 0.1, 10.0, "-");
    pf(&mut p, &c_tr, "trans_ca2", "C_a2", "Transition relaminarization constant Ca2.", 0.06, 0.001, 1.0, "-");
    pf(&mut p, &c_tr, "trans_ce2", "C_e2", "Transition damping constant Ce2.", 50.0, 1.0, 200.0, "-");
    pf(&mut p, &c_tr, "trans_sigma_f", "Sigma_f", "Intermittency turbulent Prandtl number.", 1.0, 0.1, 10.0, "-");
    pf(&mut p, &c_tr, "trans_sigma_theta", "Sigma_theta_t", "Momentum-thickness Re_theta_t Prandtl number.", 2.0, 0.1, 10.0, "-");

    let c_les = Ctx::vis("Model Constants", "LES / DES Constants", vis_var_in(&["LES (WALE)", "DES / IDDES", "SAS"]));
    ps(&mut p, &c_les, "les_subgrid_model", "Subgrid-Scale Model", "LES subgrid eddy-viscosity closure.", &["WALE", "Smagorinsky", "Dynamic-kEqn"], "WALE");
    pf(&mut p, &c_les, "les_cw", "C_w (WALE)", "WALE subgrid-scale constant Cw.", 0.325, 0.05, 1.0, "-");
    pf(&mut p, &c_les, "les_cs", "C_s (Smagorinsky)", "Smagorinsky subgrid-scale constant Cs.", 0.1, 0.01, 0.5, "-");
    pf(&mut p, &c_les, "des_cdes", "C_DES", "DES/IDDES length-scale shielding constant.", 0.65, 0.1, 2.0, "-");

    mk(
        "Viscous", "Viscous & Turbulence", "flow_turbulence",
        "Momentum viscosity, RANS/SRS/LES turbulence closures, near-wall treatment, and model constants.",
        &[
            "Inviscid", "Laminar", "Spalart-Allmaras (1 eqn)", "k-epsilon (2 eqn)",
            "k-omega SST", "k-omega Standard", "k-omega GEKO", "k-omega BSL",
            "Transition k-kl-omega (3 eqn)", "Transition SST (4 eqn)",
            "Reynolds Stress (7 eqn)", "SAS", "DES / IDDES", "LES (WALE)",
        ],
        "k-omega SST", &[], p,
    )
}

fn energy_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c_bc = Ctx::new("Thermal Wall BC", "Boundary Formulation");
    ps(&mut p, &c_bc, "thermal_bc_mode", "Thermal Wall Condition", "Heat-transfer formulation on thermal walls.", &["Heat Flux", "Temperature", "Convective Heat Transfer", "Radiation", "Mixed", "Coupled (CHT)", "System Coupling"], "Coupled (CHT)");
    pf(&mut p, &Ctx::vis("Thermal Wall BC", "Boundary Formulation", vis_param_in("thermal_bc_mode", &["Heat Flux"])), "heat_flux_w_m2", "Heat Flux", "Prescribed wall-normal heat flux.", 0.0, -1e9, 1e9, "W/m²");
    pf(&mut p, &Ctx::vis("Thermal Wall BC", "Boundary Formulation", vis_param_in("thermal_bc_mode", &["Temperature"])), "wall_temp_k", "Wall Temperature", "Prescribed isothermal wall temperature.", 1180.0, 1.0, 6000.0, "K");
    let c_cv = Ctx::vis("Thermal Wall BC", "Boundary Formulation", vis_param_in("thermal_bc_mode", &["Convective Heat Transfer", "Mixed"]));
    pf(&mut p, &c_cv, "h_conv_w_m2k", "Heat Transfer Coeff", "External convective heat transfer coefficient.", 120.0, 0.0, 1e6, "W/(m²·K)");
    pf(&mut p, &c_cv, "t_free_stream_k", "Free-Stream Temp", "Bulk ambient temperature T_inf.", 300.0, 1.0, 6000.0, "K");
    let c_rd = Ctx::vis("Thermal Wall BC", "Boundary Formulation", vis_param_in("thermal_bc_mode", &["Radiation", "Mixed"]));
    pf(&mut p, &c_rd, "ext_emissivity", "External Emissivity", "Surface emissivity to external enclosure.", 0.85, 0.0, 1.0, "-");
    pf(&mut p, &c_rd, "t_ext_rad_k", "External Rad Temp", "Far-field radiation sink temperature.", 300.0, 1.0, 6000.0, "K");
    pf(&mut p, &Ctx::vis("Thermal Wall BC", "Boundary Formulation", vis_param_in("thermal_bc_mode", &["Coupled (CHT)", "System Coupling"])), "r_contact_m2kw", "Contact Resistance", "Interfacial thermal contact resistance.", 1.2e-4, 0.0, 10.0, "m²·K/W");

    let c_sb = Ctx::new("Shell Conduction", "Thin Wall Shell Layers");
    let c_sh = Ctx::vis("Shell Conduction", "Thin Wall Shell Layers", vis_bool("shell_conduction_enabled"));
    pb(&mut p, &c_sb, "shell_conduction_enabled", "Enable Shell Conduction", "Resolve planar conduction inside thin walls.", false);
    pf(&mut p, &c_sh, "shell_thickness_m", "Shell Thickness", "Physical thickness of the thin shell layer.", 0.002, 1e-6, 1.0, "m");
    pi(&mut p, &c_sh, "shell_layers", "Shell Layers", "Virtual through-thickness shell layers.", 1, 1.0, 20.0, "-");
    pf(&mut p, &c_sh, "shell_k_wm_k", "Shell Conductivity k", "Isotropic shell thermal conductivity.", 16.3, 1e-4, 5000.0, "W/(m·K)");
    pf(&mut p, &c_sb, "internal_heat_gen_w_m3", "Heat Generation Rate", "Volumetric internal heat source.", 0.0, -1e12, 1e12, "W/m³");

    let c_mb = Ctx::new("Solidification", "Solidification & Melting");
    let c_sm = Ctx::vis("Solidification", "Solidification & Melting", vis_bool("solidification_enabled"));
    pb(&mut p, &c_mb, "solidification_enabled", "Enable Solidification/Melting", "Activate enthalpy-porosity phase-change tracking.", false);
    ps(&mut p, &c_sm, "segregation_rule", "Micro-Segregation Rule", "Solute redistribution rule between liquidus/solidus.", &["Lever Rule", "Scheil Rule"], "Lever Rule");
    pb(&mut p, &c_sm, "back_diffusion", "Back-Diffusion", "Solid-state solute back-diffusion correction.", false);
    pf(&mut p, &c_sm, "mushy_zone_const", "Mushy Zone Constant", "Darcy damping constant A_mush.", 100000.0, 1.0, 1e9, "kg/(m³·s)");
    pb(&mut p, &c_sm, "include_pull_velocities", "Include Pull Velocities", "Account for casting pull velocity.", false);

    let c_tp = Ctx::new("Thermophysics & Sources", "Thermophysical Laws & Reference");
    ps(&mut p, &c_tp, "eos_model", "Equation of State", "Density-pressure-temperature state relation.", &["Perfect Gas", "Incompressible Ideal Gas", "Boussinesq", "Peng-Robinson"], "Perfect Gas");
    ps(&mut p, &c_tp, "cp_model", "Specific Heat Cp Model", "Specific heat temperature-dependence law.", &["Constant", "JANAF Polynomial", "Piecewise-Linear"], "Constant");
    ps(&mut p, &c_tp, "k_model", "Conductivity k Model", "Thermal conductivity transport law.", &["Constant", "Sutherland", "Kinetic Theory"], "Constant");
    pf(&mut p, &c_tp, "t_ref_k", "Reference Temperature", "Reference state temperature for enthalpy/buoyancy.", 298.15, 1.0, 6000.0, "K");
    pf(&mut p, &c_tp, "p_operating_pa", "Operating Pressure", "Reference thermodynamic pressure.", 101325.0, 0.0, 1e9, "Pa");

    let c_src = Ctx::new("Thermophysics & Sources", "Source Terms & Buoyancy");
    pb(&mut p, &c_src, "buoyancy_enabled", "Enable Buoyancy", "Include gravitational buoyancy body force.", false);
    pf(&mut p, &Ctx::vis("Thermophysics & Sources", "Source Terms & Buoyancy", vis_bool("buoyancy_enabled")), "gravity_y_ms2", "Gravity Y", "Vertical gravitational acceleration component.", -9.81, -1000.0, 1000.0, "m/s²");
    pb(&mut p, &c_src, "viscous_dissipation", "Viscous Dissipation", "Include viscous heating term in energy balance.", false);
    pb(&mut p, &c_src, "pressure_work", "Pressure Work (dp/dt)", "Include compressible pressure-work term.", false);
    pf(&mut p, &c_src, "volumetric_heat_source_w_m3", "Volumetric Heat Source", "Uniform volumetric energy source term.", 0.0, -1e12, 1e12, "W/m³");

    mk(
        "Energy", "Multi-Region CHT · Energy", "thermal",
        "Energy transport, CHT wall BCs, shell conduction, solidification, and thermophysics/sources.",
        &["sensibleEnthalpy", "sensibleInternalEnergy", "totalEnthalpy"],
        "sensibleEnthalpy", &[], p,
    )
}

fn numerics_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let cd = Ctx::new("Discretization", "Spatial & Temporal Schemes");
    ps(&mut p, &cd, "grad_scheme", "Gradient Scheme", "Discrete cell-centered gradient reconstruction.", &["Gauss linear", "leastSquares", "cellLimited Gauss linear 1"], "Gauss linear");
    ps(&mut p, &cd, "div_u_scheme", "Momentum Convection", "Advection scheme for velocity transport.", &["Second Order Upwind", "MUSCL", "QUICK", "First Order Upwind"], "Second Order Upwind");
    ps(&mut p, &cd, "div_t_scheme", "Energy Convection", "Advection scheme for energy/temperature.", &["Second Order Upwind", "limitedLinear 1", "First Order Upwind"], "Second Order Upwind");
    ps(&mut p, &cd, "div_turb_scheme", "Turbulence Convection", "Advection scheme for turbulence scalars.", &["First Order Upwind", "Second Order Upwind"], "First Order Upwind");
    ps(&mut p, &cd, "pressure_interp", "Pressure Interpolation", "Face pressure reconstruction method.", &["Second Order", "PRESTO!", "Body Force Weighted"], "Second Order");
    pi(&mut p, &cd, "n_non_ortho_correctors", "Non-Ortho Correctors", "Explicit non-orthogonal diffusion correction loops.", 2, 0.0, 10.0, "-");
    ps(&mut p, &cd, "time_scheme", "Time Discretization", "Steady-state or implicit temporal integration.", &["steadyState", "Euler (BDF1)", "backward (BDF2)", "Crank-Nicolson"], "steadyState");

    let cr = Ctx::new("Relaxation & Tolerances", "Under-Relaxation Factors");
    pf(&mut p, &cr, "urf_p", "Pressure URF", "Under-relaxation factor for pressure correction.", 0.3, 0.01, 1.0, "-");
    pf(&mut p, &cr, "urf_u", "Momentum URF", "Under-relaxation factor for velocity equations.", 0.7, 0.01, 1.0, "-");
    pf(&mut p, &cr, "urf_t", "Energy URF", "Under-relaxation factor for energy equation.", 0.9, 0.01, 1.0, "-");
    pf(&mut p, &cr, "urf_k", "TKE (k) URF", "Under-relaxation factor for turbulent kinetic energy.", 0.7, 0.01, 1.0, "-");
    pf(&mut p, &cr, "urf_omega", "Omega / Eps URF", "Under-relaxation factor for dissipation rate.", 0.7, 0.01, 1.0, "-");
    pf(&mut p, &cr, "urf_rho", "Density URF", "Under-relaxation factor for compressible density.", 1.0, 0.01, 1.0, "-");

    let ct = Ctx::new("Relaxation & Tolerances", "Convergence Criteria");
    pf(&mut p, &ct, "tol_p", "Pressure Tolerance", "Linear solver residual target for pressure.", 1e-6, 1e-15, 1.0, "-");
    pf(&mut p, &ct, "tol_u", "Momentum Tolerance", "Linear solver residual target for velocity.", 1e-6, 1e-15, 1.0, "-");
    pf(&mut p, &ct, "tol_t", "Energy Tolerance", "Linear solver residual target for energy.", 1e-7, 1e-15, 1.0, "-");
    pi(&mut p, &ct, "max_inner_iters", "Max Inner Iterations", "Maximum linear/PIMPLE corrector iterations.", 50, 1.0, 1000.0, "-");

    mk(
        "Numerics", "Solver & Numerics", "solver",
        "Pressure-velocity coupling, discretization schemes, under-relaxation factors, and solver tolerances.",
        &["Coupled (JFNK/AMG)", "SIMPLE", "SIMPLEC", "PISO", "PIMPLE"],
        "Coupled (JFNK/AMG)", &[], p,
    )
}

/// Returns the complete built-in 17-module Ansys-inspired schema catalog.
pub fn build_fallback_schemas() -> Vec<ModuleSchema> {
    let mut schemas = vec![viscous_schema(), energy_schema(), numerics_schema()];
    schemas.extend(super::physics_catalog_ext::build_extended_schemas());
    schemas
}

#[cfg(test)]
mod tests {
    use super::*;

    fn float_val(b: &ActivePhysicsBlock, key: &str) -> f64 {
        match b.values.get(key) {
            Some(ParamValue::Float(v)) => *v,
            other => panic!("expected Float for {key}, got {other:?}"),
        }
    }

    fn bool_val(b: &ActivePhysicsBlock, key: &str) -> bool {
        match b.values.get(key) {
            Some(ParamValue::Bool(v)) => *v,
            other => panic!("expected Bool for {key}, got {other:?}"),
        }
    }

    fn text_val<'a>(b: &'a ActivePhysicsBlock, key: &str) -> &'a str {
        match b.values.get(key) {
            Some(ParamValue::Text(s)) => s.as_str(),
            other => panic!("expected Text for {key}, got {other:?}"),
        }
    }

    fn is_vis(sc: &ModuleSchema, key: &str, variant: &str, vals: &BTreeMap<String, ParamValue>) -> bool {
        let Some(vis) = &sc.parameters[key].visible_if else { return true };
        vis.matches_all(
            variant,
            |k| match vals.get(k) {
                Some(ParamValue::Text(s)) => Some(s.clone()),
                Some(ParamValue::Bool(b)) => Some(b.to_string()),
                Some(ParamValue::Float(f)) => Some(f.to_string()),
                None => None,
            },
            |k| matches!(vals.get(k), Some(ParamValue::Bool(true))),
        )
    }

    #[test]
    fn catalog_contains_all_17_modules() {
        let catalog = build_fallback_schemas();
        let ids: Vec<&str> = catalog.iter().map(|s| s.module_id.as_str()).collect();
        let expected = [
            "Viscous", "Energy", "Numerics", "Radiation", "Multiphase", "Species", "DPM", "Battery",
            "Acoustics", "EWF", "Porous", "Structural", "Potential", "VBM", "Fiber",
            "OperatingConditions", "MovingMesh",
        ];
        assert_eq!(catalog.len(), 17);
        for id in expected { assert!(ids.contains(&id), "missing module {id}"); }
    }

    #[test]
    fn viscous_sst_constants_match_ansys_defaults() {
        let sc = build_fallback_schemas().into_iter().find(|s| s.module_id == "Viscous").unwrap();
        let b = ActivePhysicsBlock::from_schema(&sc);
        assert_eq!(b.variant, "k-omega SST");
        let checks = [
            ("alpha_star_inf", 1.0), ("alpha_inf", 0.52), ("beta_star_inf", 0.09), ("a1", 0.31),
            ("beta_i_inner", 0.075), ("beta_i_outer", 0.0828), ("tke_inner_prandtl", 1.176),
            ("tke_outer_prandtl", 1.0), ("sdr_inner_prandtl", 2.0), ("sdr_outer_prandtl", 1.168),
            ("energy_prandtl", 0.85), ("wall_prandtl", 0.85), ("prod_limiter_clip", 10.0),
        ];
        for (k, exp) in checks { assert!((float_val(&b, k) - exp).abs() < 1e-12, "{k} mismatch"); }
    }

    #[test]
    fn viscous_model_specific_constants_switch_cleanly() {
        let sc = build_fallback_schemas().into_iter().find(|s| s.module_id == "Viscous").unwrap();
        let vals = ActivePhysicsBlock::from_schema(&sc).values;

        assert!(is_vis(&sc, "a1", "k-omega SST", &vals));
        assert!(is_vis(&sc, "a1", "SST k-omega", &vals));
        assert!(!is_vis(&sc, "c_mu", "k-omega SST", &vals));
        assert!(!is_vis(&sc, "sa_cb1", "k-omega SST", &vals));
        assert!(!is_vis(&sc, "trans_ca1", "k-omega SST", &vals));
        assert!(!is_vis(&sc, "les_cw", "k-omega SST", &vals));

        assert!(is_vis(&sc, "ke_variant", "k-epsilon (2 eqn)", &vals));
        assert!(is_vis(&sc, "c_mu", "k-epsilon (2 eqn)", &vals));
        assert!(!is_vis(&sc, "a1", "k-epsilon (2 eqn)", &vals));

        assert!(is_vis(&sc, "sa_cb1", "Spalart-Allmaras (1 eqn)", &vals));
        assert!(!is_vis(&sc, "c_mu", "Spalart-Allmaras (1 eqn)", &vals));

        assert!(is_vis(&sc, "a1", "Transition SST (4 eqn)", &vals));
        assert!(is_vis(&sc, "trans_ca1", "Transition SST (4 eqn)", &vals));
        assert!(is_vis(&sc, "trans_sigma_theta", "Transition k-kl-omega (3 eqn)", &vals));
        assert!(!is_vis(&sc, "a1", "Transition k-kl-omega (3 eqn)", &vals));

        for srs in ["LES (WALE)", "DES / IDDES", "SAS"] {
            assert!(is_vis(&sc, "les_subgrid_model", srs, &vals));
            assert!(is_vis(&sc, "les_cw", srs, &vals));
            assert!(is_vis(&sc, "des_cdes", srs, &vals));
            assert!(!is_vis(&sc, "a1", srs, &vals));
        }
    }

    #[test]
    fn energy_thermal_bc_and_shell_visibility() {
        let sc = build_fallback_schemas().into_iter().find(|s| s.module_id == "Energy").unwrap();
        let mut b = ActivePhysicsBlock::from_schema(&sc);
        b.values.insert("thermal_bc_mode".into(), ParamValue::Text("Heat Flux".into()));
        assert!(is_vis(&sc, "heat_flux_w_m2", &b.variant, &b.values));
        assert!(!is_vis(&sc, "wall_temp_k", &b.variant, &b.values));
        assert!(!is_vis(&sc, "r_contact_m2kw", &b.variant, &b.values));
        b.values.insert("thermal_bc_mode".into(), ParamValue::Text("Temperature".into()));
        assert!(!is_vis(&sc, "heat_flux_w_m2", &b.variant, &b.values));
        assert!(is_vis(&sc, "wall_temp_k", &b.variant, &b.values));
        b.values.insert("thermal_bc_mode".into(), ParamValue::Text("Mixed".into()));
        assert!(is_vis(&sc, "h_conv_w_m2k", &b.variant, &b.values));
        assert!(is_vis(&sc, "ext_emissivity", &b.variant, &b.values));
        assert!(!is_vis(&sc, "shell_thickness_m", &b.variant, &b.values));
        b.values.insert("shell_conduction_enabled".into(), ParamValue::Bool(true));
        assert!(is_vis(&sc, "shell_thickness_m", &b.variant, &b.values));
        assert!(is_vis(&sc, "shell_layers", &b.variant, &b.values));
        assert!(is_vis(&sc, "shell_k_wm_k", &b.variant, &b.values));
        assert!(!is_vis(&sc, "gravity_y_ms2", &b.variant, &b.values));
        b.values.insert("buoyancy_enabled".into(), ParamValue::Bool(true));
        assert!(is_vis(&sc, "gravity_y_ms2", &b.variant, &b.values));
    }

    #[test]
    fn hydrate_and_reset_block_defaults() {
        let mut vals = BTreeMap::new();
        vals.insert("turbulence_intensity_pct".into(), ParamValue::Float(12.5));
        let mut block = ActivePhysicsBlock {
            module_id: "Viscous".into(), display_name: "Viscous".into(), ui_category: "flow_turbulence".into(),
            variant: "k-epsilon (2 eqn)".into(), expanded: true, values: vals,
        };
        hydrate_block_defaults(&mut block);
        assert_eq!(block.variant, "k-epsilon (2 eqn)");
        assert!((float_val(&block, "turbulence_intensity_pct") - 12.5).abs() < 1e-12);
        assert!((float_val(&block, "beta_star_inf") - 0.09).abs() < 1e-12);
        assert!((float_val(&block, "c_mu") - 0.09).abs() < 1e-12);
        reset_block_defaults(&mut block);
        assert_eq!(block.variant, "k-omega SST");
        assert!((float_val(&block, "turbulence_intensity_pct") - 5.0).abs() < 1e-12);
        assert!((float_val(&block, "a1") - 0.31).abs() < 1e-12);
    }

    #[test]
    fn reset_block_tab_defaults_only_resets_target_tab() {
        let sc = build_fallback_schemas().into_iter().find(|s| s.module_id == "Energy").unwrap();
        let mut b = ActivePhysicsBlock::from_schema(&sc);
        b.variant = "totalEnthalpy".into();
        b.values.insert("thermal_bc_mode".into(), ParamValue::Text("Temperature".into()));
        b.values.insert("wall_temp_k".into(), ParamValue::Float(920.0));
        b.values.insert("shell_conduction_enabled".into(), ParamValue::Bool(true));
        b.values.insert("shell_thickness_m".into(), ParamValue::Float(0.015));
        b.values.insert("t_ref_k".into(), ParamValue::Float(350.0));

        reset_block_tab_defaults(&mut b, "Shell Conduction");
        assert_eq!(b.variant, "totalEnthalpy");
        assert!(!bool_val(&b, "shell_conduction_enabled"));
        assert!((float_val(&b, "shell_thickness_m") - 0.002).abs() < 1e-12);
        assert_eq!(text_val(&b, "thermal_bc_mode"), "Temperature");
        assert!((float_val(&b, "wall_temp_k") - 920.0).abs() < 1e-12);
        assert!((float_val(&b, "t_ref_k") - 350.0).abs() < 1e-12);

        let n_sc = build_fallback_schemas().into_iter().find(|s| s.module_id == "Numerics").unwrap();
        let mut nb = ActivePhysicsBlock::from_schema(&n_sc);
        nb.variant = "SIMPLE".into();
        nb.values.insert("grad_scheme".into(), ParamValue::Text("leastSquares".into()));
        nb.values.insert("urf_p".into(), ParamValue::Float(0.15));
        reset_block_tab_defaults(&mut nb, "Discretization");
        assert_eq!(nb.variant, "SIMPLE");
        assert_eq!(text_val(&nb, "grad_scheme"), "Gauss linear");
        assert!((float_val(&nb, "urf_p") - 0.15).abs() < 1e-12);
    }
}
