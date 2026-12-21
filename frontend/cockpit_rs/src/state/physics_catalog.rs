//! Built-in Ansys-inspired 14-module physics catalog and block default hydration helpers.

use std::collections::BTreeMap;

use serde_json::{json, Value};

use crate::ipc::{ModuleSchema, ParameterSchema, VisibleIf};
use crate::state::{ActivePhysicsBlock, ParamValue};

#[derive(Clone)]
struct Ctx<'a> { tab: &'a str, group: &'a str, vis: Option<VisibleIf> }

impl<'a> Ctx<'a> {
    fn new(tab: &'a str, group: &'a str) -> Self { Self { tab, group, vis: None } }
    fn vis(tab: &'a str, group: &'a str, vis: VisibleIf) -> Self { Self { tab, group, vis: Some(vis) } }
}

fn vis_var_not(items: &[&str]) -> VisibleIf {
    VisibleIf { variant_not_in: items.iter().map(|s| (*s).into()).collect(), ..Default::default() }
}

fn vis_param_in(key: &str, vals: &[&str]) -> VisibleIf {
    let mut param_in = BTreeMap::new();
    param_in.insert(key.into(), vals.iter().map(|s| (*s).into()).collect());
    VisibleIf { param_in, ..Default::default() }
}

fn vis_bool(key: &str) -> VisibleIf {
    VisibleIf { param_bool_true: vec![key.into()], ..Default::default() }
}

fn vis_var_not_bool(not_vars: &[&str], bool_key: &str) -> VisibleIf {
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
    });
}

#[allow(clippy::too_many_arguments)]
fn pf(m: &mut BTreeMap<String, ParameterSchema>, c: &Ctx<'_>, k: &str, l: &str, d: &str, def: f64, lo: f64, hi: f64, u: &str) {
    ins(m, c, k, "float", l, d, json!(def), Some((lo, hi, u)), &[]);
}

#[allow(clippy::too_many_arguments)]
fn pi(m: &mut BTreeMap<String, ParameterSchema>, c: &Ctx<'_>, k: &str, l: &str, d: &str, def: i64, lo: f64, hi: f64, u: &str) {
    ins(m, c, k, "int", l, d, json!(def), Some((lo, hi, u)), &[]);
}

fn pb(m: &mut BTreeMap<String, ParameterSchema>, c: &Ctx<'_>, k: &str, l: &str, d: &str, def: bool) {
    ins(m, c, k, "bool", l, d, json!(def), None, &[]);
}

fn ps(m: &mut BTreeMap<String, ParameterSchema>, c: &Ctx<'_>, k: &str, l: &str, d: &str, opts: &[&str], def: &str) {
    ins(m, c, k, "select", l, d, json!(def), None, opts);
}

fn pt(m: &mut BTreeMap<String, ParameterSchema>, c: &Ctx<'_>, k: &str, l: &str, d: &str, def: &str) {
    ins(m, c, k, "text", l, d, json!(def), None, &[]);
}

#[allow(clippy::too_many_arguments)]
fn mk(id: &str, name: &str, cat: &str, desc: &str, vars: &[&str], def: &str, req: &[&str], parameters: BTreeMap<String, ParameterSchema>) -> ModuleSchema {
    ModuleSchema {
        module_id: id.into(),
        display_name: name.into(),
        ui_category: cat.into(),
        description: desc.into(),
        variants: vars.iter().map(|s| (*s).into()).collect(),
        default_variant: def.into(),
        requires_modules: req.iter().map(|s| (*s).into()).collect(),
        parameters,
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

    let c_k = Ctx::vis("Model Constants", "k-omega SST Constants", vis_var_not(&turb));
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

    mk(
        "Viscous", "Viscous & Turbulence", "flow_turbulence",
        "Momentum viscosity, RANS/SRS/LES turbulence closures, near-wall treatment, and SST constants.",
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

    mk(
        "Energy", "Multi-Region CHT · Energy", "thermal",
        "Energy transport, conjugate heat transfer wall BCs, shell conduction, and solidification/melting.",
        &["sensibleEnthalpy", "sensibleInternalEnergy", "totalEnthalpy"],
        "sensibleEnthalpy", &[], p,
    )
}

fn radiation_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::vis("Model & Options", "Radiation Model", vis_var_not(&["Off"]));
    pi(&mut p, &c, "n_theta", "Theta Divisions", "Polar angular discretization divisions.", 4, 1.0, 32.0, "-");
    pi(&mut p, &c, "n_phi", "Phi Divisions", "Azimuthal angular discretization divisions.", 4, 1.0, 32.0, "-");
    pf(&mut p, &c, "emissivity", "Surface Emissivity", "Default radiative wall emissivity.", 0.85, 0.0, 1.0, "-");
    pf(&mut p, &c, "absorption_coeff", "Absorption Coeff", "Participating-medium absorption coefficient.", 0.5, 0.0, 1e5, "1/m");
    pf(&mut p, &c, "scattering_coeff", "Scattering Coeff", "Isotropic radiative scattering coefficient.", 0.0, 0.0, 1e5, "1/m");
    pi(&mut p, &c, "spectral_bands", "Spectral Bands", "Number of non-gray wavelength bands.", 1, 1.0, 64.0, "-");
    ps(&mut p, &c, "solar_load_mode", "Solar Load Model", "Optional external solar radiation loading.", &["Off", "Solar Ray Tracing", "Solar Irradiation"], "Off");
    mk(
        "Radiation", "Thermal Radiation", "radiation",
        "Surface-to-surface and participating-medium radiative heat transfer models.",
        &["Off", "Rosseland", "P1", "Discrete Transfer (DTRM)", "Surface to Surface (S2S)", "Discrete Ordinates (fvDOM)", "Monte Carlo (MC)"],
        "Discrete Ordinates (fvDOM)", &["Energy"], p,
    )
}

fn multiphase_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c1 = Ctx::new("Model & Options", "Phase Setup");
    pi(&mut p, &c1, "n_eulerian_phases", "Eulerian Phases", "Number of interacting phases tracked.", 2, 2.0, 16.0, "-");
    pb(&mut p, &c1, "coupled_level_set_vof", "Coupled Level-Set + VOF", "Enhance curvature accuracy with level set.", false);
    ps(&mut p, &c1, "vof_formulation", "VOF Formulation", "Volume-fraction time discretization.", &["Explicit", "Implicit"], "Explicit");
    ps(&mut p, &c1, "interface_modeling", "Interface Modeling", "Phase interface reconstruction mode.", &["Sharp", "Sharp/Dispersed", "Dispersed"], "Sharp");
    pb(&mut p, &c1, "interfacial_anti_diffusion", "Interfacial Anti-Diffusion", "Apply compressive anti-diffusion on interfaces.", false);
    pb(&mut p, &c1, "open_channel_flow", "Open Channel Flow", "Enable gravity-driven free-surface wave options.", false);
    pb(&mut p, &c1, "implicit_body_force", "Implicit Body Force", "Stabilize pressure-gradient buoyancy balance.", false);
    let c2 = Ctx::new("Model & Options", "Numerics & Interface");
    pf(&mut p, &c2, "vol_frac_cutoff", "Volume Fraction Cutoff", "Minimum volume fraction clamping threshold.", 1e-6, 1e-12, 0.1, "-");
    pf(&mut p, &c2, "vof_courant_max", "Max VOF Courant #", "Sub-cycling Courant limit for explicit VOF.", 0.25, 0.01, 2.0, "-");
    pf(&mut p, &c2, "surface_tension_n_m", "Surface Tension", "Liquid-gas interfacial surface tension.", 0.0728, 0.0, 10.0, "N/m");
    mk("Multiphase", "Multiphase Flow", "multiphase", "VOF, Mixture, Wet Steam, and Eulerian multiphase models.", &["Volume of Fluid (VOF)", "Mixture", "Wet Steam", "Eulerian"], "Volume of Fluid (VOF)", &[], p)
}

fn species_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::new("Model & Options", "Kinetics & Transport");
    ps(&mut p, &c, "reaction_kinetics", "Reaction Kinetics", "Chemistry-turbulence closure model.", &["laminarArrhenius", "eddyDissipationConcept", "partiallyStirredReactor", "surfaceHeterogeneousKinetics"], "laminarArrhenius");
    pf(&mut p, &c, "activation_ea_kj", "Activation Energy Ea", "Arrhenius activation energy barrier.", 84.0, 0.0, 2000.0, "kJ/mol");
    pf(&mut p, &c, "pre_exp_a", "Pre-Exponential Factor A", "Arrhenius frequency pre-exponential factor.", 1.2e5, 0.0, 1e20, "1/s");
    pf(&mut p, &c, "schmidt_number", "Turbulent Schmidt #", "Ratio of turbulent momentum to mass diffusivity.", 0.7, 0.01, 100.0, "-");
    pb(&mut p, &c, "inlet_diffusion", "Inlet Diffusion", "Include diffusive species flux at inlets.", true);
    pb(&mut p, &c, "thermal_diffusion_soret", "Thermal Diffusion (Soret)", "Couple species flux to temperature gradients.", false);
    mk(
        "Species", "Species & Combustion", "reactions",
        "Multi-species transport, chemical kinetics, and combustion closures.",
        &["Species Transport", "Non-Premixed Combustion", "Premixed Combustion", "Partially Premixed Combustion", "Composition PDF Transport"],
        "Species Transport", &["Energy"], p,
    )
}

fn dpm_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let ct = Ctx::new("Tracking", "Tracking Controls");
    pb(&mut p, &ct, "interaction_continuous_phase", "Interact w/ Continuous Phase", "Two-way Eulerian-Lagrangian coupling.", true);
    pb(&mut p, &ct, "unsteady_particle_tracking", "Unsteady Particle Tracking", "Advance parcels transiently with fluid.", false);
    pb(&mut p, &ct, "high_res_tracking", "High-Resolution Tracking", "Node-based high-accuracy face traversal.", true);
    pi(&mut p, &ct, "max_steps", "Max Tracking Steps", "Maximum integration steps per parcel.", 50000, 10.0, 10_000_000.0, "-");
    pi(&mut p, &ct, "step_length_factor", "Step Length Factor", "ODE integration steps per cell crossing.", 5, 1.0, 1000.0, "-");
    pb(&mut p, &ct, "specify_length_scale", "Specify Length Scale", "Override automatic step sizing.", false);

    let cp = Ctx::new("Physical Models", "Forces & Phase Change");
    pb(&mut p, &cp, "thermophoretic_force", "Thermophoretic Force", "Drive fine particles down T gradients.", false);
    pb(&mut p, &cp, "saffman_lift", "Saffman Lift Force", "Shear-induced lift on small particles.", false);
    pb(&mut p, &cp, "virtual_mass", "Virtual Mass Force", "Fluid acceleration displaced by particles.", false);
    pb(&mut p, &cp, "pressure_gradient_force", "Pressure Gradient Force", "Background fluid pressure-gradient force.", false);
    pb(&mut p, &cp, "erosion_accretion", "Erosion / Accretion", "Wall material removal/deposition tracking.", false);
    pb(&mut p, &cp, "pressure_dep_boiling", "Pressure-Dep. Boiling", "Adjust boiling point with local pressure.", false);
    pb(&mut p, &cp, "temp_dep_latent_heat", "Temp-Dep. Latent Heat", "Temperature-dependent vaporization enthalpy.", false);
    pb(&mut p, &cp, "dem_collision", "DEM Collision", "Deterministic soft-sphere collisions.", false);
    pb(&mut p, &cp, "stochastic_collision", "Stochastic Collision", "Statistical droplet collision/coalescence.", false);
    pb(&mut p, &cp, "breakup", "Droplet Breakup", "Secondary aerodynamic droplet breakup.", false);
    mk("DPM", "Discrete Phase (DPM)", "multiphase", "Lagrangian parcel tracking, forces, erosion, and spray physics.", &["coupledLagrangian", "oneWayLagrangian"], "coupledLagrangian", &[], p)
}

fn battery_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let cm = Ctx::new("Model Options", "MSMD Coupling");
    ps(&mut p, &cm, "echem_model", "E-Chem Submodel", "Electrochemical polarization submodel.", &["NTGK/DCIR", "Equivalent Circuit Model", "Newman P2D", "User-defined"], "NTGK/DCIR");
    pb(&mut p, &cm, "reduced_order_method", "Reduced Order Method", "Enable ROM acceleration for multi-cell packs.", false);
    pb(&mut p, &cm, "joule_heat_passive_zones", "Joule Heat in Passive Zones", "Include Ohmic heating in busbars/tabs.", true);
    pb(&mut p, &cm, "echem_heat_source", "E-Chem Heat Source", "Reversible and polarization heat sources.", true);
    pf(&mut p, &cm, "current_urf", "Current URF", "Under-relaxation factor for current potential.", 0.8, 0.05, 1.0, "-");
    pf(&mut p, &cm, "voltage_urf", "Voltage URF", "Under-relaxation factor for terminal voltage.", 1.0, 0.05, 1.0, "-");
    pb(&mut p, &cm, "cluster_cells", "Cluster Cells", "Group identical series/parallel cells.", true);

    let ce = Ctx::new("Electrical", "Operating Point & Limits");
    pf(&mut p, &ce, "nominal_capacity_ah", "Nominal Capacity", "Rated single-cell or pack capacity.", 14.6, 0.001, 10000.0, "Ah");
    ps(&mut p, &ce, "solution_option", "Solution Option", "Operating load specification mode.", &["Specified C-Rate", "Specified System Current", "Specified System Voltage", "Specified System Power", "Specified Resistance", "Profile Table", "Boundary Conditions"], "Specified C-Rate");
    pf(&mut p, &Ctx::vis("Electrical", "Operating Point & Limits", vis_param_in("solution_option", &["Specified C-Rate"])), "c_rate", "C-Rate", "Normalized charge/discharge rate.", 1.0, 0.0, 100.0, "C");
    pf(&mut p, &Ctx::vis("Electrical", "Operating Point & Limits", vis_param_in("solution_option", &["Specified System Current"])), "system_current_a", "System Current", "Prescribed electrical current.", 1.0, -10000.0, 10000.0, "A");
    pf(&mut p, &Ctx::vis("Electrical", "Operating Point & Limits", vis_param_in("solution_option", &["Specified System Voltage"])), "system_voltage_v", "System Voltage", "Prescribed terminal voltage.", 4.0, 0.0, 2000.0, "V");
    pf(&mut p, &Ctx::vis("Electrical", "Operating Point & Limits", vis_param_in("solution_option", &["Specified System Power"])), "system_power_w", "System Power", "Prescribed electrical power load.", 60.0, -1e6, 1e6, "W");
    pf(&mut p, &Ctx::vis("Electrical", "Operating Point & Limits", vis_param_in("solution_option", &["Specified Resistance"])), "ext_resistance_ohm", "External Resistance", "External load resistance.", 1.0, 0.0, 1e6, "Ohm");
    pf(&mut p, &ce, "min_stop_voltage_v", "Min Stop Voltage", "Lower discharge cutoff voltage.", 3.0, 0.0, 2000.0, "V");
    pf(&mut p, &ce, "max_stop_voltage_v", "Max Stop Voltage", "Upper charge cutoff voltage.", 4.3, 0.0, 2000.0, "V");
    ps(&mut p, &ce, "stop_criterion", "Stop Criterion", "Cycle termination criterion.", &["Voltage", "SOC"], "Voltage");
    mk("Battery", "Battery (MSMD / CHT)", "thermal", "Multi-Scale Multi-Domain electrochemical-thermal battery modeling.", &["MSMD", "CHT Coupling", "FMU-CHT Coupling", "Circuit Network"], "MSMD", &["Energy"], p)
}

fn acoustics_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::new("Model & Options", "Acoustic Parameters");
    pf(&mut p, &c, "far_field_density", "Far-Field Density", "Ambient fluid density.", 1.225, 0.001, 2000.0, "kg/m³");
    pf(&mut p, &c, "sound_speed_ms", "Speed of Sound", "Ambient speed of sound c0.", 340.0, 10.0, 10000.0, "m/s");
    pf(&mut p, &c, "ref_acoustic_power_w", "Ref Acoustic Power", "Reference power for dB SPL.", 1e-12, 1e-20, 1.0, "W");
    pi(&mut p, &c, "n_realizations", "Realizations", "Stochastic velocity realizations.", 200, 1.0, 10000.0, "-");
    pi(&mut p, &c, "n_fourier_modes", "Fourier Modes", "Fourier modes per realization.", 50, 1.0, 5000.0, "-");
    mk("Acoustics", "Acoustics", "acoustics", "Aeroacoustic broadband noise and far-field analogies (FWH/Curle).", &["Broadband Noise Sources", "Ffowcs Williams-Hawkings (FWH)", "Curle Analogy"], "Broadband Noise Sources", &[], p)
}

fn ewf_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::vis("Model & Options", "Film Properties", vis_var_not(&["Off"]));
    pb(&mut p, &c, "ewf_enabled", "Enable Wall Film", "Activate thin liquid film transport.", true);
    pf(&mut p, &c, "film_density", "Film Density", "Liquid wall-film density.", 1000.0, 1.0, 20000.0, "kg/m³");
    pf(&mut p, &c, "film_viscosity", "Film Viscosity", "Dynamic viscosity of liquid film.", 0.001, 1e-7, 1000.0, "Pa·s");
    mk("EWF", "Eulerian Wall Film (EWF)", "multiphase", "2D kinematic thin-film transport on wall boundaries.", &["kinematicThinFilm", "Off"], "kinematicThinFilm", &[], p)
}

fn porous_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::new("Model & Options", "Resistance & HEX");
    pf(&mut p, &c, "porosity", "Porosity", "Open fluid volume fraction.", 0.45, 0.001, 1.0, "-");
    pf(&mut p, &c, "darcy_d", "Viscous Resistance D", "Inverse permeability 1/alpha.", 1e7, 0.0, 1e15, "1/m²");
    pf(&mut p, &c, "forchheimer_f", "Inertial Resistance F", "Quadratic loss coefficient C2.", 100.0, 0.0, 1e8, "1/m");
    pb(&mut p, &c, "dual_cell_mode", "Dual-Cell HEX", "Dual-cell cross-flow heat exchanger.", false);
    pb(&mut p, &c, "macro_hex_mode", "Macro HEX", "Lumped NTU/effectiveness HEX.", false);
    mk("Porous", "Porous Media & HEX", "flow_turbulence", "Darcy-Forchheimer resistance and simplified HEX models.", &["darcyForchheimer", "dualCellHEX", "macroHEX"], "darcyForchheimer", &[], p)
}

fn structural_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::vis("Model & Options", "Elasticity & Thermal Stress", vis_var_not(&["Off"]));
    pb(&mut p, &c, "thermal_effects", "Thermal Expansion", "Include coupled thermal strain.", true);
    pf(&mut p, &c, "youngs_modulus_gpa", "Young's Modulus", "Isotropic elastic modulus E.", 200.0, 0.001, 2000.0, "GPa");
    pf(&mut p, &c, "poisson_ratio", "Poisson's Ratio", "Lateral-to-axial strain ratio nu.", 0.3, -0.99, 0.499, "-");
    mk("Structural", "Structural Mechanics", "solver", "Fluid-structure and thermo-mechanical stress analysis.", &["Linear Elasticity", "Nonlinear Elasticity", "Off"], "Linear Elasticity", &[], p)
}

fn potential_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::new("Model & Options", "Electrical Potential");
    pb(&mut p, &c, "include_joule_heating", "Include Joule Heating", "Add Ohmic heating to energy equation.", false);
    pf(&mut p, &c, "elec_conductivity_s_m", "Elec. Conductivity", "Isotropic electrical conductivity sigma.", 3.5e7, 1e-12, 1e10, "S/m");
    ps(&mut p, &c, "electrochem_mode", "Electrochem Submodel", "Optional electrochemical reaction submodel.", &["None", "Lithium-ion Battery Model", "Electrolysis and H2 Pump Model"], "None");
    mk("Potential", "Potential / Electrochemistry", "mhd", "Electrical potential, Joule heating, and electrochemistry.", &["Potential Equation", "Li-Ion Battery", "Electrolysis H2"], "Potential Equation", &[], p)
}

fn vbm_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::new("Model & Options", "Rotor Disk Setup");
    pb(&mut p, &c, "vbm_enabled", "Enable VBM", "Apply blade-element momentum sources.", true);
    pi(&mut p, &c, "num_rotor_zones", "Rotor Zones", "Number of virtual rotor disks.", 1, 1.0, 32.0, "-");
    pf(&mut p, &c, "rotor_rpm", "Rotor Speed", "Primary virtual blade disk RPM.", 3000.0, 0.0, 200_000.0, "rpm");
    mk("VBM", "Virtual Blade Model (VBM)", "flow_turbulence", "Time-averaged actuator-disk rotor momentum model.", &["Embedded Disk", "Floating Disk"], "Embedded Disk", &[], p)
}

fn fiber_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::vis("Model & Options", "Drag, Heat & Rheology", vis_var_not(&["Off"]));
    pt(&mut p, &c, "drag_model", "Drag Model", "Air-drag correlation identifier.", "const-drag");
    pf(&mut p, &c, "drag_coeff", "Drag Coefficient", "Dimensionless filament drag factor.", 0.0, 0.0, 100.0, "-");
    pf(&mut p, &c, "htc_w_m2k", "Heat Transfer Coeff", "Convective HTC along fiber.", 200.0, 0.0, 1e6, "W/(m²·K)");
    pf(&mut p, &c, "mtc_ms", "Mass Transfer Coeff", "Evaporation mass transfer coefficient.", 0.05, 0.0, 100.0, "m/s");
    ps(&mut p, &c, "rheology_model", "Rheology Model", "Polymer viscosity law.", &["newtonian", "power-law"], "newtonian");
    pf(&mut p, &c, "zero_shear_visc", "Zero-Shear Viscosity", "Limiting melt viscosity.", 0.0, 0.0, 1e6, "Pa·s");
    pf(&mut p, &c, "flow_index_n", "Flow Index n", "Power-law shear-thinning exponent.", 1.0, 0.05, 5.0, "-");
    mk("Fiber", "Fiber Model", "multiphase", "1D melt-spun and dry-spun polymer filament coupling.", &["Melt Spun Fibers", "Dry Spun Fibers", "Off"], "Melt Spun Fibers", &[], p)
}

/// Returns the complete built-in 14-module Ansys-inspired schema catalog.
pub fn build_fallback_schemas() -> Vec<ModuleSchema> {
    vec![
        viscous_schema(), energy_schema(), radiation_schema(), multiphase_schema(), species_schema(),
        dpm_schema(), battery_schema(), acoustics_schema(), ewf_schema(), porous_schema(),
        structural_schema(), potential_schema(), vbm_schema(), fiber_schema(),
    ]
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
    fn catalog_contains_all_14_ansys_modules() {
        let catalog = build_fallback_schemas();
        let ids: Vec<&str> = catalog.iter().map(|s| s.module_id.as_str()).collect();
        let expected = [
            "Viscous", "Energy", "Radiation", "Multiphase", "Species", "DPM", "Battery",
            "Acoustics", "EWF", "Porous", "Structural", "Potential", "VBM", "Fiber",
        ];
        assert_eq!(catalog.len(), 14);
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
        reset_block_defaults(&mut block);
        assert_eq!(block.variant, "k-omega SST");
        assert!((float_val(&block, "turbulence_intensity_pct") - 5.0).abs() < 1e-12);
        assert!((float_val(&block, "a1") - 0.31).abs() < 1e-12);
    }
}
