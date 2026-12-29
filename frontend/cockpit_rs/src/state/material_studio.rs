//! Material Studio state: property database, parametric laws, curve evaluation,
//! Excel-ready CSV parsing, OLS auto-fit, SimLab 0D bench, and RVE homogenization.

use serde_json::json;

use crate::io::MaterialEntry;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MaterialCategoryFilter { #[default] All, Gas, Liquid, Solid, CatalystPorous, Mixture, Custom }

impl MaterialCategoryFilter {
    pub fn label(self) -> &'static str {
        match self {
            Self::All => "All", Self::Gas => "Gas", Self::Liquid => "Liquid", Self::Solid => "Solid",
            Self::CatalystPorous => "Catalyst / Porous", Self::Mixture => "Mixture", Self::Custom => "Custom",
        }
    }
    pub fn from_raw(cat: &str) -> Self {
        let lc = cat.to_ascii_lowercase();
        if lc.contains("gas") { Self::Gas }
        else if lc.contains("liquid") { Self::Liquid }
        else if lc.contains("solid") { Self::Solid }
        else if lc.contains("porous") || lc.contains("catalyst") { Self::CatalystPorous }
        else if lc.contains("mix") { Self::Mixture }
        else { Self::Custom }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PropertyInputMode { #[default] Constant, Tabular, Equation, ExperimentFit }
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum InterpMode { #[default] Linear, Akima, Pchip, Log }
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ModelSupportBadge { #[default] NativeCpp20Gpu, OpenFoam, ExportSpec }

impl ModelSupportBadge {
    pub fn label(self) -> &'static str {
        match self {
            Self::NativeCpp20Gpu => "Native C++20/GPU",
            Self::OpenFoam => "OpenFOAM",
            Self::ExportSpec => "Export Spec",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StudioLeftTab { #[default] Library, Toolbox }
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StudioMainTab { #[default] Properties, SimLab }
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SimLabTab { #[default] TestBench0D, RveHomogenization }

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PropertyLawKind {
    #[default] Constant, Sutherland, Nasa7, PengRobinson, CarreauYasuda,
    YeohHyperelastic, OgdenHyperelastic, PronyViscoelastic,
    JohnsonCookPlasticity, JcaPoroacoustic, OrthotropicConductivity, CustomExpression,
}

#[derive(Debug, Clone)]
pub struct FitResult {
    pub r_squared: f64, pub rmse: f64, pub stability_ok: bool, pub stability_note: String,
    pub fitted_curve: Vec<(f64, f64)>, pub fitted_params: Vec<(String, f64)>,
}

#[derive(Debug, Clone)]
pub struct MaterialPropertySpec {
    pub key: String, pub label: String, pub unit: String, pub axis_label: String,
    pub mode: PropertyInputMode, pub law: PropertyLawKind, pub constant_value: f64,
    pub coeffs: Vec<(String, f64)>, pub table_rows: Vec<(f64, f64)>, pub interp_mode: InterpMode,
    pub expression: String, pub experiment_rows: Vec<(f64, f64)>, pub experiment_csv_draft: String,
    pub fit_result: Option<FitResult>, pub badge: ModelSupportBadge, pub explainer_key: String,
    pub enabled: bool, pub x_min: f64, pub x_max: f64,
}

impl MaterialPropertySpec {
    pub fn coeff(&self, name: &str, fallback: f64) -> f64 {
        self.coeffs.iter().find(|(k, _)| k == name).map_or(fallback, |(_, v)| *v)
    }
    pub fn set_coeff(&mut self, name: &str, value: f64) {
        if let Some((_, v)) = self.coeffs.iter_mut().find(|(k, _)| k == name) { *v = value; }
        else { self.coeffs.push((name.into(), value)); }
    }
}

#[derive(Debug, Clone)]
pub struct MaterialSpecV2 {
    pub id: String, pub name: String, pub category: MaterialCategoryFilter, pub raw_category: String,
    pub molecular_weight: f64, pub prandtl_number: Option<f64>, pub tags: Vec<String>,
    pub source: String, pub properties: Vec<MaterialPropertySpec>,
}

impl MaterialSpecV2 {
    pub fn prop(&self, key: &str) -> Option<&MaterialPropertySpec> { self.properties.iter().find(|p| p.key == key) }
    pub fn prop_mut(&mut self, key: &str) -> Option<&mut MaterialPropertySpec> { self.properties.iter_mut().find(|p| p.key == key) }
}

#[derive(Debug, Clone, Copy)]
pub struct ToolboxModelDef {
    pub id: &'static str, pub group: &'static str, pub name: &'static str, pub badge: ModelSupportBadge,
    pub explainer_key: &'static str, pub law: PropertyLawKind, pub prop_key: &'static str,
    pub unit: &'static str, pub axis_label: &'static str, pub default_x_min: f64, pub default_x_max: f64,
    pub default_coeffs: &'static [(&'static str, f64)], pub required_module_hint: &'static str,
}

pub static TOOLBOX_MODELS: &[ToolboxModelDef] = &[
    ToolboxModelDef { id: "yeoh_hyperelastic", group: "Linear & Hyperelastic", name: "Yeoh 3-Term Hyperelastic", badge: ModelSupportBadge::ExportSpec, explainer_key: "yeoh", law: PropertyLawKind::YeohHyperelastic, prop_key: "yeoh_stress", unit: "Pa", axis_label: "lambda [-]", default_x_min: 1.0, default_x_max: 2.5, default_coeffs: &[("c10", 1.2e5), ("c20", -1.5e4), ("c30", 3.0e3)], required_module_hint: "SolidMechanics" },
    ToolboxModelDef { id: "ogden_hyperelastic", group: "Linear & Hyperelastic", name: "Ogden 2-Term Hyperelastic", badge: ModelSupportBadge::ExportSpec, explainer_key: "ogden", law: PropertyLawKind::OgdenHyperelastic, prop_key: "ogden_stress", unit: "Pa", axis_label: "lambda [-]", default_x_min: 1.0, default_x_max: 2.5, default_coeffs: &[("mu1", 4.0e5), ("alpha1", 1.3), ("mu2", 1.5e4), ("alpha2", 5.0)], required_module_hint: "SolidMechanics" },
    ToolboxModelDef { id: "johnson_cook", group: "Plasticity & Creep", name: "Johnson-Cook Plasticity", badge: ModelSupportBadge::ExportSpec, explainer_key: "johnson_cook", law: PropertyLawKind::JohnsonCookPlasticity, prop_key: "flow_stress", unit: "Pa", axis_label: "eps_p [-]", default_x_min: 0.0, default_x_max: 0.5, default_coeffs: &[("a", 3.5e8), ("b", 2.75e8), ("n", 0.36), ("c", 0.022), ("eps_dot_0", 1.0), ("eps_dot", 1.0)], required_module_hint: "SolidMechanics" },
    ToolboxModelDef { id: "creep_norton", group: "Plasticity & Creep", name: "Norton Power-Law Creep", badge: ModelSupportBadge::ExportSpec, explainer_key: "creep_norton", law: PropertyLawKind::CustomExpression, prop_key: "creep_rate", unit: "1/s", axis_label: "sigma [MPa]", default_x_min: 10.0, default_x_max: 200.0, default_coeffs: &[("c1", 1e-12), ("n_exp", 4.5)], required_module_hint: "SolidMechanics" },
    ToolboxModelDef { id: "fatigue_sn", group: "Fatigue & Fracture", name: "Basquin S-N Fatigue", badge: ModelSupportBadge::ExportSpec, explainer_key: "fatigue_sn", law: PropertyLawKind::CustomExpression, prop_key: "fatigue_life", unit: "Pa", axis_label: "log10(N)", default_x_min: 3.0, default_x_max: 8.0, default_coeffs: &[("sigma_f", 9.0e8), ("b_exp", -0.09)], required_module_hint: "SolidMechanics" },
    ToolboxModelDef { id: "czm_fracture", group: "Fatigue & Fracture", name: "Cohesive Zone Traction", badge: ModelSupportBadge::ExportSpec, explainer_key: "czm", law: PropertyLawKind::CustomExpression, prop_key: "cohesive_traction", unit: "Pa", axis_label: "delta [mm]", default_x_min: 0.0, default_x_max: 0.2, default_coeffs: &[("t_max", 4.5e7), ("delta_c", 0.05)], required_module_hint: "SolidMechanics" },
    ToolboxModelDef { id: "prony_shear", group: "Viscoelastic & Composite", name: "Prony Shear Relaxation", badge: ModelSupportBadge::ExportSpec, explainer_key: "prony_shear", law: PropertyLawKind::PronyViscoelastic, prop_key: "shear_relaxation", unit: "Pa", axis_label: "t [s]", default_x_min: 0.0, default_x_max: 10.0, default_coeffs: &[("g0", 2.0e6), ("g1", 0.35), ("tau1", 1.2), ("g2", 0.25), ("tau2", 6.0)], required_module_hint: "SolidMechanics" },
    ToolboxModelDef { id: "tsai_wu", group: "Viscoelastic & Composite", name: "Tsai-Wu Failure Criterion", badge: ModelSupportBadge::ExportSpec, explainer_key: "tsai_wu", law: PropertyLawKind::CustomExpression, prop_key: "tsai_wu_index", unit: "-", axis_label: "sigma [MPa]", default_x_min: 0.0, default_x_max: 500.0, default_coeffs: &[("xt", 1500.0), ("xc", 1200.0)], required_module_hint: "SolidMechanics" },
    ToolboxModelDef { id: "anisotropic_rve", group: "Viscoelastic & Composite", name: "Orthotropic Conductivity", badge: ModelSupportBadge::NativeCpp20Gpu, explainer_key: "anisotropic_rve", law: PropertyLawKind::OrthotropicConductivity, prop_key: "thermal_conductivity_ortho", unit: "W/m-K", axis_label: "theta [deg]", default_x_min: 0.0, default_x_max: 180.0, default_coeffs: &[("k11", 45.0), ("k22", 6.5), ("k33", 6.5), ("theta_deg", 0.0)], required_module_hint: "Energy" },
    ToolboxModelDef { id: "nasa7_cp", group: "EOS & Real Gas", name: "NASA-7 Specific Heat", badge: ModelSupportBadge::NativeCpp20Gpu, explainer_key: "nasa7", law: PropertyLawKind::Nasa7, prop_key: "specific_heat", unit: "J/kg-K", axis_label: "T [K]", default_x_min: 200.0, default_x_max: 1000.0, default_coeffs: &[("a0", 3.5683962), ("a1", -6.78729429e-4), ("a2", 1.55371476e-6), ("a3", -3.2993706e-12), ("a4", -4.66395387e-13), ("mw", 28.966)], required_module_hint: "Energy" },
    ToolboxModelDef { id: "peng_robinson", group: "EOS & Real Gas", name: "Peng-Robinson Real Gas", badge: ModelSupportBadge::OpenFoam, explainer_key: "peng_robinson", law: PropertyLawKind::PengRobinson, prop_key: "density", unit: "kg/m^3", axis_label: "T [K]", default_x_min: 200.0, default_x_max: 800.0, default_coeffs: &[("tc", 132.63), ("pc", 3.786e6), ("omega", 0.035), ("mw", 28.966), ("p_pa", 101325.0)], required_module_hint: "Energy" },
    ToolboxModelDef { id: "sutherland_visc", group: "Rheology & Transport", name: "Sutherland Viscosity", badge: ModelSupportBadge::NativeCpp20Gpu, explainer_key: "sutherland", law: PropertyLawKind::Sutherland, prop_key: "viscosity", unit: "Pa-s", axis_label: "T [K]", default_x_min: 200.0, default_x_max: 1200.0, default_coeffs: &[("mu0", 1.716e-5), ("t0", 273.15), ("s", 110.4)], required_module_hint: "" },
    ToolboxModelDef { id: "carreau_yasuda", group: "Rheology & Transport", name: "Carreau-Yasuda Viscosity", badge: ModelSupportBadge::OpenFoam, explainer_key: "carreau_yasuda", law: PropertyLawKind::CarreauYasuda, prop_key: "viscosity", unit: "Pa-s", axis_label: "gamma_dot [1/s]", default_x_min: 0.01, default_x_max: 1000.0, default_coeffs: &[("eta0", 0.056), ("eta_inf", 0.00345), ("lambda", 3.313), ("a", 2.0), ("n", 0.3568)], required_module_hint: "" },
    ToolboxModelDef { id: "solidification_mushy", group: "Phase Change & Radiation", name: "Solidification Mushy Zone", badge: ModelSupportBadge::OpenFoam, explainer_key: "solidification_mushy", law: PropertyLawKind::CustomExpression, prop_key: "liquid_fraction", unit: "-", axis_label: "T [K]", default_x_min: 800.0, default_x_max: 1000.0, default_coeffs: &[("t_sol", 855.0), ("t_liq", 933.0)], required_module_hint: "PhaseChange" },
    ToolboxModelDef { id: "radiation_fvdom", group: "Phase Change & Radiation", name: "Radiative Absorption (fvDOM)", badge: ModelSupportBadge::OpenFoam, explainer_key: "radiation_fvdom", law: PropertyLawKind::Constant, prop_key: "absorption_coeff", unit: "1/m", axis_label: "T [K]", default_x_min: 300.0, default_x_max: 2000.0, default_coeffs: &[("a_coeff", 0.25)], required_module_hint: "Radiation" },
    ToolboxModelDef { id: "jca_poroacoustic", group: "Catalysis & Porous", name: "JCA Poroacoustic Density", badge: ModelSupportBadge::OpenFoam, explainer_key: "jca_poroacoustic", law: PropertyLawKind::JcaPoroacoustic, prop_key: "effective_density_ac", unit: "kg/m^3", axis_label: "f [Hz]", default_x_min: 50.0, default_x_max: 4000.0, default_coeffs: &[("phi", 0.94), ("sigma", 2.2e4), ("alpha_inf", 1.08), ("lambda_v", 6.5e-5), ("lambda_th", 1.3e-4)], required_module_hint: "Acoustics" },
    ToolboxModelDef { id: "arrhenius_kinetics", group: "Catalysis & Porous", name: "Arrhenius Surface Rate", badge: ModelSupportBadge::OpenFoam, explainer_key: "arrhenius", law: PropertyLawKind::CustomExpression, prop_key: "arrhenius_rate", unit: "1/s", axis_label: "T [K]", default_x_min: 300.0, default_x_max: 1200.0, default_coeffs: &[("a_pre", 1.0e6), ("ea_kj", 84.0)], required_module_hint: "Species" },
    ToolboxModelDef { id: "magnetic_bh", group: "EM & Battery", name: "Nonlinear B-H Curve", badge: ModelSupportBadge::ExportSpec, explainer_key: "magnetic_bh", law: PropertyLawKind::CustomExpression, prop_key: "magnetic_b", unit: "T", axis_label: "H [A/m]", default_x_min: 0.0, default_x_max: 5000.0, default_coeffs: &[("b_sat", 1.65), ("h_knee", 450.0)], required_module_hint: "Electromagnetics" },
    ToolboxModelDef { id: "battery_abuse", group: "EM & Battery", name: "Battery Thermal Runaway", badge: ModelSupportBadge::ExportSpec, explainer_key: "battery_abuse", law: PropertyLawKind::CustomExpression, prop_key: "abuse_heat_rate", unit: "W/m^3", axis_label: "T [K]", default_x_min: 320.0, default_x_max: 520.0, default_coeffs: &[("q_ref", 1.2e6), ("ea_kj", 120.0)], required_module_hint: "Battery" },
];

#[derive(Debug, Clone)]
pub struct RvePreviewResult { pub e1_gpa: f64, pub e2_gpa: f64, pub k_tensor: [f64; 3], pub k_darcy_m2: f64, pub k_eff_iso: f64 }

#[derive(Debug, Clone)]
pub struct SimLabState {
    pub active_tab: SimLabTab, pub test_x_min: f64, pub test_x_max: f64, pub test_samples: usize,
    pub fiber_vol_frac: f64, pub fiber_aspect_ratio: f64, pub fiber_angle_deg: f64,
    pub e_fiber_gpa: f64, pub e_matrix_gpa: f64, pub k_fiber_wm_k: f64, pub k_matrix_wm_k: f64,
    pub porosity: f64, pub particle_diam_m: f64, pub last_rve: Option<RvePreviewResult>,
}

impl Default for SimLabState {
    fn default() -> Self {
        Self {
            active_tab: SimLabTab::TestBench0D, test_x_min: 200.0, test_x_max: 1200.0, test_samples: 64,
            fiber_vol_frac: 0.45, fiber_aspect_ratio: 10.0, fiber_angle_deg: 0.0,
            e_fiber_gpa: 230.0, e_matrix_gpa: 3.5, k_fiber_wm_k: 85.0, k_matrix_wm_k: 0.25,
            porosity: 0.40, particle_diam_m: 1.0e-3, last_rve: None,
        }
    }
}

pub struct MaterialStudioState {
    pub left_tab: StudioLeftTab, pub main_tab: StudioMainTab, pub category_filter: MaterialCategoryFilter,
    pub search_query: String, pub materials: Vec<MaterialSpecV2>, pub selected_id: Option<String>,
    pub selected_prop_key: String, pub sim_lab: SimLabState, pub last_status: String,
    pub csv_import_error: Option<String>, pub dirty: bool,
}

impl Default for MaterialStudioState {
    fn default() -> Self {
        Self {
            left_tab: StudioLeftTab::Library, main_tab: StudioMainTab::Properties,
            category_filter: MaterialCategoryFilter::All, search_query: String::new(),
            materials: Vec::new(), selected_id: None, selected_prop_key: "density".into(),
            sim_lab: SimLabState::default(), last_status: "Ready".into(), csv_import_error: None, dirty: false,
        }
    }
}

fn make_prop(
    key: &str, label: &str, unit: &str, axis_label: &str, law: PropertyLawKind, val: f64,
    coeffs: Vec<(&str, f64)>, badge: ModelSupportBadge, explainer: &str, x_min: f64, x_max: f64,
) -> MaterialPropertySpec {
    MaterialPropertySpec {
        key: key.into(), label: label.into(), unit: unit.into(), axis_label: axis_label.into(),
        mode: if law == PropertyLawKind::Constant { PropertyInputMode::Constant } else { PropertyInputMode::Equation },
        law, constant_value: val, coeffs: coeffs.into_iter().map(|(k, v)| (k.into(), v)).collect(),
        table_rows: vec![(x_min, val), (x_max, val)], interp_mode: InterpMode::Linear, expression: String::new(),
        experiment_rows: Vec::new(), experiment_csv_draft: String::new(), fit_result: None, badge,
        explainer_key: explainer.into(), enabled: true, x_min, x_max,
    }
}

fn spec_from_entry(e: &MaterialEntry) -> MaterialSpecV2 {
    let cat = MaterialCategoryFilter::from_raw(&e.category);
    let mut properties = vec![
        make_prop("density", "Density", "kg/m^3", "T [K]", PropertyLawKind::Constant, e.density, vec![], ModelSupportBadge::NativeCpp20Gpu, "peng_robinson", 200.0, 1200.0),
        if e.has_nasa_poly {
            make_prop("specific_heat", "Specific Heat (cp)", "J/kg-K", "T [K]", PropertyLawKind::Nasa7, e.specific_heat, vec![("a0", 3.5683962), ("a1", -6.78729429e-4), ("a2", 1.55371476e-6), ("a3", -3.2993706e-12), ("a4", -4.66395387e-13), ("mw", e.molecular_weight.max(1.0))], ModelSupportBadge::NativeCpp20Gpu, "nasa7", 200.0, 1000.0)
        } else {
            make_prop("specific_heat", "Specific Heat (cp)", "J/kg-K", "T [K]", PropertyLawKind::Constant, e.specific_heat, vec![], ModelSupportBadge::NativeCpp20Gpu, "nasa7", 200.0, 1200.0)
        },
        make_prop("thermal_conductivity", "Thermal Conductivity", "W/m-K", "T [K]", PropertyLawKind::Constant, e.thermal_conductivity, vec![], ModelSupportBadge::NativeCpp20Gpu, "anisotropic_rve", 200.0, 1200.0),
    ];
    if let Some(mu) = e.viscosity {
        let (law, coeffs) = if cat == MaterialCategoryFilter::Gas {
            (PropertyLawKind::Sutherland, vec![("mu0", mu * 0.94), ("t0", 273.15), ("s", 110.4)])
        } else { (PropertyLawKind::Constant, vec![]) };
        properties.push(make_prop("viscosity", "Dynamic Viscosity", "Pa-s", "T [K]", law, mu, coeffs, ModelSupportBadge::NativeCpp20Gpu, "sutherland", 200.0, 1200.0));
    }
    MaterialSpecV2 {
        id: e.name.to_ascii_lowercase().replace(' ', "_"), name: e.name.clone(), category: cat,
        raw_category: e.category.clone(), molecular_weight: e.molecular_weight, prandtl_number: e.prandtl_number,
        tags: if e.has_nasa_poly { vec!["NASA-7".into()] } else { Vec::new() }, source: "Library".into(), properties,
    }
}

impl MaterialStudioState {
    pub fn hydrate_from_entries(&mut self, entries: &[MaterialEntry]) {
        let mut merged = Vec::with_capacity(entries.len());
        for e in entries {
            let id = e.name.to_ascii_lowercase().replace(' ', "_");
            merged.push(self.materials.iter().find(|m| m.id == id).cloned().unwrap_or_else(|| spec_from_entry(e)));
        }
        for existing in &self.materials {
            if !merged.iter().any(|m| m.id == existing.id) { merged.push(existing.clone()); }
        }
        self.materials = merged;
        if self.selected_id.is_none() || !self.materials.iter().any(|m| Some(&m.id) == self.selected_id.as_ref()) {
            self.selected_id = self.materials.first().map(|m| m.id.clone());
        }
        self.last_status = format!("Loaded {} materials", self.materials.len());
    }

    pub fn selected_material(&self) -> Option<&MaterialSpecV2> {
        let id = self.selected_id.as_deref()?;
        self.materials.iter().find(|m| m.id == id)
    }

    pub fn selected_material_mut(&mut self) -> Option<&mut MaterialSpecV2> {
        let id = self.selected_id.clone()?;
        self.materials.iter_mut().find(|m| m.id == id)
    }

    pub fn new_material(&mut self) {
        let mut idx = self.materials.len() + 1;
        let mut name = format!("Custom_Mat_{idx}");
        while self.materials.iter().any(|m| m.name == name) { idx += 1; name = format!("Custom_Mat_{idx}"); }
        let id = name.to_ascii_lowercase();
        let entry = MaterialEntry { name: name.clone(), category: "custom".into(), density: 1000.0, viscosity: None, specific_heat: 900.0, thermal_conductivity: 1.0, molecular_weight: 28.0, prandtl_number: None, has_nasa_poly: false };
        let mut spec = spec_from_entry(&entry);
        spec.source = "Custom".into();
        self.materials.push(spec);
        self.selected_id = Some(id);
        self.dirty = true;
        self.last_status = format!("Created {name}");
    }

    pub fn clone_selected(&mut self) {
        let Some(src) = self.selected_material().cloned() else { return; };
        let mut idx = 1;
        let mut name = format!("{}_copy", src.name);
        while self.materials.iter().any(|m| m.name == name) { idx += 1; name = format!("{}_copy_{idx}", src.name); }
        let id = name.to_ascii_lowercase().replace(' ', "_");
        let mut cloned = src;
        cloned.id = id.clone();
        cloned.name = name.clone();
        cloned.source = "Cloned".into();
        self.materials.push(cloned);
        self.selected_id = Some(id);
        self.dirty = true;
        self.last_status = format!("Cloned to {name}");
    }

    pub fn delete_selected(&mut self) {
        let Some(id) = self.selected_id.clone() else { return; };
        let before = self.materials.len();
        self.materials.retain(|m| m.id != id);
        if self.materials.len() != before {
            self.selected_id = self.materials.first().map(|m| m.id.clone());
            self.dirty = true;
            self.last_status = "Deleted material".into();
        }
    }

    pub fn attach_toolbox_model(&mut self, def: &ToolboxModelDef) {
        let Some(mat) = self.selected_material_mut() else { return; };
        let prop = make_prop(def.prop_key, def.name, def.unit, def.axis_label, def.law, def.default_coeffs.first().map_or(1.0, |(_, v)| *v), def.default_coeffs.to_vec(), def.badge, def.explainer_key, def.default_x_min, def.default_x_max);
        if let Some(existing) = mat.properties.iter_mut().find(|p| p.key == def.prop_key) { *existing = prop; }
        else { mat.properties.push(prop); }
        self.selected_prop_key = def.prop_key.into();
        self.dirty = true;
        self.last_status = format!("Attached {}", def.name);
    }

    /// Empty vector indicates green traffic light (all enabled models compatible).
    pub fn check_active_module_compatibility(&self, active_module_ids: &[String]) -> Vec<String> {
        let Some(mat) = self.selected_material() else { return Vec::new(); };
        let active_lc: Vec<String> = active_module_ids.iter().map(|s| s.to_ascii_lowercase()).collect();
        let has_any = |needles: &[&str]| active_lc.iter().any(|m| needles.iter().any(|n| m.contains(n)));
        let mut warnings = Vec::new();
        for p in mat.properties.iter().filter(|p| p.enabled) {
            let (needed, label): (&[&str], &str) = match p.law {
                PropertyLawKind::Nasa7 | PropertyLawKind::PengRobinson | PropertyLawKind::OrthotropicConductivity => (&["energy", "thermal", "cht", "compress"], "Energy/Thermal"),
                PropertyLawKind::YeohHyperelastic | PropertyLawKind::OgdenHyperelastic | PropertyLawKind::PronyViscoelastic | PropertyLawKind::JohnsonCookPlasticity => (&["solid", "struct", "fsi", "mechanic"], "Solid Mechanics (Export Spec)"),
                PropertyLawKind::JcaPoroacoustic => (&["acoustic", "porous"], "Acoustics/Porous"),
                _ => match p.explainer_key.as_str() {
                    "magnetic_bh" => (&["electro", "magnet", "em"], "Electromagnetics"),
                    "battery_abuse" => (&["battery", "electrochem"], "Battery"),
                    "radiation_fvdom" => (&["rad"], "Radiation"),
                    "arrhenius" => (&["spec", "combust", "chem", "react"], "Species/Chemistry"),
                    "solidification_mushy" => (&["solidif", "melt", "phase"], "Phase Change"),
                    "creep_norton" | "fatigue_sn" | "czm" | "tsai_wu" => (&["solid", "struct", "fsi", "mechanic"], "Solid Mechanics (Export Spec)"),
                    _ => (&[], ""),
                },
            };
            if !needed.is_empty() && !has_any(needed) { warnings.push(format!("{} requires active {} module", p.label, label)); }
        }
        warnings
    }

    pub fn compute_rve_preview(&self) -> RvePreviewResult {
        let s = &self.sim_lab;
        let (vf, ar) = (s.fiber_vol_frac.clamp(0.0, 0.95), s.fiber_aspect_ratio.max(1.0));
        let (ef, em) = (s.e_fiber_gpa.max(1e-6), s.e_matrix_gpa.max(1e-6));
        let (kf, km) = (s.k_fiber_wm_k.max(1e-6), s.k_matrix_wm_k.max(1e-6));
        let xi1 = 2.0 * ar;
        let eta1 = (ef / em - 1.0) / (ef / em + xi1);
        let e1_gpa = em * (1.0 + xi1 * eta1 * vf) / (1.0 - eta1 * vf);
        let eta2 = (ef / em - 1.0) / (ef / em + 2.0);
        let e2_gpa = em * (1.0 + 2.0 * eta2 * vf) / (1.0 - eta2 * vf);
        let k1 = kf * vf + km * (1.0 - vf);
        let etak = (kf / km - 1.0) / (kf / km + 1.0);
        let k2 = km * (1.0 + etak * vf) / (1.0 - etak * vf);
        let (sin_t, cos_t) = s.fiber_angle_deg.to_radians().sin_cos();
        let (k_xx, k_yy, k_xy) = (k1 * cos_t * cos_t + k2 * sin_t * sin_t, k1 * sin_t * sin_t + k2 * cos_t * cos_t, (k1 - k2) * sin_t * cos_t);
        let (eps, dp) = (s.porosity.clamp(0.01, 0.99), s.particle_diam_m.max(1e-9));
        let k_darcy_m2 = (dp * dp * eps.powi(3)) / (180.0 * (1.0 - eps).powi(2));
        RvePreviewResult { e1_gpa, e2_gpa, k_tensor: [k_xx, k_yy, k_xy], k_darcy_m2, k_eff_iso: 0.5 * (k_xx + k_yy) }
    }

    pub fn apply_rve_to_selected_material(&mut self) {
        let rve = self.compute_rve_preview();
        self.sim_lab.last_rve = Some(rve.clone());
        if let Some(mat) = self.selected_material_mut() {
            if let Some(kp) = mat.prop_mut("thermal_conductivity") {
                kp.constant_value = rve.k_eff_iso;
                kp.mode = PropertyInputMode::Constant;
                kp.set_coeff("k_xx", rve.k_tensor[0]);
                kp.set_coeff("k_yy", rve.k_tensor[1]);
                kp.set_coeff("k_xy", rve.k_tensor[2]);
            }
            if !mat.tags.iter().any(|t| t == "[Simulated RVE]") { mat.tags.push("[Simulated RVE]".into()); }
            self.dirty = true;
            self.last_status = format!("Applied [Simulated RVE] k_eff={:.4} W/m-K", rve.k_eff_iso);
        }
    }

    pub fn to_backend_upsert_json(&self) -> Option<serde_json::Value> {
        let mat = self.selected_material()?;
        let val = |k: &str, d: f64| mat.prop(k).map_or(d, |p| p.constant_value);
        let props: Vec<serde_json::Value> = mat.properties.iter().map(|p| json!({
            "key": p.key, "label": p.label, "unit": p.unit, "mode": format!("{:?}", p.mode),
            "law": format!("{:?}", p.law), "constant_value": p.constant_value, "coeffs": p.coeffs,
            "table_rows": p.table_rows, "badge": p.badge.label(), "enabled": p.enabled,
        })).collect();
        Some(json!({
            "id": mat.id, "name": mat.name, "category": mat.raw_category, "density": val("density", 1.0),
            "viscosity": mat.prop("viscosity").map(|p| p.constant_value), "specific_heat": val("specific_heat", 1000.0),
            "thermal_conductivity": val("thermal_conductivity", 0.026), "molecular_weight": mat.molecular_weight,
            "prandtl_number": mat.prandtl_number, "tags": mat.tags, "properties": props,
        }))
    }
}

/// Parses clipboard/CSV `(x, y)` pairs accepting `,`, `;`, `\t`, or whitespace delimiters.
pub fn parse_xy_pairs_csv(raw: &str) -> Result<Vec<(f64, f64)>, String> {
    let mut rows = Vec::new();
    for (idx, line) in raw.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') { continue; }
        let parts: Vec<&str> = if trimmed.contains('\t') { trimmed.split('\t').map(str::trim).filter(|s| !s.is_empty()).collect() }
            else if trimmed.contains(';') { trimmed.split(';').map(str::trim).filter(|s| !s.is_empty()).collect() }
            else if trimmed.contains(',') { trimmed.split(',').map(str::trim).filter(|s| !s.is_empty()).collect() }
            else { trimmed.split_whitespace().collect() };
        if parts.len() < 2 { return Err(format!("Line {} expected 2 columns, got {}", idx + 1, parts.len())); }
        let Ok(x) = parts[0].parse::<f64>() else { if idx == 0 { continue; } return Err(format!("Line {} invalid X value '{}'", idx + 1, parts[0])); };
        let Ok(y) = parts[1].parse::<f64>() else { if idx == 0 { continue; } return Err(format!("Line {} invalid Y value '{}'", idx + 1, parts[1])); };
        if !x.is_finite() || !y.is_finite() { return Err(format!("Line {} contains non-finite value", idx + 1)); }
        rows.push((x, y));
    }
    if rows.is_empty() { return Err("No numeric (x, y) pairs found".into()); }
    Ok(rows)
}

pub fn validate_table_monotonic(rows: &[(f64, f64)]) -> Option<String> {
    if rows.len() < 2 { return Some("Table requires at least 2 points".into()); }
    for w in rows.windows(2) {
        if !w[0].0.is_finite() || !w[0].1.is_finite() || !w[1].0.is_finite() || !w[1].1.is_finite() { return Some("Table contains non-finite values".into()); }
        if w[1].0 <= w[0].0 { return Some(format!("X values must be strictly increasing ({} >= {})", w[0].0, w[1].0)); }
    }
    None
}

fn eval_hermite(x0: f64, x1: f64, y0: f64, y1: f64, m0: f64, m1: f64, x: f64) -> f64 {
    let h = x1 - x0;
    let t = ((x - x0) / h).clamp(0.0, 1.0);
    let (t2, t3) = (t * t, t * t * t);
    (2.0 * t3 - 3.0 * t2 + 1.0) * y0 + (t3 - 2.0 * t2 + t) * h * m0 + (-2.0 * t3 + 3.0 * t2) * y1 + (t3 - t2) * h * m1
}

fn eval_table(rows: &[(f64, f64)], mode: InterpMode, x: f64) -> f64 {
    let n = rows.len();
    if x <= rows[0].0 { return rows[0].1; }
    if x >= rows[n - 1].0 { return rows[n - 1].1; }
    let i = rows.partition_point(|r| r.0 <= x).saturating_sub(1).min(n - 2);
    let ((x0, y0), (x1, y1)) = (rows[i], rows[i + 1]);
    let t = (x - x0) / (x1 - x0);
    match mode {
        InterpMode::Linear => y0 + t * (y1 - y0),
        InterpMode::Log if x > 0.0 && x0 > 0.0 && x1 > 0.0 && y0 > 0.0 && y1 > 0.0 => (y0.ln() + ((x.ln() - x0.ln()) / (x1.ln() - x0.ln())) * (y1.ln() - y0.ln())).exp(),
        InterpMode::Log => y0 + t * (y1 - y0),
        InterpMode::Pchip | InterpMode::Akima if n >= 3 => {
            let d: Vec<f64> = rows.windows(2).map(|w| (w[1].1 - w[0].1) / (w[1].0 - w[0].0)).collect();
            let mut m = vec![0.0; n];
            if mode == InterpMode::Pchip {
                m[0] = d[0]; m[n - 1] = d[n - 2];
                for k in 1..(n - 1) {
                    if d[k - 1] * d[k] > 0.0 {
                        let (h0, h1) = (rows[k].0 - rows[k - 1].0, rows[k + 1].0 - rows[k].0);
                        let (w1, w2) = (2.0 * h1 + h0, h1 + 2.0 * h0);
                        m[k] = (w1 + w2) / (w1 / d[k - 1] + w2 / d[k]);
                    }
                }
            } else {
                let mut g = vec![3.0 * d[0] - 2.0 * d[1], 2.0 * d[0] - d[1]];
                g.extend_from_slice(&d);
                g.extend([2.0 * d[n - 2] - d[n - 3], 3.0 * d[n - 2] - 2.0 * d[n - 3]]);
                for k in 0..n {
                    let (w1, w2) = ((g[k + 3] - g[k + 2]).abs(), (g[k + 1] - g[k]).abs());
                    m[k] = if w1 + w2 < 1e-14 { 0.5 * (g[k + 1] + g[k + 2]) } else { (w1 * g[k + 1] + w2 * g[k + 2]) / (w1 + w2) };
                }
            }
            eval_hermite(x0, x1, y0, y1, m[i], m[i + 1], x)
        }
        _ => y0 + t * (y1 - y0),
    }
}

fn solve_peng_robinson_rho(t_k: f64, p_pa: f64, tc: f64, pc: f64, omega: f64, mw: f64) -> f64 {
    const R: f64 = 8.314_462_618;
    let (t, p, tc, pc) = (t_k.max(1.0), p_pa.max(1.0), tc.max(1.0), pc.max(1.0));
    let (a0, b) = (0.45724 * R * R * tc * tc / pc, 0.07780 * R * tc / pc);
    let kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega * omega;
    let alpha = (1.0 + kappa * (1.0 - (t / tc).sqrt())).powi(2);
    let (aa, bb) = (a0 * alpha * p / (R * t).powi(2), b * p / (R * t));
    let (c2, c1, c0) = (-(1.0 - bb), aa - 2.0 * bb - 3.0 * bb * bb, -(aa * bb - bb * bb - bb.powi(3)));
    let (p_dep, q_dep) = (c1 - c2 * c2 / 3.0, 2.0 * c2.powi(3) / 27.0 - c2 * c1 / 3.0 + c0);
    let disc = (q_dep * 0.5).powi(2) + (p_dep / 3.0).powi(3);
    let z = if disc >= 0.0 {
        let s = disc.sqrt();
        (-q_dep * 0.5 + s).cbrt() + (-q_dep * 0.5 - s).cbrt() - c2 / 3.0
    } else {
        let r = (-p_dep / 3.0).sqrt();
        let phi = (-q_dep * 0.5 / r.powi(3)).clamp(-1.0, 1.0).acos();
        [0.0, 2.0, 4.0].into_iter().map(|k| 2.0 * r * ((phi + k * std::f64::consts::PI) / 3.0).cos() - c2 / 3.0).fold(f64::NEG_INFINITY, f64::max)
    };
    p * (mw * 1e-3) / (z.max(1e-4) * R * t)
}

pub fn eval_law_point(prop: &MaterialPropertySpec, x: f64) -> f64 {
    match prop.law {
        PropertyLawKind::Constant => prop.constant_value,
        PropertyLawKind::Sutherland => {
            let (mu0, t0, s, t) = (prop.coeff("mu0", 1.716e-5), prop.coeff("t0", 273.15), prop.coeff("s", 110.4), x.max(1.0));
            mu0 * (t / t0.max(1.0)).powf(1.5) * (t0 + s) / (t + s).max(1e-6)
        }
        PropertyLawKind::Nasa7 => {
            let r_sp = 8314.462618 / prop.coeff("mw", 28.966).max(1.0);
            let (a0, a1, a2, a3, a4) = (prop.coeff("a0", 3.5683962), prop.coeff("a1", -6.78729429e-4), prop.coeff("a2", 1.55371476e-6), prop.coeff("a3", -3.2993706e-12), prop.coeff("a4", -4.66395387e-13));
            r_sp * (a0 + x * (a1 + x * (a2 + x * (a3 + x * a4))))
        }
        PropertyLawKind::PengRobinson => solve_peng_robinson_rho(x, prop.coeff("p_pa", 101325.0), prop.coeff("tc", 132.63), prop.coeff("pc", 3.786e6), prop.coeff("omega", 0.035), prop.coeff("mw", 28.966)),
        PropertyLawKind::CarreauYasuda => {
            let (e0, ei, lam, a, n) = (prop.coeff("eta0", 0.056), prop.coeff("eta_inf", 0.00345), prop.coeff("lambda", 3.313), prop.coeff("a", 2.0).max(1e-3), prop.coeff("n", 0.3568));
            ei + (e0 - ei) * (1.0 + (lam * x.max(0.0)).powf(a)).powf((n - 1.0) / a)
        }
        PropertyLawKind::YeohHyperelastic => {
            let lam = x.max(0.05);
            let d = lam * lam + 2.0 / lam - 3.0;
            2.0 * (lam - 1.0 / (lam * lam)) * (prop.coeff("c10", 1.2e5) + 2.0 * prop.coeff("c20", -1.5e4) * d + 3.0 * prop.coeff("c30", 3.0e3) * d * d)
        }
        PropertyLawKind::OgdenHyperelastic => {
            let lam = x.max(0.05);
            let (m1, a1, m2, a2) = (prop.coeff("mu1", 4.0e5), prop.coeff("alpha1", 1.3), prop.coeff("mu2", 1.5e4), prop.coeff("alpha2", 5.0));
            (m1 / lam) * (lam.powf(a1) - lam.powf(-0.5 * a1)) + (m2 / lam) * (lam.powf(a2) - lam.powf(-0.5 * a2))
        }
        PropertyLawKind::PronyViscoelastic => {
            let (g0, g1, t1, g2, t2, t) = (prop.coeff("g0", 2.0e6), prop.coeff("g1", 0.35), prop.coeff("tau1", 1.2).max(1e-9), prop.coeff("g2", 0.25), prop.coeff("tau2", 6.0).max(1e-9), x.max(0.0));
            g0 * ((1.0 - g1 - g2) + g1 * (-t / t1).exp() + g2 * (-t / t2).exp())
        }
        PropertyLawKind::JohnsonCookPlasticity => {
            let (a, b, n, c, ed0, ed) = (prop.coeff("a", 3.5e8), prop.coeff("b", 2.75e8), prop.coeff("n", 0.36), prop.coeff("c", 0.022), prop.coeff("eps_dot_0", 1.0).max(1e-9), prop.coeff("eps_dot", 1.0));
            (a + b * x.max(0.0).powf(n)) * (1.0 + c * (ed / ed0).max(1.0).ln())
        }
        PropertyLawKind::JcaPoroacoustic => {
            let (phi, sigma, ai, lv) = (prop.coeff("phi", 0.94).clamp(0.01, 0.999), prop.coeff("sigma", 2.2e4).max(1.0), prop.coeff("alpha_inf", 1.08).max(1.0), prop.coeff("lambda_v", 6.5e-5).max(1e-9));
            let (rho0, mu, omega) = (1.204_f64, 1.825e-5_f64, (2.0 * std::f64::consts::PI * x.max(1.0)).max(1.0));
            let g_im = 4.0 * ai * ai * mu * rho0 * omega / (sigma * sigma * lv * lv * phi * phi);
            let mag = (1.0 + g_im * g_im).sqrt();
            let (sq_re, sq_im, k) = ((0.5 * (mag + 1.0)).sqrt(), (0.5 * (mag - 1.0)).sqrt(), sigma * phi / (omega * rho0 * ai));
            (ai * rho0 / phi) * ((1.0 + k * sq_im).powi(2) + (k * sq_re).powi(2)).sqrt()
        }
        PropertyLawKind::OrthotropicConductivity => {
            let (s, c) = x.to_radians().sin_cos();
            prop.coeff("k11", 45.0) * c * c + prop.coeff("k22", 6.5) * s * s
        }
        PropertyLawKind::CustomExpression => match prop.explainer_key.as_str() {
            "arrhenius" => prop.coeff("a_pre", 1e6) * (-prop.coeff("ea_kj", 84.0) * 1e3 / (8.314462618 * x.max(1.0))).exp(),
            "creep_norton" => prop.coeff("c1", 1e-12) * x.max(0.0).powf(prop.coeff("n_exp", 4.5)),
            "fatigue_sn" => prop.coeff("sigma_f", 9e8) * (10.0_f64.powf(x)).powf(prop.coeff("b_exp", -0.09)),
            "czm" => { let r = (x.max(0.0) / prop.coeff("delta_c", 0.05).max(1e-6)).clamp(0.0, 1.0); prop.coeff("t_max", 4.5e7) * r * (1.0 - r) * 4.0 }
            "magnetic_bh" => prop.coeff("b_sat", 1.65) * (x / prop.coeff("h_knee", 450.0).max(1.0)).tanh(),
            "solidification_mushy" => { let ts = prop.coeff("t_sol", 855.0); ((x - ts) / (prop.coeff("t_liq", 933.0) - ts).max(1e-6)).clamp(0.0, 1.0) }
            "battery_abuse" => prop.coeff("q_ref", 1.2e6) * (-prop.coeff("ea_kj", 120.0) * 1e3 / (8.314462618 * x.max(1.0))).exp(),
            "tsai_wu" => (x / prop.coeff("xt", 1500.0).max(1.0)).powi(2),
            _ => prop.constant_value,
        },
    }
}

pub fn evaluate_property_curve(prop: &MaterialPropertySpec, x_min: f64, x_max: f64, n: usize) -> (Vec<(f64, f64)>, Option<String>) {
    let count = n.max(2);
    let (lo, hi) = if x_max > x_min { (x_min, x_max) } else { (x_min, x_min + 1.0) };
    let dx = (hi - lo) / (count - 1) as f64;
    if prop.mode == PropertyInputMode::Tabular {
        if let Some(err) = validate_table_monotonic(&prop.table_rows) { return (Vec::new(), Some(err)); }
        let warn = (lo < prop.table_rows[0].0 || hi > prop.table_rows[prop.table_rows.len() - 1].0).then(|| "Clamped outside tabular domain".into());
        return ((0..count).map(|i| { let x = lo + dx * i as f64; (x, eval_table(&prop.table_rows, prop.interp_mode, x)) }).collect(), warn);
    }
    ((0..count).map(|i| { let x = lo + dx * i as f64; (x, if prop.mode == PropertyInputMode::Constant { prop.constant_value } else { eval_law_point(prop, x) }) }).collect(), None)
}

fn ols_fit(design: &[Vec<f64>], target: &[f64]) -> Option<Vec<f64>> {
    let m = design.first()?.len();
    let (mut a, mut b) = (vec![vec![0.0; m]; m], vec![0.0; m]);
    for (row, &y) in design.iter().zip(target.iter()) {
        for i in 0..m { b[i] += row[i] * y; for j in 0..m { a[i][j] += row[i] * row[j]; } }
    }
    for i in 0..m { a[i][i] += 1e-12; }
    for i in 0..m {
        let piv = (i..m).max_by(|&r1, &r2| a[r1][i].abs().total_cmp(&a[r2][i].abs()))?;
        if a[piv][i].abs() < 1e-18 { return None; }
        a.swap(i, piv); b.swap(i, piv);
        for r in (i + 1)..m {
            let f = a[r][i] / a[i][i];
            for c in i..m { a[r][c] -= f * a[i][c]; }
            b[r] -= f * b[i];
        }
    }
    let mut x = vec![0.0; m];
    for i in (0..m).rev() { x[i] = (b[i] - ((i + 1)..m).map(|c| a[i][c] * x[c]).sum::<f64>()) / a[i][i]; }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

fn r2_rmse(obs: &[f64], pred: &[f64]) -> (f64, f64) {
    let n = obs.len().max(1) as f64;
    let mean = obs.iter().sum::<f64>() / n;
    let ss_res: f64 = obs.iter().zip(pred.iter()).map(|(y, yp)| (y - yp).powi(2)).sum();
    let ss_tot: f64 = obs.iter().map(|y| (y - mean).powi(2)).sum();
    (if ss_tot < 1e-24 { if ss_res < 1e-24 { 1.0 } else { 0.0 } } else { 1.0 - ss_res / ss_tot }, (ss_res / n).sqrt())
}

/// Runs ordinary least-squares auto-fit against `prop.experiment_rows`.
pub fn run_experiment_auto_fit(prop: &mut MaterialPropertySpec) {
    if prop.experiment_rows.len() < 2 {
        prop.fit_result = Some(FitResult { r_squared: 0.0, rmse: 0.0, stability_ok: false, stability_note: "Need at least 2 experiment points".into(), fitted_curve: Vec::new(), fitted_params: Vec::new() });
        return;
    }
    let rows = prop.experiment_rows.clone();
    let obs: Vec<f64> = rows.iter().map(|r| r.1).collect();
    let (mut fitted_params, mut stability_ok, mut stability_note) = (Vec::new(), true, "Stable".to_string());
    let pred: Vec<f64> = match prop.law {
        PropertyLawKind::YeohHyperelastic => {
            let valid: Vec<(f64, f64)> = rows.iter().copied().filter(|(l, _)| *l > 1.0 + 1e-4).collect();
            let src = if valid.len() >= 3 { valid } else { rows.clone() };
            let design: Vec<Vec<f64>> = src.iter().map(|&(l, _)| { let d = l * l + 2.0 / l - 3.0; vec![1.0, 2.0 * d, 3.0 * d * d] }).collect();
            let tgt: Vec<f64> = src.iter().map(|&(l, s)| s / (2.0 * (l - 1.0 / (l * l))).max(1e-9)).collect();
            if let Some(c) = ols_fit(&design, &tgt) {
                for (k, v) in [("c10", c[0]), ("c20", c[1]), ("c30", c[2])] { prop.set_coeff(k, v); fitted_params.push((k.into(), v)); }
                stability_ok = c[0] > 0.0 && rows.windows(2).all(|w| w[1].1 >= w[0].1 - 1e-6);
                if !stability_ok { stability_note = "Drucker check warning: c10 <= 0 or non-monotonic stress".into(); }
            }
            rows.iter().map(|&(x, _)| eval_law_point(prop, x)).collect()
        }
        PropertyLawKind::Sutherland => {
            let design: Vec<Vec<f64>> = rows.iter().map(|&(t, _)| vec![t.max(1.0), 1.0]).collect();
            let tgt: Vec<f64> = rows.iter().map(|&(t, mu)| t.max(1.0).powf(1.5) / mu.max(1e-12)).collect();
            if let Some(c) = ols_fit(&design, &tgt) {
                let (s, t0) = ((c[1] / c[0]).max(0.0), prop.coeff("t0", 273.15));
                let mu0 = t0.powf(1.5) / (c[0] * (t0 + s)).max(1e-12);
                prop.set_coeff("mu0", mu0); prop.set_coeff("s", s);
                fitted_params = vec![("mu0".into(), mu0), ("s".into(), s)];
                stability_ok = mu0 > 0.0 && s >= 0.0;
            }
            rows.iter().map(|&(x, _)| eval_law_point(prop, x)).collect()
        }
        PropertyLawKind::Nasa7 => {
            let r_sp = 8314.462618 / prop.coeff("mw", 28.966).max(1.0);
            let deg = (rows.len() - 1).min(4);
            let design: Vec<Vec<f64>> = rows.iter().map(|&(t, _)| (0..=deg).map(|k| (t / 1000.0).powi(k as i32)).collect()).collect();
            let tgt: Vec<f64> = obs.iter().map(|cp| cp / r_sp).collect();
            if let Some(c) = ols_fit(&design, &tgt) {
                for k in 0..5 {
                    let ak = c.get(k).copied().unwrap_or(0.0) / 1000.0_f64.powi(k as i32);
                    prop.set_coeff(&format!("a{k}"), ak); fitted_params.push((format!("a{k}"), ak));
                }
            }
            rows.iter().map(|&(x, _)| eval_law_point(prop, x)).collect()
        }
        PropertyLawKind::PronyViscoelastic => {
            if rows.iter().all(|r| r.1 > 0.0) {
                let design: Vec<Vec<f64>> = rows.iter().map(|&(t, _)| vec![1.0, t]).collect();
                let tgt: Vec<f64> = obs.iter().map(|y| y.ln()).collect();
                if let Some(c) = ols_fit(&design, &tgt) {
                    let (g0, tau1) = (c[0].exp(), (-1.0 / c[1].min(-1e-6)).max(1e-6));
                    for (k, v) in [("g0", g0), ("g1", 1.0), ("g2", 0.0), ("tau1", tau1)] { prop.set_coeff(k, v); }
                    fitted_params = vec![("g0".into(), g0), ("tau1".into(), tau1)];
                }
            }
            rows.iter().map(|&(x, _)| eval_law_point(prop, x)).collect()
        }
        _ => {
            let x_min = rows.iter().map(|r| r.0).fold(f64::INFINITY, f64::min);
            let span = (rows.iter().map(|r| r.0).fold(f64::NEG_INFINITY, f64::max) - x_min).max(1e-9);
            let deg = (rows.len() - 1).min(2);
            let design: Vec<Vec<f64>> = rows.iter().map(|&(x, _)| (0..=deg).map(|k| ((x - x_min) / span).powi(k as i32)).collect()).collect();
            if let Some(c) = ols_fit(&design, &obs) {
                fitted_params = c.iter().enumerate().map(|(k, ck)| (format!("p{k}"), *ck)).collect();
                if prop.law == PropertyLawKind::Constant { prop.constant_value = obs.iter().sum::<f64>() / obs.len() as f64; }
                rows.iter().map(|&(x, _)| c.iter().enumerate().map(|(k, ck)| ck * ((x - x_min) / span).powi(k as i32)).sum()).collect()
            } else { stability_ok = false; stability_note = "Singular OLS matrix".into(); obs.clone() }
        }
    };
    let (r_squared, rmse) = r2_rmse(&obs, &pred);
    prop.mode = PropertyInputMode::ExperimentFit;
    prop.fit_result = Some(FitResult { r_squared, rmse, stability_ok, stability_note, fitted_curve: rows.iter().map(|r| r.0).zip(pred).collect(), fitted_params });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn csv_parse_delimiters_and_monotonicity_check() {
        let parsed = parse_xy_pairs_csv("x,y\n100\t1.0\n200;2.5\n300,4.0\n400 5.5").unwrap();
        assert_eq!(parsed.len(), 4);
        assert!(validate_table_monotonic(&parsed).is_none());
        assert!(validate_table_monotonic(&[(1.0, 2.0), (1.0, 3.0), (2.0, 4.0)]).is_some());
    }

    #[test]
    fn sutherland_and_peng_robinson_evaluation() {
        let mu = make_prop("viscosity", "Viscosity", "Pa-s", "T [K]", PropertyLawKind::Sutherland, 1.8e-5, vec![("mu0", 1.716e-5), ("t0", 273.15), ("s", 110.4)], ModelSupportBadge::NativeCpp20Gpu, "sutherland", 200.0, 1000.0);
        let (curve, warn) = evaluate_property_curve(&mu, 273.15, 600.0, 5);
        assert!(warn.is_none() && (curve[0].1 - 1.716e-5).abs() < 1e-8 && curve[4].1 > curve[0].1);
        let pr = make_prop("density", "Density", "kg/m^3", "T [K]", PropertyLawKind::PengRobinson, 1.2, vec![("tc", 132.63), ("pc", 3.786e6), ("omega", 0.035), ("mw", 28.966), ("p_pa", 101325.0)], ModelSupportBadge::OpenFoam, "peng_robinson", 250.0, 500.0);
        let rho300 = eval_law_point(&pr, 300.0);
        assert!((rho300 - 1.177).abs() < 0.03, "rho300={rho300}");
    }

    #[test]
    fn experiment_auto_fit_achieves_high_r_squared() {
        let mut yeoh = make_prop("yeoh_stress", "Yeoh", "Pa", "lambda [-]", PropertyLawKind::YeohHyperelastic, 0.0, vec![("c10", 1.2e5), ("c20", -1.5e4), ("c30", 3.0e3)], ModelSupportBadge::ExportSpec, "yeoh", 1.0, 2.2);
        let truth = yeoh.clone();
        yeoh.experiment_rows = (1..=8).map(|i| { let l = 1.0 + 0.15 * i as f64; (l, eval_law_point(&truth, l)) }).collect();
        for (k, v) in [("c10", 1.0), ("c20", 0.0), ("c30", 0.0)] { yeoh.set_coeff(k, v); }
        run_experiment_auto_fit(&mut yeoh);
        let fit = yeoh.fit_result.as_ref().unwrap();
        assert!(fit.r_squared > 0.98 && fit.stability_ok, "r2={}", fit.r_squared);
        assert!((yeoh.coeff("c10", 0.0) - 1.2e5).abs() < 1e2);
    }

    #[test]
    fn rve_halpin_tsai_and_kozeny_carman_math() {
        let st = MaterialStudioState::default();
        let rve = st.compute_rve_preview();
        assert!(rve.e1_gpa > rve.e2_gpa && rve.e2_gpa > st.sim_lab.e_matrix_gpa);
        assert!(rve.k_tensor[0] > rve.k_tensor[1] && rve.k_tensor[2].abs() < 1e-12);
        let expected_kd = (1e-3_f64.powi(2) * 0.4_f64.powi(3)) / (180.0 * 0.6_f64.powi(2));
        assert!((rve.k_darcy_m2 - expected_kd).abs() < 1e-15);
    }

    #[test]
    fn compatibility_traffic_light_warns_for_inactive_modules() {
        let mut st = MaterialStudioState::default();
        let air = MaterialEntry { name: "Air".into(), category: "gas".into(), density: 1.204, viscosity: Some(1.825e-5), specific_heat: 1005.0, thermal_conductivity: 0.0257, molecular_weight: 28.966, prandtl_number: Some(0.71), has_nasa_poly: true };
        st.hydrate_from_entries(&[air]);
        assert!(!st.check_active_module_compatibility(&["Viscous".into()]).is_empty());
        assert!(st.check_active_module_compatibility(&["Viscous".into(), "Energy".into()]).is_empty());
    }
}
