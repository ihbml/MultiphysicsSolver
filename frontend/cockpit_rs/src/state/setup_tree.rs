//! Setup tree state, boundary-condition configs, cell zones, report definitions,
//! initialization, solver settings, and design-point parameter bindings.

use std::collections::{BTreeMap, BTreeSet};

use crate::state::PatchEntry;

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum TreeNodeId {
    GeometryBodies,
    NamedSelections,
    CoordSystems,
    MeshGlobal,
    MeshInflation,
    MeshRefinementZones,
    MeshQuality,
    SetupGeneral,
    Model(String),
    MaterialsOverview,
    CellZone(String),
    PatchBc(u32),
    MeshInterfaces,
    DynamicMesh,
    OperatingConditions,
    NamedExpressions,
    SolMethods,
    SolControls,
    SolReportDefs,
    SolMonitors,
    SolCellRegisters,
    SolInit,
    SolActivities,
    SolRun,
    ResSurfaces,
    ResGraphics,
    ResPlots,
    ResReports,
}

impl TreeNodeId {
    pub fn title(&self) -> String {
        match self {
            Self::GeometryBodies => "Geometry Bodies".into(),
            Self::NamedSelections => "Named Selections".into(),
            Self::CoordSystems => "Coordinate Systems".into(),
            Self::MeshGlobal => "Global Mesh".into(),
            Self::MeshInflation => "Boundary Layer Inflation".into(),
            Self::MeshRefinementZones => "Refinement Zones".into(),
            Self::MeshQuality => "Mesh Quality".into(),
            Self::SetupGeneral => "General Setup".into(),
            Self::Model(name) => format!("Model: {name}"),
            Self::MaterialsOverview => "Materials".into(),
            Self::CellZone(name) => format!("Cell Zone: {name}"),
            Self::PatchBc(id) => format!("Boundary Patch #{id}"),
            Self::MeshInterfaces => "Mesh Interfaces".into(),
            Self::DynamicMesh => "Dynamic Mesh".into(),
            Self::OperatingConditions => "Operating Conditions".into(),
            Self::NamedExpressions => "Named Expressions".into(),
            Self::SolMethods => "Solution Methods".into(),
            Self::SolControls => "Solution Controls".into(),
            Self::SolReportDefs => "Report Definitions".into(),
            Self::SolMonitors => "Monitors".into(),
            Self::SolCellRegisters => "Cell Registers".into(),
            Self::SolInit => "Initialization".into(),
            Self::SolActivities => "Calculation Activities".into(),
            Self::SolRun => "Run Calculation".into(),
            Self::ResSurfaces => "Derived Surfaces".into(),
            Self::ResGraphics => "Graphics & Contours".into(),
            Self::ResPlots => "Plots".into(),
            Self::ResReports => "Result Reports".into(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TaskPageDockMode {
    #[default]
    SideBySide,
    Stacked,
}

#[derive(Debug, Clone)]
pub struct PatchBcConfig {
    pub patch_id: u32,
    pub patch_name: String,
    pub flow_bc_kind: String,
    pub velocity_mag_ms: f64,
    pub velocity_vec_ms: [f64; 3],
    pub mass_flow_kgs: f64,
    pub gauge_pressure_pa: f64,
    pub wall_roughness_ks_m: f64,
    pub wall_roughness_cs: f64,
    pub turb_spec_method: String,
    pub turb_intensity_pct: f64,
    pub turb_length_scale_m: f64,
    pub turb_hyd_diam_m: f64,
    pub thermal_bc_mode: String,
    pub wall_temp_k: f64,
    pub heat_flux_w_m2: f64,
    pub h_conv_w_m2k: f64,
    pub t_free_stream_k: f64,
    pub ext_emissivity: f64,
    pub t_ext_rad_k: f64,
    pub r_contact_m2kw: f64,
    pub shell_conduction_enabled: bool,
    pub shell_thickness_m: f64,
    pub shell_layers: u32,
    pub shell_k_wm_k: f64,
    pub internal_heat_gen_w_m3: f64,
    pub rad_emissivity: f64,
    pub rad_diffuse_frac: f64,
    pub species_mass_fracs: Vec<(String, f64)>,
    pub multiphase_alpha: f64,
    pub dpm_bc: String,
    pub spatial_rule_dsl: Option<String>,
}

impl PatchBcConfig {
    pub fn from_patch_entry(p: &PatchEntry) -> Self {
        let bc_lc = p.bc_type.to_ascii_lowercase();
        let name_lc = p.name.to_ascii_lowercase();
        let flow_bc_kind = if bc_lc.contains("mass") { "mass_flow_inlet" }
            else if bc_lc.contains("inlet") || bc_lc.contains("inflow") { "velocity_inlet" }
            else if bc_lc.contains("outlet") || bc_lc.contains("outflow") { "pressure_outlet" }
            else if bc_lc.contains("sym") { "symmetry" }
            else if bc_lc.contains("cyclic") || bc_lc.contains("ami") { "cyclic_ami" }
            else if bc_lc.contains("moving") { "moving_wall" }
            else { "no_slip_wall" };
        let thermal_bc_mode = if name_lc.contains("cht") || name_lc.contains("blade") {
            "Coupled (CHT)"
        } else {
            "Temperature"
        };
        let dpm_bc = match flow_bc_kind {
            "velocity_inlet" | "mass_flow_inlet" | "pressure_outlet" => "escape",
            _ => "reflect",
        };
        Self {
            patch_id: p.id, patch_name: p.name.clone(), flow_bc_kind: flow_bc_kind.into(),
            velocity_mag_ms: if flow_bc_kind == "velocity_inlet" { 15.0 } else { 0.0 },
            velocity_vec_ms: if flow_bc_kind == "velocity_inlet" { [15.0, 0.0, 0.0] } else { [0.0; 3] },
            mass_flow_kgs: if flow_bc_kind == "mass_flow_inlet" { 0.1 } else { 0.0 },
            gauge_pressure_pa: 0.0, wall_roughness_ks_m: 0.0, wall_roughness_cs: 0.5,
            turb_spec_method: "Intensity and Hydraulic Diameter".into(),
            turb_intensity_pct: 5.0, turb_length_scale_m: 0.007, turb_hyd_diam_m: 0.1,
            thermal_bc_mode: thermal_bc_mode.into(), wall_temp_k: 300.0, heat_flux_w_m2: 0.0,
            h_conv_w_m2k: 10.0, t_free_stream_k: 300.0, ext_emissivity: 0.85, t_ext_rad_k: 300.0,
            r_contact_m2kw: 0.0, shell_conduction_enabled: false, shell_thickness_m: 0.001,
            shell_layers: 1, shell_k_wm_k: 16.2, internal_heat_gen_w_m3: 0.0,
            rad_emissivity: 0.85, rad_diffuse_frac: 1.0, species_mass_fracs: Vec::new(),
            multiphase_alpha: 0.0, dpm_bc: dpm_bc.into(), spatial_rule_dsl: None,
        }
    }
}

#[derive(Debug, Clone)]
pub struct CellZoneConfig {
    pub name: String,
    pub kind: String,
    pub material: String,
    pub mrf_enabled: bool,
    pub mrf_rpm: f64,
    pub mrf_axis: [f64; 3],
    pub mrf_origin: [f64; 3],
    pub porous_enabled: bool,
    pub darcy_d: [f64; 3],
    pub forchheimer_f: [f64; 3],
    pub heat_source_w_m3: f64,
    pub fixed_values_enabled: bool,
    pub battery_role: String,
}

impl CellZoneConfig {
    fn new_default(name: &str, kind: &str, material: &str) -> Self {
        Self {
            name: name.into(), kind: kind.into(), material: material.into(),
            mrf_enabled: false, mrf_rpm: 0.0, mrf_axis: [0.0, 0.0, 1.0], mrf_origin: [0.0; 3],
            porous_enabled: false, darcy_d: [0.0; 3], forchheimer_f: [0.0; 3],
            heat_source_w_m3: 0.0, fixed_values_enabled: false, battery_role: "None".into(),
        }
    }
}

#[derive(Debug, Clone)]
pub struct ReportDefinitionEntry {
    pub name: String,
    pub kind: String,
    pub targets: Vec<String>,
    pub field: String,
    pub direction: [f64; 3],
    pub report_plot: bool,
    pub report_file: bool,
    pub stop_enabled: bool,
    pub stop_std_tol: f64,
    pub stop_window_iters: u32,
    pub valid: bool,
}

#[derive(Debug, Clone)]
pub struct RegionPatchRule {
    pub zone_or_register: String,
    pub field: String,
    pub value: f64,
}

#[derive(Debug, Clone)]
pub struct InitConfig {
    pub method: String,
    pub ref_zone: String,
    pub init_p_pa: f64,
    pub init_u_ms: [f64; 3],
    pub init_t_k: f64,
    pub init_k: f64,
    pub init_omega: f64,
    pub warmstart_ip_path: String,
    pub region_patches: Vec<RegionPatchRule>,
}

impl Default for InitConfig {
    fn default() -> Self {
        Self {
            method: "hybrid".into(), ref_zone: "fluid_domain".into(),
            init_p_pa: 0.0, init_u_ms: [0.0; 3], init_t_k: 300.0,
            init_k: 0.05, init_omega: 100.0,
            warmstart_ip_path: String::new(), region_patches: Vec::new(),
        }
    }
}

#[derive(Debug, Clone)]
pub struct SolutionSettings {
    pub coupling_scheme: String,
    pub grad_scheme: String,
    pub momentum_scheme: String,
    pub energy_scheme: String,
    pub turb_scheme: String,
    pub time_formulation: String,
    pub harmonic_modes: u32,
    pub non_ortho_correctors: u32,
    pub urf_p: f64,
    pub urf_u: f64,
    pub urf_t: f64,
    pub urf_k: f64,
    pub urf_omega: f64,
    pub urf_rho: f64,
    pub pseudo_cfl: f64,
    pub linear_solver: String,
    pub hardware_backend: String,
    pub autosave_every: u32,
    pub convergence_check_enabled: bool,
}

impl Default for SolutionSettings {
    fn default() -> Self {
        Self {
            coupling_scheme: "Coupled".into(), grad_scheme: "Least Squares Cell Based".into(),
            momentum_scheme: "Second Order Upwind".into(), energy_scheme: "Second Order Upwind".into(),
            turb_scheme: "Second Order Upwind".into(), time_formulation: "Steady".into(),
            harmonic_modes: 0, non_ortho_correctors: 2,
            urf_p: 0.3, urf_u: 0.7, urf_t: 0.9, urf_k: 0.8, urf_omega: 0.8, urf_rho: 1.0,
            pseudo_cfl: 50.0, linear_solver: "GAMG / BiCGSTAB".into(),
            hardware_backend: "Auto (CPU/GPU)".into(), autosave_every: 100,
            convergence_check_enabled: true,
        }
    }
}

#[derive(Debug, Clone)]
pub struct ParamBinding {
    pub id: String,
    pub label: String,
    pub unit: String,
    pub base_value: f64,
    pub min_value: f64,
    pub max_value: f64,
}

#[derive(Debug, Clone)]
pub struct DesignPointRow {
    pub name: String,
    pub inputs: Vec<(String, f64)>,
    pub cd_counts: f64,
    pub dp0_loss_pct: f64,
    pub tmax_k: f64,
    pub mass_kg: f64,
    pub status: String,
}

pub struct SetupTreeState {
    pub filter_query: String,
    pub focus_filter_requested: bool,
    pub selected: TreeNodeId,
    pub dock_mode: TaskPageDockMode,
    pub dock_mode_user_override: bool,
    pub tree_collapsed: bool,
    pub details_collapsed: bool,
    pub patch_bcs: BTreeMap<u32, PatchBcConfig>,
    pub cell_zones: Vec<CellZoneConfig>,
    pub report_defs: Vec<ReportDefinitionEntry>,
    pub init_cfg: InitConfig,
    pub solution: SolutionSettings,
    pub param_bindings: Vec<ParamBinding>,
    pub design_points: Vec<DesignPointRow>,
    pub named_expressions: Vec<(String, String, String)>,
    pub cell_registers: Vec<(String, String)>,
    pub pending_scroll_to_selected: bool,
    pub dirty: bool,
}

impl Default for SetupTreeState {
    fn default() -> Self {
        let cell_zones = vec![
            CellZoneConfig::new_default("fluid_domain", "fluid", "Air"),
            CellZoneConfig::new_default("solid_blade", "solid", "Steel_1.4301"),
        ];
        let report_defs = vec![
            ReportDefinitionEntry {
                name: "report-cd".into(), kind: "force".into(), targets: vec!["solid_blade".into()],
                field: "Cd".into(), direction: [1.0, 0.0, 0.0], report_plot: true, report_file: true,
                stop_enabled: true, stop_std_tol: 1e-4, stop_window_iters: 50, valid: true,
            },
            ReportDefinitionEntry {
                name: "report-mass-balance".into(), kind: "flux".into(),
                targets: vec!["inlet".into(), "outlet".into()], field: "massFlowRate".into(),
                direction: [0.0; 3], report_plot: true, report_file: false,
                stop_enabled: true, stop_std_tol: 1e-5, stop_window_iters: 50, valid: true,
            },
            ReportDefinitionEntry {
                name: "report-tmax".into(), kind: "volume_integral".into(),
                targets: vec!["solid_blade".into()], field: "T_max".into(),
                direction: [0.0; 3], report_plot: true, report_file: true,
                stop_enabled: false, stop_std_tol: 1e-2, stop_window_iters: 50, valid: true,
            },
        ];
        let design_points = vec![DesignPointRow {
            name: "DP0".into(), inputs: Vec::new(), cd_counts: 0.0, dp0_loss_pct: 0.0,
            tmax_k: 0.0, mass_kg: 0.0, status: "Baseline".into(),
        }];
        Self {
            filter_query: String::new(), focus_filter_requested: false,
            selected: TreeNodeId::SetupGeneral, dock_mode: TaskPageDockMode::SideBySide,
            dock_mode_user_override: false, tree_collapsed: false, details_collapsed: false,
            patch_bcs: BTreeMap::new(), cell_zones, report_defs,
            init_cfg: InitConfig::default(), solution: SolutionSettings::default(),
            param_bindings: Vec::new(), design_points,
            named_expressions: vec![("inlet_profile".into(), "15.0 * (1.0 - (y / 0.1)^2)".into(), "m/s".into())],
            cell_registers: vec![("near_wall_refinement".into(), "yPlus > 1.0".into())],
            pending_scroll_to_selected: false, dirty: false,
        }
    }
}

impl SetupTreeState {
    /// Synchronizes `patch_bcs` with live surface patches while preserving user edits.
    pub fn sync_patch_bcs(&mut self, patches: &[PatchEntry]) {
        let live_ids: BTreeSet<u32> = patches.iter().map(|p| p.id).collect();
        let before_len = self.patch_bcs.len();
        self.patch_bcs.retain(|id, _| live_ids.contains(id));
        if self.patch_bcs.len() != before_len { self.dirty = true; }
        for p in patches {
            if let Some(existing) = self.patch_bcs.get_mut(&p.id) {
                if existing.patch_name != p.name {
                    existing.patch_name = p.name.clone();
                    self.dirty = true;
                }
            } else {
                self.patch_bcs.insert(p.id, PatchBcConfig::from_patch_entry(p));
                self.dirty = true;
            }
        }
    }

    pub fn is_param_bound(&self, id: &str) -> bool {
        self.param_bindings.iter().any(|b| b.id == id)
    }

    /// Toggles a parameter binding and propagates additions/removals across all design points.
    /// Returns `true` if bound after the call, `false` if unbound.
    pub fn toggle_param_binding(&mut self, id: &str, label: &str, unit: &str, val: f64) -> bool {
        self.dirty = true;
        if let Some(idx) = self.param_bindings.iter().position(|b| b.id == id) {
            self.param_bindings.remove(idx);
            for dp in &mut self.design_points { dp.inputs.retain(|(k, _)| k != id); }
            return false;
        }
        let (min_value, max_value) = if val > 0.0 { (val * 0.5, val * 1.5) }
            else if val < 0.0 { (val * 1.5, val * 0.5) }
            else { (-1.0, 1.0) };
        self.param_bindings.push(ParamBinding {
            id: id.into(), label: label.into(), unit: unit.into(),
            base_value: val, min_value, max_value,
        });
        for dp in &mut self.design_points { dp.inputs.push((id.into(), val)); }
        true
    }

    pub fn add_design_point(&mut self) {
        let next_idx = self.design_points.iter()
            .filter_map(|dp| dp.name.strip_prefix("DP").and_then(|s| s.parse::<usize>().ok()))
            .max()
            .map_or(self.design_points.len(), |m| m + 1);
        let inputs = self.param_bindings.iter().map(|b| (b.id.clone(), b.base_value)).collect();
        self.design_points.push(DesignPointRow {
            name: format!("DP{next_idx}"), inputs, cd_counts: 0.0, dp0_loss_pct: 0.0,
            tmax_k: 0.0, mass_kg: 0.0, status: "OutOfDate".into(),
        });
        self.dirty = true;
    }

    pub fn add_report_def(&mut self, kind: &str) {
        let norm_kind = match kind.to_ascii_lowercase().as_str() {
            "force" => "force",
            "volume_integral" => "volume_integral",
            "flux" => "flux",
            _ => "surface_integral",
        };
        let mut idx = self.report_defs.len() + 1;
        let mut name = format!("report-{norm_kind}-{idx}");
        while self.report_defs.iter().any(|r| r.name == name) {
            idx += 1;
            name = format!("report-{norm_kind}-{idx}");
        }
        let field = match norm_kind {
            "force" => "Cd",
            "volume_integral" => "T",
            "flux" => "massFlowRate",
            _ => "p",
        };
        let targets: Vec<String> = match norm_kind {
            "volume_integral" => self.cell_zones.first().map(|z| z.name.clone()).into_iter().collect(),
            _ => self.patch_bcs.values().next().map(|p| p.patch_name.clone()).into_iter().collect(),
        };
        let valid = !targets.is_empty();
        self.report_defs.push(ReportDefinitionEntry {
            name, kind: norm_kind.into(), targets, field: field.into(),
            direction: if norm_kind == "force" { [1.0, 0.0, 0.0] } else { [0.0; 3] },
            report_plot: true, report_file: false, stop_enabled: false,
            stop_std_tol: 1e-4, stop_window_iters: 50, valid,
        });
        self.dirty = true;
    }

    pub fn node_from_cli(name: &str, patches: &[PatchEntry]) -> Option<TreeNodeId> {
        let raw = name.trim();
        if raw.is_empty() { return None; }
        let lc = raw.to_ascii_lowercase();
        if let Some(rest) = lc.strip_prefix("model:") {
            let orig = raw["model:".len()..].trim();
            return (!rest.trim().is_empty()).then(|| TreeNodeId::Model(orig.into()));
        }
        if let Some(prefix) = ["cell_zone:", "zone:"].into_iter().find(|p| lc.starts_with(p)) {
            let orig = raw[prefix.len()..].trim();
            return (!orig.is_empty()).then(|| TreeNodeId::CellZone(orig.into()));
        }
        if let Some(prefix) = ["patch:", "bc:"].into_iter().find(|p| lc.starts_with(p)) {
            let target = raw[prefix.len()..].trim();
            if let Ok(id) = target.parse::<u32>() { return Some(TreeNodeId::PatchBc(id)); }
            return patches.iter().find(|p| p.name.eq_ignore_ascii_case(target)).map(|p| TreeNodeId::PatchBc(p.id));
        }
        match lc.replace(['-', ' '], "_").as_str() {
            "geometry" | "geometry_bodies" | "bodies" => Some(TreeNodeId::GeometryBodies),
            "named_selections" => Some(TreeNodeId::NamedSelections),
            "coord_systems" | "csys" => Some(TreeNodeId::CoordSystems),
            "mesh" | "mesh_global" | "global_mesh" => Some(TreeNodeId::MeshGlobal),
            "inflation" | "mesh_inflation" | "boundary_layers" => Some(TreeNodeId::MeshInflation),
            "refinement" | "refinement_zones" | "mesh_refinement_zones" => Some(TreeNodeId::MeshRefinementZones),
            "quality" | "mesh_quality" => Some(TreeNodeId::MeshQuality),
            "setup" | "general" | "setup_general" => Some(TreeNodeId::SetupGeneral),
            "materials" | "materials_overview" => Some(TreeNodeId::MaterialsOverview),
            "interfaces" | "mesh_interfaces" => Some(TreeNodeId::MeshInterfaces),
            "dynamic_mesh" => Some(TreeNodeId::DynamicMesh),
            "operating" | "operating_conditions" => Some(TreeNodeId::OperatingConditions),
            "expressions" | "named_expressions" => Some(TreeNodeId::NamedExpressions),
            "methods" | "sol_methods" | "solution_methods" => Some(TreeNodeId::SolMethods),
            "controls" | "sol_controls" | "solution_controls" => Some(TreeNodeId::SolControls),
            "report_defs" | "sol_report_defs" | "reports" => Some(TreeNodeId::SolReportDefs),
            "monitors" | "sol_monitors" => Some(TreeNodeId::SolMonitors),
            "registers" | "cell_registers" | "sol_cell_registers" => Some(TreeNodeId::SolCellRegisters),
            "init" | "initialization" | "sol_init" => Some(TreeNodeId::SolInit),
            "activities" | "sol_activities" => Some(TreeNodeId::SolActivities),
            "run" | "calculate" | "sol_run" => Some(TreeNodeId::SolRun),
            "surfaces" | "res_surfaces" => Some(TreeNodeId::ResSurfaces),
            "graphics" | "contours" | "res_graphics" => Some(TreeNodeId::ResGraphics),
            "plots" | "res_plots" => Some(TreeNodeId::ResPlots),
            "res_reports" | "results_reports" => Some(TreeNodeId::ResReports),
            "patch_bc" => patches.first().map(|p| TreeNodeId::PatchBc(p.id)),
            "viscous" | "turbulence" | "sst" => Some(TreeNodeId::Model("Viscous".into())),
            "energy" | "thermal" | "cht" => Some(TreeNodeId::Model("Energy".into())),
            "radiation" | "fvdom" => Some(TreeNodeId::Model("Radiation".into())),
            "species" | "chemistry" => Some(TreeNodeId::Model("Species".into())),
            "multiphase" | "vof" => Some(TreeNodeId::Model("Multiphase".into())),
            "dpm" => Some(TreeNodeId::Model("DPM".into())),
            "battery" => Some(TreeNodeId::Model("Battery".into())),
            "solidification" | "melting" => Some(TreeNodeId::Model("Solidification".into())),
            "acoustics" => Some(TreeNodeId::Model("Acoustics".into())),
            "structural" | "fsi" => Some(TreeNodeId::Model("Structural".into())),
            "ewf" => Some(TreeNodeId::Model("EWF".into())),
            "porous" | "hex" => Some(TreeNodeId::Model("Porous".into())),
            "potential" | "electrochem" => Some(TreeNodeId::Model("Potential".into())),
            "vbm" => Some(TreeNodeId::Model("VBM".into())),
            "fiber" => Some(TreeNodeId::Model("Fiber".into())),
            other => {
                if let Some(id_str) = other.strip_prefix("patch") {
                    if let Ok(pid) = id_str.trim_start_matches('_').parse::<u32>() {
                        if patches.iter().any(|p| p.id == pid) {
                            return Some(TreeNodeId::PatchBc(pid));
                        }
                    }
                }
                patches.iter().find(|p| p.name.eq_ignore_ascii_case(raw)).map(|p| TreeNodeId::PatchBc(p.id))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_patch(id: u32, name: &str, bc_type: &str) -> PatchEntry {
        PatchEntry { id, name: name.into(), bc_type: bc_type.into(), visible: true, triangle_count: 100 }
    }

    #[test]
    fn sync_patch_bcs_preserves_existing_adds_new_removes_stale() {
        let mut st = SetupTreeState::default();
        st.sync_patch_bcs(&[sample_patch(1, "inlet", "inlet"), sample_patch(2, "blade_cht", "wall")]);
        assert_eq!(st.patch_bcs.len(), 2);
        assert_eq!(st.patch_bcs[&1].flow_bc_kind, "velocity_inlet");
        assert_eq!(st.patch_bcs[&2].thermal_bc_mode, "Coupled (CHT)");
        st.patch_bcs.get_mut(&1).unwrap().velocity_mag_ms = 42.5;
        st.sync_patch_bcs(&[sample_patch(1, "main_inlet", "inlet"), sample_patch(3, "outlet", "outlet")]);
        assert_eq!(st.patch_bcs.len(), 2);
        assert!(!st.patch_bcs.contains_key(&2));
        assert_eq!(st.patch_bcs[&1].patch_name, "main_inlet");
        assert!((st.patch_bcs[&1].velocity_mag_ms - 42.5).abs() < 1e-12);
        assert_eq!(st.patch_bcs[&3].flow_bc_kind, "pressure_outlet");
    }

    #[test]
    fn param_binding_toggle_propagates_to_design_points() {
        let mut st = SetupTreeState::default();
        assert!(st.toggle_param_binding("u_in", "Inlet Velocity", "m/s", 15.0));
        assert!(st.is_param_bound("u_in"));
        assert_eq!(st.design_points[0].inputs, vec![("u_in".into(), 15.0)]);
        st.add_design_point();
        assert_eq!(st.design_points[1].name, "DP1");
        assert_eq!(st.design_points[1].inputs, vec![("u_in".into(), 15.0)]);
        assert!(!st.toggle_param_binding("u_in", "Inlet Velocity", "m/s", 15.0));
        assert!(!st.is_param_bound("u_in"));
        assert!(st.design_points[0].inputs.is_empty() && st.design_points[1].inputs.is_empty());
    }

    #[test]
    fn add_report_def_generates_unique_entries() {
        let mut st = SetupTreeState::default();
        assert_eq!(st.report_defs.len(), 3);
        st.add_report_def("force");
        st.add_report_def("volume_integral");
        assert_eq!(st.report_defs.len(), 5);
        assert_ne!(st.report_defs[3].name, st.report_defs[4].name);
        assert!(st.report_defs[4].valid);
    }

    #[test]
    fn node_from_cli_maps_static_and_dynamic_nodes() {
        let patches = vec![sample_patch(7, "blade_wall", "wall")];
        assert_eq!(SetupTreeState::node_from_cli("sol-methods", &patches), Some(TreeNodeId::SolMethods));
        assert_eq!(SetupTreeState::node_from_cli("model:Energy", &patches), Some(TreeNodeId::Model("Energy".into())));
        assert_eq!(SetupTreeState::node_from_cli("zone:solid_blade", &patches), Some(TreeNodeId::CellZone("solid_blade".into())));
        assert_eq!(SetupTreeState::node_from_cli("patch:blade_wall", &patches), Some(TreeNodeId::PatchBc(7)));
        assert_eq!(SetupTreeState::node_from_cli("bc:7", &patches), Some(TreeNodeId::PatchBc(7)));
        assert_eq!(SetupTreeState::node_from_cli("nonexistent_xyz", &patches), None);
    }
}
