//! Declarative, Git-friendly `project.toml` serializer and parser (pure Rust, zero extra crates).

use std::fs;
use std::path::Path;

use super::project_v5::{
    append_v5_sections, v5_section_from_header, PendingV5, ProjectCellZone, ProjectDesignPoint,
    ProjectInitConfig, ProjectParamBinding, ProjectPatchBc, ProjectReportDef, V5Section,
};

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectFieldPreset {
    pub field: String, pub colormap: String, pub discrete_bands: u32,
    pub reverse_lut: bool, pub log_scale: bool, pub zero_lock: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectRefinementZone { pub target_patch: String, pub level: u32, pub radius_m: f64, pub size_m: Option<f64> }

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectMeshConfig {
    pub base_cell_mm: f64, pub domain_mode: String, pub bl_layers: u32,
    pub bl_growth_ratio: f64, pub bl_first_layer_um: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectIntent {
    pub schema_version: u32,
    pub geometry_name: String,
    pub import_unit: String,
    pub fluid_material: String,
    pub solid_material: String,
    pub active_modules: Vec<(String, String)>,
    pub cht_scheme: String,
    pub cht_r_contact: f64,
    pub spatial_rules_count: usize,
    pub farfield_multipliers: [f32; 3],
    pub mrf_rpm: f64,
    pub mesh: Option<ProjectMeshConfig>,
    pub refinement_zones: Vec<ProjectRefinementZone>,
    pub field_presets: Vec<ProjectFieldPreset>,
    pub ui_theme: Option<String>,
    pub cad_path: Option<String>,
    pub case_dir: Option<String>,
    pub solver_mode: Option<String>,
    pub mpi_ranks: Option<u32>,
    pub end_time: Option<f64>,
    pub write_interval: Option<f64>,
    pub target_residual: Option<f64>,
    pub display_units: Option<[String; 3]>,
    pub module_params: Vec<(String, String, String)>,
    pub patch_bcs: Vec<ProjectPatchBc>,
    pub cell_zones: Vec<ProjectCellZone>,
    pub report_defs: Vec<ProjectReportDef>,
    pub initialization: Option<ProjectInitConfig>,
    pub param_bindings: Vec<ProjectParamBinding>,
    pub design_points: Vec<ProjectDesignPoint>,
}

impl ProjectIntent {
    /// Serializes to canonical TOML with deterministic sections and alphabetically sorted keys.
    pub fn to_toml_string(&self) -> String {
        let mut out = String::with_capacity(512);
        out.push_str("[project]\n");
        if let Some(ref p) = self.cad_path { out.push_str(&format!("cad_path = \"{}\"\n", escape_toml_str(p))); }
        if let Some(ref p) = self.case_dir { out.push_str(&format!("case_dir = \"{}\"\n", escape_toml_str(p))); }
        out.push_str(&format!("geometry_name = \"{}\"\n", escape_toml_str(&self.geometry_name)));
        out.push_str(&format!("import_unit = \"{}\"\n", escape_toml_str(&self.import_unit)));
        out.push_str(&format!("schema_version = {}\n", self.schema_version));
        if let Some(ref th) = self.ui_theme { out.push_str(&format!("ui_theme = \"{}\"\n", escape_toml_str(th))); }

        out.push_str("\n[materials]\n");
        out.push_str(&format!("fluid_material = \"{}\"\n", escape_toml_str(&self.fluid_material)));
        out.push_str(&format!("solid_material = \"{}\"\n", escape_toml_str(&self.solid_material)));

        out.push_str("\n[coupling]\n");
        out.push_str(&format!("cht_r_contact = {}\n", fmt_f64(self.cht_r_contact)));
        out.push_str(&format!("cht_scheme = \"{}\"\n", escape_toml_str(&self.cht_scheme)));

        out.push_str("\n[domain]\n");
        out.push_str(&format!(
            "farfield_multipliers = [{}, {}, {}]\n",
            fmt_f32(self.farfield_multipliers[0]),
            fmt_f32(self.farfield_multipliers[1]),
            fmt_f32(self.farfield_multipliers[2]),
        ));
        out.push_str(&format!("mrf_rpm = {}\n", fmt_f64(self.mrf_rpm)));
        out.push_str(&format!("spatial_rules_count = {}\n", self.spatial_rules_count));

        if let Some(ref mesh) = self.mesh {
            out.push_str("\n[mesh]\n");
            out.push_str(&format!("base_cell_mm = {}\n", fmt_f64(mesh.base_cell_mm)));
            out.push_str(&format!("bl_first_layer_um = {}\n", fmt_f64(mesh.bl_first_layer_um)));
            out.push_str(&format!("bl_growth_ratio = {}\n", fmt_f64(mesh.bl_growth_ratio)));
            out.push_str(&format!("bl_layers = {}\n", mesh.bl_layers));
            out.push_str(&format!("domain_mode = \"{}\"\n", escape_toml_str(&mesh.domain_mode)));
        }

        if self.solver_mode.is_some() || self.mpi_ranks.is_some() || self.end_time.is_some()
            || self.write_interval.is_some() || self.target_residual.is_some()
        {
            out.push_str("\n[solver]\n");
            if let Some(v) = self.end_time { out.push_str(&format!("end_time = {}\n", fmt_f64(v))); }
            if let Some(v) = self.mpi_ranks { out.push_str(&format!("mpi_ranks = {v}\n")); }
            if let Some(ref v) = self.solver_mode { out.push_str(&format!("solver_mode = \"{}\"\n", escape_toml_str(v))); }
            if let Some(v) = self.target_residual { out.push_str(&format!("target_residual = {}\n", fmt_f64(v))); }
            if let Some(v) = self.write_interval { out.push_str(&format!("write_interval = {}\n", fmt_f64(v))); }
        }

        if let Some(ref du) = self.display_units {
            out.push_str("\n[display]\n");
            out.push_str(&format!("length = \"{}\"\n", escape_toml_str(&du[2])));
            out.push_str(&format!("pressure = \"{}\"\n", escape_toml_str(&du[1])));
            out.push_str(&format!("temp = \"{}\"\n", escape_toml_str(&du[0])));
        }

        for zone in &self.refinement_zones {
            out.push_str("\n[[refinement_zones]]\n");
            out.push_str(&format!("level = {}\n", zone.level));
            out.push_str(&format!("radius_m = {}\n", fmt_f64(zone.radius_m)));
            if let Some(sz) = zone.size_m { out.push_str(&format!("size_m = {}\n", fmt_f64(sz))); }
            out.push_str(&format!("target_patch = \"{}\"\n", escape_toml_str(&zone.target_patch)));
        }

        for preset in &self.field_presets {
            out.push_str("\n[[field_presets]]\n");
            out.push_str(&format!("colormap = \"{}\"\n", escape_toml_str(&preset.colormap)));
            out.push_str(&format!("discrete_bands = {}\n", preset.discrete_bands));
            out.push_str(&format!("field = \"{}\"\n", escape_toml_str(&preset.field)));
            out.push_str(&format!("log_scale = {}\n", preset.log_scale));
            out.push_str(&format!("reverse_lut = {}\n", preset.reverse_lut));
            out.push_str(&format!("zero_lock = {}\n", preset.zero_lock));
        }

        for (id, variant) in &self.active_modules {
            out.push_str("\n[[modules]]\n");
            out.push_str(&format!("id = \"{}\"\n", escape_toml_str(id)));
            out.push_str(&format!("variant = \"{}\"\n", escape_toml_str(variant)));
        }

        for (module, key, val) in &self.module_params {
            out.push_str("\n[[module_params]]\n");
            out.push_str(&format!("key = \"{}\"\n", escape_toml_str(key)));
            out.push_str(&format!("module = \"{}\"\n", escape_toml_str(module)));
            out.push_str(&format!("val = \"{}\"\n", escape_toml_str(val)));
        }
        append_v5_sections(
            &self.patch_bcs, &self.cell_zones, &self.report_defs,
            self.initialization.as_ref(), &self.param_bindings, &self.design_points, &mut out,
        );
        out
    }

    /// Parses a canonical `project.toml` string produced by [`Self::to_toml_string`].
    pub fn from_toml_string(s: &str) -> Result<Self, String> {
        let mut p = PendingProject::default();
        let mut section = Section::None;
        let mut cur_mod: Option<(Option<String>, Option<String>)> = None;
        let mut cur_param: Option<(Option<String>, Option<String>, Option<String>)> = None;
        let mut cur_zone: Option<PendingRefinementZone> = None;
        let mut cur_preset: Option<PendingFieldPreset> = None;

        for (idx, raw_line) in s.strip_prefix('\u{feff}').unwrap_or(s).lines().enumerate() {
            let line_no = idx + 1;
            let line = strip_inline_comment(raw_line).trim();
            if line.is_empty() { continue; }
            if line.starts_with('[') {
                flush_active(section, &mut cur_mod, &mut cur_param, &mut cur_zone, &mut cur_preset, &mut p, line_no)?;
                section = parse_section_header(line, &mut p, line_no)?;
                match section {
                    Section::Modules => cur_mod = Some((None, None)),
                    Section::ModuleParams => cur_param = Some((None, None, None)),
                    Section::RefinementZones => cur_zone = Some(PendingRefinementZone::default()),
                    Section::FieldPresets => cur_preset = Some(PendingFieldPreset::default()),
                    _ => {}
                }
                continue;
            }
            let (key, val) = split_key_value(line, line_no)?;
            match section {
                Section::None => return Err(format!("line {line_no}: key '{key}' before any section header")),
                Section::Project => match key {
                    "cad_path" => set_once(&mut p.cad_path, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "case_dir" => set_once(&mut p.case_dir, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "geometry_name" => set_once(&mut p.geometry_name, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "import_unit" => set_once(&mut p.import_unit, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "schema_version" => set_once(&mut p.schema_version, parse_u32(val, line_no)?, section, key, line_no)?,
                    "ui_theme" => set_once(&mut p.ui_theme, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [project]")),
                },
                Section::Materials => match key {
                    "fluid_material" => set_once(&mut p.fluid_material, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "solid_material" => set_once(&mut p.solid_material, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [materials]")),
                },
                Section::Coupling => match key {
                    "cht_r_contact" => set_once(&mut p.cht_r_contact, parse_f64(val, line_no)?, section, key, line_no)?,
                    "cht_scheme" => set_once(&mut p.cht_scheme, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [coupling]")),
                },
                Section::Domain => match key {
                    "farfield_multipliers" => set_once(&mut p.farfield_multipliers, parse_f32_triple(val, line_no)?, section, key, line_no)?,
                    "mrf_rpm" => set_once(&mut p.mrf_rpm, parse_f64(val, line_no)?, section, key, line_no)?,
                    "spatial_rules_count" => set_once(&mut p.spatial_rules_count, parse_usize(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [domain]")),
                },
                Section::Mesh => match key {
                    "base_cell_mm" => set_once(&mut p.mesh.base_cell_mm, parse_f64(val, line_no)?, section, key, line_no)?,
                    "bl_first_layer_um" => set_once(&mut p.mesh.bl_first_layer_um, parse_f64(val, line_no)?, section, key, line_no)?,
                    "bl_growth_ratio" => set_once(&mut p.mesh.bl_growth_ratio, parse_f64(val, line_no)?, section, key, line_no)?,
                    "bl_layers" => set_once(&mut p.mesh.bl_layers, parse_u32(val, line_no)?, section, key, line_no)?,
                    "domain_mode" => set_once(&mut p.mesh.domain_mode, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [mesh]")),
                },
                Section::Solver => match key {
                    "end_time" => set_once(&mut p.end_time, parse_f64(val, line_no)?, section, key, line_no)?,
                    "mpi_ranks" => set_once(&mut p.mpi_ranks, parse_u32(val, line_no)?, section, key, line_no)?,
                    "solver_mode" => set_once(&mut p.solver_mode, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "target_residual" => set_once(&mut p.target_residual, parse_f64(val, line_no)?, section, key, line_no)?,
                    "write_interval" => set_once(&mut p.write_interval, parse_f64(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [solver]")),
                },
                Section::Display => match key {
                    "length" => set_once(&mut p.disp_length, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "pressure" => set_once(&mut p.disp_pressure, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "temp" => set_once(&mut p.disp_temp, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [display]")),
                },
                Section::RefinementZones => {
                    let z = cur_zone.as_mut().ok_or_else(|| format!("line {line_no}: internal refinement_zones parser error"))?;
                    match key {
                        "level" => set_once(&mut z.level, parse_u32(val, line_no)?, section, key, line_no)?,
                        "radius_m" => set_once(&mut z.radius_m, parse_f64(val, line_no)?, section, key, line_no)?,
                        "size_m" => set_once(&mut z.size_m, parse_f64(val, line_no)?, section, key, line_no)?,
                        "target_patch" => set_once(&mut z.target_patch, parse_toml_str(val, line_no)?, section, key, line_no)?,
                        _ => return Err(format!("line {line_no}: unknown key '{key}' in [[refinement_zones]]")),
                    }
                }
                Section::FieldPresets => {
                    let fp = cur_preset.as_mut().ok_or_else(|| format!("line {line_no}: internal field_presets parser error"))?;
                    match key {
                        "colormap" => set_once(&mut fp.colormap, parse_toml_str(val, line_no)?, section, key, line_no)?,
                        "discrete_bands" => set_once(&mut fp.discrete_bands, parse_u32(val, line_no)?, section, key, line_no)?,
                        "field" => set_once(&mut fp.field, parse_toml_str(val, line_no)?, section, key, line_no)?,
                        "log_scale" => set_once(&mut fp.log_scale, parse_bool(val, line_no)?, section, key, line_no)?,
                        "reverse_lut" => set_once(&mut fp.reverse_lut, parse_bool(val, line_no)?, section, key, line_no)?,
                        "zero_lock" => set_once(&mut fp.zero_lock, parse_bool(val, line_no)?, section, key, line_no)?,
                        _ => return Err(format!("line {line_no}: unknown key '{key}' in [[field_presets]]")),
                    }
                }
                Section::Modules => {
                    let (id_slot, var_slot) = cur_mod.as_mut().ok_or_else(|| format!("line {line_no}: internal module parser error"))?;
                    match key {
                        "id" => set_once(id_slot, parse_toml_str(val, line_no)?, section, key, line_no)?,
                        "variant" => set_once(var_slot, parse_toml_str(val, line_no)?, section, key, line_no)?,
                        _ => return Err(format!("line {line_no}: unknown key '{key}' in [[modules]]")),
                    }
                }
                Section::ModuleParams => {
                    let (m, k, v) = cur_param.as_mut().ok_or_else(|| format!("line {line_no}: internal module_params parser error"))?;
                    match key {
                        "key" => set_once(k, parse_toml_str(val, line_no)?, section, key, line_no)?,
                        "module" => set_once(m, parse_toml_str(val, line_no)?, section, key, line_no)?,
                        "val" => set_once(v, parse_toml_str(val, line_no)?, section, key, line_no)?,
                        _ => return Err(format!("line {line_no}: unknown key '{key}' in [[module_params]]")),
                    }
                }
                Section::V5(vs) => p.v5.parse_v5_line(vs, key, val, line_no)?,
            }
        }
        flush_active(section, &mut cur_mod, &mut cur_param, &mut cur_zone, &mut cur_preset, &mut p, s.lines().count().max(1))?;
        p.finish()
    }

    pub fn save_to_path(&self, path: &Path) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent).map_err(|e| format!("failed to create '{}': {e}", parent.display()))?;
            }
        }
        fs::write(path, self.to_toml_string()).map_err(|e| format!("failed to write '{}': {e}", path.display()))
    }

    pub fn load_from_path(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| format!("failed to read '{}': {e}", path.display()))?;
        Self::from_toml_string(&text)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Section { None, Project, Materials, Coupling, Domain, Mesh, Solver, Display, RefinementZones, FieldPresets, Modules, ModuleParams, V5(V5Section) }

impl Section {
    fn name(self) -> &'static str {
        match self {
            Self::None => "<root>", Self::Project => "[project]", Self::Materials => "[materials]",
            Self::Coupling => "[coupling]", Self::Domain => "[domain]", Self::Mesh => "[mesh]",
            Self::Solver => "[solver]", Self::Display => "[display]",
            Self::RefinementZones => "[[refinement_zones]]", Self::FieldPresets => "[[field_presets]]",
            Self::Modules => "[[modules]]", Self::ModuleParams => "[[module_params]]",
            Self::V5(vs) => vs.name(),
        }
    }
}

#[derive(Default)]
struct PendingMeshConfig { base_cell_mm: Option<f64>, domain_mode: Option<String>, bl_layers: Option<u32>, bl_growth_ratio: Option<f64>, bl_first_layer_um: Option<f64> }

impl PendingMeshConfig {
    fn finish(self) -> Result<ProjectMeshConfig, String> {
        Ok(ProjectMeshConfig {
            base_cell_mm: self.base_cell_mm.ok_or("missing required key [mesh].base_cell_mm")?,
            domain_mode: self.domain_mode.ok_or("missing required key [mesh].domain_mode")?,
            bl_layers: self.bl_layers.ok_or("missing required key [mesh].bl_layers")?,
            bl_growth_ratio: self.bl_growth_ratio.ok_or("missing required key [mesh].bl_growth_ratio")?,
            bl_first_layer_um: self.bl_first_layer_um.ok_or("missing required key [mesh].bl_first_layer_um")?,
        })
    }
}

#[derive(Default)]
struct PendingRefinementZone { target_patch: Option<String>, level: Option<u32>, radius_m: Option<f64>, size_m: Option<f64> }

#[derive(Default)]
struct PendingFieldPreset { field: Option<String>, colormap: Option<String>, discrete_bands: Option<u32>, reverse_lut: Option<bool>, log_scale: Option<bool>, zero_lock: Option<bool> }

#[derive(Default)]
struct PendingProject {
    seen_project: bool, seen_materials: bool, seen_coupling: bool, seen_domain: bool,
    seen_mesh: bool, seen_solver: bool, seen_display: bool,
    schema_version: Option<u32>, geometry_name: Option<String>, import_unit: Option<String>,
    ui_theme: Option<String>, cad_path: Option<String>, case_dir: Option<String>,
    fluid_material: Option<String>, solid_material: Option<String>,
    active_modules: Vec<(String, String)>, module_params: Vec<(String, String, String)>,
    cht_scheme: Option<String>, cht_r_contact: Option<f64>, spatial_rules_count: Option<usize>,
    farfield_multipliers: Option<[f32; 3]>, mrf_rpm: Option<f64>,
    mesh: PendingMeshConfig,
    solver_mode: Option<String>, mpi_ranks: Option<u32>, end_time: Option<f64>,
    write_interval: Option<f64>, target_residual: Option<f64>,
    disp_temp: Option<String>, disp_pressure: Option<String>, disp_length: Option<String>,
    refinement_zones: Vec<ProjectRefinementZone>, field_presets: Vec<ProjectFieldPreset>,
    v5: PendingV5,
}

impl PendingProject {
    fn finish(self) -> Result<ProjectIntent, String> {
        let v5 = self.v5.finish()?;
        let mesh = if self.seen_mesh { Some(self.mesh.finish()?) } else { None };
        let display_units = if self.seen_display {
            Some([
                self.disp_temp.ok_or("missing required key [display].temp")?,
                self.disp_pressure.ok_or("missing required key [display].pressure")?,
                self.disp_length.ok_or("missing required key [display].length")?,
            ])
        } else { None };
        Ok(ProjectIntent {
            schema_version: self.schema_version.ok_or("missing required key [project].schema_version")?,
            geometry_name: self.geometry_name.ok_or("missing required key [project].geometry_name")?,
            import_unit: self.import_unit.ok_or("missing required key [project].import_unit")?,
            fluid_material: self.fluid_material.ok_or("missing required key [materials].fluid_material")?,
            solid_material: self.solid_material.ok_or("missing required key [materials].solid_material")?,
            active_modules: self.active_modules,
            cht_scheme: self.cht_scheme.ok_or("missing required key [coupling].cht_scheme")?,
            cht_r_contact: self.cht_r_contact.ok_or("missing required key [coupling].cht_r_contact")?,
            spatial_rules_count: self.spatial_rules_count.ok_or("missing required key [domain].spatial_rules_count")?,
            farfield_multipliers: self.farfield_multipliers.ok_or("missing required key [domain].farfield_multipliers")?,
            mrf_rpm: self.mrf_rpm.ok_or("missing required key [domain].mrf_rpm")?,
            mesh, refinement_zones: self.refinement_zones, field_presets: self.field_presets,
            ui_theme: self.ui_theme, cad_path: self.cad_path, case_dir: self.case_dir,
            solver_mode: self.solver_mode, mpi_ranks: self.mpi_ranks, end_time: self.end_time,
            write_interval: self.write_interval, target_residual: self.target_residual,
            display_units, module_params: self.module_params,
            patch_bcs: v5.patch_bcs, cell_zones: v5.cell_zones, report_defs: v5.report_defs,
            initialization: v5.initialization, param_bindings: v5.param_bindings, design_points: v5.design_points,
        })
    }
}

fn parse_section_header(line: &str, p: &mut PendingProject, line_no: usize) -> Result<Section, String> {
    let sec = match line {
        "[project]" => { mark_unique(&mut p.seen_project, line, line_no)?; Section::Project }
        "[materials]" => { mark_unique(&mut p.seen_materials, line, line_no)?; Section::Materials }
        "[coupling]" => { mark_unique(&mut p.seen_coupling, line, line_no)?; Section::Coupling }
        "[domain]" => { mark_unique(&mut p.seen_domain, line, line_no)?; Section::Domain }
        "[mesh]" => { mark_unique(&mut p.seen_mesh, line, line_no)?; Section::Mesh }
        "[solver]" => { mark_unique(&mut p.seen_solver, line, line_no)?; Section::Solver }
        "[display]" => { mark_unique(&mut p.seen_display, line, line_no)?; Section::Display }
        "[[refinement_zones]]" => Section::RefinementZones,
        "[[field_presets]]" => Section::FieldPresets,
        "[[modules]]" => Section::Modules,
        "[[module_params]]" => Section::ModuleParams,
        other => {
            if let Some(vs) = v5_section_from_header(other) {
                p.v5.enter_section(vs, line_no)?;
                Section::V5(vs)
            } else {
                return Err(format!("line {line_no}: unknown or malformed section '{line}'"));
            }
        }
    };
    Ok(sec)
}

fn flush_active(
    section: Section,
    cur_mod: &mut Option<(Option<String>, Option<String>)>,
    cur_param: &mut Option<(Option<String>, Option<String>, Option<String>)>,
    cur_zone: &mut Option<PendingRefinementZone>,
    cur_preset: &mut Option<PendingFieldPreset>,
    p: &mut PendingProject,
    line_no: usize,
) -> Result<(), String> {
    match section {
        Section::Modules => flush_module(cur_mod, &mut p.active_modules, line_no),
        Section::ModuleParams => flush_module_param(cur_param, &mut p.module_params, line_no),
        Section::RefinementZones => flush_zone(cur_zone, &mut p.refinement_zones, line_no),
        Section::FieldPresets => flush_field_preset(cur_preset, &mut p.field_presets, line_no),
        Section::V5(vs) => p.v5.flush_section(vs, line_no),
        _ => Ok(()),
    }
}

fn flush_module_param(cur: &mut Option<(Option<String>, Option<String>, Option<String>)>, out: &mut Vec<(String, String, String)>, line_no: usize) -> Result<(), String> {
    if let Some((m, k, v)) = cur.take() {
        out.push((
            m.ok_or_else(|| format!("line {line_no}: [[module_params]] entry missing 'module'"))?,
            k.ok_or_else(|| format!("line {line_no}: [[module_params]] entry missing 'key'"))?,
            v.ok_or_else(|| format!("line {line_no}: [[module_params]] entry missing 'val'"))?,
        ));
    }
    Ok(())
}

fn mark_unique(flag: &mut bool, header: &str, line_no: usize) -> Result<(), String> {
    if *flag { return Err(format!("line {line_no}: duplicate section '{header}'")); }
    *flag = true;
    Ok(())
}

fn set_once<T>(slot: &mut Option<T>, val: T, sec: Section, key: &str, line_no: usize) -> Result<(), String> {
    if slot.is_some() { return Err(format!("line {line_no}: duplicate key '{key}' in {}", sec.name())); }
    *slot = Some(val);
    Ok(())
}

fn flush_module(cur: &mut Option<(Option<String>, Option<String>)>, out: &mut Vec<(String, String)>, line_no: usize) -> Result<(), String> {
    if let Some((id, var)) = cur.take() {
        let id = id.ok_or_else(|| format!("line {line_no}: [[modules]] entry missing 'id'"))?;
        let var = var.ok_or_else(|| format!("line {line_no}: [[modules]] entry missing 'variant'"))?;
        out.push((id, var));
    }
    Ok(())
}

fn flush_zone(cur: &mut Option<PendingRefinementZone>, out: &mut Vec<ProjectRefinementZone>, line_no: usize) -> Result<(), String> {
    if let Some(z) = cur.take() {
        let target_patch = z.target_patch.ok_or_else(|| format!("line {line_no}: [[refinement_zones]] entry missing 'target_patch'"))?;
        let level = z.level.ok_or_else(|| format!("line {line_no}: [[refinement_zones]] entry missing 'level'"))?;
        let radius_m = z.radius_m.ok_or_else(|| format!("line {line_no}: [[refinement_zones]] entry missing 'radius_m'"))?;
        out.push(ProjectRefinementZone { target_patch, level, radius_m, size_m: z.size_m });
    }
    Ok(())
}

fn flush_field_preset(cur: &mut Option<PendingFieldPreset>, out: &mut Vec<ProjectFieldPreset>, line_no: usize) -> Result<(), String> {
    if let Some(fp) = cur.take() {
        out.push(ProjectFieldPreset {
            field: fp.field.ok_or_else(|| format!("line {line_no}: [[field_presets]] entry missing 'field'"))?,
            colormap: fp.colormap.ok_or_else(|| format!("line {line_no}: [[field_presets]] entry missing 'colormap'"))?,
            discrete_bands: fp.discrete_bands.unwrap_or(16),
            reverse_lut: fp.reverse_lut.unwrap_or(false),
            log_scale: fp.log_scale.unwrap_or(false),
            zero_lock: fp.zero_lock.unwrap_or(false),
        });
    }
    Ok(())
}

pub(super) fn parse_bool(raw: &str, line_no: usize) -> Result<bool, String> {
    match raw {
        "true" => Ok(true),
        "false" => Ok(false),
        _ => Err(format!("line {line_no}: invalid bool '{raw}'")),
    }
}

fn split_key_value(line: &str, line_no: usize) -> Result<(&str, &str), String> {
    let (k, v) = line.split_once('=').ok_or_else(|| format!("line {line_no}: expected 'key = value'"))?;
    let (key, val) = (k.trim(), v.trim());
    if key.is_empty() || !key.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-') {
        return Err(format!("line {line_no}: invalid key '{key}'"));
    }
    if val.is_empty() { return Err(format!("line {line_no}: empty value for key '{key}'")); }
    Ok((key, val))
}

fn strip_inline_comment(raw: &str) -> &str {
    let (mut in_basic, mut in_lit, mut escaped) = (false, false, false);
    for (idx, ch) in raw.char_indices() {
        if in_basic {
            if escaped { escaped = false; } else if ch == '\\' { escaped = true; } else if ch == '"' { in_basic = false; }
        } else if in_lit {
            if ch == '\'' { in_lit = false; }
        } else if ch == '"' { in_basic = true; } else if ch == '\'' { in_lit = true; } else if ch == '#' { return &raw[..idx]; }
    }
    raw
}

pub(super) fn escape_toml_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '\\' => out.push_str("\\\\"), '"' => out.push_str("\\\""), '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"), '\t' => out.push_str("\\t"), '\u{0008}' => out.push_str("\\b"),
            '\u{000C}' => out.push_str("\\f"),
            c if (c as u32) < 0x20 || c == '\u{007F}' => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

pub(super) fn parse_toml_str(raw: &str, line_no: usize) -> Result<String, String> {
    if let Some(inner) = raw.strip_prefix('\'').and_then(|r| r.strip_suffix('\'')) {
        if inner.contains('\'') { return Err(format!("line {line_no}: unexpected quote in literal string")); }
        return Ok(inner.to_string());
    }
    let Some(inner) = raw.strip_prefix('"').and_then(|r| r.strip_suffix('"')) else {
        return Err(format!("line {line_no}: expected quoted string, got '{raw}'"));
    };
    let (mut out, mut chars) = (String::with_capacity(inner.len()), inner.chars());
    while let Some(ch) = chars.next() {
        if ch != '\\' { out.push(ch); continue; }
        match chars.next() {
            Some('\\') => out.push('\\'), Some('"') => out.push('"'), Some('n') => out.push('\n'),
            Some('r') => out.push('\r'), Some('t') => out.push('\t'), Some('b') => out.push('\u{0008}'),
            Some('f') => out.push('\u{000C}'),
            Some('u') => out.push(parse_unicode_escape(&mut chars, 4, line_no)?),
            Some('U') => out.push(parse_unicode_escape(&mut chars, 8, line_no)?),
            Some(other) => return Err(format!("line {line_no}: invalid escape '\\{other}'")),
            None => return Err(format!("line {line_no}: trailing backslash in string")),
        }
    }
    Ok(out)
}

fn parse_unicode_escape(chars: &mut std::str::Chars<'_>, digits: usize, line_no: usize) -> Result<char, String> {
    let mut hex = String::with_capacity(digits);
    for _ in 0..digits {
        hex.push(chars.next().ok_or_else(|| format!("line {line_no}: truncated unicode escape"))?);
    }
    let code = u32::from_str_radix(&hex, 16).map_err(|_| format!("line {line_no}: invalid unicode escape '\\u{hex}'"))?;
    char::from_u32(code).ok_or_else(|| format!("line {line_no}: invalid unicode scalar 0x{hex}"))
}

pub(super) fn parse_u32(raw: &str, line_no: usize) -> Result<u32, String> {
    raw.parse::<u32>().map_err(|_| format!("line {line_no}: invalid u32 '{raw}'"))
}

fn parse_usize(raw: &str, line_no: usize) -> Result<usize, String> {
    raw.parse::<usize>().map_err(|_| format!("line {line_no}: invalid usize '{raw}'"))
}

pub(super) fn parse_f64(raw: &str, line_no: usize) -> Result<f64, String> {
    match raw {
        "nan" | "+nan" | "-nan" => Ok(f64::NAN),
        "inf" | "+inf" => Ok(f64::INFINITY),
        "-inf" => Ok(f64::NEG_INFINITY),
        _ => raw.parse::<f64>().map_err(|_| format!("line {line_no}: invalid f64 '{raw}'")),
    }
}

fn parse_f32(raw: &str, line_no: usize) -> Result<f32, String> {
    match raw {
        "nan" | "+nan" | "-nan" => Ok(f32::NAN),
        "inf" | "+inf" => Ok(f32::INFINITY),
        "-inf" => Ok(f32::NEG_INFINITY),
        _ => raw.parse::<f32>().map_err(|_| format!("line {line_no}: invalid f32 '{raw}'")),
    }
}

fn parse_f32_triple(raw: &str, line_no: usize) -> Result<[f32; 3], String> {
    let inner = raw.strip_prefix('[').and_then(|r| r.strip_suffix(']'))
        .ok_or_else(|| format!("line {line_no}: expected '[f32, f32, f32]' array, got '{raw}'"))?;
    let parts: Vec<&str> = inner.split(',').map(str::trim).collect();
    if parts.len() != 3 || parts.iter().any(|p| p.is_empty()) {
        return Err(format!("line {line_no}: farfield_multipliers must have exactly 3 entries"));
    }
    Ok([parse_f32(parts[0], line_no)?, parse_f32(parts[1], line_no)?, parse_f32(parts[2], line_no)?])
}

pub(super) fn fmt_f64(v: f64) -> String {
    if v.is_nan() { return "nan".to_string(); }
    if v.is_infinite() { return if v.is_sign_negative() { "-inf" } else { "inf" }.to_string(); }
    let s = format!("{v}");
    if s.contains('.') || s.contains('e') || s.contains('E') { s } else { format!("{s}.0") }
}

fn fmt_f32(v: f32) -> String {
    if v.is_nan() { return "nan".to_string(); }
    if v.is_infinite() { return if v.is_sign_negative() { "-inf" } else { "inf" }.to_string(); }
    let s = format!("{v}");
    if s.contains('.') || s.contains('e') || s.contains('E') { s } else { format!("{s}.0") }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn project_toml_roundtrip_is_deterministic() {
        let intent = ProjectIntent {
            schema_version: 1,
            geometry_name: "turbine_blade \"revA\" \\ stage1.stp".to_string(),
            import_unit: "mm".to_string(),
            fluid_material: "Air".to_string(),
            solid_material: "Steel_1.4301".to_string(),
            active_modules: vec![
                ("Viscous".to_string(), "SST k-omega".to_string()),
                ("Energy".to_string(), "Coupled CHT".to_string()),
            ],
            cht_scheme: "Coupled CHT".to_string(),
            cht_r_contact: 1.2e-4_f64,
            spatial_rules_count: 3,
            farfield_multipliers: [5.0_f32, 6.5_f32, 10.0_f32],
            mrf_rpm: 12000.0_f64,
            mesh: None, refinement_zones: Vec::new(), field_presets: Vec::new(), ui_theme: None,
            cad_path: None, case_dir: None, solver_mode: None, mpi_ranks: None, end_time: None,
            write_interval: None, target_residual: None, display_units: None, module_params: Vec::new(),
            patch_bcs: Vec::new(), cell_zones: Vec::new(), report_defs: Vec::new(), initialization: None, param_bindings: Vec::new(), design_points: Vec::new(),
        };
        let t1 = intent.to_toml_string();
        let parsed = ProjectIntent::from_toml_string(&t1).expect("valid TOML");
        assert_eq!(parsed, intent);
        assert_eq!(parsed.to_toml_string(), t1);
        assert!(t1.find("[project]").unwrap() < t1.find("[materials]").unwrap());
        assert!(t1.find("[materials]").unwrap() < t1.find("[coupling]").unwrap());
        assert!(t1.find("[coupling]").unwrap() < t1.find("[domain]").unwrap());
        assert!(t1.find("[domain]").unwrap() < t1.find("[[modules]]").unwrap());
        assert!(t1.contains("mrf_rpm = 12000.0"));
        assert!(t1.contains("farfield_multipliers = [5.0, 6.5, 10.0]"));
        assert!(ProjectIntent::from_toml_string("[project]\nimport_unit = \"mm\"\n").is_err());
    }

    #[test]
    fn project_toml_v2_roundtrip_and_v1_backcompat() {
        let v2 = ProjectIntent {
            schema_version: 2, geometry_name: "duct_v2.stl".to_string(), import_unit: "mm".to_string(),
            fluid_material: "Air".to_string(), solid_material: "Aluminum".to_string(),
            active_modules: vec![("Viscous".to_string(), "k-omega SST".to_string())],
            cht_scheme: "Monolithic".to_string(), cht_r_contact: 0.0, spatial_rules_count: 1,
            farfield_multipliers: [3.0, 6.0, 2.5], mrf_rpm: 0.0,
            mesh: Some(ProjectMeshConfig { base_cell_mm: 5.0, domain_mode: "internal_fluid".to_string(), bl_layers: 5, bl_growth_ratio: 1.2, bl_first_layer_um: 50.0 }),
            refinement_zones: vec![
                ProjectRefinementZone { target_patch: "leading_edge".to_string(), level: 2, radius_m: 0.015, size_m: Some(0.00125) },
                ProjectRefinementZone { target_patch: "wake".to_string(), level: 1, radius_m: 0.05, size_m: None },
            ],
            field_presets: Vec::new(), ui_theme: None,
            cad_path: None, case_dir: None, solver_mode: None, mpi_ranks: None, end_time: None,
            write_interval: None, target_residual: None, display_units: None, module_params: Vec::new(),
            patch_bcs: Vec::new(), cell_zones: Vec::new(), report_defs: Vec::new(), initialization: None, param_bindings: Vec::new(), design_points: Vec::new(),
        };
        let toml_v2 = v2.to_toml_string();
        assert!(toml_v2.find("[domain]").unwrap() < toml_v2.find("[mesh]").unwrap());
        assert!(toml_v2.find("[mesh]").unwrap() < toml_v2.find("[[refinement_zones]]").unwrap());
        assert!(toml_v2.find("[[refinement_zones]]").unwrap() < toml_v2.find("[[modules]]").unwrap());
        let parsed_v2 = ProjectIntent::from_toml_string(&toml_v2).expect("parse v2 TOML");
        assert_eq!(parsed_v2, v2);
        assert_eq!(parsed_v2.to_toml_string(), toml_v2);

        let v1_toml = "[project]\ngeometry_name = \"legacy.stl\"\nimport_unit = \"m\"\nschema_version = 1\n\n[materials]\nfluid_material = \"Air\"\nsolid_material = \"Steel\"\n\n[coupling]\ncht_r_contact = 0.0\ncht_scheme = \"Segregated\"\n\n[domain]\nfarfield_multipliers = [2.0, 4.0, 2.0]\nmrf_rpm = 0.0\nspatial_rules_count = 0\n";
        let parsed_v1 = ProjectIntent::from_toml_string(v1_toml).expect("parse v1 TOML");
        assert_eq!(parsed_v1.schema_version, 1);
        assert!(parsed_v1.mesh.is_none() && parsed_v1.refinement_zones.is_empty() && parsed_v1.field_presets.is_empty());
        assert!(parsed_v1.cad_path.is_none() && parsed_v1.solver_mode.is_none() && parsed_v1.display_units.is_none() && parsed_v1.module_params.is_empty());
    }

    #[test]
    fn project_toml_v3_field_presets_roundtrip() {
        let v3 = ProjectIntent {
            schema_version: 3, geometry_name: "blade_v3.step".to_string(), import_unit: "mm".to_string(),
            fluid_material: "Air".to_string(), solid_material: "Inconel_718".to_string(),
            active_modules: vec![("Energy".to_string(), "Coupled CHT".to_string())],
            cht_scheme: "Robin-Robin".to_string(), cht_r_contact: 1.0e-4, spatial_rules_count: 2,
            farfield_multipliers: [4.0, 8.0, 3.0], mrf_rpm: 6000.0, mesh: None, refinement_zones: Vec::new(),
            field_presets: vec![ProjectFieldPreset { field: "Temperature".to_string(), colormap: "Viridis".to_string(), discrete_bands: 12, reverse_lut: true, log_scale: false, zero_lock: false }],
            ui_theme: Some("t4".to_string()),
            cad_path: None, case_dir: None, solver_mode: None, mpi_ranks: None, end_time: None,
            write_interval: None, target_residual: None, display_units: None, module_params: Vec::new(),
            patch_bcs: Vec::new(), cell_zones: Vec::new(), report_defs: Vec::new(), initialization: None, param_bindings: Vec::new(), design_points: Vec::new(),
        };
        let toml_v3 = v3.to_toml_string();
        assert!(toml_v3.contains("[[field_presets]]"));
        let parsed = ProjectIntent::from_toml_string(&toml_v3).expect("parse v3 TOML");
        assert_eq!(parsed, v3);
        assert_eq!(parsed.to_toml_string(), toml_v3);
    }

    #[test]
    fn project_toml_v4_lossless_roundtrip() {
        let v4 = ProjectIntent {
            schema_version: 4, geometry_name: "nozzle_v4.step".to_string(), import_unit: "mm".to_string(),
            fluid_material: "Air".to_string(), solid_material: "Inconel_718".to_string(),
            active_modules: vec![("Flow".to_string(), "RANS".to_string()), ("Energy".to_string(), "CHT".to_string())],
            cht_scheme: "Coupled".to_string(), cht_r_contact: 2.5e-5, spatial_rules_count: 4,
            farfield_multipliers: [5.0, 7.0, 4.0], mrf_rpm: 1500.0,
            mesh: Some(ProjectMeshConfig { base_cell_mm: 2.5, domain_mode: "external".to_string(), bl_layers: 8, bl_growth_ratio: 1.15, bl_first_layer_um: 25.0 }),
            refinement_zones: vec![ProjectRefinementZone { target_patch: "throat".to_string(), level: 3, radius_m: 0.02, size_m: Some(0.0005) }],
            field_presets: vec![ProjectFieldPreset { field: "Pressure".to_string(), colormap: "CoolWarm".to_string(), discrete_bands: 16, reverse_lut: false, log_scale: false, zero_lock: true }],
            ui_theme: Some("t1".to_string()), cad_path: Some("C:\\models\\nozzle_v4.step".to_string()),
            case_dir: Some("C:\\cases\\nozzle_run1".to_string()), solver_mode: Some("multiphysics".to_string()),
            mpi_ranks: Some(8), end_time: Some(250.0), write_interval: Some(25.0), target_residual: Some(1.0e-6),
            display_units: Some(["C".to_string(), "kPa".to_string(), "mm".to_string()]),
            module_params: vec![
                ("Flow".to_string(), "turbulence_model".to_string(), "kOmegaSST".to_string()),
                ("Energy".to_string(), "radiation".to_string(), "P1".to_string()),
            ],
            patch_bcs: Vec::new(), cell_zones: Vec::new(), report_defs: Vec::new(), initialization: None, param_bindings: Vec::new(), design_points: Vec::new(),
        };
        let toml_v4 = v4.to_toml_string();
        assert!(toml_v4.contains("[solver]") && toml_v4.contains("[display]") && toml_v4.contains("[[module_params]]"));
        assert!(toml_v4.contains("key = \"turbulence_model\"\nmodule = \"Flow\"\nval = \"kOmegaSST\""));
        let parsed = ProjectIntent::from_toml_string(&toml_v4).expect("parse v4 TOML");
        assert_eq!(parsed, v4);
        assert_eq!(parsed.to_toml_string(), toml_v4);
    }

    #[test]
    fn project_toml_v5_roundtrip_and_v4_backcompat() {
        let v5 = ProjectIntent {
            schema_version: 5, geometry_name: "pack_v5.step".to_string(), import_unit: "mm".to_string(),
            fluid_material: "Air".to_string(), solid_material: "Al_6061".to_string(),
            active_modules: vec![("Flow".to_string(), "RANS".to_string())],
            cht_scheme: "Coupled".to_string(), cht_r_contact: 1.5e-5, spatial_rules_count: 1,
            farfield_multipliers: [3.0, 5.0, 2.5], mrf_rpm: 2400.0, mesh: None,
            refinement_zones: Vec::new(), field_presets: Vec::new(), ui_theme: Some("t2".to_string()),
            cad_path: None, case_dir: None, solver_mode: None, mpi_ranks: Some(4), end_time: Some(100.0),
            write_interval: None, target_residual: Some(1.0e-5), display_units: None,
            module_params: vec![("Energy".to_string(), "thermal_bc_mode".to_string(), "s:Mixed".to_string())],
            patch_bcs: vec![ProjectPatchBc {
                patch_id: 2, patch_name: "hot_wall".to_string(), flow_bc_kind: "No-Slip Wall".to_string(),
                velocity_mag_ms: 0.0, gauge_pressure_pa: 0.0, thermal_bc_mode: "Mixed".to_string(),
                wall_temp_k: 360.0, heat_flux_w_m2: 1200.0, h_conv_w_m2k: 45.0, t_free_stream_k: 298.15,
                shell_enabled: true, shell_thickness_m: 0.002, shell_layers: 3, shell_k_wm_k: 167.0,
                r_contact_m2kw: 2.0e-5, spatial_rule_dsl: Some("y > 0.01".to_string()),
            }],
            cell_zones: vec![ProjectCellZone { name: "impeller".into(), kind: "fluid".into(), material: "Air".into(), mrf_enabled: true, mrf_rpm: 2400.0, porous_enabled: false, heat_source_w_m3: 0.0, battery_role: "none".into() }],
            report_defs: vec![ProjectReportDef { name: "dp_total".into(), kind: "surface_area_avg".into(), field: "p".into(), targets_csv: "inlet,outlet".into(), report_plot: true, report_file: true, stop_enabled: true, stop_std_tol: 1.0e-4 }],
            initialization: Some(ProjectInitConfig { method: "hybrid".into(), ref_zone: "impeller".into(), init_p_pa: 101325.0, init_t_k: 300.0, init_u_ms: [12.5, 0.0, -1.25], warmstart_ip_path: "run0/warm.ip".into() }),
            param_bindings: vec![ProjectParamBinding { id: "inlet_u".into(), label: "Inlet Velocity".into(), unit: "m/s".into(), base_value: 12.5, min_value: 5.0, max_value: 25.0 }],
            design_points: vec![ProjectDesignPoint { name: "DP0".into(), inputs_csv: "inlet_u=12.5".into(), cd_counts: 285.4, dp0_loss_pct: 1.8, tmax_k: 358.2, mass_kg: 1.42, status: "up_to_date".into() }],
        };
        let toml_v5 = v5.to_toml_string();
        assert!(toml_v5.contains("key = \"thermal_bc_mode\"\nmodule = \"Energy\"\nval = \"s:Mixed\""));
        for hdr in ["[initialization]", "[[patch_bcs]]", "[[cell_zones]]", "[[report_defs]]", "[[param_bindings]]", "[[design_points]]"] {
            assert!(toml_v5.contains(hdr), "missing section {hdr}");
        }
        let parsed_v5 = ProjectIntent::from_toml_string(&toml_v5).expect("parse v5 TOML");
        assert_eq!(parsed_v5, v5);
        assert_eq!(parsed_v5.to_toml_string(), toml_v5);
        let v4_toml = "[project]\ngeometry_name = \"old_v4.stp\"\nimport_unit = \"m\"\nschema_version = 4\n\n[materials]\nfluid_material = \"Air\"\nsolid_material = \"Steel\"\n\n[coupling]\ncht_r_contact = 0.0\ncht_scheme = \"Coupled\"\n\n[domain]\nfarfield_multipliers = [2.0, 4.0, 2.0]\nmrf_rpm = 0.0\nspatial_rules_count = 0\n\n[[module_params]]\nkey = \"urf_p\"\nmodule = \"Numerics\"\nval = \"f:0.3\"\n";
        let p4 = ProjectIntent::from_toml_string(v4_toml).expect("parse v4 backcompat");
        assert_eq!(p4.schema_version, 4);
        assert_eq!(p4.module_params, vec![("Numerics".to_string(), "urf_p".to_string(), "f:0.3".to_string())]);
        assert!(p4.patch_bcs.is_empty() && p4.cell_zones.is_empty() && p4.report_defs.is_empty() && p4.initialization.is_none() && p4.param_bindings.is_empty() && p4.design_points.is_empty());
    }
}
