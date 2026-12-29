//! `project.toml` v5 DTOs, canonical TOML serializer, and parser helpers.

use super::project::{escape_toml_str, fmt_f64, parse_bool, parse_f64, parse_toml_str, parse_u32};

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectPatchBc {
    pub patch_id: u32, pub patch_name: String, pub flow_bc_kind: String,
    pub velocity_mag_ms: f64, pub gauge_pressure_pa: f64, pub thermal_bc_mode: String,
    pub wall_temp_k: f64, pub heat_flux_w_m2: f64, pub h_conv_w_m2k: f64,
    pub t_free_stream_k: f64, pub shell_enabled: bool, pub shell_thickness_m: f64,
    pub shell_layers: u32, pub shell_k_wm_k: f64, pub r_contact_m2kw: f64,
    pub spatial_rule_dsl: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectCellZone {
    pub name: String, pub kind: String, pub material: String,
    pub mrf_enabled: bool, pub mrf_rpm: f64, pub porous_enabled: bool,
    pub heat_source_w_m3: f64, pub battery_role: String,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectReportDef {
    pub name: String, pub kind: String, pub field: String, pub targets_csv: String,
    pub report_plot: bool, pub report_file: bool, pub stop_enabled: bool, pub stop_std_tol: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectInitConfig {
    pub method: String,
    pub ref_zone: String,
    pub init_p_pa: f64,
    pub init_t_k: f64,
    pub init_u_ms: [f64; 3],
    pub warmstart_ip_path: String,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectParamBinding {
    pub id: String,
    pub label: String,
    pub unit: String,
    pub base_value: f64,
    pub min_value: f64,
    pub max_value: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectDesignPoint {
    pub name: String,
    pub inputs_csv: String,
    pub cd_counts: f64,
    pub dp0_loss_pct: f64,
    pub tmax_k: f64,
    pub mass_kg: f64,
    pub status: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum V5Section { Initialization, PatchBcs, CellZones, ReportDefs, ParamBindings, DesignPoints }

impl V5Section {
    pub(super) fn name(self) -> &'static str {
        match self {
            Self::Initialization => "[initialization]",
            Self::PatchBcs => "[[patch_bcs]]",
            Self::CellZones => "[[cell_zones]]",
            Self::ReportDefs => "[[report_defs]]",
            Self::ParamBindings => "[[param_bindings]]",
            Self::DesignPoints => "[[design_points]]",
        }
    }
}

pub(super) fn v5_section_from_header(line: &str) -> Option<V5Section> {
    match line {
        "[initialization]" => Some(V5Section::Initialization), "[[patch_bcs]]" => Some(V5Section::PatchBcs),
        "[[cell_zones]]" => Some(V5Section::CellZones), "[[report_defs]]" => Some(V5Section::ReportDefs),
        "[[param_bindings]]" => Some(V5Section::ParamBindings), "[[design_points]]" => Some(V5Section::DesignPoints),
        _ => None,
    }
}

fn ws(o: &mut String, k: &str, v: &str) { o.push_str(&format!("{k} = \"{}\"\n", escape_toml_str(v))); }
fn wf(o: &mut String, k: &str, v: f64) { o.push_str(&format!("{k} = {}\n", fmt_f64(v))); }
fn wu(o: &mut String, k: &str, v: u32) { o.push_str(&format!("{k} = {v}\n")); }
fn wb(o: &mut String, k: &str, v: bool) { o.push_str(&format!("{k} = {v}\n")); }

/// Appends optional v5 TOML sections with alphabetically sorted keys.
pub(super) fn append_v5_sections(
    patch_bcs: &[ProjectPatchBc], cell_zones: &[ProjectCellZone], report_defs: &[ProjectReportDef],
    initialization: Option<&ProjectInitConfig>, param_bindings: &[ProjectParamBinding],
    design_points: &[ProjectDesignPoint], o: &mut String,
) {
    if let Some(i) = initialization {
        o.push_str("\n[initialization]\n");
        wf(o, "init_p_pa", i.init_p_pa); wf(o, "init_t_k", i.init_t_k);
        o.push_str(&format!("init_u_ms = [{}, {}, {}]\n", fmt_f64(i.init_u_ms[0]), fmt_f64(i.init_u_ms[1]), fmt_f64(i.init_u_ms[2])));
        ws(o, "method", &i.method); ws(o, "ref_zone", &i.ref_zone); ws(o, "warmstart_ip_path", &i.warmstart_ip_path);
    }
    for b in patch_bcs {
        o.push_str("\n[[patch_bcs]]\n");
        ws(o, "flow_bc_kind", &b.flow_bc_kind); wf(o, "gauge_pressure_pa", b.gauge_pressure_pa);
        wf(o, "h_conv_w_m2k", b.h_conv_w_m2k); wf(o, "heat_flux_w_m2", b.heat_flux_w_m2);
        wu(o, "patch_id", b.patch_id); ws(o, "patch_name", &b.patch_name);
        wf(o, "r_contact_m2kw", b.r_contact_m2kw); wb(o, "shell_enabled", b.shell_enabled);
        wf(o, "shell_k_wm_k", b.shell_k_wm_k); wu(o, "shell_layers", b.shell_layers); wf(o, "shell_thickness_m", b.shell_thickness_m);
        if let Some(ref dsl) = b.spatial_rule_dsl { ws(o, "spatial_rule_dsl", dsl); }
        wf(o, "t_free_stream_k", b.t_free_stream_k); ws(o, "thermal_bc_mode", &b.thermal_bc_mode);
        wf(o, "velocity_mag_ms", b.velocity_mag_ms); wf(o, "wall_temp_k", b.wall_temp_k);
    }
    for z in cell_zones {
        o.push_str("\n[[cell_zones]]\n");
        ws(o, "battery_role", &z.battery_role); wf(o, "heat_source_w_m3", z.heat_source_w_m3); ws(o, "kind", &z.kind);
        ws(o, "material", &z.material); wb(o, "mrf_enabled", z.mrf_enabled); wf(o, "mrf_rpm", z.mrf_rpm);
        ws(o, "name", &z.name); wb(o, "porous_enabled", z.porous_enabled);
    }
    for r in report_defs {
        o.push_str("\n[[report_defs]]\n");
        ws(o, "field", &r.field); ws(o, "kind", &r.kind); ws(o, "name", &r.name);
        wb(o, "report_file", r.report_file); wb(o, "report_plot", r.report_plot);
        wb(o, "stop_enabled", r.stop_enabled); wf(o, "stop_std_tol", r.stop_std_tol); ws(o, "targets_csv", &r.targets_csv);
    }
    for pb in param_bindings {
        o.push_str("\n[[param_bindings]]\n");
        wf(o, "base_value", pb.base_value); ws(o, "id", &pb.id); ws(o, "label", &pb.label);
        wf(o, "max_value", pb.max_value); wf(o, "min_value", pb.min_value); ws(o, "unit", &pb.unit);
    }
    for dp in design_points {
        o.push_str("\n[[design_points]]\n");
        wf(o, "cd_counts", dp.cd_counts); wf(o, "dp0_loss_pct", dp.dp0_loss_pct); ws(o, "inputs_csv", &dp.inputs_csv);
        wf(o, "mass_kg", dp.mass_kg); ws(o, "name", &dp.name); ws(o, "status", &dp.status); wf(o, "tmax_k", dp.tmax_k);
    }
}

pub(super) struct V5Parsed {
    pub patch_bcs: Vec<ProjectPatchBc>, pub cell_zones: Vec<ProjectCellZone>,
    pub report_defs: Vec<ProjectReportDef>, pub initialization: Option<ProjectInitConfig>,
    pub param_bindings: Vec<ProjectParamBinding>, pub design_points: Vec<ProjectDesignPoint>,
}

#[derive(Default)]
struct PendingPatchBc {
    patch_id: Option<u32>, patch_name: Option<String>, flow_bc_kind: Option<String>,
    velocity_mag_ms: Option<f64>, gauge_pressure_pa: Option<f64>, thermal_bc_mode: Option<String>,
    wall_temp_k: Option<f64>, heat_flux_w_m2: Option<f64>, h_conv_w_m2k: Option<f64>,
    t_free_stream_k: Option<f64>, shell_enabled: Option<bool>, shell_thickness_m: Option<f64>,
    shell_layers: Option<u32>, shell_k_wm_k: Option<f64>, r_contact_m2kw: Option<f64>, spatial_rule_dsl: Option<String>,
}
#[derive(Default)]
struct PendingCellZone {
    name: Option<String>, kind: Option<String>, material: Option<String>, mrf_enabled: Option<bool>,
    mrf_rpm: Option<f64>, porous_enabled: Option<bool>, heat_source_w_m3: Option<f64>, battery_role: Option<String>,
}
#[derive(Default)]
struct PendingReportDef {
    name: Option<String>, kind: Option<String>, field: Option<String>, targets_csv: Option<String>,
    report_plot: Option<bool>, report_file: Option<bool>, stop_enabled: Option<bool>, stop_std_tol: Option<f64>,
}
#[derive(Default)]
struct PendingInitConfig {
    method: Option<String>, ref_zone: Option<String>, init_p_pa: Option<f64>,
    init_t_k: Option<f64>, init_u_ms: Option<[f64; 3]>, warmstart_ip_path: Option<String>,
}
#[derive(Default)]
struct PendingParamBinding {
    id: Option<String>, label: Option<String>, unit: Option<String>,
    base_value: Option<f64>, min_value: Option<f64>, max_value: Option<f64>,
}
#[derive(Default)]
struct PendingDesignPoint {
    name: Option<String>, inputs_csv: Option<String>, cd_counts: Option<f64>,
    dp0_loss_pct: Option<f64>, tmax_k: Option<f64>, mass_kg: Option<f64>, status: Option<String>,
}

#[derive(Default)]
pub(super) struct PendingV5 {
    seen_init: bool, init: PendingInitConfig,
    patch_bcs: Vec<ProjectPatchBc>, cur_patch: Option<PendingPatchBc>,
    cell_zones: Vec<ProjectCellZone>, cur_zone: Option<PendingCellZone>,
    report_defs: Vec<ProjectReportDef>, cur_report: Option<PendingReportDef>,
    param_bindings: Vec<ProjectParamBinding>, cur_param: Option<PendingParamBinding>,
    design_points: Vec<ProjectDesignPoint>, cur_dp: Option<PendingDesignPoint>,
}

macro_rules! kv {
    ($t:expr, $sec:expr, $k:expr, $v:expr, $ln:expr; $( $n:literal => $f:ident : $p:ident ),+ $(,)?) => {
        match $k {
            $( $n => put(&mut $t.$f, $p($v, $ln)?, $sec, $k, $ln)?, )+
            _ => return Err(format!("line {}: unknown key '{}' in {}", $ln, $k, $sec.name())),
        }
    };
}

impl PendingV5 {
    pub(super) fn enter_section(&mut self, sec: V5Section, ln: usize) -> Result<(), String> {
        match sec {
            V5Section::Initialization => {
                if self.seen_init { return Err(format!("line {ln}: duplicate section '[initialization]'")); }
                self.seen_init = true;
            }
            V5Section::PatchBcs => self.cur_patch = Some(PendingPatchBc::default()),
            V5Section::CellZones => self.cur_zone = Some(PendingCellZone::default()),
            V5Section::ReportDefs => self.cur_report = Some(PendingReportDef::default()),
            V5Section::ParamBindings => self.cur_param = Some(PendingParamBinding::default()),
            V5Section::DesignPoints => self.cur_dp = Some(PendingDesignPoint::default()),
        }
        Ok(())
    }

    pub(super) fn flush_section(&mut self, sec: V5Section, ln: usize) -> Result<(), String> {
        match sec {
            V5Section::Initialization => {}
            V5Section::PatchBcs => if let Some(b) = self.cur_patch.take() {
                self.patch_bcs.push(ProjectPatchBc {
                    patch_id: req(b.patch_id, sec, "patch_id", ln)?, patch_name: req(b.patch_name, sec, "patch_name", ln)?,
                    flow_bc_kind: req(b.flow_bc_kind, sec, "flow_bc_kind", ln)?,
                    velocity_mag_ms: b.velocity_mag_ms.unwrap_or(0.0), gauge_pressure_pa: b.gauge_pressure_pa.unwrap_or(0.0),
                    thermal_bc_mode: b.thermal_bc_mode.unwrap_or_default(), wall_temp_k: b.wall_temp_k.unwrap_or(0.0),
                    heat_flux_w_m2: b.heat_flux_w_m2.unwrap_or(0.0), h_conv_w_m2k: b.h_conv_w_m2k.unwrap_or(0.0),
                    t_free_stream_k: b.t_free_stream_k.unwrap_or(0.0), shell_enabled: b.shell_enabled.unwrap_or(false),
                    shell_thickness_m: b.shell_thickness_m.unwrap_or(0.0), shell_layers: b.shell_layers.unwrap_or(0),
                    shell_k_wm_k: b.shell_k_wm_k.unwrap_or(0.0), r_contact_m2kw: b.r_contact_m2kw.unwrap_or(0.0),
                    spatial_rule_dsl: b.spatial_rule_dsl,
                });
            },
            V5Section::CellZones => if let Some(z) = self.cur_zone.take() {
                self.cell_zones.push(ProjectCellZone {
                    name: req(z.name, sec, "name", ln)?, kind: req(z.kind, sec, "kind", ln)?,
                    material: z.material.unwrap_or_default(), mrf_enabled: z.mrf_enabled.unwrap_or(false),
                    mrf_rpm: z.mrf_rpm.unwrap_or(0.0), porous_enabled: z.porous_enabled.unwrap_or(false),
                    heat_source_w_m3: z.heat_source_w_m3.unwrap_or(0.0), battery_role: z.battery_role.unwrap_or_default(),
                });
            },
            V5Section::ReportDefs => if let Some(r) = self.cur_report.take() {
                self.report_defs.push(ProjectReportDef {
                    name: req(r.name, sec, "name", ln)?, kind: req(r.kind, sec, "kind", ln)?,
                    field: r.field.unwrap_or_default(), targets_csv: r.targets_csv.unwrap_or_default(),
                    report_plot: r.report_plot.unwrap_or(false), report_file: r.report_file.unwrap_or(false),
                    stop_enabled: r.stop_enabled.unwrap_or(false), stop_std_tol: r.stop_std_tol.unwrap_or(0.0),
                });
            },
            V5Section::ParamBindings => if let Some(p) = self.cur_param.take() {
                self.param_bindings.push(ProjectParamBinding {
                    id: req(p.id, sec, "id", ln)?, label: req(p.label, sec, "label", ln)?,
                    unit: p.unit.unwrap_or_default(), base_value: p.base_value.unwrap_or(0.0),
                    min_value: p.min_value.unwrap_or(0.0), max_value: p.max_value.unwrap_or(0.0),
                });
            },
            V5Section::DesignPoints => if let Some(d) = self.cur_dp.take() {
                self.design_points.push(ProjectDesignPoint {
                    name: req(d.name, sec, "name", ln)?, inputs_csv: d.inputs_csv.unwrap_or_default(),
                    cd_counts: d.cd_counts.unwrap_or(0.0), dp0_loss_pct: d.dp0_loss_pct.unwrap_or(0.0),
                    tmax_k: d.tmax_k.unwrap_or(0.0), mass_kg: d.mass_kg.unwrap_or(0.0), status: d.status.unwrap_or_default(),
                });
            },
        }
        Ok(())
    }

    /// Parses one `key = val` line belonging to an active v5 TOML section.
    pub(super) fn parse_v5_line(&mut self, sec: V5Section, k: &str, v: &str, ln: usize) -> Result<(), String> {
        let int_err = || format!("line {ln}: internal {} parser error", sec.name());
        match sec {
            V5Section::Initialization => kv!(self.init, sec, k, v, ln;
                "init_p_pa" => init_p_pa: parse_f64, "init_t_k" => init_t_k: parse_f64,
                "init_u_ms" => init_u_ms: parse_f64_triple, "method" => method: parse_toml_str,
                "ref_zone" => ref_zone: parse_toml_str, "warmstart_ip_path" => warmstart_ip_path: parse_toml_str),
            V5Section::PatchBcs => kv!(self.cur_patch.as_mut().ok_or_else(int_err)?, sec, k, v, ln;
                "flow_bc_kind" => flow_bc_kind: parse_toml_str, "gauge_pressure_pa" => gauge_pressure_pa: parse_f64,
                "h_conv_w_m2k" => h_conv_w_m2k: parse_f64, "heat_flux_w_m2" => heat_flux_w_m2: parse_f64,
                "patch_id" => patch_id: parse_u32, "patch_name" => patch_name: parse_toml_str,
                "r_contact_m2kw" => r_contact_m2kw: parse_f64, "shell_enabled" => shell_enabled: parse_bool,
                "shell_k_wm_k" => shell_k_wm_k: parse_f64, "shell_layers" => shell_layers: parse_u32,
                "shell_thickness_m" => shell_thickness_m: parse_f64, "spatial_rule_dsl" => spatial_rule_dsl: parse_toml_str,
                "t_free_stream_k" => t_free_stream_k: parse_f64, "thermal_bc_mode" => thermal_bc_mode: parse_toml_str,
                "velocity_mag_ms" => velocity_mag_ms: parse_f64, "wall_temp_k" => wall_temp_k: parse_f64),
            V5Section::CellZones => kv!(self.cur_zone.as_mut().ok_or_else(int_err)?, sec, k, v, ln;
                "battery_role" => battery_role: parse_toml_str, "heat_source_w_m3" => heat_source_w_m3: parse_f64,
                "kind" => kind: parse_toml_str, "material" => material: parse_toml_str,
                "mrf_enabled" => mrf_enabled: parse_bool, "mrf_rpm" => mrf_rpm: parse_f64,
                "name" => name: parse_toml_str, "porous_enabled" => porous_enabled: parse_bool),
            V5Section::ReportDefs => kv!(self.cur_report.as_mut().ok_or_else(int_err)?, sec, k, v, ln;
                "field" => field: parse_toml_str, "kind" => kind: parse_toml_str, "name" => name: parse_toml_str,
                "report_file" => report_file: parse_bool, "report_plot" => report_plot: parse_bool,
                "stop_enabled" => stop_enabled: parse_bool, "stop_std_tol" => stop_std_tol: parse_f64,
                "targets_csv" => targets_csv: parse_toml_str),
            V5Section::ParamBindings => kv!(self.cur_param.as_mut().ok_or_else(int_err)?, sec, k, v, ln;
                "base_value" => base_value: parse_f64, "id" => id: parse_toml_str, "label" => label: parse_toml_str,
                "max_value" => max_value: parse_f64, "min_value" => min_value: parse_f64, "unit" => unit: parse_toml_str),
            V5Section::DesignPoints => kv!(self.cur_dp.as_mut().ok_or_else(int_err)?, sec, k, v, ln;
                "cd_counts" => cd_counts: parse_f64, "dp0_loss_pct" => dp0_loss_pct: parse_f64,
                "inputs_csv" => inputs_csv: parse_toml_str, "mass_kg" => mass_kg: parse_f64,
                "name" => name: parse_toml_str, "status" => status: parse_toml_str, "tmax_k" => tmax_k: parse_f64),
        }
        Ok(())
    }

    pub(super) fn finish(self) -> Result<V5Parsed, String> {
        let initialization = if self.seen_init {
            Some(ProjectInitConfig {
                method: self.init.method.ok_or("missing required key [initialization].method")?,
                ref_zone: self.init.ref_zone.unwrap_or_default(), init_p_pa: self.init.init_p_pa.unwrap_or(0.0),
                init_t_k: self.init.init_t_k.unwrap_or(0.0), init_u_ms: self.init.init_u_ms.unwrap_or([0.0; 3]),
                warmstart_ip_path: self.init.warmstart_ip_path.unwrap_or_default(),
            })
        } else { None };
        Ok(V5Parsed {
            patch_bcs: self.patch_bcs, cell_zones: self.cell_zones, report_defs: self.report_defs,
            initialization, param_bindings: self.param_bindings, design_points: self.design_points,
        })
    }
}

fn put<T>(slot: &mut Option<T>, val: T, sec: V5Section, key: &str, ln: usize) -> Result<(), String> {
    if slot.is_some() { return Err(format!("line {ln}: duplicate key '{key}' in {}", sec.name())); }
    *slot = Some(val); Ok(())
}
fn req<T>(slot: Option<T>, sec: V5Section, key: &str, ln: usize) -> Result<T, String> {
    slot.ok_or_else(|| format!("line {ln}: {} entry missing '{key}'", sec.name()))
}
fn parse_f64_triple(raw: &str, ln: usize) -> Result<[f64; 3], String> {
    let inner = raw.strip_prefix('[').and_then(|r| r.strip_suffix(']'))
        .ok_or_else(|| format!("line {ln}: expected '[f64, f64, f64]' array, got '{raw}'"))?;
    let parts: Vec<&str> = inner.split(',').map(str::trim).collect();
    if parts.len() != 3 || parts.iter().any(|p| p.is_empty()) {
        return Err(format!("line {ln}: init_u_ms must have exactly 3 entries"));
    }
    Ok([parse_f64(parts[0], ln)?, parse_f64(parts[1], ln)?, parse_f64(parts[2], ln)?])
}
