//! Lossless `project.toml` v4 serialization/loading and `.set` / `.ip` dialog dispatchers.

use std::path::PathBuf;

use crate::app_post_viz::{apply_project_field_presets, collect_project_field_presets};
use crate::io::{ProjectIntent, ProjectMeshConfig, ProjectRefinementZone};
use crate::ipc::IpcClient;
use crate::state::backend_session::{BackendAction, RefinementZoneSpec, SolverExecMode};
use crate::state::physics_catalog;
use crate::state::{ActivePhysicsBlock, CockpitState, ParamValue};
use crate::ui::display_units::{LengthUnit, PressureUnit, TempUnit};
use crate::ui::theme::CockpitThemeId;

fn encode_param_value(v: &ParamValue) -> String {
    match v {
        ParamValue::Float(f) => format!("f:{f:.17}"),
        ParamValue::Bool(b) => format!("b:{b}"),
        ParamValue::Text(s) => format!("s:{s}"),
    }
}

fn decode_param_value(raw: &str) -> ParamValue {
    if let Some(rest) = raw.strip_prefix("f:") {
        if let Ok(f) = rest.parse::<f64>() {
            return ParamValue::Float(f);
        }
    } else if let Some(rest) = raw.strip_prefix("b:") {
        if rest == "true" {
            return ParamValue::Bool(true);
        } else if rest == "false" {
            return ParamValue::Bool(false);
        }
    } else if let Some(rest) = raw.strip_prefix("s:") {
        return ParamValue::Text(rest.to_string());
    }
    ParamValue::Text(raw.to_string())
}

fn solver_mode_to_str(mode: SolverExecMode) -> &'static str {
    match mode {
        SolverExecMode::NativeCpp20 => "native_cpp20",
        SolverExecMode::MultiphysicsCpp20 => "multiphysics_cpp20",
        SolverExecMode::OpenFoamSubprocess => "subprocess",
        SolverExecMode::DryRun => "dry_run",
    }
}

fn solver_mode_from_str(s: &str) -> SolverExecMode {
    match s {
        "multiphysics_cpp20" => SolverExecMode::MultiphysicsCpp20,
        "subprocess" => SolverExecMode::OpenFoamSubprocess,
        "dry_run" => SolverExecMode::DryRun,
        _ => SolverExecMode::NativeCpp20,
    }
}

/// Opens a `project.toml` (v1-v4) via native file picker and restores state losslessly.
pub fn trigger_open_project(state: &mut CockpitState) {
    let Some(path) = rfd::FileDialog::new()
        .add_filter("CFDSolver Project Intent", &["toml"])
        .pick_file()
    else {
        return;
    };
    let intent = match ProjectIntent::load_from_path(&path) {
        Ok(i) => i,
        Err(e) => {
            state.last_status_msg = format!("Open project.toml failed: {e}");
            return;
        }
    };
    state.import_unit = intent.import_unit;
    state.selected_fluid_material = intent.fluid_material;
    state.selected_solid_material = intent.solid_material;
    let fallbacks = physics_catalog::build_fallback_schemas();
    let mut blocks: Vec<_> = intent
        .active_modules
        .into_iter()
        .filter_map(|(id, var)| {
            let sc = state
                .schema_catalog
                .iter()
                .find(|s| s.module_id == id)
                .or_else(|| fallbacks.iter().find(|s| s.module_id == id))?;
            let mut b = ActivePhysicsBlock::from_schema(sc);
            physics_catalog::hydrate_block_defaults(&mut b);
            if !var.is_empty() {
                b.variant = var;
            }
            Some(b)
        })
        .collect();
    for (mod_id, key, raw_val) in intent.module_params {
        if let Some(b) = blocks.iter_mut().find(|b| b.module_id == mod_id) {
            b.values.insert(key, decode_param_value(&raw_val));
        }
    }
    if !blocks.is_empty() {
        state.active_blocks = blocks;
    }
    state.graph.cht_params.scheme = intent.cht_scheme;
    state.graph.cht_params.r_contact_m2kw = intent.cht_r_contact;
    state.gizmos.farfield.upstream_l = intent.farfield_multipliers[0];
    state.gizmos.farfield.downstream_l = intent.farfield_multipliers[1];
    state.gizmos.farfield.lateral_l = intent.farfield_multipliers[2];
    state.gizmos.mrf.rpm = intent.mrf_rpm;
    if let Some(m) = intent.mesh {
        state.backend.mesh_base_cell_mm = m.base_cell_mm;
        state.backend.mesh_domain_mode = m.domain_mode;
        state.backend.bl_layers = m.bl_layers;
        state.backend.bl_growth_ratio = m.bl_growth_ratio;
        state.backend.bl_first_layer_um = m.bl_first_layer_um;
    }
    state.backend.refinement_zones = intent
        .refinement_zones
        .into_iter()
        .map(|z| RefinementZoneSpec {
            target_patch: z.target_patch,
            level: z.level,
            radius_m: z.radius_m,
            size_m: z.size_m,
        })
        .collect();
    if let Some(cp) = intent.cad_path {
        state.backend.active_cad_path = Some(PathBuf::from(cp));
    }
    if let Some(cd) = intent.case_dir {
        state.backend.active_case_dir = Some(PathBuf::from(cd));
    }
    if let Some(sm) = intent.solver_mode.as_deref() {
        state.backend.selected_solver_mode = solver_mode_from_str(sm);
    }
    if let Some(ranks) = intent.mpi_ranks {
        state.backend.mpi_ranks = ranks.max(1);
    }
    if let Some(et) = intent.end_time {
        state.backend.end_time = et;
    }
    if let Some(wi) = intent.write_interval {
        state.backend.write_interval = wi;
    }
    if let Some(tr) = intent.target_residual {
        state.solve.target_residual = tr;
    }
    if let Some([tu, pu, lu]) = intent.display_units {
        if let Some(t) = TempUnit::ALL.into_iter().find(|u| u.label() == tu) {
            state.backend.display_units.temp = t;
        }
        if let Some(p) = PressureUnit::ALL.into_iter().find(|u| u.label() == pu) {
            state.backend.display_units.pressure = p;
        }
        if let Some(l) = LengthUnit::ALL.into_iter().find(|u| u.label() == lu) {
            state.backend.display_units.length = l;
        }
    }
    apply_project_field_presets(state, intent.field_presets);
    if let Some(th) = intent.ui_theme.as_deref().and_then(CockpitThemeId::from_id_str) {
        state.ui_theme = th;
        state.theme_dirty = true;
    }
    state.sync_graph();
    state.previz_dirty = true;
    state.viewport_dirty = true;
    state.last_status_msg = format!("Loaded {}", path.display());
}

/// Saves the complete cockpit setup as a lossless `project.toml` v4 file.
pub fn trigger_save_project(state: &mut CockpitState) {
    let Some(path) = rfd::FileDialog::new()
        .add_filter("CFDSolver Project Intent", &["toml"])
        .set_file_name("project.toml")
        .save_file()
    else {
        return;
    };
    let mut module_params = Vec::new();
    for b in &state.active_blocks {
        for (k, v) in &b.values {
            module_params.push((b.module_id.clone(), k.clone(), encode_param_value(v)));
        }
    }
    let intent = ProjectIntent {
        schema_version: 4,
        geometry_name: state.surface.name.clone(),
        import_unit: state.import_unit.clone(),
        fluid_material: state.selected_fluid_material.clone(),
        solid_material: state.selected_solid_material.clone(),
        active_modules: state
            .active_blocks
            .iter()
            .map(|b| (b.module_id.clone(), b.variant.clone()))
            .collect(),
        cht_scheme: state.graph.cht_params.scheme.clone(),
        cht_r_contact: state.graph.cht_params.r_contact_m2kw,
        spatial_rules_count: state.spatial_rules.rules.len(),
        farfield_multipliers: [
            state.gizmos.farfield.upstream_l,
            state.gizmos.farfield.downstream_l,
            state.gizmos.farfield.lateral_l,
        ],
        mrf_rpm: state.gizmos.mrf.rpm,
        mesh: Some(ProjectMeshConfig {
            base_cell_mm: state.backend.mesh_base_cell_mm,
            domain_mode: state.backend.mesh_domain_mode.clone(),
            bl_layers: state.backend.bl_layers,
            bl_growth_ratio: state.backend.bl_growth_ratio,
            bl_first_layer_um: state.backend.bl_first_layer_um,
        }),
        refinement_zones: state
            .backend
            .refinement_zones
            .iter()
            .map(|z| ProjectRefinementZone {
                target_patch: z.target_patch.clone(),
                level: z.level,
                radius_m: z.radius_m,
                size_m: z.size_m,
            })
            .collect(),
        field_presets: collect_project_field_presets(state),
        ui_theme: Some(state.ui_theme.id_str().to_string()),
        cad_path: state
            .backend
            .active_cad_path
            .as_ref()
            .map(|p| p.to_string_lossy().into_owned()),
        case_dir: state
            .backend
            .active_case_dir
            .as_ref()
            .map(|p| p.to_string_lossy().into_owned()),
        solver_mode: Some(solver_mode_to_str(state.backend.selected_solver_mode).to_string()),
        mpi_ranks: Some(state.backend.mpi_ranks),
        end_time: Some(state.backend.end_time),
        write_interval: Some(state.backend.write_interval),
        target_residual: Some(state.solve.target_residual),
        display_units: Some([
            state.backend.display_units.temp.label().to_string(),
            state.backend.display_units.pressure.label().to_string(),
            state.backend.display_units.length.label().to_string(),
        ]),
        module_params,
    };
    state.last_status_msg = match intent.save_to_path(&path) {
        Ok(()) => format!("Saved {}", path.display()),
        Err(e) => format!("Save project.toml failed: {e}"),
    };
}

/// Dispatches backend `.set` setup export/import and `.ip` warm-start export/interpolation dialogs.
pub fn dispatch_setup_ip_action(state: &mut CockpitState, ipc: Option<&IpcClient>, action: BackendAction) {
    let Some(ipc) = ipc else {
        state.last_status_msg = "Offline mode - backend IPC required for .set / .ip operations".into();
        return;
    };
    match action {
        BackendAction::ExportSet => {
            let Some(path) = rfd::FileDialog::new()
                .add_filter("CFDSolver Setup (.set)", &["set"])
                .set_file_name("case_setup.set")
                .save_file()
            else {
                return;
            };
            let params = serde_json::json!({
                "output_path": path.to_string_lossy(),
                "case_name": state.backend.case_name,
                "fluid_material": state.selected_fluid_material,
                "solid_material": state.selected_solid_material,
            });
            state.last_status_msg = match ipc.request_setup_export(params) {
                Ok(_) => format!("Exporting setup to {}...", path.display()),
                Err(e) => format!("setup.export RPC failed: {e}"),
            };
        }
        BackendAction::ImportSet => {
            let Some(path) = rfd::FileDialog::new()
                .add_filter("CFDSolver Setup (.set)", &["set"])
                .pick_file()
            else {
                return;
            };
            state.last_status_msg = match ipc.request_setup_import(&path) {
                Ok(_) => format!("Importing setup from {}...", path.display()),
                Err(e) => format!("setup.import RPC failed: {e}"),
            };
        }
        BackendAction::ExportIp => {
            let Some(case_dir) = state.backend.active_case_dir.clone() else {
                state.last_status_msg = "Open or generate a case first to export .ip warm-start".into();
                return;
            };
            let Some(path) = rfd::FileDialog::new()
                .add_filter("Interpolation Data (.ip)", &["ip"])
                .set_file_name("warmstart.ip")
                .save_file()
            else {
                return;
            };
            let params = serde_json::json!({
                "case_dir": case_dir.to_string_lossy(),
                "output_path": path.to_string_lossy(),
                "time_dir": state.backend.selected_time_dir,
            });
            state.last_status_msg = match ipc.request_results_export_ip(params) {
                Ok(_) => format!("Exporting .ip warm-start to {}...", path.display()),
                Err(e) => format!("results.export_ip RPC failed: {e}"),
            };
        }
        BackendAction::InterpolateIp => {
            let Some(case_dir) = state.backend.active_case_dir.clone() else {
                state.last_status_msg = "Open or generate a target case first to interpolate .ip".into();
                return;
            };
            let Some(path) = rfd::FileDialog::new()
                .add_filter("Interpolation Data (.ip)", &["ip"])
                .pick_file()
            else {
                return;
            };
            let params = serde_json::json!({
                "ip_path": path.to_string_lossy(),
                "target_case_dir": case_dir.to_string_lossy(),
            });
            state.last_status_msg = match ipc.request_results_interpolate_fields(params) {
                Ok(_) => format!("Interpolating fields from {}...", path.display()),
                Err(e) => format!("results.interpolate_fields RPC failed: {e}"),
            };
        }
        _ => {}
    }
}
