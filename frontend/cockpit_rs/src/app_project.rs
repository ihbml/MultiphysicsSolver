//! Lossless `project.toml` v4 serialization/loading and `.set` / `.ip` dialog dispatchers.

use std::path::PathBuf;

use crate::app_post_viz::{apply_project_field_presets, collect_project_field_presets};
use crate::io::{
    ProjectCellZone, ProjectDesignPoint, ProjectInitConfig, ProjectIntent, ProjectMeshConfig,
    ProjectParamBinding, ProjectPatchBc, ProjectRefinementZone, ProjectReportDef,
};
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
    if !intent.patch_bcs.is_empty() {
        for pb in intent.patch_bcs {
            let entry = state.setup_tree.patch_bcs.entry(pb.patch_id).or_insert_with(|| {
                crate::state::setup_tree::PatchBcConfig::from_patch_entry(&crate::state::PatchEntry {
                    id: pb.patch_id,
                    name: pb.patch_name.clone(),
                    bc_type: pb.flow_bc_kind.clone(),
                    visible: true,
                    triangle_count: 0,
                })
            });
            entry.patch_name = pb.patch_name;
            entry.flow_bc_kind = pb.flow_bc_kind;
            entry.velocity_mag_ms = pb.velocity_mag_ms;
            entry.gauge_pressure_pa = pb.gauge_pressure_pa;
            entry.thermal_bc_mode = pb.thermal_bc_mode;
            entry.wall_temp_k = pb.wall_temp_k;
            entry.heat_flux_w_m2 = pb.heat_flux_w_m2;
            entry.h_conv_w_m2k = pb.h_conv_w_m2k;
            entry.t_free_stream_k = pb.t_free_stream_k;
            entry.shell_conduction_enabled = pb.shell_enabled;
            entry.shell_thickness_m = pb.shell_thickness_m;
            entry.shell_layers = pb.shell_layers;
            entry.shell_k_wm_k = pb.shell_k_wm_k;
            entry.r_contact_m2kw = pb.r_contact_m2kw;
            entry.spatial_rule_dsl = pb.spatial_rule_dsl;
        }
    }
    if !intent.cell_zones.is_empty() {
        state.setup_tree.cell_zones = intent
            .cell_zones
            .into_iter()
            .map(|z| {
                let mut cz = crate::state::setup_tree::CellZoneConfig {
                    name: z.name,
                    kind: z.kind,
                    material: z.material,
                    mrf_enabled: z.mrf_enabled,
                    mrf_rpm: z.mrf_rpm,
                    mrf_axis: [0.0, 1.0, 0.0],
                    mrf_origin: [0.0; 3],
                    porous_enabled: z.porous_enabled,
                    darcy_d: [1.0e5; 3],
                    forchheimer_f: [0.0; 3],
                    heat_source_w_m3: z.heat_source_w_m3,
                    fixed_values_enabled: false,
                    battery_role: z.battery_role,
                };
                if cz.kind.is_empty() { cz.kind = "fluid".into(); }
                cz
            })
            .collect();
    }
    if !intent.report_defs.is_empty() {
        state.setup_tree.report_defs = intent
            .report_defs
            .into_iter()
            .map(|r| crate::state::setup_tree::ReportDefinitionEntry {
                name: r.name,
                kind: r.kind,
                targets: r.targets_csv.split(',').map(str::trim).filter(|s| !s.is_empty()).map(ToOwned::to_owned).collect(),
                field: r.field,
                direction: [1.0, 0.0, 0.0],
                report_plot: r.report_plot,
                report_file: r.report_file,
                stop_enabled: r.stop_enabled,
                stop_std_tol: r.stop_std_tol,
                stop_window_iters: 25,
                valid: true,
            })
            .collect();
    }
    if let Some(ic) = intent.initialization {
        state.setup_tree.init_cfg.method = ic.method;
        state.setup_tree.init_cfg.ref_zone = ic.ref_zone;
        state.setup_tree.init_cfg.init_p_pa = ic.init_p_pa;
        state.setup_tree.init_cfg.init_t_k = ic.init_t_k;
        state.setup_tree.init_cfg.init_u_ms = ic.init_u_ms;
        state.setup_tree.init_cfg.warmstart_ip_path = ic.warmstart_ip_path;
    }
    if !intent.param_bindings.is_empty() {
        state.setup_tree.param_bindings = intent
            .param_bindings
            .into_iter()
            .map(|b| crate::state::setup_tree::ParamBinding {
                id: b.id,
                label: b.label,
                unit: b.unit,
                base_value: b.base_value,
                min_value: b.min_value,
                max_value: b.max_value,
            })
            .collect();
    }
    if !intent.design_points.is_empty() {
        state.setup_tree.design_points = intent
            .design_points
            .into_iter()
            .map(|dp| crate::state::setup_tree::DesignPointRow {
                name: dp.name,
                inputs: dp.inputs_csv.split(',').filter_map(|p| p.split_once('=').and_then(|(k, v)| v.trim().parse().ok().map(|f| (k.trim().to_string(), f)))).collect(),
                cd_counts: dp.cd_counts,
                dp0_loss_pct: dp.dp0_loss_pct,
                tmax_k: dp.tmax_k,
                mass_kg: dp.mass_kg,
                status: dp.status,
            })
            .collect();
    }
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
        schema_version: 5,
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
        patch_bcs: state.setup_tree.patch_bcs.values().map(|pb| ProjectPatchBc {
            patch_id: pb.patch_id, patch_name: pb.patch_name.clone(), flow_bc_kind: pb.flow_bc_kind.clone(),
            velocity_mag_ms: pb.velocity_mag_ms, gauge_pressure_pa: pb.gauge_pressure_pa,
            thermal_bc_mode: pb.thermal_bc_mode.clone(), wall_temp_k: pb.wall_temp_k,
            heat_flux_w_m2: pb.heat_flux_w_m2, h_conv_w_m2k: pb.h_conv_w_m2k,
            t_free_stream_k: pb.t_free_stream_k, shell_enabled: pb.shell_conduction_enabled,
            shell_thickness_m: pb.shell_thickness_m, shell_layers: pb.shell_layers,
            shell_k_wm_k: pb.shell_k_wm_k, r_contact_m2kw: pb.r_contact_m2kw,
            spatial_rule_dsl: pb.spatial_rule_dsl.clone(),
        }).collect(),
        cell_zones: state.setup_tree.cell_zones.iter().map(|z| ProjectCellZone {
            name: z.name.clone(), kind: z.kind.clone(), material: z.material.clone(),
            mrf_enabled: z.mrf_enabled, mrf_rpm: z.mrf_rpm, porous_enabled: z.porous_enabled,
            heat_source_w_m3: z.heat_source_w_m3, battery_role: z.battery_role.clone(),
        }).collect(),
        report_defs: state.setup_tree.report_defs.iter().map(|r| ProjectReportDef {
            name: r.name.clone(), kind: r.kind.clone(), field: r.field.clone(),
            targets_csv: r.targets.join(","), report_plot: r.report_plot,
            report_file: r.report_file, stop_enabled: r.stop_enabled, stop_std_tol: r.stop_std_tol,
        }).collect(),
        initialization: Some(ProjectInitConfig {
            method: state.setup_tree.init_cfg.method.clone(),
            ref_zone: state.setup_tree.init_cfg.ref_zone.clone(),
            init_p_pa: state.setup_tree.init_cfg.init_p_pa,
            init_t_k: state.setup_tree.init_cfg.init_t_k,
            init_u_ms: state.setup_tree.init_cfg.init_u_ms,
            warmstart_ip_path: state.setup_tree.init_cfg.warmstart_ip_path.clone(),
        }),
        param_bindings: state.setup_tree.param_bindings.iter().map(|b| ProjectParamBinding {
            id: b.id.clone(), label: b.label.clone(), unit: b.unit.clone(),
            base_value: b.base_value, min_value: b.min_value, max_value: b.max_value,
        }).collect(),
        design_points: state.setup_tree.design_points.iter().map(|dp| ProjectDesignPoint {
            name: dp.name.clone(),
            inputs_csv: dp.inputs.iter().map(|(k, v)| format!("{k}={v:.6}")).collect::<Vec<_>>().join(","),
            cd_counts: dp.cd_counts, dp0_loss_pct: dp.dp0_loss_pct,
            tmax_k: dp.tmax_k, mass_kg: dp.mass_kg, status: dp.status.clone(),
        }).collect(),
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
