//! Backend IPC action dispatcher and event handler bridging `IpcClient` to `CockpitState`.

use std::path::{Path, PathBuf};

use crate::app_backend_payloads::{
    build_mesh_generate_params, build_module_configs_json, build_rich_patches_json,
    extract_module_params_json,
};
use crate::io::{
    foam_mesh_to_surface, load_materials_db, parse_cfdgeo01, parse_cfdfld01,
    parse_cfdmsh02, SurfaceRenderData,
};
use crate::ipc::{IpcClient, IpcEvent};
use crate::render::colormaps::ColormapId;
use crate::render::CameraState;
use crate::state::backend_session::{BackendAction, SolverExecMode};
use crate::state::solve_state::ResidualPoint;
use crate::state::{BackendStatus, CockpitState, ShadingMode, WorkspaceTab};

fn map_module_name(module_id: &str) -> String {
    match module_id {
        "Viscous" => "Viscous & Turbulence".into(),
        "Species" => "Species & Chemistry".into(),
        other => other.to_string(),
    }
}

fn active_backend_modules(state: &CockpitState) -> Vec<String> { state.active_blocks.iter().map(|b| map_module_name(&b.module_id)).collect() }
fn temp_cases_root() -> PathBuf { std::env::temp_dir().join("cfdsolver_cases") }
fn report_rpc(state: &mut CockpitState, label: &str, res: Result<u64, String>, ok_msg: String) {
    state.last_status_msg = match res { Ok(_) => ok_msg, Err(e) => format!("{label} RPC failed: {e}") };
}

fn trigger_generate_case(state: &mut CockpitState, ipc: Option<&IpcClient>) {
    let Some(ipc) = ipc else { state.last_status_msg = "Offline mode - cannot generate OpenFOAM case".into(); return; };
    let mut params = serde_json::json!({
        "case_name": state.backend.case_name,
        "target_dir": temp_cases_root().to_string_lossy(),
        "solver_name": state.backend.recommended_solver,
        "end_time": state.backend.end_time,
        "delta_t": state.solve.dt_s,
        "write_interval": state.backend.write_interval,
        "mpi_ranks": state.backend.mpi_ranks,
        "patches": build_rich_patches_json(state),
        "active_modules": active_backend_modules(state),
        "module_configs": build_module_configs_json(state),
    });
    if let Some(obj) = params.as_object_mut() {
        if let Some(gid) = &state.backend.active_geometry_id {
            obj.insert("geometry_id".into(), serde_json::json!(gid));
        }
        for (key, mod_id) in [
            ("numerics", "Numerics"),
            ("operating_conditions", "OperatingConditions"),
            ("surface_monitors", "SurfaceMonitors"),
        ] {
            if let Some(val) = extract_module_params_json(state, mod_id) {
                obj.insert(key.into(), val);
            }
        }
    }
    let res = ipc.request_case_generate_full(params);
    let ok = format!("Generating OpenFOAM case '{}' ({})...", state.backend.case_name, state.backend.recommended_solver);
    report_rpc(state, "case.generate", res, ok);
}

fn load_case_polymesh(case_dir: &Path, state: &mut CockpitState, camera: &mut CameraState) -> bool {
    let poly_dir = case_dir.join("constant").join("polyMesh");
    if !poly_dir.exists() {
        return false;
    }
    match foam_fast_io::load_poly_mesh(&poly_dir) {
        Ok(fm) => {
            let name = case_dir.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "polyMesh".into());
            let surf = foam_mesh_to_surface(name, &fm);
            camera.fit_aabb(surf.aabb_min, surf.aabb_max);
            state.set_surface(surf);
            true
        }
        Err(e) => {
            state.last_status_msg = format!("Failed to load polyMesh from {}: {e}", poly_dir.display());
            false
        }
    }
}

fn fluid_rho_nu(state: &CockpitState) -> (f64, f64) {
    if let Some(m) = state.materials.iter().find(|m| m.name == state.selected_fluid_material) {
        let rho = m.density.max(1e-6);
        (rho, (m.viscosity.unwrap_or(1.825e-5).max(1e-12) / rho).max(1e-9))
    } else {
        (1.225, 1.5e-5)
    }
}

fn extract_field_scalars(val: &serde_json::Value) -> Vec<f32> {
    match val {
        serde_json::Value::Array(items) => items
            .iter()
            .map(|e| match e {
                serde_json::Value::Number(n) => n.as_f64().unwrap_or(f64::NAN) as f32,
                serde_json::Value::Array(c) => c.iter().filter_map(|x| x.as_f64()).map(|x| x * x).sum::<f64>().sqrt() as f32,
                _ => f32::NAN,
            })
            .collect(),
        serde_json::Value::Number(n) => vec![n.as_f64().unwrap_or(f64::NAN) as f32],
        _ => Vec::new(),
    }
}

fn apply_cell_scalars_to_post(state: &mut CockpitState, cell_scalars: Vec<f32>, colormap: Option<ColormapId>, zero_lock: bool) {
    let (n_verts, n_tris) = (state.surface.positions_f64.len(), cell_scalars.len().min(state.surface.indices.len() / 3));
    let (mut vert_sum, mut vert_cnt) = (vec![0.0_f64; n_verts], vec![0u32; n_verts]);
    let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
    for (t, &v) in cell_scalars.iter().enumerate() {
        if v.is_finite() { lo = lo.min(v); hi = hi.max(v); }
        if t < n_tris && v.is_finite() {
            for k in 0..3 {
                let vi = state.surface.indices[t * 3 + k] as usize;
                if vi < n_verts { vert_sum[vi] += f64::from(v); vert_cnt[vi] += 1; }
            }
        }
    }
    let vertex_scalars = vert_sum.into_iter().zip(vert_cnt)
        .map(|(s, c)| if c > 0 { (s / f64::from(c)) as f32 } else { 0.0_f32 }).collect();
    if !lo.is_finite() || !hi.is_finite() { lo = 0.0; hi = 1.0; }
    else if (hi - lo).abs() < 1.0e-6 { hi = lo + 1.0; }
    if zero_lock { let lim = lo.abs().max(hi.abs()).max(1.0e-6); lo = -lim; hi = lim; }
    if let Some(cmap) = colormap { state.post.colormap = cmap; }
    state.post.min_val = lo; state.post.max_val = hi; state.post.auto_range = false;
    state.post.zero_lock = zero_lock; state.post.flat_per_cell = true;
    state.post.cell_scalars = cell_scalars; state.post.vertex_scalars = vertex_scalars;
    state.shading = ShadingMode::UnlitScientific;
    state.sci_lut_dirty = true; state.custom_field_upload_pending = true;
    state.previz_dirty = true; state.viewport_dirty = true;
}

/// Drains and executes all queued `BackendAction` commands from the UI.
pub fn dispatch_backend_actions(
    state: &mut CockpitState,
    ipc: Option<&IpcClient>,
    camera: &mut CameraState,
) {
    let actions = std::mem::take(&mut state.backend.pending_actions);
    for action in actions {
        match action {
            BackendAction::ResetAllDefaults => state.reset_all_to_defaults(),
            BackendAction::ReconnectBackend => {
                // Actual IPC respawn handled in CfdCockpitApp::handle_special_backend_actions.
                state.last_status_msg = "Reconnecting to backend.ipc.service...".into();
            }
            BackendAction::CancelActiveJob => {
                if let Some(job_id) = state.backend.active_solver_job_id.take() {
                    if let Some(ipc) = ipc {
                        let _ = ipc.request_job_cancel(&job_id);
                    }
                    state.solve.running = false;
                    state.solve.paused = false;
                    state.last_status_msg = format!("Cancelled solver job {job_id}");
                } else if let Some(job_id) = state.backend.active_opt_job_id.take() {
                    if let Some(ipc) = ipc {
                        let _ = ipc.request_job_cancel(&job_id);
                    }
                    state.backend.opt_status_summary = format!("Cancelled {job_id}");
                    state.last_status_msg = format!("Cancelled optimization job {job_id}");
                }
            }
            BackendAction::OpenCaseDir(dir) => {
                let loaded = load_case_polymesh(&dir, state, camera);
                state.backend.active_case_dir = Some(dir.clone());
                if let Some(ipc) = ipc {
                    let tag = if loaded { " (polyMesh loaded)" } else { "" };
                    let msg = format!("Opened case {}{tag} — listing result times...", dir.display());
                    report_rpc(state, "results.list_times", ipc.request_results_list_times(&dir), msg);
                } else {
                    let prefix = if loaded { "Opened polyMesh offline from" } else { "Set active case (offline):" };
                    state.last_status_msg = format!("{prefix} {}", dir.display());
                }
            }
            BackendAction::PreviewGlobe => {
                let Some(ipc) = ipc else { state.last_status_msg = "Offline mode — cannot run GLOBE preview".into(); continue; };
                let Some(geo_id) = state.backend.active_geometry_id.clone() else { state.last_status_msg = "Import a CAD file first to run GLOBE preview".into(); continue; };
                let (rho, nu) = fluid_rho_nu(state);
                report_rpc(state, "geometry.preview_globe", ipc.request_geometry_preview_globe(&geo_id, [10.0, 0.0, 0.0], rho, nu, 101325.0), format!("Running GLOBE preview on {geo_id}..."));
            }
            BackendAction::GenerateMesh => {
                let Some(ipc) = ipc else { state.last_status_msg = "Offline mode - cannot generate mesh".into(); continue; };
                let case_dir = temp_cases_root().join(&state.backend.case_name);
                let out_buf = case_dir.join("preview.cfdmsh02");
                let params = build_mesh_generate_params(state, &case_dir, &out_buf);
                report_rpc(state, "mesh.generate", ipc.request_mesh_generate_full(params), format!("Generating {} mesh (h={:.2} mm)...", state.backend.mesh_domain_mode, state.backend.mesh_base_cell_mm));
            }
            BackendAction::ValidateCase => {
                let Some(ipc) = ipc else { state.last_status_msg = "Offline mode - cannot validate case".into(); continue; };
                let mut params = serde_json::json!({
                    "active_modules": active_backend_modules(state),
                    "materials": vec![state.selected_fluid_material.clone()],
                    "module_configs": build_module_configs_json(state),
                });
                if let (Some(obj), Some(num)) = (params.as_object_mut(), extract_module_params_json(state, "Numerics")) {
                    obj.insert("numerics".into(), num);
                }
                report_rpc(state, "case.validate", ipc.request_case_validate_full(params), "Validating case configuration...".into());
            }
            BackendAction::GenerateCase => trigger_generate_case(state, ipc),
            BackendAction::StartSolver => dispatch_start_solver(state, ipc),
            BackendAction::WriteNow => if let Some(ipc) = ipc {
                let res = ipc.request_solver_write_now(state.backend.active_run_id.as_deref(), state.backend.active_case_dir.as_deref());
                report_rpc(state, "solver.write_now", res, "Requested solver writeNow".into());
            } else { state.last_status_msg = format!("Offline write requested at iter {}", state.solve.iteration); },
            BackendAction::StopGraceful => {
                state.solve.running = false; state.solve.paused = false;
                if let Some(ipc) = ipc {
                    let res = ipc.request_solver_stop_graceful(state.backend.active_run_id.as_deref(), state.backend.active_case_dir.as_deref());
                    report_rpc(state, "solver.stop_graceful", res, "Requested graceful solver stop".into());
                } else { state.last_status_msg = format!("Solver stopped at iter {}", state.solve.iteration); }
            }
            BackendAction::AbortSolver => {
                state.solve.running = false; state.solve.paused = false;
                if let (Some(ipc), Some(run_id)) = (ipc, state.backend.active_run_id.clone()) {
                    report_rpc(state, "solver.abort", ipc.request_solver_abort(&run_id), format!("Aborting run {run_id}..."));
                } else { state.last_status_msg = "No active backend solver run to abort".into(); }
            }
            BackendAction::ListResultsFields(time_dir) => {
                state.backend.selected_time_dir = time_dir.clone();
                if let (Some(ipc), Some(dir)) = (ipc, state.backend.active_case_dir.clone()) {
                    if let Err(e) = ipc.request_results_list_fields(&dir, &time_dir) { state.last_status_msg = format!("results.list_fields RPC failed: {e}"); }
                } else { state.last_status_msg = "Open a case with backend IPC connected to list fields".into(); }
            }
            BackendAction::LoadResultField { time_dir, field_name } => {
                if let (Some(ipc), Some(dir)) = (ipc, state.backend.active_case_dir.clone()) {
                    let out_buf = temp_cases_root().join(format!("field_{field_name}.cfdfld01"));
                    report_rpc(state, "results.load", ipc.request_results_load_binary(&dir, &time_dir, &field_name, None, &out_buf), format!("Loading field '{field_name}' at t={time_dir}..."));
                } else { state.last_status_msg = "Offline mode - cannot load OpenFOAM result field".into(); }
            }
            BackendAction::StartOptimization => {
                let Some(ipc) = ipc else { state.backend.opt_status_summary = "Offline (IPC disconnected)".into(); continue; };
                let mode = if state.backend.opt_selected_mode.is_empty() { "topopt_gcmma".into() } else { state.backend.opt_selected_mode.clone() };
                let mut params = serde_json::json!({
                    "mode": mode,
                    "design_mapping": state.backend.opt_design_mapping,
                    "max_iters": state.backend.opt_max_iters,
                });
                if let Some(dir) = &state.backend.active_case_dir { params["case_dir"] = serde_json::json!(dir.to_string_lossy()); }
                state.backend.opt_telemetry_cursor = 0;
                state.backend.opt_live_summary.clear();
                state.backend.opt_status_summary = match ipc.request_optimization_start(params) { Ok(_) => format!("Starting {mode}..."), Err(e) => format!("Start failed: {e}") };
            }
            BackendAction::PollOptimizationJob => if let (Some(ipc), Some(id)) = (ipc, state.backend.active_opt_job_id.clone()) {
                if let Err(e) = ipc.request_jobs_status(&id) { state.backend.opt_status_summary = format!("Poll failed: {e}"); }
            },
            BackendAction::PollOptTelemetry => if let (Some(ipc), Some(id)) = (ipc, state.backend.active_opt_job_id.clone()) {
                if let Err(e) = ipc.request_telemetry_history(&id, state.backend.opt_telemetry_cursor) { state.backend.opt_status_summary = format!("Telemetry poll failed: {e}"); }
            },
            BackendAction::CancelOptimizationJob => if let (Some(ipc), Some(id)) = (ipc, state.backend.active_opt_job_id.clone()) {
                state.backend.opt_status_summary = match ipc.request_jobs_cancel(&id) { Ok(_) => format!("Cancelling {id}..."), Err(e) => format!("Cancel failed: {e}") };
            } else { state.backend.opt_status_summary = "No active optimization job".into(); },
            BackendAction::ConnectShm => state.backend.shm_connect_requested = true,
            BackendAction::SetCompareRun { slot_b, case_dir } => {
                let label = case_dir.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| if slot_b { "Run B".into() } else { "Run A".into() });
                let idx = if slot_b { state.compare.run_b_case = Some(case_dir.clone()); state.compare.run_b_idx } else { state.compare.run_a_case = Some(case_dir.clone()); state.compare.run_a_idx };
                if let Some(r) = state.compare.runs.get_mut(idx) { r.name = label.clone(); }
                if let Some(ipc) = ipc {
                    let td = if slot_b { &state.compare.run_b_time } else { &state.compare.run_a_time };
                    let kp = serde_json::json!({ "case_dir": case_dir.to_string_lossy(), "time_dir": td });
                    report_rpc(state, "results.compute_kpis", ipc.request_results_compute_kpis(kp), format!("Computing KPIs for {label}..."));
                    if state.compare.run_a_case.is_some() && state.compare.run_b_case.is_some() {
                        dispatch_compare_diff(state, ipc);
                    }
                } else {
                    state.last_status_msg = format!("Set compare {} (offline): {}", if slot_b { "Run B" } else { "Run A" }, case_dir.display());
                }
            }
            BackendAction::RunCompareDiff => {
                let Some(ipc) = ipc else { state.last_status_msg = "Offline mode - cannot diff fields".into(); continue; };
                if state.compare.run_a_case.is_none() || state.compare.run_b_case.is_none() {
                    state.last_status_msg = "Select both Run A and Run B case directories first".into();
                    continue;
                }
                dispatch_compare_diff(state, ipc);
            }
            BackendAction::UpsertMaterial { spec, persist } => {
                let Some(ipc) = ipc else { state.last_status_msg = "Offline mode - cannot upsert material".into(); continue; };
                report_rpc(state, "materials.upsert", ipc.request_materials_upsert(spec, persist), "Saving material to backend...".into());
            }
            BackendAction::ValidateExpression { expression, target_unit_si } => {
                let Some(ipc) = ipc else { state.last_status_msg = "Offline mode - cannot validate expression".into(); continue; };
                report_rpc(state, "expressions.validate", ipc.request_expressions_validate(&expression, &target_unit_si), "Validating expression...".into());
            }
            BackendAction::SyncPatchesToBackend => {
                let Some(ipc) = ipc else { state.last_status_msg = "Offline mode - cannot sync patches".into(); continue; };
                let Some(geo_id) = state.backend.active_geometry_id.clone() else {
                    state.last_status_msg = "Import a CAD file first to sync patches".into();
                    continue;
                };
                let tmp_geo = std::env::temp_dir().join("cfdsolver_patches_latest.cfdgeo01");
                let res = ipc.request_geometry_patches_update(&geo_id, state.backend.active_geometry_rev, build_rich_patches_json(state), Some(&tmp_geo));
                report_rpc(state, "geometry.patches.update", res, format!("Syncing patches for {geo_id} (rev {})...", state.backend.active_geometry_rev));
            }
            BackendAction::RunInsituSlice { mode } => {
                let Some(ipc) = ipc else { state.last_status_msg = "Offline mode - cannot run in-situ slice".into(); continue; };
                let (mesh_id, case_dir) = (state.backend.active_mesh_id.clone(), state.backend.active_case_dir.clone());
                if mesh_id.is_none() && case_dir.is_none() {
                    state.last_status_msg = "Generate a mesh or open a case first to run in-situ slice".into();
                    continue;
                }
                let off = [
                    0.5 * (state.surface.aabb_min[0] + state.surface.aabb_max[0]),
                    0.5 * (state.surface.aabb_min[1] + state.surface.aabb_max[1]),
                    0.5 * (state.surface.aabb_min[2] + state.surface.aabb_max[2]),
                ];
                let to_world = |p: [f32; 3]| [f64::from(p[0]) + off[0], f64::from(p[1]) + off[1], f64::from(p[2]) + off[2]];
                let mut params = if mode == "line" {
                    serde_json::json!({ "mode": "line", "p0": to_world(state.post.line_probe.point_a), "p1": to_world(state.post.line_probe.point_b), "n_samples": state.post.line_probe.n_samples })
                } else {
                    serde_json::json!({ "mode": "plane", "origin": to_world(state.post.section_plane.origin), "normal": state.post.section_plane.normal })
                };
                if let Some(obj) = params.as_object_mut() {
                    if let Some(mid) = &mesh_id { obj.insert("mesh_id".into(), serde_json::json!(mid)); }
                    if let Some(cd) = &case_dir {
                        obj.insert("case_dir".into(), serde_json::json!(cd.to_string_lossy()));
                        obj.insert("fields".into(), serde_json::json!(["p", "T", "U"]));
                    }
                    if !state.backend.selected_time_dir.is_empty() {
                        obj.insert("time_dir".into(), serde_json::json!(state.backend.selected_time_dir));
                    }
                }
                let target = mesh_id.as_deref().unwrap_or("active case");
                report_rpc(state, "post.insitu_slice", ipc.request_post_insitu_slice(params), format!("Running in-situ {mode} slice on {target}..."));
            }
            BackendAction::PollSolverJob => if let (Some(ipc), Some(id)) = (ipc, state.backend.active_solver_job_id.clone()) {
                if let Err(e) = ipc.request_jobs_status(&id) {
                    state.last_status_msg = format!("Solver job poll failed: {e}");
                }
            },
        }
    }
}

fn dispatch_compare_diff(state: &mut CockpitState, ipc: &IpcClient) {
    let (Some(case_a), Some(case_b)) = (state.compare.run_a_case.clone(), state.compare.run_b_case.clone()) else { return };
    let fname = state.compare.compare_field_name.clone();
    let out_buf = temp_cases_root().join(format!("delta_{fname}.cfdfld01"));
    let params = serde_json::json!({
        "case_dir_a": case_a.to_string_lossy(),
        "case_dir_b": case_b.to_string_lossy(),
        "time_dir_a": state.compare.run_a_time,
        "time_dir_b": state.compare.run_b_time,
        "field_name": fname,
        "output_buffer_path": out_buf.to_string_lossy(),
    });
    report_rpc(state, "results.diff_fields", ipc.request_results_diff_fields(params), format!("Computing field diff for '{fname}'..."));
}

fn dispatch_start_solver(state: &mut CockpitState, ipc: Option<&IpcClient>) {
    let Some(ipc) = ipc else {
        state.solve.running = true;
        state.solve.paused = false;
        state.last_status_msg = format!("Offline demo solver running (iter {}/{})", state.solve.iteration, state.solve.max_iterations);
        return;
    };
    let Some(case_dir) = state.backend.active_case_dir.clone() else {
        trigger_generate_case(state, Some(ipc));
        state.last_status_msg = "No active case — generating OpenFOAM case first; click Start again once ready".into();
        return;
    };
    let mode = state.backend.selected_solver_mode;
    let res = if mode == SolverExecMode::MultiphysicsCpp20 {
        ipc.request_solver_start_full(serde_json::json!({
            "case_dir": case_dir.to_string_lossy(),
            "solver_name": state.backend.recommended_solver,
            "solver_mode": "multiphysics_cpp20",
            "mpi_ranks": state.backend.mpi_ranks,
            "execute_binary": false,
            "async": state.backend.solver_async_mode,
            "enable_shm": true,
            "write_results": state.backend.solver_write_results,
            "shm_ring_name": state.solve.shm_ring_name,
            "n_steps": 2,
            "flow_config": { "max_iters": state.backend.solver_max_iters, "dt": state.solve.dt_s },
        }))
    } else if mode == SolverExecMode::NativeCpp20 {
        ipc.request_solver_start_full(serde_json::json!({
            "case_dir": case_dir.to_string_lossy(),
            "solver_name": state.backend.recommended_solver,
            "solver_mode": "native_cpp20",
            "mpi_ranks": state.backend.mpi_ranks,
            "execute_binary": false,
            "async": state.backend.solver_async_mode,
            "enable_shm": true,
            "shm_publish_every": 5,
            "write_results": state.backend.solver_write_results,
            "shm_ring_name": state.solve.shm_ring_name,
            "solver_config": { "max_iters": state.backend.solver_max_iters, "target_residual": state.solve.target_residual },
        }))
    } else {
        ipc.request_solver_start(&case_dir, &state.backend.recommended_solver, mode.ipc_str(), state.backend.mpi_ranks, mode == SolverExecMode::OpenFoamSubprocess)
    };
    match res {
        Ok(_) => {
            state.solve.running = true;
            state.solve.paused = false;
            state.last_status_msg = format!("Starting solver ({}) in {}...", mode.label(), case_dir.display());
        }
        Err(e) => state.last_status_msg = format!("solver start RPC failed: {e}"),
    }
}

/// Applies a decoded `IpcEvent` from the backend subprocess to `CockpitState`.
pub fn handle_ipc_event(
    ev: IpcEvent,
    state: &mut CockpitState,
    camera: &mut CameraState,
    pending_import: Option<&Path>,
    ipc: Option<&IpcClient>,
) {
    match ev {
        IpcEvent::Hello(h) => {
            state.backend_status = BackendStatus::Ready(h.backend_version.clone());
            state.backend.capabilities = h.capabilities.clone();
            state.backend.schema_version = h.schema_version.clone();
            state.backend.feature_support_matrix = h.feature_support_matrix.clone();
            state.last_status_msg = format!("Connected to backend v{} schema v{} ({} capabilities)", h.backend_version, h.schema_version, h.capabilities.len());
            state.hello = Some(h);
        }
        IpcEvent::SchemaLoaded(schemas) => {
            let n = schemas.len();
            state.install_schema(schemas);
            state.last_status_msg = format!("Loaded {n} multiphysics modules from schema.get");
        }
        IpcEvent::MaterialsLoaded(mats) => {
            if !mats.is_empty() {
                state.last_status_msg = format!("Backend reported {} materials in DB", mats.len());
            }
        }
        IpcEvent::PhysicsCapabilities(_) => state.backend.physics_capabilities_loaded = true,
        IpcEvent::OptimizationCapabilities(caps) => {
            state.backend.opt_modes = caps.modes;
            if state.backend.opt_selected_mode.is_empty() {
                if let Some(first) = state.backend.opt_modes.first() {
                    state.backend.opt_selected_mode = first.clone();
                }
            }
        }
        IpcEvent::GeometryImported(res) => {
            state.backend.active_geometry_id = Some(res.geometry_id.clone());
            state.backend.active_geometry_rev = res.geometry_revision;
            if let Some(p) = pending_import {
                state.backend.active_cad_path = Some(p.to_path_buf());
            }
            if let Some(buf_path) = res.binary_buffer_path.as_deref() {
                match std::fs::read(buf_path).and_then(|b| parse_cfdgeo01(&b).map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))) {
                    Ok(geo) => {
                        let name = pending_import.and_then(|p| p.file_name()).map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| res.geometry_id.clone());
                        let surf = SurfaceRenderData::from_cfdgeo01(name, geo, res.patches.clone());
                        camera.fit_aabb(surf.aabb_min, surf.aabb_max);
                        state.set_surface(surf);
                        state.last_status_msg = format!("Imported {} ({} tris, watertight={})", res.geometry_id, res.n_triangles, res.is_watertight);
                    }
                    Err(e) => state.last_status_msg = format!("Failed to read CFDGEO01 buffer: {e}"),
                }
            }
        }
        IpcEvent::PatchesUpdated(res) => {
            state.backend.active_geometry_rev = res.geometry_revision;
            state.last_status_msg = if res.errors.is_empty() {
                format!("Patches updated for {} (rev {})", res.geometry_id, res.geometry_revision)
            } else {
                format!("Patch update errors: {}", res.errors.join("; "))
            };
        }
        IpcEvent::GlobePreview(res) => {
            let msg = format!("GLOBE: Cl={:+.3} · Cd_p={:.4} · Cd_f={:.4} · Re={:.2e} ({:.1} ms)", res.cl_est, res.cd_p_est, res.cd_f_est, res.reynolds_num, res.elapsed_ms);
            if res.cp_surf.len() == state.surface.triangle_count() && !res.cp_surf.is_empty() {
                apply_cell_scalars_to_post(state, res.cp_surf.iter().map(|&v| v as f32).collect(), Some(ColormapId::MorelandCoolWarm), true);
            }
            state.backend.last_globe_preview = Some(res);
            state.last_status_msg = msg;
        }
        IpcEvent::MeshGenerated(res) => {
            state.backend.active_mesh_id = Some(res.mesh_id.clone());
            if let Some(q) = &res.quality_report {
                state.backend.min_ortho_quality = q.min_ortho_quality;
                state.backend.mean_ortho_quality = q.mean_ortho_quality;
                if let Some(pos) = q.worst_cell_center {
                    state.solve.set_worst_cell_center(pos);
                }
            }
            if let Some(case_dir) = res.poly_mesh_path.as_deref().and_then(|p| Path::new(p).parent()).and_then(|p| p.parent()) {
                state.backend.active_case_dir = Some(case_dir.to_path_buf());
                load_case_polymesh(case_dir, state, camera);
            }
            if let Some(msh) = res.binary_buffer_path.as_deref().and_then(|p| std::fs::read(p).ok()).and_then(|b| parse_cfdmsh02(&b).ok()) {
                state.solve.ingest_cfdmsh02(&msh);
            }
            let rev = state.revisions.bump_mesh();
            state.last_status_msg = format!("Mesh {} generated ({} cells, rev {})", res.mesh_id, res.cell_count, rev);
        }
        IpcEvent::CaseValidated(res) => {
            if !res.selected_solver.is_empty() {
                state.backend.recommended_solver = res.selected_solver.clone();
            }
            state.last_status_msg = format!("Case validation: {} · {} · {} warn · {} err", if res.is_valid { "Valid" } else { "Invalid" }, res.selected_solver, res.warnings.len(), res.errors.len());
            state.backend.last_validation = Some(res);
        }
        IpcEvent::CaseGenerated(res) => {
            let dir = PathBuf::from(&res.case_dir);
            state.backend.active_case_dir = Some(dir.clone());
            state.backend.recommended_solver = res.solver_name.clone();
            state.last_status_msg = format!("Generated {} case ({} files) at {}", res.solver_name, res.generated_files.len(), res.case_dir);
            if let Some(ipc) = ipc {
                let _ = ipc.request_results_list_times(&dir);
            }
        }
        IpcEvent::SolverStarted(res) => {
            state.backend.active_run_id = Some(res.run_id.clone());
            if res.status == "started" {
                state.backend.active_solver_job_id = res.job_id.clone();
            } else if res.status == "completed" {
                state.backend.active_solver_job_id = None;
            }
            if let Some(ring) = res.shm_ring_name.clone() {
                state.solve.shm_ring_name = ring;
                state.backend.shm_connect_requested = true;
            }
            if let Some(iters) = res.iterations {
                state.solve.iteration = iters;
                if res.residual_u.is_some() || res.residual_p.is_some() || res.residual_t.is_some() {
                    let last = state.solve.residuals.last();
                    state.solve.residuals.push(ResidualPoint {
                        iter: iters,
                        ux: res.residual_u.unwrap_or_else(|| last.map_or(1e-4, |r| r.ux)),
                        p: res.residual_p.unwrap_or_else(|| last.map_or(1e-4, |r| r.p)),
                        t: res.residual_t.unwrap_or_else(|| last.map_or(1e-4, |r| r.t)),
                        k: last.map_or(1e-4, |r| r.k),
                        omega: last.map_or(1e-4, |r| r.omega),
                    });
                }
            }
            state.solve.running = matches!(res.status.as_str(), "started" | "running");
            state.solve.paused = false;
            state.last_status_msg = format!("Solver {} [{}] ({}{})", res.run_id, res.status, res.solver_mode, if res.converged == Some(true) { ", converged" } else { "" });
            if res.status == "completed" {
                let dir = if !res.case_dir.is_empty() { Some(PathBuf::from(&res.case_dir)) } else { state.backend.active_case_dir.clone() };
                if let (Some(ipc), Some(d)) = (ipc, dir) {
                    let _ = ipc.request_results_list_times(&d);
                }
            }
        }
        IpcEvent::SolverAction { method, result } => {
            if matches!(method.as_str(), "solver.stop_graceful" | "solver.abort") {
                state.solve.running = false;
                state.solve.paused = false;
                state.backend.active_solver_job_id = None;
            }
            state.last_status_msg = format!("{method}: {}", result.status);
        }
        IpcEvent::ResultsTimes(res) => {
            state.backend.result_times = res.times;
            if let Some(latest) = state.backend.result_times.last().map(|t| t.name.clone()) {
                state.backend.selected_time_dir = latest.clone();
                if let Some(ipc) = ipc {
                    let _ = ipc.request_results_list_fields(Path::new(&res.case_dir), &latest);
                }
            }
        }
        IpcEvent::ResultsFields(res) => {
            state.backend.result_fields = res.fields;
            if !state.backend.result_fields.iter().any(|f| f.name == state.backend.selected_result_field) {
                state.backend.selected_result_field = state.backend.result_fields.first().map(|f| f.name.clone()).unwrap_or_default();
            }
        }
        IpcEvent::ResultsLoaded(res) => {
            let mut used_cfdfld01 = false;
            let vals = if let Some(bin_path) = res.binary_buffer_path.as_deref() {
                match std::fs::read(bin_path).and_then(|b| {
                    parse_cfdfld01(&b).map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))
                }) {
                    Ok(fld) => {
                        used_cfdfld01 = true;
                        let mags = fld.to_scalar_magnitudes();
                        state.post.loaded_field_raw = mags.clone();
                        state.post.loaded_field_name = res.name.clone();
                        if fld.n_components == 3 {
                            state.post.cell_vectors = fld.values.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();
                        }
                        mags
                    }
                    Err(_) => extract_field_scalars(&res.internal_field),
                }
            } else {
                extract_field_scalars(&res.internal_field)
            };
            let n_tris = state.surface.triangle_count();
            let mapped = if vals.len() == 1 && n_tris > 0 {
                vec![vals[0]; n_tris]
            } else if state.surface.tri_cell_id.len() == n_tris && n_tris > 0 && !vals.is_empty() && state.surface.tri_cell_id.iter().all(|&c| (c as usize) < vals.len()) {
                state.surface.tri_cell_id.iter().map(|&c| vals[c as usize]).collect()
            } else if vals.len() == n_tris {
                vals
            } else {
                state.last_status_msg = format!("Loaded '{}' ({} entries) - incompatible with {} surface tris", res.name, vals.len(), n_tris);
                return;
            };
            apply_cell_scalars_to_post(state, mapped, None, false);
            let tag = if used_cfdfld01 { " [CFDFLD01]" } else { "" };
            state.last_status_msg = format!("Loaded field '{}'{tag} ({} · [{:.3e}, {:.3e}])", res.name, res.location, state.post.min_val, state.post.max_val);
        }
        IpcEvent::MaterialUpserted(res) => {
            let name = res.material.get("name").and_then(|v| v.as_str()).unwrap_or("material");
            let msg = format!("Saved {name} (persisted={})", res.persisted);
            state.backend.last_material_upsert_msg = Some(msg.clone());
            if res.persisted {
                state.materials = load_materials_db();
            }
            if let Some(ipc) = ipc {
                let _ = ipc.request_materials_list();
            }
            state.last_status_msg = msg;
        }
        IpcEvent::ExpressionValidated(res) => {
            let summary = if res.is_valid {
                if res.sample_values.is_empty() {
                    "OK".to_string()
                } else {
                    let vals: Vec<String> = res
                        .sample_values
                        .iter()
                        .take(4)
                        .map(|v| {
                            if v.abs() > 0.0 && !(1e-3..1e4).contains(&v.abs()) {
                                format!("{v:.2e}")
                            } else {
                                format!("{v:.3}")
                            }
                        })
                        .collect();
                    format!("samples [{}]", vals.join(", "))
                }
            } else if res.errors.is_empty() {
                "invalid expression".to_string()
            } else {
                res.errors.join("; ")
            };
            state.backend.last_expression_check = Some((res.is_valid, summary.clone()));
            state.last_status_msg = format!("Expression {}: {summary}", if res.is_valid { "OK" } else { "ERR" });
        }
        IpcEvent::InsituSliced(res) => {
            state.post.insitu_slice_points = res.points.clone();
            let (fname, scalars) = ["T", "p", "U"]
                .into_iter()
                .find_map(|k| res.field_values.get(k).map(|v| (k.to_string(), extract_field_scalars(v))).filter(|(_, s)| !s.is_empty()))
                .unwrap_or_else(|| {
                    let fb: Vec<f32> = res.cell_indices.iter().filter_map(|&idx| state.post.loaded_field_raw.get(idx).copied()).collect();
                    let nm = if state.post.loaded_field_name.is_empty() { "T".to_string() } else { state.post.loaded_field_name.clone() };
                    (nm, fb)
                });
            state.post.insitu_slice_scalars = scalars.clone();
            if res.mode == "line" && !scalars.is_empty() {
                state.post.line_probe.ingest_backend_probe(&res.s_norm, &scalars, &fname);
                state.post.probe_from_backend = true;
            }
            state.previz_dirty = true;
            state.viewport_dirty = true;
            let summary = if res.mode == "line" {
                format!("Line: {} samples ({fname})", res.n_samples.unwrap_or(res.cell_indices.len()))
            } else if res.mode == "plane" {
                format!("Plane: {} cells ({fname})", res.n_cells_sliced.unwrap_or(res.cell_indices.len()))
            } else {
                format!("{}: {} cells", res.mode, res.cell_indices.len())
            };
            state.last_status_msg = format!("In-situ slice complete -> {summary}");
            state.backend.last_insitu_slice_summary = Some(summary);
        }
        IpcEvent::CaseKpis(k) => {
            let kp = Path::new(&k.case_dir);
            let slot_b = state.compare.run_b_case.as_deref().is_some_and(|p| p == kp || matches!((p.canonicalize(), kp.canonicalize()), (Ok(a), Ok(b)) if a == b));
            let label = kp.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| if slot_b { "Run B".into() } else { "Run A".into() });
            state.compare.update_run_kpi_from_backend(slot_b, label.clone(), k.cd_counts, k.dp0_loss_pct, k.tmax_k);
            state.last_status_msg = format!("KPIs [{label}]: Cd={:.1} cts, dp0={:.2}%, Tmax={:.1} K", k.cd_counts, k.dp0_loss_pct, k.tmax_k);
        }
        IpcEvent::DiffFields(d) => {
            let Some(bin_path) = d.binary_buffer_path.as_deref() else {
                state.last_status_msg = "DiffFields response missing binary_buffer_path".into();
                return;
            };
            match std::fs::read(bin_path).and_then(|b| parse_cfdfld01(&b).map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))) {
                Ok(fld) => {
                    let mags = fld.to_scalar_magnitudes();
                    state.compare.apply_real_delta_scalars(&state.surface, &mags, &d.mapping_mode);
                    if state.tab == WorkspaceTab::Compare {
                        state.post.min_val = -state.compare.delta_max_k;
                        state.post.max_val = state.compare.delta_max_k;
                        state.post.vertex_scalars = state.compare.delta_vert_scalars.clone();
                        state.post.cell_scalars = state.compare.delta_cell_scalars.clone();
                        state.custom_field_upload_pending = true;
                        state.sci_lut_dirty = true;
                        state.viewport_dirty = true;
                    }
                    state.last_status_msg = format!("Field diff complete ({}, {} elems)", d.mapping_mode, mags.len());
                }
                Err(e) => state.last_status_msg = format!("Failed to read diff CFDFLD01: {e}"),
            }
        }
        IpcEvent::TelemetryHistory(h) => {
            state.backend.opt_telemetry_cursor = h.total_events;
            for ev in &h.events {
                if let (Some(o1), Some(o2)) = (
                    ev.monitors.get("objective_1").and_then(|v| v.as_f64()),
                    ev.monitors.get("objective_2").and_then(|v| v.as_f64()),
                ) {
                    if o1.is_finite() && o2.is_finite() {
                        state.compare.push_opt_pareto_point(format!("Opt-{:02}", ev.step), o1, o2);
                        state.backend.opt_live_summary = format!("Step {}: obj1={o1:.3e}, obj2={o2:.3e}", ev.step);
                    }
                }
            }
        }
        IpcEvent::JobStatus(job) => {
            if state.backend.active_solver_job_id.as_deref() == Some(job.job_id.as_str()) {
                if let Some(lr) = &job.latest_residuals {
                    state.solve.ingest_live_residual(lr.iter, lr.residual_u, lr.residual_p, lr.residual_t, lr.courant_max, 0.0);
                }
                let done = matches!(job.status.as_str(), "completed" | "failed" | "cancelled");
                if done {
                    state.backend.active_solver_job_id = None;
                    state.solve.running = false;
                    state.solve.paused = false;
                }
                if job.status == "completed" {
                    let mut case_dir_opt = state.backend.active_case_dir.clone();
                    if let Some(r) = &job.result {
                        let iters = r.get("iterations").and_then(|v| v.as_u64()).map(|v| v as u32);
                        let res_u = r.get("residual_u").and_then(|v| v.as_f64());
                        let res_p = r.get("residual_p").and_then(|v| v.as_f64());
                        let res_t = r.get("residual_t").and_then(|v| v.as_f64());
                        let converged = r.get("converged").and_then(|v| v.as_bool()).unwrap_or(false);
                        let written: Vec<&str> = r
                            .get("written_fields")
                            .and_then(|v| v.as_array())
                            .map(|a| a.iter().filter_map(|x| x.as_str()).collect())
                            .unwrap_or_default();
                        if let Some(cd) = r.get("case_dir").and_then(|v| v.as_str()).filter(|s| !s.is_empty()) {
                            case_dir_opt = Some(PathBuf::from(cd));
                        }
                        if let Some(it) = iters {
                            state.solve.iteration = it;
                            if res_u.is_some() || res_p.is_some() || res_t.is_some() {
                                let last = state.solve.residuals.last();
                                state.solve.residuals.push(ResidualPoint {
                                    iter: it,
                                    ux: res_u.unwrap_or_else(|| last.map_or(1e-4, |pt| pt.ux)),
                                    p: res_p.unwrap_or_else(|| last.map_or(1e-4, |pt| pt.p)),
                                    t: res_t.unwrap_or_else(|| last.map_or(1e-4, |pt| pt.t)),
                                    k: last.map_or(1e-4, |pt| pt.k),
                                    omega: last.map_or(1e-4, |pt| pt.omega),
                                });
                            }
                        }
                        let fields_tag = if written.is_empty() { String::new() } else { format!(", wrote [{}]", written.join(", ")) };
                        state.last_status_msg = format!(
                            "Solver job {} completed (iter={}, converged={}{fields_tag})",
                            job.job_id,
                            iters.unwrap_or(state.solve.iteration),
                            converged
                        );
                    } else {
                        state.last_status_msg = format!("Solver job {} completed", job.job_id);
                    }
                    if let (Some(ipc), Some(d)) = (ipc, case_dir_opt) {
                        let _ = ipc.request_results_list_times(&d);
                    }
                } else {
                    let pct = job.progress.map(|p| format!(" {:.0}%", p * 100.0)).unwrap_or_default();
                    let err = job.error.as_deref().map(|e| format!(": {e}")).unwrap_or_default();
                    state.last_status_msg = format!("Solver job {} [{}]{pct}{err}", job.job_id, job.status);
                }
            } else {
                let done = matches!(job.status.as_str(), "completed" | "failed" | "cancelled");
                let pct = job.progress.map(|p| format!(" {:.0}%", p * 100.0)).unwrap_or_default();
                let err = job.error.as_deref().map(|e| format!(": {e}")).unwrap_or_default();
                state.backend.opt_status_summary = format!("{} [{}]{pct}{err}", job.job_id, job.status);
                state.backend.active_opt_job_id = if done { None } else { Some(job.job_id) };
            }
        }
        IpcEvent::RpcError { method, message } => state.last_status_msg = format!("IPC error in {method}: {message}"),
        IpcEvent::Disconnected(reason) => {
            state.backend_status = BackendStatus::Error(reason.clone());
            state.last_status_msg = format!("Backend IPC disconnected: {reason}");
        }
    }
}
