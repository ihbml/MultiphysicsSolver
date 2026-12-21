//! Backend IPC action dispatcher and event handler bridging `IpcClient` to `CockpitState`.

use std::path::{Path, PathBuf};

use crate::io::{foam_mesh_to_surface, parse_cfdgeo01, parse_cfdmsh02, SurfaceRenderData};
use crate::ipc::{IpcClient, IpcEvent};
use crate::render::colormaps::ColormapId;
use crate::render::CameraState;
use crate::state::backend_session::{BackendAction, SolverExecMode};
use crate::state::solve_state::ResidualPoint;
use crate::state::{BackendStatus, CockpitState, ShadingMode};

fn map_module_name(module_id: &str) -> String {
    match module_id {
        "Viscous" => "Viscous & Turbulence".into(),
        "Species" => "Species & Chemistry".into(),
        other => other.to_string(),
    }
}

fn map_patch_bc_type(bc_type: &str) -> &'static str {
    let l = bc_type.to_ascii_lowercase();
    if l.contains("inlet") { "velocity_inlet" }
    else if l.contains("outlet") { "pressure_outlet" }
    else if l.contains("sym") { "symmetry" }
    else { "wall" }
}
fn active_backend_modules(state: &CockpitState) -> Vec<String> { state.active_blocks.iter().map(|b| map_module_name(&b.module_id)).collect() }
fn temp_cases_root() -> PathBuf { std::env::temp_dir().join("cfdsolver_cases") }
fn report_rpc(state: &mut CockpitState, label: &str, res: Result<u64, String>, ok_msg: String) {
    state.last_status_msg = match res { Ok(_) => ok_msg, Err(e) => format!("{label} RPC failed: {e}") };
}

fn trigger_generate_case(state: &mut CockpitState, ipc: Option<&IpcClient>) {
    let Some(ipc) = ipc else { state.last_status_msg = "Offline mode — cannot generate OpenFOAM case".into(); return; };
    let patches: serde_json::Map<String, serde_json::Value> = state.patches.iter()
        .map(|p| (p.name.clone(), serde_json::Value::String(map_patch_bc_type(&p.bc_type).into()))).collect();
    let res = ipc.request_case_generate(
        &state.backend.case_name, &temp_cases_root(), &state.backend.recommended_solver,
        state.backend.end_time, state.solve.dt_s, state.backend.write_interval,
        state.backend.mpi_ranks, serde_json::Value::Object(patches),
    );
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
                let Some(ipc) = ipc else { state.last_status_msg = "Offline mode — cannot generate mesh".into(); continue; };
                let case_dir = temp_cases_root().join(&state.backend.case_name);
                let out_buf = case_dir.join("preview.cfdmsh02");
                let base_h = (state.backend.mesh_base_cell_mm * 1.0e-3).max(1.0e-6);
                let res = ipc.request_mesh_generate(state.backend.active_geometry_id.as_deref(), state.backend.active_cad_path.as_deref(), Some(&case_dir), base_h, &state.backend.mesh_domain_mode, Some(&out_buf));
                report_rpc(state, "mesh.generate", res, format!("Generating {} mesh (h={:.2} mm)...", state.backend.mesh_domain_mode, state.backend.mesh_base_cell_mm));
            }
            BackendAction::ValidateCase => {
                let Some(ipc) = ipc else { state.last_status_msg = "Offline mode — cannot validate case".into(); continue; };
                let (mods, mats) = (active_backend_modules(state), vec![state.selected_fluid_material.clone()]);
                report_rpc(state, "case.validate", ipc.request_case_validate(&mods, &mats), "Validating case configuration...".into());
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
                    report_rpc(state, "results.load", ipc.request_results_load(&dir, &time_dir, &field_name, None), format!("Loading field '{field_name}' at t={time_dir}..."));
                } else { state.last_status_msg = "Offline mode — cannot load OpenFOAM result field".into(); }
            }
            BackendAction::StartOptimization => {
                let Some(ipc) = ipc else { state.backend.opt_status_summary = "Offline (IPC disconnected)".into(); continue; };
                let mode = if state.backend.opt_selected_mode.is_empty() { "topopt_gcmma".into() } else { state.backend.opt_selected_mode.clone() };
                let mut params = serde_json::json!({ "mode": mode });
                if let Some(dir) = &state.backend.active_case_dir { params["case_dir"] = serde_json::json!(dir.to_string_lossy()); }
                state.backend.opt_status_summary = match ipc.request_optimization_start(params) { Ok(_) => format!("Starting {mode}..."), Err(e) => format!("Start failed: {e}") };
            }
            BackendAction::PollOptimizationJob => if let (Some(ipc), Some(id)) = (ipc, state.backend.active_opt_job_id.clone()) {
                if let Err(e) = ipc.request_jobs_status(&id) { state.backend.opt_status_summary = format!("Poll failed: {e}"); }
            },
            BackendAction::CancelOptimizationJob => if let (Some(ipc), Some(id)) = (ipc, state.backend.active_opt_job_id.clone()) {
                state.backend.opt_status_summary = match ipc.request_jobs_cancel(&id) { Ok(_) => format!("Cancelling {id}..."), Err(e) => format!("Cancel failed: {e}") };
            } else { state.backend.opt_status_summary = "No active optimization job".into(); },
        }
    }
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
        ipc.request_solver_run_multiphysics(serde_json::json!({
            "case_dir": case_dir.to_string_lossy(),
            "active_modules": active_backend_modules(state),
            "end_time": state.backend.end_time,
            "write_interval": state.backend.write_interval,
            "mpi_ranks": state.backend.mpi_ranks,
            "dt_s": state.solve.dt_s,
            "target_residual": state.solve.target_residual,
            "shm_ring_name": state.solve.shm_ring_name,
        }))
    } else {
        ipc.request_solver_start(
            &case_dir,
            &state.backend.recommended_solver,
            mode.ipc_str(),
            state.backend.mpi_ranks,
            mode == SolverExecMode::OpenFoamSubprocess,
        )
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
            state.last_status_msg = format!("Connected to backend v{} ({} capabilities)", h.backend_version, h.capabilities.len());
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
            if let Some(ring) = res.shm_ring_name.clone() {
                state.solve.shm_ring_name = ring;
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
            let vals = extract_field_scalars(&res.internal_field);
            let n_tris = state.surface.triangle_count();
            let mapped = if vals.len() == 1 && n_tris > 0 {
                vec![vals[0]; n_tris]
            } else if state.surface.tri_cell_id.len() == n_tris && n_tris > 0 && !vals.is_empty() && state.surface.tri_cell_id.iter().all(|&c| (c as usize) < vals.len()) {
                state.surface.tri_cell_id.iter().map(|&c| vals[c as usize]).collect()
            } else if vals.len() == n_tris {
                vals
            } else {
                state.last_status_msg = format!("Loaded '{}' ({} entries) — incompatible with {} surface tris", res.name, vals.len(), n_tris);
                return;
            };
            apply_cell_scalars_to_post(state, mapped, None, false);
            state.last_status_msg = format!("Loaded field '{}' ({} · [{:.3e}, {:.3e}])", res.name, res.location, state.post.min_val, state.post.max_val);
        }
        IpcEvent::JobStatus(job) => {
            let done = matches!(job.status.as_str(), "completed" | "failed" | "cancelled");
            let pct = job.progress.map(|p| format!(" {:.0}%", p * 100.0)).unwrap_or_default();
            let err = job.error.as_deref().map(|e| format!(": {e}")).unwrap_or_default();
            state.backend.opt_status_summary = format!("{} [{}]{pct}{err}", job.job_id, job.status);
            state.backend.active_opt_job_id = if done { None } else { Some(job.job_id) };
        }
        IpcEvent::RpcError { method, message } => state.last_status_msg = format!("IPC error in {method}: {message}"),
        IpcEvent::Disconnected(reason) => {
            state.backend_status = BackendStatus::Error(reason.clone());
            state.last_status_msg = format!("Backend IPC disconnected: {reason}");
        }
    }
}
