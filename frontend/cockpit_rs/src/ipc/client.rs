//! Non-blocking NDJSON subprocess bridge to `python -m backend.ipc.service`.
//! `stdout` carries strictly JSON-RPC 2.0 NDJSON; `stderr` is captured into a log ring buffer.

use std::collections::{HashMap, VecDeque};
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{self, Receiver, Sender};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

use serde::de::DeserializeOwned;

use crate::ipc::protocol::{
    GeometryImportResult, JsonRpcRequest, JsonRpcResponse, ModuleSchema, SystemHelloResult,
};
use crate::ipc::protocol_ops::{
    CaseGenerateResult, CaseKpisResult, CaseValidateResult, DiffFieldsResult,
    ExpressionValidateResult, GlobePreviewResult, InsituSliceResult, JobStatusResult,
    MaterialSummary, MaterialUpsertResult, MeshGenerateResult, OptCapabilitiesResult,
    PatchesUpdateResult, ResultsExportIpResult, ResultsFieldsResult, ResultsInterpolateResult,
    ResultsLoadResult, ResultsTimesResult, SetupExportResult, SetupImportResult,
    SolverActionResult, SolverStartResult, TelemetryHistoryResult,
};

#[derive(Debug, Clone)]
pub enum IpcEvent {
    Hello(SystemHelloResult),
    SchemaLoaded(Vec<ModuleSchema>),
    GeometryImported(GeometryImportResult),
    MaterialsLoaded(Vec<MaterialSummary>),
    MaterialUpserted(MaterialUpsertResult),
    ExpressionValidated(ExpressionValidateResult),
    InsituSliced(InsituSliceResult),
    PhysicsCapabilities(serde_json::Value),
    OptimizationCapabilities(OptCapabilitiesResult),
    PatchesUpdated(PatchesUpdateResult),
    GlobePreview(GlobePreviewResult),
    MeshGenerated(MeshGenerateResult),
    CaseValidated(CaseValidateResult),
    CaseGenerated(CaseGenerateResult),
    SolverStarted(SolverStartResult),
    SolverAction { method: String, result: SolverActionResult },
    ResultsTimes(ResultsTimesResult),
    ResultsFields(ResultsFieldsResult),
    ResultsLoaded(ResultsLoadResult),
    CaseKpis(CaseKpisResult),
    DiffFields(DiffFieldsResult),
    TelemetryHistory(TelemetryHistoryResult),
    SetupExported(SetupExportResult),
    SetupImported(SetupImportResult),
    IpExported(ResultsExportIpResult),
    FieldsInterpolated(ResultsInterpolateResult),
    JobStatus(JobStatusResult),
    RpcError { method: String, message: String },
    Disconnected(String),
}

pub struct IpcClient {
    tx_raw: Sender<String>,
    rx_events: Receiver<IpcEvent>,
    pending_methods: Arc<Mutex<HashMap<u64, (String, Instant)>>>,
    stderr_logs: Arc<Mutex<VecDeque<String>>>,
    next_id: AtomicU64,
    child: Mutex<Option<Child>>,
    repo_root: PathBuf,
}

impl IpcClient {
    /// Locates the CFDSolver workspace root and spawns `python -m backend.ipc.service`.
    pub fn spawn_default() -> Result<Self, String> {
        let root = find_repo_root().ok_or_else(|| {
            "Could not locate CFDSolver workspace root containing backend/ipc/service.py"
                .to_string()
        })?;
        Self::spawn_in(&root)
    }

    pub fn spawn_in(repo_root: &Path) -> Result<Self, String> {
        let venv_py = repo_root.join(".venv").join("Scripts").join("python.exe");
        let python_bin = if venv_py.exists() {
            venv_py
        } else {
            PathBuf::from("python")
        };

        let mut child = Command::new(&python_bin)
            .arg("-u")
            .arg("-m")
            .arg("backend.ipc.service")
            .current_dir(repo_root)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| format!("Failed to spawn {:?}: {e}", python_bin))?;

        let mut stdin = child
            .stdin
            .take()
            .ok_or_else(|| "Failed to acquire IPC child stdin".to_string())?;
        let stdout = child
            .stdout
            .take()
            .ok_or_else(|| "Failed to acquire IPC child stdout".to_string())?;
        let stderr = child
            .stderr
            .take()
            .ok_or_else(|| "Failed to acquire IPC child stderr".to_string())?;

        let (tx_raw, rx_raw) = mpsc::channel::<String>();
        let (tx_events, rx_events) = mpsc::channel::<IpcEvent>();
        let pending_methods = Arc::new(Mutex::new(HashMap::<u64, (String, Instant)>::new()));
        let stderr_logs = Arc::new(Mutex::new(VecDeque::<String>::with_capacity(256)));

        // Writer thread
        thread::spawn(move || {
            for line in rx_raw {
                if stdin.write_all(line.as_bytes()).is_err() || stdin.flush().is_err() {
                    break;
                }
            }
        });

        // Stderr log capture thread
        let logs_ref = Arc::clone(&stderr_logs);
        thread::spawn(move || {
            let reader = BufReader::new(stderr);
            for line in reader.lines().map_while(Result::ok) {
                if let Ok(mut guard) = logs_ref.lock() {
                    if guard.len() >= 200 {
                        guard.pop_front();
                    }
                    guard.push_back(line);
                }
            }
        });

        // Stdout NDJSON reader thread
        let pending_ref = Arc::clone(&pending_methods);
        thread::spawn(move || {
            let reader = BufReader::new(stdout);
            for line in reader.lines() {
                match line {
                    Ok(raw) if !raw.trim().is_empty() => {
                        if let Ok(resp) = serde_json::from_str::<JsonRpcResponse>(&raw) {
                            let req_id = resp.id.as_ref().and_then(|v| v.as_u64());
                            let method = req_id
                                .and_then(|id| pending_ref.lock().ok()?.remove(&id).map(|(m, _)| m))
                                .unwrap_or_else(|| "unknown".into());
                            let ev = decode_response(&method, resp);
                            if tx_events.send(ev).is_err() {
                                break;
                            }
                        }
                    }
                    Ok(_) => {}
                    Err(e) => {
                        let _ = tx_events.send(IpcEvent::Disconnected(e.to_string()));
                        break;
                    }
                }
            }
            let _ = tx_events.send(IpcEvent::Disconnected("IPC stdout closed".into()));
        });

        Ok(Self {
            tx_raw,
            rx_events,
            pending_methods,
            stderr_logs,
            next_id: AtomicU64::new(1),
            child: Mutex::new(Some(child)),
            repo_root: repo_root.to_path_buf(),
        })
    }

    pub fn repo_root(&self) -> &Path {
        &self.repo_root
    }

    pub fn send_request(&self, method: &str, params: serde_json::Value) -> Result<u64, String> {
        let id = self.next_id.fetch_add(1, Ordering::AcqRel);
        if let Ok(mut guard) = self.pending_methods.lock() {
            guard.insert(id, (method.to_string(), Instant::now()));
        }
        let req = JsonRpcRequest::new(id, method, params);
        let mut line = serde_json::to_string(&req).map_err(|e| e.to_string())?;
        line.push('\n');
        self.tx_raw
            .send(line)
            .map_err(|e| format!("IPC writer closed: {e}"))?;
        Ok(id)
    }

    pub fn request_hello(&self) -> Result<u64, String> {
        self.send_request("system.hello", serde_json::json!({ "protocol_version": "2.0" }))
    }

    pub fn request_schema(&self) -> Result<u64, String> {
        self.send_request("schema.get", serde_json::json!({}))
    }

    pub fn request_geometry_import(
        &self,
        file_path: &Path,
        source_unit: &str,
        output_buffer_path: &Path,
    ) -> Result<u64, String> {
        // Siemens NX `.prt` embedded JT streams are already in SI metres (`m`).
        let is_prt = file_path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("prt"));
        let effective_unit = if is_prt { "m" } else { source_unit };
        self.send_request(
            "geometry.import",
            serde_json::json!({
                "file_path": file_path.to_string_lossy(),
                "source_unit": effective_unit,
                "output_buffer_path": output_buffer_path.to_string_lossy(),
                "async": false,
            }),
        )
    }

    pub fn request_job_cancel(&self, job_id: &str) -> Result<u64, String> {
        self.send_request("job.cancel", serde_json::json!({ "job_id": job_id }))
    }

    pub fn request_materials_list(&self) -> Result<u64, String> {
        self.send_request("materials.list", serde_json::json!({}))
    }

    pub fn request_materials_upsert(
        &self,
        material_spec: serde_json::Value,
        persist: bool,
    ) -> Result<u64, String> {
        self.send_request(
            "materials.upsert",
            serde_json::json!({ "material": material_spec, "persist": persist }),
        )
    }

    pub fn request_expressions_validate(
        &self,
        expression: &str,
        target_unit_si: &str,
    ) -> Result<u64, String> {
        self.send_request(
            "expressions.validate",
            serde_json::json!({ "expression": expression, "target_unit_si": target_unit_si }),
        )
    }

    pub fn request_post_insitu_slice(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("post.insitu_slice", params)
    }

    pub fn request_physics_capabilities(&self) -> Result<u64, String> {
        self.send_request("physics.capabilities", serde_json::json!({}))
    }

    pub fn request_optimization_capabilities(&self) -> Result<u64, String> {
        self.send_request("optimization.capabilities", serde_json::json!({}))
    }

    pub fn request_geometry_patches_update(
        &self,
        geometry_id: &str,
        geometry_revision: u64,
        patch_assignments: serde_json::Value,
        output_buffer_path: Option<&Path>,
    ) -> Result<u64, String> {
        let mut p = serde_json::json!({
            "geometry_id": geometry_id,
            "geometry_revision": geometry_revision,
            "patch_assignments": patch_assignments,
        });
        insert_opt_path(&mut p, "output_buffer_path", output_buffer_path);
        self.send_request("geometry.patches.update", p)
    }

    pub fn request_geometry_preview_globe(
        &self,
        geometry_id: &str,
        u_inf: [f64; 3],
        rho: f64,
        nu: f64,
        p_inf: f64,
    ) -> Result<u64, String> {
        self.send_request(
            "geometry.preview_globe",
            serde_json::json!({ "geometry_id": geometry_id, "u_inf": u_inf, "rho": rho, "nu": nu, "p_inf": p_inf }),
        )
    }

    pub fn request_mesh_generate(
        &self,
        geometry_id: Option<&str>,
        cad_path: Option<&Path>,
        case_dir: Option<&Path>,
        base_cell_size_m: f64,
        domain_mode: &str,
        output_buffer_path: Option<&Path>,
    ) -> Result<u64, String> {
        let mut p = serde_json::json!({
            "base_cell_size_m": base_cell_size_m,
            "domain_mode": domain_mode,
            "async": false,
        });
        // Prefer in-session geometry_id and omit cad_path when present.
        if let (Some(gid), Some(obj)) = (geometry_id, p.as_object_mut()) {
            obj.insert("geometry_id".into(), serde_json::json!(gid));
        } else {
            insert_opt_path(&mut p, "cad_path", cad_path);
        }
        insert_opt_path(&mut p, "case_dir", case_dir);
        insert_opt_path(&mut p, "output_buffer_path", output_buffer_path);
        self.send_request("mesh.generate", p)
    }

    pub fn request_mesh_generate_full(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("mesh.generate", params)
    }

    pub fn request_case_validate(&self, active_modules: &[String], materials: &[String]) -> Result<u64, String> {
        self.send_request(
            "case.validate",
            serde_json::json!({ "active_modules": active_modules, "materials": materials }),
        )
    }

    pub fn request_case_validate_full(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("case.validate", params)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn request_case_generate(
        &self,
        case_name: &str,
        target_dir: &Path,
        solver_name: &str,
        end_time: f64,
        delta_t: f64,
        write_interval: f64,
        mpi_ranks: u32,
        patches: serde_json::Value,
    ) -> Result<u64, String> {
        self.send_request(
            "case.generate",
            serde_json::json!({
                "case_name": case_name,
                "target_dir": target_dir.to_string_lossy(),
                "solver_name": solver_name,
                "end_time": end_time,
                "delta_t": delta_t,
                "write_interval": write_interval,
                "mpi_ranks": mpi_ranks,
                "patches": patches,
            }),
        )
    }

    pub fn request_case_generate_full(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("case.generate", params)
    }

    pub fn request_solver_start(
        &self,
        case_dir: &Path,
        solver_name: &str,
        solver_mode: &str,
        mpi_ranks: u32,
        execute_binary: bool,
    ) -> Result<u64, String> {
        self.send_request(
            "solver.start",
            serde_json::json!({
                "case_dir": case_dir.to_string_lossy(),
                "solver_name": solver_name,
                "solver_mode": solver_mode,
                "mpi_ranks": mpi_ranks,
                "execute_binary": execute_binary,
            }),
        )
    }

    pub fn request_solver_start_full(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("solver.start", params)
    }

    pub fn request_solver_run_multiphysics(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("solver.run_multiphysics", params)
    }

    pub fn request_solver_write_now(&self, run_id: Option<&str>, case_dir: Option<&Path>) -> Result<u64, String> {
        self.send_request("solver.write_now", solver_target_params(run_id, case_dir))
    }

    pub fn request_solver_stop_graceful(&self, run_id: Option<&str>, case_dir: Option<&Path>) -> Result<u64, String> {
        self.send_request("solver.stop_graceful", solver_target_params(run_id, case_dir))
    }

    pub fn request_solver_abort(&self, run_id: &str) -> Result<u64, String> {
        self.send_request("solver.abort", serde_json::json!({ "run_id": run_id }))
    }

    pub fn request_results_list_times(&self, case_dir: &Path) -> Result<u64, String> {
        self.send_request("results.list_times", serde_json::json!({ "case_dir": case_dir.to_string_lossy() }))
    }

    pub fn request_results_list_fields(&self, case_dir: &Path, time_dir: &str) -> Result<u64, String> {
        self.send_request(
            "results.list_fields",
            serde_json::json!({ "case_dir": case_dir.to_string_lossy(), "time_dir": time_dir }),
        )
    }

    pub fn request_results_load(
        &self,
        case_dir: &Path,
        time_dir: &str,
        field_name: &str,
        patch_name: Option<&str>,
    ) -> Result<u64, String> {
        let mut p = serde_json::json!({
            "case_dir": case_dir.to_string_lossy(),
            "time_dir": time_dir,
            "field_name": field_name,
        });
        if let (Some(patch), Some(obj)) = (patch_name, p.as_object_mut()) {
            obj.insert("patch_name".into(), serde_json::json!(patch));
        }
        self.send_request("results.load", p)
    }

    pub fn request_results_load_binary(
        &self,
        case_dir: &Path,
        time_dir: &str,
        field_name: &str,
        patch_name: Option<&str>,
        output_buffer_path: &Path,
    ) -> Result<u64, String> {
        let mut p = serde_json::json!({
            "case_dir": case_dir.to_string_lossy(),
            "time_dir": time_dir,
            "field_name": field_name,
            "output_buffer_path": output_buffer_path.to_string_lossy(),
            "omit_json_array": true,
        });
        if let (Some(patch), Some(obj)) = (patch_name, p.as_object_mut()) {
            obj.insert("patch_name".into(), serde_json::json!(patch));
        }
        self.send_request("results.load", p)
    }

    pub fn request_results_compute_kpis(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("results.compute_kpis", params)
    }

    pub fn request_results_diff_fields(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("results.diff_fields", params)
    }

    pub fn request_telemetry_history(&self, job_id: &str, since_index: usize) -> Result<u64, String> {
        self.send_request(
            "telemetry.history",
            serde_json::json!({ "job_id": job_id, "since_index": since_index }),
        )
    }

    pub fn request_optimization_start(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("optimization.start", params)
    }

    pub fn request_jobs_status(&self, job_id: &str) -> Result<u64, String> {
        self.send_request("jobs.status", serde_json::json!({ "job_id": job_id }))
    }

    pub fn request_jobs_cancel(&self, job_id: &str) -> Result<u64, String> {
        self.send_request("jobs.cancel", serde_json::json!({ "job_id": job_id }))
    }

    pub fn request_setup_export(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("setup.export", params)
    }

    pub fn request_setup_import(&self, file_path: &Path) -> Result<u64, String> {
        self.send_request(
            "setup.import",
            serde_json::json!({ "file_path": file_path.to_string_lossy() }),
        )
    }

    pub fn request_results_export_ip(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("results.export_ip", params)
    }

    pub fn request_results_interpolate_fields(&self, params: serde_json::Value) -> Result<u64, String> {
        self.send_request("results.interpolate_fields", params)
    }

    pub fn poll_events(&self) -> Vec<IpcEvent> {
        let mut out = Vec::new();
        while let Ok(ev) = self.rx_events.try_recv() {
            out.push(ev);
        }
        out
    }

    pub fn recv_event_timeout(&self, timeout: std::time::Duration) -> Option<IpcEvent> {
        self.rx_events.recv_timeout(timeout).ok()
    }

    pub fn recent_stderr_logs(&self) -> Vec<String> {
        self.stderr_logs
            .lock()
            .map(|g| g.iter().cloned().collect())
            .unwrap_or_default()
    }

    pub fn has_pending(&self) -> bool {
        const PENDING_TTL: Duration = Duration::from_secs(15);
        self.pending_methods
            .lock()
            .map(|mut g| {
                let now = Instant::now();
                g.retain(|_, (_, sent_at)| now.saturating_duration_since(*sent_at) < PENDING_TTL);
                !g.is_empty()
            })
            .unwrap_or(false)
    }
}

impl Drop for IpcClient {
    fn drop(&mut self) {
        if let Ok(mut guard) = self.child.lock() {
            if let Some(mut c) = guard.take() {
                let _ = c.kill();
                let _ = c.wait();
            }
        }
    }
}

fn insert_opt_path(params: &mut serde_json::Value, key: &str, path: Option<&Path>) {
    if let (Some(p), Some(obj)) = (path, params.as_object_mut()) {
        obj.insert(key.into(), serde_json::Value::String(p.to_string_lossy().into_owned()));
    }
}

fn solver_target_params(run_id: Option<&str>, case_dir: Option<&Path>) -> serde_json::Value {
    let mut p = serde_json::json!({});
    if let (Some(id), Some(obj)) = (run_id, p.as_object_mut()) {
        obj.insert("run_id".into(), serde_json::json!(id));
    }
    insert_opt_path(&mut p, "case_dir", case_dir);
    p
}

fn decode_typed<T: DeserializeOwned>(
    method: &str,
    val: serde_json::Value,
    wrap: fn(T) -> IpcEvent,
) -> IpcEvent {
    match serde_json::from_value::<T>(val) {
        Ok(parsed) => wrap(parsed),
        Err(e) => IpcEvent::RpcError {
            method: method.into(),
            message: format!("{method} decode error: {e}"),
        },
    }
}

fn decode_job_fallback(method: &str, val: serde_json::Value) -> IpcEvent {
    let mut job = serde_json::from_value::<JobStatusResult>(val.clone()).unwrap_or(JobStatusResult {
        job_id: String::new(),
        status: String::new(),
        progress: None,
        error: None,
        result: None,
        latest_residuals: None,
    });
    if job.job_id.is_empty() {
        job.job_id = val
            .get("run_id")
            .and_then(|v| v.as_str())
            .unwrap_or(method)
            .to_string();
    }
    if job.status.is_empty() {
        job.status = if val.get("converged").and_then(|v| v.as_bool()).is_some() {
            "completed".into()
        } else {
            "ok".into()
        };
    }
    if job.result.is_none() {
        job.result = Some(val);
    }
    IpcEvent::JobStatus(job)
}

fn decode_response(method: &str, resp: JsonRpcResponse) -> IpcEvent {
    if let Some(err) = resp.error {
        return IpcEvent::RpcError {
            method: method.to_string(),
            message: format!("[{}] {}", err.code, err.message),
        };
    }
    let Some(val) = resp.result else {
        return IpcEvent::RpcError {
            method: method.to_string(),
            message: "Empty JSON-RPC result".into(),
        };
    };

    match method {
        "system.hello" => decode_typed::<SystemHelloResult>(method, val, IpcEvent::Hello),
        "schema.get" => decode_typed::<Vec<ModuleSchema>>(method, val, IpcEvent::SchemaLoaded),
        "geometry.import" => decode_typed::<GeometryImportResult>(method, val, IpcEvent::GeometryImported),
        "materials.list" => decode_typed::<Vec<MaterialSummary>>(method, val, IpcEvent::MaterialsLoaded),
        "materials.upsert" => decode_typed::<MaterialUpsertResult>(method, val, IpcEvent::MaterialUpserted),
        "expressions.validate" => decode_typed::<ExpressionValidateResult>(method, val, IpcEvent::ExpressionValidated),
        "post.insitu_slice" => decode_typed::<InsituSliceResult>(method, val, IpcEvent::InsituSliced),
        "physics.capabilities" => IpcEvent::PhysicsCapabilities(val),
        "optimization.capabilities" => decode_typed::<OptCapabilitiesResult>(method, val, IpcEvent::OptimizationCapabilities),
        "geometry.patches.update" => decode_typed::<PatchesUpdateResult>(method, val, IpcEvent::PatchesUpdated),
        "geometry.preview_globe" => decode_typed::<GlobePreviewResult>(method, val, IpcEvent::GlobePreview),
        "mesh.generate" => decode_typed::<MeshGenerateResult>(method, val, IpcEvent::MeshGenerated),
        "case.validate" => decode_typed::<CaseValidateResult>(method, val, IpcEvent::CaseValidated),
        "case.generate" => decode_typed::<CaseGenerateResult>(method, val, IpcEvent::CaseGenerated),
        "solver.start" | "solver.run_multiphysics" => decode_typed::<SolverStartResult>(method, val, IpcEvent::SolverStarted),
        "solver.write_now" | "solver.stop_graceful" | "solver.abort" => match serde_json::from_value::<SolverActionResult>(val) {
            Ok(result) => IpcEvent::SolverAction { method: method.to_string(), result },
            Err(e) => IpcEvent::RpcError { method: method.into(), message: format!("{method} decode error: {e}") },
        },
        "results.list_times" => decode_typed::<ResultsTimesResult>(method, val, IpcEvent::ResultsTimes),
        "results.list_fields" => decode_typed::<ResultsFieldsResult>(method, val, IpcEvent::ResultsFields),
        "results.load" => decode_typed::<ResultsLoadResult>(method, val, IpcEvent::ResultsLoaded),
        "results.compute_kpis" => decode_typed::<CaseKpisResult>(method, val, IpcEvent::CaseKpis),
        "results.diff_fields" => decode_typed::<DiffFieldsResult>(method, val, IpcEvent::DiffFields),
        "telemetry.history" => decode_typed::<TelemetryHistoryResult>(method, val, IpcEvent::TelemetryHistory),
        "setup.export" => decode_typed::<SetupExportResult>(method, val, IpcEvent::SetupExported),
        "setup.import" => decode_typed::<SetupImportResult>(method, val, IpcEvent::SetupImported),
        "results.export_ip" => decode_typed::<ResultsExportIpResult>(method, val, IpcEvent::IpExported),
        "results.interpolate_fields" => decode_typed::<ResultsInterpolateResult>(method, val, IpcEvent::FieldsInterpolated),
        "optimization.start" | "jobs.status" | "jobs.cancel" | "job.cancel" => decode_typed::<JobStatusResult>(method, val, IpcEvent::JobStatus),
        "jobs.list" => IpcEvent::JobStatus(JobStatusResult {
            job_id: "jobs.list".into(),
            status: "listed".into(),
            progress: None,
            error: None,
            result: Some(val),
            latest_residuals: None,
        }),
        "optimization.run" => decode_job_fallback(method, val),
        _ => IpcEvent::RpcError { method: method.into(), message: format!("Unhandled RPC response for {method}") },
    }
}

pub fn find_repo_root() -> Option<PathBuf> {
    let mut candidates = Vec::new();
    if let Ok(cwd) = std::env::current_dir() {
        candidates.push(cwd.clone());
        if let Some(p) = cwd.parent() {
            candidates.push(p.to_path_buf());
            if let Some(gp) = p.parent() {
                candidates.push(gp.to_path_buf());
            }
        }
    }
    if let Ok(exe) = std::env::current_exe() {
        let mut cur = exe.parent();
        while let Some(dir) = cur {
            candidates.push(dir.to_path_buf());
            cur = dir.parent();
        }
    }
    for dir in candidates {
        if dir.join("backend").join("ipc").join("service.py").exists() {
            return Some(dir);
        }
    }
    None
}
