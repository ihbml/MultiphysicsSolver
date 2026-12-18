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

use crate::ipc::protocol::{
    GeometryImportResult, JsonRpcRequest, JsonRpcResponse, ModuleSchema, SystemHelloResult,
};

#[derive(Debug, Clone)]
pub enum IpcEvent {
    Hello(SystemHelloResult),
    SchemaLoaded(Vec<ModuleSchema>),
    GeometryImported(GeometryImportResult),
    RpcError { method: String, message: String },
    Disconnected(String),
}

pub struct IpcClient {
    tx_raw: Sender<String>,
    rx_events: Receiver<IpcEvent>,
    pending_methods: Arc<Mutex<HashMap<u64, String>>>,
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
        let pending_methods = Arc::new(Mutex::new(HashMap::<u64, String>::new()));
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
                                .and_then(|id| pending_ref.lock().ok()?.remove(&id))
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
            guard.insert(id, method.to_string());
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
        self.send_request(
            "geometry.import",
            serde_json::json!({
                "file_path": file_path.to_string_lossy(),
                "source_unit": source_unit,
                "output_buffer_path": output_buffer_path.to_string_lossy(),
                "async": false,
            }),
        )
    }

    pub fn request_job_cancel(&self, job_id: &str) -> Result<u64, String> {
        self.send_request("job.cancel", serde_json::json!({ "job_id": job_id }))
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
        self.pending_methods
            .lock()
            .map(|g| !g.is_empty())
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
        "system.hello" => match serde_json::from_value::<SystemHelloResult>(val) {
            Ok(h) => IpcEvent::Hello(h),
            Err(e) => IpcEvent::RpcError {
                method: method.into(),
                message: format!("Hello decode error: {e}"),
            },
        },
        "schema.get" => match serde_json::from_value::<Vec<ModuleSchema>>(val) {
            Ok(s) => IpcEvent::SchemaLoaded(s),
            Err(e) => IpcEvent::RpcError {
                method: method.into(),
                message: format!("Schema decode error: {e}"),
            },
        },
        "geometry.import" => match serde_json::from_value::<GeometryImportResult>(val) {
            Ok(g) => IpcEvent::GeometryImported(g),
            Err(e) => IpcEvent::RpcError {
                method: method.into(),
                message: format!("Geometry import decode error: {e}"),
            },
        },
        _ => IpcEvent::RpcError {
            method: method.into(),
            message: format!("Unhandled RPC response for {method}"),
        },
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
