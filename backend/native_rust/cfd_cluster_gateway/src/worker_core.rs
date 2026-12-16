//! worker_core.rs - Headless Rust Remote Worker Daemon (`cfd-worker`).
//!
//! Connects to `cfd-gateway` over WS/WSS/mTLS, executes `cavity_flow` / `abi_verify` / `chunk_bench`
//! jobs via `NativeSolverLib` (or pure-Rust fallback), publishes zero-copy `CFDFLD04` SHM slabs,
//! and streams Hilbert-chunked `CFDFLD03` binary field frames.

use crate::chunk_codec::{encode_hilbert_chunks, RemoteChunkCodecMode};
use crate::protocol::{now_epoch_ms, GatewayCommand, WorkerMessage};
use crate::solver_ffi::{run_cavity_native, run_cavity_rust_fallback, NativeSolverLib};
use crate::tls::{build_client_tls_config, install_crypto_provider};
use foam_fast_io::shm_os::{align_up_64, SHM_DTYPE_F32};
use foam_fast_io::shm_slab::ShmSlabPool;
use futures_util::{SinkExt, StreamExt};
use serde_json::{json, Value};
use std::collections::HashSet;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Duration;
use tokio::sync::mpsc;
use tokio_tungstenite::tungstenite::client::IntoClientRequest;
use tokio_tungstenite::tungstenite::http::header::{HeaderValue, AUTHORIZATION};
use tokio_tungstenite::tungstenite::Message;
use tokio_tungstenite::{connect_async_tls_with_config, Connector};

#[derive(Debug, Clone)]
pub struct WorkerConfig {
    pub gateway_ws_url: String,
    pub worker_id: String,
    pub auth_token: Option<String>,
    pub solver_lib_path: Option<PathBuf>,
    pub shm_slab_name: Option<String>,
    pub shm_pool_mb: usize,
    pub tls_ca: Option<PathBuf>,
    pub tls_cert: Option<PathBuf>,
    pub tls_key: Option<PathBuf>,
    pub heartbeat_secs: u64,
}

struct WorkerCtx {
    worker_id: String,
    engine: String,
    native_lib: Option<Arc<NativeSolverLib>>,
    shm_pool: Option<Arc<Mutex<ShmSlabPool>>>,
    active_jobs: Arc<AtomicUsize>,
    step_counter: Arc<AtomicU64>,
    cancelled: Arc<Mutex<HashSet<String>>>,
}

fn approx_rss_mb() -> f64 {
    #[cfg(target_os = "linux")]
    {
        if let Ok(statm) = std::fs::read_to_string("/proc/self/statm") {
            if let Some(pages) = statm.split_whitespace().nth(1).and_then(|s| s.parse::<u64>().ok()) {
                return (pages as f64 * 4096.0) / (1024.0 * 1024.0);
            }
        }
    }
    0.0
}

fn local_hostname() -> String {
    std::env::var("HOSTNAME")
        .or_else(|_| std::env::var("COMPUTERNAME"))
        .unwrap_or_else(|_| "cfd-worker-host".to_string())
}

fn parse_codec_mode(name: Option<&str>) -> RemoteChunkCodecMode {
    match name.unwrap_or("fp16").to_ascii_lowercase().as_str() {
        "f32" | "fp32" | "lossless" => RemoteChunkCodecMode::F32XorZlib,
        "raw" | "raw_f32" => RemoteChunkCodecMode::RawF32,
        _ => RemoteChunkCodecMode::Fp16XorZlib,
    }
}

fn f32_as_le_bytes(vals: &[f32]) -> Vec<u8> {
    let mut out = Vec::with_capacity(vals.len() * 4);
    for &v in vals {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out
}

fn publish_shm_fields(
    pool_opt: &Option<Arc<Mutex<ShmSlabPool>>>,
    step_id: u64,
    u_mag: &[f32],
    p_field: &[f32],
) -> (bool, Option<u64>) {
    let Some(pool_arc) = pool_opt else {
        return (false, None);
    };
    let Ok(mut pool) = pool_arc.lock() else {
        return (false, None);
    };
    let u_bytes = f32_as_le_bytes(u_mag);
    let p_bytes = f32_as_le_bytes(p_field);
    let total_bytes = align_up_64(u_bytes.len()) + align_up_64(p_bytes.len());
    let res = (|| -> Result<u64, String> {
        let di = pool.begin_fields(step_id, step_id as f64, 0, total_bytes, 2)?;
        pool.write_field(di, 0, "u_mag", SHM_DTYPE_F32, 1, u_mag.len() as u64, &u_bytes)?;
        pool.write_field(di, 1, "p", SHM_DTYPE_F32, 1, p_field.len() as u64, &p_bytes)?;
        pool.commit_fields(di)
    })();
    match res {
        Ok(seq) => (true, Some(seq)),
        Err(e) => {
            tracing::warn!("CFDFLD04 SHM publish failed: {e}");
            (false, None)
        }
    }
}

fn build_connector(cfg: &WorkerConfig) -> Result<Option<Connector>, String> {
    if let Some(ref ca_path) = cfg.tls_ca {
        let ca_pem = std::fs::read(ca_path)
            .map_err(|e| format!("Failed to read TLS CA '{}': {e}", ca_path.display()))?;
        let cert_pem = match &cfg.tls_cert {
            Some(p) => Some(std::fs::read(p).map_err(|e| format!("Failed to read TLS cert '{}': {e}", p.display()))?),
            None => None,
        };
        let key_pem = match &cfg.tls_key {
            Some(p) => Some(std::fs::read(p).map_err(|e| format!("Failed to read TLS key '{}': {e}", p.display()))?),
            None => None,
        };
        let tls_cfg = build_client_tls_config(&ca_pem, cert_pem.as_deref(), key_pem.as_deref())?;
        return Ok(Some(Connector::Rustls(tls_cfg)));
    }
    Ok(None)
}

async fn send_worker_msg(tx: &mpsc::Sender<Message>, msg: &WorkerMessage) {
    if let Ok(s) = serde_json::to_string(msg) {
        let _ = tx.send(Message::Text(s.into())).await;
    }
}

async fn execute_job(
    ctx: Arc<WorkerCtx>,
    out_tx: mpsc::Sender<Message>,
    job_id: String,
    job_type: String,
    params: Value,
) {
    ctx.active_jobs.fetch_add(1, Ordering::Relaxed);
    let is_cancelled = |c: &WorkerCtx, jid: &str| {
        c.cancelled.lock().map(|s| s.contains(jid)).unwrap_or(false)
    };

    if is_cancelled(&ctx, &job_id) {
        send_worker_msg(&out_tx, &WorkerMessage::JobError {
            job_id, worker_id: ctx.worker_id.clone(), error: "Job cancelled before start".to_string(),
        }).await;
        ctx.active_jobs.fetch_sub(1, Ordering::Relaxed);
        return;
    }

    match job_type.as_str() {
        "abi_verify" => {
            let result = match &ctx.native_lib {
                Some(lib) => json!({
                    "engine": ctx.engine,
                    "native_solver_loaded": true,
                    "lib_path": lib.path().display().to_string(),
                    "abi_json": serde_json::from_str::<Value>(lib.abi_json()).unwrap_or_else(|_| Value::String(lib.abi_json().to_string())),
                }),
                None => json!({
                    "engine": ctx.engine,
                    "native_solver_loaded": false,
                    "lib_path": Value::Null,
                    "abi_json": Value::Null,
                }),
            };
            send_worker_msg(&out_tx, &WorkerMessage::JobResult {
                job_id, worker_id: ctx.worker_id.clone(), result,
            }).await;
        }
        "cavity_flow" => {
            let nx = params.get("nx").and_then(|v| v.as_u64()).unwrap_or(16) as usize;
            let ny = params.get("ny").and_then(|v| v.as_u64()).unwrap_or(16) as usize;
            let nz = params.get("nz").and_then(|v| v.as_u64()).unwrap_or(1) as usize;
            let lid_u = params.get("lid_u").and_then(|v| v.as_f64()).unwrap_or(1.0);
            let mu = params.get("mu").and_then(|v| v.as_f64()).unwrap_or(0.01);
            let max_iters = params.get("max_iters").and_then(|v| v.as_i64()).unwrap_or(200) as i32;
            let codec = parse_codec_mode(params.get("codec").and_then(|v| v.as_str()));
            let chunk_size = params.get("chunk_size").and_then(|v| v.as_u64()).unwrap_or(256).max(1) as usize;

            send_worker_msg(&out_tx, &WorkerMessage::JobProgress {
                job_id: job_id.clone(), worker_id: ctx.worker_id.clone(), step: 0,
                progress: 0.1, residual: 1.0,
                message: format!("Solving {nx}x{ny}x{nz} cavity via {}", ctx.engine),
            }).await;

            let ctx_bg = Arc::clone(&ctx);
            let step_id = ctx.step_counter.fetch_add(1, Ordering::Relaxed) + 1;
            let compute = tokio::task::spawn_blocking(move || -> Result<(Vec<u8>, Value), String> {
                let res = match &ctx_bg.native_lib {
                    Some(lib) => run_cavity_native(lib, nx, ny, nz, lid_u, mu, max_iters)?,
                    None => run_cavity_rust_fallback(nx, ny, nz, lid_u, mu, max_iters),
                };
                let (shm_pub, shm_seq) = publish_shm_fields(&ctx_bg.shm_pool, step_id, &res.u_mag_f32, &res.p_f32);
                let (frame, stats) = encode_hilbert_chunks(
                    &res.u_mag_f32, 1, 1, 1, step_id as u32, res.elapsed_ms * 1e-3,
                    [0, 1, -1, 0, 0, 0, 0], chunk_size, codec, 6,
                )?;
                let summary = json!({
                    "engine": res.engine,
                    "nx": res.nx, "ny": res.ny, "nz": res.nz, "n_cells": res.n_cells,
                    "iterations": res.iterations,
                    "converged": res.converged,
                    "residual_u": res.residual_u,
                    "residual_p": res.residual_p,
                    "u_mag_max": res.u_mag_max,
                    "elapsed_ms": res.elapsed_ms,
                    "codec_stats": stats,
                    "shm_slab_published": shm_pub,
                    "shm_seq": shm_seq,
                });
                Ok((frame, summary))
            }).await;

            match compute {
                Ok(Ok((frame, summary))) => {
                    let _ = out_tx.send(Message::Binary(frame.into())).await;
                    send_worker_msg(&out_tx, &WorkerMessage::JobProgress {
                        job_id: job_id.clone(), worker_id: ctx.worker_id.clone(), step: step_id,
                        progress: 1.0, residual: summary["residual_u"].as_f64().unwrap_or(0.0),
                        message: "Completed cavity solve and streamed CFDFLD03 field".to_string(),
                    }).await;
                    send_worker_msg(&out_tx, &WorkerMessage::JobResult {
                        job_id, worker_id: ctx.worker_id.clone(), result: summary,
                    }).await;
                }
                Ok(Err(e)) => send_worker_msg(&out_tx, &WorkerMessage::JobError {
                    job_id, worker_id: ctx.worker_id.clone(), error: e,
                }).await,
                Err(e) => send_worker_msg(&out_tx, &WorkerMessage::JobError {
                    job_id, worker_id: ctx.worker_id.clone(), error: format!("Worker task join error: {e}"),
                }).await,
            }
        }
        "chunk_bench" => {
            let n_cells = params.get("n_cells").and_then(|v| v.as_u64()).unwrap_or(4096).max(1) as usize;
            let codec = parse_codec_mode(params.get("codec").and_then(|v| v.as_str()));
            let chunk_size = params.get("chunk_size").and_then(|v| v.as_u64()).unwrap_or(512).max(1) as usize;
            let step_id = ctx.step_counter.fetch_add(1, Ordering::Relaxed) + 1;
            let ctx_bg = Arc::clone(&ctx);

            let bench = tokio::task::spawn_blocking(move || -> Result<(Vec<u8>, Value), String> {
                let field: Vec<f32> = (0..n_cells)
                    .map(|i| 1.5 + (i as f32 * 0.013).sin() * 0.75 + (i as f32 * 0.004).cos() * 0.25)
                    .collect();
                let p_field: Vec<f32> = (0..n_cells).map(|i| 101_325.0 + (i as f32 * 0.01).cos() * 50.0).collect();
                let (shm_pub, shm_seq) = publish_shm_fields(&ctx_bg.shm_pool, step_id, &field, &p_field);
                let (frame, stats) = encode_hilbert_chunks(
                    &field, 1, 1, 1, step_id as u32, 0.0, [0, 1, -1, 0, 0, 0, 0], chunk_size, codec, 6,
                )?;
                Ok((frame, json!({
                    "engine": ctx_bg.engine,
                    "n_cells": n_cells,
                    "codec_stats": stats,
                    "shm_slab_published": shm_pub,
                    "shm_seq": shm_seq,
                })))
            }).await;

            match bench {
                Ok(Ok((frame, summary))) => {
                    let _ = out_tx.send(Message::Binary(frame.into())).await;
                    send_worker_msg(&out_tx, &WorkerMessage::JobResult {
                        job_id, worker_id: ctx.worker_id.clone(), result: summary,
                    }).await;
                }
                Ok(Err(e)) => send_worker_msg(&out_tx, &WorkerMessage::JobError {
                    job_id, worker_id: ctx.worker_id.clone(), error: e,
                }).await,
                Err(e) => send_worker_msg(&out_tx, &WorkerMessage::JobError {
                    job_id, worker_id: ctx.worker_id.clone(), error: format!("Bench task join error: {e}"),
                }).await,
            }
        }
        other => {
            send_worker_msg(&out_tx, &WorkerMessage::JobError {
                job_id, worker_id: ctx.worker_id.clone(), error: format!("Unsupported job_type '{other}'"),
            }).await;
        }
    }

    ctx.active_jobs.fetch_sub(1, Ordering::Relaxed);
}

pub async fn run_worker(cfg: WorkerConfig) -> Result<(), String> {
    install_crypto_provider();

    let solver_path = cfg.solver_lib_path.clone().or_else(NativeSolverLib::discover_default);
    let native_lib = match solver_path {
        Some(ref p) => match NativeSolverLib::load(p) {
            Ok(lib) => {
                tracing::info!("Loaded native C++20 solver library: {}", p.display());
                Some(Arc::new(lib))
            }
            Err(e) => {
                tracing::warn!("Native solver load failed ({e}); falling back to rust_fallback_fvm");
                None
            }
        },
        None => {
            tracing::info!("No native C++20 solver library found; using rust_fallback_fvm");
            None
        }
    };
    let engine = if native_lib.is_some() {
        "cfd_solver_native_cpp20".to_string()
    } else {
        "rust_fallback_fvm".to_string()
    };

    let shm_pool = match &cfg.shm_slab_name {
        Some(name) => {
            let bytes = cfg.shm_pool_mb.max(1) * 1024 * 1024;
            let pool = ShmSlabPool::create(name, bytes)?;
            tracing::info!("Created CFDFLD04 SHM slab '{}' ({} MiB)", name, cfg.shm_pool_mb.max(1));
            Some(Arc::new(Mutex::new(pool)))
        }
        None => None,
    };

    let mut req = cfg.gateway_ws_url.as_str().into_client_request()
        .map_err(|e| format!("Invalid gateway WebSocket URL '{}': {e}", cfg.gateway_ws_url))?;
    if let Some(ref tok) = cfg.auth_token {
        let hv = HeaderValue::from_str(&format!("Bearer {tok}"))
            .map_err(|e| format!("Invalid auth token header: {e}"))?;
        req.headers_mut().insert(AUTHORIZATION, hv);
    }

    let connector = build_connector(&cfg)?;
    let (ws_stream, _) = connect_async_tls_with_config(req, None, false, connector)
        .await
        .map_err(|e| format!("Failed to connect to gateway '{}': {e}", cfg.gateway_ws_url))?;
    tracing::info!("Worker '{}' connected to {}", cfg.worker_id, cfg.gateway_ws_url);

    let (mut ws_tx, mut ws_rx) = ws_stream.split();
    let (out_tx, mut out_rx) = mpsc::channel::<Message>(128);
    let writer_task = tokio::spawn(async move {
        while let Some(msg) = out_rx.recv().await {
            if ws_tx.send(msg).await.is_err() {
                break;
            }
        }
    });

    let cpu_cores = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    let ctx = Arc::new(WorkerCtx {
        worker_id: cfg.worker_id.clone(),
        engine: engine.clone(),
        native_lib: native_lib.clone(),
        shm_pool,
        active_jobs: Arc::new(AtomicUsize::new(0)),
        step_counter: Arc::new(AtomicU64::new(0)),
        cancelled: Arc::new(Mutex::new(HashSet::new())),
    });

    send_worker_msg(&out_tx, &WorkerMessage::Register {
        worker_id: cfg.worker_id.clone(),
        hostname: local_hostname(),
        engine,
        native_solver_loaded: native_lib.is_some(),
        shm_slab_name: cfg.shm_slab_name.clone(),
        cpu_cores,
    }).await;

    let hb_tx = out_tx.clone();
    let hb_ctx = Arc::clone(&ctx);
    let hb_secs = cfg.heartbeat_secs.max(1);
    let hb_task = tokio::spawn(async move {
        let mut tick = tokio::time::interval(Duration::from_secs(hb_secs));
        tick.tick().await;
        loop {
            tick.tick().await;
            send_worker_msg(&hb_tx, &WorkerMessage::Heartbeat {
                worker_id: hb_ctx.worker_id.clone(),
                active_jobs: hb_ctx.active_jobs.load(Ordering::Relaxed),
                rss_mb: approx_rss_mb(),
                timestamp_ms: now_epoch_ms(),
            }).await;
        }
    });

    while let Some(frame) = ws_rx.next().await {
        match frame {
            Ok(Message::Text(text)) => {
                let Ok(cmd) = serde_json::from_str::<GatewayCommand>(text.as_str()) else { continue };
                match cmd {
                    GatewayCommand::ExecuteJob { job_id, job_type, params } => {
                        tokio::spawn(execute_job(Arc::clone(&ctx), out_tx.clone(), job_id, job_type, params));
                    }
                    GatewayCommand::CancelJob { job_id } => {
                        if let Ok(mut set) = ctx.cancelled.lock() {
                            set.insert(job_id);
                        }
                    }
                    GatewayCommand::Ping { .. } => {
                        send_worker_msg(&out_tx, &WorkerMessage::Heartbeat {
                            worker_id: ctx.worker_id.clone(),
                            active_jobs: ctx.active_jobs.load(Ordering::Relaxed),
                            rss_mb: approx_rss_mb(),
                            timestamp_ms: now_epoch_ms(),
                        }).await;
                    }
                }
            }
            Ok(Message::Close(_)) | Err(_) => break,
            _ => {}
        }
    }

    hb_task.abort();
    writer_task.abort();
    Ok(())
}
