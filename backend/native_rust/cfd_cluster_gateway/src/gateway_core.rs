//! gateway_core.rs - Single-port protocol-multiplexed tokio/axum/mTLS IPC & Cluster Gateway.
//!
//! Supports HTTP (`/health`, `/capabilities`, `/workers`, `/rpc`), RFC-6455 WebSocket
//! (`/ws`, `/`, `/ws/worker`), and raw TCP NDJSON JSON-RPC 2.0 on a single port, with
//! optional TLS 1.3 / strict mTLS (`tokio-rustls`) and constant-time Bearer authentication.

use crate::gateway_stream::handle_multiplexed_stream;
use crate::protocol::{
    constant_time_eq, now_epoch_ms, parse_jsonrpc_line, ClusterJobRecord, GatewayCommand,
    JsonRpcRequest, JsonRpcResponse, WorkerInfo, WorkerMessage, ERR_NOT_FOUND, INTERNAL_ERROR,
    INVALID_PARAMS, METHOD_NOT_FOUND,
};
use crate::{BACKEND_VERSION, PROTOCOL_VERSION};
use axum::extract::ws::{Message, WebSocket, WebSocketUpgrade};
use axum::extract::State;
use axum::http::{HeaderMap, StatusCode};
use axum::response::{IntoResponse, Response};
use axum::routing::{get, post};
use axum::{Json, Router};
use futures_util::{SinkExt, StreamExt};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::net::SocketAddr;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use tokio::net::{TcpListener, TcpStream};
use tokio::sync::{broadcast, mpsc, RwLock};
use tokio_rustls::TlsAcceptor;
use uuid::Uuid;

#[derive(Clone)]
pub struct GatewayConfig {
    pub bind_addr: SocketAddr,
    pub auth_token: Option<String>,
    pub tls_mode: String,
    pub tls_acceptor: Option<TlsAcceptor>,
}

#[derive(Debug, Clone)]
pub enum BroadcastItem {
    TelemetryJson(String),
    BinaryField(Vec<u8>),
}

struct ConnectedWorker {
    info: WorkerInfo,
    cmd_tx: mpsc::Sender<GatewayCommand>,
}

pub struct GatewayState {
    pub host: String,
    pub port: AtomicUsize,
    pub auth_token: Option<String>,
    pub tls_mode: String,
    pub client_count: AtomicUsize,
    workers: RwLock<HashMap<String, ConnectedWorker>>,
    jobs: RwLock<HashMap<String, ClusterJobRecord>>,
    latest_binary_field: RwLock<Option<Vec<u8>>>,
    broadcast_tx: broadcast::Sender<BroadcastItem>,
}

impl GatewayState {
    pub fn new(host: String, port: u16, auth_token: Option<String>, tls_mode: String) -> Arc<Self> {
        let (broadcast_tx, _) = broadcast::channel(512);
        Arc::new(Self {
            host,
            port: AtomicUsize::new(port as usize),
            auth_token,
            tls_mode,
            client_count: AtomicUsize::new(0),
            workers: RwLock::new(HashMap::new()),
            jobs: RwLock::new(HashMap::new()),
            latest_binary_field: RwLock::new(None),
            broadcast_tx,
        })
    }

    pub fn token_valid(&self, candidate: Option<&str>) -> bool {
        match &self.auth_token {
            None => true,
            Some(expected) => candidate.map(|c| constant_time_eq(c, expected)).unwrap_or(false),
        }
    }

    fn extract_bearer(headers: &HeaderMap) -> Option<&str> {
        let val = headers.get(axum::http::header::AUTHORIZATION)?.to_str().ok()?;
        let mut parts = val.splitn(2, char::is_whitespace);
        let scheme = parts.next()?;
        let token = parts.next()?.trim();
        if scheme.eq_ignore_ascii_case("bearer") && !token.is_empty() {
            Some(token)
        } else {
            None
        }
    }

    pub async fn dispatch_rpc(&self, req: JsonRpcRequest) -> Option<JsonRpcResponse> {
        let req_id = req.id.clone().unwrap_or(Value::Null);
        let is_notification = req.id.is_none();

        let resp = match req.method.as_str() {
            "system.hello" => {
                let workers = self.workers.read().await;
                let jobs = self.jobs.read().await;
                JsonRpcResponse::success(
                    json!({
                        "backend_version": BACKEND_VERSION,
                        "protocol_version": PROTOCOL_VERSION,
                        "engine": "rust_tokio_axum",
                        "tls_mode": self.tls_mode,
                        "workers_connected": workers.len(),
                        "jobs_tracked": jobs.len(),
                        "binary_codecs": ["CFDFLD03", "CFDFLD04"],
                    }),
                    req_id,
                )
            }
            "cluster.workers" => {
                let workers = self.workers.read().await;
                let list: Vec<WorkerInfo> = workers.values().map(|w| w.info.clone()).collect();
                JsonRpcResponse::success(json!({ "workers": list, "count": list.len() }), req_id)
            }
            "cluster.submit" => {
                let job_type = req
                    .params
                    .get("job_type")
                    .and_then(|v| v.as_str())
                    .unwrap_or("cavity_flow")
                    .to_string();
                let preferred_worker = req
                    .params
                    .get("worker_id")
                    .and_then(|v| v.as_str())
                    .map(|s| s.to_string());
                let job_params = req
                    .params
                    .get("params")
                    .cloned()
                    .unwrap_or_else(|| req.params.clone());

                let chosen = {
                    let workers = self.workers.read().await;
                    if let Some(ref wid) = preferred_worker {
                        workers.get(wid).map(|w| (wid.clone(), w.cmd_tx.clone()))
                    } else {
                        workers
                            .values()
                            .min_by_key(|w| w.info.active_jobs)
                            .map(|w| (w.info.worker_id.clone(), w.cmd_tx.clone()))
                    }
                };

                match chosen {
                    None => JsonRpcResponse::error(
                        ERR_NOT_FOUND,
                        "No cluster workers connected",
                        None,
                        req_id,
                    ),
                    Some((wid, cmd_tx)) => {
                        let job_id = format!("job_{}", Uuid::new_v4().simple());
                        let now = now_epoch_ms();
                        let rec = ClusterJobRecord {
                            job_id: job_id.clone(),
                            job_type: job_type.clone(),
                            worker_id: Some(wid.clone()),
                            status: "running".to_string(),
                            progress: 0.0,
                            created_ms: now,
                            updated_ms: now,
                            result: None,
                            error: None,
                            has_binary_field: false,
                            binary_field_bytes: 0,
                        };
                        self.jobs.write().await.insert(job_id.clone(), rec);
                        if let Some(w) = self.workers.write().await.get_mut(&wid) {
                            w.info.active_jobs += 1;
                        }
                        let send_res = cmd_tx
                            .send(GatewayCommand::ExecuteJob {
                                job_id: job_id.clone(),
                                job_type: job_type.clone(),
                                params: job_params,
                            })
                            .await;
                        if let Err(e) = send_res {
                            if let Some(j) = self.jobs.write().await.get_mut(&job_id) {
                                j.status = "failed".to_string();
                                j.error = Some(format!("Worker channel closed: {e}"));
                            }
                            JsonRpcResponse::error(
                                INTERNAL_ERROR,
                                format!("Failed to dispatch job to worker {wid}: {e}"),
                                None,
                                req_id,
                            )
                        } else {
                            JsonRpcResponse::success(
                                json!({
                                    "job_id": job_id,
                                    "worker_id": wid,
                                    "job_type": job_type,
                                    "status": "running",
                                }),
                                req_id,
                            )
                        }
                    }
                }
            }
            "job.status" => {
                let job_id = req.params.get("job_id").and_then(|v| v.as_str());
                match job_id {
                    None => JsonRpcResponse::error(
                        INVALID_PARAMS,
                        "Missing mandatory 'job_id'",
                        None,
                        req_id,
                    ),
                    Some(jid) => match self.jobs.read().await.get(jid) {
                        Some(rec) => JsonRpcResponse::success(
                            serde_json::to_value(rec).unwrap_or(Value::Null),
                            req_id,
                        ),
                        None => JsonRpcResponse::error(
                            ERR_NOT_FOUND,
                            format!("Job '{jid}' not found"),
                            None,
                            req_id,
                        ),
                    },
                }
            }
            "job.list" => {
                let jobs = self.jobs.read().await;
                let list: Vec<ClusterJobRecord> = jobs.values().cloned().collect();
                JsonRpcResponse::success(json!({ "jobs": list, "count": list.len() }), req_id)
            }
            "job.cancel" => {
                let job_id = req.params.get("job_id").and_then(|v| v.as_str());
                match job_id {
                    None => JsonRpcResponse::error(
                        INVALID_PARAMS,
                        "Missing mandatory 'job_id'",
                        None,
                        req_id,
                    ),
                    Some(jid) => {
                        let wid = {
                            let mut jobs = self.jobs.write().await;
                            match jobs.get_mut(jid) {
                                Some(rec) => {
                                    rec.status = "cancelled".to_string();
                                    rec.updated_ms = now_epoch_ms();
                                    rec.worker_id.clone()
                                }
                                None => {
                                    return if is_notification {
                                        None
                                    } else {
                                        Some(JsonRpcResponse::error(
                                            ERR_NOT_FOUND,
                                            format!("Job '{jid}' not found"),
                                            None,
                                            req_id,
                                        ))
                                    };
                                }
                            }
                        };
                        if let Some(w_id) = wid {
                            if let Some(w) = self.workers.read().await.get(&w_id) {
                                let _ = w
                                    .cmd_tx
                                    .send(GatewayCommand::CancelJob {
                                        job_id: jid.to_string(),
                                    })
                                    .await;
                            }
                        }
                        JsonRpcResponse::success(
                            json!({ "job_id": jid, "status": "cancelled", "cancelled": true }),
                            req_id,
                        )
                    }
                }
            }
            "field.latest" => {
                let guard = self.latest_binary_field.read().await;
                match guard.as_ref() {
                    Some(bytes) => JsonRpcResponse::success(
                        json!({ "available": true, "bytes": bytes.len(), "magic": "CFDFLD03" }),
                        req_id,
                    ),
                    None => JsonRpcResponse::success(
                        json!({ "available": false, "bytes": 0 }),
                        req_id,
                    ),
                }
            }
            other => JsonRpcResponse::error(
                METHOD_NOT_FOUND,
                format!("Method '{other}' not found"),
                None,
                req_id,
            ),
        };

        if is_notification {
            None
        } else {
            Some(resp)
        }
    }

    pub fn broadcast_telemetry(&self, event: Value) {
        let notif = json!({
            "jsonrpc": "2.0",
            "method": "telemetry.event",
            "params": event,
        });
        if let Ok(s) = serde_json::to_string(&notif) {
            let _ = self.broadcast_tx.send(BroadcastItem::TelemetryJson(s));
        }
    }
}

pub fn build_router(state: Arc<GatewayState>) -> Router {
    Router::new()
        .route("/health", get(handle_health))
        .route("/capabilities", get(handle_capabilities))
        .route("/workers", get(handle_workers))
        .route("/rpc", post(handle_http_rpc))
        .route("/field/latest", get(handle_latest_field_binary))
        .route("/ws", get(handle_client_ws))
        .route("/", get(handle_root_ws))
        .route("/ws/worker", get(handle_worker_ws))
        .with_state(state)
}

fn check_http_auth(state: &GatewayState, headers: &HeaderMap) -> Result<(), Response> {
    if state.token_valid(GatewayState::extract_bearer(headers)) {
        Ok(())
    } else {
        Err((
            StatusCode::UNAUTHORIZED,
            [(axum::http::header::WWW_AUTHENTICATE, "Bearer")],
            Json(json!({ "error": "Unauthorized: valid Bearer token required" })),
        )
            .into_response())
    }
}

async fn handle_health(State(state): State<Arc<GatewayState>>, headers: HeaderMap) -> Response {
    if let Err(r) = check_http_auth(&state, &headers) {
        return r;
    }
    let workers = state.workers.read().await.len();
    Json(json!({
        "status": "ok",
        "backend_version": BACKEND_VERSION,
        "protocol_version": PROTOCOL_VERSION,
        "engine": "rust_tokio_axum",
        "host": state.host,
        "port": state.port.load(Ordering::Relaxed),
        "clients": state.client_count.load(Ordering::Relaxed),
        "workers": workers,
        "tls_mode": state.tls_mode,
    }))
    .into_response()
}

async fn handle_capabilities(State(state): State<Arc<GatewayState>>, headers: HeaderMap) -> Response {
    if let Err(r) = check_http_auth(&state, &headers) {
        return r;
    }
    let workers: Vec<WorkerInfo> = state.workers.read().await.values().map(|w| w.info.clone()).collect();
    Json(json!({
        "backend_version": BACKEND_VERSION,
        "protocol_version": PROTOCOL_VERSION,
        "engine": "rust_tokio_axum",
        "transports": ["tcp_ndjson", "http", "websocket"],
        "tls_mode": state.tls_mode,
        "binary_codecs": ["CFDFLD03", "CFDFLD04"],
        "cluster_workers": workers,
    }))
    .into_response()
}

async fn handle_workers(State(state): State<Arc<GatewayState>>, headers: HeaderMap) -> Response {
    if let Err(r) = check_http_auth(&state, &headers) {
        return r;
    }
    let workers: Vec<WorkerInfo> = state.workers.read().await.values().map(|w| w.info.clone()).collect();
    Json(json!({ "workers": workers, "count": workers.len() })).into_response()
}

async fn handle_latest_field_binary(
    State(state): State<Arc<GatewayState>>,
    headers: HeaderMap,
) -> Response {
    if let Err(r) = check_http_auth(&state, &headers) {
        return r;
    }
    let guard = state.latest_binary_field.read().await;
    match guard.as_ref() {
        Some(bytes) => (
            StatusCode::OK,
            [(axum::http::header::CONTENT_TYPE, "application/octet-stream")],
            bytes.clone(),
        )
            .into_response(),
        None => (
            StatusCode::NOT_FOUND,
            Json(json!({ "error": "No binary CFDFLD03 field published yet" })),
        )
            .into_response(),
    }
}

async fn handle_http_rpc(
    State(state): State<Arc<GatewayState>>,
    headers: HeaderMap,
    body: String,
) -> Response {
    if let Err(r) = check_http_auth(&state, &headers) {
        return r;
    }
    match parse_jsonrpc_line(&body) {
        Err(err_resp) => Json(err_resp).into_response(),
        Ok(req) => match state.dispatch_rpc(req).await {
            Some(resp) => Json(resp).into_response(),
            None => StatusCode::NO_CONTENT.into_response(),
        },
    }
}

async fn handle_root_ws(
    State(state): State<Arc<GatewayState>>,
    headers: HeaderMap,
    ws: WebSocketUpgrade,
) -> Response {
    if let Err(r) = check_http_auth(&state, &headers) {
        return r;
    }
    ws.on_upgrade(move |socket| run_client_ws(state, socket))
}

async fn handle_client_ws(
    State(state): State<Arc<GatewayState>>,
    headers: HeaderMap,
    ws: WebSocketUpgrade,
) -> Response {
    if let Err(r) = check_http_auth(&state, &headers) {
        return r;
    }
    ws.on_upgrade(move |socket| run_client_ws(state, socket))
}

async fn run_client_ws(state: Arc<GatewayState>, socket: WebSocket) {
    state.client_count.fetch_add(1, Ordering::Relaxed);
    let (mut ws_tx, mut ws_rx) = socket.split();
    let mut bcast_rx = state.broadcast_tx.subscribe();
    let (out_tx, mut out_rx) = mpsc::channel::<Message>(256);

    let send_task = tokio::spawn(async move {
        loop {
            tokio::select! {
                Some(msg) = out_rx.recv() => {
                    if ws_tx.send(msg).await.is_err() { break; }
                }
                Ok(item) = bcast_rx.recv() => {
                    let msg = match item {
                        BroadcastItem::TelemetryJson(s) => Message::Text(s.into()),
                        BroadcastItem::BinaryField(b) => Message::Binary(b.into()),
                    };
                    if ws_tx.send(msg).await.is_err() { break; }
                }
                else => break,
            }
        }
    });

    while let Some(Ok(msg)) = ws_rx.next().await {
        match msg {
            Message::Text(text) => {
                let s = text.as_str().trim();
                if s.is_empty() {
                    continue;
                }
                let resp_opt = match parse_jsonrpc_line(s) {
                    Err(e) => Some(e),
                    Ok(req) => state.dispatch_rpc(req).await,
                };
                if let Some(resp) = resp_opt {
                    if let Ok(raw) = serde_json::to_string(&resp) {
                        if out_tx.send(Message::Text(raw.into())).await.is_err() {
                            break;
                        }
                    }
                }
            }
            Message::Close(_) => break,
            _ => {}
        }
    }

    send_task.abort();
    state.client_count.fetch_sub(1, Ordering::Relaxed);
}

async fn handle_worker_ws(
    State(state): State<Arc<GatewayState>>,
    headers: HeaderMap,
    ws: WebSocketUpgrade,
) -> Response {
    if let Err(r) = check_http_auth(&state, &headers) {
        return r;
    }
    ws.on_upgrade(move |socket| run_worker_ws(state, socket))
}

async fn run_worker_ws(state: Arc<GatewayState>, socket: WebSocket) {
    let (mut ws_tx, mut ws_rx) = socket.split();
    let (cmd_tx, mut cmd_rx) = mpsc::channel::<GatewayCommand>(64);
    let mut registered_id: Option<String> = None;

    let write_task = tokio::spawn(async move {
        while let Some(cmd) = cmd_rx.recv().await {
            if let Ok(s) = serde_json::to_string(&cmd) {
                if ws_tx.send(Message::Text(s.into())).await.is_err() {
                    break;
                }
            }
        }
    });

    while let Some(Ok(msg)) = ws_rx.next().await {
        match msg {
            Message::Text(text) => {
                let parsed: Result<WorkerMessage, _> = serde_json::from_str(text.as_str());
                let Ok(wmsg) = parsed else { continue };
                match wmsg {
                    WorkerMessage::Register {
                        worker_id,
                        hostname,
                        engine,
                        native_solver_loaded,
                        shm_slab_name,
                        cpu_cores,
                    } => {
                        let info = WorkerInfo {
                            worker_id: worker_id.clone(),
                            hostname,
                            engine,
                            native_solver_loaded,
                            shm_slab_name,
                            cpu_cores,
                            status: "ready".to_string(),
                            active_jobs: 0,
                            completed_jobs: 0,
                            last_heartbeat_ms: now_epoch_ms(),
                        };
                        state.workers.write().await.insert(
                            worker_id.clone(),
                            ConnectedWorker {
                                info,
                                cmd_tx: cmd_tx.clone(),
                            },
                        );
                        registered_id = Some(worker_id.clone());
                        state.broadcast_telemetry(json!({
                            "event": "worker.registered",
                            "worker_id": worker_id,
                        }));
                    }
                    WorkerMessage::Heartbeat {
                        worker_id,
                        active_jobs,
                        rss_mb,
                        timestamp_ms,
                    } => {
                        if let Some(w) = state.workers.write().await.get_mut(&worker_id) {
                            w.info.active_jobs = active_jobs;
                            w.info.last_heartbeat_ms = timestamp_ms;
                        }
                        state.broadcast_telemetry(json!({
                            "event": "worker.heartbeat",
                            "worker_id": worker_id,
                            "active_jobs": active_jobs,
                            "rss_mb": rss_mb,
                        }));
                    }
                    WorkerMessage::JobProgress {
                        job_id,
                        worker_id,
                        step,
                        progress,
                        residual,
                        message,
                    } => {
                        if let Some(j) = state.jobs.write().await.get_mut(&job_id) {
                            j.progress = progress;
                            j.updated_ms = now_epoch_ms();
                        }
                        state.broadcast_telemetry(json!({
                            "event": "job.progress",
                            "job_id": job_id,
                            "worker_id": worker_id,
                            "step": step,
                            "progress": progress,
                            "residual": residual,
                            "message": message,
                        }));
                    }
                    WorkerMessage::JobResult {
                        job_id,
                        worker_id,
                        result,
                    } => {
                        let bin_bytes = state.latest_binary_field.read().await.as_ref().map(|b| b.len()).unwrap_or(0);
                        if let Some(j) = state.jobs.write().await.get_mut(&job_id) {
                            j.status = "completed".to_string();
                            j.progress = 1.0;
                            j.updated_ms = now_epoch_ms();
                            j.result = Some(result.clone());
                            j.has_binary_field = bin_bytes > 0;
                            j.binary_field_bytes = bin_bytes;
                        }
                        if let Some(w) = state.workers.write().await.get_mut(&worker_id) {
                            w.info.active_jobs = w.info.active_jobs.saturating_sub(1);
                            w.info.completed_jobs += 1;
                        }
                        state.broadcast_telemetry(json!({
                            "event": "job.completed",
                            "job_id": job_id,
                            "worker_id": worker_id,
                            "result": result,
                        }));
                    }
                    WorkerMessage::JobError {
                        job_id,
                        worker_id,
                        error,
                    } => {
                        if let Some(j) = state.jobs.write().await.get_mut(&job_id) {
                            j.status = "failed".to_string();
                            j.updated_ms = now_epoch_ms();
                            j.error = Some(error.clone());
                        }
                        if let Some(w) = state.workers.write().await.get_mut(&worker_id) {
                            w.info.active_jobs = w.info.active_jobs.saturating_sub(1);
                        }
                        state.broadcast_telemetry(json!({
                            "event": "job.failed",
                            "job_id": job_id,
                            "worker_id": worker_id,
                            "error": error,
                        }));
                    }
                }
            }
            Message::Binary(data) => {
                let vec = data.to_vec();
                *state.latest_binary_field.write().await = Some(vec.clone());
                let _ = state.broadcast_tx.send(BroadcastItem::BinaryField(vec));
            }
            Message::Close(_) => break,
            _ => {}
        }
    }

    if let Some(wid) = registered_id {
        state.workers.write().await.remove(&wid);
    }
    write_task.abort();
}

pub async fn run_gateway(cfg: GatewayConfig) -> Result<(), String> {
    let listener = TcpListener::bind(cfg.bind_addr)
        .await
        .map_err(|e| format!("Failed to bind {}: {e}", cfg.bind_addr))?;
    let local_addr = listener
        .local_addr()
        .map_err(|e| format!("Failed to query local_addr: {e}"))?;
    let state = GatewayState::new(
        local_addr.ip().to_string(),
        local_addr.port(),
        cfg.auth_token,
        cfg.tls_mode,
    );
    let router = build_router(state.clone());

    tracing::info!(
        "cfd-gateway listening on {} (tls_mode={})",
        local_addr,
        state.tls_mode
    );
    println!("READY {}", local_addr);

    loop {
        let (tcp, _peer): (TcpStream, SocketAddr) = match listener.accept().await {
            Ok(v) => v,
            Err(e) => {
                tracing::warn!("accept error: {e}");
                continue;
            }
        };
        let _ = tcp.set_nodelay(true);
        let router_c = router.clone();
        let state_c = state.clone();
        let tls_acc = cfg.tls_acceptor.clone();

        tokio::spawn(async move {
            if let Some(acceptor) = tls_acc {
                match acceptor.accept(tcp).await {
                    Ok(tls_stream) => {
                        handle_multiplexed_stream(tls_stream, router_c, state_c).await;
                    }
                    Err(e) => {
                        tracing::debug!("TLS/mTLS handshake rejected: {e}");
                    }
                }
            } else {
                handle_multiplexed_stream(tcp, router_c, state_c).await;
            }
        });
    }
}
