//! protocol.rs - JSON-RPC 2.0 & Cluster Worker wire protocol matching `backend/ipc/protocol.py`.

use serde::{Deserialize, Serialize};
use serde_json::Value;

pub const PARSE_ERROR: i32 = -32700;
pub const INVALID_REQUEST: i32 = -32600;
pub const METHOD_NOT_FOUND: i32 = -32601;
pub const INVALID_PARAMS: i32 = -32602;
pub const INTERNAL_ERROR: i32 = -32603;

pub const ERR_UNAUTHORIZED: i32 = -32000;
pub const ERR_GEOMETRY: i32 = -32001;
pub const ERR_MESHING: i32 = -32002;
pub const ERR_SOLVER: i32 = -32003;
pub const ERR_SI_DIMENSION: i32 = -32004;
pub const ERR_NOT_FOUND: i32 = -32005;
pub const ERR_CANCELLED: i32 = -32006;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct JsonRpcRequest {
    pub jsonrpc: String,
    pub method: String,
    #[serde(default)]
    pub params: Value,
    #[serde(default)]
    pub id: Option<Value>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct JsonRpcError {
    pub code: i32,
    pub message: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub data: Option<Value>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct JsonRpcResponse {
    pub jsonrpc: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub result: Option<Value>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<JsonRpcError>,
    pub id: Value,
}

impl JsonRpcResponse {
    pub fn success(result: Value, id: Value) -> Self {
        Self {
            jsonrpc: "2.0".to_string(),
            result: Some(result),
            error: None,
            id,
        }
    }

    pub fn error(code: i32, message: impl Into<String>, data: Option<Value>, id: Value) -> Self {
        Self {
            jsonrpc: "2.0".to_string(),
            result: None,
            error: Some(JsonRpcError {
                code,
                message: message.into(),
                data,
            }),
            id,
        }
    }

    pub fn to_ndjson(&self) -> String {
        let mut s = serde_json::to_string(self).unwrap_or_else(|_| {
            r#"{"jsonrpc":"2.0","error":{"code":-32603,"message":"Serialization error"},"id":null}"#
                .to_string()
        });
        s.push('\n');
        s
    }
}

pub fn parse_jsonrpc_line(line: &str) -> Result<JsonRpcRequest, JsonRpcResponse> {
    let trimmed = line.trim();
    let val: Value = serde_json::from_str(trimmed).map_err(|e| {
        JsonRpcResponse::error(PARSE_ERROR, format!("Parse error: {e}"), None, Value::Null)
    })?;
    let obj = val.as_object().ok_or_else(|| {
        JsonRpcResponse::error(
            INVALID_REQUEST,
            "Invalid Request: root must be JSON object",
            None,
            Value::Null,
        )
    })?;
    let req_id = obj.get("id").cloned().unwrap_or(Value::Null);
    if obj.get("jsonrpc").and_then(|v| v.as_str()) != Some("2.0") {
        return Err(JsonRpcResponse::error(
            INVALID_REQUEST,
            "Invalid Request: missing or invalid 'jsonrpc' field ('2.0' required)",
            None,
            req_id,
        ));
    }
    let method = match obj.get("method").and_then(|v| v.as_str()) {
        Some(m) if !m.is_empty() => m.to_string(),
        _ => {
            return Err(JsonRpcResponse::error(
                INVALID_REQUEST,
                "Invalid Request: 'method' must be a non-empty string",
                None,
                req_id,
            ));
        }
    };
    let params = obj
        .get("params")
        .cloned()
        .unwrap_or_else(|| Value::Object(serde_json::Map::new()));
    if !params.is_null() && !params.is_object() && !params.is_array() {
        return Err(JsonRpcResponse::error(
            INVALID_PARAMS,
            "Invalid params: must be object or array",
            None,
            req_id,
        ));
    }
    Ok(JsonRpcRequest {
        jsonrpc: "2.0".to_string(),
        method,
        params,
        id: obj.get("id").cloned(),
    })
}

#[inline]
pub fn constant_time_eq(a: &str, b: &str) -> bool {
    let ab = a.as_bytes();
    let bb = b.as_bytes();
    if ab.len() != bb.len() {
        return false;
    }
    let mut diff = 0u8;
    for (&x, &y) in ab.iter().zip(bb.iter()) {
        diff |= x ^ y;
    }
    diff == 0
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WorkerInfo {
    pub worker_id: String,
    pub hostname: String,
    pub engine: String,
    pub native_solver_loaded: bool,
    pub shm_slab_name: Option<String>,
    pub cpu_cores: usize,
    pub status: String,
    pub active_jobs: usize,
    pub completed_jobs: u64,
    pub last_heartbeat_ms: u64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum WorkerMessage {
    Register {
        worker_id: String,
        hostname: String,
        engine: String,
        native_solver_loaded: bool,
        shm_slab_name: Option<String>,
        cpu_cores: usize,
    },
    Heartbeat {
        worker_id: String,
        active_jobs: usize,
        rss_mb: f64,
        timestamp_ms: u64,
    },
    JobProgress {
        job_id: String,
        worker_id: String,
        step: u64,
        progress: f64,
        residual: f64,
        message: String,
    },
    JobResult {
        job_id: String,
        worker_id: String,
        result: Value,
    },
    JobError {
        job_id: String,
        worker_id: String,
        error: String,
    },
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum GatewayCommand {
    ExecuteJob {
        job_id: String,
        job_type: String,
        params: Value,
    },
    CancelJob {
        job_id: String,
    },
    Ping {
        timestamp_ms: u64,
    },
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ClusterJobRecord {
    pub job_id: String,
    pub job_type: String,
    pub worker_id: Option<String>,
    pub status: String,
    pub progress: f64,
    pub created_ms: u64,
    pub updated_ms: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub result: Option<Value>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
    pub has_binary_field: bool,
    pub binary_field_bytes: usize,
}

pub fn now_epoch_ms() -> u64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_millis() as u64)
        .unwrap_or(0)
}
