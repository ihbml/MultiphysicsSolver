//! JSON-RPC 2.0 / NDJSON protocol types matching `backend/ipc/protocol.py` and `service.py`.

use std::collections::BTreeMap;
use std::sync::atomic::{AtomicU64, Ordering};

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize)]
pub struct JsonRpcRequest {
    pub jsonrpc: &'static str,
    pub method: String,
    pub params: serde_json::Value,
    pub id: u64,
}

impl JsonRpcRequest {
    pub fn new(id: u64, method: impl Into<String>, params: serde_json::Value) -> Self {
        Self {
            jsonrpc: "2.0",
            method: method.into(),
            params,
            id,
        }
    }
}

#[derive(Debug, Clone, Deserialize)]
pub struct JsonRpcError {
    pub code: i64,
    pub message: String,
    #[serde(default)]
    pub data: Option<serde_json::Value>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct JsonRpcResponse {
    pub jsonrpc: String,
    #[serde(default)]
    pub result: Option<serde_json::Value>,
    #[serde(default)]
    pub error: Option<JsonRpcError>,
    #[serde(default)]
    pub id: Option<serde_json::Value>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct SystemHelloResult {
    pub backend_version: String,
    #[serde(default)]
    pub schema_version: String,
    pub protocol_version: String,
    pub status: String,
    #[serde(default)]
    pub capabilities: Vec<String>,
    #[serde(default)]
    pub feature_support_matrix: BTreeMap<String, String>,
    #[serde(default)]
    pub supported_formats: Vec<String>,
    #[serde(default)]
    pub si_base_units: Vec<String>,
}

#[derive(Debug, Clone, Deserialize, Default)]
pub struct VisibleIf {
    #[serde(default)]
    pub variant_not_in: Vec<String>,
    #[serde(default)]
    pub variant_in: Vec<String>,
    #[serde(default)]
    pub param_eq: BTreeMap<String, String>,
    #[serde(default)]
    pub param_in: BTreeMap<String, Vec<String>>,
    #[serde(default)]
    pub param_bool_true: Vec<String>,
}

impl VisibleIf {
    pub fn matches_variant(&self, variant: &str) -> bool {
        if !self.variant_in.is_empty() && !self.variant_in.iter().any(|v| v == variant) {
            return false;
        }
        if self.variant_not_in.iter().any(|v| v == variant) {
            return false;
        }
        true
    }

    pub fn matches_all(
        &self,
        variant: &str,
        get_str: impl Fn(&str) -> Option<String>,
        get_bool: impl Fn(&str) -> bool,
    ) -> bool {
        if !self.matches_variant(variant) {
            return false;
        }
        for (key, expected) in &self.param_eq {
            if get_str(key).as_deref() != Some(expected.as_str()) {
                return false;
            }
        }
        for (key, allowed) in &self.param_in {
            if !allowed.is_empty() {
                match get_str(key) {
                    Some(ref val) if allowed.iter().any(|a| a == val) => {}
                    _ => return false,
                }
            }
        }
        for key in &self.param_bool_true {
            if !get_bool(key) {
                return false;
            }
        }
        true
    }
}

#[derive(Debug, Clone, Deserialize)]
pub struct ParameterSchema {
    #[serde(rename = "type")]
    pub param_type: String,
    pub label: String,
    #[serde(default)]
    pub description: String,
    #[serde(default)]
    pub default: serde_json::Value,
    #[serde(default)]
    pub min: Option<f64>,
    #[serde(default)]
    pub max: Option<f64>,
    #[serde(default)]
    pub unit_si: Option<String>,
    #[serde(default)]
    pub display_unit_default: Option<String>,
    #[serde(default)]
    pub options: Vec<String>,
    #[serde(default)]
    pub visible_if: Option<VisibleIf>,
    #[serde(default)]
    pub group: Option<String>,
    #[serde(default)]
    pub tab: Option<String>,
    #[serde(default)]
    pub support_status: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ModuleSchema {
    pub module_id: String,
    pub display_name: String,
    pub ui_category: String,
    #[serde(default)]
    pub description: String,
    #[serde(default)]
    pub variants: Vec<String>,
    #[serde(default)]
    pub default_variant: String,
    #[serde(default)]
    pub requires_modules: Vec<String>,
    #[serde(default)]
    pub parameters: BTreeMap<String, ParameterSchema>,
    #[serde(default)]
    pub support_status: Option<String>,
}

fn deserialize_count_or_seq<'de, D>(deserializer: D) -> Result<usize, D::Error>
where
    D: serde::Deserializer<'de>,
{
    let val = serde_json::Value::deserialize(deserializer)?;
    match val {
        serde_json::Value::Number(n) => Ok(n.as_u64().unwrap_or(0) as usize),
        serde_json::Value::Array(a) => Ok(a.len()),
        _ => Ok(0),
    }
}

#[derive(Debug, Clone, Deserialize)]
pub struct GeometryImportResult {
    pub geometry_id: String,
    pub geometry_revision: u64,
    pub is_watertight: bool,
    pub surface_area_m2: f64,
    pub volume_m3: f64,
    #[serde(default, deserialize_with = "deserialize_count_or_seq")]
    pub open_edge_segments: usize,
    #[serde(default, deserialize_with = "deserialize_count_or_seq")]
    pub non_manifold_edges: usize,
    pub n_vertices: usize,
    pub n_triangles: usize,
    #[serde(default)]
    pub patches: Vec<String>,
    #[serde(default)]
    pub binary_buffer_path: Option<String>,
    #[serde(default)]
    pub binary_buffer_bytes: usize,
}

/// Lock-free monotonic revision clock to invalidate stale patch/mesh selections across async IPC.
#[derive(Debug, Default)]
pub struct RevisionClock {
    geometry_rev: AtomicU64,
    mesh_rev: AtomicU64,
}

impl RevisionClock {
    pub fn bump_geometry(&self) -> u64 {
        self.geometry_rev.fetch_add(1, Ordering::AcqRel) + 1
    }

    pub fn bump_mesh(&self) -> u64 {
        self.mesh_rev.fetch_add(1, Ordering::AcqRel) + 1
    }

    pub fn geometry(&self) -> u64 {
        self.geometry_rev.load(Ordering::Acquire)
    }

    pub fn mesh(&self) -> u64 {
        self.mesh_rev.load(Ordering::Acquire)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn schema_deserialization_and_visible_if() {
        let sample = r#"[
          {
            "module_id": "Viscous",
            "display_name": "Viscous & Turbulence",
            "ui_category": "flow_turbulence",
            "variants": ["Laminar", "k-omega SST"],
            "default_variant": "k-omega SST",
            "requires_modules": [],
            "parameters": {
              "turbulence_intensity": {
                "type": "float",
                "label": "Turbulenzintensitaet I",
                "default": 0.05,
                "min": 0.001,
                "max": 0.5,
                "unit_si": "-",
                "display_unit_default": "%",
                "visible_if": { "variant_not_in": ["Inviscid", "Laminar"] }
              }
            }
          }
        ]"#;

        let modules: Vec<ModuleSchema> = serde_json::from_str(sample).expect("parse schema");
        assert_eq!(modules.len(), 1);
        let p = &modules[0].parameters["turbulence_intensity"];
        let vis = p.visible_if.as_ref().expect("visible_if");
        assert!(!vis.matches_variant("Laminar"));
        assert!(vis.matches_variant("k-omega SST"));
        assert!(p.group.is_none());
        assert!(p.tab.is_none());
    }

    #[test]
    fn visible_if_matches_all_and_metadata_fields() {
        let sample = r#"{
          "type": "float", "label": "Shell Thickness", "default": 0.002,
          "tab": "Shell Conduction", "group": "Thin Wall",
          "visible_if": {
            "variant_not_in": ["Off"],
            "param_eq": { "mode": "coupled" },
            "param_in": { "bc": ["Mixed", "Convective"] },
            "param_bool_true": ["shell_on"]
          }
        }"#;
        let p: ParameterSchema = serde_json::from_str(sample).expect("parse param");
        assert_eq!(p.tab.as_deref(), Some("Shell Conduction"));
        assert_eq!(p.group.as_deref(), Some("Thin Wall"));
        let vis = p.visible_if.as_ref().expect("visible_if");
        let eq = |k: &str| (k == "mode").then(|| "coupled".into());
        let ok = |k: &str| match k { "mode" => Some("coupled".into()), "bc" => Some("Mixed".into()), _ => None };
        let bad_bc = |k: &str| match k { "mode" => Some("coupled".into()), "bc" => Some("Heat Flux".into()), _ => None };
        assert!(vis.matches_all("On", ok, |k| k == "shell_on"));
        assert!(!vis.matches_all("Off", ok, |k| k == "shell_on"));
        assert!(!vis.matches_all("On", bad_bc, |k| k == "shell_on"));
        assert!(!vis.matches_all("On", eq, |k| k == "shell_on"));
        assert!(!vis.matches_all("On", ok, |_| false));
    }
}
