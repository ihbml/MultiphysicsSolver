//! Typed JSON-RPC 2.0 response payloads for CFDSolver operational IPC endpoints.
//! Mirrors `backend/ipc/service.py`, `backend/ipc/optimization_ipc.py`, and
//! `backend/native_rust/foam_reader.py`.

use serde::Deserialize;

#[derive(Debug, Clone, Deserialize)]
pub struct MaterialSummary {
    pub name: String,
    #[serde(default)]
    pub category: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct GlobePreviewResult {
    pub geometry_id: String,
    pub n_faces: usize,
    #[serde(default)]
    pub cp_surf: Vec<f64>,
    #[serde(default)]
    pub tau_w_surf: Vec<[f64; 3]>,
    pub cl_est: f64,
    pub cd_p_est: f64,
    pub cd_f_est: f64,
    pub reynolds_num: f64,
    #[serde(default)]
    pub elapsed_ms: f64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct PatchesUpdateResult {
    pub geometry_id: String,
    pub geometry_revision: u64,
    #[serde(default)]
    pub errors: Vec<String>,
    #[serde(default)]
    pub binary_buffer_path: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct MeshQualitySummary {
    #[serde(default)]
    pub n_cells: usize,
    #[serde(default)]
    pub n_points: usize,
    #[serde(default)]
    pub n_faces: usize,
    #[serde(default)]
    pub max_skewness: f64,
    #[serde(default)]
    pub max_non_ortho: f64,
    #[serde(default)]
    pub min_volume: f64,
    #[serde(default)]
    pub min_ortho_quality: Option<f64>,
    #[serde(default)]
    pub mean_ortho_quality: Option<f64>,
    #[serde(default)]
    pub worst_cell_center: Option<[f64; 3]>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct MeshGenerateResult {
    pub mesh_id: String,
    pub mesh_revision: u64,
    #[serde(default)]
    pub cell_count: usize,
    #[serde(rename = "polyMesh_path", default)]
    pub poly_mesh_path: Option<String>,
    #[serde(default)]
    pub quality_report: Option<MeshQualitySummary>,
    #[serde(default)]
    pub binary_buffer_path: Option<String>,
    #[serde(default)]
    pub binary_buffer_bytes: usize,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ValidationErrorItem {
    #[serde(default)]
    pub parameter_path: String,
    #[serde(default)]
    pub code: String,
    #[serde(default)]
    pub message: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct CaseValidateResult {
    #[serde(default)]
    pub is_valid: bool,
    #[serde(default)]
    pub selected_solver: String,
    #[serde(default)]
    pub errors: Vec<ValidationErrorItem>,
    #[serde(default)]
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct CaseGenerateResult {
    pub case_dir: String,
    pub solver_name: String,
    #[serde(default)]
    pub generated_files: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct SolverStartResult {
    pub run_id: String,
    pub status: String,
    #[serde(default)]
    pub case_dir: String,
    #[serde(default)]
    pub solver_mode: String,
    #[serde(default)]
    pub iterations: Option<u32>,
    #[serde(default)]
    pub converged: Option<bool>,
    #[serde(default)]
    pub residual_u: Option<f64>,
    #[serde(default)]
    pub residual_p: Option<f64>,
    #[serde(default)]
    pub residual_t: Option<f64>,
    #[serde(default)]
    pub max_continuity_err: Option<f64>,
    #[serde(default)]
    pub job_id: Option<String>,
    #[serde(default)]
    pub shm_ring_name: Option<String>,
    #[serde(default)]
    pub active_modules: Vec<String>,
    #[serde(default)]
    pub written_fields: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct SolverActionResult {
    #[serde(default)]
    pub run_id: Option<String>,
    pub status: String,
    #[serde(default)]
    pub case_dir: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct TimeDirEntry {
    #[serde(alias = "time_dir", alias = "dir_name", default)]
    pub name: String,
    #[serde(alias = "time", default)]
    pub time_value: f64,
    #[serde(alias = "available_fields", default)]
    pub fields: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ResultsTimesResult {
    pub case_dir: String,
    #[serde(default)]
    pub times: Vec<TimeDirEntry>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct FieldMetaEntry {
    pub name: String,
    #[serde(rename = "type", default)]
    pub field_type: String,
    #[serde(default)]
    pub dimensions: Vec<i32>,
    #[serde(default)]
    pub location: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ResultsFieldsResult {
    pub time_dir: String,
    #[serde(default)]
    pub fields: Vec<FieldMetaEntry>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ResultsLoadResult {
    pub name: String,
    #[serde(default)]
    pub dimensions: Vec<i32>,
    #[serde(default)]
    pub is_vector: bool,
    #[serde(default)]
    pub location: String,
    #[serde(default)]
    pub source: String,
    #[serde(default)]
    pub internal_field: serde_json::Value,
    #[serde(default)]
    pub boundary_fields: serde_json::Value,
    #[serde(default)]
    pub binary_buffer_path: Option<String>,
    #[serde(default)]
    pub binary_buffer_bytes: usize,
    #[serde(default)]
    pub n_elements: usize,
    #[serde(default)]
    pub components: usize,
}

#[derive(Debug, Clone, Deserialize)]
pub struct MaterialUpsertResult {
    pub status: String,
    #[serde(default)]
    pub persisted: bool,
    #[serde(default)]
    pub material: serde_json::Value,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ExpressionValidateResult {
    #[serde(default)]
    pub is_valid: bool,
    #[serde(default)]
    pub expression: String,
    #[serde(default)]
    pub target_unit_si: String,
    #[serde(default)]
    pub sample_values: Vec<f64>,
    #[serde(default)]
    pub errors: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct InsituSliceResult {
    #[serde(default)]
    pub mesh_id: String,
    #[serde(default)]
    pub mode: String,
    #[serde(default)]
    pub cell_indices: Vec<usize>,
    #[serde(default)]
    pub points: Vec<[f64; 3]>,
    #[serde(default)]
    pub n_cells_sliced: Option<usize>,
    #[serde(default)]
    pub n_samples: Option<usize>,
    #[serde(default)]
    pub s_norm: Vec<f64>,
    #[serde(default)]
    pub field_values: std::collections::BTreeMap<String, serde_json::Value>,
    #[serde(default)]
    pub dimensions: std::collections::BTreeMap<String, Vec<i32>>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct OptCapabilitiesResult {
    #[serde(default)]
    pub schema_version: String,
    #[serde(default)]
    pub modes: Vec<String>,
    #[serde(default)]
    pub design_mappings: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct LatestResiduals {
    #[serde(default)]
    pub iter: u32,
    #[serde(default)]
    pub residual_u: f64,
    #[serde(default)]
    pub residual_p: f64,
    #[serde(default)]
    pub residual_t: f64,
    #[serde(default)]
    pub courant_max: f64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct JobStatusResult {
    #[serde(default)]
    pub job_id: String,
    #[serde(default)]
    pub status: String,
    #[serde(default)]
    pub progress: Option<f64>,
    #[serde(default)]
    pub error: Option<String>,
    #[serde(default)]
    pub result: Option<serde_json::Value>,
    #[serde(default)]
    pub latest_residuals: Option<LatestResiduals>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct CaseKpisResult {
    #[serde(default)]
    pub case_dir: String,
    #[serde(default)]
    pub time_dir: String,
    #[serde(default)]
    pub cd_counts: f64,
    #[serde(default)]
    pub cl: f64,
    #[serde(default)]
    pub dp0_loss_pct: f64,
    #[serde(default)]
    pub tmax_k: f64,
    #[serde(default)]
    pub tmin_k: f64,
    #[serde(default)]
    pub p_mean_pa: f64,
    #[serde(default)]
    pub u_max_ms: f64,
    #[serde(default)]
    pub mass_imbalance_kg_s: f64,
    #[serde(default)]
    pub yplus_min: f64,
    #[serde(default)]
    pub yplus_mean: f64,
    #[serde(default)]
    pub yplus_max: f64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct DiffFieldsResult {
    #[serde(default)]
    pub field_name: String,
    #[serde(default)]
    pub mapping_mode: String,
    #[serde(default)]
    pub n_elements: usize,
    #[serde(default)]
    pub dimensions: Vec<i32>,
    #[serde(default)]
    pub min_delta: f64,
    #[serde(default)]
    pub max_delta: f64,
    #[serde(default)]
    pub binary_buffer_path: Option<String>,
    #[serde(default)]
    pub binary_buffer_bytes: usize,
}

#[derive(Debug, Clone, Deserialize)]
pub struct TelemetryEventEntry {
    #[serde(default)]
    pub step: u32,
    #[serde(default)]
    pub time: f64,
    #[serde(default)]
    pub monitors: serde_json::Value,
}

#[derive(Debug, Clone, Deserialize)]
pub struct TelemetryHistoryResult {
    #[serde(default)]
    pub job_id: String,
    #[serde(default)]
    pub total_events: usize,
    #[serde(default)]
    pub events: Vec<TelemetryEventEntry>,
}

#[derive(Debug, Clone, Deserialize, Default)]
pub struct SetupExportResult {
    #[serde(default)]
    pub path: String,
    #[serde(default)]
    pub status: String,
    #[serde(default)]
    pub n_modules: usize,
}

#[derive(Debug, Clone, Deserialize, Default)]
pub struct SetupImportResult {
    #[serde(default)]
    pub status: String,
    #[serde(default)]
    pub n_modules: usize,
    #[serde(default)]
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone, Deserialize, Default)]
pub struct ResultsExportIpResult {
    #[serde(default)]
    pub path: String,
    #[serde(default)]
    pub status: String,
    #[serde(default)]
    pub n_cells: usize,
    #[serde(default)]
    pub fields: Vec<String>,
}

#[derive(Debug, Clone, Deserialize, Default)]
pub struct ResultsInterpolateResult {
    #[serde(default)]
    pub status: String,
    #[serde(default)]
    pub n_cells: usize,
    #[serde(default)]
    pub fields: Vec<String>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn time_dir_entry_accepts_foam_reader_and_canonical_keys() {
        // Shape emitted by backend/native_rust/foam_reader.py TimeStepInfo.to_dict()
        let raw_backend = r#"{
            "time": 0.25,
            "time_dir": "0.25",
            "reconstructed": true,
            "available_fields": ["T", "U", "p"]
        }"#;
        let t1: TimeDirEntry = serde_json::from_str(raw_backend).expect("parse backend TimeStepInfo");
        assert_eq!(t1.name, "0.25");
        assert!((t1.time_value - 0.25).abs() < 1e-12);
        assert_eq!(t1.fields, vec!["T", "U", "p"]);

        let raw_alt = r#"{"dir_name": "0", "time": 0.0, "fields": ["p"]}"#;
        let t2: TimeDirEntry = serde_json::from_str(raw_alt).expect("parse dir_name alias");
        assert_eq!(t2.name, "0");
        assert_eq!(t2.fields, vec!["p"]);

        let raw_canon = r#"{"name": "1", "time_value": 1.0, "fields": ["U"]}"#;
        let t3: TimeDirEntry = serde_json::from_str(raw_canon).expect("parse canonical");
        assert_eq!(t3.name, "1");
        assert!((t3.time_value - 1.0).abs() < 1e-12);
        assert_eq!(t3.fields, vec!["U"]);
    }

    #[test]
    fn mesh_validate_solver_and_results_payloads_deserialize() {
        let mesh: MeshGenerateResult = serde_json::from_str(
            r#"{
                "mesh_id": "mesh_abc",
                "mesh_revision": 1,
                "cell_count": 64,
                "polyMesh_path": "/tmp/case/constant/polyMesh",
                "quality_report": {
                    "n_cells": 64, "n_points": 125, "n_faces": 240,
                    "max_skewness": 0.12, "max_non_ortho": 5.0, "min_volume": 1e-6
                },
                "binary_buffer_path": "/tmp/m.cfdmsh02",
                "binary_buffer_bytes": 1700
            }"#,
        )
        .expect("parse MeshGenerateResult");
        assert_eq!(mesh.poly_mesh_path.as_deref(), Some("/tmp/case/constant/polyMesh"));
        assert_eq!(mesh.quality_report.as_ref().map(|q| q.n_cells), Some(64));

        let val: CaseValidateResult = serde_json::from_str(
            r#"{
                "is_valid": false,
                "selected_solver": "chtMultiRegionFoam",
                "errors": [{"parameter_path": "materials.foo", "code": "MATERIAL_NOT_FOUND", "message": "missing"}],
                "warnings": ["check y+"]
            }"#,
        )
        .expect("parse CaseValidateResult");
        assert!(!val.is_valid);
        assert_eq!(val.errors.len(), 1);
        assert_eq!(val.warnings, vec!["check y+"]);

        let solver: SolverStartResult = serde_json::from_str(
            r#"{"run_id": "run_1", "status": "started", "case_dir": "/tmp/c", "solver_mode": "dry_run_registered"}"#,
        )
        .expect("parse SolverStartResult");
        assert_eq!(solver.run_id, "run_1");
        assert!(solver.iterations.is_none());

        let fields: ResultsFieldsResult = serde_json::from_str(
            r#"{"time_dir": "0", "fields": [{"name": "U", "type": "vector", "dimensions": [0,1,-1,0,0,0,0], "location": "cell"}]}"#,
        )
        .expect("parse ResultsFieldsResult");
        assert_eq!(fields.fields[0].field_type, "vector");
        assert_eq!(fields.fields[0].dimensions.len(), 7);

        let loaded: ResultsLoadResult = serde_json::from_str(
            r#"{"name": "p", "dimensions": [1,-1,-2,0,0,0,0], "is_vector": false, "location": "cell", "source": "boundary_field", "internal_field": [101325.0], "boundary_fields": {}}"#,
        )
        .expect("parse ResultsLoadResult");
        assert_eq!(loaded.name, "p");
        assert_eq!(loaded.dimensions.len(), 7);

        let action: SolverActionResult =
            serde_json::from_str(r#"{"status": "write_requested", "case_dir": "/tmp/c"}"#)
                .expect("parse SolverActionResult");
        assert!(action.run_id.is_none());
        assert_eq!(action.status, "write_requested");

        let mats: Vec<MaterialSummary> =
            serde_json::from_str(r#"[{"name": "Air", "category": "gas", "density": 1.204}]"#)
                .expect("parse MaterialSummary");
        assert_eq!(mats[0].name, "Air");
        assert_eq!(mats[0].category, "gas");
    }

    #[test]
    fn v031_protocol_ops_structs_and_fields_deserialize() {
        let mq: MeshQualitySummary = serde_json::from_str(
            r#"{"n_cells": 8, "min_ortho_quality": 0.72, "mean_ortho_quality": 0.91}"#,
        )
        .expect("parse MeshQualitySummary v031");
        assert_eq!(mq.min_ortho_quality, Some(0.72));
        assert_eq!(mq.mean_ortho_quality, Some(0.91));

        let sol: SolverStartResult = serde_json::from_str(
            r#"{"run_id": "run_x", "job_id": "job_1", "status": "completed", "written_fields": ["U", "p"]}"#,
        )
        .expect("parse SolverStartResult v031");
        assert_eq!(sol.job_id.as_deref(), Some("job_1"));
        assert_eq!(sol.written_fields, vec!["U", "p"]);

        let res: ResultsLoadResult = serde_json::from_str(
            r#"{"name": "U", "is_vector": true, "binary_buffer_path": "/tmp/u.cfdfld01", "binary_buffer_bytes": 76, "n_elements": 2, "components": 3}"#,
        )
        .expect("parse ResultsLoadResult v031");
        assert_eq!(res.binary_buffer_path.as_deref(), Some("/tmp/u.cfdfld01"));
        assert_eq!(res.binary_buffer_bytes, 76);
        assert_eq!(res.n_elements, 2);
        assert_eq!(res.components, 3);

        let mat: MaterialUpsertResult = serde_json::from_str(
            r#"{"status": "upserted", "persisted": false, "material": {"name": "AlloyX"}}"#,
        )
        .expect("parse MaterialUpsertResult");
        assert_eq!(mat.status, "upserted");
        assert!(!mat.persisted);
        assert_eq!(mat.material["name"], "AlloyX");

        let expr: ExpressionValidateResult = serde_json::from_str(
            r#"{"is_valid": true, "expression": "10*(1-y*y)", "target_unit_si": "m/s", "sample_values": [10.0, 7.5, 0.0], "errors": []}"#,
        )
        .expect("parse ExpressionValidateResult");
        assert!(expr.is_valid);
        assert_eq!(expr.target_unit_si, "m/s");
        assert_eq!(expr.sample_values.len(), 3);
        assert!(expr.errors.is_empty());

        let sl: InsituSliceResult = serde_json::from_str(
            r#"{"mesh_id": "mesh_1", "mode": "plane", "cell_indices": [0, 3], "points": [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], "n_cells_sliced": 2}"#,
        )
        .expect("parse InsituSliceResult");
        assert_eq!(sl.mesh_id, "mesh_1");
        assert_eq!(sl.mode, "plane");
        assert_eq!(sl.cell_indices, vec![0, 3]);
        assert_eq!(sl.points.len(), 2);
        assert_eq!(sl.n_cells_sliced, Some(2));
        assert!(sl.n_samples.is_none());
    }

    #[test]
    fn v032_protocol_ops_structs_and_fields_deserialize() {
        let mq: MeshQualitySummary = serde_json::from_str(
            r#"{"n_cells": 12, "min_ortho_quality": 0.6, "mean_ortho_quality": 0.85, "worst_cell_center": [0.1, 0.2, 0.3]}"#,
        )
        .expect("parse MeshQualitySummary v032");
        assert_eq!(mq.worst_cell_center, Some([0.1, 0.2, 0.3]));

        let job: JobStatusResult = serde_json::from_str(
            r#"{
                "job_id": "job_42",
                "status": "running",
                "progress": 0.5,
                "latest_residuals": {
                    "iter": 4, "residual_u": 1e-3, "residual_p": 2e-3, "residual_t": 5e-4, "courant_max": 0.31
                }
            }"#,
        )
        .expect("parse JobStatusResult v032");
        let lr = job.latest_residuals.expect("latest_residuals");
        assert_eq!(lr.iter, 4);
        assert!((lr.courant_max - 0.31).abs() < 1e-12);

        let sl: InsituSliceResult = serde_json::from_str(
            r#"{
                "mesh_id": "case::/tmp/c",
                "mode": "line",
                "cell_indices": [0, 1],
                "points": [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
                "n_samples": 2,
                "s_norm": [0.0, 1.0],
                "field_values": {"T": [300.0, 310.0]},
                "dimensions": {"T": [0, 0, 0, 1, 0, 0, 0]}
            }"#,
        )
        .expect("parse InsituSliceResult v032");
        assert_eq!(sl.s_norm, vec![0.0, 1.0]);
        assert!(sl.field_values.contains_key("T"));
        assert_eq!(sl.dimensions["T"], vec![0, 0, 0, 1, 0, 0, 0]);

        let kpis: CaseKpisResult = serde_json::from_str(
            r#"{
                "case_dir": "/tmp/c",
                "time_dir": "1",
                "cd_counts": 245.5,
                "cl": 0.41,
                "dp0_loss_pct": 1.8,
                "tmax_k": 340.0,
                "tmin_k": 298.0,
                "p_mean_pa": 101325.0,
                "u_max_ms": 14.2,
                "mass_imbalance_kg_s": 1e-7,
                "yplus_min": 0.4,
                "yplus_mean": 1.2,
                "yplus_max": 4.8
            }"#,
        )
        .expect("parse CaseKpisResult");
        assert!((kpis.cd_counts - 245.5).abs() < 1e-12);
        assert!((kpis.tmax_k - 340.0).abs() < 1e-12);
        assert!((kpis.yplus_max - 4.8).abs() < 1e-12);

        let diff: DiffFieldsResult = serde_json::from_str(
            r#"{
                "field_name": "T",
                "mapping_mode": "exact",
                "n_elements": 64,
                "dimensions": [0, 0, 0, 1, 0, 0, 0],
                "min_delta": -0.5,
                "max_delta": 1.5,
                "binary_buffer_path": "/tmp/delta_T.cfdfld01",
                "binary_buffer_bytes": 308
            }"#,
        )
        .expect("parse DiffFieldsResult");
        assert_eq!(diff.mapping_mode, "exact");
        assert_eq!(diff.n_elements, 64);
        assert_eq!(diff.binary_buffer_path.as_deref(), Some("/tmp/delta_T.cfdfld01"));
        assert_eq!(diff.binary_buffer_bytes, 308);

        let hist: TelemetryHistoryResult = serde_json::from_str(
            r#"{
                "job_id": "job_opt",
                "total_events": 1,
                "events": [
                    {"step": 1, "time": 1.0, "monitors": {"objective_1": 12.3, "objective_2": -0.1}}
                ]
            }"#,
        )
        .expect("parse TelemetryHistoryResult");
        assert_eq!(hist.job_id, "job_opt");
        assert_eq!(hist.total_events, 1);
        assert_eq!(hist.events[0].step, 1);
        assert_eq!(hist.events[0].monitors["objective_1"].as_f64(), Some(12.3));
        assert_eq!(hist.events[0].monitors["objective_2"].as_f64(), Some(-0.1));
    }
}
