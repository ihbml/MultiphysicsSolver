//! Backend IPC session state, mesh/solver configuration, and queued UI actions.

use std::collections::BTreeMap;
use std::path::PathBuf;

use crate::ipc::protocol_ops::{
    CaseValidateResult, FieldMetaEntry, GlobePreviewResult, TimeDirEntry,
};
use crate::ui::display_units::DisplayUnitPrefs;

#[derive(Debug, Clone, PartialEq)]
pub struct RefinementZoneSpec {
    pub target_patch: String,
    pub level: u32,
    pub radius_m: f64,
    pub size_m: Option<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SolverExecMode {
    NativeCpp20,
    MultiphysicsCpp20,
    OpenFoamSubprocess,
    DryRun,
}

impl SolverExecMode {
    pub const ALL: [Self; 4] = [
        Self::NativeCpp20,
        Self::MultiphysicsCpp20,
        Self::OpenFoamSubprocess,
        Self::DryRun,
    ];

    pub fn label(&self) -> &'static str {
        match self {
            Self::NativeCpp20 => "Native C++20",
            Self::MultiphysicsCpp20 => "Multiphysics C++20",
            Self::OpenFoamSubprocess => "OpenFOAM WSL",
            Self::DryRun => "Dry Run",
        }
    }

    pub fn ipc_str(&self) -> &'static str {
        match self {
            Self::NativeCpp20 => "native_cpp20",
            Self::MultiphysicsCpp20 => "multiphysics_cpp20",
            Self::OpenFoamSubprocess => "subprocess",
            Self::DryRun => "dry_run",
        }
    }
}

#[derive(Debug, Clone)]
pub enum BackendAction {
    PreviewGlobe,
    GenerateMesh,
    ValidateCase,
    GenerateCase,
    StartSolver,
    WriteNow,
    StopGraceful,
    AbortSolver,
    OpenCaseDir(PathBuf),
    ListResultsFields(String),
    LoadResultField { time_dir: String, field_name: String },
    StartOptimization,
    PollOptimizationJob,
    CancelOptimizationJob,
    UpsertMaterial { spec: serde_json::Value, persist: bool },
    ValidateExpression { expression: String, target_unit_si: String },
    SyncPatchesToBackend,
    RunInsituSlice { mode: String },
    PollSolverJob,
    SetCompareRun { slot_b: bool, case_dir: PathBuf },
    RunCompareDiff,
    PollOptTelemetry,
    ConnectShm,
    ResetAllDefaults,
    ReconnectBackend,
    CancelActiveJob,
    ExportSet,
    ImportSet,
    ExportIp,
    InterpolateIp,
}

#[derive(Debug, Clone)]
pub struct BackendSessionState {
    pub active_geometry_id: Option<String>,
    pub active_geometry_rev: u64,
    pub active_cad_path: Option<PathBuf>,
    pub active_mesh_id: Option<String>,
    pub active_case_dir: Option<PathBuf>,
    pub active_run_id: Option<String>,
    pub active_solver_job_id: Option<String>,
    pub active_opt_job_id: Option<String>,

    pub schema_version: String,
    pub feature_support_matrix: BTreeMap<String, String>,
    pub capabilities: Vec<String>,
    pub physics_capabilities_loaded: bool,

    pub mesh_base_cell_mm: f64,
    pub mesh_domain_mode: String,
    pub bl_layers: u32,
    pub bl_growth_ratio: f64,
    pub bl_first_layer_um: f64,
    pub min_ortho_quality: Option<f64>,
    pub mean_ortho_quality: Option<f64>,
    pub refinement_zones: Vec<RefinementZoneSpec>,
    pub display_units: DisplayUnitPrefs,

    pub case_name: String,
    pub recommended_solver: String,
    pub mpi_ranks: u32,
    pub end_time: f64,
    pub write_interval: f64,
    pub selected_solver_mode: SolverExecMode,
    pub solver_async_mode: bool,
    pub solver_write_results: bool,
    pub solver_max_iters: u32,

    pub result_times: Vec<TimeDirEntry>,
    pub selected_time_dir: String,
    pub result_fields: Vec<FieldMetaEntry>,
    pub selected_result_field: String,

    pub opt_modes: Vec<String>,
    pub opt_selected_mode: String,
    pub opt_design_mapping: String,
    pub opt_max_iters: u32,
    pub opt_telemetry_cursor: usize,
    pub opt_live_summary: String,
    pub opt_status_summary: String,
    pub shm_connect_requested: bool,

    pub material_editor_open: bool,
    pub last_material_upsert_msg: Option<String>,
    pub last_expression_check: Option<(bool, String)>,
    pub last_insitu_slice_summary: Option<String>,

    pub last_validation: Option<CaseValidateResult>,
    pub last_globe_preview: Option<GlobePreviewResult>,
    pub last_import_failed: bool,

    pub pending_actions: Vec<BackendAction>,
}

impl Default for BackendSessionState {
    fn default() -> Self {
        Self {
            active_geometry_id: None,
            active_geometry_rev: 0,
            active_cad_path: None,
            active_mesh_id: None,
            active_case_dir: None,
            active_run_id: None,
            active_solver_job_id: None,
            active_opt_job_id: None,

            schema_version: String::new(),
            feature_support_matrix: BTreeMap::new(),
            capabilities: Vec::new(),
            physics_capabilities_loaded: false,

            mesh_base_cell_mm: 15.0,
            mesh_domain_mode: "internal_fluid".into(),
            bl_layers: 5,
            bl_growth_ratio: 1.2,
            bl_first_layer_um: 25.0,
            min_ortho_quality: None,
            mean_ortho_quality: None,
            refinement_zones: Vec::new(),
            display_units: DisplayUnitPrefs::default(),

            case_name: "cfd_cockpit_case".into(),
            recommended_solver: "chtMultiRegionFoam".into(),
            mpi_ranks: 8,
            end_time: 1.0,
            write_interval: 0.05,
            selected_solver_mode: SolverExecMode::NativeCpp20,
            solver_async_mode: true,
            solver_write_results: true,
            solver_max_iters: 50,

            result_times: Vec::new(),
            selected_time_dir: String::new(),
            result_fields: Vec::new(),
            selected_result_field: String::new(),

            opt_modes: Vec::new(),
            opt_selected_mode: String::new(),
            opt_design_mapping: "ffd_lattice".into(),
            opt_max_iters: 8,
            opt_telemetry_cursor: 0,
            opt_live_summary: String::new(),
            opt_status_summary: "Idle".into(),
            shm_connect_requested: false,

            material_editor_open: false,
            last_material_upsert_msg: None,
            last_expression_check: None,
            last_insitu_slice_summary: None,

            last_validation: None,
            last_globe_preview: None,
            last_import_failed: false,

            pending_actions: Vec::new(),
        }
    }
}

impl BackendSessionState {
    pub fn reset_mesh_defaults(&mut self) {
        self.mesh_base_cell_mm = 15.0;
        self.mesh_domain_mode = "internal_fluid".into();
        self.bl_layers = 5;
        self.bl_growth_ratio = 1.2;
        self.bl_first_layer_um = 25.0;
        self.refinement_zones.clear();
    }

    pub fn reset_solver_defaults(&mut self) {
        self.case_name = "cfd_cockpit_case".into();
        self.recommended_solver = "chtMultiRegionFoam".into();
        self.mpi_ranks = 8;
        self.end_time = 1.0;
        self.write_interval = 0.05;
        self.selected_solver_mode = SolverExecMode::NativeCpp20;
        self.solver_async_mode = true;
        self.solver_write_results = true;
        self.solver_max_iters = 50;
    }

    pub fn push_action(&mut self, action: BackendAction) {
        self.pending_actions.push(action);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_and_resets_restore_expected_values() {
        let mut s = BackendSessionState::default();
        assert!((s.mesh_base_cell_mm - 15.0).abs() < 1e-12);
        assert_eq!(s.mesh_domain_mode, "internal_fluid");
        assert_eq!(s.bl_layers, 5);
        assert!((s.bl_growth_ratio - 1.2).abs() < 1e-12);
        assert!((s.bl_first_layer_um - 25.0).abs() < 1e-12);
        assert_eq!(s.case_name, "cfd_cockpit_case");
        assert_eq!(s.recommended_solver, "chtMultiRegionFoam");
        assert_eq!(s.mpi_ranks, 8);
        assert!((s.end_time - 1.0).abs() < 1e-12);
        assert!((s.write_interval - 0.05).abs() < 1e-12);
        assert_eq!(s.selected_solver_mode, SolverExecMode::NativeCpp20);
        assert!(s.solver_async_mode);
        assert!(s.solver_write_results);
        assert_eq!(s.solver_max_iters, 50);
        assert!(s.schema_version.is_empty());
        assert!(s.feature_support_matrix.is_empty());
        assert!(s.active_solver_job_id.is_none());
        assert!(s.min_ortho_quality.is_none());
        assert!(s.mean_ortho_quality.is_none());
        assert!(!s.material_editor_open);
        assert!(s.last_material_upsert_msg.is_none());
        assert!(s.last_expression_check.is_none());
        assert!(s.last_insitu_slice_summary.is_none());
        assert!(s.refinement_zones.is_empty());
        assert_eq!(s.display_units, DisplayUnitPrefs::default());
        assert_eq!(s.opt_design_mapping, "ffd_lattice");
        assert_eq!(s.opt_max_iters, 8);
        assert_eq!(s.opt_telemetry_cursor, 0);
        assert!(s.opt_live_summary.is_empty());
        assert!(!s.shm_connect_requested);
        assert_eq!(s.selected_solver_mode.ipc_str(), "native_cpp20");
        assert_eq!(SolverExecMode::MultiphysicsCpp20.ipc_str(), "multiphysics_cpp20");
        assert_eq!(SolverExecMode::OpenFoamSubprocess.ipc_str(), "subprocess");
        assert_eq!(SolverExecMode::DryRun.ipc_str(), "dry_run");

        s.mesh_base_cell_mm = 3.5;
        s.mesh_domain_mode = "external_aero".into();
        s.bl_layers = 14;
        s.bl_growth_ratio = 1.15;
        s.bl_first_layer_um = 10.0;
        s.refinement_zones.push(RefinementZoneSpec {
            target_patch: "blade_wall".into(),
            level: 3,
            radius_m: 0.02,
            size_m: Some(0.001),
        });
        s.reset_mesh_defaults();
        assert!(s.refinement_zones.is_empty());
        assert!((s.mesh_base_cell_mm - 15.0).abs() < 1e-12);
        assert_eq!(s.mesh_domain_mode, "internal_fluid");
        assert_eq!(s.bl_layers, 5);
        assert!((s.bl_growth_ratio - 1.2).abs() < 1e-12);
        assert!((s.bl_first_layer_um - 25.0).abs() < 1e-12);

        s.case_name = "custom_case".into();
        s.recommended_solver = "simpleFoam".into();
        s.mpi_ranks = 32;
        s.end_time = 10.0;
        s.write_interval = 0.5;
        s.selected_solver_mode = SolverExecMode::OpenFoamSubprocess;
        s.solver_async_mode = false;
        s.solver_write_results = false;
        s.solver_max_iters = 250;
        s.reset_solver_defaults();
        assert_eq!(s.case_name, "cfd_cockpit_case");
        assert_eq!(s.recommended_solver, "chtMultiRegionFoam");
        assert_eq!(s.mpi_ranks, 8);
        assert!((s.end_time - 1.0).abs() < 1e-12);
        assert!((s.write_interval - 0.05).abs() < 1e-12);
        assert_eq!(s.selected_solver_mode, SolverExecMode::NativeCpp20);
        assert!(s.solver_async_mode);
        assert!(s.solver_write_results);
        assert_eq!(s.solver_max_iters, 50);

        s.push_action(BackendAction::ValidateCase);
        assert_eq!(s.pending_actions.len(), 1);
    }
}
