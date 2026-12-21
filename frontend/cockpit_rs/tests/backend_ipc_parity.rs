//! End-to-End Python <-> Rust Live IPC & `CFDGEO01` Byte-Parity integration test.
//! Spawns the real `python -m backend.ipc.service`, calls `system.hello`, `schema.get`,
//! and `geometry.import` on `resources/CADTestSamples/TestCAD.stl`, and parses the resulting
//! `CFDGEO01` binary buffer using our Rust zero-copy-validated reader.

use std::path::{Path, PathBuf};
use std::time::Duration;

use cfd_cockpit::io::{
    extract_crease_and_boundary_edges, parse_cfdfld01, parse_cfdgeo01, parse_cfdmsh02,
    ShmConsumer,
};
use cfd_cockpit::ipc::{IpcClient, IpcEvent};

#[test]
fn live_backend_ipc_hello_schema_and_cfdgeo01_parity() {
    let client = IpcClient::spawn_default().expect("spawn backend.ipc.service");
    let repo_root = client.repo_root().to_path_buf();

    // 1. system.hello
    client.request_hello().expect("send system.hello");
    let hello = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive system.hello response")
    {
        IpcEvent::Hello(h) => h,
        other => panic!("expected Hello, got {other:?}"),
    };
    assert_eq!(hello.status, "ready");
    assert_eq!(hello.protocol_version, "2.0");

    // 2. schema.get -> real backend multiphysics modules (>= 12)
    client.request_schema().expect("send schema.get");
    let schemas = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive schema.get response")
    {
        IpcEvent::SchemaLoaded(s) => s,
        other => panic!("expected SchemaLoaded, got {other:?}"),
    };
    assert!(
        schemas.len() >= 12,
        "expected >= 12 real physics modules from schema.get, got {}",
        schemas.len()
    );
    assert!(schemas.iter().any(|m| m.module_id == "Viscous"));
    assert!(schemas.iter().any(|m| m.module_id == "Energy"));

    // 3. geometry.import -> real Python CFDGEO01 binary buffer -> Rust parser parity
    let stl_path = repo_root
        .join("resources")
        .join("CADTestSamples")
        .join("TestCAD.stl");
    assert!(stl_path.exists(), "missing fixture {:?}", stl_path);

    let out_buf = std::env::temp_dir().join(format!(
        "cfdsolver_parity_test_{}.cfdgeo01",
        std::process::id()
    ));
    let _ = std::fs::remove_file(&out_buf);

    client
        .request_geometry_import(&stl_path, "mm", &out_buf)
        .expect("send geometry.import");

    let import_res = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive geometry.import response")
    {
        IpcEvent::GeometryImported(r) => r,
        other => panic!("expected GeometryImported, got {other:?}"),
    };
    assert!(import_res.n_vertices > 0);
    assert!(import_res.n_triangles > 0);
    let buf_path = import_res
        .binary_buffer_path
        .as_deref()
        .expect("binary_buffer_path must be returned when output_buffer_path is set");

    let bytes = std::fs::read(buf_path).expect("read exported CFDGEO01 bytes");
    assert_eq!(bytes.len(), import_res.binary_buffer_bytes);

    let parsed = parse_cfdgeo01(&bytes).expect("parse real Python CFDGEO01 buffer in Rust");
    assert_eq!(parsed.vertices_f64.len(), import_res.n_vertices);
    assert_eq!(parsed.normals_f32.len(), import_res.n_vertices);
    assert_eq!(parsed.triangles.len(), import_res.n_triangles);
    assert_eq!(parsed.face_group_id.len(), import_res.n_triangles);
    assert!(parsed.audit_json.is_object());

    // Topological edge extraction must succeed cleanly on real imported CAD triangles.
    let edges = extract_crease_and_boundary_edges(&parsed.vertices_f64, &parsed.triangles, 28.0, 1e-6);
    assert!(!edges.is_empty(), "expected extracted edges on TestCAD.stl");

    let _ = std::fs::remove_file(&out_buf);
}

struct TempDirGuard(PathBuf);

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn live_backend_ipc_full_pipeline_mesh_case_and_results() {
    let client = IpcClient::spawn_default().expect("spawn backend.ipc.service");
    let repo_root = client.repo_root().to_path_buf();

    let tmp_root = std::env::temp_dir().join(format!(
        "cfdsolver_e2e_pipeline_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&tmp_root);
    std::fs::create_dir_all(&tmp_root).expect("create temp root");
    let _cleanup = TempDirGuard(tmp_root.clone());

    // 1. materials.list
    client.request_materials_list().expect("send materials.list");
    let materials = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive materials.list")
    {
        IpcEvent::MaterialsLoaded(m) => m,
        other => panic!("expected MaterialsLoaded, got {other:?}"),
    };
    assert!(!materials.is_empty(), "expected non-empty materials list");

    // 2. physics.capabilities
    client
        .request_physics_capabilities()
        .expect("send physics.capabilities");
    let phys_caps = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive physics.capabilities")
    {
        IpcEvent::PhysicsCapabilities(v) => v,
        other => panic!("expected PhysicsCapabilities, got {other:?}"),
    };
    assert!(phys_caps.is_object(), "expected physics capabilities object");

    // 3. optimization.capabilities
    client
        .request_optimization_capabilities()
        .expect("send optimization.capabilities");
    let opt_caps = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive optimization.capabilities")
    {
        IpcEvent::OptimizationCapabilities(c) => c,
        other => panic!("expected OptimizationCapabilities, got {other:?}"),
    };
    assert!(
        !opt_caps.modes.is_empty(),
        "expected non-empty optimization modes"
    );

    // 4. geometry.import (TestCAD.stl)
    let stl_path = repo_root
        .join("resources")
        .join("CADTestSamples")
        .join("TestCAD.stl");
    assert!(stl_path.exists(), "missing fixture {:?}", stl_path);
    let geo_buf = tmp_root.join("geo.cfdgeo01");
    client
        .request_geometry_import(&stl_path, "mm", &geo_buf)
        .expect("send geometry.import");
    let geo = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive geometry.import")
    {
        IpcEvent::GeometryImported(g) => g,
        other => panic!("expected GeometryImported, got {other:?}"),
    };
    assert!(geo.n_triangles > 0);

    // 5. geometry.preview_globe
    client
        .request_geometry_preview_globe(&geo.geometry_id, [10.0, 0.0, 0.0], 1.225, 1.5e-5, 101325.0)
        .expect("send geometry.preview_globe");
    let globe = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive geometry.preview_globe")
    {
        IpcEvent::GlobePreview(g) => g,
        other => panic!("expected GlobePreview, got {other:?}"),
    };
    assert!(globe.n_faces > 0);
    assert!(globe.reynolds_num.is_finite());

    // 6. mesh.generate -> polyMesh + CFDMSH02 byte parity
    let mesh_case_dir = tmp_root.join("mesh_case");
    let mesh_buf = tmp_root.join("quality.cfdmsh02");
    client
        .request_mesh_generate(
            Some(&geo.geometry_id),
            None,
            Some(&mesh_case_dir),
            0.05,
            "internal_fluid",
            Some(&mesh_buf),
        )
        .expect("send mesh.generate");
    let mesh = match client
        .recv_event_timeout(Duration::from_secs(60))
        .expect("receive mesh.generate")
    {
        IpcEvent::MeshGenerated(m) => m,
        other => panic!("expected MeshGenerated, got {other:?}"),
    };
    assert!(mesh.cell_count > 0);
    let msh_path = mesh
        .binary_buffer_path
        .as_deref()
        .expect("binary_buffer_path must be returned for CFDMSH02");
    let msh_bytes = std::fs::read(msh_path).expect("read exported CFDMSH02 bytes");
    assert_eq!(msh_bytes.len(), mesh.binary_buffer_bytes);
    let parsed_msh = parse_cfdmsh02(&msh_bytes).expect("parse real Python CFDMSH02 buffer");
    assert_eq!(parsed_msh.n_cells, mesh.cell_count);
    assert_eq!(parsed_msh.skewness.len(), mesh.cell_count);
    assert_eq!(parsed_msh.non_orthogonality.len(), mesh.cell_count);
    assert_eq!(parsed_msh.volume.len(), mesh.cell_count);
    if let Some(poly_path) = mesh.poly_mesh_path.as_deref() {
        assert!(Path::new(poly_path).exists(), "missing polyMesh dir {poly_path}");
    }

    // 7. case.validate
    let selected_mat = materials
        .iter()
        .find(|m| m.name.eq_ignore_ascii_case("air"))
        .unwrap_or(&materials[0])
        .name
        .clone();
    let active_modules = vec!["Energy".to_string(), "Viscous & Turbulence".to_string()];
    client
        .request_case_validate(&active_modules, std::slice::from_ref(&selected_mat))
        .expect("send case.validate");
    let validation = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive case.validate")
    {
        IpcEvent::CaseValidated(v) => v,
        other => panic!("expected CaseValidated, got {other:?}"),
    };
    assert!(
        validation.is_valid,
        "expected valid case for {selected_mat}, got errors: {:?}",
        validation.errors
    );
    assert!(!validation.selected_solver.is_empty());

    // 8. case.generate
    let case_root = tmp_root.join("generated");
    let patches = serde_json::json!({
        "inlet": "velocity_inlet",
        "outlet": "pressure_outlet",
        "wall": "wall",
    });
    client
        .request_case_generate(
            "e2e_case",
            &case_root,
            &validation.selected_solver,
            1.0,
            1e-4,
            0.05,
            4,
            patches,
        )
        .expect("send case.generate");
    let generated = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive case.generate")
    {
        IpcEvent::CaseGenerated(g) => g,
        other => panic!("expected CaseGenerated, got {other:?}"),
    };
    assert!(!generated.generated_files.is_empty());
    let case_dir = Path::new(&generated.case_dir);
    assert!(case_dir.exists(), "generated case_dir missing: {case_dir:?}");

    // 9. results.list_times
    client
        .request_results_list_times(case_dir)
        .expect("send results.list_times");
    let times = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive results.list_times")
    {
        IpcEvent::ResultsTimes(t) => t,
        other => panic!("expected ResultsTimes, got {other:?}"),
    };
    let zero = times
        .times
        .iter()
        .find(|t| t.name == "0")
        .expect("expected time directory '0'");
    assert!(
        !zero.fields.is_empty(),
        "expected available_fields populated on TimeDirEntry '0'"
    );

    // 10. results.list_fields for "0"
    client
        .request_results_list_fields(case_dir, "0")
        .expect("send results.list_fields");
    let fields = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive results.list_fields")
    {
        IpcEvent::ResultsFields(f) => f,
        other => panic!("expected ResultsFields, got {other:?}"),
    };
    assert!(!fields.fields.is_empty(), "expected fields in time dir '0'");
    assert!(fields
        .fields
        .iter()
        .any(|f| f.name == "U" || f.name == "p" || f.name == "T"));

    // 11. results.load for first available field
    let first_field = &fields.fields[0].name;
    client
        .request_results_load(case_dir, "0", first_field, None)
        .expect("send results.load");
    let loaded = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive results.load")
    {
        IpcEvent::ResultsLoaded(r) => r,
        other => panic!("expected ResultsLoaded, got {other:?}"),
    };
    assert_eq!(loaded.name, *first_field);
    assert_eq!(
        loaded.dimensions.len(),
        7,
        "expected strict 7-element SI dimensions vector"
    );
}

#[test]
fn live_backend_v031_full_magic_contract() {
    let client = IpcClient::spawn_default().expect("spawn backend.ipc.service");
    let repo_root = client.repo_root().to_path_buf();

    let tmp_root = std::env::temp_dir().join(format!(
        "cfdsolver_v031_contract_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&tmp_root);
    std::fs::create_dir_all(&tmp_root).expect("create temp root");
    let _cleanup = TempDirGuard(tmp_root.clone());

    // 1. system.hello -> schema_version 0.3.1 & feature_support_matrix
    client.request_hello().expect("send system.hello");
    let hello = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive system.hello")
    {
        IpcEvent::Hello(h) => h,
        other => panic!("expected Hello, got {other:?}"),
    };
    assert!(hello.schema_version.starts_with("0.3."));
    assert!(!hello.feature_support_matrix.is_empty());
    assert_eq!(
        hello
            .feature_support_matrix
            .get("kOmegaSSTCoeffs")
            .map(String::as_str),
        Some("supported")
    );
    assert_eq!(
        hello
            .feature_support_matrix
            .get("externalWallHeatFluxTemperature")
            .map(String::as_str),
        Some("supported")
    );

    // 2. schema.get -> >= 24 modules, Pro modules present, support_status populated
    client.request_schema().expect("send schema.get");
    let schemas = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive schema.get")
    {
        IpcEvent::SchemaLoaded(s) => s,
        other => panic!("expected SchemaLoaded, got {other:?}"),
    };
    assert!(
        schemas.len() >= 24,
        "expected >= 24 schemas from v0.3.1 backend, got {}",
        schemas.len()
    );
    for required in ["Solidification", "SurfaceMonitors", "Numerics"] {
        assert!(
            schemas.iter().any(|m| m.module_id == required),
            "missing module {required}"
        );
    }
    assert!(schemas.iter().any(|m| {
        m.support_status.is_some()
            || m.parameters.values().any(|p| p.support_status.is_some())
    }));

    // 3. materials.upsert (persist: false keeps repo materials_db clean)
    let alloy_spec = serde_json::json!({
        "name": "M7_Test_Alloy",
        "category": "solid",
        "density": 8200.0,
        "specific_heat": 435.0,
        "thermal_conductivity_tensor": [15.0, 20.0, 45.0],
    });
    client
        .request_materials_upsert(alloy_spec, false)
        .expect("send materials.upsert");
    let upserted = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive materials.upsert")
    {
        IpcEvent::MaterialUpserted(m) => m,
        other => panic!("expected MaterialUpserted, got {other:?}"),
    };
    assert_eq!(upserted.status, "upserted");
    assert!(!upserted.persisted);
    assert_eq!(upserted.material["name"], "M7_Test_Alloy");

    // 4. expressions.validate -> valid & invalid cases
    client
        .request_expressions_validate("10.0 * (1.0 - y * y)", "m/s")
        .expect("send valid expressions.validate");
    let expr_ok = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive valid expressions.validate")
    {
        IpcEvent::ExpressionValidated(e) => e,
        other => panic!("expected ExpressionValidated, got {other:?}"),
    };
    assert!(expr_ok.is_valid, "expected valid expression, got {:?}", expr_ok.errors);
    assert!(!expr_ok.sample_values.is_empty());

    client
        .request_expressions_validate("10.0 * (invalid_syntax +", "m/s")
        .expect("send invalid expressions.validate");
    let expr_bad = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive invalid expressions.validate")
    {
        IpcEvent::ExpressionValidated(e) => e,
        other => panic!("expected ExpressionValidated, got {other:?}"),
    };
    assert!(!expr_bad.is_valid);
    assert!(!expr_bad.errors.is_empty());

    // 5. geometry.import + geometry.patches.update with spatial_rule_dsl
    let stl_path = repo_root
        .join("resources")
        .join("CADTestSamples")
        .join("TestCAD.stl");
    assert!(stl_path.exists(), "missing fixture {:?}", stl_path);
    let geo_buf = tmp_root.join("v031_geo.cfdgeo01");
    client
        .request_geometry_import(&stl_path, "mm", &geo_buf)
        .expect("send geometry.import");
    let geo = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive geometry.import")
    {
        IpcEvent::GeometryImported(g) => g,
        other => panic!("expected GeometryImported, got {other:?}"),
    };

    let patch_rules = serde_json::json!([
        {
            "patch_name": "top_rule",
            "patch_type": "wall",
            "spatial_rule_dsl": "normal.z > 0.2"
        }
    ]);
    client
        .request_geometry_patches_update(&geo.geometry_id, geo.geometry_revision, patch_rules, None)
        .expect("send geometry.patches.update");
    let upd = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive geometry.patches.update")
    {
        IpcEvent::PatchesUpdated(u) => u,
        other => panic!("expected PatchesUpdated, got {other:?}"),
    };
    assert!(upd.errors.is_empty(), "patch DSL errors: {:?}", upd.errors);
    assert!(
        upd.geometry_revision >= 2,
        "expected geometry_revision >= 2, got {}",
        upd.geometry_revision
    );

    // 6. mesh.generate (full v0.3.1 params) + post.insitu_slice
    let mesh_case_dir = tmp_root.join("mesh_case");
    client
        .request_mesh_generate_full(serde_json::json!({
            "geometry_id": geo.geometry_id,
            "case_dir": mesh_case_dir.to_string_lossy(),
            "base_cell_size_m": 0.05,
            "domain_mode": "internal_fluid",
            "inflation": {
                "enabled": true,
                "n_layers": 3,
                "first_layer_thickness_m": 1e-4,
                "growth_ratio": 1.2
            },
            "farfield_padding": {
                "upstream": 2.0,
                "downstream": 4.0,
                "lateral_y": 2.0,
                "lateral_z": 2.0
            },
            "async": false
        }))
        .expect("send mesh.generate full");
    let mesh = match client
        .recv_event_timeout(Duration::from_secs(90))
        .expect("receive mesh.generate full")
    {
        IpcEvent::MeshGenerated(m) => m,
        other => panic!("expected MeshGenerated, got {other:?}"),
    };
    assert!(mesh.cell_count > 0);
    assert!(
        mesh.quality_report
            .as_ref()
            .and_then(|q| q.min_ortho_quality)
            .is_some(),
        "expected quality_report.min_ortho_quality"
    );

    client
        .request_post_insitu_slice(serde_json::json!({
            "mesh_id": mesh.mesh_id,
            "mode": "plane",
            "normal": [0.0, 0.0, 1.0]
        }))
        .expect("send post.insitu_slice");
    let slice = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive post.insitu_slice")
    {
        IpcEvent::InsituSliced(s) => s,
        other => panic!("expected InsituSliced, got {other:?}"),
    };
    assert_eq!(slice.mode, "plane");
    assert!(slice.n_cells_sliced.unwrap_or(0) > 0);
    assert!(!slice.cell_indices.is_empty());

    // 7. case.generate (full v0.3.1 payloads) & inspect emitted OpenFOAM dicts
    client
        .request_case_generate_full(serde_json::json!({
            "case_name": "v031_case",
            "target_dir": tmp_root.to_string_lossy(),
            "solver_name": "chtMultiRegionFoam",
            "active_modules": ["Energy", "Viscous", "Numerics", "OperatingConditions", "SurfaceMonitors"],
            "module_configs": {
                "Viscous": {
                    "variant": "k-omega SST",
                    "parameters": {
                        "tke_inner_prandtl": 1.0 / 0.88,
                        "beta_i_inner": 0.077,
                        "a1": 0.32
                    }
                },
                "Energy": {
                    "variant": "sensibleEnthalpy"
                }
            },
            "numerics": { "urf_p": 0.25 },
            "operating_conditions": { "gravity_y_ms2": -9.81 },
            "surface_monitors": { "monitor_patches": ["hot_wall"], "report_cl_cd_cm": true },
            "patches": [
                { "patch_name": "inlet", "patch_type": "patch", "flow_bc_kind": "velocity_inlet" },
                { "patch_name": "outlet", "patch_type": "patch", "flow_bc_kind": "pressure_outlet" },
                {
                    "patch_name": "hot_wall",
                    "patch_type": "wall",
                    "flow_bc_kind": "no_slip_wall",
                    "thermal_bc_mode": "Mixed",
                    "thermal_params": {
                        "h_conv_w_m2k": 150.0,
                        "t_free_stream_k": 320.0,
                        "ext_emissivity": 0.85,
                        "t_ext_rad_k": 300.0
                    },
                    "shell_conduction": {
                        "enabled": true,
                        "thickness_m": 0.002,
                        "layers": 2,
                        "k_wm_k": 16.2
                    }
                }
            ]
        }))
        .expect("send case.generate full");
    let generated = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive case.generate full")
    {
        IpcEvent::CaseGenerated(g) => g,
        other => panic!("expected CaseGenerated, got {other:?}"),
    };
    let case_dir = Path::new(&generated.case_dir);
    let turb = std::fs::read_to_string(case_dir.join("constant").join("turbulenceProperties"))
        .expect("read turbulenceProperties");
    assert!(turb.contains("kOmegaSSTCoeffs") && turb.contains("0.88"), "turb: {turb}");
    let t_field = std::fs::read_to_string(case_dir.join("0").join("T")).expect("read 0/T");
    assert!(
        t_field.contains("externalWallHeatFluxTemperature")
            && t_field.contains("thicknessLayers (0.001 0.001);"),
        "0/T: {t_field}"
    );
    let gravity = std::fs::read_to_string(case_dir.join("constant").join("g"))
        .expect("read constant/g");
    assert!(gravity.contains("-9.81"), "constant/g: {gravity}");
    let fv_sol = std::fs::read_to_string(case_dir.join("system").join("fvSolution"))
        .expect("read system/fvSolution");
    assert!(fv_sol.contains("p               0.25;"), "fvSolution: {fv_sol}");
    assert!(
        case_dir.join("system").join("surfaceMonitors").is_file(),
        "missing system/surfaceMonitors"
    );

    // 8. solver.start (native_cpp20, async) -> poll jobs.status -> binary results.load CFDFLD01
    client
        .request_solver_start_full(serde_json::json!({
            "case_dir": mesh_case_dir.to_string_lossy(),
            "solver_name": "simpleFoam",
            "solver_mode": "native_cpp20",
            "async": true,
            "write_results": true,
            "solver_config": { "max_iters": 10 }
        }))
        .expect("send solver.start full");
    let sol = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive solver.start full")
    {
        IpcEvent::SolverStarted(s) => s,
        other => panic!("expected SolverStarted, got {other:?}"),
    };
    let job_id = sol.job_id.clone().expect("expected job_id for async solver.start");
    assert!(sol.shm_ring_name.is_some(), "expected shm_ring_name");

    let mut completed = false;
    for _ in 0..600 {
        client.request_jobs_status(&job_id).expect("send jobs.status");
        let st = match client
            .recv_event_timeout(Duration::from_secs(15))
            .expect("receive jobs.status")
        {
            IpcEvent::JobStatus(j) => j,
            other => panic!("expected JobStatus, got {other:?}"),
        };
        if st.status == "completed" {
            completed = true;
            break;
        }
        if st.status == "failed" || st.status == "cancelled" {
            panic!("async solver job {} ended with status {}: {:?}", job_id, st.status, st.error);
        }
        std::thread::sleep(Duration::from_millis(200));
    }
    assert!(completed, "async solver job {job_id} did not complete in time");

    let field_u_path = tmp_root.join("field_u.cfdfld01");
    client
        .request_results_load_binary(&mesh_case_dir, "1", "U", None, &field_u_path)
        .expect("send results.load binary");
    let loaded = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive results.load binary")
    {
        IpcEvent::ResultsLoaded(r) => r,
        other => panic!("expected ResultsLoaded, got {other:?}"),
    };
    assert_eq!(loaded.name, "U");
    assert_eq!(loaded.components, 3);
    assert!(loaded.n_elements > 0);
    assert_eq!(loaded.internal_field.as_array().map(Vec::len), Some(0));
    let bin_path = loaded
        .binary_buffer_path
        .as_deref()
        .expect("binary_buffer_path must be returned");
    let raw_bytes = std::fs::read(bin_path).expect("read CFDFLD01 bytes");
    assert_eq!(raw_bytes.len(), loaded.binary_buffer_bytes);

    let parsed = parse_cfdfld01(&raw_bytes).expect("parse CFDFLD01 buffer");
    assert_eq!(parsed.version, 1);
    assert_eq!(parsed.n_elements, loaded.n_elements);
    assert_eq!(parsed.n_components, 3);
    let mags = parsed.to_scalar_magnitudes();
    assert_eq!(mags.len(), parsed.n_elements);
    assert!(mags.iter().all(|v| v.is_finite()));
}

#[test]
fn live_backend_v032_paket3d_full_m8_contract() {
    let client = IpcClient::spawn_default().expect("spawn backend.ipc.service");
    let repo_root = client.repo_root().to_path_buf();

    let tmp_root = std::env::temp_dir().join(format!(
        "cfdsolver_v032_contract_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&tmp_root);
    std::fs::create_dir_all(&tmp_root).expect("create temp root");
    let _cleanup = TempDirGuard(tmp_root.clone());

    // 1. system.hello -> schema_version 0.3.2 & v0.3.2 capabilities
    client.request_hello().expect("send system.hello");
    let hello = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive system.hello")
    {
        IpcEvent::Hello(h) => h,
        other => panic!("expected Hello, got {other:?}"),
    };
    assert_eq!(hello.schema_version, "0.3.2");
    for cap in [
        "insitu_slice_fields",
        "cfdfld03_live_shm",
        "results_compute_kpis",
        "results_diff_fields",
        "multiphysics_case_mesh",
    ] {
        assert!(
            hello.capabilities.iter().any(|c| c == cap),
            "missing v0.3.2 capability '{cap}' in {:?}",
            hello.capabilities
        );
    }

    // 2. geometry.import + mesh.generate with refinement_zones -> worst_cell_center
    let stl_path = repo_root
        .join("resources")
        .join("CADTestSamples")
        .join("TestCAD.stl");
    assert!(stl_path.exists(), "missing fixture {:?}", stl_path);
    let geo_buf = tmp_root.join("v032_geo.cfdgeo01");
    client
        .request_geometry_import(&stl_path, "mm", &geo_buf)
        .expect("send geometry.import");
    let geo = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive geometry.import")
    {
        IpcEvent::GeometryImported(g) => g,
        other => panic!("expected GeometryImported, got {other:?}"),
    };

    let mesh_case_dir = tmp_root.join("mesh_case");
    client
        .request_mesh_generate_full(serde_json::json!({
            "geometry_id": geo.geometry_id,
            "case_dir": mesh_case_dir.to_string_lossy(),
            "base_cell_size_m": 0.05,
            "domain_mode": "internal_fluid",
            "refinement_zones": [
                { "target_patch": "wall", "level": 1, "radius_m": 0.02 }
            ],
            "async": false
        }))
        .expect("send mesh.generate full");
    let mesh = match client
        .recv_event_timeout(Duration::from_secs(90))
        .expect("receive mesh.generate full")
    {
        IpcEvent::MeshGenerated(m) => m,
        other => panic!("expected MeshGenerated, got {other:?}"),
    };
    assert!(mesh.cell_count > 0);
    assert!(
        mesh.quality_report
            .as_ref()
            .and_then(|q| q.worst_cell_center)
            .is_some(),
        "expected quality_report.worst_cell_center"
    );

    // 3. solver.start (native_cpp20, async, live SHM) -> poll jobs.status -> ShmConsumer -> stop_graceful
    client
        .request_solver_start_full(serde_json::json!({
            "case_dir": mesh_case_dir.to_string_lossy(),
            "solver_name": "simpleFoam",
            "solver_mode": "native_cpp20",
            "async": true,
            "enable_shm": true,
            "shm_publish_every": 2,
            "write_results": true,
            "solver_config": { "max_iters": 4, "enable_energy": true, "dt": 1e-3 }
        }))
        .expect("send solver.start");
    let sol = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive solver.start")
    {
        IpcEvent::SolverStarted(s) => s,
        other => panic!("expected SolverStarted, got {other:?}"),
    };
    let solver_job_id = sol.job_id.clone().expect("expected job_id");
    let ring_name = sol.shm_ring_name.clone().expect("expected shm_ring_name");

    let mut saw_residuals = false;
    let mut completed = false;
    for _ in 0..600 {
        client
            .request_jobs_status(&solver_job_id)
            .expect("send solver jobs.status");
        let st = match client
            .recv_event_timeout(Duration::from_secs(15))
            .expect("receive solver jobs.status")
        {
            IpcEvent::JobStatus(j) => j,
            other => panic!("expected JobStatus, got {other:?}"),
        };
        if st.latest_residuals.is_some() {
            saw_residuals = true;
        }
        if st.status == "completed" {
            completed = true;
            break;
        }
        if st.status == "failed" || st.status == "cancelled" {
            panic!("solver job {solver_job_id} ended with {}: {:?}", st.status, st.error);
        }
        std::thread::sleep(Duration::from_millis(200));
    }
    assert!(completed, "solver job {solver_job_id} did not complete in time");
    assert!(saw_residuals, "expected latest_residuals on solver jobs.status");

    {
        let mut consumer = ShmConsumer::open(&ring_name).expect("open live CFDFLD03 SHM ring");
        let snap = consumer.poll_latest("U").expect("expected live SHM snapshot");
        assert!(snap.residuals.is_some(), "expected residuals in SHM snapshot");
        assert!(!snap.vectors.is_empty(), "expected non-empty U vectors in SHM snapshot");
    }

    client
        .request_solver_stop_graceful(Some(&sol.run_id), Some(&mesh_case_dir))
        .expect("send solver.stop_graceful");
    match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive solver.stop_graceful")
    {
        IpcEvent::SolverAction { method, .. } => assert_eq!(method, "solver.stop_graceful"),
        other => panic!("expected SolverAction, got {other:?}"),
    }

    // 4. post.insitu_slice using case_dir (no mesh_id)
    client
        .request_post_insitu_slice(serde_json::json!({
            "case_dir": mesh_case_dir.to_string_lossy(),
            "time_dir": "1",
            "mode": "line",
            "n_samples": 6,
            "fields": ["p", "T", "U"]
        }))
        .expect("send post.insitu_slice");
    let slice = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive post.insitu_slice")
    {
        IpcEvent::InsituSliced(s) => s,
        other => panic!("expected InsituSliced, got {other:?}"),
    };
    assert_eq!(slice.s_norm.len(), 6);
    for fname in ["p", "T", "U"] {
        assert!(
            slice.field_values.contains_key(fname),
            "missing field '{fname}' in insitu slice field_values"
        );
    }

    // 5. results.compute_kpis
    client
        .request_results_compute_kpis(serde_json::json!({
            "case_dir": mesh_case_dir.to_string_lossy(),
            "time_dir": "1"
        }))
        .expect("send results.compute_kpis");
    let kpis = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive results.compute_kpis")
    {
        IpcEvent::CaseKpis(k) => k,
        other => panic!("expected CaseKpis, got {other:?}"),
    };
    assert!(kpis.cd_counts.is_finite());
    assert!(kpis.tmax_k.is_finite());
    assert!(kpis.u_max_ms.is_finite());

    // 6. results.diff_fields (time "1" vs "1" on field "T") -> exact zeros
    let diff_buf = tmp_root.join("delta_t.cfdfld01");
    client
        .request_results_diff_fields(serde_json::json!({
            "case_dir_a": mesh_case_dir.to_string_lossy(),
            "case_dir_b": mesh_case_dir.to_string_lossy(),
            "time_dir_a": "1",
            "time_dir_b": "1",
            "field_name": "T",
            "output_buffer_path": diff_buf.to_string_lossy()
        }))
        .expect("send results.diff_fields");
    let diff = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive results.diff_fields")
    {
        IpcEvent::DiffFields(d) => d,
        other => panic!("expected DiffFields, got {other:?}"),
    };
    assert_eq!(diff.mapping_mode, "exact");
    let diff_path = diff
        .binary_buffer_path
        .as_deref()
        .expect("expected binary_buffer_path on DiffFieldsResult");
    let diff_bytes = std::fs::read(diff_path).expect("read diff CFDFLD01 bytes");
    let parsed_diff = parse_cfdfld01(&diff_bytes).expect("parse diff CFDFLD01");
    assert_eq!(parsed_diff.n_elements, diff.n_elements);
    assert!(
        parsed_diff.values.iter().all(|v| v.abs() < 1e-6),
        "expected ~0 self-diff deltas for field T"
    );

    // 7. optimization.start (shape_slsqp on mesh_case_dir) -> telemetry.history
    client
        .request_optimization_start(serde_json::json!({
            "mode": "shape_slsqp",
            "case_dir": mesh_case_dir.to_string_lossy(),
            "max_iters": 2
        }))
        .expect("send optimization.start");
    let opt_job = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive optimization.start")
    {
        IpcEvent::JobStatus(j) => j,
        other => panic!("expected JobStatus for optimization.start, got {other:?}"),
    };
    let opt_job_id = opt_job.job_id;
    let mut opt_done = false;
    for _ in 0..600 {
        client
            .request_jobs_status(&opt_job_id)
            .expect("send opt jobs.status");
        let st = match client
            .recv_event_timeout(Duration::from_secs(15))
            .expect("receive opt jobs.status")
        {
            IpcEvent::JobStatus(j) => j,
            other => panic!("expected JobStatus, got {other:?}"),
        };
        if st.status == "completed" {
            opt_done = true;
            break;
        }
        if st.status == "failed" || st.status == "cancelled" {
            panic!("opt job {opt_job_id} ended with {}: {:?}", st.status, st.error);
        }
        std::thread::sleep(Duration::from_millis(200));
    }
    assert!(opt_done, "opt job {opt_job_id} did not complete in time");

    client
        .request_telemetry_history(&opt_job_id, 0)
        .expect("send telemetry.history");
    let hist = match client
        .recv_event_timeout(Duration::from_secs(15))
        .expect("receive telemetry.history")
    {
        IpcEvent::TelemetryHistory(h) => h,
        other => panic!("expected TelemetryHistory, got {other:?}"),
    };
    assert!(hist.total_events >= 1, "expected >= 1 telemetry event");
    assert!(!hist.events.is_empty(), "expected non-empty telemetry events");
    let monitors = &hist.events[0].monitors;
    let obj1 = monitors["objective_1"]
        .as_f64()
        .expect("expected finite f64 monitors.objective_1");
    let obj2 = monitors["objective_2"]
        .as_f64()
        .expect("expected finite f64 monitors.objective_2");
    assert!(obj1.is_finite() && obj2.is_finite());
}

#[test]
fn live_backend_prt_parser_import_bladerev1cfd() {
    let client = IpcClient::spawn_default().expect("spawn backend.ipc.service");
    let prt_path = client
        .repo_root()
        .join("resources")
        .join("CADTestSamples")
        .join("ComplexGeometryExample")
        .join("BladeRev1CFD.prt");
    assert!(prt_path.exists(), "missing sample .prt: {}", prt_path.display());

    let out_buf = std::env::temp_dir().join(format!(
        "cfdsolver_e2e_bladerev1cfd_{}.cfdgeo01",
        std::process::id()
    ));
    let _ = std::fs::remove_file(&out_buf);

    // Deliberately pass "mm" to verify `IpcClient::request_geometry_import` overrides `.prt` -> "m".
    client
        .request_geometry_import(&prt_path, "mm", &out_buf)
        .expect("send geometry.import for .prt");
    let geo_res = match client
        .recv_event_timeout(Duration::from_secs(30))
        .expect("receive geometry.import for .prt")
    {
        IpcEvent::GeometryImported(g) => g,
        other => panic!("expected GeometryImported, got {other:?}"),
    };
    assert!(geo_res.patches.len() >= 18, "expected 18 JT bodies, got {}", geo_res.patches.len());

    let buf_path = geo_res.binary_buffer_path.as_deref().map(Path::new).unwrap_or(&out_buf);
    let bytes = std::fs::read(buf_path).expect("read CFDGEO01 output");
    let parsed = cfd_cockpit::io::parse_cfdgeo01(&bytes).expect("parse CFDGEO01 from .prt");
    assert!(parsed.vertices_f64.len() >= 1800, "unexpected vertex count {}", parsed.vertices_f64.len());
    assert!(parsed.triangles.len() >= 3400, "unexpected triangle count {}", parsed.triangles.len());

    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in &parsed.vertices_f64 {
        for k in 0..3 {
            lo[k] = lo[k].min(v[k]);
            hi[k] = hi[k].max(v[k]);
        }
    }
    let max_span = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(hi[2] - lo[2]);
    assert!(
        (0.08..=0.55).contains(&max_span),
        "expected true SI metre span (0.08..=0.55 m), got {max_span:.6} m (double-scaled by 0.001?)"
    );
    let _ = std::fs::remove_file(&out_buf);
}
