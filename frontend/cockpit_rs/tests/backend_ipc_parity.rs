//! End-to-End Python <-> Rust Live IPC & `CFDGEO01` Byte-Parity integration test.
//! Spawns the real `python -m backend.ipc.service`, calls `system.hello`, `schema.get`,
//! and `geometry.import` on `resources/CADTestSamples/TestCAD.stl`, and parses the resulting
//! `CFDGEO01` binary buffer using our Rust zero-copy-validated reader.

use std::path::{Path, PathBuf};
use std::time::Duration;

use cfd_cockpit::io::{extract_crease_and_boundary_edges, parse_cfdgeo01, parse_cfdmsh02};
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
