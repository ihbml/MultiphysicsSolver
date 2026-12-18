//! End-to-End Python <-> Rust Live IPC & `CFDGEO01` Byte-Parity integration test.
//! Spawns the real `python -m backend.ipc.service`, calls `system.hello`, `schema.get`,
//! and `geometry.import` on `resources/CADTestSamples/TestCAD.stl`, and parses the resulting
//! `CFDGEO01` binary buffer using our Rust zero-copy-validated reader.

use std::time::Duration;

use cfd_cockpit::io::{extract_crease_and_boundary_edges, parse_cfdgeo01};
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
