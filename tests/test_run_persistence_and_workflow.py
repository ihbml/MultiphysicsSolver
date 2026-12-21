"""Tests for Fluent-inspired persistence, rolling autosave, .set setup, and .ip warm-start."""

from __future__ import annotations

import json
from pathlib import Path
import uuid

import numpy as np
import pytest

from backend.core._case_ext import write_native_results_to_openfoam
from backend.ipc.async_checkpoint import (
    AsyncCheckpointWriter,
    list_checkpoints,
    read_checkpoint_snapshot,
)
from backend.ipc.optimization_ipc import _build_duct_from_params
from backend.ipc.run_persistence import (
    MonitorConvergenceTracker,
    read_monitors_csv,
    read_residuals_csv,
)
from backend.ipc.service import IPCService
from backend.meshing.polymesh_io import export_openfoam_polymesh


def _rpc(svc: IPCService, method: str, params=None, req_id: int = 1):
    payload = {"jsonrpc": "2.0", "method": method, "id": req_id}
    if params is not None:
        payload["params"] = params
    resp = json.loads(svc.handle_request_str(json.dumps(payload)))
    assert "error" not in resp, f"{method} returned error: {resp.get('error')}"
    return resp["result"]


def _make_duct_case(
    case_dir: Path,
    nx: int = 3,
    ny: int = 2,
    nz: int = 2,
    lx: float = 0.3,
    ly: float = 0.2,
    lz: float = 0.1,
):
    mesh, _patches = _build_duct_from_params(
        {"nx": nx, "ny": ny, "nz": nz, "lx": lx, "ly": ly, "lz": lz}
    )
    export_openfoam_polymesh(mesh, case_dir=case_dir)
    (case_dir / "system").mkdir(parents=True, exist_ok=True)
    return mesh


@pytest.fixture
def svc(tmp_path: Path) -> IPCService:
    return IPCService(materials_db_dir=tmp_path / "materials_db")


def test_system_hello_persistence_capabilities(svc: IPCService) -> None:
    res = _rpc(svc, "system.hello", {"protocol_version": "2.0"})
    assert res["schema_version"] == "0.3.2"
    for cap in (
        "persistent_run_logs",
        "autosave_retention",
        "setup_export_import",
        "ip_kdtree_warmstart",
    ):
        assert cap in res["capabilities"], f"Missing capability {cap}"


def test_async_checkpoint_retain_last_k_rotation(tmp_path: Path) -> None:
    cdir = tmp_path / "ckpts"
    with AsyncCheckpointWriter(cdir, max_queue_size=8, backpressure="block", retain_last_k=2) as w:
        for step in range(1, 6):
            w.submit(step, step * 0.01, {"p": np.full(8, float(step), dtype=np.float32)})
        assert w.flush(timeout=10.0)
        metrics = w.get_metrics()
    assert metrics.written_count == 5
    on_disk = sorted(p.name for p in cdir.glob("checkpoint_step_*.mphys"))
    assert on_disk == ["checkpoint_step_00000004.mphys", "checkpoint_step_00000005.mphys"]
    entries = list_checkpoints(cdir)
    assert len(entries) == 2
    assert [e["step_index"] for e in entries] == [4, 5]
    snap = read_checkpoint_snapshot(cdir / entries[-1]["filename"])
    np.testing.assert_allclose(snap["fields"]["p"], 5.0)


def test_monitor_convergence_tracker_sliding_window() -> None:
    tr = MonitorConvergenceTracker(window=3, rel_tol=1e-3, monitor_names=["p_mean_pa", "u_max_ms"])
    assert not tr.update({"p_mean_pa": 100.0, "u_max_ms": 10.0})
    assert not tr.update({"p_mean_pa": 100.05, "u_max_ms": 10.002})
    assert tr.update({"p_mean_pa": 100.02, "u_max_ms": 10.001})
    assert not tr.update({"p_mean_pa": 105.0, "u_max_ms": 10.001})


def test_setup_export_import_toml_roundtrip_and_overrides(svc: IPCService, tmp_path: Path) -> None:
    setup_file = tmp_path / "template.set.toml"
    exp = _rpc(svc, "setup.export", {
        "solver": "chtMultiRegionFoam",
        "domain_mode": "internal_fluid",
        "output_path": str(setup_file),
        "active_modules": ["Energy", "Viscous"],
        "module_configs": {
            "Viscous": {"variant": "k-omega SST", "parameters": {"a1": 0.31, "beta_i_inner": 0.075}},
            "Energy": {"variant": "sensibleInternalEnergy", "parameters": {"buoyancy_enabled": True}},
        },
        "numerics": {"urf_p": 0.3, "urf_u": 0.7},
        "input_parameters": {"u_inlet": 12.0},
        "output_parameters": ["cd_counts", "tmax_k"],
    })
    assert setup_file.is_file()
    assert len(exp["setup_hash"]) == 64

    # Deterministic hash check on identical export
    exp2 = _rpc(svc, "setup.export", {
        "solver": "chtMultiRegionFoam",
        "domain_mode": "internal_fluid",
        "active_modules": ["Energy", "Viscous"],
        "module_configs": {
            "Viscous": {"variant": "k-omega SST", "parameters": {"a1": 0.31, "beta_i_inner": 0.075}},
            "Energy": {"variant": "sensibleInternalEnergy", "parameters": {"buoyancy_enabled": True}},
        },
        "numerics": {"urf_p": 0.3, "urf_u": 0.7},
        "input_parameters": {"u_inlet": 12.0},
        "output_parameters": ["cd_counts", "tmax_k"],
    })
    assert exp2["setup_hash"] == exp["setup_hash"]

    # Import into fresh IPCService with dotted + direct overrides
    svc2 = IPCService(materials_db_dir=tmp_path / "materials_db_2")
    imp = _rpc(svc2, "setup.import", {
        "setup_path": str(setup_file),
        "parameter_overrides": {
            "u_inlet": 20.0,
            "numerics.urf_p": 0.25,
            "module_configs.Viscous.parameters.a1": 0.35,
        },
    })
    assert imp["errors"] == []
    assert imp["setup_hash"] != exp["setup_hash"]
    assert imp["setup"]["input_parameters"]["u_inlet"] == pytest.approx(20.0)
    assert imp["setup"]["numerics"]["urf_p"] == pytest.approx(0.25)
    assert svc2.module_registry.get_module("Viscous").config.parameters["a1"] == pytest.approx(0.35)


def test_ip_export_interpolate_exact_idw_nearest(svc: IPCService, tmp_path: Path) -> None:
    src_dir = tmp_path / "ip_src"
    tgt_same = tmp_path / "ip_tgt_same"
    tgt_fine = tmp_path / "ip_tgt_fine"
    m_src = _make_duct_case(src_dir, nx=6, ny=2, nz=2, lx=0.6, ly=0.2, lz=0.1)
    _make_duct_case(tgt_same, nx=6, ny=2, nz=2, lx=0.6, ly=0.2, lz=0.1)
    m_fine = _make_duct_case(tgt_fine, nx=8, ny=2, nz=2, lx=0.6, ly=0.2, lz=0.1)

    cc_src = np.asarray(m_src.cell_centres, dtype=np.float64)
    t_src = 300.0 + 500.0 * cc_src[:, 0]
    p_src = np.full(m_src.num_cells, 101325.0)
    u_src = np.column_stack([2.0 + 10.0 * cc_src[:, 0], np.zeros(m_src.num_cells), np.zeros(m_src.num_cells)])
    write_native_results_to_openfoam(src_dir, "1", u_src, p_src, t_src, ["inlet", "outlet", "wall"], is_compressible=True)

    ip_path = tmp_path / "dp0.ip.npz"
    exp = _rpc(svc, "results.export_ip", {
        "case_dir": str(src_dir),
        "time_dir": "1",
        "fields": ["U", "p", "T"],
        "output_path": str(ip_path),
    })
    assert ip_path.is_file()
    assert exp["n_cells"] == m_src.num_cells
    assert sorted(exp["fields"]) == ["T", "U", "p"]

    # Exact mapping
    r_exact = _rpc(svc, "results.interpolate_fields", {
        "ip_path": str(ip_path),
        "target_case_dir": str(tgt_same),
        "target_time_dir": "0",
    })
    assert r_exact["mapping_mode"] == "exact"
    assert r_exact["mean_nn_distance_m"] == pytest.approx(0.0)
    assert (tgt_same / "0" / "T").is_file()

    # IDW interpolation on different resolution mesh for linear T(x) = 300 + 500 * x
    r_idw = _rpc(svc, "results.interpolate_fields", {
        "ip_path": str(ip_path),
        "target_case_dir": str(tgt_fine),
        "target_time_dir": "0",
        "method": "idw",
        "k_neighbors": 4,
    })
    assert r_idw["mapping_mode"] == "kdtree_idw"
    assert r_idw["n_target_cells"] == m_fine.num_cells
    loaded_t = _rpc(svc, "results.load", {"case_dir": str(tgt_fine), "time_dir": "0", "field_name": "T"})
    t_expected = 300.0 + 500.0 * np.asarray(m_fine.cell_centres, dtype=np.float64)[:, 0]
    np.testing.assert_allclose(loaded_t["internal_field"], t_expected, atol=20.0)

    # Nearest mapping
    r_nn = _rpc(svc, "results.interpolate_fields", {
        "ip_path": str(ip_path),
        "target_case_dir": str(tgt_fine),
        "target_time_dir": "0.1",
        "method": "nearest",
    })
    assert r_nn["mapping_mode"] == "kdtree_nearest"

    return


def test_solver_start_logs_rolling_autosave_and_ip_warmstart(svc: IPCService, tmp_path: Path) -> None:
    src_dir = tmp_path / "ws_src"
    run_dir = tmp_path / "ws_run"
    m_src = _make_duct_case(src_dir, nx=2, ny=2, nz=2, lx=0.3, ly=0.2, lz=0.1)
    _make_duct_case(run_dir, nx=3, ny=2, nz=2, lx=0.3, ly=0.2, lz=0.1)
    write_native_results_to_openfoam(
        src_dir, "1",
        np.tile([0.2, 0.0, 0.0], (m_src.num_cells, 1)),
        np.full(m_src.num_cells, 10.0),
        np.full(m_src.num_cells, 320.0),
        ["inlet", "outlet", "wall"],
        is_compressible=True,
    )
    ip_path = tmp_path / "ws.ip.npz"
    _rpc(svc, "results.export_ip", {"case_dir": str(src_dir), "time_dir": "1", "output_path": str(ip_path)})

    ring_name = f"cfd_wf_{uuid.uuid4().hex[:8]}"
    res = _rpc(svc, "solver.start", {
        "case_dir": str(run_dir),
        "solver_name": "chtMultiRegionFoam",
        "solver_mode": "native_cpp20",
        "enable_shm": True,
        "shm_ring_name": ring_name,
        "shm_publish_every": 2,
        "enable_run_logs": True,
        "autosave_every": 2,
        "retain_last_k": 2,
        "warmstart_ip_path": str(ip_path),
        "warmstart_method": "idw",
        "solver_config": {"max_iters": 6, "enable_energy": True, "dt": 1e-3},
    })
    assert res["status"] == "completed"
    assert res["warmstart_mapping_mode"] == "kdtree_idw"
    assert Path(res["log_files"]["run_log"]).is_file()
    assert Path(res["log_files"]["residuals_csv"]).is_file()
    assert Path(res["log_files"]["monitors_csv"]).is_file()

    res_rows = read_residuals_csv(run_dir)
    mon_rows = read_monitors_csv(run_dir)
    assert len(res_rows) >= 1 and "res_u" in res_rows[0]
    assert len(mon_rows) >= 1 and "p_mean_pa" in mon_rows[0]

    ckpts = sorted((run_dir / "checkpoints").glob("checkpoint_step_*.mphys"))
    assert 1 <= len(ckpts) <= 2
    assert len(list_checkpoints(run_dir / "checkpoints")) == len(ckpts)
    _rpc(svc, "solver.stop_graceful", {"run_id": res["run_id"]})

    # Verify monitor early-stop triggers cleanly when window is reached
    res_stop = _rpc(svc, "solver.start", {
        "case_dir": str(run_dir),
        "solver_name": "simpleFoam",
        "solver_mode": "native_cpp20",
        "enable_shm": False,
        "shm_publish_every": 1,
        "enable_run_logs": True,
        "monitor_stop_window": 2,
        "monitor_stop_tol": 100.0,
        "solver_config": {"max_iters": 10, "enable_energy": False, "dt": 1e-3},
    })
    assert res_stop["converged_by_monitor"] is True
    assert res_stop["iterations"] < 10
