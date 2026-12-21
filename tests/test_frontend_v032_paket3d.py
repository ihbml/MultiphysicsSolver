"""Contract & E2E tests for Frontend Paket 3.D (v0.3.2 / Milestone M8)."""

from __future__ import annotations

import json
from pathlib import Path
import struct
import time
import uuid

import numpy as np
import pytest

from backend.core._case_ext import write_native_results_to_openfoam
from backend.ipc.frontend_v03_handlers import pack_field_binary_f32
from backend.ipc.optimization_ipc import _build_duct_from_params
from backend.ipc.service import IPCService
from backend.meshing.polymesh_io import export_openfoam_polymesh
from backend.native_rust.shm_field_ring import ShmFieldRingReader


def _rpc(svc: IPCService, method: str, params=None, req_id: int = 1):
    payload = {"jsonrpc": "2.0", "method": method, "id": req_id}
    if params is not None:
        payload["params"] = params
    resp = json.loads(svc.handle_request_str(json.dumps(payload)))
    assert "error" not in resp, f"{method} returned error: {resp.get('error')}"
    return resp["result"]


@pytest.fixture
def svc(tmp_path: Path) -> IPCService:
    return IPCService(materials_db_dir=tmp_path / "materials_db")


def _make_duct_case(
    case_dir: Path,
    nx: int = 3,
    ny: int = 3,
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


def test_system_hello_v032_capabilities(svc: IPCService) -> None:
    res = _rpc(svc, "system.hello", {"protocol_version": "2.0"})
    assert res["backend_version"] == "0.2.0"
    assert res["schema_version"] == "0.3.2"
    for cap in (
        "insitu_slice_fields",
        "cfdfld03_live_shm",
        "results_compute_kpis",
        "results_diff_fields",
        "multiphysics_case_mesh",
    ):
        assert cap in res["capabilities"], f"Missing capability {cap}"


def test_post_insitu_slice_case_dir_fields_and_snorm(svc: IPCService, tmp_path: Path) -> None:
    cdir = tmp_path / "slice_case"
    mesh = _make_duct_case(cdir, nx=3, ny=2, nz=2)
    nc = int(mesh.num_cells)
    p_vals = np.linspace(101000.0, 102000.0, nc)
    t_vals = np.linspace(300.0, 400.0, nc)
    u_vals = np.column_stack([np.linspace(1.0, 5.0, nc), np.zeros(nc), np.zeros(nc)])
    write_native_results_to_openfoam(
        cdir, "1", u_vals, p_vals, t_vals, ["inlet", "outlet", "wall"], is_compressible=True
    )

    sl_plane = _rpc(svc, "post.insitu_slice", {
        "case_dir": str(cdir),
        "time_dir": "1",
        "mode": "plane",
        "origin": [0.15, 0.1, 0.05],
        "normal": [0.0, 1.0, 0.0],
        "thickness_m": 0.1,
        "fields": ["p", "T", "U"],
    })
    idx = sl_plane["cell_indices"]
    assert len(idx) > 0
    assert len(sl_plane["points"]) == len(idx)
    assert sl_plane["dimensions"]["p"] == [1, -1, -2, 0, 0, 0, 0]
    assert sl_plane["dimensions"]["T"] == [0, 0, 0, 1, 0, 0, 0]
    assert sl_plane["dimensions"]["U"] == [0, 1, -1, 0, 0, 0, 0]
    np.testing.assert_allclose(sl_plane["field_values"]["p"], p_vals[idx], rtol=1e-5)
    np.testing.assert_allclose(sl_plane["field_values"]["T"], t_vals[idx], rtol=1e-5)
    np.testing.assert_allclose(sl_plane["field_values"]["U"], u_vals[idx], rtol=1e-5)

    sl_line = _rpc(svc, "post.insitu_slice", {
        "case_dir": str(cdir),
        "time_dir": "1",
        "mode": "line",
        "p0": [0.01, 0.05, 0.025],
        "p1": [0.29, 0.05, 0.025],
        "n_samples": 6,
        "fields": ["T"],
    })
    assert sl_line["mode"] == "line"
    assert len(sl_line["s_norm"]) == 6
    assert sl_line["s_norm"][0] == pytest.approx(0.0)
    assert sl_line["s_norm"][-1] == pytest.approx(1.0)
    assert len(sl_line["field_values"]["T"]) == 6


def test_native_cpp20_live_cfdfld03_shm_and_jobs_progress(svc: IPCService, tmp_path: Path) -> None:
    cdir = tmp_path / "shm_native_case"
    mesh = _make_duct_case(cdir, nx=3, ny=2, nz=2)
    nc = int(mesh.num_cells)
    ring_name = f"cfd_test_{uuid.uuid4().hex[:8]}"

    started = _rpc(svc, "solver.start", {
        "case_dir": str(cdir),
        "solver_name": "chtMultiRegionFoam",
        "solver_mode": "native_cpp20",
        "async": True,
        "enable_shm": True,
        "shm_ring_name": ring_name,
        "shm_publish_every": 2,
        "write_results": True,
        "solver_config": {"max_iters": 4, "enable_energy": True, "dt": 1e-3},
    })
    assert started["status"] == "started"
    assert started["shm_ring_name"] == ring_name

    st = {}
    for _ in range(100):
        st = _rpc(svc, "jobs.status", {"job_id": started["job_id"]})
        if st["status"] in ("completed", "failed"):
            break
        time.sleep(0.05)
    assert st["status"] == "completed", f"Job failed: {st}"
    assert st["progress"] == pytest.approx(1.0)
    lr = st["latest_residuals"]
    for k in ("iter", "residual_u", "residual_p", "residual_t", "courant_max"):
        assert k in lr and np.isfinite(float(lr[k]))
    assert started["run_id"] in svc._shm_orchestrators

    with ShmFieldRingReader(ring_name) as reader:
        step, sim_t, meta = reader.list_fields()
        assert step >= 1
        assert sim_t > 0.0
        meta_by_name = {name: (dtype, comps, flen) for name, dtype, comps, flen in meta}
        assert meta_by_name["p"][0] == 0 and meta_by_name["p"][2] == nc
        assert meta_by_name["T"][0] == 0 and meta_by_name["T"][2] == nc
        assert meta_by_name["U"][0] == 0 and meta_by_name["U"][1] == 3 and meta_by_name["U"][2] == nc * 3
        assert meta_by_name["residuals"][0] == 1 and meta_by_name["residuals"][2] == 6
        _, _, fields = reader.read_latest_fields()
        assert fields["p"].dtype == np.float32
        assert fields["T"].dtype == np.float32
        assert fields["U"].dtype == np.float32 and fields["U"].shape == (nc, 3)
        assert fields["residuals"].dtype == np.float64 and fields["residuals"].shape == (6,)

    assert (cdir / "1" / "U").is_file()
    assert (cdir / "1" / "p").is_file()
    assert (cdir / "1" / "T").is_file()

    stopped = _rpc(svc, "solver.stop_graceful", {"run_id": started["run_id"], "case_dir": str(cdir)})
    assert stopped["status"] == "stopping"
    assert started["run_id"] not in svc._shm_orchestrators


def test_multiphysics_cpp20_uses_case_mesh_async_and_write_results(svc: IPCService, tmp_path: Path) -> None:
    cdir = tmp_path / "mp_real_case"
    # 3x3x2 = 18 cells (strictly distinct from the 4x4x2 = 32 demo box fallback)
    _make_duct_case(cdir, nx=3, ny=3, nz=2)
    ring_name = f"cfd_mp_{uuid.uuid4().hex[:8]}"

    started = _rpc(svc, "solver.start", {
        "case_dir": str(cdir),
        "solver_name": "chtMultiRegionFoam",
        "solver_mode": "multiphysics_cpp20",
        "async": True,
        "enable_shm": True,
        "shm_ring_name": ring_name,
        "write_results": True,
        "n_steps": 2,
        "flow_config": {"max_iters": 3, "enable_energy": True, "dt": 1e-3},
    })
    assert started["status"] == "started"

    st = {}
    for _ in range(120):
        st = _rpc(svc, "jobs.status", {"job_id": started["job_id"]})
        if st["status"] in ("completed", "failed"):
            break
        time.sleep(0.05)
    assert st["status"] == "completed", f"Multiphysics job failed: {st}"
    assert st["result"]["n_cells"] == 18
    assert st["result"]["steps_completed"] == 2
    assert "U" in st["result"]["written_fields"]
    assert "p" in st["result"]["written_fields"]
    assert "T" in st["result"]["written_fields"]
    assert (cdir / "1" / "U").is_file()
    assert "latest_residuals" in st
    _rpc(svc, "solver.stop_graceful", {"run_id": started["run_id"]})


def test_results_compute_kpis_and_diff_fields_exact_and_kdtree(svc: IPCService, tmp_path: Path) -> None:
    case_a = tmp_path / "case_a"
    case_b_same = tmp_path / "case_b_same"
    case_b_diff = tmp_path / "case_b_diff"
    mesh_a = _make_duct_case(case_a, nx=2, ny=2, nz=2, lx=0.2, ly=0.2, lz=0.2)
    mesh_b_same = _make_duct_case(case_b_same, nx=2, ny=2, nz=2, lx=0.2, ly=0.2, lz=0.2)
    mesh_b_diff = _make_duct_case(case_b_diff, nx=3, ny=2, nz=2, lx=0.2, ly=0.2, lz=0.2)

    t_a = np.full(mesh_a.num_cells, 300.0)
    t_b_same = t_a + 15.0
    t_b_diff = 300.0 + 100.0 * mesh_b_diff.cell_centres[:, 0]
    u_a = np.tile([10.0, 0.0, 0.0], (mesh_a.num_cells, 1))
    p_a = np.linspace(101400.0, 101200.0, mesh_a.num_cells)

    write_native_results_to_openfoam(case_a, "1", u_a, p_a, t_a, ["inlet", "outlet", "wall"], is_compressible=True)
    write_native_results_to_openfoam(case_b_same, "1", u_a, p_a, t_b_same, ["inlet", "outlet", "wall"], is_compressible=True)
    write_native_results_to_openfoam(case_b_diff, "1", np.tile([10.0, 0.0, 0.0], (mesh_b_diff.num_cells, 1)),
                                     np.full(mesh_b_diff.num_cells, 101300.0), t_b_diff, ["inlet", "outlet", "wall"], is_compressible=True)

    kpis = _rpc(svc, "results.compute_kpis", {
        "case_dir": str(case_a),
        "time_dir": "1",
        "wall_patches": ["wall"],
        "ref_values": {"u_inf": 10.0, "rho_inf": 1.225, "p_inf": 101325.0, "a_ref": 0.05, "l_ref": 0.1},
    })
    for key in (
        "cd_counts", "cl", "dp0_loss_pct", "tmax_k", "tmin_k", "p_mean_pa",
        "u_max_ms", "mass_imbalance_kg_s", "yplus_min", "yplus_mean", "yplus_max",
    ):
        assert key in kpis and np.isfinite(float(kpis[key])), f"Invalid KPI {key}={kpis.get(key)}"
    assert kpis["tmax_k"] == pytest.approx(300.0)
    assert kpis["u_max_ms"] == pytest.approx(10.0)

    out_exact = tmp_path / "delta_T_exact.cfdfld01"
    diff_exact = _rpc(svc, "results.diff_fields", {
        "case_dir_a": str(case_a), "time_dir_a": "1",
        "case_dir_b": str(case_b_same), "time_dir_b": "1",
        "field_name": "T",
        "output_buffer_path": str(out_exact),
    })
    assert diff_exact["mapping_mode"] == "exact"
    assert diff_exact["n_elements"] == mesh_a.num_cells
    assert diff_exact["dimensions"] == [0, 0, 0, 1, 0, 0, 0]
    assert diff_exact["min_delta"] == pytest.approx(15.0)
    assert diff_exact["max_delta"] == pytest.approx(15.0)
    assert diff_exact["binary_buffer_bytes"] == 52 + mesh_a.num_cells * 4
    raw = out_exact.read_bytes()
    magic, ver, n_el, n_comp = struct.unpack_from("<8sIQI", raw, 0)
    assert magic == b"CFDFLD01" and ver == 1 and n_el == mesh_a.num_cells and n_comp == 1
    vals = np.frombuffer(raw, dtype="<f4", offset=52)
    np.testing.assert_allclose(vals, 15.0, atol=1e-5)

    out_kd = tmp_path / "delta_T_kd.cfdfld01"
    diff_kd = _rpc(svc, "results.diff_fields", {
        "case_dir_a": str(case_a), "time_dir_a": "1",
        "case_dir_b": str(case_b_diff), "time_dir_b": "1",
        "field_name": "T",
        "output_buffer_path": str(out_kd),
    })
    assert diff_kd["mapping_mode"] == "nearest_cell_kdtree"
    assert diff_kd["n_elements"] == mesh_a.num_cells
    assert diff_kd["binary_buffer_bytes"] == 52 + mesh_a.num_cells * 4
    assert diff_kd["max_delta"] > diff_kd["min_delta"] >= 0.0


def test_mesh_worst_cell_center_opt_case_dir_and_hygiene(svc: IPCService, tmp_path: Path) -> None:
    mres = _rpc(svc, "mesh.generate", {"base_cell_size_m": 0.05})
    wc = mres["quality_report"]["worst_cell_center"]
    assert isinstance(wc, list) and len(wc) == 3
    assert all(np.isfinite(float(v)) for v in wc)

    cdir = tmp_path / "opt_case"
    _make_duct_case(cdir, nx=3, ny=2, nz=2, lx=0.6, ly=0.3, lz=0.2)
    started = _rpc(svc, "optimization.start", {
        "mode": "shape_slsqp",
        "case_dir": str(cdir),
        "max_iters": 2,
    })
    st = {}
    for _ in range(120):
        st = _rpc(svc, "jobs.status", {"job_id": started["job_id"]})
        if st["status"] in ("completed", "failed"):
            break
        time.sleep(0.05)
    assert st["status"] == "completed", f"Optimization job failed: {st}"
    hist = _rpc(svc, "telemetry.history", {"job_id": started["job_id"]})
    assert hist["total_events"] >= 1
    mon = hist["events"][-1]["monitors"]
    assert "objective_1" in mon and np.isfinite(float(mon["objective_1"]))
    assert "objective_2" in mon and np.isfinite(float(mon["objective_2"]))

    # Hygiene checks
    assert "52 bytes" in (pack_field_binary_f32.__doc__ or "")
    svc_src = Path("backend/ipc/service.py").read_text(encoding="utf-8")
    assert 'ctrl_path.write_text(text, encoding="utf-8")\n                ctrl_path.write_text(text, encoding="utf-8")' not in svc_src
