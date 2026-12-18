"""Phase 5H verification suite: Zero-Copy C++20 ONNX Runtime ML-Bridge
(AIxeleratorService), 5 pipeline performance optimizations, and Frontend IPC
contract fixes.
"""

from __future__ import annotations

import os
import time
from pathlib import Path

import numpy as np
import pytest

from backend.core.case_generator import CaseGenerator
from backend.geometry.differentiable_cad import CadComputationDAG
from backend.geometry.models import SurfaceMesh
from backend.ipc.binary_buffers import (
    pack_geometry_buffer,
    unpack_geometry_buffer,
    unpack_mesh_quality_buffer,
)
from backend.ipc.service import IPCService
from backend.meshing._sdf_bvh import TriangleAABBTree, compute_angle_weighted_pseudonormals
from backend.meshing._sdf_cad import CADMeshSDF
from backend.physics_modules.registry import ModuleRegistry
from backend.solver.ml_bridge import (
    MlSurrogateEvaluator,
    MlWarmStartHook,
    OnnxZeroCopySession,
    get_ml_runtime_info,
    verify_ml_poisson_precond,
    verify_spmd_aixelerator,
)
from backend.solver.onnx_mini_builder import write_linear_onnx_model, write_mlp_onnx_model


def _make_unit_cube_surface_mesh() -> SurfaceMesh:
    verts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ],
        dtype=np.float64,
    )
    faces = np.array(
        [
            [0, 2, 1], [0, 3, 2],  # -z
            [4, 5, 6], [4, 6, 7],  # +z
            [0, 1, 5], [0, 5, 4],  # -y
            [2, 3, 7], [2, 7, 6],  # +y
            [0, 4, 7], [0, 7, 3],  # -x
            [1, 2, 6], [1, 6, 5],  # +x
        ],
        dtype=np.int32,
    )
    return SurfaceMesh(
        vertices=verts,
        faces=faces,
        patches={
            "inlet": np.array([8, 9], dtype=np.int32),
            "outlet": np.array([10, 11], dtype=np.int32),
            "wall": np.array([0, 1, 2, 3, 4, 5, 6, 7], dtype=np.int32),
        },
    )


def test_ort_runtime_loaded_and_version():
    info = get_ml_runtime_info()
    assert info.has_ort_header is True
    assert info.ort_dll_loaded is True
    assert info.ort_api_version >= 17


def test_zero_copy_f32_and_f64_mlp_parity_and_latency(tmp_path: Path):
    rng = np.random.default_rng(42)
    w0 = rng.normal(0.0, 0.4, size=(6, 16)).astype(np.float32)
    b0 = rng.normal(0.0, 0.1, size=(16,)).astype(np.float32)
    w1 = rng.normal(0.0, 0.4, size=(16, 4)).astype(np.float32)
    b1 = rng.normal(0.0, 0.1, size=(4,)).astype(np.float32)

    model_path = write_mlp_onnx_model(tmp_path / "transolver_mock.onnx", [(w0, b0), (w1, b1)])

    x32 = rng.normal(0.0, 1.0, size=(2048, 6)).astype(np.float32)
    expected = np.maximum(x32 @ w0 + b0, 0.0) @ w1 + b1

    with OnnxZeroCopySession(model_path, intra_threads=1) as sess:
        # Warm-up call
        y_warm, rep_warm = sess.infer_f32(x32, n_out_cols=4)
        assert rep_warm.zero_copy_in is True
        assert rep_warm.zero_copy_out is True

        # Caller-owned pre-allocated output buffer (true zero-copy in & out)
        out_buf = np.empty((2048, 4), dtype=np.float32)
        y32, rep32 = sess.infer_f32(x32, n_out_cols=4, out=out_buf)
        assert y32 is out_buf
        assert rep32.zero_copy_in is True
        assert rep32.zero_copy_out is True
        assert rep32.infer_ms < 2.0, f"Expected < 2.0 ms ORT latency, got {rep32.infer_ms:.3f} ms"
        max_err_32 = float(np.max(np.abs(y32 - expected)))
        assert max_err_32 < 1e-5, f"FP32 parity error too large: {max_err_32}"

        # FP64 FVM bridge via reusable 64-B aligned FP32 workspace
        x64 = x32.astype(np.float64)
        y64, rep64 = sess.infer_f64(x64, n_out_cols=4)
        assert rep64.zero_copy_in is True
        assert rep64.zero_copy_out is True
        max_err_64 = float(np.max(np.abs(y64 - expected.astype(np.float64))))
        assert max_err_64 < 1e-5

        # TransolverRANS warm-start hook & GLOBE surrogate hook
        ws_hook = MlWarmStartHook(sess, n_out_fields=4)
        fields, _ = ws_hook.predict_initial_fields(x64[:64])
        assert fields["U"].shape == (64, 3)
        assert fields["p"].shape == (64,)
        assert np.all(np.isfinite(fields["U"])) and np.all(np.isfinite(fields["p"]))

        surrogate = MlSurrogateEvaluator(sess, output_names=("Cd", "Cl", "dp_total", "T_max"))
        pred_dict, rep_s = surrogate.predict_batch(x32[:32])
        assert set(pred_dict.keys()) == {"Cd", "Cl", "dp_total", "T_max"}
        assert rep_s.zero_copy_out is True


@pytest.mark.parametrize("n_ranks,n_workers", [(1, 1), (2, 1), (4, 2), (8, 2)])
def test_spmd_aixelerator_multi_rank_parity(tmp_path: Path, n_ranks: int, n_workers: int):
    rng = np.random.default_rng(7)
    w0 = rng.normal(0.0, 0.35, size=(6, 12)).astype(np.float32)
    b0 = rng.normal(0.0, 0.05, size=(12,)).astype(np.float32)
    w1 = rng.normal(0.0, 0.35, size=(12, 4)).astype(np.float32)
    b1 = rng.normal(0.0, 0.05, size=(4,)).astype(np.float32)
    model_path = write_mlp_onnx_model(tmp_path / "aix_spmd.onnx", [(w0, b0), (w1, b1)])

    rep = verify_spmd_aixelerator(
        model_path=model_path,
        n_cells_total=4096,
        n_in_cols=6,
        n_out_cols=4,
        n_ranks=n_ranks,
        n_workers=n_workers,
    )
    assert rep.zero_copy_verified is True
    assert rep.ort_api_version >= 17
    assert rep.max_abs_diff_vs_1rank < 1e-6
    assert rep.workgroups == min(n_ranks, n_workers)
    if n_ranks > 1:
        assert rep.fp32_traffic_bytes > 0
        assert rep.bandwidth_saving_ratio == pytest.approx(0.5)


def test_ml_poisson_preconditioner_fgmres_convergence(tmp_path: Path):
    # Linear 1-step weighted Jacobi + neighbor-averaging smoother encoded as ONNX model:
    # features: [v_norm, v_neighbor_avg, diag_inv_v, x_coord] -> 0.5*v_norm + 0.65*v_neighbor_avg
    w = np.array([[0.5], [0.65], [0.0], [0.0]], dtype=np.float32)
    b = np.array([0.0], dtype=np.float32)
    model_path = write_linear_onnx_model(tmp_path / "batransolver_precond.onnx", w, b)

    rep = verify_ml_poisson_precond(model_path=model_path, nx=8, ny=8, nz=8)
    assert rep.n_cells == 512
    assert rep.final_rel_res < 1e-9
    assert rep.max_sol_err_vs_ref < 1e-8
    assert rep.zero_copy_calls == rep.iters_ai_precond
    assert rep.iters_ai_precond < rep.iters_jacobi_only


def test_lazy_cad_mesh_sdf_and_vectorized_bvh_parity():
    mesh = _make_unit_cube_surface_mesh()
    sdf_native = CADMeshSDF(mesh, use_native=True)
    # When native C++ SDF DLL is active, Python trees & edge dicts must remain lazy (None)
    assert sdf_native._native_engine is not None
    assert sdf_native._tree is None
    assert sdf_native._aabb_tree is None
    assert sdf_native._pseudonormals_ready is False

    pts = np.array(
        [
            [0.25, 0.5, 0.5],
            [1.5, 0.5, 0.5],
            [0.0, 0.5, 0.5],
            [-0.25, 0.25, 0.75],
        ],
        dtype=np.float64,
    )
    phi_nat, grad_nat = sdf_native.evaluate(pts)
    wn_nat = sdf_native.winding_number(pts)
    # Native evaluation & winding number must NOT trigger Python tree construction
    assert sdf_native._aabb_tree is None
    assert sdf_native._tree is None

    sdf_py = CADMeshSDF(mesh, use_native=False)
    phi_py, grad_py = sdf_py.evaluate(pts)
    np.testing.assert_allclose(phi_nat, phi_py, atol=1e-10)
    np.testing.assert_allclose(grad_nat, grad_py, atol=1e-9)
    assert wn_nat[0] > 0.9 and wn_nat[1] < 0.1

    # Vectorized pseudonormals + argpartition AABB tree sanity
    fn, vn, en, fem = compute_angle_weighted_pseudonormals(mesh.vertices, mesh.faces)
    assert fn.shape == (12, 3) and vn.shape == (8, 3) and fem.shape == (12, 3)
    assert en.shape[0] == 18  # 12 triangles on a cube -> 18 unique undirected edges
    tree = TriangleAABBTree(mesh.vertices, mesh.faces, leaf_size=4)
    dists, _, _, _ = tree.query(pts)
    np.testing.assert_allclose(dists, [0.25, 0.5, 0.0, 0.25], atol=1e-12)


def test_vectorized_differentiable_cad_and_case_generator_mtime(tmp_path: Path):
    dag = CadComputationDAG()
    dag.add_parameter("length", 2.0, (0.1, 10.0))
    dag.add_parameter("width", 1.5, (0.1, 10.0))
    dag.add_parameter("height", 1.0, (0.1, 10.0))
    dag.add_parameter("chamfer", 0.2, (0.0, 1.0))
    dag.add_box("length", "width", "height")
    dag.add_chamfer("chamfer", "length")

    th = dag.get_parameter_vector()
    e_reg, grad_reg = dag.evaluate_regularization(
        theta=th, theta_ref=th * 0.95, target_volume=2.5, w_bh=1.0, w_vol=2.0
    )
    # Finite-difference check on vectorized volume & biharmonic gradients
    eps = 1e-7
    for i in range(len(th)):
        tp = th.copy()
        tm = th.copy()
        tp[i] += eps
        tm[i] -= eps
        ep, _ = dag.evaluate_regularization(
            theta=tp, theta_ref=th * 0.95, target_volume=2.5, w_bh=1.0, w_vol=2.0
        )
        em, _ = dag.evaluate_regularization(
            theta=tm, theta_ref=th * 0.95, target_volume=2.5, w_bh=1.0, w_vol=2.0
        )
        fd = (ep - em) / (2.0 * eps)
        assert abs(grad_reg[i] - fd) < 1e-6, f"Param {i}: grad={grad_reg[i]} vs fd={fd}"
    assert e_reg > 0.0

    # CaseGenerator skips rewriting identical files (preserves mtime)
    reg = ModuleRegistry()
    gen = CaseGenerator(reg)
    case_dir = gen.create_case("opt_case", str(tmp_path), solver_name="simpleFoam")
    ctrl = case_dir / "system" / "controlDict"
    assert ctrl.is_file()
    old_mtime = ctrl.stat().st_mtime - 10.0
    os.utime(ctrl, (old_mtime, old_mtime))
    gen.create_case("opt_case", str(tmp_path), solver_name="simpleFoam")
    assert ctrl.stat().st_mtime == pytest.approx(old_mtime, abs=1e-3)


def test_frontend_ipc_face_group_ids_and_output_buffer_paths(tmp_path: Path):
    # 1. Verify vectorized face-to-vertex normals in pack_geometry_buffer
    mesh = _make_unit_cube_surface_mesh()
    face_normals = mesh.compute_face_normals()
    fg = np.array([2, 2, 2, 2, 2, 2, 2, 2, 0, 0, 1, 1], dtype=np.uint32)
    buf, desc = pack_geometry_buffer(
        vertices=mesh.vertices,
        normals=face_normals,
        triangles=mesh.faces,
        face_group_id=fg,
        audit_report={"patch_id_map": {"inlet": 0, "outlet": 1, "wall": 2}},
    )
    unpacked = unpack_geometry_buffer(buf)
    assert unpacked["normals"].shape == (8, 3)
    np.testing.assert_array_equal(unpacked["face_group_id"], fg)

    # 2. Verify IPCService system.hello, geometry.patches.update & mesh.generate output_buffer_path
    svc = IPCService()
    hello = svc.endpoint_system_hello({})
    assert "ml_bridge_aixelerator" in hello["capabilities"]

    # Inject a cached geometry and test geometry.patches.update writing CFDGEO01 with patch IDs
    geo_out = tmp_path / "geo_updated.bin"

    class _DummyAudit:
        def to_dict(self):
            return {"is_watertight": True, "open_edges": 0, "surface_area": 6.0, "volume": 1.0}

    svc._geometry_cache["geo_test"] = {
        "geometry_id": "geo_test",
        "geometry_revision": 1,
        "mesh": mesh,
        "audit": _DummyAudit(),
        "buffer": buf,
        "descriptor": desc,
        "file_path": "unit_cube.stl",
    }
    upd = svc.endpoint_geometry_patches_update(
        {
            "geometry_id": "geo_test",
            "geometry_revision": 1,
            "patch_assignments": {
                "inlet": [8, 9],
                "outlet": [10, 11],
                "wall": [0, 1, 2, 3, 4, 5, 6, 7],
            },
            "output_buffer_path": str(geo_out),
        }
    )
    assert upd["errors"] == []
    assert upd["patch_id_map"] == {"inlet": 0, "outlet": 1, "wall": 2}
    assert Path(upd["binary_buffer_path"]).is_file()
    geo_disk = unpack_geometry_buffer(geo_out.read_bytes())
    assert set(geo_disk["face_group_id"].tolist()) == {0, 1, 2}

    # 3. Verify mesh.generate atomic output_buffer_path for CFDMSH02
    mesh_out = tmp_path / "mesh_quality.bin"
    mres = svc.endpoint_mesh_generate(
        {"base_cell_size_m": 0.2, "output_buffer_path": str(mesh_out)}
    )
    assert Path(mres["binary_buffer_path"]).is_file()
    mq = unpack_mesh_quality_buffer(mesh_out.read_bytes())
    assert mq["summary"]["n_cells"] >= 1


def test_phase5h_file_size_ratchet():
    root = Path(__file__).resolve().parent.parent
    new_files = [
        root / "tools" / "fetch_onnxruntime.py",
        root / "backend" / "solver" / "native" / "include" / "cfd_solver_phase5h_abi.h",
        root / "backend" / "solver" / "native" / "include" / "ml_bridge_aixelerator.hpp",
        root / "backend" / "solver" / "native" / "include" / "ml_bridge_poisson_precond.hpp",
        root / "backend" / "solver" / "native" / "src" / "ml_bridge_solver.cpp",
        root / "backend" / "solver" / "onnx_mini_builder.py",
        root / "backend" / "solver" / "ml_bridge.py",
    ]
    for f in new_files:
        lines = len(f.read_text(encoding="utf-8").splitlines())
        assert lines < 800, f"{f.name} has {lines} lines (limit < 800)"
