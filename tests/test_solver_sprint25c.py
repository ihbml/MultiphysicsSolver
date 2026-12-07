"""Sprint 2.5C Cross-Process OS-SHM, In-Situ Post-Processing, Auto-Tuner & CUDA Parity Tests."""

from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys
import uuid

import numpy as np
import pytest

from backend.native_rust.shm_field_ring import ShmFieldRingReader
from backend.solver import (
    SolverPatchBcType,
    classify_gpu_policy,
    compute_insitu_fields,
    get_cuda_info,
    load_hardware_profile,
    probe_hardware,
    save_hardware_profile,
    trace_streamlines,
    verify_cuda_parity,
)
from tests.test_solver_sprint25a import _make_slab_hex


def test_shm_cfdfld03_cross_process_multifield() -> None:
    """Spawn a real OS subprocess publishing multi-field snapshots into CFDFLD03 OS shared memory."""
    shm_name = f"pytest_{os.getpid()}_{uuid.uuid4().hex[:8]}"
    writer_code = (
        "import sys, numpy as np\n"
        "from backend.native_rust.shm_field_ring import ShmFieldRingWriter\n"
        "name = sys.argv[1]\n"
        "p = np.array([1.25, -0.5, 3.75, 0.0], dtype=np.float32)\n"
        "u = np.array([[1.0, 0.0, 0.0], [0.5, -0.25, 0.125], [2.0, 1.0, -0.5], [0.0, 0.0, 0.0]], dtype=np.float64)\n"
        "q = np.array([6.25, -1.0, 0.5, 0.0], dtype=np.float32)\n"
        "with ShmFieldRingWriter(name, 4096) as w:\n"
        "    w.publish_fields(17, 0.425, {'p': p, 'U': u, 'Q': q})\n"
        "    print('READY', flush=True)\n"
        "    sys.stdin.readline()\n"
    )
    proc = subprocess.Popen(
        [sys.executable, "-c", writer_code, shm_name],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    try:
        assert proc.stdout is not None and proc.stdin is not None
        ready = proc.stdout.readline().strip()
        assert ready == "READY", f"Writer subprocess failed: {proc.stderr.read() if proc.stderr else ready}"

        with ShmFieldRingReader(shm_name) as reader:
            step, sim_time, fields = reader.read_latest_fields()
            assert step == 17
            assert abs(sim_time - 0.425) < 1e-12
            assert set(fields.keys()) == {"p", "U", "Q"}
            assert fields["p"].dtype == np.float32
            assert fields["U"].dtype == np.float64
            assert fields["U"].shape == (4, 3)
            np.testing.assert_allclose(fields["p"], [1.25, -0.5, 3.75, 0.0])
            np.testing.assert_allclose(
                fields["U"],
                [[1.0, 0.0, 0.0], [0.5, -0.25, 0.125], [2.0, 1.0, -0.5], [0.0, 0.0, 0.0]],
            )
            np.testing.assert_allclose(fields["Q"], [6.25, -1.0, 0.5, 0.0])

        proc.stdin.write("DONE\n")
        proc.stdin.flush()
        rc = proc.wait(timeout=5.0)
        assert rc == 0
    finally:
        if proc.poll() is None:
            proc.kill()


def test_insitu_q_and_lambda2_solid_body_rotation() -> None:
    """Verify exact Q = omega^2 and Cardano lambda2 = -omega^2 on solid-body rotation u = (-omega*y, omega*x, 0)."""
    mesh, patches = _make_slab_hex(6, 6, lx=1.0, ly=1.0, lz=0.1)
    omega = 2.5
    cc = mesh.cell_centres
    u_cell = np.column_stack([-omega * cc[:, 1], omega * cc[:, 0], np.zeros(len(cc))])

    # Use symmetry on xy sides here? No, prescribe analytical velocity on outer XY patches for exact WLS gradient.
    for p in patches:
        if p.name != "frontAndBack":
            # Re-check with moving/inlet is uniform per patch, so check strictly interior cells away from boundaries
            p.bc_type = SolverPatchBcType.OUTLET_PRESSURE

    res = compute_insitu_fields(mesh, u_cell, patches, rho=1.0, mu=1e-3)

    interior = (
        (cc[:, 0] > 0.25) & (cc[:, 0] < 0.75) &
        (cc[:, 1] > 0.25) & (cc[:, 1] < 0.75)
    )
    assert np.any(interior)
    expected_q = omega ** 2
    expected_l2 = -(omega ** 2)
    rel_err_q = np.max(np.abs(res.q_criterion[interior] - expected_q)) / expected_q
    rel_err_l2 = np.max(np.abs(res.lambda2[interior] - expected_l2)) / expected_q
    assert rel_err_q < 1e-3, f"Q rel err {rel_err_q}"
    assert rel_err_l2 < 1e-3, f"lambda2 rel err {rel_err_l2}"


def test_insitu_wall_shear_poiseuille() -> None:
    """Verify 2nd-order wall shear stress tau_w = 6*mu*U_mean/H (< 3%) on Poiseuille channel flow."""
    H = 0.2
    U_mean = 0.5
    mu = 1e-3
    rho = 1.0
    mesh, patches = _make_slab_hex(6, 12, lx=1.0, ly=H, lz=0.05)

    for p in patches:
        if p.name in ("bottom", "top"):
            p.bc_type = SolverPatchBcType.WALL_NOSLIP
        elif p.name == "left":
            p.bc_type = SolverPatchBcType.INLET_VELOCITY
            p.u_val = (U_mean, 0.0, 0.0)
        elif p.name == "right":
            p.bc_type = SolverPatchBcType.OUTLET_PRESSURE

    y = mesh.cell_centres[:, 1]
    u_x = 6.0 * U_mean * (y / H) * (1.0 - y / H)
    u_cell = np.column_stack([u_x, np.zeros_like(u_x), np.zeros_like(u_x)])

    res = compute_insitu_fields(mesh, u_cell, patches, rho=rho, mu=mu)
    tau_exact = 6.0 * mu * U_mean / H

    bottom_p = next(p for p in patches if p.name == "bottom")
    top_p = next(p for p in patches if p.name == "top")
    for wall_p in (bottom_p, top_p):
        sl = slice(wall_p.start_face, wall_p.start_face + wall_p.num_faces)
        tau_x = res.wall_shear_stress[sl, 0]
        rel_err = float(np.max(np.abs(tau_x - tau_exact)) / tau_exact)
        assert rel_err < 0.03, f"Poiseuille WSS error on {wall_p.name}: {rel_err:.4%}"
        assert np.all(res.yplus[sl] > 0.0)


def test_insitu_streamline_topological_walker() -> None:
    """Verify O(1) topological CellFaceCSR RK4 streamline walker reproduces linear trajectory & outlet exit."""
    mesh, patches = _make_slab_hex(6, 6, lx=1.0, ly=1.0, lz=0.1)
    for p in patches:
        if p.name == "left":
            p.bc_type = SolverPatchBcType.INLET_VELOCITY
            p.u_val = (1.0, 0.5, 0.0)
        elif p.name == "right":
            p.bc_type = SolverPatchBcType.OUTLET_PRESSURE

    u_cell = np.tile(np.array([1.0, 0.5, 0.0], dtype=np.float64), (len(mesh.cell_volumes), 1))
    seeds = np.array([[0.1, 0.1, 0.05]], dtype=np.float64)
    paths = trace_streamlines(mesh, u_cell, seeds, patches, dt_step=0.05, max_steps=64)
    assert len(paths) == 1
    pts = paths[0]
    assert len(pts) >= 10
    expected_y = 0.1 + 0.5 * (pts[:, 0] - 0.1)
    assert float(np.max(np.abs(pts[:, 1] - expected_y))) < 1e-4
    assert pts[-1, 0] > 0.85


def test_hardware_autotuner_profile_and_sm61_policy(tmp_path: Path) -> None:
    """Verify HardwareAutoTuner JSON round-trip and Pascal sm_61 vs Ampere sm_80 precision policy."""
    prof = probe_hardware()
    assert prof.logical_cpus >= 1
    assert prof.recommended_omp_threads >= 1
    assert prof.total_ram_gib > 0.0
    assert prof.max_cells_ram > 0

    out_json = tmp_path / "hardware_profile.json"
    save_hardware_profile(out_json, prof)
    loaded = load_hardware_profile(out_json)
    assert loaded.logical_cpus == prof.logical_cpus
    assert loaded.recommended_backend == prof.recommended_backend

    sm61 = classify_gpu_policy("6.1", 8192, True, name="GeForce GTX 1070")
    assert sm61.fp64_throttled is True
    assert sm61.has_native_fp64_atomic is True
    assert sm61.recommended_backend == "cuda_fp32_amg"
    assert sm61.max_cells_vram > 5_000_000
    assert sm61.max_cells_by_mode["coupled_4x4_fgmres"] < sm61.max_cells_by_mode["simple"]

    sm80 = classify_gpu_policy("8.0", 40960, True, name="NVIDIA A100-SXM4-40GB")
    assert sm80.fp64_throttled is False
    assert sm80.has_native_fp64_atomic is True
    assert sm80.recommended_backend == "cuda_fp64"


def test_cuda_backend_info_and_optional_parity() -> None:
    """Verify CUDA backend query works gracefully and runs < 1e-10 parity check whenever compiled+available."""
    info = get_cuda_info()
    assert isinstance(info, dict)
    assert "compiled" in info and "available" in info and "devices" in info
    if info["compiled"] and info["available"]:
        max_err, cpu_ms, gpu_ms = verify_cuda_parity(1728)
        assert max_err < 1e-10
        assert cpu_ms >= 0.0 and gpu_ms >= 0.0
