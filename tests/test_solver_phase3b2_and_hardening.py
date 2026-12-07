"""Phase 3B.2 (GPU/CUDA Radiation & BVH-Raytracing) & Solver Hardening Verification Suite.

Covers:
1. GPU/CUDA Radiation kernels CPU<->GPU parity (< 1e-10):
   - Stack-BVH S2S raytraced view-factor quadrature (mode=0)
   - Wavefront-fvDOM level-set sweep (mode=1)
   - P1-Patankar Newton linearization (mode=2)
   - Anisotropic 3x3-tensor CHT interface flux + R_contact (mode=3)
2. Mixed-precision GMRES-IR (inner FP32 Arnoldi + outer FP64 iterative refinement)
   parity across JACOBI, Q6_NEWTON, ISAI0, X_MCGS (< 1e-9).
3. P1-6 Fluid-Solid WLS stencil (Dirichlet-0 u, mirrored Neumann p) tightening
   ExtendedFVMSolver Couette CHT vs WALL_NOSLIP parity to < 1e-4, plus
   region-isolated grad(T) across a 100x kappa jump on a warped CHT slab.
4. Rust OS-SHM CFDFLD03 v3 crash-safe PID/timeout reader leases under abrupt
   cross-process reader termination (proc.kill()).
"""

from __future__ import annotations

import subprocess
import sys
import time
import uuid
from typing import List

import numpy as np
import pytest

from backend.native_rust.shm_field_ring import ShmFieldRingReader, ShmFieldRingWriter
from backend.solver import (
    ExtendedFVMSolver,
    NativeFVMSolver,
    NativeSolverConfig,
    PatchBC,
    SolverCouplingMode,
    SolverPatchBcType,
    SolverThermalBcType,
    get_cuda_info,
    verify_gpu_radiation_parity,
)
from tests.test_redteam_solver_hardening import _make_warped_cavity
from tests.test_solver_sprint25a import _make_slab_hex


def test_gpu_radiation_bvh_fvdom_p1_cht_parity() -> None:
    """Phase 3B.2: All 4 CUDA radiation/CHT kernels match CPU FP64 reference to < 1e-10."""
    cinfo = get_cuda_info()
    if not cinfo.get("available"):
        pytest.skip("CUDA device unavailable")

    max_err_all, cpu_ms_all, gpu_ms_all = verify_gpu_radiation_parity(mode=-1)
    assert np.isfinite(max_err_all) and cpu_ms_all >= 0.0 and gpu_ms_all >= 0.0
    assert max_err_all < 1e-10, f"Combined GPU radiation parity error: {max_err_all:.3e}"

    for mode, label in (
        (0, "Stack-BVH-S2S"),
        (1, "Wavefront-fvDOM"),
        (2, "P1-Patankar"),
        (3, "Anisotropic-3x3-CHT"),
    ):
        max_err, cpu_ms, gpu_ms = verify_gpu_radiation_parity(mode=mode)
        assert np.isfinite(max_err) and cpu_ms >= 0.0 and gpu_ms >= 0.0
        assert max_err < 1e-10, f"{label} (mode={mode}) GPU parity error: {max_err:.3e}"


def test_gpu_gmres_ir_fp32_all_preconditioners_parity() -> None:
    """GMRES-IR (inner FP32 Arnoldi + outer FP64 refinement) matches CPU FP64 < 1e-9."""
    cinfo = get_cuda_info()
    if not cinfo.get("available"):
        pytest.skip("CUDA device unavailable")

    solver = ExtendedFVMSolver()
    for pmode, label in ((0, "JACOBI"), (1, "Q6_NEWTON"), (2, "ISAI0"), (3, "X_MCGS")):
        rep = solver.verify_gpu_precond_parity(n_cells=1000, precond_mode=pmode, backend_mode=2)
        assert rep["max_err"] < 1e-9, f"GMRES-IR {label} parity error: {rep['max_err']:.3e}"
        assert rep["iterations"] > 0


def test_p1_6_fluid_solid_wls_wall_parity_tight() -> None:
    """P1-6: Fluid-Solid WLS Dirichlet-0 tightens ExtendedFVMSolver CHT parity < 1e-4 & isolates grad(T)."""
    ny_f, ny_s = 8, 4
    h_f, h_s = 0.08, 0.04
    lx, lz = 0.16, 0.02
    u_lid = 1.0

    mesh_ref, raw_ref = _make_slab_hex(nx=4, ny=ny_f, lx=lx, ly=h_f, lz=lz)
    p_ref: List[PatchBC] = []
    for p in raw_ref:
        if p.name == "top":
            p_ref.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.MOVING_WALL, u_val=(u_lid, 0.0, 0.0)))
        elif p.name == "bottom":
            p_ref.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP))
        elif p.name in ("left", "right"):
            p_ref.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.OUTLET_PRESSURE, p_val=0.0))
        else:
            p_ref.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY))

    mesh_cht, raw_cht = _make_slab_hex(nx=4, ny=ny_f + ny_s, lx=lx, ly=h_f + h_s, lz=lz)
    reg_cht = np.where(mesh_cht.cell_centres[:, 1] < h_s, 1, 0).astype(np.int32)
    fluid_mask = reg_cht == 0
    p_cht: List[PatchBC] = []
    for p in raw_cht:
        if p.name == "top":
            p_cht.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.MOVING_WALL, u_val=(u_lid, 0.0, 0.0)))
        elif p.name == "bottom":
            p_cht.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP))
        elif p.name in ("left", "right"):
            p_cht.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.OUTLET_PRESSURE, p_val=0.0))
        else:
            p_cht.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY))

    cfg_ex = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=250, rho=1.0, mu=0.05, tol_rel=1e-7)
    ex_solver = ExtendedFVMSolver()
    res_ref_ex = ex_solver.solve_flow_ex(mesh_ref, p_ref, cfg_ex)
    res_ex = ex_solver.solve_flow_ex(mesh_cht, p_cht, cfg_ex, cell_region=reg_cht)
    assert res_ref_ex["report"].converged and res_ex["report"].converged
    rel_parity_ex = float(
        np.linalg.norm(res_ex["u"][fluid_mask, 0] - res_ref_ex["u"][:, 0])
        / np.linalg.norm(res_ref_ex["u"][:, 0])
    )
    assert rel_parity_ex < 1e-4, f"ExtendedFVMSolver Fluid-Solid vs WALL_NOSLIP mismatch: {rel_parity_ex:.3e}"

    # Region-isolated grad(T) across a 100x kappa jump on a warped non-orthogonal CHT slab
    mesh_w, raw_w = _make_warped_cavity(nx=12, ny=8, amp=0.015)
    x_c = mesh_w.cell_centres[:, 0]
    reg_w = np.where(x_c < 0.5, 0, 1).astype(np.int32)
    k_fluid, k_solid = 0.5, 50.0
    kappa_w = np.where(reg_w == 0, k_fluid, k_solid).astype(np.float64)
    t_left, t_right = 300.0, 400.0
    p_w: List[PatchBC] = []
    for p in raw_w:
        if p.name == "left":
            p_w.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.FIXED_VALUE, t_val=t_left))
        elif p.name == "right":
            p_w.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.FIXED_VALUE, t_val=t_right))
        elif p.name == "frontAndBack":
            p_w.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY))
        else:
            p_w.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.ZERO_GRADIENT))

    # Exact 1D piecewise-linear CHT solution with interface at x=0.5:
    # q = (t_right - t_left) / (0.5/k_fluid + 0.5/k_solid)
    q_exact = (t_right - t_left) / (0.5 / k_fluid + 0.5 / k_solid)
    t_iface = t_left + q_exact * (0.5 / k_fluid)
    t_exact = np.where(
        x_c < 0.5,
        t_left + q_exact * (x_c / k_fluid),
        t_iface + q_exact * ((x_c - 0.5) / k_solid),
    )

    for mode in (SolverCouplingMode.SIMPLE, SolverCouplingMode.COUPLED_5X5):
        res_t = NativeFVMSolver.solve_flow(
            mesh_w,
            config=NativeSolverConfig(
                coupling_mode=mode,
                max_iters=250 if mode == SolverCouplingMode.SIMPLE else 25,
                enable_energy=True,
                enable_nonorth_corr=True,
                rho=1.0,
                mu=0.05,
                cp=1000.0,
                kappa=k_fluid,
                tol_rel=1e-7,
            ),
            patch_bcs=p_w,
            cell_region=reg_w,
            cell_kappa=kappa_w,
        )
        assert res_t.converged, f"{mode.name} failed on 100x kappa-jump warped CHT"
        err_t = float(np.linalg.norm(res_t.t - t_exact) / np.linalg.norm(t_exact))
        assert err_t < 1.5e-2, f"{mode.name} 100x kappa-jump CHT error too high: {err_t:.3e}"


def test_rust_shm_crash_safe_reader_lease() -> None:
    """Rust OS-SHM v3 reclaims reader leases when a cross-process reader is killed abruptly."""
    ring_name = f"crash_lease_test_{uuid.uuid4().hex[:12]}"
    payload = np.linspace(1.0, 64.0, 64, dtype=np.float64)

    with ShmFieldRingWriter(ring_name, slot_payload_bytes=8192) as writer:
        writer.publish_fields(1, 0.01, {"T": payload})

        reader_script = (
            "import sys, time\n"
            "from backend.native_rust.shm_field_ring import ShmFieldRingReader\n"
            f"r = ShmFieldRingReader({ring_name!r})\n"
            "print('READY', flush=True)\n"
            "while True:\n"
            "    r.read_field('T', 1, 64)\n"
        )
        proc = subprocess.Popen(
            [sys.executable, "-c", reader_script],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        try:
            ready_line = proc.stdout.readline().strip() if proc.stdout else ""
            assert ready_line == "READY", f"Child reader failed to start: {ready_line!r}"
            # Publish while child is actively hammering reads, then hard-kill child
            for step in range(2, 8):
                writer.publish_fields(step, step * 0.01, {"T": payload + step})
            proc.kill()
            proc.wait(timeout=5)
            time.sleep(0.05)

            # Writer must never wedge and must continue publishing 20+ frames cleanly
            for step in range(8, 30):
                writer.publish_fields(step, step * 0.01, {"T": payload + step})

            with ShmFieldRingReader(ring_name) as fresh_reader:
                res = fresh_reader.read_field("T", 1, 64)
                assert res is not None
                step_id, sim_time, arr = res
                assert step_id == 29
                assert abs(sim_time - 0.29) < 1e-12
                assert np.allclose(arr, payload + 29)
        finally:
            if proc.poll() is None:
                proc.kill()
                proc.wait(timeout=5)
