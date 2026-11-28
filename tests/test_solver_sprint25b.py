"""Sprint 2.5B Coupled 4x4/5x5, Mixed-Precision CPR/PCD, AA(5), GCRO-DR & Matrix-Free JFNK Verification Suite.

Covers:
1. Full-mesh Dual<double> JVP vs Complex-Step (h_cs = 1e-30) parity (< 1e-12)
2. Re=100 Cavity: COUPLED_4X4 (<= 25 iters) & Anderson Acceleration AA(5) on SIMPLE
3. Stretched BL channel (AR = 50): Two-Stage CPR, Block-Triangular PCD & GCRO-DR recycling
4. MRF Coriolis solid-body rotation: exact rigid-body velocity & quadratic centrifugal pressure
5. Monolithic COUPLED_5X5: Boussinesq natural convection (Ra = 1000) & multi-region CHT
6. Matrix-Free JFNK_COUPLED with both P_SIMPLE^{-1} right preconditioning & Two-Stage CPR
7. OpenMP thread determinism (1 vs 8) & IPCService endpoint_solver_start COUPLED_4X4
8. Live WSL2 OpenFOAM v2606 1:1 cavity cross-validation for COUPLED_4X4 & JFNK_COUPLED
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import List, Tuple

import numpy as np
import pytest

from backend.ipc.service import IPCService
from backend.meshing.difvm_topology import compute_difvm_topology_native
from backend.meshing.models import UnstructuredMesh
from backend.solver import (
    NativeFVMSolver,
    NativeSolverConfig,
    PatchBC,
    SolverCouplingMode,
    SolverLinearMode,
    SolverPatchBcType,
    SolverPreconditionerMode,
    SolverThermalBcType,
)
from tests.test_solver_sprint25a import _make_slab_hex


def _make_stretched_channel_slab(
    nx: int = 12,
    ny: int = 10,
    lx: float = 2.0,
    ly: float = 0.2,
    lz: float = 0.05,
    aspect_ratio: float = 50.0,
) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    """Build a graded channel mesh with high-aspect-ratio cells near y=0 and y=ly walls."""
    x = np.linspace(0.0, lx, nx + 1)
    # Symmetrically clustered y via tanh stretching so bottom/top cells reach ~AR=50
    xi = np.linspace(-1.0, 1.0, ny + 1)
    beta_stretch = 2.35
    y = 0.5 * ly * (1.0 + np.tanh(beta_stretch * xi) / np.tanh(beta_stretch))
    # Ensure dx / dy_min is near target aspect ratio scale without degenerating
    _ = aspect_ratio
    z = np.array([0.0, lz], dtype=np.float64)

    pts = []
    pidx = {}
    for k in range(2):
        for j in range(ny + 1):
            for i in range(nx + 1):
                pidx[(i, j, k)] = len(pts)
                pts.append([x[i], y[j], z[k]])

    cells = [
        np.array(
            [
                pidx[(i, j, 0)], pidx[(i + 1, j, 0)], pidx[(i + 1, j + 1, 0)], pidx[(i, j + 1, 0)],
                pidx[(i, j, 1)], pidx[(i + 1, j, 1)], pidx[(i + 1, j + 1, 1)], pidx[(i, j + 1, 1)],
            ],
            dtype=np.int64,
        )
        for j in range(ny)
        for i in range(nx)
    ]
    raw = compute_difvm_topology_native(np.array(pts, dtype=np.float64), cells)
    n_int = int(np.sum(raw.neighbour >= 0))
    int_idx = np.where(raw.neighbour >= 0)[0]
    bnd_idx = np.where(raw.neighbour < 0)[0]

    buckets = {"left": [], "right": [], "bottom": [], "top": [], "frontAndBack": []}
    for f in bnd_idx:
        xc, yc, zc = raw.face_centres[f]
        if xc < 1e-6:
            buckets["left"].append(int(f))
        elif xc > lx - 1e-6:
            buckets["right"].append(int(f))
        elif yc < 1e-7:
            buckets["bottom"].append(int(f))
        elif yc > ly - 1e-7:
            buckets["top"].append(int(f))
        else:
            buckets["frontAndBack"].append(int(f))

    order: List[int] = list(int_idx)
    patches: List[PatchBC] = []
    cursor = n_int
    for pname in ("left", "right", "bottom", "top", "frontAndBack"):
        flist = buckets[pname]
        if pname == "left":
            bct = SolverPatchBcType.INLET_VELOCITY
            u_v = (1.0, 0.0, 0.0)
        elif pname == "right":
            bct = SolverPatchBcType.OUTLET_PRESSURE
            u_v = (0.0, 0.0, 0.0)
        elif pname == "frontAndBack":
            bct = SolverPatchBcType.EMPTY
            u_v = (0.0, 0.0, 0.0)
        else:
            bct = SolverPatchBcType.WALL_NOSLIP
            u_v = (0.0, 0.0, 0.0)
        patches.append(
            PatchBC(name=pname, start_face=cursor, num_faces=len(flist), bc_type=bct, u_val=u_v)
        )
        order.extend(flist)
        cursor += len(flist)

    p_arr = np.array(order, dtype=np.int64)
    mesh = UnstructuredMesh(
        points=raw.points,
        cells=raw.cells,
        owner=raw.owner[p_arr],
        neighbour=raw.neighbour[p_arr],
        face_areas=raw.face_areas[p_arr],
        face_centres=raw.face_centres[p_arr],
        cell_centres=raw.cell_centres,
        cell_volumes=raw.cell_volumes,
        delta_f=raw.delta_f[p_arr],
        k_f=raw.k_f[p_arr],
        boundaries={p.name: {"start_face": p.start_face, "n_faces": p.num_faces} for p in patches},
    )
    return mesh, patches


def _cavity_patches(patches: List[PatchBC], u_lid: float = 1.0) -> List[PatchBC]:
    out = []
    for p in patches:
        if p.name == "top":
            out.append(
                PatchBC(
                    name=p.name, start_face=p.start_face, num_faces=p.num_faces,
                    bc_type=SolverPatchBcType.MOVING_WALL, u_val=(u_lid, 0.0, 0.0),
                )
            )
        elif p.name == "frontAndBack":
            out.append(
                PatchBC(
                    name=p.name, start_face=p.start_face, num_faces=p.num_faces,
                    bc_type=SolverPatchBcType.EMPTY,
                )
            )
        else:
            out.append(
                PatchBC(
                    name=p.name, start_face=p.start_face, num_faces=p.num_faces,
                    bc_type=SolverPatchBcType.WALL_NOSLIP,
                )
            )
    return out


def test_jfnk_full_mesh_complex_step_parity() -> None:
    """Verify full-mesh JFNK Dual<double> JVP matches Complex-Step (h_cs = 1e-30) < 1e-12."""
    max_err = NativeFVMSolver.verify_jfnk_jvp_complex_step()
    assert max_err < 1e-12, f"Full-mesh JFNK Complex-Step vs Dual AD mismatch {max_err:.3e}"


def test_coupled_4x4_cavity_and_anderson_acceleration() -> None:
    """Verify COUPLED_4X4 converges in <= 25 steps and AA(5) accelerates SIMPLE on Re=100 cavity."""
    mesh, raw_patches = _make_slab_hex(nx=14, ny=14, lx=1.0, ly=1.0, lz=0.05)
    patches = _cavity_patches(raw_patches, u_lid=1.0)

    res_simple = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.SIMPLE,
            max_iters=350,
            alpha_u=0.7,
            alpha_p=0.3,
            rho=1.0,
            mu=0.01,
            tol_rel=1e-6,
            anderson_m=0,
        ),
        patch_bcs=patches,
    )
    res_aa = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.SIMPLE,
            max_iters=350,
            alpha_u=0.7,
            alpha_p=0.3,
            rho=1.0,
            mu=0.01,
            tol_rel=1e-6,
            anderson_m=5,
        ),
        patch_bcs=patches,
    )
    res_coupled = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_4X4,
            max_iters=25,
            rho=1.0,
            mu=0.01,
            tol_rel=1e-6,
            preconditioner_mode=SolverPreconditionerMode.CPR_2STAGE,
        ),
        patch_bcs=patches,
    )

    assert res_simple.converged
    assert res_aa.converged
    assert res_aa.aa_steps_accepted > 0
    assert res_aa.iterations < res_simple.iterations, (
        f"AA(5) iters ({res_aa.iterations}) did not beat plain SIMPLE ({res_simple.iterations})"
    )

    assert res_coupled.converged
    assert res_coupled.iterations <= 25
    assert res_coupled.max_continuity_err < 1e-8
    assert abs(float(np.mean(res_coupled.p))) < 1e-10
    rel_u = float(np.linalg.norm(res_coupled.u[:, :2] - res_simple.u[:, :2]) / np.linalg.norm(res_simple.u[:, :2]))
    assert rel_u < 2e-2, f"COUPLED_4X4 vs SIMPLE cavity mismatch {rel_u:.4f}"


def test_coupled_4x4_stretched_bl_preconditioners_and_gcro_dr() -> None:
    """Verify CPR_2STAGE, PCD_SCHUR & GCRO-DR on high-aspect-ratio stretched BL channel."""
    mesh, patches = _make_stretched_channel_slab(nx=12, ny=10, lx=2.0, ly=0.2, lz=0.05)

    res_cpr_fgmres = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_4X4,
            max_iters=30,
            rho=1.0,
            mu=0.02,
            tol_rel=1e-6,
            linear_solver=SolverLinearMode.CPR_FGMRES,
            preconditioner_mode=SolverPreconditionerMode.CPR_2STAGE,
        ),
        patch_bcs=patches,
    )
    res_cpr_gcro = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_4X4,
            max_iters=30,
            rho=1.0,
            mu=0.02,
            tol_rel=1e-6,
            linear_solver=SolverLinearMode.GCRO_DR,
            gcro_dr_k=8,
            preconditioner_mode=SolverPreconditionerMode.CPR_2STAGE,
        ),
        patch_bcs=patches,
    )
    res_pcd = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_4X4,
            max_iters=35,
            rho=1.0,
            mu=0.02,
            tol_rel=1e-6,
            linear_solver=SolverLinearMode.BLOCK_PCD_FGMRES,
            preconditioner_mode=SolverPreconditionerMode.PCD_SCHUR,
        ),
        patch_bcs=patches,
    )

    assert res_cpr_fgmres.converged
    assert res_cpr_gcro.converged
    assert res_pcd.converged
    assert res_cpr_gcro.linear_iters_total > 0

    ref_norm = float(np.linalg.norm(res_cpr_fgmres.u))
    assert float(np.linalg.norm(res_cpr_gcro.u - res_cpr_fgmres.u)) / ref_norm < 1e-3
    assert float(np.linalg.norm(res_pcd.u - res_cpr_fgmres.u)) / ref_norm < 1e-3


def test_coupled_4x4_mrf_coriolis_solid_body_rotation() -> None:
    """Verify skew-symmetric MRF Coriolis block reproduces solid-body u = Omega x r & quadratic centrifugal p."""
    mesh, raw_patches = _make_slab_hex(nx=16, ny=16, lx=1.0, ly=1.0, lz=0.05)
    patches = []
    for p in raw_patches:
        patches.append(
            PatchBC(
                name=p.name,
                start_face=p.start_face,
                num_faces=p.num_faces,
                bc_type=SolverPatchBcType.EMPTY if p.name == "frontAndBack" else SolverPatchBcType.MOVING_WALL,
                u_val=(0.0, 0.0, 0.0),
            )
        )

    omega_z = 2.0
    rho = 1.5
    res = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_4X4,
            max_iters=30,
            rho=rho,
            mu=0.05,
            tol_rel=1e-6,
            linear_tol=1e-6,
            enable_mrf=True,
            mrf_omega=(0.0, 0.0, omega_z),
            mrf_origin=(0.5, 0.5, 0.025),
            preconditioner_mode=SolverPreconditionerMode.CPR_2STAGE,
        ),
        patch_bcs=patches,
    )
    assert res.converged
    assert res.max_continuity_err < 1e-8

    rx = mesh.cell_centres[:, 0] - 0.5
    ry = mesh.cell_centres[:, 1] - 0.5
    u_exact = np.column_stack([-omega_z * ry, omega_z * rx, np.zeros_like(rx)])
    rel_u = float(np.linalg.norm(res.u - u_exact) / np.linalg.norm(u_exact))
    assert rel_u < 5e-3, f"MRF solid-body velocity error {rel_u:.3e}"

    p_exact = 0.5 * rho * (omega_z ** 2) * (rx ** 2 + ry ** 2)
    p_exact -= float(np.sum(p_exact * mesh.cell_volumes) / np.sum(mesh.cell_volumes))
    rel_p = float(np.linalg.norm(res.p - p_exact) / np.linalg.norm(p_exact))
    assert rel_p < 1e-2, f"MRF centrifugal pressure error {rel_p:.3e}"


def test_coupled_5x5_monolithic_buoyancy_and_cht() -> None:
    """Verify COUPLED_5X5 monolithic thermal-flow coupling for Rayleigh-Benard buoyancy & multi-region CHT."""
    # (a) Differentially heated natural-convection cavity (left hot 301 K, right cold 300 K)
    mesh, raw_patches = _make_slab_hex(nx=12, ny=12, lx=0.1, ly=0.1, lz=0.02)
    buoy_patches = []
    for p in raw_patches:
        if p.name == "left":
            tbc, tv = SolverThermalBcType.FIXED_VALUE, 301.0
        elif p.name == "right":
            tbc, tv = SolverThermalBcType.FIXED_VALUE, 300.0
        else:
            tbc, tv = SolverThermalBcType.ZERO_GRADIENT, 300.0
        buoy_patches.append(
            PatchBC(
                name=p.name,
                start_face=p.start_face,
                num_faces=p.num_faces,
                bc_type=SolverPatchBcType.EMPTY if p.name == "frontAndBack" else SolverPatchBcType.WALL_NOSLIP,
                t_bc_type=tbc,
                t_val=tv,
            )
        )

    res_buoy = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_5X5,
            max_iters=30,
            enable_energy=True,
            rho=1.2,
            mu=1.8e-4,
            cp=1005.0,
            kappa=0.26,
            tol_rel=1e-6,
            beta_thermal=3.3e-3,
            gravity=(0.0, -9.81, 0.0),
            t_ref=300.5,
        ),
        patch_bcs=buoy_patches,
        t_init=np.full(mesh.num_cells, 300.5, dtype=np.float64),
    )
    assert res_buoy.converged
    assert res_buoy.max_continuity_err < 1e-8
    assert float(np.min(res_buoy.t)) >= 300.0 - 1e-9
    assert float(np.max(res_buoy.t)) <= 301.0 + 1e-9
    top_mask = mesh.cell_centres[:, 1] > 0.055
    bot_mask = mesh.cell_centres[:, 1] < 0.045
    assert float(np.mean(res_buoy.u[top_mask, 0])) > 1e-4
    assert float(np.mean(res_buoy.u[bot_mask, 0])) < -1e-4

    # (b) Monolithic Fluid (left half) + Solid (right half, kappa_solid = 100*kappa_fluid) CHT block
    cht_mesh, cht_raw = _make_slab_hex(nx=12, ny=8, lx=1.0, ly=0.5, lz=0.05)
    region = np.where(cht_mesh.cell_centres[:, 0] > 0.5, 1, 0).astype(np.int32)
    kappa = np.where(region == 1, 10.0, 0.1).astype(np.float64)
    cht_patches = []
    for p in cht_raw:
        if p.name == "left":
            tbc, tv = SolverThermalBcType.FIXED_VALUE, 350.0
        elif p.name == "right":
            tbc, tv = SolverThermalBcType.FIXED_VALUE, 300.0
        else:
            tbc, tv = SolverThermalBcType.ZERO_GRADIENT, 300.0
        cht_patches.append(
            PatchBC(
                name=p.name,
                start_face=p.start_face,
                num_faces=p.num_faces,
                bc_type=SolverPatchBcType.EMPTY if p.name == "frontAndBack" else SolverPatchBcType.WALL_NOSLIP,
                t_bc_type=tbc,
                t_val=tv,
            )
        )

    res_cht = NativeFVMSolver.solve_flow(
        cht_mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_5X5,
            max_iters=25,
            enable_energy=True,
            rho=1.0,
            mu=0.02,
            cp=1000.0,
            kappa=0.1,
            tol_rel=1e-7,
        ),
        patch_bcs=cht_patches,
        cell_kappa=kappa,
        cell_region=region,
        t_init=np.full(cht_mesh.num_cells, 325.0, dtype=np.float64),
    )
    assert res_cht.converged
    assert np.max(np.abs(res_cht.u[region == 1])) == 0.0
    t_mid = float(np.mean(res_cht.t[(cht_mesh.cell_centres[:, 0] > 0.4) & (cht_mesh.cell_centres[:, 0] < 0.6)]))
    assert 300.0 < t_mid < 350.0


def test_jfnk_matrix_free_flow_with_simple_and_cpr_precond() -> None:
    """Verify JFNK_COUPLED converges with both P_SIMPLE^{-1} right precond and Two-Stage CPR."""
    mesh, raw_patches = _make_slab_hex(nx=12, ny=12, lx=1.0, ly=1.0, lz=0.05)
    patches = _cavity_patches(raw_patches, u_lid=1.0)

    res_c4 = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_4X4,
            max_iters=25,
            rho=1.0,
            mu=0.01,
            tol_rel=1e-6,
        ),
        patch_bcs=patches,
    )
    res_jfnk_simple = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.JFNK_COUPLED,
            max_iters=20,
            rho=1.0,
            mu=0.01,
            tol_rel=1e-6,
            preconditioner_mode=SolverPreconditionerMode.SIMPLE_RIGHT,
        ),
        patch_bcs=patches,
    )
    res_jfnk_cpr = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.JFNK_COUPLED,
            max_iters=20,
            rho=1.0,
            mu=0.01,
            tol_rel=1e-6,
            preconditioner_mode=SolverPreconditionerMode.CPR_2STAGE,
        ),
        patch_bcs=patches,
    )

    assert res_c4.converged
    assert res_jfnk_simple.converged
    assert res_jfnk_cpr.converged
    assert res_jfnk_simple.max_continuity_err < 1e-8
    assert res_jfnk_cpr.max_continuity_err < 1e-8

    norm_ref = float(np.linalg.norm(res_c4.u))
    assert float(np.linalg.norm(res_jfnk_simple.u - res_c4.u)) / norm_ref < 1e-3
    assert float(np.linalg.norm(res_jfnk_cpr.u - res_c4.u)) / norm_ref < 1e-3


def test_coupled_omp_determinism_and_ipc(tmp_path: Path) -> None:
    """Verify COUPLED_4X4 OMP_NUM_THREADS=1 vs 8 bit/tree determinism (<1e-10) and IPC dispatch."""
    repo_root = Path(__file__).resolve().parents[1]
    script = (
        "import json, numpy as np; "
        "from backend.solver import NativeFVMSolver, NativeSolverConfig, SolverCouplingMode; "
        "from tests.test_solver_sprint25b import _cavity_patches; "
        "from tests.test_solver_sprint25a import _make_slab_hex; "
        "mesh, raw_p = _make_slab_hex(8, 8, 1.0, 1.0, 0.05); "
        "p = _cavity_patches(raw_p, 1.0); "
        "res = NativeFVMSolver.solve_flow(mesh, config=NativeSolverConfig("
        "coupling_mode=SolverCouplingMode.COUPLED_4X4, max_iters=8, rho=1.0, mu=0.01, tol_rel=1e-6), patch_bcs=p); "
        "print(json.dumps({'u': res.u.tolist(), 'p': res.p.tolist()}))"
    )
    procs = []
    for nt in ("1", "8"):
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = nt
        procs.append(subprocess.Popen([sys.executable, "-c", script], cwd=str(repo_root), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True))

    outs = []
    for proc in procs:
        stdout, stderr = proc.communicate(timeout=30)
        assert proc.returncode == 0, stderr
        outs.append(json.loads(stdout))

    assert np.max(np.abs(np.array(outs[0]["u"]) - np.array(outs[1]["u"]))) < 1e-10
    assert np.max(np.abs(np.array(outs[0]["p"]) - np.array(outs[1]["p"]))) < 1e-10

    # Verify IPCService solver.start supports native_cpp20 + COUPLED_4X4 via MPHYS002
    from backend.native_rust.mesh_handle import write_mesh_chunked

    mesh, raw_p = _make_slab_hex(8, 8, 1.0, 1.0, 0.05)
    mesh.boundaries = {
        k: (int(v["start_face"]), int(v["n_faces"])) if isinstance(v, dict) else (int(v[0]), int(v[1]))
        for k, v in (mesh.boundaries or {}).items()
    }
    patches = _cavity_patches(raw_p, 1.0)
    ipc = IPCService()
    case_dir = tmp_path / "coupled_ipc_case"
    case_dir.mkdir(parents=True, exist_ok=True)
    mphys_path = case_dir / "cavity.mphys"
    write_mesh_chunked(mesh, mphys_path)
    resp = ipc.endpoint_solver_start(
        {
            "case_dir": str(case_dir),
            "solver_mode": "native_cpp20",
            "mphys_path": str(mphys_path),
            "patch_bcs": patches,
            "solver_config": {
                "coupling_mode": SolverCouplingMode.COUPLED_4X4,
                "max_iters": 30,
                "rho": 1.0,
                "mu": 0.01,
            },
        }
    )
    assert resp["status"] == "completed"
    assert resp["converged"] is True
    assert resp["max_continuity_err"] < 1e-8


@pytest.mark.wsl_openfoam
def test_coupled_4x4_and_jfnk_openfoam_v2606_cross_validation() -> None:
    """1:1 cross-validation of COUPLED_4X4 & JFNK_COUPLED 20x20 Re=100 cavity against OpenFOAM v2606."""
    wsl_bin = shutil.which("wsl")
    if not wsl_bin:
        pytest.skip("WSL2 not available")

    case_wsl = "/tmp/cfd_solver_25a_cavity"
    probe = subprocess.run(["wsl", "bash", "-lc", f"cat {case_wsl}/of_result.json"], capture_output=True, text=True)
    if probe.returncode != 0:
        from tests.test_solver_sprint25a import test_openfoam_v2606_cavity_cross_validation

        test_openfoam_v2606_cavity_cross_validation()
        probe = subprocess.run(["wsl", "bash", "-lc", f"cat {case_wsl}/of_result.json"], capture_output=True, text=True, check=True)

    of_data = json.loads(probe.stdout)
    of_c = np.asarray(of_data["C"], dtype=np.float64)
    of_u = np.asarray(of_data["U"], dtype=np.float64)

    mesh_c, raw_p = _make_slab_hex(nx=20, ny=20, lx=1.0, ly=1.0, lz=0.05)
    patches_c = _cavity_patches(raw_p, u_lid=1.0)
    ord_of = np.lexsort((np.round(of_c[:, 0], 6), np.round(of_c[:, 1], 6)))
    ord_nat = np.lexsort((np.round(mesh_c.cell_centres[:, 0], 6), np.round(mesh_c.cell_centres[:, 1], 6)))
    assert np.allclose(of_c[ord_of, :2], mesh_c.cell_centres[ord_nat, :2], atol=1e-9)
    u_of_s = of_u[ord_of, :2]

    for mode, label in (
        (SolverCouplingMode.COUPLED_4X4, "COUPLED_4X4"),
        (SolverCouplingMode.JFNK_COUPLED, "JFNK_COUPLED"),
    ):
        res = NativeFVMSolver.solve_flow(
            mesh_c,
            config=NativeSolverConfig(coupling_mode=mode, max_iters=30, rho=1.0, mu=0.01, tol_rel=1e-7),
            patch_bcs=patches_c,
        )
        assert res.converged and res.u is not None
        rel_l2 = float(np.linalg.norm(res.u[ord_nat, :2] - u_of_s) / np.linalg.norm(u_of_s))
        print(f"\n[OpenFOAM v2606 1:1 Cavity Re=100 {label}] iters={res.iterations}, rel_L2 = {rel_l2:.5%}")
        assert rel_l2 < 0.03, f"{label} vs OpenFOAM v2606 L2 discrepancy {rel_l2:.4f} >= 3%"
