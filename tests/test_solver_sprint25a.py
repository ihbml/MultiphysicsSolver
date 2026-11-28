"""Sprint 2.5A Native C++20/OpenMP 4-Quadrant FVM Solver Verification Suite.

Covers:
1. Single-source C-ABI & Coupled 4x4/5x5 forward guard (2.5B boundary)
2. MSVC Complex-Step (h_cs = 1e-30) vs Dual<double> AD kernel parity
3. 4-Quadrant layout, compact 6%-CorrectionSoA & exact 3D linear field reproduction
4. Distorted 3D polyhedral MMS 2nd-order convergence (p_obs >= 1.95) & k_corr ablation
5. Analytical Poiseuille channel & Re=100 Lid-Driven Cavity (SIMPLE + PISO + null-space contract)
6. Native hexcore sf_sphere + multi-region cht_box_cavity (via MeshHandle MPHYS002)
7. OpenMP thread determinism (OMP_NUM_THREADS=1 vs 8)
8. IPC solver.start native_cpp20 & dry_run_registered backward compatibility
9. Live WSL2 OpenFOAM v2606 1:1 cavity cross-validation (@pytest.mark.wsl_openfoam)
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Dict, List, Tuple

import numpy as np
import pytest

from backend.geometry.models import SurfaceMesh
from backend.ipc.service import IPCService
from backend.meshing.difvm_topology import compute_difvm_topology_native, generate_hexcore_native
from backend.meshing.mesh_engine import MeshEngine
from backend.meshing.models import CurvatureSizingConfig, MeshingConfig, UnstructuredMesh
from backend.native_rust.foam_reader import FoamReader
from backend.native_rust.mesh_handle import MeshHandle
from backend.solver import (
    NativeFVMSolver,
    NativeSolverConfig,
    PatchBC,
    SolverCouplingMode,
    SolverPatchBcType,
    SolverThermalBcType,
)
from tests.test_option_a_hardening import _make_structured_hex
from tests.test_sprint1_audit_and_invariants import _make_box, _make_icosphere
from tools.abi_gen import verify_abi_against_schema, verify_solver_abi_against_schema


def _make_skewed_unit_cube(n: int, skew_amp: float = 0.08) -> UnstructuredMesh:
    """Build a structured n^3 hex mesh with smooth 3D distortion (skew & non-orthogonal)."""
    pts, cells = _make_structured_hex(n, n, n)
    if skew_amp != 0.0:
        x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
        disp = skew_amp * np.sin(math.pi * x) * np.sin(math.pi * y) * np.sin(math.pi * z)
        pts = pts.copy()
        pts[:, 0] += disp
        pts[:, 1] -= 0.7 * disp
        pts[:, 2] += 0.5 * disp
    return compute_difvm_topology_native(pts, cells)


def _make_slab_hex(
    nx: int,
    ny: int,
    lx: float = 1.0,
    ly: float = 1.0,
    lz: float = 0.1,
) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    """Build a 1-cell-thick Z slab and group boundary faces by outer plane."""
    x = np.linspace(0.0, lx, nx + 1)
    y = np.linspace(0.0, ly, ny + 1)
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

    buckets: Dict[str, List[int]] = {
        "left": [],
        "right": [],
        "bottom": [],
        "top": [],
        "frontAndBack": [],
    }
    eps_x = 0.25 * (lx / nx)
    eps_y = 0.25 * (ly / ny)
    eps_z = 0.25 * lz
    for f in bnd_idx:
        xc, yc, zc = raw.face_centres[f]
        if abs(xc - 0.0) < eps_x:
            buckets["left"].append(int(f))
        elif abs(xc - lx) < eps_x:
            buckets["right"].append(int(f))
        elif abs(yc - 0.0) < eps_y:
            buckets["bottom"].append(int(f))
        elif abs(yc - ly) < eps_y:
            buckets["top"].append(int(f))
        elif abs(zc - 0.0) < eps_z or abs(zc - lz) < eps_z:
            buckets["frontAndBack"].append(int(f))
        else:
            raise AssertionError(f"Unclassified boundary centroid {(xc, yc, zc)}")

    perm = list(int_idx)
    patches: List[PatchBC] = []
    boundaries: Dict[str, Dict[str, object]] = {}
    cursor = n_int
    for pid, pname in enumerate(("left", "right", "bottom", "top", "frontAndBack")):
        flist = buckets[pname]
        perm.extend(flist)
        patches.append(PatchBC(name=pname, start_face=cursor, num_faces=len(flist), patch_id=pid))
        boundaries[pname] = {"type": "empty" if pname == "frontAndBack" else "wall", "start_face": cursor, "n_faces": len(flist)}
        cursor += len(flist)

    p_arr = np.asarray(perm, dtype=np.int64)
    old_faces = [raw.face_nodes[raw.face_offsets[f] : raw.face_offsets[f + 1]] for f in perm]
    mesh = UnstructuredMesh(
        points=raw.points,
        faces=old_faces,
        cells=raw.cells,
        owner=raw.owner[p_arr],
        neighbour=raw.neighbour[p_arr],
        face_areas=raw.face_areas[p_arr],
        face_centres=raw.face_centres[p_arr],
        cell_centres=raw.cell_centres,
        cell_volumes=raw.cell_volumes,
        delta_f=raw.delta_f[p_arr],
        k_f=raw.k_f[p_arr],
        boundaries=boundaries,
    )
    return mesh, patches


def test_solver_abi_and_invalid_inputs() -> None:
    """Verify single-source ABI parity, bad-input rejection, and Sprint 2.5B Coupled guard."""
    m_res = verify_abi_against_schema(require_dll=True)
    s_res = verify_solver_abi_against_schema(require_dll=True)
    assert m_res["native_checked"] is True
    assert s_res["native_checked"] is True
    assert s_res["solver_abi_version"] == 1

    pts, cells = _make_structured_hex(2, 2, 2)
    mesh = compute_difvm_topology_native(pts, cells)

    # Inverted face normal must violate INVARIANT_VIOLATED (d . S <= 0)
    bad_areas = mesh.face_areas.copy()
    bad_areas[0] = -bad_areas[0]
    bad_mesh = UnstructuredMesh(
        points=mesh.points,
        cells=mesh.cells,
        owner=mesh.owner,
        neighbour=mesh.neighbour,
        face_areas=bad_areas,
        face_centres=mesh.face_centres,
        cell_centres=mesh.cell_centres,
        cell_volumes=mesh.cell_volumes,
        delta_f=mesh.delta_f,
        k_f=mesh.k_f,
        boundaries=mesh.boundaries,
    )
    with pytest.raises(RuntimeError, match="INVARIANT_VIOLATED|FaceClass::invalid|d\\.S"):
        NativeFVMSolver.solve_flow(bad_mesh, config=NativeSolverConfig(max_iters=2))

    # Reserved Coupled modes must cleanly report Sprint 2.5B boundary
    for mode in (SolverCouplingMode.COUPLED_4X4, SolverCouplingMode.COUPLED_5X5):
        with pytest.raises(RuntimeError, match="Sprint 2\\.5B"):
            NativeFVMSolver.solve_flow(mesh, config=NativeSolverConfig(coupling_mode=mode))


def test_msvc_complex_step_and_dual_ad_parity() -> None:
    """Verify templated FVM kernels match Complex-Step (h_cs=1e-30) vs Dual<double> on MSVC."""
    max_err = NativeFVMSolver.verify_ad_complex_step()
    assert max_err < 1e-13, f"Complex-step vs Dual AD discrepancy {max_err:.3e}"


def test_four_quadrant_layout_and_compact_correction_soa() -> None:
    """Verify 0 corrected faces on Cartesian hex and machine-exact linear field on skewed 3D hex."""
    # 1. Cartesian orthogonal hex -> Seg 1 == 0 and Seg 3 == 0
    mesh_orth = _make_skewed_unit_cube(4, skew_amp=0.0)
    xc, yc, zc = mesh_orth.cell_centres[:, 0], mesh_orth.cell_centres[:, 1], mesh_orth.cell_centres[:, 2]
    xf, yf, zf = mesh_orth.face_centres[:, 0], mesh_orth.face_centres[:, 1], mesh_orth.face_centres[:, 2]

    def phi_lin(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
        return 1.2 + 2.5 * x - 1.7 * y + 0.9 * z

    gamma = 0.25
    u_const = np.array([0.4, -0.3, 0.2], dtype=np.float64)
    src_orth = np.full(mesh_orth.num_cells, float(np.dot(u_const, [2.5, -1.7, 0.9])), dtype=np.float64)
    bc_t = np.where(mesh_orth.neighbour < 0, 1, 0).astype(np.int32)
    bc_v = np.where(mesh_orth.neighbour < 0, phi_lin(xf, yf, zf), 0.0)

    res_orth = NativeFVMSolver.solve_scalar_mms(mesh_orth, gamma, src_orth, bc_t, bc_v, u_const=u_const)
    assert res_orth.converged
    assert res_orth.n_seg1_corr == 0
    assert res_orth.n_seg3_halo_corr == 0
    assert res_orth.n_seg0_fast + res_orth.n_seg2_halo_fast == mesh_orth.num_faces
    assert np.max(np.abs(res_orth.phi - phi_lin(xc, yc, zc))) < 1e-11

    # 2. Planar skewed/non-orthogonal 3D hex -> Seg 1 > 0 and linear field exact to < 1e-11
    pts_s, cells_s = _make_structured_hex(6, 6, 6)
    pts_s[:, 0] += 0.15 * pts_s[:, 1] + 0.10 * pts_s[:, 2]
    pts_s[:, 1] += 0.08 * pts_s[:, 2]
    mesh_skew = compute_difvm_topology_native(pts_s, cells_s)
    xfs, yfs, zfs = mesh_skew.face_centres[:, 0], mesh_skew.face_centres[:, 1], mesh_skew.face_centres[:, 2]
    xcs, ycs, zcs = mesh_skew.cell_centres[:, 0], mesh_skew.cell_centres[:, 1], mesh_skew.cell_centres[:, 2]
    src_skew = np.full(mesh_skew.num_cells, float(np.dot(u_const, [2.5, -1.7, 0.9])), dtype=np.float64)
    bc_ts = np.where(mesh_skew.neighbour < 0, 1, 0).astype(np.int32)
    bc_vs = np.where(mesh_skew.neighbour < 0, phi_lin(xfs, yfs, zfs), 0.0)

    res_skew = NativeFVMSolver.solve_scalar_mms(mesh_skew, gamma, src_skew, bc_ts, bc_vs, u_const=u_const)
    assert res_skew.converged
    assert res_skew.n_seg1_corr > 0
    assert np.max(np.abs(res_skew.phi - phi_lin(xcs, ycs, zcs))) < 1e-11


def test_3d_mms_second_order_convergence_on_skewed_mesh() -> None:
    """3-grid 3D skewed MMS must achieve p_obs >= 1.95 with k_corr and degrade without it."""
    gamma = 1.0
    u_const = np.array([0.4, -0.3, 0.2], dtype=np.float64)

    def mms_phi(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
        return np.sin(math.pi * x) * np.cos(math.pi * y) * np.exp(0.5 * z)

    def mms_source(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
        ez = np.exp(0.5 * z)
        gx = math.pi * np.cos(math.pi * x) * np.cos(math.pi * y) * ez
        gy = -math.pi * np.sin(math.pi * x) * np.sin(math.pi * y) * ez
        gz = 0.5 * np.sin(math.pi * x) * np.cos(math.pi * y) * ez
        lap = (-2.0 * math.pi * math.pi + 0.25) * mms_phi(x, y, z)
        return (u_const[0] * gx + u_const[1] * gy + u_const[2] * gz) - gamma * lap

    errs_corr: List[float] = []
    errs_nocorr: List[float] = []
    for n in (6, 12, 24):
        mesh = _make_skewed_unit_cube(n, skew_amp=0.08)
        xc, yc, zc = mesh.cell_centres[:, 0], mesh.cell_centres[:, 1], mesh.cell_centres[:, 2]
        xf, yf, zf = mesh.face_centres[:, 0], mesh.face_centres[:, 1], mesh.face_centres[:, 2]
        src = mms_source(xc, yc, zc)
        bc_t = np.where(mesh.neighbour < 0, 1, 0).astype(np.int32)
        bc_v = np.where(mesh.neighbour < 0, mms_phi(xf, yf, zf), 0.0)

        cfg = NativeSolverConfig(max_iters=35, tol_rel=1e-12, linear_tol=1e-12, enable_nonorth_corr=True)
        res = NativeFVMSolver.solve_scalar_mms(mesh, gamma, src, bc_t, bc_v, u_const=u_const, config=cfg)
        exact = mms_phi(xc, yc, zc)
        l2 = float(np.sqrt(np.sum(mesh.cell_volumes * (res.phi - exact) ** 2) / np.sum(mesh.cell_volumes)))
        errs_corr.append(l2)

        if n in (12, 24):
            cfg_no = NativeSolverConfig(max_iters=35, tol_rel=1e-12, linear_tol=1e-12, enable_nonorth_corr=False)
            res_no = NativeFVMSolver.solve_scalar_mms(mesh, gamma, src, bc_t, bc_v, u_const=u_const, config=cfg_no)
            l2_no = float(np.sqrt(np.sum(mesh.cell_volumes * (res_no.phi - exact) ** 2) / np.sum(mesh.cell_volumes)))
            errs_nocorr.append(l2_no)

    p_coarse = math.log2(errs_corr[0] / errs_corr[1])
    p_fine = math.log2(errs_corr[1] / errs_corr[2])
    assert p_coarse >= 1.90, f"Coarse MMS order too low: {p_coarse:.3f} (errs={errs_corr})"
    assert p_fine >= 1.95, f"Fine MMS order < 1.95: {p_fine:.3f} (errs={errs_corr})"

    p_nocorr = math.log2(errs_nocorr[0] / errs_nocorr[1])
    assert errs_nocorr[1] > 1.5 * errs_corr[2], "Disabling k_corr did not increase skewed error"
    assert p_nocorr < 1.85, f"Expected degraded convergence without k_corr, got {p_nocorr:.3f}"


def test_poiseuille_channel_and_lid_driven_cavity_re100() -> None:
    """Verify Poiseuille analytical parabola and Re=100 Lid-Driven Cavity (SIMPLE + PISO)."""
    # 1. 2D Poiseuille channel (L=2.0, H=0.2, U_mean=0.1, Re_H=2)
    mesh_p, patches_p = _make_slab_hex(nx=16, ny=10, lx=2.0, ly=0.2, lz=0.05)
    for p in patches_p:
        if p.name == "left":
            p.bc_type = SolverPatchBcType.INLET_VELOCITY
            p.u_val = (0.1, 0.0, 0.0)
        elif p.name == "right":
            p.bc_type = SolverPatchBcType.OUTLET_PRESSURE
            p.p_val = 0.0
        elif p.name in ("bottom", "top"):
            p.bc_type = SolverPatchBcType.WALL_NOSLIP
        elif p.name == "frontAndBack":
            p.bc_type = SolverPatchBcType.EMPTY

    cfg_p = NativeSolverConfig(
        coupling_mode=SolverCouplingMode.SIMPLE,
        max_iters=200,
        alpha_u=0.7,
        alpha_p=0.3,
        rho=1.0,
        mu=0.01,
        tol_rel=1e-6,
    )
    res_p = NativeFVMSolver.solve_flow(mesh_p, config=cfg_p, patch_bcs=patches_p)
    assert res_p.max_continuity_err < 1e-7
    assert res_p.u is not None
    # Outlet column i = 15 (fully developed parabolic profile)
    out_mask = mesh_p.cell_centres[:, 0] > 2.0 - 2.0 / 16.0
    y_out = mesh_p.cell_centres[out_mask, 1]
    u_out = res_p.u[out_mask, 0]
    u_analytic = 0.15 * (1.0 - (2.0 * y_out / 0.2 - 1.0) ** 2)
    rel_l2_poiseuille = float(np.linalg.norm(u_out - u_analytic) / np.linalg.norm(u_analytic))
    assert rel_l2_poiseuille < 0.025, f"Poiseuille profile mismatch: {rel_l2_poiseuille:.4f}"

    # 2. Lid-Driven Cavity Re = 100 (16x16 slab; full 20x20 cross-validated against OpenFOAM v2606)
    mesh_c, patches_c = _make_slab_hex(nx=16, ny=16, lx=1.0, ly=1.0, lz=0.05)
    for p in patches_c:
        if p.name == "top":
            p.bc_type = SolverPatchBcType.MOVING_WALL
            p.u_val = (1.0, 0.0, 0.0)
        elif p.name == "frontAndBack":
            p.bc_type = SolverPatchBcType.EMPTY
        else:
            p.bc_type = SolverPatchBcType.WALL_NOSLIP

    cfg_c = NativeSolverConfig(
        coupling_mode=SolverCouplingMode.SIMPLE,
        max_iters=300,
        alpha_u=0.7,
        alpha_p=0.3,
        rho=1.0,
        mu=0.01,
        tol_rel=1e-6,
    )
    res_c = NativeFVMSolver.solve_flow(mesh_c, config=cfg_c, patch_bcs=patches_c)
    assert res_c.converged
    assert res_c.max_continuity_err < 1e-7
    assert res_c.p is not None and res_c.u is not None
    # Verify closed-domain pressure null-space zero-mean contract
    v_mean_p = float(np.sum(mesh_c.cell_volumes * res_c.p) / np.sum(mesh_c.cell_volumes))
    assert abs(v_mean_p) < 1e-10

    # Vertical centerline (closest column to x=0.5) & horizontal centerline (y=0.5)
    xs = np.sort(np.unique(np.round(mesh_c.cell_centres[:, 0], 6)))
    ys = np.sort(np.unique(np.round(mesh_c.cell_centres[:, 1], 6)))
    col_mask = np.abs(mesh_c.cell_centres[:, 0] - xs[len(xs) // 2]) < 1e-4
    row_mask = np.abs(mesh_c.cell_centres[:, 1] - ys[len(ys) // 2]) < 1e-4
    u_min_center = float(np.min(res_c.u[col_mask, 0]))
    v_max_center = float(np.max(res_c.u[row_mask, 1]))
    v_min_center = float(np.min(res_c.u[row_mask, 1]))
    assert -0.24 <= u_min_center <= -0.17, f"Unexpected Ghia u_min={u_min_center}"
    assert 0.14 <= v_max_center <= 0.21, f"Unexpected Ghia v_max={v_max_center}"
    assert -0.28 <= v_min_center <= -0.20, f"Unexpected Ghia v_min={v_min_center}"

    # 3. Transient PISO steps from rest on cavity
    cfg_piso = NativeSolverConfig(
        coupling_mode=SolverCouplingMode.PISO,
        max_iters=8,
        piso_correctors=2,
        dt=0.02,
        rho=1.0,
        mu=0.01,
        tol_rel=1e-7,
    )
    res_piso = NativeFVMSolver.solve_flow(mesh_c, config=cfg_piso, patch_bcs=patches_c)
    assert res_piso.pressure_solves == 8 * 2
    assert res_piso.max_continuity_err < 1e-7


def _unpack_patch_span(bmeta: object) -> Tuple[int, int]:
    if isinstance(bmeta, (tuple, list)):
        return int(bmeta[0]), int(bmeta[1])
    assert isinstance(bmeta, dict)
    return int(bmeta.get("start_face", bmeta.get("startFace", 0))), int(
        bmeta.get("n_faces", bmeta.get("nFaces", 0))
    )


def test_hexcore_sf_sphere_and_cht_box_cavity_native(tmp_path: Path) -> None:
    """Run native SIMPLE on sf_sphere hexcore and multi-region CHT via MPHYS002 MeshHandle."""
    # 1. External fluid flow around icosphere
    sphere = _make_icosphere(radius=0.35, subdivisions=2)
    mesh_ext = generate_hexcore_native(sphere.vertices, sphere.faces, h0=0.45, domain_mode="external_fluid")
    bcs_ext: List[PatchBC] = []
    for pid, (pname, bmeta) in enumerate(mesh_ext.boundaries.items()):
        sf, nf = _unpack_patch_span(bmeta)
        if pname == "inlet":
            bcs_ext.append(PatchBC(name=pname, start_face=sf, num_faces=nf, bc_type=SolverPatchBcType.INLET_VELOCITY, u_val=(1.0, 0.0, 0.0), patch_id=pid))
        elif pname == "outlet":
            bcs_ext.append(PatchBC(name=pname, start_face=sf, num_faces=nf, bc_type=SolverPatchBcType.OUTLET_PRESSURE, p_val=0.0, patch_id=pid))
        elif pname in ("sides", "top", "bottom"):
            bcs_ext.append(PatchBC(name=pname, start_face=sf, num_faces=nf, bc_type=SolverPatchBcType.SYMMETRY, patch_id=pid))
        else:
            bcs_ext.append(PatchBC(name=pname, start_face=sf, num_faces=nf, bc_type=SolverPatchBcType.WALL_NOSLIP, patch_id=pid))

    cfg_ext = NativeSolverConfig(max_iters=45, rho=1.0, mu=0.05, alpha_u=0.6, alpha_p=0.3, tol_rel=1e-4)
    res_ext = NativeFVMSolver.solve_flow(mesh_ext, config=cfg_ext, patch_bcs=bcs_ext)
    assert np.all(np.isfinite(res_ext.u)) and np.all(np.isfinite(res_ext.p))
    assert res_ext.max_continuity_err < 1e-5

    # 2. Multi-region CHT box-cavity via MPHYS002 MeshHandle (mesher regions: 0=solid, 1=fluid)
    box = _make_box((1.0, 1.0, 1.0))
    cavity = _make_icosphere(radius=0.35, subdivisions=2)
    cht_surf = SurfaceMesh(
        vertices=np.vstack([box.vertices, cavity.vertices]),
        faces=np.vstack([box.faces, cavity.faces + len(box.vertices)]).astype(np.int32),
    )
    mphys_path = tmp_path / "cht_box.mphys"
    cht_cfg_mesh = MeshingConfig(
        domain_mode="cht_coupled",
        sizing=CurvatureSizingConfig(h0=0.30, h_min=0.18, h_max=0.50),
    )
    mesh_cht_raw = MeshEngine(use_native=True, strict_native=True).mesh_with_sprint3_pipeline(
        cht_surf,
        h0=0.30,
        domain_mode="cht_coupled",
        config=cht_cfg_mesh,
        verify_p0_p3=False,
    )
    assert mesh_cht_raw.cell_regions is not None
    assert int(np.sum(mesh_cht_raw.cell_regions == 0)) > 0 and int(np.sum(mesh_cht_raw.cell_regions == 1)) > 0

    # Partition boundary faces into contiguous hot (x=x_min), cold (x=x_max), and adiabatic patches,
    # then persist as MPHYS002 and solve via zero-copy MeshHandle.
    n_int_cht = int(np.sum(mesh_cht_raw.neighbour >= 0))
    int_idx_cht = np.where(mesh_cht_raw.neighbour >= 0)[0]
    bnd_idx_cht = np.where(mesh_cht_raw.neighbour < 0)[0]
    x_min = float(np.min(mesh_cht_raw.face_centres[bnd_idx_cht, 0]))
    x_max = float(np.max(mesh_cht_raw.face_centres[bnd_idx_cht, 0]))
    hot_f = [int(f) for f in bnd_idx_cht if abs(mesh_cht_raw.face_centres[f, 0] - x_min) < 1e-4]
    cold_f = [int(f) for f in bnd_idx_cht if abs(mesh_cht_raw.face_centres[f, 0] - x_max) < 1e-4]
    rest_f = [int(f) for f in bnd_idx_cht if f not in set(hot_f) and f not in set(cold_f)]
    assert len(hot_f) > 0 and len(cold_f) > 0

    perm_cht = np.asarray(list(int_idx_cht) + hot_f + cold_f + rest_f, dtype=np.int64)
    old_faces_cht = [
        mesh_cht_raw.face_nodes[mesh_cht_raw.face_offsets[f] : mesh_cht_raw.face_offsets[f + 1]]
        for f in perm_cht
    ]
    c0, c1, c2 = n_int_cht, n_int_cht + len(hot_f), n_int_cht + len(hot_f) + len(cold_f)
    cht_bounds = {
        "hot_wall": (c0, len(hot_f)),
        "cold_wall": (c1, len(cold_f)),
        "adiabatic_walls": (c2, len(rest_f)),
    }
    mesh_cht = UnstructuredMesh(
        points=mesh_cht_raw.points,
        faces=old_faces_cht,
        cells=mesh_cht_raw.cells,
        owner=mesh_cht_raw.owner[perm_cht],
        neighbour=mesh_cht_raw.neighbour[perm_cht],
        face_areas=mesh_cht_raw.face_areas[perm_cht],
        face_centres=mesh_cht_raw.face_centres[perm_cht],
        cell_centres=mesh_cht_raw.cell_centres,
        cell_volumes=mesh_cht_raw.cell_volumes,
        delta_f=mesh_cht_raw.delta_f[perm_cht],
        k_f=mesh_cht_raw.k_f[perm_cht],
        boundaries=cht_bounds,
        cell_regions=mesh_cht_raw.cell_regions,
    )
    from backend.native_rust.mesh_handle import write_mesh_chunked

    write_mesh_chunked(mesh_cht, mphys_path)

    bcs_cht = [
        PatchBC(name="hot_wall", start_face=c0, num_faces=len(hot_f), bc_type=SolverPatchBcType.WALL_NOSLIP, t_bc_type=SolverThermalBcType.FIXED_VALUE, t_val=350.0, patch_id=0),
        PatchBC(name="cold_wall", start_face=c1, num_faces=len(cold_f), bc_type=SolverPatchBcType.WALL_NOSLIP, t_bc_type=SolverThermalBcType.FIXED_VALUE, t_val=300.0, patch_id=1),
        PatchBC(name="adiabatic_walls", start_face=c2, num_faces=len(rest_f), bc_type=SolverPatchBcType.WALL_NOSLIP, t_bc_type=SolverThermalBcType.ZERO_GRADIENT, t_val=300.0, patch_id=2),
    ]

    # Map mesher region IDs (0=solid, 1=fluid) to solver convention (0=fluid, 1=solid)
    solver_regions = np.where(mesh_cht.cell_regions == 1, 0, 1).astype(np.int32)
    cell_kappa = np.where(solver_regions == 0, 0.5, 100.0).astype(np.float64)
    t_init = np.full(mesh_cht.num_cells, 310.0, dtype=np.float64)
    cfg_cht = NativeSolverConfig(
        max_iters=30,
        enable_energy=True,
        alpha_t=0.95,
        tol_rel=1e-7,
        linear_tol=1e-11,
    )
    with MeshHandle.open(mphys_path) as mh:
        res_cht = NativeFVMSolver.solve_flow(
            mh,
            config=cfg_cht,
            patch_bcs=bcs_cht,
            cell_kappa=cell_kappa,
            cell_region=solver_regions,
            t_init=t_init,
        )
    assert res_cht.t is not None
    assert np.all(np.isfinite(res_cht.t))
    assert float(np.min(res_cht.t)) >= 300.0 - 1e-6
    assert float(np.max(res_cht.t)) <= 350.0 + 1e-6
    assert float(np.std(res_cht.t)) > 1.0


def test_openmp_thread_determinism_1_vs_8(tmp_path: Path) -> None:
    """Verify bit-tight parity between OMP_NUM_THREADS=1 and OMP_NUM_THREADS=8."""
    script = (
        "import numpy as np\n"
        "from tests.test_solver_sprint25a import _make_skewed_unit_cube, _make_slab_hex\n"
        "from backend.solver import NativeFVMSolver, NativeSolverConfig, SolverPatchBcType\n"
        "m = _make_skewed_unit_cube(8, 0.08)\n"
        "xc, yc, zc = m.cell_centres[:,0], m.cell_centres[:,1], m.cell_centres[:,2]\n"
        "xf, yf, zf = m.face_centres[:,0], m.face_centres[:,1], m.face_centres[:,2]\n"
        "bc_t = np.where(m.neighbour < 0, 1, 0).astype(np.int32)\n"
        "bc_v = np.where(m.neighbour < 0, np.sin(np.pi*xf)*np.cos(np.pi*yf), 0.0)\n"
        "src = 2.0 * np.pi**2 * np.sin(np.pi*xc) * np.cos(np.pi*yc)\n"
        "r1 = NativeFVMSolver.solve_scalar_mms(m, 1.0, src, bc_t, bc_v)\n"
        "mc, patches = _make_slab_hex(8, 8, 1.0, 1.0, 0.05)\n"
        "for p in patches:\n"
        "    if p.name == 'top': p.bc_type, p.u_val = SolverPatchBcType.MOVING_WALL, (1.0, 0.0, 0.0)\n"
        "    elif p.name == 'frontAndBack': p.bc_type = SolverPatchBcType.EMPTY\n"
        "rc = NativeFVMSolver.solve_flow(mc, config=NativeSolverConfig(max_iters=25, rho=1.0, mu=0.01), patch_bcs=patches)\n"
        "np.savez(r'{out}', phi=r1.phi, u=rc.u, p=rc.p)\n"
    )
    out1 = tmp_path / "omp1.npz"
    out8 = tmp_path / "omp8.npz"
    repo_root = Path(__file__).resolve().parents[1]
    procs = []
    for threads, out_p in (("1", out1), ("8", out8)):
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = threads
        procs.append(
            subprocess.Popen(
                [sys.executable, "-c", script.format(out=str(out_p))],
                cwd=str(repo_root),
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
        )
    for p in procs:
        stdout, stderr = p.communicate(timeout=30)
        assert p.returncode == 0, f"OpenMP determinism subprocess failed:\n{stdout}\n{stderr}"

    d1, d8 = np.load(out1), np.load(out8)
    assert np.allclose(d1["phi"], d8["phi"], atol=1e-11, rtol=1e-11)
    assert np.allclose(d1["u"], d8["u"], atol=1e-11, rtol=1e-11)
    assert np.allclose(d1["p"], d8["p"], atol=1e-11, rtol=1e-11)


def test_ipc_solver_start_native_mode(tmp_path: Path) -> None:
    """Verify IPCService.solver.start native_cpp20 mode and dry_run_registered backward compatibility."""
    from backend.native_rust.mesh_handle import write_mesh_chunked

    svc = IPCService()
    case_dir = tmp_path / "ipc_case"
    case_dir.mkdir(parents=True, exist_ok=True)

    # 1. Backward compatibility: execute_binary=False -> dry_run_registered
    dry = svc.endpoint_solver_start({"case_dir": str(case_dir), "execute_binary": False})
    assert dry["solver_mode"] == "dry_run_registered"
    assert dry["status"] == "started"

    # 2. Native C++20 mode via MPHYS002 mesh
    pts, cells = _make_structured_hex(3, 3, 3)
    mphys_mesh = compute_difvm_topology_native(pts, cells)
    mphys_path = case_dir / "box.mphys"
    write_mesh_chunked(mphys_mesh, mphys_path)
    res = svc.endpoint_solver_start(
        {
            "case_dir": str(case_dir),
            "solver_mode": "native_cpp20",
            "mphys_path": str(mphys_path),
            "solver_config": {"max_iters": 10, "enable_energy": True, "tol_rel": 1e-6},
        }
    )
    assert res["solver_mode"] == "native_cpp20"
    assert res["status"] == "completed"
    assert res["iterations"] >= 1


@pytest.mark.wsl_openfoam
def test_wsl_openfoam_v2606_cavity_cross_validation() -> None:
    """1:1 cross-validation of 20x20 Re=100 cavity against live WSL2 OpenFOAM v2606 simpleFoam."""
    wsl_bin = shutil.which("wsl")
    if not wsl_bin:
        pytest.skip("WSL2 not available")

    case_wsl = "/tmp/cfd_solver_25a_cavity"
    run_sh = f"""source /usr/lib/openfoam/openfoam2606/etc/bashrc || true
set -e
rm -rf {case_wsl} && mkdir -p {case_wsl}/system {case_wsl}/constant/polyMesh {case_wsl}/0
cat > {case_wsl}/system/controlDict << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object controlDict; }}
application simpleFoam;
startFrom latestTime;
startTime 0;
stopAt endTime;
endTime 500;
deltaT 1;
writeControl runTime;
writeInterval 500;
writeFormat ascii;
writePrecision 12;
timeFormat general;
timePrecision 6;
EOF
cat > {case_wsl}/system/fvSchemes << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object fvSchemes; }}
ddtSchemes {{ default steadyState; }}
gradSchemes {{ default Gauss linear; }}
divSchemes {{
    default none;
    div(phi,U) bounded Gauss linear;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}}
laplacianSchemes {{ default Gauss linear orthogonal; }}
interpolationSchemes {{ default linear; }}
snGradSchemes {{ default orthogonal; }}
EOF
cat > {case_wsl}/system/fvSolution << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object fvSolution; }}
solvers {{
    p {{ solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.05; }}
    U {{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.05; }}
}}
SIMPLE {{
    nNonOrthogonalCorrectors 0;
    consistent yes;
    pRefCell 0;
    pRefValue 0;
    residualControl {{ p 1e-7; U 1e-7; }}
}}
relaxationFactors {{ equations {{ U 0.7; }} fields {{ p 0.3; }} }}
EOF
cat > {case_wsl}/system/blockMeshDict << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object blockMeshDict; }}
scale 1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.05) (1 0 0.05) (1 1 0.05) (0 1 0.05) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
boundary (
    movingWall {{ type wall; faces ( (3 7 6 2) ); }}
    fixedWalls {{ type wall; faces ( (0 4 7 3) (2 6 5 1) (1 5 4 0) ); }}
    frontAndBack {{ type empty; faces ( (0 3 2 1) (4 5 6 7) ); }}
);
EOF
cat > {case_wsl}/constant/transportProperties << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object transportProperties; }}
transportModel Newtonian;
nu [0 2 -1 0 0 0 0] 0.01;
EOF
cat > {case_wsl}/constant/turbulenceProperties << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object turbulenceProperties; }}
simulationType laminar;
EOF
cat > {case_wsl}/0/U << 'EOF'
FoamFile {{ version 2.0; format ascii; class volVectorField; object U; }}
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField {{
    movingWall {{ type fixedValue; value uniform (1 0 0); }}
    fixedWalls {{ type noSlip; }}
    frontAndBack {{ type empty; }}
}}
EOF
cat > {case_wsl}/0/p << 'EOF'
FoamFile {{ version 2.0; format ascii; class volScalarField; object p; }}
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField {{
    movingWall {{ type zeroGradient; }}
    fixedWalls {{ type zeroGradient; }}
    frontAndBack {{ type empty; }}
}}
EOF
blockMesh -case {case_wsl} > /dev/null
simpleFoam -case {case_wsl} > {case_wsl}/simpleFoam.log
postProcess -func writeCellCentres -latestTime -case {case_wsl} > /dev/null
python3 - << 'PY' > {case_wsl}/of_result.json
import json, re, pathlib
case = pathlib.Path("{case_wsl}")
times = sorted([int(p.name) for p in case.iterdir() if p.is_dir() and p.name.isdigit() and int(p.name) > 0])
tdir = case / str(times[-1])
def parse_vec_field(path):
    txt = path.read_text()
    m = re.search(r"internalField\\s+nonuniform\\s+List<vector>\\s+(\\d+)\\s*\\((.*?)\\)\\s*;", txt, re.S)
    vecs = [[float(v) for v in line.strip("() ").split()] for line in m.group(2).strip().splitlines() if line.strip()]
    return vecs
print(json.dumps({{"C": parse_vec_field(tdir / "C"), "U": parse_vec_field(tdir / "U")}}))
PY
"""
    proc = subprocess.run(
        ["wsl", "bash", "-l"],
        input=run_sh.replace("\r\n", "\n").encode("utf-8"),
        capture_output=True,
        timeout=60,
    )
    if proc.returncode != 0:
        pytest.fail(
            f"OpenFOAM v2606 cavity run failed:\n"
            f"{proc.stdout.decode('utf-8', errors='replace')}\n"
            f"{proc.stderr.decode('utf-8', errors='replace')}"
        )

    cat_proc = subprocess.run(["wsl", "bash", "-lc", f"cat {case_wsl}/of_result.json"], capture_output=True, text=True, check=True)
    of_data = json.loads(cat_proc.stdout)
    of_c = np.asarray(of_data["C"], dtype=np.float64)
    of_u = np.asarray(of_data["U"], dtype=np.float64)

    # Solve exact same 20x20x1 Re=100 cavity with NativeFVMSolver
    mesh_c, patches_c = _make_slab_hex(nx=20, ny=20, lx=1.0, ly=1.0, lz=0.05)
    for p in patches_c:
        if p.name == "top":
            p.bc_type = SolverPatchBcType.MOVING_WALL
            p.u_val = (1.0, 0.0, 0.0)
        elif p.name == "frontAndBack":
            p.bc_type = SolverPatchBcType.EMPTY
        else:
            p.bc_type = SolverPatchBcType.WALL_NOSLIP

    res = NativeFVMSolver.solve_flow(
        mesh_c,
        config=NativeSolverConfig(max_iters=500, alpha_u=0.7, alpha_p=0.3, rho=1.0, mu=0.01, tol_rel=1e-7),
        patch_bcs=patches_c,
    )
    assert res.converged and res.u is not None

    # Sort both cell sets by (round(y,6), round(x,6)) for 1:1 cell-by-cell comparison
    ord_of = np.lexsort((np.round(of_c[:, 0], 6), np.round(of_c[:, 1], 6)))
    ord_nat = np.lexsort((np.round(mesh_c.cell_centres[:, 0], 6), np.round(mesh_c.cell_centres[:, 1], 6)))
    assert np.allclose(of_c[ord_of, :2], mesh_c.cell_centres[ord_nat, :2], atol=1e-9)

    u_of_s = of_u[ord_of, :2]
    u_nat_s = res.u[ord_nat, :2]
    rel_l2 = float(np.linalg.norm(u_nat_s - u_of_s) / np.linalg.norm(u_of_s))
    print(f"\n[OpenFOAM v2606 1:1 Cavity Re=100 Cross-Validation] rel_L2 = {rel_l2:.5%}")
    assert rel_l2 < 0.03, f"Native vs OpenFOAM v2606 cavity 1:1 L2 discrepancy {rel_l2:.4f} >= 3%"
