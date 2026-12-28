"""Red-Team Solver Hardening Regression Suite (RT-01 .. RT-11).

Verifies fixes for all 7 P0 findings, key P1/P2 findings, and mode-aware GPU VRAM budgets:
- RT-01: Non-orthogonal warped cavity continuity & COUPLED_4X4 vs JFNK_COUPLED parity
- RT-02: Fluid-Solid CHT wall shear parity (cell-to-face distance, no 2x under-prediction)
- RT-03: Multiple disconnected closed fluid chambers (per-component pressure anchors)
- RT-04: Block-scaled Anderson Acceleration at high gauge pressure (1e5 Pa) & T (300..1500 K)
- RT-05: Explicit rejection of silent feature drops (JFNK+energy, SIMPLE+MRF/buoyancy, PISO dt<=0)
- RT-06: NaN/Inf initial fields rejected; tree_norm never masks NaN as 0.0
- RT-07: Safe pressure-outlet backflow handling in SIMPLE & ExtendedFVMSolver
- RT-08: High-Rayleigh (Ra = 1e5) differentially heated cavity with COUPLED_5X5
- RT-09: Overlapping patches & closed non-zero-flux fluid chamber rejected
- RT-10: Gauge-pressure invariance (p_out = 0 vs p_out = 1e5 Pa)
- RT-11: JFNK MRF wall pressure parity & mode-aware hardware_autotuner VRAM budgets
"""

from __future__ import annotations

from typing import List, Tuple

import numpy as np
import pytest

from backend.meshing.difvm_topology import compute_difvm_topology_native
from backend.meshing.models import UnstructuredMesh
from backend.solver import (
    ExtendedFVMSolver,
    NativeFVMSolver,
    NativeSolverConfig,
    PatchBC,
    SolverCouplingMode,
    SolverPatchBcType,
    SolverPreconditionerMode,
    SolverThermalBcType,
    classify_gpu_policy,
    estimate_max_cells_vram,
)
from tests.test_solver_sprint25a import _make_slab_hex
from tests.test_solver_sprint25b import _cavity_patches


def _make_warped_cavity(nx: int = 10, ny: int = 10, amp: float = 0.02) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    """Build a 2D slab cavity with smooth interior vertex warp (non-orthogonal & skewed faces)."""
    lx, ly, lz = 1.0, 1.0, 0.05
    xs = np.linspace(0.0, lx, nx + 1)
    ys = np.linspace(0.0, ly, ny + 1)
    zs = np.array([0.0, lz], dtype=np.float64)

    pts = []
    pidx = {}
    for k in range(2):
        for j in range(ny + 1):
            for i in range(nx + 1):
                x = xs[i]
                y = ys[j]
                if 0 < i < nx and 0 < j < ny:
                    s = np.sin(np.pi * x / lx) * np.sin(np.pi * y / ly)
                    x += amp * s
                    y += amp * s
                pidx[(i, j, k)] = len(pts)
                pts.append([x, y, zs[k]])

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
    int_idx = np.where(raw.neighbour >= 0)[0]
    bnd_idx = np.where(raw.neighbour < 0)[0]

    buckets = {"left": [], "right": [], "bottom": [], "top": [], "frontAndBack": []}
    for f in bnd_idx:
        xc, yc, zc = raw.face_centres[f]
        if zc < 1e-6 or zc > lz - 1e-6:
            buckets["frontAndBack"].append(int(f))
        elif xc < 1e-6:
            buckets["left"].append(int(f))
        elif xc > lx - 1e-6:
            buckets["right"].append(int(f))
        elif yc < 1e-6:
            buckets["bottom"].append(int(f))
        else:
            buckets["top"].append(int(f))

    order = list(int_idx)
    patches: List[PatchBC] = []
    cursor = len(int_idx)
    for pname in ("left", "right", "bottom", "top", "frontAndBack"):
        flist = buckets[pname]
        if pname == "top":
            bct, uv = SolverPatchBcType.MOVING_WALL, (1.0, 0.0, 0.0)
        elif pname == "frontAndBack":
            bct, uv = SolverPatchBcType.EMPTY, (0.0, 0.0, 0.0)
        else:
            bct, uv = SolverPatchBcType.WALL_NOSLIP, (0.0, 0.0, 0.0)
        patches.append(PatchBC(name=pname, start_face=cursor, num_faces=len(flist), bc_type=bct, u_val=uv))
        order.extend(flist)
        cursor += len(flist)

    perm = np.array(order, dtype=np.int64)
    mesh = UnstructuredMesh(
        points=raw.points,
        cells=raw.cells,
        owner=raw.owner[perm],
        neighbour=raw.neighbour[perm],
        face_areas=raw.face_areas[perm],
        face_centres=raw.face_centres[perm],
        cell_centres=raw.cell_centres,
        cell_volumes=raw.cell_volumes,
        delta_f=raw.delta_f[perm],
        k_f=raw.k_f[perm],
        boundaries={p.name: {"start_face": p.start_face, "n_faces": p.num_faces} for p in patches},
    )
    return mesh, patches


def _channel_patches(
    raw_patches: List[PatchBC],
    u_in: float = 1.0,
    p_out: float = 0.0,
    t_in: float = 300.0,
    t_wall: float = 300.0,
) -> List[PatchBC]:
    out = []
    for p in raw_patches:
        if p.name == "left":
            out.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.INLET_VELOCITY, SolverThermalBcType.FIXED_VALUE, (u_in, 0.0, 0.0), 0.0, t_in))
        elif p.name == "right":
            out.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.OUTLET_PRESSURE, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), p_out, t_in))
        elif p.name == "frontAndBack":
            out.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY))
        else:
            out.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.FIXED_VALUE, (0.0, 0.0, 0.0), 0.0, t_wall))
    return out


def test_rt01_nonorth_warped_cavity_coupled_and_jfnk() -> None:
    """P0-1: Warped non-orthogonal cavity converges cleanly in COUPLED_4X4 & JFNK_COUPLED with exact parity."""
    mesh, patches = _make_warped_cavity(nx=10, ny=10, amp=0.02)

    res_c = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_4X4,
            max_iters=40,
            rho=1.0,
            mu=0.02,
            tol_rel=1e-7,
            linear_tol=1e-8,
            enable_nonorth_corr=True,
            preconditioner_mode=SolverPreconditionerMode.CPR_2STAGE,
        ),
        patch_bcs=patches,
    )
    res_j = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.JFNK_COUPLED,
            max_iters=25,
            rho=1.0,
            mu=0.02,
            tol_rel=1e-7,
            linear_tol=1e-7,
            enable_nonorth_corr=True,
            preconditioner_mode=SolverPreconditionerMode.CPR_2STAGE,
        ),
        patch_bcs=patches,
    )

    assert res_c.converged, f"COUPLED_4X4 failed on warped cavity: res_u={res_c.residual_u}, cont={res_c.max_continuity_err}"
    assert res_j.converged, f"JFNK_COUPLED failed on warped cavity: res_u={res_j.residual_u}, cont={res_j.max_continuity_err}"
    assert res_c.max_continuity_err < 1e-8
    assert res_j.max_continuity_err < 1e-8

    rel_u = float(np.linalg.norm(res_c.u - res_j.u) / np.linalg.norm(res_c.u))
    assert rel_u < 1e-4, f"COUPLED_4X4 vs JFNK_COUPLED warped cavity mismatch: {rel_u:.3e}"


def test_rt02_cht_fluid_solid_wall_shear_parity() -> None:
    """P0-2: Couette flow over solid substrate matches pure-fluid WALL_NOSLIP to < 1e-4 across all solvers."""
    ny_f = 8
    ny_s = 4
    h_f = 0.08
    h_s = 0.04
    lx, lz = 0.16, 0.02
    u_lid = 1.0

    # Pure fluid reference: y in [0, h_f]
    mesh_ref, raw_ref = _make_slab_hex(nx=4, ny=ny_f, lx=lx, ly=h_f, lz=lz)
    p_ref = []
    for p in raw_ref:
        if p.name == "top":
            p_ref.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.MOVING_WALL, u_val=(u_lid, 0.0, 0.0)))
        elif p.name == "bottom":
            p_ref.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP))
        elif p.name in ("left", "right"):
            p_ref.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.OUTLET_PRESSURE, p_val=0.0))
        else:
            p_ref.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY))

    # CHT mesh: bottom ny_s rows are solid (region=1), top ny_f rows are fluid (region=0)
    mesh_cht, raw_cht = _make_slab_hex(nx=4, ny=ny_f + ny_s, lx=lx, ly=h_f + h_s, lz=lz)
    reg_cht = np.where(mesh_cht.cell_centres[:, 1] < h_s, 1, 0).astype(np.int32)
    fluid_mask = reg_cht == 0
    p_cht = []
    for p in raw_cht:
        if p.name == "top":
            p_cht.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.MOVING_WALL, u_val=(u_lid, 0.0, 0.0)))
        elif p.name == "bottom":
            p_cht.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP))
        elif p.name in ("left", "right"):
            p_cht.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.OUTLET_PRESSURE, p_val=0.0))
        else:
            p_cht.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY))

    y_local = mesh_cht.cell_centres[fluid_mask, 1] - h_s
    u_exact = u_lid * (y_local / h_f)

    for mode in (
        SolverCouplingMode.SIMPLE,
        SolverCouplingMode.COUPLED_4X4,
        SolverCouplingMode.COUPLED_5X5,
        SolverCouplingMode.JFNK_COUPLED,
    ):
        en = mode == SolverCouplingMode.COUPLED_5X5
        cfg_m = NativeSolverConfig(
            coupling_mode=mode,
            max_iters=250 if mode == SolverCouplingMode.SIMPLE else 30,
            enable_energy=en,
            rho=1.0,
            mu=0.05,
            tol_rel=1e-7,
        )
        res_ref = NativeFVMSolver.solve_flow(mesh_ref, config=cfg_m, patch_bcs=p_ref)
        res_cht = NativeFVMSolver.solve_flow(mesh_cht, config=cfg_m, patch_bcs=p_cht, cell_region=reg_cht)
        assert res_ref.converged and res_cht.converged, f"{mode.name} failed on CHT Couette"
        ux_fluid = res_cht.u[fluid_mask, 0]
        rel_parity = float(np.linalg.norm(ux_fluid - res_ref.u[:, 0]) / np.linalg.norm(res_ref.u[:, 0]))
        assert rel_parity < 1e-4, f"{mode.name} Fluid-Solid vs WALL_NOSLIP mismatch: {rel_parity:.3e}"
        if mode == SolverCouplingMode.SIMPLE:
            rel_err = float(np.linalg.norm(ux_fluid - u_exact) / np.linalg.norm(u_exact))
            assert rel_err < 1e-3, f"SIMPLE Couette analytical error: {rel_err:.3e}"

    cfg_ex = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=250, rho=1.0, mu=0.05, tol_rel=1e-7)
    ex_solver = ExtendedFVMSolver()
    res_ref_ex = ex_solver.solve_flow_ex(mesh_ref, p_ref, cfg_ex)
    res_ex = ex_solver.solve_flow_ex(mesh_cht, p_cht, cfg_ex, cell_region=reg_cht)
    assert res_ref_ex["report"].converged and res_ex["report"].converged
    rel_parity_ex = float(np.linalg.norm(res_ex["u"][fluid_mask, 0] - res_ref_ex["u"][:, 0]) / np.linalg.norm(res_ref_ex["u"][:, 0]))
    assert rel_parity_ex < 1e-3, f"ExtendedFVMSolver Fluid-Solid vs WALL_NOSLIP mismatch: {rel_parity_ex:.3e}"


def test_rt03_two_disconnected_closed_chambers() -> None:
    """P0-3: Two disconnected closed fluid cavities separated by a solid wall converge with per-chamber anchors."""
    mesh, raw = _make_slab_hex(nx=11, ny=5, lx=1.1, ly=0.5, lz=0.05)
    # Middle column x in (0.5, 0.6) is solid -> splits fluid into left & right disjoint chambers
    reg = np.where((mesh.cell_centres[:, 0] > 0.5) & (mesh.cell_centres[:, 0] < 0.6), 1, 0).astype(np.int32)
    patches = _cavity_patches(raw, u_lid=1.0)
    left_m = (reg == 0) & (mesh.cell_centres[:, 0] < 0.5)
    right_m = (reg == 0) & (mesh.cell_centres[:, 0] > 0.6)

    for mode in (SolverCouplingMode.SIMPLE, SolverCouplingMode.COUPLED_4X4, SolverCouplingMode.JFNK_COUPLED):
        res = NativeFVMSolver.solve_flow(
            mesh,
            config=NativeSolverConfig(
                coupling_mode=mode,
                max_iters=300 if mode == SolverCouplingMode.SIMPLE else 35,
                rho=1.0,
                mu=0.05,
                tol_rel=1e-6,
            ),
            patch_bcs=patches,
            cell_region=reg,
        )
        assert res.converged, f"{mode.name} failed on 2-chamber mesh"
        assert res.max_continuity_err < 1e-8
        assert abs(float(np.mean(res.p[left_m]))) < 1e-9
        assert abs(float(np.mean(res.p[right_m]))) < 1e-9


def test_rt04_anderson_acceleration_high_pressure_and_temperature() -> None:
    """P0-4: Block-scaled AA(5) stays stable and converges at p_out=1e5 Pa and T=300..1500 K."""
    mesh, raw = _make_slab_hex(nx=10, ny=6, lx=1.0, ly=0.2, lz=0.05)
    patches = _channel_patches(raw, u_in=1.0, p_out=1.0e5, t_in=300.0, t_wall=1500.0)
    p0 = np.full(mesh.num_cells, 1.0e5, dtype=np.float64)
    t0 = np.full(mesh.num_cells, 300.0, dtype=np.float64)

    res_aa = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.SIMPLE,
            max_iters=300,
            enable_energy=True,
            rho=1.0,
            mu=0.02,
            cp=1005.0,
            kappa=0.5,
            tol_rel=1e-6,
            anderson_m=5,
        ),
        patch_bcs=patches,
        p_init=p0,
        t_init=t0,
    )
    assert res_aa.converged
    assert np.all(np.isfinite(res_aa.u)) and np.all(np.isfinite(res_aa.p)) and np.all(np.isfinite(res_aa.t))
    assert float(np.max(np.abs(res_aa.u))) < 5.0
    assert res_aa.aa_steps_accepted > 0


def test_rt05_silent_feature_drops_and_invalid_dt_rejected() -> None:
    """P0-5 & P2-4: Unsupported physics combinations & PISO/PIMPLE with dt<=0 raise explicit errors."""
    mesh, raw = _make_slab_hex(nx=4, ny=4, lx=1.0, ly=1.0, lz=0.05)
    patches = _cavity_patches(raw, u_lid=1.0)

    with pytest.raises(RuntimeError, match="JFNK_COUPLED"):
        NativeFVMSolver.solve_flow(
            mesh,
            config=NativeSolverConfig(coupling_mode=SolverCouplingMode.JFNK_COUPLED, enable_energy=True),
            patch_bcs=patches,
        )
    with pytest.raises(RuntimeError, match="enable_mrf"):
        NativeFVMSolver.solve_flow(
            mesh,
            config=NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, enable_mrf=True, mrf_omega=(0.0, 0.0, 1.0)),
            patch_bcs=patches,
        )
    with pytest.raises(RuntimeError, match="beta_thermal"):
        NativeFVMSolver.solve_flow(
            mesh,
            config=NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, beta_thermal=3e-3),
            patch_bcs=patches,
        )
    with pytest.raises(RuntimeError, match="dt > 0"):
        NativeFVMSolver.solve_flow(
            mesh,
            config=NativeSolverConfig(coupling_mode=SolverCouplingMode.PISO, dt=0.0),
            patch_bcs=patches,
        )


def test_rt06_nan_inf_inputs_rejected() -> None:
    """P0-6: NaN/Inf initial fields are rejected instead of silently returning converged=True."""
    mesh, raw = _make_slab_hex(nx=4, ny=4, lx=1.0, ly=1.0, lz=0.05)
    patches = _cavity_patches(raw, u_lid=1.0)

    u_nan = np.zeros((mesh.num_cells, 3), dtype=np.float64)
    u_nan[0, 0] = np.nan
    p_inf = np.zeros(mesh.num_cells, dtype=np.float64)
    p_inf[0] = np.inf

    for mode in (SolverCouplingMode.SIMPLE, SolverCouplingMode.COUPLED_4X4, SolverCouplingMode.JFNK_COUPLED):
        with pytest.raises(RuntimeError, match="Non-finite"):
            NativeFVMSolver.solve_flow(mesh, config=NativeSolverConfig(coupling_mode=mode), patch_bcs=patches, u_init=u_nan)
        with pytest.raises(RuntimeError, match="Non-finite"):
            NativeFVMSolver.solve_flow(mesh, config=NativeSolverConfig(coupling_mode=mode), patch_bcs=patches, p_init=p_inf)

    with pytest.raises(RuntimeError, match="Non-finite"):
        ExtendedFVMSolver().solve_flow_ex(mesh, patches, NativeSolverConfig(), u_init=u_nan)


def test_rt07_outlet_backflow_stability() -> None:
    """P0-7: Strong pressure-driven backflow at an outlet stays diagonally positive and finite."""
    mesh, raw = _make_slab_hex(nx=8, ny=5, lx=1.0, ly=0.2, lz=0.05)
    # Left outlet at p=0, right outlet at p=+50 Pa -> strong reverse flow entering through right outlet
    patches = []
    for p in raw:
        if p.name == "left":
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.OUTLET_PRESSURE, p_val=0.0))
        elif p.name == "right":
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.OUTLET_PRESSURE, p_val=50.0))
        elif p.name == "frontAndBack":
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY))
        else:
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP))

    res = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=200, rho=1.0, mu=0.1, tol_rel=1e-5),
        patch_bcs=patches,
    )
    assert res.converged
    assert np.all(np.isfinite(res.u)) and np.all(np.isfinite(res.p))
    assert float(np.mean(res.u[:, 0])) < 0.0  # Flow moves from right (+50 Pa) to left (0 Pa)


def test_rt08_buoyancy_ra1e5_coupled_5x5() -> None:
    """P1-1: Differentially heated natural-convection cavity at Ra = 1e5 converges cleanly in COUPLED_5X5."""
    mesh, raw = _make_slab_hex(nx=12, ny=12, lx=0.1, ly=0.1, lz=0.02)
    patches = []
    for p in raw:
        if p.name == "left":
            tbc, tv = SolverThermalBcType.FIXED_VALUE, 310.0
        elif p.name == "right":
            tbc, tv = SolverThermalBcType.FIXED_VALUE, 300.0
        else:
            tbc, tv = SolverThermalBcType.ZERO_GRADIENT, 305.0
        patches.append(
            PatchBC(
                name=p.name,
                start_face=p.start_face,
                num_faces=p.num_faces,
                bc_type=SolverPatchBcType.EMPTY if p.name == "frontAndBack" else SolverPatchBcType.WALL_NOSLIP,
                t_bc_type=tbc,
                t_val=tv,
            )
        )

    # Ra = g * beta * dT * L^3 / (nu * alpha) ~ 9.81 * 3.3e-3 * 10 * 1e-3 / (1.5e-5 * 2.15e-5) ~ 1.0e5
    res = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_5X5,
            max_iters=150,
            enable_energy=True,
            rho=1.2,
            mu=1.8e-5,
            cp=1005.0,
            kappa=0.026,
            tol_rel=1e-6,
            beta_thermal=3.3e-3,
            gravity=(0.0, -9.81, 0.0),
            t_ref=305.0,
        ),
        patch_bcs=patches,
        t_init=np.full(mesh.num_cells, 305.0, dtype=np.float64),
    )
    assert res.converged, f"Ra=1e5 COUPLED_5X5 did not converge: iters={res.iterations}, res_u={res.residual_u}, res_t={res.residual_t}"
    assert res.max_continuity_err < 1e-8
    assert float(np.min(res.t)) >= 300.0 - 1e-6
    assert float(np.max(res.t)) <= 310.0 + 1e-6


def test_rt09_overlapping_patches_and_closed_inlet_rejected() -> None:
    """P1-9 & P2-5: Overlapping patches and closed fluid domain with net non-zero inlet flux are rejected."""
    mesh, raw = _make_slab_hex(nx=4, ny=4, lx=1.0, ly=1.0, lz=0.05)

    # Overlapping patch face range
    dup = list(raw) + [PatchBC("overlap", raw[0].start_face, 1, SolverPatchBcType.WALL_NOSLIP)]
    with pytest.raises(RuntimeError, match="Overlapping"):
        NativeFVMSolver.solve_flow(mesh, config=NativeSolverConfig(), patch_bcs=dup)

    # Closed cavity with net inflow on left wall and no pressure outlet
    closed_in = []
    for p in raw:
        if p.name == "left":
            closed_in.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.INLET_VELOCITY, u_val=(1.0, 0.0, 0.0)))
        elif p.name == "frontAndBack":
            closed_in.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY))
        else:
            closed_in.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP))
    with pytest.raises(RuntimeError, match="non-zero net prescribed boundary flux"):
        NativeFVMSolver.solve_flow(mesh, config=NativeSolverConfig(), patch_bcs=closed_in)


def test_rt10_gauge_pressure_invariance() -> None:
    """P1-3: Channel flow at p_out=0 vs p_out=1e5 Pa takes identical iterations and matches to < 1e-5."""
    mesh, raw = _make_slab_hex(nx=10, ny=6, lx=1.0, ly=0.2, lz=0.05)
    p0_bc = _channel_patches(raw, u_in=1.0, p_out=0.0)
    p5_bc = _channel_patches(raw, u_in=1.0, p_out=1.0e5)

    res0 = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(coupling_mode=SolverCouplingMode.COUPLED_4X4, max_iters=30, rho=1.0, mu=0.02, tol_rel=1e-7),
        patch_bcs=p0_bc,
    )
    res5 = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(coupling_mode=SolverCouplingMode.COUPLED_4X4, max_iters=30, rho=1.0, mu=0.02, tol_rel=1e-7),
        patch_bcs=p5_bc,
        p_init=np.full(mesh.num_cells, 1.0e5, dtype=np.float64),
    )
    assert res0.converged and res5.converged
    assert abs(res0.iterations - res5.iterations) <= 1, f"Gauge-dependent iters: {res0.iterations} vs {res5.iterations}"
    rel_u = float(np.linalg.norm(res0.u - res5.u) / np.linalg.norm(res0.u))
    rel_p = float(np.linalg.norm(res0.p - (res5.p - 1.0e5)) / max(float(np.linalg.norm(res0.p)), 1e-12))
    assert rel_u < 1e-6
    assert rel_p < 1e-5


def test_rt11_mrf_jfnk_parity_and_autotuner_vram_budgets() -> None:
    """P1-2 & Arch §1.3: JFNK_COUPLED reproduces MRF quadratic centrifugal pressure; VRAM budgets are mode-aware."""
    mesh, raw = _make_slab_hex(nx=12, ny=12, lx=1.0, ly=1.0, lz=0.05)
    patches = [
        PatchBC(
            name=p.name,
            start_face=p.start_face,
            num_faces=p.num_faces,
            bc_type=SolverPatchBcType.EMPTY if p.name == "frontAndBack" else SolverPatchBcType.MOVING_WALL,
            u_val=(0.0, 0.0, 0.0),
        )
        for p in raw
    ]
    omega_z, rho = 2.0, 1.5
    res = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.JFNK_COUPLED,
            max_iters=25,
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
    rx = mesh.cell_centres[:, 0] - 0.5
    ry = mesh.cell_centres[:, 1] - 0.5
    p_exact = 0.5 * rho * (omega_z ** 2) * (rx ** 2 + ry ** 2)
    p_exact -= float(np.sum(p_exact * mesh.cell_volumes) / np.sum(mesh.cell_volumes))
    rel_p = float(np.linalg.norm(res.p - p_exact) / np.linalg.norm(p_exact))
    assert rel_p < 1.5e-2, f"JFNK MRF centrifugal pressure error {rel_p:.3e}"

    # Mode-aware VRAM budgets on 8 GB GPU
    prof = classify_gpu_policy("6.1", 8192, True, name="GTX 1070")
    assert prof.max_cells_by_mode["coupled_4x4_fgmres"] < prof.max_cells_by_mode["coupled_4x4_gmres_ir"]
    assert prof.max_cells_by_mode["coupled_4x4_gmres_ir"] < prof.max_cells_by_mode["simple"]
    assert estimate_max_cells_vram(8192, coupling_mode="coupled_5x5") < estimate_max_cells_vram(8192, coupling_mode="coupled_4x4")


def test_rt12_flow_ex_early_divergence_abort() -> None:
    """CFD_SOLVER_DIVERGED (-25) aborts early instead of iterating to 1e39 on non-finite/extreme fields."""
    from backend.solver.solver_ex import ExtendedFVMSolver

    mesh, raw = _make_slab_hex(nx=4, ny=4, lx=1.0, ly=1.0, lz=0.05)
    patches = [
        PatchBC(
            name=p.name,
            start_face=p.start_face,
            num_faces=p.num_faces,
            bc_type=(
                SolverPatchBcType.EMPTY
                if p.name == "frontAndBack"
                else (SolverPatchBcType.INLET_VELOCITY if p.name == "left" else (SolverPatchBcType.OUTLET_PRESSURE if p.name == "right" else SolverPatchBcType.WALL_NOSLIP))
            ),
            u_val=(1.0, 0.0, 0.0) if p.name == "left" else (0.0, 0.0, 0.0),
        )
        for p in raw
    ]
    u_bad = np.zeros((mesh.num_cells, 3), dtype=np.float64)
    u_bad[0, 0] = 1e150  # forces finite-to-overflow / immediate non-physical divergence
    p_bad = np.zeros(mesh.num_cells, dtype=np.float64)
    p_bad[0] = 1e200
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=50, rho=1.0, mu=1e-3, tol_rel=1e-6)
    with pytest.raises(RuntimeError, match=r"status=-25.*CFD_SOLVER_DIVERGED"):
        ExtendedFVMSolver().solve_flow_ex(mesh, patches, cfg, u_init=u_bad, p_init=p_bad)
