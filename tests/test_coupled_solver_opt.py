"""Verification tests for coupled 4x4/5x5 FVM solver optimization & regressions."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from backend.solver.native_driver import (
    NativeFVMSolver,
    NativeSolverConfig,
    PatchBC,
    SolverCouplingMode,
    SolverLinearMode,
    SolverPatchBcType,
    SolverPreconditionerMode,
    SolverThermalBcType,
)
from tools.coupled_solver_bench import build_hex_slab_3d


def _patches_from_spans(spans: dict[str, tuple[int, int]], spec: dict[str, dict[str, object]]) -> list[PatchBC]:
    return [
        PatchBC(name=name, start_face=sf, num_faces=nf, patch_id=pid, **spec[name])
        for pid, (name, (sf, nf)) in enumerate(spans.items())
    ]


@pytest.mark.parametrize(
    ("label", "precond", "lin_mode"),
    [
        ("cpr_fgmres", SolverPreconditionerMode.CPR_2STAGE, SolverLinearMode.CPR_FGMRES),
        ("cpr_gcrodr", SolverPreconditionerMode.CPR_2STAGE, SolverLinearMode.GCRO_DR),
        ("pcd_fgmres", SolverPreconditionerMode.PCD_SCHUR, SolverLinearMode.BLOCK_PCD_FGMRES),
    ],
)
def test_poiseuille_3d_coupled_4x4_parity(
    label: str,
    precond: SolverPreconditionerMode,
    lin_mode: SolverLinearMode,
) -> None:
    """Verify 3D laminar Poiseuille velocity profile & developed pressure drop on COUPLED_4X4."""
    lx, ly, lz = 2.0, 0.2, 0.05
    u_mean, rho, mu = 1.0, 1.0, 0.02
    mesh, spans = build_hex_slab_3d(20, 16, 2, lx, ly, lz)
    patches = _patches_from_spans(
        spans,
        {
            "left": {"bc_type": SolverPatchBcType.INLET_VELOCITY, "u_val": (u_mean, 0.0, 0.0)},
            "right": {"bc_type": SolverPatchBcType.OUTLET_PRESSURE, "p_val": 0.0},
            "bottom": {"bc_type": SolverPatchBcType.WALL_NOSLIP},
            "top": {"bc_type": SolverPatchBcType.WALL_NOSLIP},
            "frontAndBack": {"bc_type": SolverPatchBcType.SYMMETRY},
        },
    )
    res = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_4X4, max_iters=35, rho=rho, mu=mu,
            tol_rel=1e-7, linear_solver=lin_mode, gcro_dr_k=8, preconditioner_mode=precond,
        ),
        patch_bcs=patches,
    )
    assert res.converged, f"{label} did not converge: res_u={res.residual_u}, res_p={res.residual_p}"
    assert res.max_continuity_err < 1e-8
    assert res.u is not None and res.p is not None

    cc = mesh.cell_centres
    out_mask = cc[:, 0] > 1.7
    y_out = cc[out_mask, 1]
    u_exact = 6.0 * u_mean * (y_out / ly) * (1.0 - y_out / ly)
    rel_u = float(np.linalg.norm(res.u[out_mask, 0] - u_exact) / np.linalg.norm(u_exact))
    assert rel_u < 0.025, f"{label} Poiseuille velocity rel L2 error {rel_u:.4f}"

    # Developed axial pressure gradient dp/dx = -12 * mu * U_mean / H^2
    xs = np.sort(np.unique(np.round(cc[:, 0], 6)))
    dev_xs = xs[(xs > 0.8) & (xs < 1.8)]
    p_avg = np.array([float(np.mean(res.p[np.abs(cc[:, 0] - xv) < 1e-5])) for xv in dev_xs])
    slope_num = float(np.polyfit(dev_xs, p_avg, 1)[0])
    slope_exact = -12.0 * mu * u_mean / (ly ** 2)
    rel_dp = abs(slope_num - slope_exact) / abs(slope_exact)
    assert rel_dp < 0.05, f"{label} Poiseuille dp/dx error {rel_dp:.4f} (num={slope_num:.4f}, exact={slope_exact:.4f})"


def test_hydrostatic_buoyancy_equilibrium_coupled_5x5() -> None:
    """Verify uniform T=T_ref and stable linear vertical stratification stay quiescent under gravity."""
    lx, ly, lz = 0.1, 0.1, 0.02
    mesh, spans = build_hex_slab_3d(10, 12, 2, lx, ly, lz)
    t_cold, t_hot = 300.0, 310.0
    t_ref = 0.5 * (t_cold + t_hot)
    beta, g_mag = 3.3e-3, 9.81

    # (a) Uniform T = T_ref: zero buoyancy force -> machine-small spurious velocity
    uni_patches = _patches_from_spans(
        spans,
        {
            name: {
                "bc_type": SolverPatchBcType.SYMMETRY if name == "frontAndBack" else SolverPatchBcType.WALL_NOSLIP,
                "t_bc_type": SolverThermalBcType.FIXED_VALUE if name in ("bottom", "top") else SolverThermalBcType.ZERO_GRADIENT,
                "t_val": t_ref,
            }
            for name in spans
        },
    )
    res_uni = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_5X5, max_iters=25, enable_energy=True,
            rho=1.2, mu=1.8e-4, cp=1005.0, kappa=0.26, tol_rel=1e-7,
            beta_thermal=beta, gravity=(0.0, -g_mag, 0.0), t_ref=t_ref,
        ),
        patch_bcs=uni_patches, t_init=np.full(mesh.num_cells, t_ref, dtype=np.float64),
    )
    assert res_uni.converged
    assert res_uni.u is not None and np.all(np.isfinite(res_uni.u))
    assert float(np.max(np.linalg.norm(res_uni.u, axis=1))) < 1e-10

    # (b) Stable linear vertical stratification: bottom cold, top hot (grad(p) = b)
    strat_patches = _patches_from_spans(
        spans,
        {
            "bottom": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.FIXED_VALUE, "t_val": t_cold},
            "top": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.FIXED_VALUE, "t_val": t_hot},
            "left": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "right": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "frontAndBack": {"bc_type": SolverPatchBcType.SYMMETRY, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
        },
    )
    t_lin = t_cold + (t_hot - t_cold) * (mesh.cell_centres[:, 1] / ly)
    res_strat = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_5X5, max_iters=35, enable_energy=True,
            rho=1.2, mu=1.8e-4, cp=1005.0, kappa=0.26, tol_rel=1e-6,
            beta_thermal=beta, gravity=(0.0, -g_mag, 0.0), t_ref=t_ref,
        ),
        patch_bcs=strat_patches, t_init=t_lin,
    )
    assert res_strat.u is not None and res_strat.t is not None
    assert np.all(np.isfinite(res_strat.u)) and np.all(np.isfinite(res_strat.t))
    assert float(np.min(res_strat.t)) >= t_cold - 1e-6
    assert float(np.max(res_strat.t)) <= t_hot + 1e-6
    assert res_strat.max_continuity_err < 1e-6
    u_buoy_scale = float(np.sqrt(beta * g_mag * (t_hot - t_cold) * ly))
    u_spurious_max = float(np.max(np.linalg.norm(res_strat.u, axis=1)))
    assert u_spurious_max < 1e-11, (
        f"Spurious hydrostatic velocity {u_spurious_max:.3e} >= 1e-11 (u_buoy={u_buoy_scale:.3e})"
    )


def test_buoyancy_5x5_pcd_converges() -> None:
    """Verify 5x5 Boussinesq natural convection converges with buoyantLSC PCD-Schur."""
    mesh, spans = build_hex_slab_3d(14, 14, 2, 0.1, 0.1, 0.02)
    patches = _patches_from_spans(
        spans,
        {
            "left": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.FIXED_VALUE, "t_val": 301.0},
            "right": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.FIXED_VALUE, "t_val": 300.0},
            "bottom": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "top": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "frontAndBack": {"bc_type": SolverPatchBcType.SYMMETRY, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
        },
    )
    res = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_5X5, max_iters=40, enable_energy=True,
            rho=1.2, mu=1.8e-4, cp=1005.0, kappa=0.26, tol_rel=1e-6,
            linear_solver=SolverLinearMode.BLOCK_PCD_FGMRES, preconditioner_mode=SolverPreconditionerMode.PCD_SCHUR,
            beta_thermal=3.3e-3, gravity=(0.0, -9.81, 0.0), t_ref=300.5,
        ),
        patch_bcs=patches, t_init=np.full(mesh.num_cells, 300.5, dtype=np.float64),
    )
    assert res.converged, f"buoyancy_5x5_pcd did not converge: ru={res.residual_u}, rp={res.residual_p}, rt={res.residual_t}"
    assert res.t is not None and float(np.min(res.t)) >= 300.0 - 1e-6 and float(np.max(res.t)) <= 301.0 + 1e-6


def test_cht_5x5_energy_balance_and_bounds() -> None:
    """Verify COUPLED_5X5 CHT (k_s/k_f = 200) converges with bounded T, zero solid u, and exact heat balance."""
    lx, ly, lz = 1.0, 0.4, 0.1
    t_hot, t_cold = 350.0, 300.0
    k_f, k_s = 0.1, 20.0
    mesh, spans = build_hex_slab_3d(20, 12, 2, lx, ly, lz)
    region = np.where(mesh.cell_centres[:, 0] > 0.5 * lx, 1, 0).astype(np.int32)
    kappa = np.where(region == 1, k_s, k_f).astype(np.float64)
    patches = _patches_from_spans(
        spans,
        {
            "left": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.FIXED_VALUE, "t_val": t_hot},
            "right": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.FIXED_VALUE, "t_val": t_cold},
            "bottom": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "top": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "frontAndBack": {"bc_type": SolverPatchBcType.SYMMETRY, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
        },
    )
    res = NativeFVMSolver.solve_flow(
        mesh,
        config=NativeSolverConfig(
            coupling_mode=SolverCouplingMode.COUPLED_5X5, max_iters=30, enable_energy=True,
            rho=1.0, mu=0.02, cp=1000.0, kappa=k_f, tol_rel=1e-7,
            linear_solver=SolverLinearMode.CPR_FGMRES, preconditioner_mode=SolverPreconditionerMode.CPR_2STAGE,
        ),
        patch_bcs=patches, cell_kappa=kappa, cell_region=region,
        t_init=np.full(mesh.num_cells, 0.5 * (t_hot + t_cold), dtype=np.float64),
    )
    assert res.converged
    assert res.u is not None and res.t is not None
    assert np.all(np.isfinite(res.t))
    assert float(np.min(res.t)) >= t_cold - 1e-6
    assert float(np.max(res.t)) <= t_hot + 1e-6
    assert float(np.max(np.abs(res.u[region == 1]))) == 0.0

    def patch_heat_flux(name: str, t_wall: float) -> float:
        sf, nf = spans[name]
        q_sum = 0.0
        for f in range(sf, sf + nf):
            c = int(mesh.owner[f])
            area = float(np.linalg.norm(mesh.face_areas[f]))
            dist = float(np.linalg.norm(mesh.face_centres[f] - mesh.cell_centres[c]))
            q_sum += float(kappa[c]) * area * (t_wall - float(res.t[c])) / dist
        return q_sum

    q_hot = patch_heat_flux("left", t_hot)
    q_cold = patch_heat_flux("right", t_cold)
    q_exact = (ly * lz) * (t_hot - t_cold) / ((0.5 * lx) / k_f + (0.5 * lx) / k_s)
    assert q_hot > 0.0 and q_cold < 0.0
    assert abs(q_hot + q_cold) / max(abs(q_hot), abs(q_cold)) < 1e-4
    assert abs(q_hot - q_exact) / q_exact < 1e-3


def test_coupled_1t_vs_8t_determinism() -> None:
    """Verify OMP_NUM_THREADS=1 vs 8 produces deterministic u/p (< 1e-10) on >1024-cell COUPLED_4X4."""
    repo_root = Path(__file__).resolve().parents[1]
    script = (
        "import json; "
        "from backend.solver.native_driver import NativeFVMSolver, NativeSolverConfig, PatchBC, "
        "SolverCouplingMode, SolverLinearMode, SolverPatchBcType, SolverPreconditionerMode; "
        "from tools.coupled_solver_bench import build_hex_slab_3d; "
        "mesh, spans = build_hex_slab_3d(16, 16, 5, 1.0, 1.0, 0.25); "
        "spec = {'top': (SolverPatchBcType.MOVING_WALL, (1.0, 0.0, 0.0)), "
        "'bottom': (SolverPatchBcType.WALL_NOSLIP, (0.0, 0.0, 0.0)), "
        "'left': (SolverPatchBcType.WALL_NOSLIP, (0.0, 0.0, 0.0)), "
        "'right': (SolverPatchBcType.WALL_NOSLIP, (0.0, 0.0, 0.0)), "
        "'frontAndBack': (SolverPatchBcType.SYMMETRY, (0.0, 0.0, 0.0))}; "
        "patches = [PatchBC(name=n, start_face=s[0], num_faces=s[1], bc_type=spec[n][0], u_val=spec[n][1]) for n, s in spans.items()]; "
        "res = NativeFVMSolver.solve_flow(mesh, config=NativeSolverConfig("
        "coupling_mode=SolverCouplingMode.COUPLED_4X4, max_iters=10, rho=1.0, mu=0.01, tol_rel=1e-6, "
        "linear_solver=SolverLinearMode.CPR_FGMRES, preconditioner_mode=SolverPreconditionerMode.CPR_2STAGE), patch_bcs=patches); "
        "print(json.dumps({'u': res.u.tolist(), 'p': res.p.tolist()}))"
    )
    outs = []
    for nt in ("1", "8"):
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = nt
        proc = subprocess.run([sys.executable, "-c", script], cwd=str(repo_root), env=env, capture_output=True, text=True, timeout=60)
        assert proc.returncode == 0, proc.stderr
        outs.append(json.loads(proc.stdout))

    assert float(np.max(np.abs(np.asarray(outs[0]["u"]) - np.asarray(outs[1]["u"])))) < 1e-10
    assert float(np.max(np.abs(np.asarray(outs[0]["p"]) - np.asarray(outs[1]["p"])))) < 1e-10


def test_warm_start_preserves_initial_field() -> None:
    """Verify non-zero warm-start converges in <= outer iterations of cold start on an inlet/outlet duct."""
    mesh, spans = build_hex_slab_3d(20, 10, 2, 2.0, 0.2, 0.05)
    patches = _patches_from_spans(
        spans,
        {
            "left": {"bc_type": SolverPatchBcType.INLET_VELOCITY, "u_val": (1.0, 0.0, 0.0)},
            "right": {"bc_type": SolverPatchBcType.OUTLET_PRESSURE, "p_val": 0.0},
            "bottom": {"bc_type": SolverPatchBcType.WALL_NOSLIP},
            "top": {"bc_type": SolverPatchBcType.WALL_NOSLIP},
            "frontAndBack": {"bc_type": SolverPatchBcType.SYMMETRY},
        },
    )
    cfg = NativeSolverConfig(
        coupling_mode=SolverCouplingMode.COUPLED_4X4,
        max_iters=35,
        rho=1.0,
        mu=0.02,
        tol_rel=1e-7,
        linear_solver=SolverLinearMode.CPR_FGMRES,
        preconditioner_mode=SolverPreconditionerMode.CPR_2STAGE,
    )
    res_cold = NativeFVMSolver.solve_flow(mesh, config=cfg, patch_bcs=patches)
    assert res_cold.converged and res_cold.u is not None and res_cold.p is not None

    # Mildly perturbed warm-start from converged field must not be reset and must beat cold start
    u_warm = res_cold.u * 0.95
    p_warm = res_cold.p * 0.95
    res_warm = NativeFVMSolver.solve_flow(mesh, config=cfg, patch_bcs=patches, u_init=u_warm, p_init=p_warm)
    assert res_warm.converged and res_warm.u is not None
    assert res_warm.iterations <= res_cold.iterations
    assert float(np.linalg.norm(res_warm.u - res_cold.u) / np.linalg.norm(res_cold.u)) < 1e-6
