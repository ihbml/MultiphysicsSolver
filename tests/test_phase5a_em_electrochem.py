"""Quantitative verification suite for Phase 5A (Gates 5A-1 through 5A-7).

Tests:
  5A-1: C-ABI struct sizes, Port-Hamiltonian Watt contracts & IPC capabilities.
  5A-2: 3D skewed polyhedral Low-Rm MHD + 2-Pass Hodge (max |div B| < 1e-13).
  5A-3: Spherical FreeMHD DtN (L_max=6) vs analytical dipole & Dirichlet.
  5A-4: 3D IMEX-MHD All-Mach/All-Alfven + 4 Real-Gas EOS + Supersonic Ma=1.5.
  5A-5: Battery Koopman ROM vs 400-CV SDIRK2 + ROS2 Runaway energy invariant
        + Coupled TDFN -> ROS2 handoff trigger.
  5A-6: PEMWE & PEMFC polarization, Faraday stoichiometry, Leverett-J & bubble ablation.
  5A-7: 4x zero-atomic Gather-Only CPU/CUDA kernel parity.
"""

from __future__ import annotations

import ctypes
import math
from typing import Tuple

import numpy as np
import pytest

from backend.ipc.multiphysics_ipc import get_physics_capabilities
from backend.solver.multiphysics_pipeline import (
    PORT_HAMILTONIAN_INTERFACES,
    audit_all_port_hamiltonian_contracts,
)
from backend.solver.phase5a_em_electrochem import (
    PHASE5A_BATTERY_CONFIG_SIZE_BYTES,
    PHASE5A_ELECTROLYZER_CONFIG_SIZE_BYTES,
    PHASE5A_MHD_CONFIG_SIZE_BYTES,
    Phase5aBatteryConfig,
    Phase5aBatteryMode,
    Phase5aElectrolyzerConfig,
    Phase5aElectrolyzerMode,
    Phase5aEmElectrochemSolver,
    Phase5aEosType,
    Phase5aMhdConfig,
    Phase5aMhdMode,
    SolverPhase5aBatteryConfigC,
    SolverPhase5aElectrolyzerConfigC,
    SolverPhase5aMhdConfigC,
)


def _build_skewed_hex_mesh(
    nx: int,
    ny: int,
    nz: int,
    lx: float = 1.0,
    ly: float = 1.0,
    lz: float = 1.0,
    skew: float = 0.0,
    bc_tag_outer: int = 1,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Builds a watertight 3D structured hexahedral mesh (with optional interior skew)."""
    dx, dy, dz = lx / nx, ly / ny, lz / nz
    nc = nx * ny * nz

    def cid(i: int, j: int, k: int) -> int:
        return (i * ny + j) * nz + k

    cc = np.zeros((nc, 3), dtype=np.float64)
    cv = np.full(nc, dx * dy * dz, dtype=np.float64)
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                x = (i + 0.5) * dx - 0.5 * lx
                y = (j + 0.5) * dy - 0.5 * ly
                z = (k + 0.5) * dz - 0.5 * lz
                if skew > 0.0 and 0 < i < nx - 1 and 0 < j < ny - 1 and 0 < k < nz - 1:
                    x += skew * dx * math.sin(2.0 * math.pi * (j + 0.5) / ny)
                    y += skew * dy * math.cos(2.0 * math.pi * (k + 0.5) / nz)
                cc[cid(i, j, k)] = (x, y, z)

    owners, nbrs, fcs, fas, bcs = [], [], [], [], []
    # X-faces
    for i in range(nx + 1):
        xf = i * dx - 0.5 * lx
        for j in range(ny):
            yf = (j + 0.5) * dy - 0.5 * ly
            for k in range(nz):
                zf = (k + 0.5) * dz - 0.5 * lz
                if 0 < i < nx:
                    owners.append(cid(i - 1, j, k))
                    nbrs.append(cid(i, j, k))
                    fcs.append((xf, yf, zf))
                    fas.append((dy * dz, 0.0, 0.0))
                    bcs.append(0)
                else:
                    o = cid(0, j, k) if i == 0 else cid(nx - 1, j, k)
                    sgn = -1.0 if i == 0 else 1.0
                    owners.append(o)
                    nbrs.append(-1)
                    fcs.append((xf, yf, zf))
                    fas.append((sgn * dy * dz, 0.0, 0.0))
                    bcs.append(bc_tag_outer)
    # Y-faces
    for i in range(nx):
        xf = (i + 0.5) * dx - 0.5 * lx
        for j in range(ny + 1):
            yf = j * dy - 0.5 * ly
            for k in range(nz):
                zf = (k + 0.5) * dz - 0.5 * lz
                if 0 < j < ny:
                    owners.append(cid(i, j - 1, k))
                    nbrs.append(cid(i, j, k))
                    fcs.append((xf, yf, zf))
                    fas.append((0.0, dx * dz, 0.0))
                    bcs.append(0)
                else:
                    o = cid(i, 0, k) if j == 0 else cid(i, ny - 1, k)
                    sgn = -1.0 if j == 0 else 1.0
                    owners.append(o)
                    nbrs.append(-1)
                    fcs.append((xf, yf, zf))
                    fas.append((0.0, sgn * dx * dz, 0.0))
                    bcs.append(bc_tag_outer)
    # Z-faces
    for i in range(nx):
        xf = (i + 0.5) * dx - 0.5 * lx
        for j in range(ny):
            yf = (j + 0.5) * dy - 0.5 * ly
            for k in range(nz + 1):
                zf = k * dz - 0.5 * lz
                if 0 < k < nz:
                    owners.append(cid(i, j, k - 1))
                    nbrs.append(cid(i, j, k))
                    fcs.append((xf, yf, zf))
                    fas.append((0.0, 0.0, dx * dy))
                    bcs.append(0)
                else:
                    o = cid(i, j, 0) if k == 0 else cid(i, j, nz - 1)
                    sgn = -1.0 if k == 0 else 1.0
                    owners.append(o)
                    nbrs.append(-1)
                    fcs.append((xf, yf, zf))
                    fas.append((0.0, 0.0, sgn * dx * dy))
                    bcs.append(bc_tag_outer)

    return (
        np.array(owners, dtype=np.int64),
        np.array(nbrs, dtype=np.int64),
        cc,
        cv,
        np.array(fcs, dtype=np.float64),
        np.array(fas, dtype=np.float64),
        np.array(bcs, dtype=np.int32),
    )


def _build_spherical_shell_voxel_mesh(
    n: int = 12, radius: float = 1.0
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Builds a compact spherical-boundary voxel FVM mesh (outer faces tagged BC=3 DtN)."""
    h = 2.0 * radius / n
    grid = np.full((n, n, n), -1, dtype=np.int64)
    centres = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                x = -radius + (i + 0.5) * h
                y = -radius + (j + 0.5) * h
                z = -radius + (k + 0.5) * h
                if x * x + y * y + z * z <= radius * radius:
                    grid[i, j, k] = len(centres)
                    centres.append((x, y, z))
    cc = np.array(centres, dtype=np.float64)
    cv = np.full(len(centres), h**3, dtype=np.float64)

    owners, nbrs, fcs, fas, bcs = [], [], [], [], []
    dirs = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                c0 = int(grid[i, j, k])
                if c0 < 0:
                    continue
                x0, y0, z0 = cc[c0]
                for di, dj, dk in dirs:
                    ni, nj, nk = i + di, j + dj, k + dk
                    c1 = int(grid[ni, nj, nk]) if (0 <= ni < n and 0 <= nj < n and 0 <= nk < n) else -1
                    if c1 >= 0:
                        if c0 < c1:
                            owners.append(c0)
                            nbrs.append(c1)
                            fcs.append((x0 + 0.5 * di * h, y0 + 0.5 * dj * h, z0 + 0.5 * dk * h))
                            fas.append((di * h * h, dj * h * h, dk * h * h))
                            bcs.append(0)
                    else:
                        owners.append(c0)
                        nbrs.append(-1)
                        fcs.append((x0 + 0.5 * di * h, y0 + 0.5 * dj * h, z0 + 0.5 * dk * h))
                        fas.append((di * h * h, dj * h * h, dk * h * h))
                        bcs.append(3)  # kBcSphereOuterDtN

    return (
        np.array(owners, dtype=np.int64),
        np.array(nbrs, dtype=np.int64),
        cc,
        cv,
        np.array(fcs, dtype=np.float64),
        np.array(fas, dtype=np.float64),
        np.array(bcs, dtype=np.int32),
    )


def test_gate_5a1_abi_port_hamiltonian_and_ipc() -> None:
    """Gate 5A-1: C-ABI sizes, Watt-exact Dirac ports, and IPC capabilities."""
    assert ctypes.sizeof(SolverPhase5aMhdConfigC) == PHASE5A_MHD_CONFIG_SIZE_BYTES
    assert ctypes.sizeof(SolverPhase5aBatteryConfigC) == PHASE5A_BATTERY_CONFIG_SIZE_BYTES
    assert ctypes.sizeof(SolverPhase5aElectrolyzerConfigC) == PHASE5A_ELECTROLYZER_CONFIG_SIZE_BYTES

    ph_audit = audit_all_port_hamiltonian_contracts()
    assert "electrolyzer_electrochem" in PORT_HAMILTONIAN_INTERFACES
    assert "electrochem_molar" in PORT_HAMILTONIAN_INTERFACES
    assert ph_audit["electrolyzer_electrochem"] is True
    assert ph_audit["electrochem_molar"] is True

    caps = get_physics_capabilities()
    assert caps["native_solver_available"] is True
    assert "phase5a_em_electrochem" in caps["modules"]
    assert "FREE_MHD_DTN" in caps["modules"]["phase5a_em_electrochem"]["mhd_modes"]
    assert "KOOPMAN_TDFN" in caps["modules"]["phase5a_em_electrochem"]["battery_modes"]


def test_gate_5a2_skewed_low_rm_mhd_and_hodge() -> None:
    """Gate 5A-2: Skewed 3D Low-Rm A-phi + 2-Pass Hodge enforces div(B) < 1e-13."""
    own, nbr, cc, cv, fc, fa, bc = _build_skewed_hex_mesh(6, 6, 4, skew=0.14, bc_tag_outer=2)
    nc = cc.shape[0]
    u = np.zeros((nc, 3), dtype=np.float64)
    u[:, 0] = 1.0 - 4.0 * cc[:, 1] ** 2
    b_ext = np.zeros((nc, 3), dtype=np.float64)
    b_ext[:, 1] = 1.5
    b_ext[:, 0] = 0.2 * np.cos(2.0 * math.pi * cc[:, 0])  # non-solenoidal inside, zero net boundary flux

    solver = Phase5aEmElectrochemSolver()
    cfg = Phase5aMhdConfig(mode=Phase5aMhdMode.LOW_RM_APHI_HODGE, sigma_elec=1.0e5, mu0=1.0)
    res = solver.solve_mhd_free_dtn(
        own, nbr, cc, cv, fc, fa, cfg, face_bc_tag=bc, u_cell=u, b_ext_cell=b_ext
    )
    assert res["max_div_b"] < 1e-13
    assert res["total_joule_w"] > 0.0
    assert np.all(np.isfinite(res["B"]))
    assert np.all(np.isfinite(res["lorentz"]))
    # Verify pointwise Joule identity Q == |J|^2 / sigma
    q_check = np.sum(res["J"] ** 2, axis=1) / cfg.sigma_elec
    assert np.max(np.abs(res["q_joule"] - q_check)) < 1e-10 * np.max(q_check)


def test_gate_5a3_freemhd_spherical_dtn_beats_dirichlet() -> None:
    """Gate 5A-3: Spherical FreeMHD DtN (L_max=6) vastly outperforms Dirichlet A=0."""
    own, nbr, cc, cv, fc, fa, bc = _build_spherical_shell_voxel_mesh(n=12, radius=1.0)
    nc = cc.shape[0]
    # Compact azimuthal loop current inside r < 0.45 -> dipole-like exterior A ~ (m x r) / (4*pi*r^3)
    j_ext = np.zeros((nc, 3), dtype=np.float64)
    r_xy = np.sqrt(cc[:, 0] ** 2 + cc[:, 1] ** 2)
    r = np.linalg.norm(cc, axis=1)
    mask = (r < 0.42) & (r_xy > 1e-8)
    j_phi = np.where(mask, 20.0 * (1.0 - (r / 0.42) ** 2) ** 2, 0.0)
    j_ext[mask, 0] = -j_phi[mask] * (cc[mask, 1] / r_xy[mask])
    j_ext[mask, 1] = +j_phi[mask] * (cc[mask, 0] / r_xy[mask])

    solver = Phase5aEmElectrochemSolver()
    res_dtn = solver.solve_mhd_free_dtn(
        own, nbr, cc, cv, fc, fa,
        Phase5aMhdConfig(mode=Phase5aMhdMode.FREE_MHD_DTN, dtn_l_max=6, mu0=1.0, sigma_elec=1.0),
        face_bc_tag=bc, j_ext_cell=j_ext,
    )
    res_dir = solver.solve_mhd_free_dtn(
        own, nbr, cc, cv, fc, fa,
        Phase5aMhdConfig(mode=Phase5aMhdMode.LOW_RM_APHI_HODGE, dtn_l_max=6, mu0=1.0, sigma_elec=1.0),
        face_bc_tag=bc, j_ext_cell=j_ext,
    )
    assert res_dtn["dtn_r_eff"] > 0.9
    assert res_dtn["max_div_b"] < 1e-13

    # Exact discrete Biot-Savart reference A(x) = (mu0 / 4*pi) * sum_j J_j V_j / |x - x_j|
    src_idx = np.where(mask)[0]
    shell_idx = np.where((r > 0.68) & (r < 0.95))[0]
    a_exact = np.zeros((len(shell_idx), 3), dtype=np.float64)
    for k, ci in enumerate(shell_idx):
        diff = cc[ci] - cc[src_idx]
        dist = np.linalg.norm(diff, axis=1)
        a_exact[k] = (1.0 / (4.0 * math.pi)) * np.sum(
            (j_ext[src_idx] * cv[src_idx, None]) / dist[:, None], axis=0
        )

    err_dtn = np.linalg.norm(res_dtn["A_vec"][shell_idx] - a_exact) / np.linalg.norm(a_exact)
    err_dir = np.linalg.norm(res_dir["A_vec"][shell_idx] - a_exact) / np.linalg.norm(a_exact)
    assert err_dtn < 0.12
    assert err_dir > 3.0 * err_dtn  # DtN dramatically outperforms homogeneous Dirichlet


def test_gate_5a4_imex_mhd_low_mach_real_gas_and_supersonic() -> None:
    """Gate 5A-4: All-Mach IMEX-MHD at Ma=1e-3 (dt >> dt_ac), Real-Gas EOS & Ma=1.5."""
    own, nbr, cc, cv, fc, fa, bc = _build_skewed_hex_mesh(8, 4, 4, lx=1.0, ly=0.5, lz=0.5)
    nc = cc.shape[0]
    solver = Phase5aEmElectrochemSolver()

    # 1. Low-Mach standing Alfven wave with Noble-Abel EOS & acoustic CFL >> 1
    rho = np.ones(nc, dtype=np.float64)
    p = np.full(nc, 1.0e5, dtype=np.float64)  # c_s ~ 408 m/s -> acoustic CFL > 30!
    u = np.zeros((nc, 3), dtype=np.float64)
    u[:, 1] = 0.05 * np.sin(2.0 * math.pi * cc[:, 0])
    b = np.zeros((nc, 3), dtype=np.float64)
    b[:, 0] = 1.0
    b[:, 1] = 0.02 * np.cos(2.0 * math.pi * cc[:, 0])

    res_na = solver.step_mhd_imex(
        own, nbr, cc, cv, fc, fa, rho, u, p, b,
        Phase5aMhdConfig(
            mode=Phase5aMhdMode.IMEX_MHD, eos_type=Phase5aEosType.NOBLE_ABEL,
            b_cov=0.05, dt=0.01, n_steps=4, mu0=1.0,
        ),
        face_bc_tag=bc,
    )
    assert res_na["max_div_b"] < 1e-13
    assert res_na["min_pressure"] > 0.0
    assert res_na["min_density"] > 0.0
    assert res_na["max_cfl_acoustic"] > 10.0

    # 2. Van der Waals EOS positivity
    res_vdw = solver.step_mhd_imex(
        own, nbr, cc, cv, fc, fa, rho, u, p, b,
        Phase5aMhdConfig(
            mode=Phase5aMhdMode.IMEX_MHD, eos_type=Phase5aEosType.VAN_DER_WAALS,
            b_cov=0.02, a_vdw=10.0, dt=0.005, n_steps=2, mu0=1.0,
        ),
        face_bc_tag=bc,
    )
    assert res_vdw["min_pressure"] > 0.0
    assert res_vdw["max_div_b"] < 1e-13

    # 3. Supersonic regime Ma ~ 1.5 exercising Porting Fix 2 (advective pressure flux)
    u_sup = np.zeros((nc, 3), dtype=np.float64)
    u_sup[:, 0] = 2.0  # c_s = sqrt(5/3 * 1.0 / 1.0) = 1.29 -> Ma = 1.55
    p_sup = np.full(nc, 1.0, dtype=np.float64) + 0.05 * np.cos(2.0 * math.pi * cc[:, 0])
    res_sup = solver.step_mhd_imex(
        own, nbr, cc, cv, fc, fa, rho, u_sup, p_sup, b,
        Phase5aMhdConfig(
            mode=Phase5aMhdMode.IMEX_MHD, eos_type=Phase5aEosType.IDEAL_GAS,
            enable_supersonic_adv=True, dt=0.005, n_steps=3, mu0=1.0,
        ),
        face_bc_tag=bc,
    )
    assert res_sup["min_pressure"] > 0.0
    assert res_sup["max_div_b"] < 1e-13
    assert np.all(np.isfinite(res_sup["U"]))


def test_gate_5a5_battery_koopman_vs_400cv_and_ros2_runaway() -> None:
    """Gate 5A-5: Koopman ROM vs 400-CV SDIRK2 (<3mV), ROS2 energy (<1e-12) & Handoff."""
    solver = Phase5aEmElectrochemSolver()

    res_koop = solver.run_battery_tdfn(
        Phase5aBatteryConfig(
            mode=Phase5aBatteryMode.KOOPMAN_TDFN, n_koopman_modes=10,
            n_steps=40, dt=2.0, c_rate=2.0, t_init_k=298.15,
        )
    )
    res_fvm = solver.run_battery_tdfn(
        Phase5aBatteryConfig(
            mode=Phase5aBatteryMode.SDIRK2_400CV_TDFN, n_radial_cv=400,
            n_steps=40, dt=2.0, c_rate=2.0, t_init_k=298.15,
        )
    )
    max_v_diff_mv = float(np.max(np.abs(res_koop["v_term"] - res_fvm["v_term"])) * 1000.0)
    assert max_v_diff_mv < 3.0
    assert res_koop["solid_diff_ms"] < res_fvm["solid_diff_ms"]

    # Standalone adiabatic ROS2 Hatchard-Spotnitz oven test (T0 = 423.15 K)
    res_ros = solver.run_battery_tdfn(
        Phase5aBatteryConfig(
            mode=Phase5aBatteryMode.ROS2_RUNAWAY, n_steps=50, dt=25.0,
            t_init_k=423.15, q_ext_w_m3=0.0, rtol_ros2=1e-6,
        )
    )
    assert res_ros["runaway_triggered"] is True
    assert res_ros["max_t_k"] > 700.0  # genuine thermal runaway excursion
    assert res_ros["runaway_energy_rel_err"] < 1e-12

    # Coupled TDFN -> ROS2 handoff under high abuse heat source
    res_cpl = solver.run_battery_tdfn(
        Phase5aBatteryConfig(
            mode=Phase5aBatteryMode.COUPLED_TDFN_RUNAWAY, n_koopman_modes=10,
            n_steps=40, dt=5.0, c_rate=2.0, t_init_k=355.0, t_ambient_k=355.0,
            h_conv=0.0, q_ext_w_m3=2.0e6, t_runaway_onset_k=363.15,
        )
    )
    assert res_cpl["runaway_triggered"] is True
    assert res_cpl["ros2_steps_taken"] > 0
    assert res_cpl["max_t_k"] > 450.0


def test_gate_5a6_electrolyzer_pemfc_leverett_and_bubble_ablation() -> None:
    """Gate 5A-6: PEMWE/PEMFC I-V monotonicity, Faraday exactness, Leverett-J & bubbles."""
    solver = Phase5aEmElectrochemSolver()
    j_pts = np.array([500.0, 2000.0, 6000.0, 12000.0, 18000.0], dtype=np.float64)

    res_we = solver.eval_electrolyzer_polarization(
        j_pts,
        Phase5aElectrolyzerConfig(
            cell_mode=Phase5aElectrolyzerMode.PEM_ELECTROLYZER,
            enable_bubble_blockage=True, theta_contact_deg=65.0, s_channel=0.88,
        ),
    )
    res_we_nobub = solver.eval_electrolyzer_polarization(
        j_pts,
        Phase5aElectrolyzerConfig(
            cell_mode=Phase5aElectrolyzerMode.PEM_ELECTROLYZER,
            enable_bubble_blockage=False, theta_contact_deg=65.0, s_channel=0.88,
        ),
    )
    assert res_we["max_faraday_stoich_err"] < 1e-13
    assert np.all(np.diff(res_we["v_cell"]) > 0.0)  # PEMWE voltage rises with j
    assert res_we["v_cell"][-1] > res_we_nobub["v_cell"][-1] + 0.05  # bubble blockage increases V
    assert res_we["s_l_cl"][-1] < 0.88  # anode water consumption lowers CL saturation

    res_fc = solver.eval_electrolyzer_polarization(
        j_pts,
        Phase5aElectrolyzerConfig(
            cell_mode=Phase5aElectrolyzerMode.PEM_FUEL_CELL,
            enable_bubble_blockage=True, theta_contact_deg=115.0, s_channel=0.15,
        ),
    )
    assert res_fc["max_faraday_stoich_err"] < 1e-13
    assert np.all(np.diff(res_fc["v_cell"]) < 0.0)  # PEMFC voltage drops with j
    assert res_fc["s_l_cl"][-1] > 0.15  # cathode water production raises CL saturation


def test_gate_5a7_four_gather_cuda_kernels_parity() -> None:
    """Gate 5A-7: All 4 zero-atomic Gather-Only FP64 kernels pass < 1e-12 parity."""
    solver = Phase5aEmElectrochemSolver()
    res = solver.verify_cuda_parity(n_cells=1024)
    assert len(res["kernels"]) == 4
    for name, stats in res["kernels"].items():
        assert stats["max_err"] < 1e-12, f"Kernel {name} parity error {stats['max_err']}"
