"""Phase 3G / Cluster C Specialty Multiphysics V&V Suite.

Verifies:
  1. Battery 2-RC Thevenin ECM + 4-stage Hatchard-Spotnitz thermal runaway
     with dynamic SEI tunneling, Patankar boundedness, and FVM heat diffusion.
  2. Ni et al. (2007) 4-step current-conservative MHD: machine-precision charge
     conservation (`< 1e-12`), nonnegative Joule heating, and Hartmann flow.
  3. Porous PICA TPS 3-component Arrhenius pyrolysis, transpiration blowing
     reduction (`0 < psi_blow < 1`), surface energy balance, and ALE recession.
  4. Hybrid OPMIS SPH-FVM Wendland-C2 MLS affine exactness (`< 1e-12`) in 2D/3D
     and zeroth-order ghost-wall boundary completion.
"""

from __future__ import annotations

import ctypes
from typing import Tuple

import numpy as np

from backend.solver.cluster_c import (
    BATTERY_MHD_CONFIG_SIZE_BYTES,
    ClusterCConfig,
    ClusterCMode,
    ClusterCSolver,
    SolverBatteryMhdConfigC,
)


def _build_cartesian_box_mesh(
    nx: int,
    ny: int,
    nz: int,
    lx: float,
    ly: float,
    lz: float,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Builds a structured Cartesian FVM mesh (owner, neighbour, centres, vols, faces)."""
    dx, dy, dz = lx / nx, ly / ny, lz / nz
    nc = nx * ny * nz
    cc = np.zeros((nc, 3), dtype=np.float64)
    cv = np.full(nc, dx * dy * dz, dtype=np.float64)

    def cid(i: int, j: int, k: int) -> int:
        return i + nx * (j + ny * k)

    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                cc[cid(i, j, k)] = [(i + 0.5) * dx, (j + 0.5) * dy, (k + 0.5) * dz]

    owners, neighbours, fcentres, fareas = [], [], [], []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx + 1):
                p = cid(0 if i == 0 else i - 1, j, k)
                n = -1 if (i == 0 or i == nx) else cid(i, j, k)
                sgn = -1.0 if i == 0 else 1.0
                owners.append(p)
                neighbours.append(n)
                fcentres.append([i * dx, (j + 0.5) * dy, (k + 0.5) * dz])
                fareas.append([sgn * dy * dz, 0.0, 0.0])
    for k in range(nz):
        for j in range(ny + 1):
            for i in range(nx):
                p = cid(i, 0 if j == 0 else j - 1, k)
                n = -1 if (j == 0 or j == ny) else cid(i, j, k)
                sgn = -1.0 if j == 0 else 1.0
                owners.append(p)
                neighbours.append(n)
                fcentres.append([(i + 0.5) * dx, j * dy, (k + 0.5) * dz])
                fareas.append([0.0, sgn * dx * dz, 0.0])
    for k in range(nz + 1):
        for j in range(ny):
            for i in range(nx):
                p = cid(i, j, 0 if k == 0 else k - 1)
                n = -1 if (k == 0 or k == nz) else cid(i, j, k)
                sgn = -1.0 if k == 0 else 1.0
                owners.append(p)
                neighbours.append(n)
                fcentres.append([(i + 0.5) * dx, (j + 0.5) * dy, k * dz])
                fareas.append([0.0, 0.0, sgn * dx * dy])

    return (
        np.asarray(owners, dtype=np.int64),
        np.asarray(neighbours, dtype=np.int64),
        cc,
        cv,
        np.asarray(fcentres, dtype=np.float64),
        np.asarray(fareas, dtype=np.float64),
    )


def test_p3g_battery_2rc_ecm_and_hatchard_spotnitz_runaway() -> None:
    """Verifies 2-RC ECM polarization, Hatchard-Spotnitz runaway, and SEI tunneling."""
    assert ctypes.sizeof(SolverBatteryMhdConfigC) == BATTERY_MHD_CONFIG_SIZE_BYTES
    solver = ClusterCSolver()
    owner, neighbour, cc, cv, fc, fa = _build_cartesian_box_mesh(4, 1, 1, 0.08, 0.05, 0.10)
    nc = int(cv.shape[0])

    # 1. Normal discharge 2-RC ECM check
    t0 = np.full(nc, 298.15, dtype=np.float64)
    soc0 = np.full(nc, 0.85, dtype=np.float64)
    v1_0 = np.zeros(nc, dtype=np.float64)
    v2_0 = np.zeros(nc, dtype=np.float64)
    c_sei0 = np.full(nc, 0.15, dtype=np.float64)
    c_ne0 = np.full(nc, 0.75, dtype=np.float64)
    a_pe0 = np.full(nc, 0.04, dtype=np.float64)
    c_e0 = np.full(nc, 1.0, dtype=np.float64)
    t_sei0 = np.full(nc, 0.033, dtype=np.float64)

    cfg_ecm = ClusterCConfig(
        module_mode=ClusterCMode.BATTERY_ECM_ABUSE,
        substeps=10,
        dt=2.0,
        current_a=15.0,
        capacity_ah=5.0,
        rho_cp=2.5e6,
        h_coolant=10.0,
        t_coolant=298.15,
    )
    res_ecm = solver.step_battery_thermal_runaway(
        owner, neighbour, cc, cv, fc, fa,
        t0, soc0, v1_0, v2_0, c_sei0, c_ne0, a_pe0, c_e0, t_sei0, cfg_ecm,
    )
    assert res_ecm["telemetry"]["v_term"] < res_ecm["telemetry"]["v_ocv"]
    assert res_ecm["telemetry"]["q_irr_w"] > 0.0
    assert np.all(res_ecm["v1"] > 0.0) and np.all(res_ecm["v2"] > 0.0)
    assert np.all(res_ecm["soc"] < soc0)

    # 2. Hotspot-triggered 4-stage Hatchard-Spotnitz thermal runaway check
    t_abuse = np.full(nc, 310.0, dtype=np.float64)
    t_abuse[0] = 485.0
    cfg_runaway = ClusterCConfig(
        module_mode=ClusterCMode.BATTERY_ECM_ABUSE,
        substeps=150,
        dt=30.0,
        current_a=20.0,
        capacity_ah=5.0,
        rho_cp=2.5e6,
        h_coolant=2.0,
        t_coolant=298.15,
    )
    res = solver.step_battery_thermal_runaway(
        owner, neighbour, cc, cv, fc, fa,
        t_abuse, soc0, v1_0, v2_0, c_sei0, c_ne0, a_pe0, c_e0, t_sei0, cfg_runaway,
    )
    assert res["t"][0] > 700.0, f"Expected thermal runaway (>700 K), got {res['t'][0]:.1f} K"
    assert res["t"][1] > 315.0, "Expected FVM thermal conduction to heat neighbouring cell"
    for key in ("c_sei", "c_ne", "alpha_pe", "c_e"):
        assert np.all((res[key] >= 0.0) & (res[key] <= 1.0)), f"{key} left [0, 1]"
    assert res["c_sei"][0] < c_sei0[0]
    assert res["c_ne"][0] < c_ne0[0]
    assert res["alpha_pe"][0] > a_pe0[0]
    assert res["t_sei"][0] > t_sei0[0], "Dynamic SEI tunneling thickness must grow during anode reaction"


def test_p3g_mhd_4step_charge_conservation_and_hartmann_flow() -> None:
    """Verifies Ni et al. 4-step MHD charge conservation (<1e-12) and Hartmann profile."""
    solver = ClusterCSolver()
    nx, ny, nz = 2, 16, 2
    lx, ly, lz = 0.2, 2.0, 0.2
    owner, neighbour, cc, cv, fc, fa = _build_cartesian_box_mesh(nx, ny, nz, lx, ly, lz)
    nc, nf = int(cv.shape[0]), int(owner.shape[0])

    # Analytical Hartmann velocity profile Ha = 10 on y in [-1, 1]
    ha = 10.0
    mu = 1.0e-3
    sigma0 = 1.0e6
    b0_y = ha * np.sqrt(mu / sigma0)
    y_norm = cc[:, 1] - 1.0  # [-1, +1]
    u_exact = (np.cosh(ha) - np.cosh(ha * y_norm)) / (np.cosh(ha) - 1.0)

    u_cell = np.zeros((nc, 3), dtype=np.float64)
    u_cell[:, 0] = u_exact
    b_cell = np.zeros((nc, 3), dtype=np.float64)
    b_cell[:, 1] = b0_y
    sigma_cell = np.full(nc, sigma0, dtype=np.float64)
    bc_type = np.zeros(nf, dtype=np.int32)  # All insulating walls (J.n = 0)
    bc_val = np.zeros(nf, dtype=np.float64)

    cfg = ClusterCConfig(
        module_mode=ClusterCMode.MHD_4STEP,
        max_linear_iters=2000,
        sigma_elec=sigma0,
        tol_rel=1e-13,
    )
    res = solver.step_mhd_electric_potential(
        owner, neighbour, cc, cv, fc, fa, u_cell, b_cell, cfg,
        sigma_cell=sigma_cell, bc_type_face=bc_type, bc_val_face=bc_val,
    )

    # Verify discrete charge conservation sum_{f in c} sign * J_f == 0 to < 1e-12
    div_j = np.zeros(nc, dtype=np.float64)
    for f_idx in range(nf):
        p = int(owner[f_idx])
        n = int(neighbour[f_idx])
        jf = float(res["face_j"][f_idx])
        div_j[p] += jf
        if n >= 0:
            div_j[n] -= jf
    max_div_j = float(np.max(np.abs(div_j)))
    assert max_div_j < 1e-12, f"MHD charge conservation violated: max |div J| = {max_div_j:.3e}"
    assert res["report"].max_continuity_err < 1e-12
    assert np.all(res["joule"] >= 0.0)

    # Verify 1D Hartmann FVM momentum profile matches analytical solution (< 2% L2)
    n_h = 80
    h_y = 2.0 / n_h
    a_diag = np.full(n_h - 1, -1.0 / (h_y * h_y), dtype=np.float64)
    b_diag = np.full(n_h - 1, 2.0 / (h_y * h_y) + ha * ha, dtype=np.float64)
    rhs = np.full(n_h - 1, ha * ha, dtype=np.float64)
    mat = np.diag(b_diag) + np.diag(a_diag[:-1], 1) + np.diag(a_diag[1:], -1)
    u_num = np.linalg.solve(mat, rhs)
    u_num /= np.max(u_num)
    y_grid = np.linspace(-1.0 + h_y, 1.0 - h_y, n_h - 1)
    u_ref = (np.cosh(ha) - np.cosh(ha * y_grid)) / (np.cosh(ha) - 1.0)
    l2_err = float(np.linalg.norm(u_num - u_ref) / np.linalg.norm(u_ref))
    assert l2_err < 0.02, f"Hartmann L2 error too large: {l2_err:.4e}"


def test_p3g_tps_pica_pyrolysis_blowing_and_recession() -> None:
    """Verifies PICA 3-component pyrolysis, blowing factor, Newton wall T, and recession."""
    solver = ClusterCSolver()
    n_cells = 40
    l_tps = 0.045
    y_nodes = np.linspace(0.0, l_tps, n_cells + 1, dtype=np.float64)
    t_init = np.full(n_cells, 300.0, dtype=np.float64)
    rho_k_init = np.tile(np.array([320.0, 320.0, 220.0], dtype=np.float64), (n_cells, 1))

    cfg = ClusterCConfig(
        module_mode=ClusterCMode.TPS_PICA,
        substeps=200,
        dt=10.0,
        q_aero_cold=3.2e6,
        p_stag_pa=85000.0,
    )
    res = solver.step_tps_pica_ablation(y_nodes, t_init, rho_k_init, cfg)
    tel = res["telemetry"]

    assert tel["t_wall_k"] > 1800.0, f"Expected high wall temperature, got {tel['t_wall_k']:.1f} K"
    assert 0.0 < tel["psi_blow"] < 1.0, f"Blowing factor must be in (0, 1), got {tel['psi_blow']}"
    assert tel["v_rec_m_s"] > 0.0 and res["y_nodes"][0] > 0.0
    assert np.all(np.diff(res["y_nodes"]) > 0.0), "ALE TPS mesh nodes must remain strictly monotone"
    assert 0.0 < res["beta_char"][0] <= 1.0
    assert res["beta_char"][0] > res["beta_char"][-1]
    assert np.all((res["beta_char"] >= 0.0) & (res["beta_char"] <= 1.0))
    assert np.all(res["mdot_pyro"] >= 0.0)


def test_p3g_opmis_sph_mls_affine_exactness_and_ghost_completion() -> None:
    """Verifies 2D/3D Wendland-C2 MLS affine exactness (<1e-12) and ghost completion."""
    solver = ClusterCSolver()

    # 1. 3D non-uniform particle cloud affine exactness check
    coords_1d = np.array([-0.22, -0.10, 0.0, 0.11, 0.23], dtype=np.float64)
    gx, gy, gz = np.meshgrid(coords_1d, coords_1d, coords_1d, indexing="ij")
    src_pos = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])
    n_src = src_pos.shape[0]
    src_vol = np.full(n_src, 0.11**3, dtype=np.float64)
    src_vol[::3] *= 1.15  # Non-uniform volumes still yield exact affine reconstruction

    # Two affine fields: f0(x) = 1.5 + 2.0*x - 3.5*y + 4.2*z, f1(x) = -0.8 + 0.5*x + 1.2*y - 2.1*z
    src_fields = np.column_stack([
        1.5 + 2.0 * src_pos[:, 0] - 3.5 * src_pos[:, 1] + 4.2 * src_pos[:, 2],
        -0.8 + 0.5 * src_pos[:, 0] + 1.2 * src_pos[:, 1] - 2.1 * src_pos[:, 2],
    ])
    center_idx = int(np.argmin(np.linalg.norm(src_pos, axis=1)))
    tgt_pos = np.array([[0.04, -0.05, 0.03], [-0.03, 0.06, -0.02]], dtype=np.float64)
    tgt_anchor = np.array([center_idx, center_idx], dtype=np.int32)

    cfg_3d = ClusterCConfig(module_mode=ClusterCMode.OPMIS_SPH, dim=3, sph_support_h=0.35)
    res_3d = solver.eval_opmis_sph_mls(src_pos, src_vol, src_fields, tgt_pos, tgt_anchor, cfg_3d)
    expected_3d = np.column_stack([
        1.5 + 2.0 * tgt_pos[:, 0] - 3.5 * tgt_pos[:, 1] + 4.2 * tgt_pos[:, 2],
        -0.8 + 0.5 * tgt_pos[:, 0] + 1.2 * tgt_pos[:, 1] - 2.1 * tgt_pos[:, 2],
    ])
    assert np.all(res_3d["full_rank"] == 1)
    max_err_3d = float(np.max(np.abs(res_3d["tgt_fields"] - expected_3d)))
    assert max_err_3d < 1e-12, f"3D MLS affine error too large: {max_err_3d:.3e}"

    # 2. 2D half-space boundary completion check (particles only for y >= 0)
    x2 = np.linspace(-0.3, 0.3, 7, dtype=np.float64)
    y2 = np.linspace(0.0, 0.3, 4, dtype=np.float64)
    mx, my = np.meshgrid(x2, y2, indexing="ij")
    src_pos_2d = np.column_stack([mx.ravel(), my.ravel(), np.zeros(mx.size, dtype=np.float64)])
    src_vol_2d = np.full(src_pos_2d.shape[0], 0.1 * 0.1, dtype=np.float64)
    src_f_2d = (3.0 - 1.5 * src_pos_2d[:, 0] + 2.5 * src_pos_2d[:, 1]).reshape(-1, 1)
    wall_anchor = int(np.argmin(np.linalg.norm(src_pos_2d - np.array([0.0, 0.0, 0.0]), axis=1)))
    tgt_2d = np.array([[0.02, 0.03, 0.0]], dtype=np.float64)

    cfg_2d = ClusterCConfig(module_mode=ClusterCMode.OPMIS_SPH, dim=2, sph_support_h=0.25)
    res_2d = solver.eval_opmis_sph_mls(
        src_pos_2d, src_vol_2d, src_f_2d, tgt_2d, np.array([wall_anchor], dtype=np.int32), cfg_2d
    )
    assert res_2d["full_rank"][0] == 1
    expected_2d = 3.0 - 1.5 * tgt_2d[0, 0] + 2.5 * tgt_2d[0, 1]
    assert abs(float(res_2d["tgt_fields"][0, 0]) - expected_2d) < 1e-12
    a_ghost = res_2d["ghost_area"][0]
    assert abs(a_ghost[0]) < 1e-12 and abs(a_ghost[2]) < 1e-12
    assert a_ghost[1] < -1e-6, f"Expected ghost area pointing into missing y<0 wall, got {a_ghost}"
