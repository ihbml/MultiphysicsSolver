"""Phase 5D Quantitative Verification Gates (5D-1 .. 5D-6).

Covers:
  - Gate 5D-1: C-ABI struct layout, Port-Hamiltonian Dirac ports & IPC schema
  - Gate 5D-2: 4-Regime Messinger/Myers Icing (Rime & Glaze) + Gather-Only Runback
  - Gate 5D-3: All-Knudsen AP-DUGKS Knudsen Minimum + 4x4 Gram Conservation + Hybrid Kn_GLL
  - Gate 5D-4: 1D Charring-Pyrolysis Ablation + Mickley Blowing + Analytical Steady-State
  - Gate 5D-5: Anisotropic LTNE/HEX, Monolithic Terzaghi-Biot (+ Undrained Stab) & Vibroacoustics
  - Gate 5D-6: 4x Zero-Atomic Gather-Only FP64 CUDA Kernels vs. CPU Parity
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.ipc.multiphysics_ipc import get_physics_capabilities
from backend.solver.multiphysics_pipeline import (
    PORT_HAMILTONIAN_INTERFACES,
    audit_all_port_hamiltonian_contracts,
    verify_port_hamiltonian_power_pair,
)
from backend.solver.phase5d_special_physics import (
    Phase5dBiotVibroConfig,
    Phase5dBiotVibroMode,
    Phase5dDugksAblationConfig,
    Phase5dDugksMode,
    Phase5dIcingConfig,
    Phase5dIcingRegime,
    run_phase5d_ablation,
    run_phase5d_biot_vibro,
    run_phase5d_icing,
    run_phase5d_vdugks,
    verify_phase5d_cuda_parity,
)
from tools.abi_gen import verify_solver_abi_against_schema


# ---------------------------------------------------------------------------
# Gate 5D-1: ABI, Port-Hamiltonian Dirac Ports & IPC Discovery
# ---------------------------------------------------------------------------
def test_gate_5d1_abi_dirac_ports_and_ipc() -> None:
    abi_res = verify_solver_abi_against_schema(require_dll=True)
    assert abi_res["native_checked"] is True
    for name in ("biot_poroelastic", "vibroacoustic_fsi"):
        assert name in PORT_HAMILTONIAN_INTERFACES
        spec = PORT_HAMILTONIAN_INTERFACES[name]
        assert verify_port_hamiltonian_power_pair(spec["effort_dim"], spec["flow_dim"])
    assert all(audit_all_port_hamiltonian_contracts().values())

    caps = get_physics_capabilities()
    assert caps["native_solver_available"] is True
    assert "phase5d_special_physics" in caps["modules"]
    assert caps["all_port_hamiltonian_valid"] is True


# ---------------------------------------------------------------------------
# Gate 5D-2: 4-Regime Messinger/Myers Icing + Gather-Only Runback CSR
# ---------------------------------------------------------------------------
def test_gate_5d2_icing_rime_glaze_and_runback() -> None:
    n = 12
    area = np.full(n, 0.005, dtype=np.float64)
    h_c = np.linspace(260.0, 140.0, n)
    beta = np.linspace(0.75, 0.10, n)
    # 1D downstream chain CSR: face i receives 100% of runback from face i-1.
    up_row_ptr = [0] + list(range(0, n))
    up_col_idx = list(range(0, n - 1))
    up_frac = [1.0] * (n - 1)

    # Case A: Cold Rime (-20 C) -> f == 1.0, m_rb == 0, T_s < 273.15 K.
    cfg_rime = Phase5dIcingConfig(
        t_inf_k=253.15, t_sub_k=253.15, v_inf_m_s=75.0, lwc_kg_m3=4e-4, dt_accretion=120.0
    )
    res_rime = run_phase5d_icing(
        area, h_c, beta, cfg_rime, up_row_ptr=up_row_ptr, up_col_idx=up_col_idx, up_frac=up_frac
    )
    assert res_rime["max_mass_rel_err"] < 1e-13
    assert res_rime["max_enthalpy_rel_err"] < 1e-13
    assert np.all(res_rime["regime"] == int(Phase5dIcingRegime.RIME))
    assert np.allclose(res_rime["f_freeze"], 1.0, atol=1e-12)
    assert np.all(res_rime["t_surf"] < 273.15)
    assert res_rime["max_b_ice_m"] > 1e-4
    assert 0.0 < res_rime["langmuir_beta_stag"] <= 1.0

    # Case B: Warm Glaze (-3 C) -> 0 < f < 1, T_s == 273.15 K, positive runback.
    cfg_glaze = Phase5dIcingConfig(
        t_inf_k=270.15, t_sub_k=270.15, v_inf_m_s=90.0, lwc_kg_m3=8e-4,
        h_sub=15.0, dt_accretion=120.0, n_sweeps=16,
    )
    res_glaze = run_phase5d_icing(
        area, h_c, beta, cfg_glaze, up_row_ptr=up_row_ptr, up_col_idx=up_col_idx, up_frac=up_frac
    )
    assert res_glaze["max_mass_rel_err"] < 1e-13
    assert res_glaze["max_enthalpy_rel_err"] < 1e-13
    assert res_glaze["n_glaze_faces"] >= 1
    assert res_glaze["total_runback_out_kg_s"] > 0.0
    assert res_glaze["max_b_ice_m"] > 0.0


# ---------------------------------------------------------------------------
# Gate 5D-3: All-Knudsen AP-DUGKS Knudsen Minimum & Hybrid Kn_GLL Switcher
# ---------------------------------------------------------------------------
def test_gate_5d3_ap_dugks_knudsen_minimum_and_hybrid() -> None:
    q_vals = {}
    for kn in (0.1, 1.0, 10.0):
        cfg = Phase5dDugksAblationConfig(
            mode=Phase5dDugksMode.AP_DUGKS_POISEUILLE,
            nx_gh=8,
            ny_half=16,
            n_steps=4000,
            knudsen=kn,
            a_x_drive=1.0,
            kn_switch_hi=0.15,
        )
        res = run_phase5d_vdugks(ny_cells=32, cfg=cfg)
        assert res["max_gram_mass_err"] < 1e-13
        assert res["max_gram_energy_err"] < 1e-13
        assert res["hybrid_flux_continuity_err"] < 1e-11
        assert np.all(np.isfinite(res["ux"]))
        q_vals[kn] = res["mass_flow_Q"]
        if kn == 0.1:
            assert res["hybrid_ram_savings_pct"] > 0.0

    # Classical Cercignani Knudsen minimum: Q(0.1) > Q(1.0) < Q(10.0).
    assert q_vals[0.1] > q_vals[1.0], f"Expected Q(0.1) > Q(1.0), got {q_vals}"
    assert q_vals[10.0] > q_vals[1.0], f"Expected Q(10.0) > Q(1.0), got {q_vals}"


# ---------------------------------------------------------------------------
# Gate 5D-4: 1D Charring-Pyrolysis Ablation + Mickley Blowing + SEB
# ---------------------------------------------------------------------------
def test_gate_5d4_charring_pyrolysis_ablation() -> None:
    cfg = Phase5dDugksAblationConfig(
        mode=Phase5dDugksMode.CHARRING_ABLATION,
        n_steps=150,
        dt=0.5,
        t_wall_k=300.0,
        rho_virgin=1450.0,
        rho_char=1100.0,
        c_h0=0.35,
        lambda_blow=0.50,
        h_recovery=2.5e7,
        slab_length_m=0.04,
        emissivity=0.85,
        k_virgin=0.40,
        k_char=1.20,
    )
    res = run_phase5d_ablation(n_cells=64, cfg=cfg)
    assert res["mass_conservation_err"] < 1e-13
    assert res["seb_residual_rel"] < 1e-12
    assert 0.0 < res["blowing_ratio_phi"] < 1.0
    assert res["s_dot_m_s"] > 0.0
    assert res["s_dot_analytical_m_s"] > 0.0
    rel_sdot = abs(res["s_dot_m_s"] - res["s_dot_analytical_m_s"]) / res["s_dot_analytical_m_s"]
    assert rel_sdot < 0.03, f"s_dot mismatch {rel_sdot:.4e} (num={res['s_dot_m_s']}, ana={res['s_dot_analytical_m_s']})"
    assert res["temperature_k"][0] > res["temperature_k"][-1]
    assert res["rho_solid"][0] < res["rho_solid"][-1]


# ---------------------------------------------------------------------------
# Gate 5D-5: LTNE/HEX, Monolithic Terzaghi-Biot & Complex Vibroacoustic FSI
# ---------------------------------------------------------------------------
def test_gate_5d5_ltne_hex_energy_balance() -> None:
    cfg = Phase5dBiotVibroConfig(mode=Phase5dBiotVibroMode.LTNE_HEX, k_perm=1e-9, mu_fluid=1e-3)
    res = run_phase5d_biot_vibro(n_cells=32, cfg=cfg)
    assert res["energy_balance_rel_err"] < 1e-12
    assert 0.0 < res["hex_effectiveness"] < 1.0
    assert res["darcy_dp_pa"] > 0.0
    assert np.all(res["t_solid"] >= res["t_fluid"] - 1e-9)


def test_gate_5d5_terzaghi_biot_and_undrained_stabilization() -> None:
    # Drained Terzaghi consolidation vs analytical Fourier series.
    cfg = Phase5dBiotVibroConfig(
        mode=Phase5dBiotVibroMode.BIOT_POROELASTIC,
        n_steps=60,
        dt=0.0,
        young_modulus=1.0e8,
        poisson_ratio=0.25,
        alpha_biot=1.0,
        m_biot=1.0e11,
        k_perm=1.0e-11,
        mu_fluid=1.0e-3,
        biot_stab_tau=0.0,
    )
    res = run_phase5d_biot_vibro(n_cells=32, cfg=cfg)
    assert res["consolidation_l2_rel_err"] < 0.03
    assert res["dirac_power_rel_err"] < 1e-11
    assert res["max_disp_m"] > 0.0

    # Undrained incompressible limit (M_B -> inf, tiny dt) with stabilization.
    cfg_undr = Phase5dBiotVibroConfig(
        mode=Phase5dBiotVibroMode.BIOT_POROELASTIC,
        n_steps=2,
        dt=1e-6,
        young_modulus=1.0e8,
        poisson_ratio=0.25,
        alpha_biot=1.0,
        m_biot=1.0e15,
        k_perm=1.0e-13,
        mu_fluid=1.0e-3,
        biot_stab_tau=0.1,
    )
    res_undr = run_phase5d_biot_vibro(n_cells=24, cfg=cfg_undr)
    assert 0.90 < res_undr["undrained_p0_ratio"] <= 1.05
    assert res_undr["max_checkerboard_osc"] < 0.05


def test_gate_5d5_monolithic_vibroacoustic_fsi_and_added_mass() -> None:
    cfg = Phase5dBiotVibroConfig(
        mode=Phase5dBiotVibroMode.VIBROACOUSTIC_FSI,
        n_cells_solid=24,
        n_cells_fluid=96,
        young_modulus=5.0e8,
        rho_solid=2700.0,
        eta_loss=0.01,
        rho_fluid=1000.0,
        c_fluid=1500.0,
        omega_rad_s=2.0 * np.pi * 1200.0,
        pml_length_m=0.35,
        pml_sigma_max=4.0e4,
        pml_3d_weight=0.25,
    )
    res = run_phase5d_biot_vibro(n_cells=96, cfg=cfg)
    assert res["active_power_rel_err"] < 1e-13
    assert res["fsi_interface_residual"] < 1e-12
    assert res["pml_reflection_ratio"] < 0.05
    assert res["wet_res_freq_hz"] < res["dry_res_freq_hz"]
    assert res["added_mass_shift_pct"] > 0.5


# ---------------------------------------------------------------------------
# Gate 5D-6: 4x Zero-Atomic Gather-Only FP64 CUDA Kernels vs. CPU Parity
# ---------------------------------------------------------------------------
def test_gate_5d6_cuda_gather_only_parity() -> None:
    res = verify_phase5d_cuda_parity(n_items=256)
    assert res["gpu_used"] is True
    for name, info in res["kernels"].items():
        assert info["max_err"] < 1e-12, f"CUDA parity failed for {name}: {info}"
    assert res["max_err_overall"] < 1e-12
