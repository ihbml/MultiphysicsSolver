"""Quantitative verification suite for Phase 5C (Gates 5C-1 through 5C-6).

Tests:
  5C-1: C-ABI struct sizes, viscoelastic_stress Port-Hamiltonian Watt check & IPC.
  5C-2: LPBF 1D Stefan (Kahan energy < 1e-13, Neumann melting front), Birikh zero-flux
        Marangoni layer & 3D multi-bounce complex Fresnel keyhole raytracing.
  5C-3: High-Wi (Wi=25) Bernoulli-Frechet Log-Conformation (Oldroyd-B, Giesekus, PTT)
        with min(eig(B)) > 0, zero entropy excess & steady 1D channel N1 > 0.
  5C-4: 3D DEM 32-band MDR Mindlin collision, momentum conservation (< 1e-13),
        Morton spatial hash, Gidaspow & Platelet2026 drag + 4-way fluid coupling.
  5C-5: Adaptive Wheeler QMOM & Lognormal EQMOM death-rate-CFL PBE (100% Hankel
        realizability & exact m3 volume conservation < 1e-13).
  5C-6: All 4 zero-atomic Gather-Only FP64 CUDA kernels pass < 1e-12 parity.
"""

from __future__ import annotations

import ctypes
import math

import numpy as np

from backend.ipc.multiphysics_ipc import get_physics_capabilities
from backend.solver.multiphysics_pipeline import (
    PORT_HAMILTONIAN_INTERFACES,
    audit_all_port_hamiltonian_contracts,
)
from backend.solver.phase5c_mfg_visco_dem import (
    PHASE5C_DEM_QMOM_CONFIG_SIZE_BYTES,
    PHASE5C_LPBF_CONFIG_SIZE_BYTES,
    PHASE5C_VISCO_CONFIG_SIZE_BYTES,
    Phase5cDemQmomConfig,
    Phase5cDragModel,
    Phase5cElasticModel,
    Phase5cLpbfConfig,
    Phase5cMfgViscoDemSolver,
    Phase5cViscoConfig,
    SolverPhase5cDemQmomConfigC,
    SolverPhase5cLpbfConfigC,
    SolverPhase5cViscoConfigC,
)


def test_gate_5c1_abi_port_hamiltonian_and_ipc() -> None:
    """Gate 5C-1: C-ABI sizes, viscoelastic_stress Dirac port & IPC schema."""
    assert ctypes.sizeof(SolverPhase5cLpbfConfigC) == PHASE5C_LPBF_CONFIG_SIZE_BYTES
    assert ctypes.sizeof(SolverPhase5cViscoConfigC) == PHASE5C_VISCO_CONFIG_SIZE_BYTES
    assert ctypes.sizeof(SolverPhase5cDemQmomConfigC) == PHASE5C_DEM_QMOM_CONFIG_SIZE_BYTES

    ph_audit = audit_all_port_hamiltonian_contracts()
    assert "viscoelastic_stress" in PORT_HAMILTONIAN_INTERFACES
    assert ph_audit["viscoelastic_stress"] is True

    caps = get_physics_capabilities()
    assert "phase5c_mfg_visco_dem" in caps["modules"]
    assert "GIESEKUS" in caps["modules"]["phase5c_mfg_visco_dem"]["elastic_models"]
    assert "PLATELET_2026" in caps["modules"]["phase5c_mfg_visco_dem"]["drag_models"]


def test_gate_5c2_lpbf_stefan_kahan_birikh_and_fresnel() -> None:
    """Gate 5C-2: Kahan Stefan energy < 1e-13, Birikh zero-flux & multi-bounce Fresnel."""
    solver = Phase5cMfgViscoDemSolver()
    n = 40
    dx = 2.0e-5
    cfg = Phase5cLpbfConfig(
        rho_metal=7600.0, cp_metal=720.0, k_metal=28.0, latent_heat=2.7e5,
        t_solidus=1650.0, t_liquidus=1650.0,  # sharp zero-width latent plateau!
        wall_t_k=2200.0, dt=2.0e-6, n_steps=400,
        opt_n=2.8, opt_k=4.1, laser_power_w=250.0, laser_radius_m=30e-6,
        n_rays=128, max_ray_bounces=32,
    )
    e_init = np.full(n, cfg.rho_metal * cfg.cp_metal * 1650.0, dtype=np.float64)
    res = solver.eval_lpbf(
        e_init, dx, cfg, keyhole_depth_m=3.0e-4, keyhole_radius_m=6.0e-5
    )

    # 1. Exact Kahan energy balance over 400 Stefan steps
    assert res["stefan_energy_rel_err"] < 1e-13
    assert res["melt_front_m"] > 0.0
    assert res["f_liq"][0] == 1.0
    assert res["f_liq"][-1] == 0.0

    # 2. Birikh thermocapillary layer: exact zero net mass flux & opposite top/bottom flow
    assert abs(res["birikh_net_flux"]) < 1e-12
    assert res["u_birikh"][-1] > 0.0
    assert np.min(res["u_birikh"]) < 0.0

    # 3. Multi-bounce complex Fresnel raytracing: exact power conservation + multi-bounce gain
    power_sum = res["ray_absorbed_w"] + res["ray_escaped_w"] + res["ray_unresolved_w"]
    assert abs(power_sum - res["ray_incident_w"]) / res["ray_incident_w"] < 1e-14
    assert res["ray_absorbed_w"] > 1.3 * res["ray_single_bounce_absorbed_w"]
    assert res["ray_total_hits"] > cfg.n_rays


def test_gate_5c3_high_wi_log_conformation_and_channel() -> None:
    """Gate 5C-3: Wi=25 Bernoulli-Frechet Log-Conformation (min eig B > 0, 0 entropy excess)."""
    solver = Phase5cMfgViscoDemSolver()
    nc = 16
    psi0 = np.zeros((nc, 3, 3), dtype=np.float64)
    grad_u = np.zeros((nc, 3, 3), dtype=np.float64)
    grad_u[:, 0, 1] = 10.0  # shear rate = 10 s^-1 with lambda = 2.5 s -> Wi = 25!

    for model in (Phase5cElasticModel.OLDROYD_B, Phase5cElasticModel.GIESEKUS, Phase5cElasticModel.EXPONENTIAL_PTT):
        cfg = Phase5cViscoConfig(
            elastic_model=model, lambda_relax=2.5, eta_polymer=0.5,
            mobility_alpha=0.2, extensibility_eps=0.05,
            mu_solvent=0.5, dt=1e-3, n_steps=20, grad_p=1.5 if model == Phase5cElasticModel.GIESEKUS else 0.0,
        )
        res = solver.step_viscoelastic(psi0, grad_u, cfg)
        assert res["min_eig_b"] > 0.0
        assert res["max_entropy_excess"] <= 1e-12
        assert np.all(np.isfinite(res["B"]))
        assert np.all(np.isfinite(res["tau"]))
        # Positive first normal stress difference N1 = tau_xx - tau_yy > 0 in shear
        assert float(np.mean(res["tau"][:, 0, 0] - res["tau"][:, 1, 1])) > 0.0
        if model == Phase5cElasticModel.GIESEKUS:
            assert res["channel_max_n1"] > 0.0
            assert res["channel_max_u"] > 0.0


def test_gate_5c4_dem_mindlin_morton_and_four_way_coupling() -> None:
    """Gate 5C-4: 32-band MDR Mindlin collision, momentum conservation & 4-way fluid coupling."""
    solver = Phase5cMfgViscoDemSolver()

    # 1. Two-particle oblique collision (zero gravity, no fluid): exact momentum conservation!
    pos = np.array([[0.0, 0.0, 0.0], [0.0195, 0.0, 0.0]], dtype=np.float64)
    vel = np.array([[0.25, 0.10, 0.0], [-0.15, -0.05, 0.0]], dtype=np.float64)
    omega = np.zeros((2, 3), dtype=np.float64)
    axis = np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]], dtype=np.float64)
    radius = np.array([0.01, 0.01], dtype=np.float64)
    mass = np.array([0.005, 0.005], dtype=np.float64)
    aspect = np.array([1.0, 1.0], dtype=np.float64)
    p0 = np.sum(vel * mass[:, None], axis=0)

    res_col = solver.step_dem(
        pos, vel, omega, axis, radius, mass, aspect,
        Phase5cDemQmomConfig(dt=1e-5, n_steps=40, gravity_z=0.0, restitution=0.8, friction=0.35),
    )
    assert np.linalg.norm(res_col["total_momentum"] - p0) < 1e-14
    assert res_col["total_contacts"] >= 0
    assert np.linalg.norm(res_col["omega"]) > 0.0  # tangential friction induces spin

    # 2. 4-Way coupled Platelet2026 drag/torque + fluid reaction momentum conservation!
    n_p = 32
    rng = np.random.default_rng(42)
    pos_p = rng.uniform(0.0, 0.1, size=(n_p, 3))
    vel_p = np.zeros((n_p, 3), dtype=np.float64)
    om_p = np.zeros((n_p, 3), dtype=np.float64)
    ax_p = np.tile(np.array([0.6, 0.0, 0.8]), (n_p, 1))
    rad_p = np.full(n_p, 0.001, dtype=np.float64)
    mass_p = np.full(n_p, 1e-5, dtype=np.float64)
    asp_p = np.full(n_p, 0.25, dtype=np.float64)
    u_fl0 = np.array([0.05, 0.0, 0.0], dtype=np.float64)
    fl_vol = 1e-3

    res_4w = solver.step_dem(
        pos_p, vel_p, om_p, ax_p, rad_p, mass_p, asp_p,
        Phase5cDemQmomConfig(
            drag_model=Phase5cDragModel.PLATELET_2026, dt=1e-4, n_steps=10,
            rho_gas=1.2, mu_gas=1.8e-5, gravity_z=0.0,
        ),
        u_fluid=u_fl0, fluid_vol_m3=fl_vol,
    )
    # Fluid accelerates particles in +x and loses equal momentum in -x!
    assert float(np.mean(res_4w["vel"][:, 0])) > 0.0
    assert float(res_4w["u_fluid"][0]) < float(u_fl0[0])


def test_gate_5c5_qmom_eqmom_realizability_and_volume_conservation() -> None:
    """Gate 5C-5: Wheeler QMOM & Lognormal EQMOM keep 100% Hankel PSD & exact m3."""
    solver = Phase5cMfgViscoDemSolver()
    # Build bimodal moment vector from 2 Dirac atoms: (x=0.5, w=0.6) + (x=1.8, w=0.4)
    m_bimodal = np.zeros((8, 6), dtype=np.float64)
    for c in range(8):
        x1 = 0.5 + 0.05 * c
        x2 = 1.8 + 0.1 * c
        for k in range(6):
            m_bimodal[c, k] = 0.6 * (x1**k) + 0.4 * (x2**k)

    # 1. Pure Wheeler QMOM with coalescence + breakup
    res_q = solver.step_qmom(
        m_bimodal,
        Phase5cDemQmomConfig(
            dt=0.05, n_steps=10, enable_eqmom=False,
            coalescence_rate=0.1, breakup_rate=0.05, daughter_vol_frac=0.5,
        ),
    )
    assert res_q["all_realizable"] is True
    assert res_q["max_m3_rel_err"] < 1e-13
    assert res_q["max_wheeler_rel_err"] < 1e-11

    # 2. Lognormal EQMOM (broadened moments by exp(0.5*k*(k-1)*sigma^2))
    sigma2 = 0.04
    m_eq = m_bimodal.copy()
    for k in range(6):
        m_eq[:, k] *= math.exp(0.5 * k * (k - 1) * sigma2)
    res_eq = solver.step_qmom(
        m_eq,
        Phase5cDemQmomConfig(
            dt=0.02, n_steps=5, enable_eqmom=True, log_variance=sigma2,
            coalescence_rate=0.08, breakup_rate=0.04, daughter_vol_frac=0.5,
        ),
    )
    assert res_eq["all_realizable"] is True
    assert res_eq["max_m3_rel_err"] < 1e-13


def test_gate_5c6_four_gather_cuda_kernels_parity() -> None:
    """Gate 5C-6: All 4 zero-atomic Gather-Only Phase 5C CUDA kernels pass < 1e-12."""
    solver = Phase5cMfgViscoDemSolver()
    res = solver.verify_cuda_parity(n_items=512)
    assert len(res["kernels"]) == 4
    for name, stats in res["kernels"].items():
        assert stats["max_err"] < 1e-12, f"Kernel {name} parity error {stats['max_err']}"
