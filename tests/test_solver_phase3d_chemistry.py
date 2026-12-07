"""Phase 3D Species & Stiff Chemistry V&V Suite:
- Analytic Arrhenius/3rd-Body/Troe + variable-cp/cv Jacobian vs central FD (< 1e-6)
- Adiabatic H2/O2/Ar ignition parity between ROS3P & linear M-matrix MPRK22(alpha)
- Strict positivity Y_k >= 0, mass sum == 1 (< 1e-13), EDC & PaSR TCI scaling
- Wilke viscosity, Hirschfelder-Curtiss D_{k,m}, Soret zero-flux at Y_k in {0,1}, sum J_k == 0
- Wall catalysis Bosanquet + Thiele effectiveness factor limits (eta -> 1 at small phi, eta < 1 at large phi)
"""

from __future__ import annotations

import numpy as np

from backend.solver import (
    ChemistryConfig,
    ChemistryIntegrator,
    ChemistryMechanism,
    ChemistryReactorMode,
    ChemistrySolver,
    ChemistryTciMode,
)


def test_p3d_analytic_troe_jacobian_and_ros3p_vs_mprk22_ignition() -> None:
    """Analytic Troe/variable-cp Jacobian matches FD < 1e-6; ROS3P & MPRK22 agree on H2/O2/Ar ignition."""
    solver = ChemistrySolver()
    # Stoichiometric H2/O2/Ar mixture (with small radical seed to exercise Troe + 3rd-body reactions)
    # 0:H2, 1:O2, 2:H, 3:O, 4:OH, 5:HO2, 6:H2O2, 7:H2O, 8:Ar
    y0 = np.array([[0.028, 0.222, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 0.01, 0.73995]], dtype=np.float64)
    y0 /= np.sum(y0, axis=1, keepdims=True)
    t0 = np.array([1350.0], dtype=np.float64)
    rho0 = np.array([0.25], dtype=np.float64)

    cfg_ros = ChemistryConfig(
        mechanism_id=ChemistryMechanism.H2_O2_AR_9S,
        integrator_mode=ChemistryIntegrator.ROS3P,
        reactor_mode=ChemistryReactorMode.CONST_P,
        dt=2e-3,
        rtol=1e-6,
        atol=1e-12,
        pressure_pa=101325.0,
        max_substeps=5000,
    )
    res_ros = solver.step_chemistry(y0, t0, rho0, cfg_ros, check_jacobian=True)
    assert res_ros["jacobian_fd_err"] is not None
    assert res_ros["jacobian_fd_err"] < 1e-6, f"Analytic Troe/cp Jacobian FD error: {res_ros['jacobian_fd_err']:.3e}"
    assert float(res_ros["t"][0]) > 2200.0, f"Expected H2/O2/Ar ignition (>2200 K), got {res_ros['t'][0]:.1f} K"
    assert float(np.min(res_ros["y"])) >= 0.0
    assert abs(float(np.sum(res_ros["y"])) - 1.0) < 1e-12

    cfg_mprk = ChemistryConfig(
        mechanism_id=ChemistryMechanism.H2_O2_AR_9S,
        integrator_mode=ChemistryIntegrator.MPRK22,
        reactor_mode=ChemistryReactorMode.CONST_P,
        dt=2e-3,
        pressure_pa=101325.0,
        mprk_alpha=1.0,
        max_substeps=1500,
    )
    res_mprk = solver.step_chemistry(y0, t0, rho0, cfg_mprk)
    assert float(np.min(res_mprk["y"])) >= 0.0
    assert abs(float(np.sum(res_mprk["y"])) - 1.0) < 1e-13
    rel_t_diff = abs(float(res_ros["t"][0]) - float(res_mprk["t"][0])) / float(res_ros["t"][0])
    assert rel_t_diff < 0.05, f"ROS3P ({res_ros['t'][0]:.1f} K) vs MPRK22 ({res_mprk['t'][0]:.1f} K) mismatch"


def test_p3d_edc_and_pasr_tci_scaling() -> None:
    """EDC and PaSR TCI damp laminar reaction increment strictly into (0, dT_lam]."""
    solver = ChemistrySolver()
    y0 = np.array([[0.028, 0.222, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 0.01, 0.73995]], dtype=np.float64)
    y0 /= np.sum(y0, axis=1, keepdims=True)
    t0 = np.array([1350.0], dtype=np.float64)
    rho0 = np.array([0.25], dtype=np.float64)

    res_lam = solver.step_chemistry(
        y0, t0, rho0,
        ChemistryConfig(tci_mode=ChemistryTciMode.LAMINAR, dt=2e-4),
    )
    dt_lam = float(res_lam["t"][0] - t0[0])
    assert dt_lam > 100.0

    k_t = np.array([10.0], dtype=np.float64)
    eps_t = np.array([500.0], dtype=np.float64)
    nu_l = np.array([1.5e-4], dtype=np.float64)

    for mode in (ChemistryTciMode.EDC, ChemistryTciMode.PASR):
        res_tci = solver.step_chemistry(
            y0, t0, rho0,
            ChemistryConfig(tci_mode=mode, dt=2e-4),
            k_turb=k_t, eps_turb=eps_t, nu_lam=nu_l,
        )
        dt_tci = float(res_tci["t"][0] - t0[0])
        assert 0.0 < dt_tci <= dt_lam, f"{mode.name} TCI dT={dt_tci} outside (0, {dt_lam}]"
        assert float(np.min(res_tci["y"])) >= 0.0
        assert abs(float(np.sum(res_tci["y"])) - 1.0) < 1e-12


def test_p3d_wilke_hc_soret_conservation_and_wall_catalysis() -> None:
    """Wilke/HC + positivity-preserving Soret satisfies sum(J_k)==0 and Thiele eta_k limits."""
    solver = ChemistrySolver()
    # 2 cells: cell 0 has Y_H2=0.0 (Soret must vanish!), cell 1 has active mixture
    y_cell = np.array([
        [0.0, 0.23, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.77],
        [0.05, 0.20, 0.0, 0.0, 0.0, 0.0, 0.0, 0.05, 0.70],
    ], dtype=np.float64)
    t_cell = np.array([800.0, 800.0], dtype=np.float64)
    p_cell = np.array([101325.0, 101325.0], dtype=np.float64)
    grad_y = np.zeros((2, 9, 3), dtype=np.float64)
    grad_y[1, 0, 0] = 0.5
    grad_y[1, 8, 0] = -0.5
    grad_t = np.array([[5000.0, 0.0, 0.0], [5000.0, 0.0, 0.0]], dtype=np.float64)
    wall_dn = np.array([1e-3, 1e-3], dtype=np.float64)

    cfg_thin = ChemistryConfig(
        enable_soret=True,
        enable_wall_catalysis=True,
        wall_washcoat_thickness=5e-6,
        wall_tortuosity=2.0,
    )
    res_thin = solver.eval_transport_and_catalysis(
        y_cell, t_cell, p_cell, cfg_thin, grad_y=grad_y, grad_t=grad_t, wall_dn=wall_dn
    )
    assert np.all(res_thin["mu_mix"] > 1e-5) and np.all(res_thin["mu_mix"] < 1e-3)
    assert np.all(res_thin["d_km"] > 1e-6)
    # Positivity-preserving Soret: for cell 0 with Y_H2 = 0 and grad_Y = 0, J_H2 must be identically 0!
    assert abs(float(res_thin["j_diff"][0, 0, 0])) < 1e-16
    # Mass-conserving correction velocity V_c: sum_k J_k == 0 on every cell & direction!
    sum_j = np.sum(res_thin["j_diff"], axis=1)
    assert float(np.max(np.abs(sum_j))) < 1e-14, f"Diffusive mass flux non-zero sum: {sum_j}"
    # Wall catalysis consumes fuel at wall: Y_wall(H2) < Y_cell(H2) on cell 1, and sum Y_wall == 1
    assert res_thin["y_wall"][1, 0] < y_cell[1, 0]
    assert abs(float(np.sum(res_thin["y_wall"][1])) - 1.0) < 1e-13

    # Thick washcoat must have lower Thiele effectiveness factor eta_0 than thin washcoat
    cfg_thick = ChemistryConfig(
        enable_soret=True,
        enable_wall_catalysis=True,
        wall_washcoat_thickness=2e-3,
        wall_tortuosity=4.0,
    )
    res_thick = solver.eval_transport_and_catalysis(
        y_cell, t_cell, p_cell, cfg_thick, grad_y=grad_y, grad_t=grad_t, wall_dn=wall_dn
    )
    assert 0.0 < res_thick["eta_thiele"][1, 0] < res_thin["eta_thiele"][1, 0] <= 1.0
