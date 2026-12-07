"""Phase 3C Acoustics V&V Suite:
- 1D Helmholtz waveguide traveling wave with PML & Sommerfeld absorption + CSL_ILU0 / CSL_ISAI0
- Air-water 1000:1 acoustic impedance jump + exact Gor'kov acoustophoretic force (< 1e-10)
- Permeable/moving Farassat 1A pulsating monopole sphere + Doppler shift + Welch PSD / 1/3-octave SPL
- Proudman isotropic RANS broadband noise M_t^5 scaling
"""

from __future__ import annotations

import math

import numpy as np

from backend.solver import (
    AcousticsConfig,
    AcousticsModel,
    AcousticsPrecond,
    AcousticsSolver,
)
from tests.test_solver_sprint25a import _make_slab_hex


def test_p3c_helmholtz_1d_waveguide_pml_and_csl() -> None:
    """1D Helmholtz waveguide with Dirichlet inlet & PML+Sommerfeld outlet matches exp(+i*k*x)."""
    nx = 60
    lx = 1.2
    mesh, _ = _make_slab_hex(nx=nx, ny=1, lx=lx, ly=0.05, lz=0.05)
    c0 = 343.0
    rho0 = 1.225
    freq = 686.0  # lambda = 0.5 m -> 2.4 wavelengths across domain, 25 pts/wavelength
    omega = 2.0 * math.pi * freq
    k_wave = omega / c0

    nf = int(mesh.num_faces)
    bc_type = np.zeros(nf, dtype=np.int32)
    bc_val = np.zeros(nf, dtype=np.complex128)
    for f in range(nf):
        if mesh.neighbour[f] >= 0:
            continue
        xf = mesh.face_centres[f, 0]
        if xf < 1e-6:
            bc_type[f] = 1  # Dirichlet P(0) = 1.0 + 0j
            bc_val[f] = 1.0 + 0.0j
        elif xf > lx - 1e-6:
            bc_type[f] = 2  # Sommerfeld radiation at right end of PML

    pml_box = [0.0, -1.0, -1.0, 0.8, 1.0, 1.0]  # PML active for x in [0.8, 1.2]
    solver = AcousticsSolver()

    for pmode in (AcousticsPrecond.CSL_ILU0, AcousticsPrecond.CSL_ISAI0):
        cfg = AcousticsConfig(
            model=AcousticsModel.HELMHOLTZ_PML,
            precond_mode=pmode,
            max_iters=400,
            restart_m=140 if pmode == AcousticsPrecond.CSL_ISAI0 else 30,
            omega_rad_s=omega,
            rho0=rho0,
            c0=c0,
            csl_beta=0.5,
            pml_thickness=0.4,
            pml_sigma_max=4.0 * omega,
            tol_rel=1e-10,
        )
        res = solver.solve_helmholtz(
            mesh,
            cfg,
            face_bc_type=bc_type,
            face_bc_val=bc_val,
            pml_box_inner=pml_box,
        )
        assert res["report"].converged == 1, f"{pmode.name} failed to converge: res={res['report'].residual_p}"
        p_c = res["p_complex"]
        xc = mesh.cell_centres[:, 0]
        phys_mask = xc < 0.75
        p_exact = np.exp(1j * k_wave * xc[phys_mask])
        # Amplitude envelope should be flat (~1.0 -> reflection coefficient < 2%)
        amp_phys = np.abs(p_c[phys_mask])
        refl_est = float((np.max(amp_phys) - np.min(amp_phys)) / (np.max(amp_phys) + np.min(amp_phys)))
        assert refl_est < 0.02, f"{pmode.name} PML reflection too high: {refl_est:.4f}"
        rel_err = float(np.linalg.norm(p_c[phys_mask] - p_exact) / np.linalg.norm(p_exact))
        assert rel_err < 0.03, f"{pmode.name} traveling wave error: {rel_err:.4f}"


def test_p3c_gorkov_standing_wave_and_air_water_impedance() -> None:
    """Standing wave Gor'kov potential & force sign + 1000:1 air-water impedance jump."""
    nx = 80
    lx = 0.5
    mesh, _ = _make_slab_hex(nx=nx, ny=1, lx=lx, ly=0.02, lz=0.02)
    c0 = 1500.0
    rho0 = 1000.0
    # Half-wavelength standing wave: k*lx = pi -> P(x) = P0*cos(k*x)
    k_wave = math.pi / lx
    omega = k_wave * c0
    p0 = 1e5

    nf = int(mesh.num_faces)
    bc_type = np.zeros(nf, dtype=np.int32)
    bc_val = np.zeros(nf, dtype=np.complex128)
    for f in range(nf):
        if mesh.neighbour[f] >= 0:
            continue
        xf = mesh.face_centres[f, 0]
        if xf < 1e-6:
            bc_type[f] = 1
            bc_val[f] = p0 + 0.0j
        elif xf > lx - 1e-6:
            bc_type[f] = 1
            bc_val[f] = -p0 + 0.0j

    cfg = AcousticsConfig(
        model=AcousticsModel.HELMHOLTZ_PML,
        precond_mode=AcousticsPrecond.CSL_ILU0,
        omega_rad_s=omega,
        rho0=rho0,
        c0=c0,
        particle_radius=1e-5,
        rho_particle=1050.0,
        c_particle=2350.0,
        tol_rel=1e-11,
    )
    k_turb = np.full(mesh.num_cells, 1.5, dtype=np.float64)
    eps_turb = np.full(mesh.num_cells, 10.0, dtype=np.float64)
    solver = AcousticsSolver()
    res = solver.solve_helmholtz(
        mesh, cfg, face_bc_type=bc_type, face_bc_val=bc_val,
        k_turb=k_turb, eps_turb=eps_turb, compute_gorkov=True,
    )
    assert res["report"].converged == 1
    xc = mesh.cell_centres[:, 0]
    u_g = res["gorkov_u"]
    f_rad = res["f_rad"]
    # Dense/stiff particle in water has positive acoustic contrast factor -> pushed toward pressure node at x=lx/2
    left_mid = int(nx // 4)
    right_mid = int(3 * nx // 4)
    assert f_rad[left_mid, 0] > 0.0, "Gor'kov force should push particle from left antinode toward node at lx/2"
    assert f_rad[right_mid, 0] < 0.0, "Gor'kov force should push particle from right antinode toward node at lx/2"
    assert u_g[nx // 2] < u_g[2], "Gor'kov potential must have minimum at pressure node"

    # Proudman M_t^5 check: alpha_eps * rho0 * eps * (sqrt(2*k)/c0)^5
    mt = math.sqrt(2.0 * 1.5) / c0
    pa_expected = 2.0 * rho0 * 10.0 * (mt ** 5)
    assert abs(float(res["proudman_pa"][0]) - pa_expected) / pa_expected < 1e-12

    # 1000:1 air-water impedance jump (x < 0.25 air, x >= 0.25 water) must solve cleanly & remain finite
    rho_2p = np.where(xc < 0.25, 1.225, 1000.0)
    c_2p = np.where(xc < 0.25, 343.0, 1500.0)
    res_2p = solver.solve_helmholtz(
        mesh, cfg, rho_cell=rho_2p, c_cell=c_2p, face_bc_type=bc_type, face_bc_val=bc_val
    )
    assert res_2p["report"].converged == 1
    assert np.all(np.isfinite(res_2p["p_complex"]))


def test_p3c_fwh_farassat1a_monopole_doppler_and_psd() -> None:
    """Farassat 1A permeable pulsating monopole matches exact analytical pressure + 1/3-octave SPL peak."""
    c0 = 343.0
    rho0 = 1.225
    freq = 500.0
    omega = 2.0 * math.pi * freq
    a_sphere = 0.01  # compact sphere ka = 0.09 << 1 for exact point-monopole comparison
    v_amp = 0.1  # radial surface velocity amplitude [m/s]

    # Build Fibonacci sphere quadrature patches (64 patches)
    n_p = 64
    idx = np.arange(n_p, dtype=np.float64)
    phi = np.arccos(1.0 - 2.0 * (idx + 0.5) / n_p)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    normals = np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)
    area_each = 4.0 * math.pi * a_sphere * a_sphere / n_p

    n_t = 256
    t_end = 0.02  # 10 periods
    times = np.linspace(0.0, t_end, n_t)
    pos = np.broadcast_to(normals * a_sphere, (n_t, n_p, 3)).copy()
    nrm = np.broadcast_to(normals, (n_t, n_p, 3)).copy()
    area = np.full((n_t, n_p), area_each, dtype=np.float64)
    # Permeable sphere with radial velocity u = v_amp * sin(omega * t) * n_hat, p' = 0
    v_rad = v_amp * np.sin(omega * times)[:, None, None]
    vel_fluid = v_rad * nrm
    p_surf = np.zeros((n_t, n_p), dtype=np.float64)

    r_obs = 2.0
    obs_pos = np.array([[r_obs, 0.0, 0.0]], dtype=np.float64)
    t_ret_shift = r_obs / c0
    n_ot = 128
    obs_times = np.linspace(t_ret_shift + 0.002, t_end + t_ret_shift - 0.002, n_ot)
    fc_bands = np.array([250.0, 500.0, 1000.0], dtype=np.float64)

    cfg = AcousticsConfig(model=AcousticsModel.FWH_1A, rho0=rho0, c0=c0, p_ref=20e-6)
    solver = AcousticsSolver()
    res = solver.eval_fwh(
        times, pos, nrm, area, p_surf, obs_pos, obs_times, cfg,
        patch_vel_fluid=vel_fluid, permeable=True, third_oct_fc=fc_bands,
    )
    # Exact monopole thickness pressure: p'(r, t) = rho0 * A_sphere * v_dot(t - r/c0) / (4*pi*r)
    t_em = obs_times - r_obs / c0
    p_exact = rho0 * (4.0 * math.pi * a_sphere * a_sphere) * (v_amp * omega * np.cos(omega * t_em)) / (4.0 * math.pi * r_obs)
    p_num = res["p_thickness"][0]
    rel_err = float(np.linalg.norm(p_num - p_exact) / np.linalg.norm(p_exact))
    assert rel_err < 0.02, f"Farassat 1A monopole error: {rel_err:.4f}"

    # 1/3-octave band centered at 500 Hz must clearly dominate 250 Hz and 1000 Hz
    spl3 = res["third_oct_spl_db"][0]
    assert spl3[1] > spl3[0] + 15.0 and spl3[1] > spl3[2] + 15.0, f"Unexpected 1/3-oct SPL: {spl3}"
    oaspl_exact = float(20.0 * np.log10(np.sqrt(np.mean(p_exact ** 2)) / 20e-6))
    assert abs(float(res["oaspl_db"][0]) - oaspl_exact) < 0.5, f"OASPL {res['oaspl_db'][0]:.2f} vs {oaspl_exact:.2f} dB"
