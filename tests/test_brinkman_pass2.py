"""Coupled-Solver Pass 2 Stage 3 — Brinkman 5x5 Equilibrated CPR & Adjoint Tests.

Verifies:
  1. Hard Da = 1e-7 (alpha_max = 1e7..1e9) primal convergence (< 1e-11) on >= 64-cell
     graded 3D ducts using cell-local Brinkman+theta+Ruiz+pow2 equilibrated CPR.
  2. End-to-end complex-step (h = 1e-30) adjoint gradient parity (< 1e-10) across
     all intermediate cells gamma_i in (0, 1) on a graded, stretched 3D CHT mesh
     with include_rhie_chow_d_gamma = 1 and high k_s / k_f contrast.
  3. Phase-4 Helmholtz + Heaviside + GCMMA compatibility after complement k(gamma)
     and cancellation-free dD_f/d(inv_d) updates.
"""

from __future__ import annotations

import numpy as np

from backend.optimization import (
    BrinkmanOptConfig,
    SolverOptHelmholtzConfigC,
    native_brinkman_eval,
    native_gcmma_subsolve,
    native_helmholtz_adjoint,
    native_helmholtz_forward,
    native_verify_complex_step,
)
from backend.solver.native_driver import (
    SolverPatchBcType,
    SolverThermalBcType,
)
from tests.test_optimization_phase4_stage1 import _build_hex_mesh


def _make_graded_3d_cht_duct(
    nx: int = 8,
    ny: int = 4,
    nz: int = 3,
    *,
    lx: float = 1.0,
    ly: float = 0.5,
    lz: float = 0.25,
    skew_amp: float = 0.08,
    wall_flux: float = 800.0,
):
    # Strongly non-uniform geometric grading in x and y to stress beta/omb harmonic averages.
    xs = lx * (0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, nx + 1))))
    ys = ly * (np.linspace(0.0, 1.0, ny + 1) ** 1.35)
    zs = np.linspace(0.0, lz, nz + 1)

    def classify(fc: np.ndarray, Lx: float, Ly: float, Lz: float) -> str:
        if fc[0] <= 1e-8:
            return "inlet"
        if fc[0] >= Lx - 1e-8:
            return "outlet"
        if fc[1] <= 1e-8:
            return "wall_bottom"
        if fc[1] >= Ly - 1e-8:
            return "wall_top"
        return "z_sides"

    specs = {
        "inlet": (
            SolverPatchBcType.INLET_VELOCITY,
            SolverThermalBcType.FIXED_VALUE,
            (0.5, 0.0, 0.0),
            0.0,
            300.0,
            0.0,
        ),
        "outlet": (
            SolverPatchBcType.OUTLET_PRESSURE,
            SolverThermalBcType.ZERO_GRADIENT,
            (0.0, 0.0, 0.0),
            0.0,
            300.0,
            0.0,
        ),
        "wall_bottom": (
            SolverPatchBcType.WALL_NOSLIP,
            SolverThermalBcType.FIXED_FLUX,
            (0.0, 0.0, 0.0),
            0.0,
            300.0,
            wall_flux,
        ),
        "wall_top": (
            SolverPatchBcType.WALL_NOSLIP,
            SolverThermalBcType.ZERO_GRADIENT,
            (0.0, 0.0, 0.0),
            0.0,
            300.0,
            0.0,
        ),
        "z_sides": (
            SolverPatchBcType.WALL_NOSLIP,
            SolverThermalBcType.ZERO_GRADIENT,
            (0.0, 0.0, 0.0),
            0.0,
            300.0,
            0.0,
        ),
    }
    return _build_hex_mesh(
        xs, ys, zs, skew_amp=skew_amp, patch_classifier=classify, patch_specs=specs
    )


def test_pass2_brinkman_da1e7_equilibrated_cpr_primal() -> None:
    """Equilibrated Two-Stage CPR converges < 1e-11 at Da = 1e-7 (alpha_max = 1e7..1e9)."""
    mesh, patches = _make_graded_3d_cht_duct(nx=8, ny=4, nz=3, skew_amp=0.05, wall_flux=500.0)
    nc = mesh.num_cells
    assert nc == 96

    # Sharp 0/1 Brinkman obstacle inside the duct (tests extreme solid/fluid contrast).
    gamma_bar = np.ones(nc, dtype=np.float64)
    for c in range(nc):
        cx, cy, _ = mesh.cell_centres[c]
        if 0.30 <= cx <= 0.65 and cy <= 0.25:
            gamma_bar[c] = 0.0

    for alpha_max in (1.0e7, 1.0e9):
        cfg = BrinkmanOptConfig(
            rho=1.0,
            mu=1.0e-2,
            cp=1000.0,
            k_fluid=0.6,
            k_solid=400.0,
            alpha_min=0.0,
            alpha_max=alpha_max,
            q_alpha=0.1,
            q_k=0.1,
            w_dp=1.0,
            w_t_mean=1.0e-2,
            tol_primal=1.0e-12,
            tol_adjoint=1.0e-12,
            max_newton_iters=40,
            max_gmres_iters=400,
            gmres_restart=60,
            include_rhie_chow_d_gamma=1,
            solve_adjoint=1,
        )
        u_io = np.zeros((nc, 3), dtype=np.float64)
        p_io = np.zeros(nc, dtype=np.float64)
        t_io = np.full(nc, cfg.t_ref, dtype=np.float64)
        rep, grad = native_brinkman_eval(
            mesh, patches, gamma_bar, cfg, u_io, p_io, t_io, solve_adjoint=True
        )
        print(
            f"[Da alpha_max={alpha_max:.0e}] p_ok={rep.primal_converged} "
            f"p_res={rep.primal_res_rel:.3e} a_ok={rep.adjoint_converged} "
            f"a_res={rep.adjoint_res_rel:.3e} newton={rep.newton_iters} "
            f"gmres={rep.gmres_iters_total} ms={rep.elapsed_ms:.2f}"
        )
        assert rep.primal_converged == 1, f"alpha_max={alpha_max}: {rep}"
        assert rep.primal_res_rel < 1.0e-11, f"alpha_max={alpha_max}: res={rep.primal_res_rel}"
        assert rep.adjoint_converged == 1, f"alpha_max={alpha_max}: {rep}"
        assert rep.adjoint_res_rel < 1.0e-10, f"alpha_max={alpha_max}: adj_res={rep.adjoint_res_rel}"
        assert grad is not None and np.all(np.isfinite(grad))


def test_pass2_complex_step_graded_3d_all_intermediate_cells() -> None:
    """Complex-step (h=1e-30) adjoint parity < 1e-10 across all cells with high k_s/k_f."""
    # 6x4x3 = 72 cells >= 64 -> exercises equilibrated Two-Stage CPR in BOTH primal & adjoint!
    mesh, patches = _make_graded_3d_cht_duct(nx=6, ny=4, nz=3, skew_amp=0.06, wall_flux=800.0)
    nc = mesh.num_cells
    assert nc == 72

    rng = np.random.default_rng(42)
    x_in = rng.uniform(0.15, 0.85, size=nc)
    mask = np.zeros(nc, dtype=np.int32)

    helm_cfg = SolverOptHelmholtzConfigC(
        r_filter=0.08,
        beta=2.0,
        eta=0.5,
        use_heaviside=1,
        cg_tol=1.0e-14,
        max_cg_iters=500,
    )
    brink_cfg = BrinkmanOptConfig(
        rho=1.0,
        mu=1.0e-2,
        cp=1000.0,
        k_fluid=0.6,
        k_solid=400.0,
        alpha_min=0.0,
        alpha_max=1.0e5,
        q_alpha=0.1,
        q_k=0.1,
        q_vol_solid=1.0e4,
        w_dp=1.0,
        w_t_mean=1.0e-2,
        w_ks=5.0e-3,
        ks_rho=0.2,
        tol_primal=1.0e-13,
        tol_adjoint=1.0e-13,
        max_newton_iters=40,
        max_gmres_iters=400,
        gmres_restart=60,
        include_rhie_chow_d_gamma=1,
        solve_adjoint=1,
    )

    probes = np.arange(nc, dtype=np.int32)
    res = native_verify_complex_step(
        mesh, patches, x_in, helm_cfg, brink_cfg, probes, non_design_mask=mask
    )
    grad_adj = res["grad_adj"]
    grad_cs = res["grad_cs"]
    max_rel = res["max_rel_err"]
    max_abs = res["max_abs_err"]
    print(f"[CS 72-cell graded] max_rel={max_rel:.3e} max_abs={max_abs:.3e}")
    assert np.all(np.isfinite(grad_adj))
    assert np.all(np.isfinite(grad_cs))
    assert max_rel < 1.0e-10, (
        f"Complex-step parity exceeded 1e-10: max_rel={max_rel:.3e}, max_abs={max_abs:.3e}"
    )


def test_pass2_helmholtz_gcmma_compat() -> None:
    """Helmholtz dot-product adjoint and GCMMA subsolve stay exact."""
    mesh, _ = _make_graded_3d_cht_duct(nx=6, ny=4, nz=3, skew_amp=0.05)
    nc = mesh.num_cells
    rng = np.random.default_rng(7)
    x = rng.uniform(0.1, 0.9, size=nc)
    v = rng.normal(size=nc)
    dx_rand = rng.normal(size=nc)
    mask = np.zeros(nc, dtype=np.int32)
    hcfg = SolverOptHelmholtzConfigC(
        r_filter=0.07, beta=2.5, eta=0.5, use_heaviside=1, cg_tol=1.0e-14, max_cg_iters=500
    )
    gt, gb, _ = native_helmholtz_forward(mesh, x, hcfg, non_design_mask=mask)
    dJ_dx, _ = native_helmholtz_adjoint(mesh, gt, v, hcfg, non_design_mask=mask)
    assert np.all(np.isfinite(gb))

    eps = 1.0e-6
    _, gb_p, _ = native_helmholtz_forward(mesh, x + eps * dx_rand, hcfg, non_design_mask=mask)
    _, gb_m, _ = native_helmholtz_forward(mesh, x - eps * dx_rand, hcfg, non_design_mask=mask)
    fd = float(np.dot(v, (gb_p - gb_m) / (2.0 * eps)))
    adj = float(np.dot(dJ_dx, dx_rand))
    rel = abs(adj - fd) / max(1.0, abs(fd))
    assert rel < 1.0e-9, f"Helmholtz adjoint mismatch: rel={rel:.3e}"

    xval = np.full(nc, 0.5)
    xmin = np.zeros(nc)
    xmax = np.ones(nc)
    low = np.full(nc, -0.5)
    upp = np.full(nc, 1.5)
    alfa = np.maximum(xmin, xval - 0.1)
    beta = np.minimum(xmax, xval + 0.1)
    x_new, f0_app, fi_app, w_fac, nit = native_gcmma_subsolve(
        xval,
        xmin,
        xmax,
        low,
        upp,
        alfa,
        beta,
        1.0,
        dJ_dx,
        np.array([-0.1]),
        np.ones((1, nc)) / nc,
        1.0e-3,
        np.array([1.0e-3]),
        1.0,
        np.array([0.0]),
        np.array([1000.0]),
        np.array([1.0]),
        1.0e-7,
    )
    assert nit >= 1
    assert np.all(np.isfinite(x_new))
    assert np.all(x_new >= alfa - 1e-12) and np.all(x_new <= beta + 1e-12)
    assert np.isfinite(f0_app) and np.all(np.isfinite(fi_app)) and np.isfinite(w_fac)


def test_pass3_brinkman_1000cell_5000dof_diff_amg_cpr() -> None:
    """Case B (20x10x5 = 1,000 cells / 5,000 DOFs): sharp 0/1 Brinkman + CHT with DiffFormAMG CPR."""
    mesh, patches = _make_graded_3d_cht_duct(nx=20, ny=10, nz=5, skew_amp=0.05, wall_flux=500.0)
    nc = mesh.num_cells
    assert nc == 1000

    gamma_bar = np.ones(nc, dtype=np.float64)
    for c in range(nc):
        cx, cy, _ = mesh.cell_centres[c]
        if 0.30 <= cx <= 0.65 and cy <= 0.25:
            gamma_bar[c] = 0.0

    cfg = BrinkmanOptConfig(
        rho=1.0,
        mu=1.0e-2,
        cp=1000.0,
        k_fluid=0.6,
        k_solid=400.0,
        alpha_min=0.0,
        alpha_max=1.0e7,
        q_alpha=0.1,
        q_k=0.1,
        w_dp=1.0,
        w_t_mean=1.0e-2,
        tol_primal=1.0e-12,
        tol_adjoint=1.0e-12,
        max_newton_iters=40,
        max_gmres_iters=400,
        gmres_restart=60,
        include_rhie_chow_d_gamma=1,
        solve_adjoint=1,
    )
    u_io = np.zeros((nc, 3), dtype=np.float64)
    p_io = np.zeros(nc, dtype=np.float64)
    t_io = np.full(nc, cfg.t_ref, dtype=np.float64)
    rep, grad = native_brinkman_eval(
        mesh, patches, gamma_bar, cfg, u_io, p_io, t_io, solve_adjoint=True
    )
    print(
        f"[1k alpha_max=1e7] p_ok={rep.primal_converged} p_res={rep.primal_res_rel:.3e} "
        f"a_ok={rep.adjoint_converged} a_res={rep.adjoint_res_rel:.3e} "
        f"newton={rep.newton_iters} gmres={rep.gmres_iters_total} ms={rep.elapsed_ms:.2f}"
    )
    assert rep.primal_converged == 1, f"1k cell primal failed: {rep}"
    assert rep.primal_res_rel < 1.0e-11, f"1k cell p_res={rep.primal_res_rel}"
    assert rep.adjoint_converged == 1, f"1k cell adjoint failed: {rep}"
    assert rep.adjoint_res_rel < 1.0e-10, f"1k cell a_res={rep.adjoint_res_rel}"
    assert grad is not None and np.all(np.isfinite(grad))
