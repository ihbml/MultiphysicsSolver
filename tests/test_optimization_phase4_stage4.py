"""Phase 4 · Stage 4 Verification Gates: Robust Optimization & Body-Fitted Bridge.

Gates:
  - R1: 3-Field Robust Projection (Eroded / Intermediate / Dilated) exact
        gradient parity vs. central FD (< 1e-7) + live GCMMA robust reduction.
  - R2: Generalized FOSM (`mu_J + kappa * sigma_J`) with 3 simultaneous
        uncertain parameters & non-diagonal SPD covariance on BOTH TopOpt and
        Shape evaluators: <= 3 adjoints/eval, gradient parity < 1e-6, Monte
        Carlo validation < 5%, and live robust SLSQP reduction.
  - R3: TopOpt-to-CAD Body-Fitted Bridge via Stromberg 23-Class Super-Elements:
        disconnected pocket pruning, iso-surface snapping (`|psi|` reduction),
        and `assert_fvm_invariants` with 0 violations.
  - R4: End-to-End Stage 1 -> Super-Elements Body-Fitted Bridge -> Stage 2
        SLSQP Shape Finish (`gamma_bar = 1` pure Navier-Stokes) reducing
        pressure drop with zero inverted cells & valid FVM invariants.
"""

from __future__ import annotations

from typing import List, Tuple

import numpy as np

from backend.meshing.difvm_topology import compute_difvm_topology
from backend.meshing.invariants import assert_fvm_invariants
from backend.meshing.models import CellType, UnstructuredMesh
from backend.optimization import (
    BrinkmanOptConfig,
    ContinuationSchedule,
    ContinuationStage,
    FfdLatticeShapeMapping,
    FosmRobustEvaluator,
    GcmmaDriver,
    RobustThreeFieldEvaluator,
    ShapeMultiphysicsEvaluator,
    SimpHelmholtzMapping,
    SlsqpDriver,
    ThermoFluidBrinkmanEvaluator,
    TopOptBodyFittedBridge,
    UncertainParameter,
)
from backend.solver.native_driver import PatchBC, SolverPatchBcType, SolverThermalBcType


def _make_3d_box_duct(
    nx: int = 4,
    ny: int = 3,
    nz: int = 2,
    lx: float = 1.0,
    ly: float = 0.6,
    lz: float = 0.4,
    u_in: float = 0.5,
    wall_flux: float = 500.0,
) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    """Builds a structured 3D hex duct with `inlet`, `outlet`, and `wall` patches."""
    xs = np.linspace(0.0, lx, nx + 1)
    ys = np.linspace(0.0, ly, ny + 1)
    zs = np.linspace(0.0, lz, nz + 1)
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    pts = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)

    def _nid(i: int, j: int, k: int) -> int:
        return (i * (ny + 1) + j) * (nz + 1) + k

    cells: List[np.ndarray] = []
    b_inlet: List[List[int]] = []
    b_outlet: List[List[int]] = []
    b_wall: List[List[int]] = []

    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                c = np.array(
                    [
                        _nid(i, j, k),
                        _nid(i + 1, j, k),
                        _nid(i + 1, j + 1, k),
                        _nid(i, j + 1, k),
                        _nid(i, j, k + 1),
                        _nid(i + 1, j, k + 1),
                        _nid(i + 1, j + 1, k + 1),
                        _nid(i, j + 1, k + 1),
                    ],
                    dtype=np.int32,
                )
                cells.append(c)
                if i == 0:
                    b_inlet.append([int(c[0]), int(c[4]), int(c[7]), int(c[3])])
                if i == nx - 1:
                    b_outlet.append([int(c[1]), int(c[2]), int(c[6]), int(c[5])])
                if j == 0:
                    b_wall.append([int(c[0]), int(c[1]), int(c[5]), int(c[4])])
                if j == ny - 1:
                    b_wall.append([int(c[3]), int(c[7]), int(c[6]), int(c[2])])
                if k == 0:
                    b_wall.append([int(c[0]), int(c[3]), int(c[2]), int(c[1])])
                if k == nz - 1:
                    b_wall.append([int(c[4]), int(c[5]), int(c[6]), int(c[7])])

    mesh = compute_difvm_topology(
        pts,
        cells,
        use_native=False,
        boundary_patches={"inlet": b_inlet, "outlet": b_outlet, "wall": b_wall},
        cell_types=np.full(len(cells), CellType.HEXAHEDRON, dtype=np.int32),
    )
    in_s, in_c = mesh.boundaries["inlet"]
    out_s, out_c = mesh.boundaries["outlet"]
    w_s, w_c = mesh.boundaries["wall"]
    patches = [
        PatchBC(
            name="inlet",
            bc_type=SolverPatchBcType.INLET_VELOCITY,
            t_bc_type=SolverThermalBcType.FIXED_VALUE,
            start_face=in_s,
            num_faces=in_c,
            u_val=(u_in, 0.0, 0.0),
            t_val=300.0,
        ),
        PatchBC(
            name="outlet",
            bc_type=SolverPatchBcType.OUTLET_PRESSURE,
            t_bc_type=SolverThermalBcType.ZERO_GRADIENT,
            start_face=out_s,
            num_faces=out_c,
            p_val=0.0,
        ),
        PatchBC(
            name="wall",
            bc_type=SolverPatchBcType.WALL_NOSLIP,
            t_bc_type=SolverThermalBcType.FIXED_FLUX if wall_flux != 0.0 else SolverThermalBcType.ZERO_GRADIENT,
            start_face=w_s,
            num_faces=w_c,
            q_val=wall_flux,
        ),
    ]
    return mesh, patches


def test_r1_three_field_robust_projection_gradient_and_gcmma() -> None:
    """Gate R1: 3-field robust projection FD parity (< 1e-7) + live GCMMA optimization."""
    mesh, patches = _make_3d_box_duct(nx=4, ny=3, nz=2, wall_flux=400.0)
    cc = np.asarray(mesh.cell_centres, dtype=np.float64)
    mask = np.zeros(mesh.num_cells, dtype=np.int32)
    mask[cc[:, 0] < 0.25] = 1  # frozen fluid inlet buffer
    mask[cc[:, 0] > 0.75] = 1  # frozen fluid outlet buffer

    mapping = SimpHelmholtzMapping(
        mesh, r_filter=0.08, beta=3.0, eta=0.5, use_heaviside=True, non_design_mask=mask
    )
    cfg = BrinkmanOptConfig(
        rho=1.0,
        mu=0.05,
        cp=1000.0,
        k_fluid=0.6,
        k_solid=10.0,
        alpha_max=2000.0,
        q_alpha=0.1,
        tol_primal=1e-13,
        tol_adjoint=1e-13,
        w_dp=1.0,
        w_t_mean=0.05,
        t_ref=300.0,
    )
    ev = RobustThreeFieldEvaluator(
        mesh,
        patches,
        mapping,
        cfg,
        eta_eroded=0.65,
        eta_intermediate=0.50,
        eta_dilated=0.35,
        ks_rho_robust=6.0,
        vol_frac_max=0.60,
        vol_field="dilated",
        non_design_mask=mask,
    )

    rng = np.random.default_rng(42)
    x0 = rng.uniform(0.30, 0.70, size=mesh.num_cells)
    r0 = ev.evaluate(x0, need_grad=True)
    assert r0.solver_converged and r0.df_dx is not None and r0.dg_dx is not None
    ev.accept_trial()

    # Eroded field has less fluid -> higher pressure drop than dilated field.
    assert r0.metrics["j_eroded"] > r0.metrics["j_dilated"]

    # Central-FD gradient & constraint Jacobian verification along random direction.
    d_dir = rng.normal(size=mesh.num_cells)
    d_dir[mask != 0] = 0.0
    d_dir /= np.linalg.norm(d_dir)
    eps = 1e-6
    rp = ev.evaluate(x0 + eps * d_dir, need_grad=False)
    rm = ev.evaluate(x0 - eps * d_dir, need_grad=False)
    assert rp.solver_converged and rm.solver_converged

    fd_f = (rp.f - rm.f) / (2.0 * eps)
    adj_f = float(np.dot(r0.df_dx, d_dir))
    rel_f = abs(adj_f - fd_f) / max(abs(fd_f), 1e-12)
    assert rel_f < 1e-7, f"3-field robust dJ/dx mismatch: rel_f={rel_f:.3e}"

    fd_g = float(rp.g[0] - rm.g[0]) / (2.0 * eps)
    adj_g = float(np.dot(r0.dg_dx[0], d_dir))
    rel_g = abs(adj_g - fd_g) / max(abs(fd_g), 1e-12)
    assert rel_g < 1e-7, f"3-field dilated volume dg/dx mismatch: rel_g={rel_g:.3e}"

    # Live GCMMA optimization over 3-field robust evaluator.
    ev_opt = RobustThreeFieldEvaluator(
        mesh, patches, mapping, cfg,
        eta_eroded=0.65, eta_intermediate=0.50, eta_dilated=0.35,
        ks_rho_robust=6.0, vol_frac_max=0.65, vol_field="dilated",
        non_design_mask=mask,
    )
    schedule = ContinuationSchedule(
        stages=[ContinuationStage(beta=2.0, alpha_max=1500.0, q_alpha=0.1, max_iters=6, move_limit=0.15)]
    )
    x_init = np.full(mesh.num_cells, 0.50, dtype=np.float64)
    res = GcmmaDriver().optimize(
        ev_opt,
        x_init,
        np.zeros(mesh.num_cells, dtype=np.float64),
        np.ones(mesh.num_cells, dtype=np.float64),
        schedule=schedule,
    )
    assert res.history[0].f_raw > res.history[-1].f_raw
    assert float(np.max(res.g_opt)) <= 1e-3


def test_r2_fosm_robust_gradient_and_three_adjoint_budget() -> None:
    """Gate R2: FOSM (<=3 adjoints/eval) gradient (< 1e-6), MC check (< 5%), & live SLSQP."""
    mesh, patches = _make_3d_box_duct(nx=4, ny=3, nz=2, wall_flux=500.0)
    cfg = BrinkmanOptConfig(
        rho=1.0,
        mu=0.05,
        cp=1000.0,
        k_fluid=0.6,
        k_solid=10.0,
        alpha_max=1000.0,
        q_alpha=0.1,
        tol_primal=1e-13,
        tol_adjoint=1e-13,
        w_dp=1.0,
        w_t_mean=0.05,
        t_ref=300.0,
    )
    uncertain = [
        UncertainParameter("viscosity", mean=0.05, std=0.002, target="cfg", attr_or_patch="mu"),
        UncertainParameter("k_fluid", mean=0.60, std=0.03, target="cfg", attr_or_patch="k_fluid"),
        UncertainParameter("u_inlet", mean=0.50, std=0.02, target="patch_u_mag", attr_or_patch="inlet"),
    ]
    # Correlated non-diagonal SPD covariance matrix (rho_corr = 0.35 between mu and u_inlet).
    stds = np.array([u.std for u in uncertain], dtype=np.float64)
    corr = np.array([[1.0, 0.0, 0.35], [0.0, 1.0, 0.0], [0.35, 0.0, 1.0]], dtype=np.float64)
    cov = np.outer(stds, stds) * corr

    # 1. FOSM over Stage-1 TopOpt evaluator.
    mapping = SimpHelmholtzMapping(mesh, r_filter=0.06, beta=1.5, eta=0.5, use_heaviside=True)
    base_top = ThermoFluidBrinkmanEvaluator(mesh, patches, mapping, cfg, vol_frac_max=0.6)
    fosm_top = FosmRobustEvaluator(base_top, uncertain, cov_matrix=cov, kappa=2.0)

    rng = np.random.default_rng(11)
    x_top = rng.uniform(0.35, 0.75, size=mesh.num_cells)
    r_top = fosm_top.evaluate(x_top, need_grad=True)
    assert r_top.solver_converged and r_top.df_dx is not None
    assert r_top.metrics["adjoints_last_eval"] <= 3, (
        f"FOSM exceeded 3-adjoint budget: {r_top.metrics['adjoints_last_eval']}"
    )
    fosm_top.accept_trial()

    d_top = rng.normal(size=mesh.num_cells)
    d_top /= np.linalg.norm(d_top)
    eps = 1e-5
    rp = fosm_top.evaluate(x_top + eps * d_top, need_grad=False)
    rm = fosm_top.evaluate(x_top - eps * d_top, need_grad=False)
    fd_top = (rp.f - rm.f) / (2.0 * eps)
    adj_top = float(np.dot(r_top.df_dx, d_top))
    rel_top = abs(adj_top - fd_top) / max(abs(fd_top), 1e-12)
    assert rel_top < 1e-6, f"FOSM TopOpt gradient mismatch: rel={rel_top:.3e}"

    # 2. FOSM over Stage-2 Shape evaluator (FFD duct) + Monte Carlo validation + live SLSQP.
    nx_c, ny_c, nz_c = 4, 3, 2
    active_ffd = [
        3 * ((i * ny_c + j) * nz_c + 0) + 2
        for i in range(1, nx_c - 1)
        for j in range(ny_c)
    ]
    ffd_map = FfdLatticeShapeMapping(
        mesh.points, dims=(nx_c, ny_c, nz_c), active_cp_dofs=active_ffd, clearance_bounds=(2, -0.06, 0.42)
    )
    base_shp = ShapeMultiphysicsEvaluator(mesh, patches, ffd_map, cfg)
    fosm_shp = FosmRobustEvaluator(base_shp, uncertain, cov_matrix=cov, kappa=2.0)

    x_shp = np.full(ffd_map.n_design, 0.10, dtype=np.float64)
    r_shp = fosm_shp.evaluate(x_shp, need_grad=True)
    assert r_shp.solver_converged and r_shp.df_dx is not None
    assert r_shp.metrics["adjoints_last_eval"] <= 3
    fosm_shp.accept_trial()

    d_shp = rng.normal(size=ffd_map.n_design)
    d_shp /= np.linalg.norm(d_shp)
    rp_s = fosm_shp.evaluate(x_shp + eps * d_shp, need_grad=False)
    rm_s = fosm_shp.evaluate(x_shp - eps * d_shp, need_grad=False)
    fd_shp = (rp_s.f - rm_s.f) / (2.0 * eps)
    adj_shp = float(np.dot(r_shp.df_dx, d_shp))
    rel_shp = abs(adj_shp - fd_shp) / max(abs(fd_shp), 1e-12)
    assert rel_shp < 1e-6, f"FOSM Shape gradient mismatch: rel={rel_shp:.3e}"

    mc = fosm_shp.monte_carlo_validate(x_shp, n_samples=120, seed=7)
    assert mc["rel_err_mean"] < 0.05, f"FOSM vs MC mean error too large: {mc}"
    assert mc["rel_err_std"] < 0.15, f"FOSM vs MC std error too large: {mc}"

    # Live robust SLSQP shape optimization reducing mu_J + 2*sigma_J.
    fosm_opt = FosmRobustEvaluator(
        ShapeMultiphysicsEvaluator(mesh, patches, ffd_map, cfg),
        uncertain,
        cov_matrix=cov,
        kappa=2.0,
    )
    res_rob = SlsqpDriver(max_iters=10, ftol=1e-6).optimize(
        fosm_opt,
        x_shp,
        np.full(ffd_map.n_design, -0.04, dtype=np.float64),
        np.full(ffd_map.n_design, 0.12, dtype=np.float64),
    )
    assert res_rob.converged
    r_fin = fosm_opt.evaluate(res_rob.x_opt, need_grad=False)
    assert r_fin.metrics["f_fosm_raw"] < r_shp.metrics["f_fosm_raw"] * 0.85


def test_r3_topopt_to_cad_super_elements_bridge_and_invariants() -> None:
    """Gate R3: Super-Elements bridge prunes floating pockets, snaps iso-surface & passes invariants."""
    mesh, patches = _make_3d_box_duct(nx=6, ny=6, nz=2, lx=1.2, ly=1.2, lz=0.4, wall_flux=0.0)
    cc = np.asarray(mesh.cell_centres, dtype=np.float64)

    # Smooth Stage-1-like density field: lower fluid channel around y=0.35 with curved constriction
    # PLUS a deliberate disconnected floating fluid pocket near y >= 0.90, 0.3 <= x <= 0.9.
    y_center = 0.35 + 0.05 * np.sin(np.pi * cc[:, 0] / 1.2)
    half_width = 0.24 - 0.04 * np.sin(np.pi * cc[:, 0] / 1.2)
    dist_channel = np.abs(cc[:, 1] - y_center) - half_width
    gamma = 1.0 / (1.0 + np.exp(18.0 * dist_channel))

    # Inject disconnected floating fluid pocket separated by solid wall (0.60 < y < 0.85).
    pocket_mask = (cc[:, 0] >= 0.25) & (cc[:, 0] <= 0.95) & (cc[:, 1] >= 0.92)
    gamma[pocket_mask] = 0.99

    bridge = TopOptBodyFittedBridge()
    res = bridge.extract_body_fitted_mesh(
        mesh, gamma, patches, iso_level=0.5, snap_iters=6, prune_disconnected=True
    )

    assert res.pruned_pocket_cells > 0, "Expected disconnected floating fluid pocket to be pruned."
    assert len(res.super_element_class_counts) >= 2
    assert res.min_cell_vol > 0.0
    assert "inlet" in res.mesh.boundaries and "outlet" in res.mesh.boundaries
    assert "topopt_wall" in res.mesh.boundaries
    assert res.interface_vertex_ids.size > 0
    assert res.mean_abs_psi_after < res.mean_abs_psi_before, (
        f"Iso-surface snapping did not improve |psi|: {res.mean_abs_psi_before:.4f} -> {res.mean_abs_psi_after:.4f}"
    )
    # Strict FVM invariants oracle (I-01..I-11).
    assert_fvm_invariants(res.mesh)


def test_r4_end_to_end_stage1_bridge_stage2_shape_finish() -> None:
    """Gate R4: Full Stage 1 -> Super-Elements Bridge -> Stage 2 body-fitted SLSQP polish."""
    mesh, patches = _make_3d_box_duct(nx=5, ny=4, nz=2, lx=1.0, ly=0.8, lz=0.3, wall_flux=0.0)
    cc = np.asarray(mesh.cell_centres, dtype=np.float64)

    # Carved constricted channel from Stage 1 (narrower throat in the middle -> high pressure drop).
    half_width = 0.30 - 0.10 * np.sin(np.pi * cc[:, 0])
    dist_channel = np.abs(cc[:, 1] - 0.40) - half_width
    gamma = 1.0 / (1.0 + np.exp(16.0 * dist_channel))

    bridge = TopOptBodyFittedBridge()
    br = bridge.extract_body_fitted_mesh(
        mesh, gamma, patches, iso_level=0.5, snap_iters=5, prune_disconnected=True
    )
    assert_fvm_invariants(br.mesh)

    cfg = BrinkmanOptConfig(
        rho=1.0,
        mu=0.05,
        cp=1000.0,
        k_fluid=0.6,
        k_solid=12.0,
        tol_primal=1e-10,
        tol_adjoint=1e-10,
        w_dp=1.0,
        w_t_mean=0.0,
        w_ks=0.0,
        t_ref=300.0,
    )
    opt_res, polished_mesh, dp_init, dp_final = bridge.finish_with_stage2_shape_opt(
        br, cfg, ffd_dims=(4, 3, 2), active_axes=(1,), max_iters=12, move_bound=0.04, ftol=1e-6
    )

    assert opt_res.converged
    assert dp_final < dp_init * 0.90, (
        f"Stage-2 body-fitted polish did not reduce pressure drop >10%: {dp_init:.4f} -> {dp_final:.4f} Pa"
    )
    assert float(np.min(polished_mesh.cell_volumes)) > 0.0
    assert_fvm_invariants(polished_mesh)
