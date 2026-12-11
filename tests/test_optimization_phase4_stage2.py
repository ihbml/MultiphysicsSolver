"""Phase 4 · Stage 2 — CAD / NURBS / FFD Shape Optimization Verification Suite.

Covers all 4 mandatory Stage 2 gates:
  - Gate S1: Vertex shape adjoint (`cfd_solver_opt_shape_verify_complex_step`) vs.
    complex-step (`h_cs = 1e-30`) on a skewed 3D duct with coupled `(u, p, T)` flow
    + pressure drop + `KS(T)` objective (`max_rel_err < 1e-10`).
  - Gate S2: Two-patch bicubic `NurbsRbfShapeMapping` with `FarinContinuityProjector`
    (`C0 + G1`, `|n_A x n_B| < 1e-13`) and `FfdLatticeShapeMapping` exact VJP
    pullback vs. central finite differences (`< 1e-7`) + Taylor O(eps^2) slope `2.00`.
  - Gate S3: `DifferentiableCadShapeMapping` wrapping `CadComputationDAG`
    (`length, width, height, chamfer` + automated `chamfer_safety` constraint)
    verified against FD for both objective gradient and safety constraint Jacobian.
  - Gate S4: Live bumped 3D duct shape optimization via `SlsqpDriver` with geometric
    clearance constraints (`> 15%` pressure-drop reduction, zero inverted cells,
    `g_max <= 1e-5`) plus `accepted_state` rollback safety on an inverted trial.
"""

from __future__ import annotations

import math
from typing import List, Tuple

import numpy as np

from backend.geometry.differentiable_cad import CadComputationDAG
from backend.meshing.models import UnstructuredMesh
from backend.optimization import (
    BrinkmanOptConfig,
    DifferentiableCadShapeMapping,
    FarinContinuityProjector,
    FfdLatticeShapeMapping,
    NurbsRbfShapeMapping,
    NurbsSurfacePatch,
    ShapeMultiphysicsEvaluator,
    SlsqpDriver,
    native_shape_verify_complex_step,
)
from backend.solver.native_driver import PatchBC
from tests.test_optimization_phase4_stage1 import _make_3d_duct


def _build_two_patch_nurbs_duct_mapping(
    mesh: UnstructuredMesh,
    *,
    lx: float = 1.0,
    ly: float = 0.5,
    lz: float = 0.35,
    nu_a: int = 4,
    nu_b: int = 4,
    nv: int = 4,
    deg: int = 3,
    rbf_radius: float = 0.45,
    z_bounds: Tuple[float, float] = (-0.08, 0.20),
) -> Tuple[NurbsRbfShapeMapping, FarinContinuityProjector, NurbsSurfacePatch, NurbsSurfacePatch, int]:
    """Builds a 2-patch bicubic NURBS bottom wall (z=0) with Farin C0+G1 continuity."""
    x_mid = 0.5 * lx
    pa = NurbsSurfacePatch(nu_a, nv, deg, deg)
    pb = NurbsSurfacePatch(nu_b, nv, deg, deg)
    ncp_a = nu_a * nv
    ncp = ncp_a + nu_b * nv

    P0 = np.zeros((ncp, 3), dtype=np.float64)
    W0 = np.ones(ncp, dtype=np.float64)
    for i in range(nu_a):
        for j in range(nv):
            k = i * nv + j
            P0[k] = [x_mid * pa.greville_u(i), ly * pa.greville_v(j), 0.0]
    for i in range(nu_b):
        for j in range(nv):
            k = ncp_a + i * nv + j
            P0[k] = [x_mid + (lx - x_mid) * pb.greville_u(i), ly * pb.greville_v(j), 0.0]

    # Build Farin C0 + G1 continuity & inlet/outlet clamping projector on 3*ncp DOFs.
    lam_g1 = x_mid / (lx - x_mid)
    proj = FarinContinuityProjector(3 * ncp)
    for j in range(nv):
        # Clamp inlet (i=0 on A) and outlet (i=nu_b-1 on B) control points in x, y, z.
        for c in range(3):
            r_in = np.zeros(3 * ncp, dtype=np.float64)
            r_in[3 * (0 * nv + j) + c] = 1.0
            proj.add_row(r_in)
            r_out = np.zeros(3 * ncp, dtype=np.float64)
            r_out[3 * (ncp_a + (nu_b - 1) * nv + j) + c] = 1.0
            proj.add_row(r_out)
        # C0 position match along shared edge: dP_A(nu_a-1, j) - dP_B(0, j) = 0.
        ka_end = (nu_a - 1) * nv + j
        kb_start = ncp_a + 0 * nv + j
        ka_prev = (nu_a - 2) * nv + j
        kb_next = ncp_a + 1 * nv + j
        for c in range(3):
            r_c0 = np.zeros(3 * ncp, dtype=np.float64)
            r_c0[3 * ka_end + c] = 1.0
            r_c0[3 * kb_start + c] = -1.0
            proj.add_row(r_c0)
            # Farin G1 collinearity across shared edge:
            # (dP_A(end) - dP_A(prev)) - lam_g1 * (dP_B(next) - dP_B(start)) = 0
            r_g1 = np.zeros(3 * ncp, dtype=np.float64)
            r_g1[3 * ka_end + c] = 1.0
            r_g1[3 * ka_prev + c] = -1.0
            r_g1[3 * kb_next + c] = -lam_g1
            r_g1[3 * kb_start + c] = lam_g1
            proj.add_row(r_g1)

    pts = np.asarray(mesh.points, dtype=np.float64)
    z_min = float(np.min(pts[:, 2]))
    z_max = float(np.max(pts[:, 2]))
    surf_verts: List[int] = []
    surf_pids: List[int] = []
    surf_uv: List[Tuple[float, float]] = []
    fixed_verts: List[int] = []
    for vid in range(pts.shape[0]):
        vx, vy, vz = float(pts[vid, 0]), float(pts[vid, 1]), float(pts[vid, 2])
        if abs(vz - z_min) < 1e-9:
            surf_verts.append(vid)
            if vx <= x_mid + 1e-12:
                surf_pids.append(0)
                u = min(1.0, max(0.0, vx / x_mid))
            else:
                surf_pids.append(1)
                u = min(1.0, max(0.0, (vx - x_mid) / (lx - x_mid)))
            v = min(1.0, max(0.0, vy / ly))
            surf_uv.append((u, v))
        elif abs(vz - z_max) < 1e-9:
            fixed_verts.append(vid)

    # Active DOFs: z-coordinates of all interior control points.
    active_z = [3 * k + 2 for k in range(ncp)]
    mapping = NurbsRbfShapeMapping(
        verts_ref=pts,
        patches=[pa, pb],
        control_pts_ref=P0,
        control_weights=W0,
        surf_vert_indices=surf_verts,
        surf_patch_ids=surf_pids,
        surf_uv=np.asarray(surf_uv, dtype=np.float64),
        fixed_site_indices=fixed_verts,
        rbf_radius=rbf_radius,
        active_cp_dofs=active_z,
        projector=proj,
        z_bounds=z_bounds,
    )
    return mapping, proj, pa, pb, ncp_a


def test_s1_vertex_shape_adjoint_complex_step() -> None:
    """Gate S1: Native C++20 vertex shape adjoint vs. complex-step (h_cs = 1e-30) < 1e-10."""
    mesh, patches = _make_3d_duct(nx=4, ny=3, nz=2, skew_amp=0.18, wall_flux=1200.0)
    verts = np.ascontiguousarray(mesh.points, dtype=np.float64)

    cfg = BrinkmanOptConfig(
        rho=1.0,
        mu=0.05,
        cp=1000.0,
        k_fluid=0.6,
        k_solid=12.0,
        alpha_min=0.0,
        alpha_max=1.0e3,
        q_alpha=0.1,
        q_k=0.5,
        tol_primal=1e-13,
        tol_adjoint=1e-13,
        w_dp=1.0,
        w_t_mean=0.25,
        w_ks=0.5,
        ks_rho=0.3,
        t_ref=300.0,
    )

    # Probe interior and boundary vertex DOFs (x, y, z components).
    n_verts = verts.shape[0]
    mid_v = n_verts // 2
    probes = np.array([
        3 * 1 + 0,
        3 * 2 + 2,
        3 * mid_v + 0,
        3 * mid_v + 1,
        3 * mid_v + 2,
        3 * (n_verts - 3) + 2,
    ], dtype=np.int32)

    res = native_shape_verify_complex_step(mesh, verts, patches, cfg, probes)
    assert res["max_rel_err"] < 1e-10, (
        f"Vertex shape adjoint failed complex-step parity: max_rel={res['max_rel_err']:.3e}, "
        f"adj={res['grad_adj']}, cs={res['grad_cs']}"
    )
    assert float(np.linalg.norm(res["grad_adj"])) > 1e-6


def test_s2_nurbs_rbf_and_ffd_pullback_exactness() -> None:
    """Gate S2: 2-patch NURBS+RBF (Farin G1 < 1e-13) & FFD pullback vs. FD (< 1e-7) + Taylor slope."""
    mesh, patches = _make_3d_duct(nx=4, ny=3, nz=2, skew_amp=0.0, wall_flux=800.0)
    cfg = BrinkmanOptConfig(
        rho=1.0,
        mu=0.05,
        cp=1000.0,
        k_fluid=0.6,
        k_solid=12.0,
        tol_primal=1e-12,
        tol_adjoint=1e-12,
        w_dp=1.0,
        w_ks=0.2,
        ks_rho=0.3,
        t_ref=300.0,
    )

    # 1. Two-patch bicubic NURBS + RBF + Farin G1 continuity.
    nurbs_map, proj, pa, pb, ncp_a = _build_two_patch_nurbs_duct_mapping(mesh)
    rng = np.random.default_rng(7)
    x0 = rng.uniform(-0.02, 0.03, size=nurbs_map.n_design)
    P_def = nurbs_map.control_points_from_x(x0)

    # Verify Farin G1 normal continuity across the shared patch edge x = x_mid.
    max_g1_err = 0.0
    for v_sample in (0.1, 0.35, 0.65, 0.9):
        n_a = pa.unit_normal(P_def[:ncp_a], nurbs_map.W0[:ncp_a], 1.0, v_sample)
        n_b = pb.unit_normal(P_def[ncp_a:], nurbs_map.W0[ncp_a:], 0.0, v_sample)
        max_g1_err = max(max_g1_err, float(np.linalg.norm(np.cross(n_a, n_b))))
    assert max_g1_err < 1e-13, f"Farin G1 continuity violated: {max_g1_err:.3e}"

    ev_nurbs = ShapeMultiphysicsEvaluator(mesh, patches, nurbs_map, cfg)
    r0 = ev_nurbs.evaluate(x0, need_grad=True)
    assert r0.solver_converged and r0.df_dx is not None
    ev_nurbs.accept_trial()

    # Directional derivative check + Taylor O(eps^2) convergence slope.
    d_dir = rng.normal(size=nurbs_map.n_design)
    d_dir /= np.linalg.norm(d_dir)
    grad_dot = float(np.dot(r0.df_dx, d_dir))
    eps_list = [4e-4, 2e-4, 1e-4]
    rems = []
    for eps in eps_list:
        rp = ev_nurbs.evaluate(x0 + eps * d_dir, need_grad=False)
        assert rp.solver_converged
        rems.append(abs(rp.f - r0.f - eps * grad_dot))
    slope = math.log(rems[0] / rems[-1]) / math.log(eps_list[0] / eps_list[-1])
    assert 1.95 <= slope <= 2.05, f"Taylor remainder slope not O(eps^2): {slope:.4f}"

    eps_fd = 1e-5
    rp = ev_nurbs.evaluate(x0 + eps_fd * d_dir, need_grad=False)
    rm = ev_nurbs.evaluate(x0 - eps_fd * d_dir, need_grad=False)
    assert rp.solver_converged and rm.solver_converged
    fd_dir = (rp.f - rm.f) / (2.0 * eps_fd)
    rel_err = abs(grad_dot - fd_dir) / max(abs(fd_dir), 1e-12)
    assert rel_err < 1e-7, f"NURBS+RBF directional gradient mismatch: rel_err={rel_err:.3e}"

    # 2. 3D FFD Lattice shape mapping pullback exactness.
    nx_c, ny_c, nz_c = 4, 3, 2
    active_ffd = [
        3 * ((i * ny_c + j) * nz_c + 0) + 2
        for i in range(1, nx_c - 1)
        for j in range(ny_c)
    ]
    ffd_map = FfdLatticeShapeMapping(
        mesh.points,
        dims=(nx_c, ny_c, nz_c),
        active_cp_dofs=active_ffd,
        clearance_bounds=(2, -0.05, 0.25),
    )
    ev_ffd = ShapeMultiphysicsEvaluator(mesh, patches, ffd_map, cfg)
    xf0 = np.full(ffd_map.n_design, 0.015, dtype=np.float64)
    rf0 = ev_ffd.evaluate(xf0, need_grad=True)
    assert rf0.solver_converged and rf0.df_dx is not None and rf0.dg_dx is not None
    eps = 1e-5
    for idx in (0, ffd_map.n_design // 2):
        e = np.zeros(ffd_map.n_design, dtype=np.float64)
        e[idx] = eps
        rp = ev_ffd.evaluate(xf0 + e, need_grad=False)
        rm = ev_ffd.evaluate(xf0 - e, need_grad=False)
        fd = (rp.f - rm.f) / (2.0 * eps)
        rel = abs(rf0.df_dx[idx] - fd) / max(abs(fd), 1e-12)
        assert rel < 1e-7, f"FFD gradient mismatch at idx={idx}: rel={rel:.3e}"


def test_s3_differentiable_cad_dag_shape_mapping() -> None:
    """Gate S3: `DifferentiableCadShapeMapping` wraps `CadComputationDAG` with exact adjoint & guards."""
    mesh, patches = _make_3d_duct(nx=3, ny=2, nz=2, skew_amp=0.0, wall_flux=500.0)
    dag = CadComputationDAG()
    dag.add_parameter("length", 1.0, bounds=(0.5, 2.0))
    dag.add_parameter("width", 0.5, bounds=(0.2, 1.5))
    dag.add_parameter("height", 0.35, bounds=(0.15, 1.0))
    dag.add_parameter("chamfer", 0.08, bounds=(0.01, 0.45))
    dag.add_box("length", "width", "height")
    dag.add_chamfer("chamfer", "width")

    cad_v0, _ = dag.evaluate_surface_mesh()
    pts = np.asarray(mesh.points, dtype=np.float64)
    # Match each of the 9 CAD DAG vertices to the closest unique mesh vertex.
    used = set()
    cad_sites: List[int] = []
    for cv in cad_v0:
        dists = np.linalg.norm(pts - cv[None, :], axis=1)
        for vid in np.argsort(dists):
            if int(vid) not in used:
                used.add(int(vid))
                cad_sites.append(int(vid))
                break
    fixed_sites = [v for v in range(pts.shape[0]) if v not in used and abs(pts[v, 0]) < 1e-9]

    cad_map = DifferentiableCadShapeMapping(
        dag=dag,
        verts_ref=pts,
        cad_site_indices=cad_sites,
        fixed_site_indices=fixed_sites,
        rbf_radius=0.6,
    )
    cfg = BrinkmanOptConfig(
        rho=1.0, mu=0.05, cp=1000.0, k_fluid=0.6, k_solid=12.0,
        tol_primal=1e-12, tol_adjoint=1e-12, w_dp=1.0, t_ref=300.0,
    )
    ev = ShapeMultiphysicsEvaluator(mesh, patches, cad_map, cfg)
    th0 = dag.get_parameter_vector()
    r0 = ev.evaluate(th0, need_grad=True)
    assert r0.solver_converged and r0.df_dx is not None and r0.dg_dx is not None
    # All safety constraints feasible (g <= 0) at initial valid CAD dimensions.
    assert float(np.max(r0.g)) < 0.0

    # Verify both objective gradient and safety constraint Jacobian against central FD.
    eps = 1e-6
    for idx in range(cad_map.n_design):
        e = np.zeros(cad_map.n_design, dtype=np.float64)
        e[idx] = eps
        rp = ev.evaluate(th0 + e, need_grad=False)
        rm = ev.evaluate(th0 - e, need_grad=False)
        fd_f = (rp.f - rm.f) / (2.0 * eps)
        rel_f = abs(r0.df_dx[idx] - fd_f) / max(abs(fd_f), 1e-12)
        assert rel_f < 1e-7, f"CAD DAG dJ/dtheta[{idx}] mismatch: rel={rel_f:.3e}"
        fd_g = (rp.g - rm.g) / (2.0 * eps)
        assert float(np.max(np.abs(r0.dg_dx[:, idx] - fd_g))) < 1e-10

    # Violating chamfer >= width must flip chamfer_safety constraint to g > 0 (infeasible).
    th_bad = th0.copy()
    th_bad[3] = th_bad[1] + 0.05  # chamfer > width
    g_bad, _ = cad_map.evaluate_constraints(th_bad)
    assert float(np.max(g_bad)) > 0.0


def test_s4_slsqp_bumped_duct_shape_optimization_and_rollback() -> None:
    """Gate S4: Bumped 3D duct pressure-drop reduction (> 15%) via SLSQP + rollback safety."""
    mesh, patches = _make_3d_duct(nx=6, ny=3, nz=3, skew_amp=0.0, wall_flux=400.0)
    # Create an obstructed bumped duct by pushing the bottom-wall FFD control points upward.
    nx_c, ny_c, nz_c = 5, 3, 2
    active_ffd = [
        3 * ((i * ny_c + j) * nz_c + 0) + 2
        for i in range(1, nx_c - 1)
        for j in range(ny_c)
    ]
    ffd_map = FfdLatticeShapeMapping(
        mesh.points,
        dims=(nx_c, ny_c, nz_c),
        active_cp_dofs=active_ffd,
        clearance_bounds=(2, -0.06, 0.36),
    )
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
    ev = ShapeMultiphysicsEvaluator(mesh, patches, ffd_map, cfg)

    # Start with a strong inward bump constricting the channel (high pressure drop).
    x0 = np.full(ffd_map.n_design, 0.14, dtype=np.float64)
    xmin = np.full(ffd_map.n_design, -0.05, dtype=np.float64)
    xmax = np.full(ffd_map.n_design, 0.16, dtype=np.float64)

    r_init = ev.evaluate(x0, need_grad=False)
    assert r_init.solver_converged
    dp_init = float(r_init.metrics["dp_pa"])

    # Run constrained SLSQP shape optimization.
    ev_opt = ShapeMultiphysicsEvaluator(mesh, patches, ffd_map, cfg)
    driver = SlsqpDriver(max_iters=20, ftol=1e-6)
    res = driver.optimize(ev_opt, x0, xmin, xmax)

    assert res.converged, f"SLSQP did not converge: iters={res.outer_iters}"
    r_final = ev_opt.evaluate(res.x_opt, need_grad=False)
    assert r_final.solver_converged
    dp_final = float(r_final.metrics["dp_pa"])
    reduction_pct = 100.0 * (dp_init - dp_final) / max(abs(dp_init), 1e-12)
    assert reduction_pct > 15.0, (
        f"Expected > 15% pressure-drop reduction, got {reduction_pct:.2f}% "
        f"(dp: {dp_init:.4f} -> {dp_final:.4f} Pa)"
    )
    assert float(r_final.metrics["min_cell_vol"]) > 0.0
    if res.g_opt.size > 0:
        assert float(np.max(res.g_opt)) <= 1e-5

    # Verify accepted_state RAM isolation & clean rollback on deliberately inverted cell trial.
    acc_u_before = ev_opt.accepted_state[0].copy()
    x_invert = np.full(ffd_map.n_design, 0.60, dtype=np.float64)  # pushes bottom past top (z=0.35)!
    r_bad = ev_opt.evaluate(x_invert, need_grad=True)
    assert not r_bad.solver_converged
    assert float(r_bad.metrics["min_cell_vol"]) <= 0.0
    ev_opt.discard_trial()
    assert np.array_equal(ev_opt.accepted_state[0], acc_u_before)
