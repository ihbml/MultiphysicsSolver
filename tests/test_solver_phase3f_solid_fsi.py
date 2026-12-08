"""Phase 3F V&V Suite: Solid-FVM, Partitioned IQN-ILS/RBF-ALE/DGCL, Eulerian Log-Conf FSI & Turbomachinery AMI/HB."""

from __future__ import annotations

import ctypes
import math
from typing import List, Tuple

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.solver.solid_fsi import (
    FsiConfig,
    FsiCouplingMode,
    SOLVER_FSI_CONFIG_BYTES,
    SOLVER_SOLID_CONFIG_BYTES,
    SolidConfig,
    SolidFsiSolver,
    SolidMaterialModel,
    SolidTransientMode,
    SolverFsiConfigC,
    SolverSolidConfigC,
)


def _make_box_hex_mesh(
    nx: int, ny: int, nz: int, lx: float, ly: float, lz: float
) -> UnstructuredMesh:
    """Builds a structured 3D Cartesian hexahedral UnstructuredMesh in SI metres."""
    dx, dy, dz = lx / nx, ly / ny, lz / nz
    n_cells = nx * ny * nz
    cc = np.zeros((n_cells, 3), dtype=np.float64)
    cv = np.full(n_cells, dx * dy * dz, dtype=np.float64)

    def cid(i: int, j: int, k: int) -> int:
        return (k * ny + j) * nx + i

    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                cc[cid(i, j, k)] = [(i + 0.5) * dx, (j + 0.5) * dy, (k + 0.5) * dz]

    owner: List[int] = []
    neighbour: List[int] = []
    fc: List[Tuple[float, float, float]] = []
    fa: List[Tuple[float, float, float]] = []

    def add_face(o: int, n: int, c_pt: Tuple[float, float, float], area: Tuple[float, float, float]) -> None:
        owner.append(o)
        neighbour.append(n)
        fc.append(c_pt)
        fa.append(area)

    # Internal faces
    for k in range(nz):
        for j in range(ny):
            for i in range(nx - 1):
                add_face(cid(i, j, k), cid(i + 1, j, k), ((i + 1) * dx, (j + 0.5) * dy, (k + 0.5) * dz), (dy * dz, 0.0, 0.0))
    for k in range(nz):
        for j in range(ny - 1):
            for i in range(nx):
                add_face(cid(i, j, k), cid(i, j + 1, k), ((i + 0.5) * dx, (j + 1) * dy, (k + 0.5) * dz), (0.0, dx * dz, 0.0))
    for k in range(nz - 1):
        for j in range(ny):
            for i in range(nx):
                add_face(cid(i, j, k), cid(i, j, k + 1), ((i + 0.5) * dx, (j + 0.5) * dy, (k + 1) * dz), (0.0, 0.0, dx * dy))

    # Boundary faces (outward normals)
    for k in range(nz):
        for j in range(ny):
            add_face(cid(0, j, k), -1, (0.0, (j + 0.5) * dy, (k + 0.5) * dz), (-dy * dz, 0.0, 0.0))
            add_face(cid(nx - 1, j, k), -1, (lx, (j + 0.5) * dy, (k + 0.5) * dz), (dy * dz, 0.0, 0.0))
    for k in range(nz):
        for i in range(nx):
            add_face(cid(i, 0, k), -1, ((i + 0.5) * dx, 0.0, (k + 0.5) * dz), (0.0, -dx * dz, 0.0))
            add_face(cid(i, ny - 1, k), -1, ((i + 0.5) * dx, ly, (k + 0.5) * dz), (0.0, dx * dz, 0.0))
    for j in range(ny):
        for i in range(nx):
            add_face(cid(i, j, 0), -1, ((i + 0.5) * dx, (j + 0.5) * dy, 0.0), (0.0, 0.0, -dx * dy))
            add_face(cid(i, j, nz - 1), -1, ((i + 0.5) * dx, (j + 0.5) * dy, lz), (0.0, 0.0, dx * dy))

    return UnstructuredMesh(
        points=np.zeros((0, 3), dtype=np.float64),
        cells=[],
        owner=np.asarray(owner, dtype=np.int64),
        neighbour=np.asarray(neighbour, dtype=np.int64),
        cell_centres=cc,
        cell_volumes=cv,
        face_centres=np.asarray(fc, dtype=np.float64),
        face_areas=np.asarray(fa, dtype=np.float64),
        delta_f=np.zeros((len(owner), 3), dtype=np.float64),
        k_f=np.zeros((len(owner), 3), dtype=np.float64),
        boundaries={},
    )


def test_p3f_solid_fvm_thermoelastic_householder_and_neohookean() -> None:
    """Verifies 3D thermo-elasticity + Householder symmetry (<1e-13), 25% Neo-Hookean stretch, and Newmark-beta."""
    assert ctypes.sizeof(SolverSolidConfigC) == SOLVER_SOLID_CONFIG_BYTES
    assert ctypes.sizeof(SolverFsiConfigC) == SOLVER_FSI_CONFIG_BYTES

    lx, ly, lz = 1.0, 0.4, 0.4
    mesh = _make_box_hex_mesh(3, 2, 2, lx, ly, lz)
    nf = int(mesh.num_faces)
    nc = int(mesh.num_cells)
    solver = SolidFsiSolver()

    # Part A: Linear thermo-elastic uniaxial tension + thermal expansion with Householder symmetry on x=0,y=0,z=0.
    e_mod, nu, alpha_t, d_temp = 200e9, 0.3, 1.2e-5, 50.0
    sigma_0 = 100e6
    bc_type = np.zeros(nf, dtype=np.int32)
    bc_val = np.zeros((nf, 3), dtype=np.float64)
    for f in range(nf):
        if mesh.neighbour[f] >= 0:
            continue
        xf, yf, zf = mesh.face_centres[f]
        if xf < 1e-9 or yf < 1e-9 or zf < 1e-9:
            bc_type[f] = 2  # Householder symmetry
        elif xf > lx - 1e-9:
            bc_type[f] = 0  # Axial traction
            bc_val[f] = [sigma_0, 0.0, 0.0]

    cfg_lin = SolidConfig(
        material_model=SolidMaterialModel.LINEAR_ELASTIC,
        transient_mode=SolidTransientMode.STEADY,
        young_modulus=e_mod,
        poisson_ratio=nu,
        alpha_thermal=alpha_t,
        t_ref=300.0,
        tol_rel=1e-11,
    )
    res_lin = solver.solve_solid_fvm(
        mesh, cfg_lin, bc_type_face=bc_type, bc_val_face=bc_val, t_cell=np.full(nc, 300.0 + d_temp)
    )
    assert res_lin["report"].converged == 1
    assert res_lin["report"].max_continuity_err < 1e-13

    eps_xx = sigma_0 / e_mod + alpha_t * d_temp
    eps_lat = -nu * sigma_0 / e_mod + alpha_t * d_temp
    u_exact = np.column_stack([
        eps_xx * mesh.cell_centres[:, 0],
        eps_lat * mesh.cell_centres[:, 1],
        eps_lat * mesh.cell_centres[:, 2],
    ])
    u_rel_err = float(np.linalg.norm(res_lin["u"] - u_exact) / np.linalg.norm(u_exact))
    assert u_rel_err < 1e-10, f"Thermo-elastic displacement error too high: {u_rel_err:.3e}"
    assert float(np.max(np.abs(res_lin["sigma"][:, 0] - sigma_0))) / sigma_0 < 1e-10
    assert float(np.max(np.abs(res_lin["sigma"][:, 1:6]))) / sigma_0 < 1e-10

    # Part B: 25% Compressible Neo-Hookean stretch (lam_x = 1.25) with free lateral faces.
    lam_x = 1.25
    bc_type_nh = np.zeros(nf, dtype=np.int32)
    bc_val_nh = np.zeros((nf, 3), dtype=np.float64)
    for f in range(nf):
        if mesh.neighbour[f] >= 0:
            continue
        xf, yf, zf = mesh.face_centres[f]
        if xf < 1e-9 or yf < 1e-9 or zf < 1e-9:
            bc_type_nh[f] = 2  # Householder symmetry
        elif xf > lx - 1e-9:
            bc_type_nh[f] = 1  # Dirichlet axial stretch
            bc_val_nh[f] = [(lam_x - 1.0) * lx, 0.0, 0.0]

    e_nh, nu_nh = 1.0e6, 0.3
    mu_nh = e_nh / (2.0 * (1.0 + nu_nh))
    lam_nh = e_nh * nu_nh / ((1.0 + nu_nh) * (1.0 - 2.0 * nu_nh))
    # Analytical lateral stretch lam_y solving P_yy = mu*(lam_y - 1/lam_y) + lam*ln(lam_x*lam_y^2)/lam_y = 0.
    lam_y = 0.9
    for _ in range(40):
        j_val = lam_x * lam_y * lam_y
        f_val = mu_nh * (lam_y - 1.0 / lam_y) + lam_nh * math.log(j_val) / lam_y
        df_val = mu_nh * (1.0 + 1.0 / (lam_y * lam_y)) + lam_nh * (2.0 - math.log(j_val)) / (lam_y * lam_y)
        lam_y -= f_val / df_val

    # Set lateral Dirichlet component at x=L to match homogeneous uniaxial stretch.
    for f in range(nf):
        if mesh.neighbour[f] < 0 and mesh.face_centres[f, 0] > lx - 1e-9:
            bc_val_nh[f, 1] = (lam_y - 1.0) * mesh.face_centres[f, 1]
            bc_val_nh[f, 2] = (lam_y - 1.0) * mesh.face_centres[f, 2]

    cfg_nh = SolidConfig(
        material_model=SolidMaterialModel.NEO_HOOKEAN,
        transient_mode=SolidTransientMode.STEADY,
        max_newton_iters=30,
        young_modulus=e_nh,
        poisson_ratio=nu_nh,
        tol_rel=1e-10,
    )
    res_nh = solver.solve_solid_fvm(mesh, cfg_nh, bc_type_face=bc_type_nh, bc_val_face=bc_val_nh)
    assert res_nh["report"].converged == 1
    assert res_nh["report"].residual_p > 0.0  # min det(F) > 0
    j_exact = lam_x * lam_y * lam_y
    sig_xx_exact = (mu_nh * (lam_x * lam_x - 1.0) + lam_nh * math.log(j_exact)) / j_exact
    sig_err = float(np.max(np.abs(res_nh["sigma"][:, 0] - sig_xx_exact))) / abs(sig_xx_exact)
    assert sig_err < 1e-9, f"Neo-Hookean Cauchy stress error: {sig_err:.3e}"

    # Part C: Newmark-beta transient step updates velocity and acceleration cleanly.
    cfg_nm = SolidConfig(
        material_model=SolidMaterialModel.LINEAR_ELASTIC,
        transient_mode=SolidTransientMode.NEWMARK_BETA,
        young_modulus=e_mod,
        poisson_ratio=nu,
        dt=1e-4,
        tol_rel=1e-10,
    )
    res_nm = solver.solve_solid_fvm(
        mesh, cfg_nm, bc_type_face=bc_type, bc_val_face=bc_val,
        u_init=np.zeros((nc, 3)), v_init=np.zeros((nc, 3)), a_init=np.zeros((nc, 3)),
    )
    assert res_nm["report"].converged == 1
    assert float(np.linalg.norm(res_nm["v"])) > 0.0
    assert float(np.linalg.norm(res_nm["a"])) > 0.0


def test_p3f_fsi_iqn_ils_rbf_dual_conservation_and_bdf2_dgcl() -> None:
    """Verifies Wendland-C2 RBF dual conservation (<1e-13), 3D Simpson-BDF2-DGCL (<1e-13), and IQN-ILS convergence."""
    solver = SolidFsiSolver()
    rng = np.random.default_rng(42)

    # 1. Dual-conservative Wendland-C2 RBF on non-matching 3D clouds.
    solid_pts = rng.uniform(0.0, 1.0, size=(20, 3))
    fluid_pts = rng.uniform(0.05, 0.95, size=(35, 3))
    lin_mat = np.array([[0.12, -0.04, 0.03], [0.02, 0.09, -0.05], [-0.01, 0.06, 0.08]])
    shift = np.array([0.05, -0.02, 0.07])
    u_solid = solid_pts @ lin_mat.T + shift
    u_fluid_exact = fluid_pts @ lin_mat.T + shift
    f_fluid = rng.normal(0.0, 10.0, size=(35, 3))

    # 2. Moving triangulated 3D cube (12 boundary triangles) under non-rigid stretch over 2 steps.
    pts0 = np.array([
        [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
        [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
    ], dtype=np.float64)
    tris = np.array([
        [0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7],
        [0, 1, 5], [0, 5, 4], [2, 3, 7], [2, 7, 6],
        [0, 4, 7], [0, 7, 3], [1, 2, 6], [1, 6, 5],
    ], dtype=np.int32)
    pts1 = pts0 * np.array([1.15, 0.92, 1.08]) + np.array([0.05, -0.03, 0.02])
    pts2 = pts0 * np.array([1.32, 0.85, 1.18]) + np.array([0.11, -0.07, 0.06])
    v0, v1, v2 = 1.0, 1.15 * 0.92 * 1.08, 1.32 * 0.85 * 1.18
    dt = 0.02

    cfg = FsiConfig(coupling_mode=FsiCouplingMode.IQN_ILS, rbf_radius=2.5, dt=dt, omega_init=0.2, qr_tol=1e-12)
    step1 = solver.run_fsi_ale_step(
        cfg, solid_pts=solid_pts, fluid_pts=fluid_pts, u_solid=u_solid, f_fluid=f_fluid,
        tri_nodes=tris, pts_old=pts0, pts_new=pts1,
    )
    assert float(np.max(np.abs(step1["u_fluid"] - u_fluid_exact))) < 1e-12
    assert step1["metrics"]["rbf_force_err"] < 1e-13
    assert step1["metrics"]["rbf_work_err"] < 1e-13
    assert abs(step1["metrics"]["total_dV_curr"] - (v1 - v0)) < 1e-13

    step2 = solver.run_fsi_ale_step(
        cfg, tri_nodes=tris, pts_old=pts1, pts_new=pts2, dV_prev=step1["dV_curr"],
    )
    dvdt_exact = (3.0 * v2 - 4.0 * v1 + v0) / (2.0 * dt)
    assert abs(step2["metrics"]["total_dV_curr"] - (v2 - v1)) < 1e-13
    assert abs(float(np.sum(step2["vdot_bdf2"])) - dvdt_exact) < 1e-13

    # 3. IQN-ILS on stiff added-mass fixed-point problem x_tilde = H(x) = -2.5*A*x + b (divergent for Picard).
    a_stiff = np.array([[2.2, -0.4, 0.1], [-0.4, 1.9, -0.3], [0.1, -0.3, 2.5]], dtype=np.float64)
    b_rhs = np.array([1.0, -0.5, 0.8], dtype=np.float64)
    x_exact = np.linalg.solve(np.eye(3) + a_stiff, b_rhs)

    x_curr = np.zeros(3, dtype=np.float64)
    v_hist: List[np.ndarray] = []
    w_hist: List[np.ndarray] = []
    r_prev: np.ndarray | None = None
    xt_prev: np.ndarray | None = None
    max_rank = 0
    for _ in range(12):
        x_tilde = b_rhs - a_stiff @ x_curr
        r_curr = x_tilde - x_curr
        if r_prev is not None and xt_prev is not None:
            v_hist.insert(0, r_curr - r_prev)
            w_hist.insert(0, x_tilde - xt_prev)
        res_iqn = solver.run_fsi_ale_step(
            cfg,
            iqn_x_in=x_curr,
            iqn_r_in=r_curr,
            iqn_v_hist=np.asarray(v_hist) if v_hist else None,
            iqn_w_hist=np.asarray(w_hist) if w_hist else None,
        )
        max_rank = max(max_rank, res_iqn["metrics"]["iqn_rank"])
        r_prev, xt_prev = r_curr, x_tilde
        x_curr = res_iqn["iqn_x_next"]
        if float(np.linalg.norm(r_curr)) < 1e-12:
            break
    assert max_rank >= 1
    assert float(np.linalg.norm(x_curr - x_exact)) < 1e-10


def test_p3f_eulerian_fsi_logconf_spd_and_fluid_reset() -> None:
    """Verifies Fattal-Kupferman SPD Log-Conformation accuracy, SPD guarantee, and exact fluid B=I reset."""
    solver = SolidFsiSolver()
    g_mod = 2.5e4
    dt = 0.25
    gamma_dot = 4.0  # total shear gamma = 1.0
    ext_rate = 1.5

    # Cell 0: simple shear solid, Cell 1: uniaxial extension solid, Cell 2: fluid (must reset to B=I, tau=0).
    grad_u = np.zeros((3, 3, 3), dtype=np.float64)
    grad_u[0, 0, 1] = gamma_dot
    grad_u[1] = np.diag([ext_rate, -0.5 * ext_rate, -0.5 * ext_rate])
    grad_u[2] = np.array([[5.0, 3.0, -2.0], [1.0, -4.0, 2.0], [0.5, 1.5, -1.0]])

    solid_mask = np.array([1, 1, 0], dtype=np.int32)
    psi_init = np.zeros((3, 6), dtype=np.float64)
    psi_init[2] = [0.7, -0.3, 0.2, 0.4, -0.1, 0.5]  # non-zero stale fluid Psi must be reset identically

    cfg = FsiConfig(coupling_mode=FsiCouplingMode.EULERIAN_LOGCONF, dt=dt, shear_modulus=g_mod)
    res = solver.step_eulerian_logconf(grad_u, solid_mask, psi_init, cfg)

    assert res["min_eig_b"] > 0.0
    gam = gamma_dot * dt
    b_shear_exact = np.array([1.0 + gam * gam, 1.0, 1.0, gam, 0.0, 0.0])
    assert float(np.max(np.abs(res["b"][0] - b_shear_exact))) < 1e-10
    assert float(np.max(np.abs(res["tau"][0] - g_mod * (b_shear_exact - np.array([1, 1, 1, 0, 0, 0]))))) < 1e-6

    b_ext_exact = np.array([math.exp(2.0 * ext_rate * dt), math.exp(-ext_rate * dt), math.exp(-ext_rate * dt), 0.0, 0.0, 0.0])
    assert float(np.max(np.abs(res["b"][1] - b_ext_exact))) < 1e-10

    # Exact fluid reset check
    assert np.all(res["psi"][2] == 0.0)
    assert np.all(res["b"][2] == np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]))
    assert np.all(res["tau"][2] == 0.0)


def test_p3f_turbomachinery_rodrigues_ami_and_skew_hb() -> None:
    """Verifies 4x4 Rodrigues [R,0;0,1], 2*pi-periodic AMI row normalization & flux conservation, and skew-symmetric HB."""
    solver = SolidFsiSolver()
    axis = [1.0, 2.0, -1.5]
    theta = 1.23456789
    two_pi = 2.0 * math.pi

    nr, ns = 7, 11
    r_edges = np.linspace(0.0, two_pi, nr + 1)
    s_edges = np.linspace(0.0, two_pi, ns + 1)
    n_h = 3
    hb_omega = 2.0 * math.pi * 50.0

    res = solver.eval_turbomachinery_ami_hb(
        omega_axis=axis,
        theta_rad=theta,
        rotor_theta0=r_edges[:-1],
        rotor_theta1=r_edges[1:],
        stator_theta0=s_edges[:-1],
        stator_theta1=s_edges[1:],
        n_harmonics=n_h,
        hb_omega=hb_omega,
    )

    # 1. 4x4 Rodrigues matrix [R, 0; 0, 1]
    t_nb = res["t_nb_4x4"]
    r_mat = t_nb[:3, :3]
    assert float(np.max(np.abs(r_mat.T @ r_mat - np.eye(3)))) < 1e-14
    assert abs(float(np.linalg.det(r_mat)) - 1.0) < 1e-14
    assert t_nb[3, 3] == 1.0 and float(np.max(np.abs(t_nb[:3, 3]))) == 0.0 and float(np.max(np.abs(t_nb[3, :3]))) == 0.0

    # 2. 2*pi-periodic AMI overlap weights
    ami_w = res["ami_weights"]
    assert ami_w.shape == (nr, ns)
    assert float(np.max(np.abs(np.sum(ami_w, axis=1) - 1.0))) < 1e-14
    rotor_flux = np.linspace(1.0, 7.0, nr)
    stator_flux = ami_w.T @ rotor_flux
    assert abs(float(np.sum(stator_flux)) - float(np.sum(rotor_flux))) < 1e-13

    # 3. Skew-symmetric HB operator E
    e_mat = res["hb_e_mat"]
    n_t = 2 * n_h + 1
    assert e_mat.shape == (n_t, n_t)
    assert float(np.max(np.abs(e_mat + e_mat.T))) < 1e-13
    u_rand = np.array([1.2, -0.7, 2.3, -1.5, 0.4, 0.9, -2.1])
    assert abs(float(u_rand @ e_mat @ u_rand)) < 1e-12
    t_inst = np.arange(n_t, dtype=np.float64) * (two_pi / (hb_omega * n_t))
    for k in range(1, n_h + 1):
        u_sig = np.sin(k * hb_omega * t_inst)
        du_exact = k * hb_omega * np.cos(k * hb_omega * t_inst)
        assert float(np.max(np.abs(e_mat @ u_sig - du_exact))) < 1e-11
