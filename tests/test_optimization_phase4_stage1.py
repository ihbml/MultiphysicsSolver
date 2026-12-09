"""Phase 4 Stage 1 — Mandatory Go/No-Go Verification Suite (`backend/optimization/`).

Covers:
  - C-ABI layout parity for Phase 4 structs against `abi/cfd_abi.toml`.
  - Gate 1: Hard Brinkman forward convergence (< 1e-10) across Da ~ 1e-5..1e-7.
  - Gate 2: End-to-End Complex-Step (h_cs = 1e-30) over full chain on skewed 3D
    polyhedral mesh (< 1e-9) + `frozen_D` counter-proof (> 1e-2) + graded FVM
    Helmholtz adjoint dot-product test (< 1e-13).
  - Gate 3: Borrvall-Petersson pipe bend, coupled Thermo-Fluid CHT cooling
    channel with live OS-SHM `CFDFLD03` v3 readback, `accepted_state` vs
    `trial_state` rollback safety, and `LbfgsBDriver` parity.
"""

from __future__ import annotations

import math
import uuid
from typing import Callable, List, Tuple

import numpy as np

from backend.meshing.difvm_topology import compute_difvm_topology_native
from backend.meshing.models import UnstructuredMesh
from backend.optimization import (
    BrinkmanOptConfig,
    ContinuationSchedule,
    ContinuationStage,
    GcmmaDriver,
    LbfgsBDriver,
    OptEvalResult,
    SimpHelmholtzMapping,
    SolverOptHelmholtzConfigC,
    ThermoFluidBrinkmanEvaluator,
    native_brinkman_eval,
    native_helmholtz_adjoint,
    native_helmholtz_forward,
    native_verify_complex_step,
)
from backend.solver.native_driver import (
    PatchBC,
    SolverPatchBcType,
    SolverThermalBcType,
)
from backend.native_rust.shm_field_ring import ShmFieldRingReader
from tools.abi_gen import verify_solver_abi_against_schema


def _build_hex_mesh(
    xs: np.ndarray,
    ys: np.ndarray,
    zs: np.ndarray,
    *,
    skew_amp: float = 0.0,
    patch_classifier: Callable[[np.ndarray, float, float, float], str],
    patch_specs: dict[str, Tuple[SolverPatchBcType, SolverThermalBcType, Tuple[float, float, float], float, float, float]],
) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    """Builds a verified hex/skewed polyhedral `UnstructuredMesh` with ordered patches."""
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
    lx = float(xs[-1] - xs[0])
    ly = float(ys[-1] - ys[0])
    lz = float(zs[-1] - zs[0])

    pts = []
    pidx = {}
    for k in range(nz + 1):
        w = k / max(nz, 1)
        for j in range(ny + 1):
            v = j / max(ny, 1)
            for i in range(nx + 1):
                u = i / max(nx, 1)
                pidx[(i, j, k)] = len(pts)
                px, py, pz = float(xs[i]), float(ys[j]), float(zs[k])
                if skew_amp != 0.0 and 0 < i < nx and 0 < j < ny:
                    s = math.sin(math.pi * u) * math.sin(math.pi * v)
                    px += skew_amp * lx * 0.25 * s * math.cos(math.pi * w)
                    py += skew_amp * ly * 0.25 * s * (1.0 - 0.5 * w)
                    if nz > 1 and 0 < k < nz:
                        pz += skew_amp * lz * 0.20 * s * math.sin(math.pi * w)
                pts.append([px, py, pz])

    cells = [
        np.array(
            [
                pidx[(i, j, k)],
                pidx[(i + 1, j, k)],
                pidx[(i + 1, j + 1, k)],
                pidx[(i, j + 1, k)],
                pidx[(i, j, k + 1)],
                pidx[(i + 1, j, k + 1)],
                pidx[(i + 1, j + 1, k + 1)],
                pidx[(i, j + 1, k + 1)],
            ],
            dtype=np.int64,
        )
        for k in range(nz)
        for j in range(ny)
        for i in range(nx)
    ]
    raw = compute_difvm_topology_native(np.asarray(pts, dtype=np.float64), cells)
    int_idx = [int(f) for f in np.where(raw.neighbour >= 0)[0]]
    bnd_idx = [int(f) for f in np.where(raw.neighbour < 0)[0]]

    buckets: dict[str, List[int]] = {name: [] for name in patch_specs}
    for f in bnd_idx:
        name = patch_classifier(raw.face_centres[f], lx, ly, lz)
        buckets[name].append(f)

    perm = list(int_idx)
    patches: List[PatchBC] = []
    cursor = len(int_idx)
    pid = 0
    for name, (bc_t, t_bc_t, u_val, p_val, t_val, q_val) in patch_specs.items():
        faces_p = buckets[name]
        if not faces_p:
            continue
        perm.extend(faces_p)
        patches.append(
            PatchBC(
                name=name,
                start_face=cursor,
                num_faces=len(faces_p),
                bc_type=bc_t,
                t_bc_type=t_bc_t,
                u_val=u_val,
                p_val=p_val,
                t_val=t_val,
                q_val=q_val,
                region_id=0,
                patch_id=pid,
            )
        )
        cursor += len(faces_p)
        pid += 1

    perm_a = np.asarray(perm, dtype=np.int64)
    boundaries = {
        p.name: {"startFace": p.start_face, "nFaces": p.num_faces}
        for p in patches
    }
    mesh = UnstructuredMesh(
        points=raw.points,
        faces=[raw.faces[i] for i in perm],
        cells=raw.cells,
        owner=raw.owner[perm_a].copy(),
        neighbour=raw.neighbour[perm_a].copy(),
        cell_centres=raw.cell_centres.copy(),
        cell_volumes=raw.cell_volumes.copy(),
        face_centres=raw.face_centres[perm_a].copy(),
        face_areas=raw.face_areas[perm_a].copy(),
        delta_f=raw.delta_f[perm_a].copy(),
        k_f=raw.k_f[perm_a].copy(),
        boundaries=boundaries,
    )
    return mesh, patches


def _make_3d_duct(
    nx: int = 5,
    ny: int = 3,
    nz: int = 2,
    *,
    lx: float = 1.0,
    ly: float = 0.5,
    lz: float = 0.25,
    skew_amp: float = 0.0,
    wall_flux: float = 0.0,
    empty_z: bool = False,
) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    xs = np.linspace(0.0, lx, nx + 1)
    ys = np.linspace(0.0, ly, ny + 1)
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

    z_bc = SolverPatchBcType.EMPTY if empty_z else SolverPatchBcType.WALL_NOSLIP
    wall_t = (
        SolverThermalBcType.FIXED_FLUX
        if wall_flux != 0.0
        else SolverThermalBcType.ZERO_GRADIENT
    )
    specs = {
        "inlet": (SolverPatchBcType.INLET_VELOCITY, SolverThermalBcType.FIXED_VALUE, (1.0, 0.0, 0.0), 0.0, 300.0, 0.0),
        "outlet": (SolverPatchBcType.OUTLET_PRESSURE, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0),
        "wall_bottom": (SolverPatchBcType.WALL_NOSLIP, wall_t, (0.0, 0.0, 0.0), 0.0, 300.0, wall_flux),
        "wall_top": (SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0),
        "z_sides": (z_bc, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0),
    }
    return _build_hex_mesh(xs, ys, zs, skew_amp=skew_amp, patch_classifier=classify, patch_specs=specs)


def _make_pipe_bend_2d(n: int = 8) -> Tuple[UnstructuredMesh, List[PatchBC], np.ndarray]:
    """Builds a Borrvall-Petersson 2D bend (1-cell z-extruded with BC_EMPTY)."""
    xs = np.linspace(0.0, 1.0, n + 1)
    ys = np.linspace(0.0, 1.0, n + 1)
    zs = np.linspace(0.0, 0.1, 2)

    def classify(fc: np.ndarray, Lx: float, Ly: float, Lz: float) -> str:
        if fc[2] <= 1e-8 or fc[2] >= Lz - 1e-8:
            return "empty_z"
        if fc[0] <= 1e-8 and 0.625 <= fc[1] <= 0.875:
            return "inlet"
        if fc[1] <= 1e-8 and 0.625 <= fc[0] <= 0.875:
            return "outlet"
        return "walls"

    specs = {
        "inlet": (SolverPatchBcType.INLET_VELOCITY, SolverThermalBcType.FIXED_VALUE, (1.0, 0.0, 0.0), 0.0, 300.0, 0.0),
        "outlet": (SolverPatchBcType.OUTLET_PRESSURE, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0),
        "walls": (SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0),
        "empty_z": (SolverPatchBcType.EMPTY, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0),
    }
    mesh, patches = _build_hex_mesh(xs, ys, zs, patch_classifier=classify, patch_specs=specs)

    # Non-design frozen_fluid buffer layer immediately adjacent to inlet & outlet.
    mask = np.zeros(mesh.num_cells, dtype=np.int32)
    dx = 1.0 / n
    for c in range(mesh.num_cells):
        cx, cy, _ = mesh.cell_centres[c]
        if cx < dx and 0.625 <= cy <= 0.875:
            mask[c] = 1
        elif cy < dx and 0.625 <= cx <= 0.875:
            mask[c] = 1
    return mesh, patches, mask


def test_phase4_abi_layout_verified() -> None:
    """Confirms all Phase 4 C-ABI structs match `abi/cfd_abi.toml`."""
    res = verify_solver_abi_against_schema(require_dll=True)
    assert res["native_checked"] is True
    assert res["solver_abi_version"] >= 2


def test_gate1_hard_brinkman_forward_convergence() -> None:
    """Gate 1: Hard 0/1 Brinkman obstacle converges < 1e-10 across Da ~ 1e-5..1e-7."""
    mesh, patches = _make_3d_duct(nx=6, ny=4, nz=2, wall_flux=500.0)
    nc = mesh.num_cells

    # Sharp 0/1 solid obstacle in the middle of the duct.
    gamma_bar = np.ones(nc, dtype=np.float64)
    for c in range(nc):
        cx, cy, _ = mesh.cell_centres[c]
        if 0.32 <= cx <= 0.68 and 0.12 <= cy <= 0.38:
            gamma_bar[c] = 0.0

    for alpha_max in (1.0e5, 1.0e6, 1.0e7):
        cfg = BrinkmanOptConfig(
            rho=1.0,
            mu=0.05,
            cp=1000.0,
            k_fluid=0.6,
            k_solid=15.0,
            alpha_min=0.0,
            alpha_max=alpha_max,
            q_alpha=0.1,
            q_k=0.5,
            q_vol_solid=2.0e4,
            tol_primal=1e-12,
            max_newton_iters=40,
            max_gmres_iters=500,
            w_dp=1.0,
            w_ks=0.5,
        )
        u = np.zeros((nc, 3), dtype=np.float64)
        p = np.zeros(nc, dtype=np.float64)
        t = np.full(nc, 300.0, dtype=np.float64)
        rep, _ = native_brinkman_eval(mesh, patches, gamma_bar, cfg, u, p, t, solve_adjoint=False)

        assert rep.primal_converged == 1, f"Failed convergence at alpha_max={alpha_max}: res={rep.primal_res_rel}"
        assert rep.primal_res_rel < 1e-10, f"Residual too high at alpha_max={alpha_max}: {rep.primal_res_rel}"
        assert np.all(np.isfinite(u)) and np.all(np.isfinite(p)) and np.all(np.isfinite(t))
        assert rep.pressure_drop_pa > 0.0
        assert rep.max_solid_vel_ratio < 1e-3, (
            f"Peclet leakage failed at alpha_max={alpha_max}: {rep.max_solid_vel_ratio}"
        )


def test_gate2_end_to_end_complex_step_and_frozen_d_counterproof() -> None:
    """Gate 2: Full-chain complex-step (h=1e-30) < 1e-9 + frozen_D counter-proof > 1e-2."""
    mesh, patches = _make_3d_duct(nx=4, ny=3, nz=2, skew_amp=0.25, wall_flux=1500.0)
    nc = mesh.num_cells

    # Non-design mask: freeze inlet cell 0 as fluid (1) and corner cell as solid (2).
    mask = np.zeros(nc, dtype=np.int32)
    mask[0] = 1
    mask[nc - 1] = 2

    rng = np.random.default_rng(42)
    x = rng.uniform(0.15, 0.85, size=nc)

    helm_cfg = SolverOptHelmholtzConfigC(
        max_cg_iters=2000,
        use_heaviside=1,
        r_filter=0.14,
        beta=3.0,
        eta=0.5,
        cg_tol=1e-14,
        pad0=0.0,
    )
    brink_cfg = BrinkmanOptConfig(
        rho=1.0,
        mu=0.05,
        cp=1000.0,
        k_fluid=0.6,
        k_solid=12.0,
        alpha_min=0.0,
        alpha_max=2.0e3,
        q_alpha=0.1,
        q_k=0.5,
        q_vol_fluid=0.0,
        q_vol_solid=3.0e4,
        tol_primal=1e-13,
        tol_adjoint=1e-13,
        w_dp=1.0,
        w_t_mean=0.2,
        w_t_comp=0.05,
        w_ks=0.5,
        ks_rho=0.4,
        t_ref=300.0,
        include_rhie_chow_d_gamma=True,
    )

    probes = np.array([0, 1, 5, 10, 13, nc - 2, nc - 1], dtype=np.int32)
    exact_res = native_verify_complex_step(
        mesh, patches, x, helm_cfg, brink_cfg, probes, non_design_mask=mask
    )
    assert exact_res["max_rel_err"] < 1e-9, (
        f"End-to-end complex-step failed: max_rel={exact_res['max_rel_err']:.3e}, "
        f"adj={exact_res['grad_adj']}, cs={exact_res['grad_cs']}"
    )
    # Non-design cells must have identically zero sensitivity.
    assert abs(exact_res["grad_adj"][0]) == 0.0
    assert abs(exact_res["grad_adj"][-1]) == 0.0

    # Counter-proof: disabling dD_f/dgamma (frozen-D) must fail noticeably!
    frozen_cfg = BrinkmanOptConfig(**{**brink_cfg.__dict__, "include_rhie_chow_d_gamma": False})
    frozen_res = native_verify_complex_step(
        mesh, patches, x, helm_cfg, frozen_cfg, probes, non_design_mask=mask
    )
    assert frozen_res["max_rel_err"] > 1e-2, (
        f"Expected frozen-D to fail (> 1e-2) to prove dD_f/dgamma is active, "
        f"got {frozen_res['max_rel_err']:.3e}"
    )


def test_gate2_graded_helmholtz_adjoint_dot_product() -> None:
    """Verifies exact volume-weighted FVM Helmholtz transpose on a 4x-graded mesh."""
    xs = np.array([0.0, 0.05, 0.13, 0.28, 0.55, 1.0], dtype=np.float64)
    ys = np.array([0.0, 0.06, 0.18, 0.40, 0.75], dtype=np.float64)
    zs = np.array([0.0, 0.10, 0.30], dtype=np.float64)
    specs = {
        "all": (SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0),
    }
    mesh, _ = _build_hex_mesh(
        xs, ys, zs,
        skew_amp=0.15,
        patch_classifier=lambda _fc, _lx, _ly, _lz: "all",
        patch_specs=specs,
    )
    nc = mesh.num_cells
    rng = np.random.default_rng(123)
    x = rng.uniform(0.0, 1.0, size=nc)
    y = rng.normal(0.0, 1.0, size=nc)

    hcfg = SolverOptHelmholtzConfigC(
        max_cg_iters=3000,
        use_heaviside=0,
        r_filter=0.15,
        beta=1.0,
        eta=0.5,
        cg_tol=1e-15,
        pad0=0.0,
    )
    gt, gb, _ = native_helmholtz_forward(mesh, x, hcfg)
    ft_y, _ = native_helmholtz_adjoint(mesh, gt, y, hcfg)

    lhs = float(np.dot(gb, y))
    rhs = float(np.dot(x, ft_y))
    rel_err = abs(lhs - rhs) / max(abs(lhs), 1e-12)
    assert rel_err < 1e-13, f"Graded Helmholtz adjoint mismatch: {rel_err:.3e}"


def test_gate3_borrvall_petersson_pipe_bend_gcmma() -> None:
    """Gate 3A: Borrvall-Petersson 2D pipe bend with GCMMA + Continuation + Non-Design mask."""
    mesh, patches, mask = _make_pipe_bend_2d(n=8)
    nc = mesh.num_cells

    mapping = SimpHelmholtzMapping(
        mesh, r_filter=0.06, beta=1.0, eta=0.5, use_heaviside=True, non_design_mask=mask
    )
    cfg = BrinkmanOptConfig(
        rho=1.0,
        mu=0.05,
        cp=1000.0,
        k_fluid=0.6,
        k_solid=10.0,
        alpha_min=0.0,
        alpha_max=2.0e5,
        q_alpha=0.1,
        tol_primal=1e-11,
        tol_adjoint=1e-11,
        w_dp=1.0,
        w_t_mean=0.0,
        w_ks=0.0,
    )
    evaluator = ThermoFluidBrinkmanEvaluator(
        mesh, patches, mapping, cfg, vol_frac_max=0.35, non_design_mask=mask
    )
    schedule = ContinuationSchedule(
        stages=[
            ContinuationStage(beta=1.0, alpha_max=2.0e3, q_alpha=0.1, max_iters=6, move_limit=0.15),
            ContinuationStage(beta=4.0, alpha_max=2.0e4, q_alpha=0.1, max_iters=6, move_limit=0.10),
            ContinuationStage(beta=12.0, alpha_max=2.0e5, q_alpha=0.1, max_iters=6, move_limit=0.08),
        ]
    )

    x0 = np.full(nc, 0.35, dtype=np.float64)
    # Measure baseline pressure drop at final alpha_max for fair comparison.
    baseline_cfg = BrinkmanOptConfig(**{**cfg.__dict__, "alpha_max": 2.0e5})
    u_b = np.zeros((nc, 3), dtype=np.float64)
    p_b = np.zeros(nc, dtype=np.float64)
    t_b = np.full(nc, 300.0, dtype=np.float64)
    base_rep, _ = native_brinkman_eval(
        mesh, patches, np.where(mask == 1, 1.0, 0.35), baseline_cfg, u_b, p_b, t_b, solve_adjoint=False
    )

    driver = GcmmaDriver(max_inner_iters=6)
    res = driver.optimize(
        evaluator,
        x0,
        np.zeros(nc, dtype=np.float64),
        np.ones(nc, dtype=np.float64),
        schedule=schedule,
    )

    assert res.converged
    assert len(res.history) >= 6
    final_dp = res.history[-1].f_raw
    assert final_dp < 0.65 * base_rep.pressure_drop_pa, (
        f"Expected significant bend pressure-drop reduction: final={final_dp:.3f} vs base={base_rep.pressure_drop_pa:.3f}"
    )
    assert res.g_opt[0] <= 2e-2, f"Volume constraint violated: g={res.g_opt[0]:.4f}"
    assert res.history[-1].m_nd_pct < 55.0, f"Design remained too gray: M_nd={res.history[-1].m_nd_pct:.1f}%"
    assert res.peclet_report is not None and res.peclet_report.passed, (
        f"Peclet leakage guard failed: {res.peclet_report}"
    )


def test_gate3_thermo_fluid_cht_cooling_channel_and_shm_streaming() -> None:
    """Gate 3B: Coupled Thermo-Fluid CHT channel with KS(T) + live OS-SHM v3 readback."""
    mesh, patches = _make_3d_duct(nx=8, ny=6, nz=1, lx=1.0, ly=0.6, lz=0.1, wall_flux=800.0, empty_z=True)
    nc = mesh.num_cells
    mask = np.zeros(nc, dtype=np.int32)
    for c in range(nc):
        cx = mesh.cell_centres[c, 0]
        if cx < 0.13 or cx > 0.87:
            mask[c] = 1

    ring_name = f"cfd_opt_p4_{uuid.uuid4().hex[:10]}"
    mapping = SimpHelmholtzMapping(
        mesh, r_filter=0.06, beta=2.0, eta=0.5, use_heaviside=True, non_design_mask=mask
    )
    cfg = BrinkmanOptConfig(
        rho=1.0,
        mu=0.05,
        cp=1000.0,
        k_fluid=0.6,
        k_solid=15.0,
        alpha_min=0.0,
        alpha_max=1.0e5,
        q_alpha=0.1,
        q_k=0.5,
        q_vol_fluid=0.0,
        q_vol_solid=3.0e4,
        tol_primal=1e-11,
        tol_adjoint=1e-11,
        w_dp=1.0,
        w_t_mean=0.2,
        w_ks=1.0,
        ks_rho=0.2,
        t_ref=300.0,
    )

    with ThermoFluidBrinkmanEvaluator(
        mesh,
        patches,
        mapping,
        cfg,
        vol_frac_max=0.45,
        non_design_mask=mask,
        shm_ring_name=ring_name,
        shm_payload_bytes=2 * 1024 * 1024,
    ) as evaluator:
        driver = GcmmaDriver(max_outer_iters=8, max_inner_iters=5, move_limit=0.12)
        x0 = np.full(nc, 0.45, dtype=np.float64)
        res = driver.optimize(
            evaluator,
            x0,
            np.zeros(nc, dtype=np.float64),
            np.ones(nc, dtype=np.float64),
        )
        assert res.converged
        assert len(res.history) >= 3
        assert res.history[-1].f_raw < res.history[0].f_raw
        assert res.peclet_report is not None and res.peclet_report.passed

        # Verify live OS-SHM CFDFLD03 v3 readback of gamma, U, p, T.
        with ShmFieldRingReader(ring_name) as reader:
            step_id, _sim_t, meta = reader.list_fields()
            assert step_id >= 1
            meta_map = {nm: (dt, comps, length) for nm, dt, comps, length in meta}
            for key in ("gamma", "U", "p", "T"):
                assert key in meta_map
            acc_u, acc_p, acc_t, acc_g = evaluator.accepted_state
            for key, expected in (("gamma", acc_g), ("U", acc_u), ("p", acc_p), ("T", acc_t)):
                dt, _comps, length = meta_map[key]
                got = reader.read_field(key, dt, length)
                assert got is not None
                assert np.allclose(got[2], expected, atol=1e-12)


def test_gate3_warmstart_rollback_and_lbfgsb_driver() -> None:
    """Gate 3C: Verified accepted_state rollback on failed trial + LbfgsBDriver parity."""
    mesh, patches = _make_3d_duct(nx=5, ny=4, nz=1, lx=1.0, ly=0.5, lz=0.1, empty_z=True)
    nc = mesh.num_cells
    mapping = SimpHelmholtzMapping(mesh, r_filter=0.08, beta=1.0, eta=0.5, use_heaviside=True)
    cfg = BrinkmanOptConfig(
        rho=1.0, mu=0.05, alpha_max=1.0e4, q_alpha=0.1, w_dp=1.0, tol_primal=1e-11, tol_adjoint=1e-11
    )

    # 1. Rollback isolation test: inject a single failed trial in GCMMA inner loop.
    base_eval = ThermoFluidBrinkmanEvaluator(mesh, patches, mapping, cfg, vol_frac_max=0.5)

    class _FaultInjectingEvaluator:
        def __init__(self, inner: ThermoFluidBrinkmanEvaluator) -> None:
            self._inner = inner
            self._injected = False
            self.rollback_verified = False

        @property
        def n_design(self) -> int:
            return self._inner.n_design

        @property
        def n_constraints(self) -> int:
            return self._inner.n_constraints

        @property
        def forward_evals(self) -> int:
            return self._inner.forward_evals

        @property
        def adjoint_evals(self) -> int:
            return self._inner.adjoint_evals

        @property
        def accepted_state(self):
            return self._inner.accepted_state

        def apply_continuation_stage(self, stage: ContinuationStage) -> None:
            self._inner.apply_continuation_stage(stage)

        def evaluate(self, x: np.ndarray, *, need_grad: bool = True) -> OptEvalResult:
            if not need_grad and not self._injected:
                self._injected = True
                snap_u, snap_p, snap_t, snap_g = self._inner.accepted_state
                # Corrupt trial buffer and signal non-convergence.
                self._inner._trial_u[:] = np.nan
                res = OptEvalResult(
                    f=float("inf"),
                    g=np.zeros(self.n_constraints, dtype=np.float64),
                    df_dx=None,
                    dg_dx=None,
                    solver_converged=False,
                )
                # Confirm accepted_state is untouched!
                cur_u, cur_p, cur_t, cur_g = self._inner.accepted_state
                self.rollback_verified = bool(
                    np.array_equal(snap_u, cur_u)
                    and np.array_equal(snap_p, cur_p)
                    and np.array_equal(snap_t, cur_t)
                    and np.array_equal(snap_g, cur_g)
                )
                return res
            return self._inner.evaluate(x, need_grad=need_grad)

        def accept_trial(self) -> None:
            self._inner.accept_trial()

        def discard_trial(self) -> None:
            self._inner.discard_trial()

    fault_eval = _FaultInjectingEvaluator(base_eval)
    gcmma = GcmmaDriver(max_outer_iters=3, max_inner_iters=5, move_limit=0.1)
    x0 = np.full(nc, 0.5, dtype=np.float64)
    res_g = gcmma.optimize(fault_eval, x0, np.zeros(nc), np.ones(nc))
    assert fault_eval.rollback_verified
    assert res_g.converged
    assert np.all(np.isfinite(base_eval.accepted_state[0]))

    # 2. L-BFGS-B driver over the exact same OptEvalResult contract.
    lbfgs_eval = ThermoFluidBrinkmanEvaluator(mesh, patches, mapping, cfg, vol_frac_max=0.5)
    lbfgs = LbfgsBDriver(max_iters=6, constraint_penalty=20.0)
    res_l = lbfgs.optimize(lbfgs_eval, x0, np.zeros(nc), np.ones(nc))
    assert res_l.converged
    assert len(res_l.history) >= 2
    assert res_l.f_opt <= 1.0 + 1e-6
