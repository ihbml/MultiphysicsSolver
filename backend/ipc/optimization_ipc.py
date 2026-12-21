"""Phase 4 Optimization IPC Bridge & Checkpoint Export (`backend/ipc/optimization_ipc.py`).

Exposes all Phase 4 optimization stages (`Stage 1` GCMMA TopOpt, `Stage 2` SLSQP
Shape Opt, `Stage 3` Global->Local Hybrid, `Stage 4A` 3-Field Robust, `Stage 4B`
Generalized FOSM, `Stage 4C` TopOpt-to-CAD Super-Elements Body-Fitted Bridge) to
the JSON-RPC 2.0 / NDJSON IPC service with live `IterationEvent` telemetry and
compressed `.npz` + JSON sidecar checkpointing.
"""

from __future__ import annotations

import json
from pathlib import Path
import time
import uuid
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np

from backend.ipc.results_compare_handlers import load_case_mesh_and_bcs
from backend.ipc.telemetry import IterationEvent
from backend.meshing.difvm_topology import compute_difvm_topology
from backend.meshing.models import CellType, UnstructuredMesh
from backend.optimization import (
    BrinkmanOptConfig,
    ContinuationSchedule,
    ContinuationStage,
    FfdLatticeShapeMapping,
    FosmRobustEvaluator,
    GcmmaDriver,
    HybridGlobalLocalDriver,
    RobustThreeFieldEvaluator,
    ShapeMultiphysicsEvaluator,
    SimpHelmholtzMapping,
    SlsqpDriver,
    ThermoFluidBrinkmanEvaluator,
    TopOptBodyFittedBridge,
    UncertainParameter,
)
from backend.solver.native_driver import PatchBC, SolverPatchBcType, SolverThermalBcType


def get_optimization_capabilities() -> Dict[str, Any]:
    """Returns JSON-serializable Phase 4 optimization capabilities for the frontend."""
    return {
        "schema_version": "phase4_opt_v1",
        "modes": [
            "topopt_gcmma",
            "shape_slsqp",
            "global_hybrid",
            "robust_3field",
            "fosm_robust",
            "body_fitted_bridge",
        ],
        "stages": {
            "stage1_topopt_gcmma": {"driver": "GCMMA", "adjoint": "discrete_ift_cpp20_cpr"},
            "stage2_shape_slsqp": {"driver": "SLSQP", "adjoint": "sparse_ad_polyhedral_cpp20"},
            "stage3_global_hybrid": {"drivers": ["DE", "PSO", "LHS"], "handoff": "SLSQP"},
            "stage4a_robust_3field": {"projection": "eroded_intermediate_dilated_ks"},
            "stage4b_fosm": {"adjoint_budget_max": 3, "covariance": "full_spd"},
            "stage4c_body_fitted_bridge": {"extractor": "stromberg_23class_super_elements"},
        },
        "design_mappings": [
            "simp_helmholtz",
            "nurbs_rbf",
            "ffd_lattice",
            "differentiable_cad",
        ],
        "checkpoint_formats": ["npz", "json_sidecar"],
    }


def save_optimization_checkpoint(
    path: str | Path,
    *,
    mode: str,
    x_opt: np.ndarray,
    f_opt: float,
    g_opt: np.ndarray,
    metrics: Dict[str, Any],
    fields: Optional[Dict[str, np.ndarray]] = None,
) -> str:
    """Writes a compressed `.npz` checkpoint + `.json` metadata sidecar."""
    out = Path(path)
    if out.suffix.lower() != ".npz":
        out = out.with_suffix(".npz")
    out.parent.mkdir(parents=True, exist_ok=True)

    arrays: Dict[str, np.ndarray] = {
        "x_opt": np.asarray(x_opt, dtype=np.float64),
        "g_opt": np.asarray(g_opt, dtype=np.float64),
    }
    if fields:
        for k, v in fields.items():
            arrays[str(k)] = np.asarray(v, dtype=np.float64)
    np.savez_compressed(out, **arrays)

    sidecar = out.with_suffix(".json")
    meta = {
        "format": "cfdsolver_opt_checkpoint_v1",
        "mode": mode,
        "f_opt": float(f_opt),
        "n_design": int(arrays["x_opt"].size),
        "array_keys": sorted(arrays.keys()),
        "metrics": {
            k: (v.tolist() if isinstance(v, np.ndarray) else v)
            for k, v in metrics.items()
            if isinstance(v, (int, float, str, bool, list, dict, np.ndarray))
        },
    }
    sidecar.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return str(out)


def _build_duct_from_params(mesh_cfg: Dict[str, Any]) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    """Builds a structured 3D hex duct mesh & PatchBCs from JSON parameters."""
    nx = max(2, int(mesh_cfg.get("nx", 4)))
    ny = max(2, int(mesh_cfg.get("ny", 3)))
    nz = max(2, int(mesh_cfg.get("nz", 2)))
    lx = float(mesh_cfg.get("lx", 1.0))
    ly = float(mesh_cfg.get("ly", 0.5))
    lz = float(mesh_cfg.get("lz", 0.35))
    u_in = float(mesh_cfg.get("u_in", 0.5))
    wall_flux = float(mesh_cfg.get("wall_flux", 400.0))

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
                        _nid(i, j, k), _nid(i + 1, j, k), _nid(i + 1, j + 1, k), _nid(i, j + 1, k),
                        _nid(i, j, k + 1), _nid(i + 1, j, k + 1), _nid(i + 1, j + 1, k + 1), _nid(i, j + 1, k + 1),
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


def _build_ffd_bottom_wall(mesh: UnstructuredMesh, dims: Tuple[int, int, int]) -> FfdLatticeShapeMapping:
    nx_c, ny_c, nz_c = dims
    active = [
        3 * ((i * ny_c + j) * nz_c + 0) + 2
        for i in range(1, nx_c - 1)
        for j in range(ny_c)
    ]
    z_max = float(np.max(mesh.points[:, 2])) + 0.02
    return FfdLatticeShapeMapping(
        mesh.points,
        dims=dims,
        active_cp_dofs=active,
        clearance_bounds=(2, -0.06, z_max),
    )


def run_optimization_job(
    params: Dict[str, Any],
    *,
    on_event: Optional[Callable[[Dict[str, Any]], None]] = None,
) -> Dict[str, Any]:
    """Executes any Phase 4 optimization mode and returns metrics + NDJSON telemetry."""
    t0 = time.perf_counter()
    run_id = f"opt_{uuid.uuid4().hex[:10]}"
    mode = str(params.get("mode", "shape_slsqp"))
    valid_modes = set(get_optimization_capabilities()["modes"])
    if mode not in valid_modes:
        raise ValueError(f"Unsupported optimization mode {mode!r}; expected one of {sorted(valid_modes)}")

    case_dir_raw = params.get("case_dir")
    if case_dir_raw and (Path(case_dir_raw) / "constant" / "polyMesh").exists():
        mesh, patches = load_case_mesh_and_bcs(str(case_dir_raw), params.get("patch_bcs"))
    else:
        mesh, patches = _build_duct_from_params(dict(params.get("mesh", {})))
    phys = dict(params.get("physics", {}))
    cfg = BrinkmanOptConfig(
        rho=float(phys.get("rho", 1.0)),
        mu=float(phys.get("mu", 0.05)),
        cp=float(phys.get("cp", 1000.0)),
        k_fluid=float(phys.get("k_fluid", 0.6)),
        k_solid=float(phys.get("k_solid", 12.0)),
        alpha_max=float(phys.get("alpha_max", 1500.0)),
        q_alpha=float(phys.get("q_alpha", 0.1)),
        tol_primal=float(phys.get("tol_primal", 1e-10)),
        tol_adjoint=float(phys.get("tol_adjoint", 1e-10)),
        w_dp=float(phys.get("w_dp", 1.0)),
        w_t_mean=float(phys.get("w_t_mean", 0.0)),
        w_ks=float(phys.get("w_ks", 0.0)),
        t_ref=float(phys.get("t_ref", 300.0)),
    )

    events: List[Dict[str, Any]] = []

    def _emit(step: int, residuals: Dict[str, float], monitors: Dict[str, Any]) -> None:
        ev = IterationEvent(
            type="iter",
            step=step,
            time=float(step),
            dt=time.perf_counter() - t0,
            wall_s=time.perf_counter() - t0,
            residuals=residuals,
            monitors={"run_id": run_id, "mode": mode, "n_nan_cells": 0, **monitors},
        )
        d = ev.to_dict()
        events.append(d)
        if on_event is not None:
            on_event(d)

    max_iters = max(1, int(params.get("max_iters", 8)))
    fields_to_save: Dict[str, np.ndarray] = {}
    metrics: Dict[str, Any] = {}
    fwd_evals = 0
    adj_evals = 0

    if mode in ("topopt_gcmma", "robust_3field"):
        cc = np.asarray(mesh.cell_centres, dtype=np.float64)
        x_min = float(np.min(mesh.points[:, 0]))
        x_max = float(np.max(mesh.points[:, 0]))
        x_span = max(x_max - x_min, 1e-12)
        mask = np.zeros(mesh.num_cells, dtype=np.int32)
        mask[cc[:, 0] < x_min + 0.2 * x_span] = 1
        mask[cc[:, 0] > x_max - 0.2 * x_span] = 1
        mapping = SimpHelmholtzMapping(mesh, r_filter=0.06, beta=2.0, eta=0.5, non_design_mask=mask)
        if mode == "topopt_gcmma":
            ev_obj: Any = ThermoFluidBrinkmanEvaluator(mesh, patches, mapping, cfg, vol_frac_max=0.65, non_design_mask=mask)
        else:
            ev_obj = RobustThreeFieldEvaluator(mesh, patches, mapping, cfg, vol_frac_max=0.65, non_design_mask=mask)
        sched = ContinuationSchedule(
            stages=[ContinuationStage(beta=2.0, alpha_max=cfg.alpha_max, q_alpha=cfg.q_alpha, max_iters=max_iters, move_limit=0.15)]
        )
        res = GcmmaDriver().optimize(ev_obj, np.full(mesh.num_cells, 0.5), np.zeros(mesh.num_cells), np.ones(mesh.num_cells), schedule=sched)
        x_opt, f_opt, g_opt, converged = res.x_opt, float(res.f_opt), res.g_opt, bool(res.converged)
        fwd_evals, adj_evals = int(res.total_forward_evals), int(res.total_adjoint_evals)
        for h in res.history:
            _emit(
                h.outer_iter + 1,
                {"f_norm": h.f_norm, "f_raw": h.f_raw},
                {
                    "g_max": h.g_max,
                    "m_nd_pct": h.m_nd_pct,
                    "objective_1": float(h.f_raw),
                    "objective_2": float(h.g_max),
                },
            )
        metrics = {"outer_iters": res.outer_iters, "f_raw_final": float(res.history[-1].f_raw) if res.history else f_opt}
        fields_to_save["gamma_opt"] = x_opt

    elif mode in ("shape_slsqp", "global_hybrid", "fosm_robust"):
        ffd = _build_ffd_bottom_wall(mesh, dims=(4, 3, 2))
        x0 = np.full(ffd.n_design, float(params.get("init_bump", 0.10)), dtype=np.float64)
        xmin = np.full(ffd.n_design, -0.04, dtype=np.float64)
        xmax = np.full(ffd.n_design, 0.12, dtype=np.float64)
        base_ev = ShapeMultiphysicsEvaluator(mesh, patches, ffd, cfg)
        if mode == "shape_slsqp":
            res_s = SlsqpDriver(max_iters=max_iters, ftol=1e-6).optimize(base_ev, x0, xmin, xmax)
            x_opt, f_opt, g_opt, converged = res_s.x_opt, float(res_s.f_opt), res_s.g_opt, bool(res_s.converged)
            fwd_evals, adj_evals = int(res_s.total_forward_evals), int(res_s.total_adjoint_evals)
            g_max_ev = float(np.max(g_opt)) if np.asarray(g_opt).size > 0 else 0.0
            _emit(1, {"f_norm": f_opt}, {"outer_iters": res_s.outer_iters, "objective_1": float(f_opt), "objective_2": g_max_ev})
            metrics = {"outer_iters": res_s.outer_iters}
        elif mode == "global_hybrid":
            strategy = str(params.get("global_strategy", "lhs"))
            drv = HybridGlobalLocalDriver(
                global_strategy=strategy,
                top_k=int(params.get("top_k", 2)),
                local_max_iters=max_iters,
                global_kwargs={"n_samples": int(params.get("n_samples", 6)), "seed": 0} if strategy == "lhs" else {"pop_size": 6, "max_generations": 2, "seed": 0},
            )
            res_g = drv.optimize(base_ev, xmin, xmax, x0=x0)
            x_opt, f_opt, g_opt, converged = res_g.x_opt, float(res_g.f_opt), res_g.g_opt, bool(res_g.converged)
            fwd_evals, adj_evals = int(res_g.total_forward_evals), int(res_g.total_adjoint_evals)
            g_max_ev = float(np.max(g_opt)) if np.asarray(g_opt).size > 0 else 0.0
            _emit(1, {"f_norm": f_opt}, {"strategy": strategy, "handoffs": len(res_g.handoff_candidates), "objective_1": float(f_opt), "objective_2": g_max_ev})
            metrics = {"strategy": strategy, "handoffs": len(res_g.handoff_candidates), "global_best_f": float(res_g.global_best.f)}
        else:
            unc = [
                UncertainParameter("viscosity", mean=cfg.mu, std=0.04 * cfg.mu, target="cfg", attr_or_patch="mu"),
                UncertainParameter("u_inlet", mean=float(patches[0].u_val[0]), std=0.04 * float(patches[0].u_val[0]), target="patch_u_mag", attr_or_patch="inlet"),
            ]
            fosm_ev = FosmRobustEvaluator(base_ev, unc, kappa=float(params.get("kappa", 2.0)))
            res_f = SlsqpDriver(max_iters=max_iters, ftol=1e-6).optimize(fosm_ev, x0, xmin, xmax)
            x_opt, f_opt, g_opt, converged = res_f.x_opt, float(res_f.f_opt), res_f.g_opt, bool(res_f.converged)
            fwd_evals, adj_evals = int(fosm_ev.forward_evals), int(fosm_ev.adjoint_evals)
            g_max_ev = float(np.max(g_opt)) if np.asarray(g_opt).size > 0 else 0.0
            _emit(1, {"f_norm": f_opt}, {"adjoints_last_eval": fosm_ev.adjoints_last_eval, "objective_1": float(f_opt), "objective_2": g_max_ev})
            metrics = {"adjoints_last_eval": fosm_ev.adjoints_last_eval, "outer_iters": res_f.outer_iters}
        fields_to_save["verts_opt"] = ffd.forward(x_opt)

    else:  # body_fitted_bridge
        cc = np.asarray(mesh.cell_centres, dtype=np.float64)
        x_min, x_max = float(np.min(mesh.points[:, 0])), float(np.max(mesh.points[:, 0]))
        y_min, y_max = float(np.min(mesh.points[:, 1])), float(np.max(mesh.points[:, 1]))
        lx = max(x_max - x_min, 1e-12)
        ly = max(y_max - y_min, 1e-12)
        half_w = 0.36 * ly - 0.10 * ly * np.sin(np.pi * (cc[:, 0] - x_min) / lx)
        gamma = 1.0 / (1.0 + np.exp(16.0 * (np.abs(cc[:, 1] - (y_min + 0.5 * ly)) - half_w)))
        bridge = TopOptBodyFittedBridge()
        br = bridge.extract_body_fitted_mesh(mesh, gamma, patches, iso_level=0.5, snap_iters=4)
        opt_res, pol_mesh, dp_init, dp_final = bridge.finish_with_stage2_shape_opt(
            br, cfg, ffd_dims=(4, 3, 2), active_axes=(1,), max_iters=max_iters, move_bound=0.04
        )
        x_opt, f_opt, g_opt, converged = opt_res.x_opt, float(opt_res.f_opt), opt_res.g_opt, bool(opt_res.converged)
        fwd_evals, adj_evals = int(opt_res.total_forward_evals), int(opt_res.total_adjoint_evals)
        _emit(
            1,
            {"dp_init": dp_init, "dp_final": dp_final},
            {
                "extracted_cells": int(pol_mesh.num_cells),
                "objective_1": float(dp_final),
                "objective_2": float(br.mean_abs_psi_after),
            },
        )
        metrics = {
            "extracted_cells": int(pol_mesh.num_cells),
            "dp_init_pa": dp_init,
            "dp_final_pa": dp_final,
            "psi_before": br.mean_abs_psi_before,
            "psi_after": br.mean_abs_psi_after,
        }
        fields_to_save["verts_polished"] = np.asarray(pol_mesh.points, dtype=np.float64)

    ckpt_out: Optional[str] = None
    if params.get("checkpoint_path"):
        ckpt_out = save_optimization_checkpoint(
            params["checkpoint_path"],
            mode=mode,
            x_opt=x_opt,
            f_opt=f_opt,
            g_opt=g_opt,
            metrics=metrics,
            fields=fields_to_save,
        )

    g_max = float(np.max(g_opt)) if np.asarray(g_opt).size > 0 else -1.0
    return {
        "run_id": run_id,
        "mode": mode,
        "converged": converged,
        "f_opt": f_opt,
        "g_max": g_max,
        "n_design": int(np.asarray(x_opt).size),
        "forward_evals": fwd_evals,
        "adjoint_evals": adj_evals,
        "elapsed_s": round(time.perf_counter() - t0, 4),
        "metrics": metrics,
        "telemetry_events": events,
        "checkpoint_path": ckpt_out,
    }
