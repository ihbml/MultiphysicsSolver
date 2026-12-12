"""Phase 4 · Stage 3 (Global Exploration + Local Hand-Off) & Phase 4 IPC Verification Suite.

Gates:
  - G1: `DifferentialEvolutionDriver`, `ParticleSwarmDriver`, and `LatinHypercubeMultiStart`
        escape a local minimum on a multimodal constrained problem, reject non-convergent
        poison zones, maintain RAM warm-start isolation, and use 0 adjoints during global search.
  - G2: `HybridGlobalLocalDriver` runs forward-only global exploration on a live 3D FFD
        bumped duct (`ShapeMultiphysicsEvaluator`), selects diverse Top-K candidates, and
        hands off to Stage-2 `SlsqpDriver` for exact-adjoint polish (`> 50%` pressure-drop
        reduction, zero inverted cells).
  - G3: End-to-end JSON-RPC 2.0 `CfdIpcService` verification for `optimization.capabilities`
        and `optimization.run` across all Phase 4 modes (`shape_slsqp`, `global_hybrid`,
        `topopt_gcmma`, `fosm_robust`, `body_fitted_bridge`) with NDJSON telemetry
        (`n_nan_cells == 0`) and `.npz` + `.json` checkpoint verification.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from backend.ipc.service import IPCService
from backend.optimization import (
    BrinkmanOptConfig,
    DifferentialEvolutionDriver,
    FfdLatticeShapeMapping,
    HybridGlobalLocalDriver,
    LatinHypercubeMultiStart,
    OptEvalResult,
    ParticleSwarmDriver,
    ShapeMultiphysicsEvaluator,
)
from tests.test_optimization_phase4_stage4 import _make_3d_box_duct


class _MultimodalConstrainedEvaluator:
    """Analytic 2D multimodal evaluator with local trap, constraint, and poison zone."""

    def __init__(self) -> None:
        self.n_design = 2
        self.n_constraints = 1
        self.forward_evals = 0
        self.adjoint_evals = 0
        self.discard_calls = 0

    def evaluate(self, x: np.ndarray, *, need_grad: bool = True) -> OptEvalResult:
        self.forward_evals += 1
        if need_grad:
            self.adjoint_evals += 1
        xv = np.asarray(x, dtype=np.float64).reshape(2)

        # Deliberate non-convergent poison zone near (-1.5, -1.5).
        if float(np.linalg.norm(xv - np.array([-1.5, -1.5]))) < 0.35:
            return OptEvalResult(
                f=float("nan"),
                g=np.array([0.0], dtype=np.float64),
                df_dx=None,
                dg_dx=None,
                solver_converged=False,
            )

        # Two basins: true global min at (1.0, 1.0) with f=0; local trap at (-1.0, 1.0) with f=1.2.
        # Plus inequality constraint g(x) = x[0] + x[1] - 2.3 <= 0 (feasible at (1.0, 1.0)).
        d_glob = np.sum((xv - np.array([1.0, 1.0])) ** 2)
        d_loc = np.sum((xv - np.array([-1.0, 1.0])) ** 2)
        w1 = np.exp(-1.5 * d_glob)
        w2 = np.exp(-1.5 * d_loc)
        f_val = float(2.5 - 2.5 * w1 - 1.3 * w2 + 0.05 * d_glob)
        g_val = np.array([float(xv[0] + xv[1] - 2.3)], dtype=np.float64)

        df_dx = None
        dg_dx = None
        if need_grad:
            df_dx = (
                2.5 * 3.0 * w1 * (xv - np.array([1.0, 1.0]))
                + 1.3 * 3.0 * w2 * (xv - np.array([-1.0, 1.0]))
                + 0.1 * (xv - np.array([1.0, 1.0]))
            )
            dg_dx = np.array([[1.0, 1.0]], dtype=np.float64)

        return OptEvalResult(
            f=f_val,
            g=g_val,
            df_dx=df_dx,
            dg_dx=dg_dx,
            solver_converged=True,
            metrics={"f_raw": f_val},
        )

    def accept_trial(self) -> None:
        pass

    def discard_trial(self) -> None:
        self.discard_calls += 1


def test_g1_global_de_pso_lhs_multimodal_and_feasibility() -> None:
    """Gate G1: DE, PSO & LHS locate global basin, obey constraints, & use 0 adjoints."""
    xmin = np.array([-2.0, -2.0], dtype=np.float64)
    xmax = np.array([2.0, 2.0], dtype=np.float64)
    x_trap = np.array([-1.0, 1.0], dtype=np.float64)  # start inside local trap!

    for name, driver in [
        ("de", DifferentialEvolutionDriver(pop_size=14, max_generations=20, seed=42)),
        ("pso", ParticleSwarmDriver(swarm_size=14, max_iters=25, seed=42)),
        ("lhs", LatinHypercubeMultiStart(n_samples=120, seed=42)),
    ]:
        ev = _MultimodalConstrainedEvaluator()
        cands = driver.explore(ev, xmin, xmax, x0=x_trap)
        best = cands[0]
        assert ev.adjoint_evals == 0, f"{name} unexpectedly called adjoints during global search!"
        assert ev.discard_calls == ev.forward_evals
        assert best.converged and best.feasible, f"{name} best candidate not feasible: {best}"
        assert best.f < 0.35, f"{name} failed to escape local trap (f={best.f:.4f}, x={best.x})"
        assert float(np.linalg.norm(best.x - np.array([1.0, 1.0]))) < 0.65

    # Hybrid global->local polish reaches exact global optimum (1.0, 1.0) to < 1e-4.
    ev_h = _MultimodalConstrainedEvaluator()
    hybrid = HybridGlobalLocalDriver(
        global_strategy="de",
        top_k=2,
        local_max_iters=25,
        global_kwargs={"pop_size": 10, "max_generations": 8, "seed": 7},
    )
    res_h = hybrid.optimize(ev_h, xmin, xmax, x0=x_trap)
    assert res_h.converged
    assert res_h.total_adjoint_evals > 0
    r_opt = ev_h.evaluate(res_h.x_opt, need_grad=True)
    r_ref = ev_h.evaluate(np.array([1.0, 1.0]), need_grad=False)
    assert res_h.f_opt <= r_ref.f + 1e-9
    assert r_opt.df_dx is not None and float(np.linalg.norm(r_opt.df_dx)) < 1e-3
    assert float(np.max(res_h.g_opt)) <= 1e-6


def test_g2_hybrid_global_local_handoff_3d_duct() -> None:
    """Gate G2: HybridGlobalLocalDriver on live 3D FFD duct (> 50% dp reduction)."""
    mesh, patches = _make_3d_box_duct(nx=5, ny=3, nz=2, lx=1.0, ly=0.5, lz=0.35, wall_flux=0.0)
    nx_c, ny_c, nz_c = 4, 3, 2
    active_ffd = [
        3 * ((i * ny_c + j) * nz_c + 0) + 2
        for i in range(1, nx_c - 1)
        for j in range(ny_c)
    ]
    ffd = FfdLatticeShapeMapping(
        mesh.points, dims=(nx_c, ny_c, nz_c), active_cp_dofs=active_ffd, clearance_bounds=(2, -0.05, 0.37)
    )
    cfg = BrinkmanOptConfig(
        rho=1.0, mu=0.05, cp=1000.0, k_fluid=0.6, k_solid=12.0,
        tol_primal=1e-10, tol_adjoint=1e-10, w_dp=1.0, t_ref=300.0,
    )
    ev = ShapeMultiphysicsEvaluator(mesh, patches, ffd, cfg)
    x_bumped = np.full(ffd.n_design, 0.13, dtype=np.float64)
    xmin = np.full(ffd.n_design, -0.04, dtype=np.float64)
    xmax = np.full(ffd.n_design, 0.15, dtype=np.float64)

    r_init = ev.evaluate(x_bumped, need_grad=False)
    assert r_init.solver_converged
    dp_init = float(r_init.metrics["dp_pa"])

    drv = HybridGlobalLocalDriver(
        global_strategy="lhs",
        top_k=2,
        local_max_iters=10,
        global_kwargs={"n_samples": 6, "seed": 3},
    )
    res = drv.optimize(ev, xmin, xmax, x0=x_bumped)
    assert res.converged
    assert len(res.handoff_candidates) >= 1
    assert res.total_adjoint_evals > 0

    r_fin = ev.evaluate(res.x_opt, need_grad=False)
    assert r_fin.solver_converged and float(r_fin.metrics["min_cell_vol"]) > 0.0
    dp_fin = float(r_fin.metrics["dp_pa"])
    reduction_pct = 100.0 * (dp_init - dp_fin) / dp_init
    assert reduction_pct > 50.0, f"Expected >50% dp reduction, got {reduction_pct:.2f}%"


def test_g3_ipc_optimization_endpoints_telemetry_and_checkpoint(tmp_path: Path) -> None:
    """Gate G3: JSON-RPC 2.0 `optimization.capabilities` & `optimization.run` + checkpoints."""
    svc = IPCService()

    # 1. optimization.capabilities
    raw_cap = svc.handle_request_str(json.dumps({"jsonrpc": "2.0", "id": 1, "method": "optimization.capabilities", "params": {}}))
    assert raw_cap is not None
    cap = json.loads(raw_cap)["result"]
    assert set(cap["modes"]) == {
        "topopt_gcmma",
        "shape_slsqp",
        "global_hybrid",
        "robust_3field",
        "fosm_robust",
        "body_fitted_bridge",
    }

    # 2. optimization.run across Stage 1, Stage 2, Stage 3, Stage 4B, Stage 4C + checkpointing
    for idx, mode in enumerate(("shape_slsqp", "global_hybrid", "topopt_gcmma", "fosm_robust", "body_fitted_bridge"), start=2):
        ckpt = tmp_path / f"ckpt_{mode}.npz"
        req = {
            "jsonrpc": "2.0",
            "id": idx,
            "method": "optimization.run",
            "params": {
                "mode": mode,
                "max_iters": 4,
                "mesh": {"nx": 4, "ny": 3, "nz": 2, "lx": 1.0, "ly": 0.6, "lz": 0.35, "wall_flux": 0.0},
                "checkpoint_path": str(ckpt),
            },
        }
        raw_resp = svc.handle_request_str(json.dumps(req))
        assert raw_resp is not None
        parsed = json.loads(raw_resp)
        assert "error" not in parsed, f"IPC error in mode={mode}: {parsed}"
        res = parsed["result"]
        assert res["mode"] == mode
        assert res["forward_evals"] > 0
        assert len(res["telemetry_events"]) >= 1
        assert all(ev["monitors"]["n_nan_cells"] == 0 for ev in res["telemetry_events"])
        assert Path(res["checkpoint_path"]).is_file()
        assert Path(res["checkpoint_path"]).with_suffix(".json").is_file()
        loaded = np.load(res["checkpoint_path"])
        assert "x_opt" in loaded and loaded["x_opt"].size == res["n_design"]
