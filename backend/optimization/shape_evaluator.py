"""Layer 2 Shape MultiphysicsEvaluator for Phase 4 · Stage 2 (`backend/optimization/`).

Connects any `ShapeDesignMapping` (NURBS+RBF, FFD lattice, Differentiable CAD DAG)
to the native C++20 coupled thermo-fluid shape solver + exact sparse-AD geometry
adjoint while enforcing:
  - Strict `accepted_state` vs `trial_state` RAM warm-start isolation (no poisoning
    from inverted cells or non-convergent line-search trials).
  - Automatic O(1) iteration-0 objective normalization.
  - Unified `OptEvalResult` contract with `g(x) <= 0` geometric safety constraints.
  - Optional live OS-SHM `CFDFLD03` v3 streaming.
"""

from __future__ import annotations

from typing import Any, List, Optional, Tuple

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.optimization.contracts import ContinuationStage, OptEvalResult
from backend.optimization.native_opt import (
    BrinkmanOptConfig,
    _pack_face_csr,
    native_shape_eval,
)
from backend.optimization.shape_mapping import ShapeDesignMapping
from backend.solver.native_driver import PatchBC


class ShapeMultiphysicsEvaluator:
    """Coupled (u, p, T) shape evaluator with exact discrete geometry adjoint."""

    def __init__(
        self,
        mesh: UnstructuredMesh,
        patches: List[PatchBC],
        mapping: ShapeDesignMapping,
        cfg: BrinkmanOptConfig,
        *,
        gamma_bar: Optional[np.ndarray] = None,
        shm_writer: Optional[Any] = None,
    ) -> None:
        self.mesh = mesh
        self.patches = list(patches)
        self.mapping = mapping
        self.cfg = cfg
        self.shm_writer = shm_writer
        self._face_csr = _pack_face_csr(mesh)

        nc = int(mesh.num_cells)
        self.gamma_bar = (
            np.ascontiguousarray(gamma_bar, dtype=np.float64)
            if gamma_bar is not None
            else np.ones(nc, dtype=np.float64)
        )

        # Strict RAM warm-start isolation: accepted_state vs trial_state.
        u0 = np.zeros((nc, 3), dtype=np.float64)
        p0 = np.zeros(nc, dtype=np.float64)
        t0 = np.full(nc, cfg.t_ref, dtype=np.float64)
        verts0 = np.ascontiguousarray(mesh.points, dtype=np.float64).copy()
        self._accepted_state: Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] = (
            u0, p0, t0, verts0
        )
        self._trial_state: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = None

        self._f_scale: Optional[float] = None
        self.forward_evals: int = 0
        self.adjoint_evals: int = 0
        self._shm_step: int = 0

    @property
    def n_design(self) -> int:
        return self.mapping.n_design

    @property
    def n_constraints(self) -> int:
        return self.mapping.n_constraints

    @property
    def accepted_state(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns `(u, p, t, verts_xyz)` of the last accepted converged shape."""
        return self._accepted_state

    def accept_trial(self) -> None:
        """Commits the latest converged trial state into `accepted_state`."""
        if self._trial_state is not None:
            self._accepted_state = self._trial_state
            self._trial_state = None
            if self.shm_writer is not None:
                u, p, t, _verts = self._accepted_state
                self._shm_step += 1
                self.shm_writer.publish(
                    self._shm_step,
                    float(self._shm_step),
                    u=u,
                    p=p,
                    t=t,
                    extra={"gamma_bar": self.gamma_bar},
                )

    def discard_trial(self) -> None:
        """Discards the latest trial state so future runs start from `accepted_state`."""
        self._trial_state = None

    def apply_continuation_stage(self, stage: ContinuationStage) -> None:
        """No-op continuation hook for protocol compatibility."""
        (void_stage := stage)
        del void_stage

    def evaluate(self, x: np.ndarray, *, need_grad: bool = True) -> OptEvalResult:
        """Evaluates coupled flow/CHT and optional exact shape gradient at design `x`."""
        xv = np.ascontiguousarray(x, dtype=np.float64).reshape(self.n_design)
        verts = self.mapping.forward(xv)
        g_vec, dg_dx = self.mapping.evaluate_constraints(xv)

        u_acc, p_acc, t_acc, _ = self._accepted_state
        res = native_shape_eval(
            self.mesh,
            verts,
            self.patches,
            self.cfg,
            gamma_bar=self.gamma_bar,
            u_init=u_acc,
            p_init=p_acc,
            t_init=t_acc,
            solve_adjoint=need_grad,
            face_csr=self._face_csr,
        )
        self.forward_evals += 1
        if need_grad:
            self.adjoint_evals += 1

        rep = res["report"]
        min_vol = float(res["min_cell_vol"])
        primal_ok = bool(rep.primal_converged) and (min_vol > 0.0)
        adjoint_ok = (not need_grad) or bool(rep.adjoint_converged)
        converged = primal_ok and adjoint_ok and bool(np.isfinite(rep.objective))

        if not converged:
            self._trial_state = None
            return OptEvalResult(
                f=float("nan"),
                g=g_vec,
                df_dx=None,
                dg_dx=dg_dx if need_grad else None,
                solver_converged=False,
                metrics={
                    "f_raw": float(rep.objective),
                    "min_cell_vol": min_vol,
                    "primal_res_rel": float(rep.primal_res_rel),
                    "adjoint_res_rel": float(rep.adjoint_res_rel),
                },
            )

        self._trial_state = (res["u"], res["p"], res["t"], verts)
        f_raw = float(rep.objective)
        if self._f_scale is None:
            self._f_scale = max(abs(f_raw), 1e-12)
        f_norm = f_raw / self._f_scale

        df_dx: Optional[np.ndarray] = None
        if need_grad and res["dJ_dverts"] is not None:
            df_dx = self.mapping.pullback(res["dJ_dverts"]) / self._f_scale

        return OptEvalResult(
            f=f_norm,
            g=g_vec,
            df_dx=df_dx,
            dg_dx=dg_dx if need_grad else None,
            solver_converged=True,
            metrics={
                "f_raw": f_raw,
                "f_scale": self._f_scale,
                "dp_pa": float(rep.pressure_drop_pa),
                "t_mean_k": float(rep.t_mean_k),
                "t_ks_k": float(rep.t_ks_k),
                "min_cell_vol": min_vol,
                "newton_iters": int(rep.newton_iters),
                "gmres_iters": int(rep.gmres_iters_total),
                "primal_res_rel": float(rep.primal_res_rel),
                "adjoint_res_rel": float(rep.adjoint_res_rel),
                "verts_xyz": verts,
            },
        )
