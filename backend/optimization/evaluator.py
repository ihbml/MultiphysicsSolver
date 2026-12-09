"""Layer 2 MultiphysicsEvaluator: Coupled (u, p, T) Brinkman evaluator.

Enforces:
  - Strict RAM warm-start isolation (`accepted_state` vs `trial_state`).
  - Automatic O(1) normalization of objective and volume constraint on iter 0.
  - Péclet leakage guard (`max_solid_vel_ratio < 1e-3`).
  - Optional live OS-SHM `CFDFLD03` v3 field streaming (`gamma`, `U`, `p`, `T`).
"""

from __future__ import annotations

import logging
from typing import Any, List, Optional

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.optimization.contracts import (
    ContinuationStage,
    DesignMapping,
    OptEvalResult,
    PecletLeakageReport,
    compute_grayness_m_nd,
)
from backend.optimization.native_opt import BrinkmanOptConfig, native_brinkman_eval
from backend.solver.native_driver import PatchBC
from backend.native_rust.shm_field_ring import ShmFieldRingWriter

logger = logging.getLogger(__name__)


class ThermoFluidBrinkmanEvaluator:
    """Coupled ``(u, p, T)`` Brinkman evaluator with warm-start isolation.

    Maintains separate ``_accepted_*`` and ``_trial_*`` state buffers in RAM so
    that any non-convergent or rejected trial step can never poison future warm
    starts.
    """

    def __init__(
        self,
        mesh: UnstructuredMesh,
        patches: List[PatchBC],
        mapping: DesignMapping,
        cfg: BrinkmanOptConfig,
        *,
        vol_frac_max: Optional[float] = 0.4,
        vol_constraint_over_design_only: bool = True,
        non_design_mask: Optional[np.ndarray] = None,
        peclet_threshold: float = 1e-3,
        shm_ring_name: Optional[str] = None,
        shm_payload_bytes: int = 8 * 1024 * 1024,
    ) -> None:
        self.mesh = mesh
        self.patches = list(patches)
        self.mapping = mapping
        self.cfg = cfg
        self.vol_frac_max = float(vol_frac_max) if vol_frac_max is not None else None
        self.vol_constraint_over_design_only = bool(vol_constraint_over_design_only)
        self.peclet_threshold = float(peclet_threshold)

        nc = int(mesh.num_cells)
        self._cell_volumes = np.ascontiguousarray(mesh.cell_volumes, dtype=np.float64)
        if non_design_mask is not None:
            self._mask: Optional[np.ndarray] = np.ascontiguousarray(non_design_mask, dtype=np.int32)
        else:
            self._mask = getattr(mapping, "non_design_mask", None)

        if self._mask is not None and self.vol_constraint_over_design_only:
            self._vol_weights = np.where(self._mask == 0, self._cell_volumes, 0.0)
        else:
            self._vol_weights = self._cell_volumes.copy()
        self._vol_ref = float(np.sum(self._vol_weights))
        if self._vol_ref <= 0.0:
            self._vol_weights = self._cell_volumes.copy()
            self._vol_ref = float(np.sum(self._vol_weights))

        # Strictly isolated RAM state buffers: accepted vs trial.
        self._accepted_u = np.zeros((nc, 3), dtype=np.float64)
        self._accepted_p = np.zeros(nc, dtype=np.float64)
        self._accepted_t = np.full(nc, float(cfg.t_ref), dtype=np.float64)
        self._accepted_gamma_bar = np.full(nc, 0.5, dtype=np.float64)

        self._trial_u = self._accepted_u.copy()
        self._trial_p = self._accepted_p.copy()
        self._trial_t = self._accepted_t.copy()
        self._trial_gamma_bar = self._accepted_gamma_bar.copy()
        self._trial_valid = False

        # Automatic O(1) objective normalization scale calibrated on iter 0.
        self._f_scale: Optional[float] = None
        self.forward_evals = 0
        self.adjoint_evals = 0
        self._shm_step = 0
        self._shm: Optional[ShmFieldRingWriter] = (
            ShmFieldRingWriter(shm_ring_name, shm_payload_bytes)
            if shm_ring_name
            else None
        )

    def close(self) -> None:
        """Releases any open OS-SHM ring writer handle."""
        if self._shm is not None:
            self._shm.close()
            self._shm = None

    def __enter__(self) -> "ThermoFluidBrinkmanEvaluator":
        return self

    def __exit__(self, *_exc: Any) -> None:
        self.close()

    @property
    def n_design(self) -> int:
        """Number of raw design variables."""
        return self.mapping.n_design

    @property
    def n_constraints(self) -> int:
        """Number of inequality constraints (0 or 1 for volume fraction)."""
        return 1 if self.vol_frac_max is not None else 0

    @property
    def accepted_state(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns read-only copies of ``(U, p, T, gamma_bar)`` at accepted point."""
        return (
            self._accepted_u.copy(),
            self._accepted_p.copy(),
            self._accepted_t.copy(),
            self._accepted_gamma_bar.copy(),
        )

    def reset_normalization(self) -> None:
        """Resets iter-0 objective scaling so the next converged eval recalibrates it."""
        self._f_scale = None

    def apply_continuation_stage(self, stage: ContinuationStage) -> None:
        """Updates Heaviside ``(beta, eta)`` and Brinkman ``(alpha_max, q_alpha)``."""
        self.mapping.set_continuation(stage.beta, stage.eta)
        self.cfg.alpha_max = float(stage.alpha_max)
        self.cfg.q_alpha = float(stage.q_alpha)

    def evaluate(self, x: np.ndarray, *, need_grad: bool = True) -> OptEvalResult:
        """Evaluates coupled physics and optional exact discrete IFT adjoint.

        Always warm-starts from ``_accepted_*`` into ``_trial_*`` so that failed
        or rejected steps never corrupt ``_accepted_*``.

        Args:
          x: Design vector of shape ``(n_cells,)``.
          need_grad: If True, solves the discrete IFT adjoint and pulls back
            through ``DesignMapping.pullback``. If False, runs forward-only
            (used inside GCMMA inner conservativity verification).

        Returns:
          `OptEvalResult` with normalized ``f``, ``g``, optional gradients, and
          ``solver_converged`` flag.
        """
        x_arr = np.ascontiguousarray(x, dtype=np.float64)
        gamma_bar = self.mapping.forward(x_arr)

        # Warm-start trial buffers strictly from accepted state.
        np.copyto(self._trial_u, self._accepted_u)
        np.copyto(self._trial_p, self._accepted_p)
        np.copyto(self._trial_t, self._accepted_t)
        np.copyto(self._trial_gamma_bar, gamma_bar)
        self._trial_valid = False

        rep, grad_gb = native_brinkman_eval(
            self.mesh,
            self.patches,
            gamma_bar,
            self.cfg,
            self._trial_u,
            self._trial_p,
            self._trial_t,
            solve_adjoint=need_grad,
        )
        self.forward_evals += 1
        if need_grad:
            self.adjoint_evals += 1

        all_finite = bool(
            np.all(np.isfinite(self._trial_u))
            and np.all(np.isfinite(self._trial_p))
            and np.all(np.isfinite(self._trial_t))
            and np.isfinite(rep.objective)
        )
        primal_ok = bool(rep.primal_converged != 0) and all_finite
        adj_ok = (not need_grad) or (
            bool(rep.adjoint_converged != 0)
            and grad_gb is not None
            and bool(np.all(np.isfinite(grad_gb)))
        )
        converged = primal_ok and adj_ok
        self._trial_valid = converged

        raw_obj = float(rep.objective)
        if converged and self._f_scale is None:
            self._f_scale = max(abs(raw_obj), 1e-12)
        f_scale = self._f_scale if self._f_scale is not None else 1.0
        f_norm = raw_obj / f_scale

        # Volume fraction constraint: g0(x) = (sum(w_i * gamma_bar_i) / V_ref) / f_max - 1 <= 0
        # Normalized to O(1) so GCMMA asymptotes balance flow & volume cleanly.
        if self.vol_frac_max is not None:
            v_frac = float(np.dot(self._vol_weights, gamma_bar) / self._vol_ref)
            v_scale = max(self.vol_frac_max, 1e-6)
            g_vec = np.array([(v_frac - self.vol_frac_max) / v_scale], dtype=np.float64)
        else:
            v_frac = float(np.dot(self._vol_weights, gamma_bar) / self._vol_ref)
            g_vec = np.zeros(0, dtype=np.float64)

        df_dx: Optional[np.ndarray] = None
        dg_dx: Optional[np.ndarray] = None
        if need_grad and converged and grad_gb is not None:
            df_dx = self.mapping.pullback(grad_gb / f_scale)
            if self.vol_frac_max is not None:
                v_scale = max(self.vol_frac_max, 1e-6)
                dg_dgb = self._vol_weights / (self._vol_ref * v_scale)
                dg_dx = self.mapping.pullback(dg_dgb).reshape(1, -1)
            else:
                dg_dx = np.zeros((0, self.n_design), dtype=np.float64)

        peclet = PecletLeakageReport(
            max_solid_vel_ratio=float(rep.max_solid_vel_ratio),
            threshold=self.peclet_threshold,
        )
        metrics = {
            "f_raw": raw_obj,
            "f_scale": f_scale,
            "pressure_drop_pa": float(rep.pressure_drop_pa),
            "t_mean_k": float(rep.t_mean_k),
            "t_ks_k": float(rep.t_ks_k),
            "vol_frac": v_frac,
            "primal_res_rel": float(rep.primal_res_rel),
            "adjoint_res_rel": float(rep.adjoint_res_rel),
            "newton_iters": int(rep.newton_iters),
            "gmres_iters": int(rep.gmres_iters_total),
            "max_solid_vel_ratio": peclet.max_solid_vel_ratio,
            "peclet_passed": peclet.passed,
            "m_nd_pct": compute_grayness_m_nd(gamma_bar, self._mask),
            "elapsed_ms": float(rep.elapsed_ms),
        }
        return OptEvalResult(
            f=f_norm,
            g=g_vec,
            df_dx=df_dx,
            dg_dx=dg_dx,
            solver_converged=converged,
            metrics=metrics,
        )

    def accept_trial(self) -> None:
        """Commits converged trial state to ``accepted_state`` & streams OS-SHM."""
        if not self._trial_valid:
            logger.warning("accept_trial() ignored because trial state is not valid.")
            return
        np.copyto(self._accepted_u, self._trial_u)
        np.copyto(self._accepted_p, self._trial_p)
        np.copyto(self._accepted_t, self._trial_t)
        np.copyto(self._accepted_gamma_bar, self._trial_gamma_bar)
        self._trial_valid = False

        if self._shm is not None:
            self._shm_step += 1
            self._shm.publish_fields(
                self._shm_step,
                float(self._shm_step),
                {
                    "gamma": np.ascontiguousarray(self._accepted_gamma_bar, dtype=np.float64),
                    "U": np.ascontiguousarray(self._accepted_u, dtype=np.float64),
                    "p": np.ascontiguousarray(self._accepted_p, dtype=np.float64),
                    "T": np.ascontiguousarray(self._accepted_t, dtype=np.float64),
                },
            )

    def discard_trial(self) -> None:
        """Discards trial buffers so the next evaluation starts from ``accepted_state``."""
        self._trial_valid = False
        np.copyto(self._trial_u, self._accepted_u)
        np.copyto(self._trial_p, self._accepted_p)
        np.copyto(self._trial_t, self._accepted_t)
        np.copyto(self._trial_gamma_bar, self._accepted_gamma_bar)
