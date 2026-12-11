"""Phase 4 · Stage 4A: 3-Field Robust Topology Optimization (Eroded / Intermediate / Dilated).

Implements the Wang / Lazarov / Sigmund 3-field robust projection over a single
shared volume-weighted FVM Helmholtz filter pass:
  - Eroded       (eta_e > 0.5, e.g. 0.65): thinner fluid channels / thicker walls
  - Intermediate (eta_i = 0.50):           nominal design
  - Dilated      (eta_d < 0.5, e.g. 0.35): wider fluid channels / thinner walls

Enforces simultaneous minimum wall thickness and minimum channel diameter via
smooth Kreisselmeier-Steinhauser (KS) min-max aggregation of the 3 coupled
thermo-fluid objectives, with:
  - 3 strictly isolated RAM warm-start state buffers (`accepted` vs `trial`),
  - single-pass Helmholtz forward & exact transposed Helmholtz adjoint pullback,
  - volume constraint evaluated on the dilated (or intermediate) realization,
  - direct plug-in compatibility with `GcmmaDriver` (`MultiphysicsEvaluator`).
"""

from __future__ import annotations

import logging
from typing import Any, List, Optional, Tuple

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.optimization.contracts import (
    ContinuationStage,
    OptEvalResult,
    PecletLeakageReport,
    compute_grayness_m_nd,
)
from backend.optimization.design_mapping import SimpHelmholtzMapping
from backend.optimization.native_opt import (
    BrinkmanOptConfig,
    SolverOptHelmholtzConfigC,
    native_brinkman_eval,
    native_helmholtz_adjoint,
    native_helmholtz_forward,
)
from backend.solver.native_driver import PatchBC

logger = logging.getLogger(__name__)


def _wang_guest_heaviside(
    gamma_tilde: np.ndarray,
    beta: float,
    eta: float,
    non_design_mask: Optional[np.ndarray],
) -> Tuple[np.ndarray, np.ndarray]:
    """Computes smooth Wang-Guest Heaviside projection and its exact derivative.

    Args:
      gamma_tilde: Filtered density field of shape ``(n_cells,)``.
      beta: Sharpness parameter ``beta > 0``.
      eta: Threshold in ``(0, 1)``.
      non_design_mask: Optional int32 array (``1 = frozen_fluid``, ``2 = frozen_solid``).

    Returns:
      Tuple ``(gamma_bar, d_gamma_bar_d_gamma_tilde)`` of shape ``(n_cells,)``.
    """
    b = float(beta)
    e = float(eta)
    t_e = float(np.tanh(b * e))
    t_1me = float(np.tanh(b * (1.0 - e)))
    denom = max(t_e + t_1me, 1e-15)

    arg = b * (gamma_tilde - e)
    gb = (t_e + np.tanh(arg)) / denom
    # Numerically overflow-safe sech^2(arg) = 1 - tanh(arg)^2.
    th = np.tanh(arg)
    dgb = (b * (1.0 - th * th)) / denom

    if non_design_mask is not None:
        gb = gb.copy()
        dgb = dgb.copy()
        f_mask = non_design_mask == 1
        s_mask = non_design_mask == 2
        gb[f_mask] = 1.0
        dgb[f_mask] = 0.0
        gb[s_mask] = 0.0
        dgb[s_mask] = 0.0

    return np.ascontiguousarray(gb, dtype=np.float64), np.ascontiguousarray(dgb, dtype=np.float64)


class RobustThreeFieldEvaluator:
    """3-field (eroded / intermediate / dilated) robust thermo-fluid evaluator."""

    def __init__(
        self,
        mesh: UnstructuredMesh,
        patches: List[PatchBC],
        mapping: SimpHelmholtzMapping,
        cfg: BrinkmanOptConfig,
        *,
        eta_eroded: float = 0.65,
        eta_intermediate: float = 0.50,
        eta_dilated: float = 0.35,
        ks_rho_robust: float = 8.0,
        vol_frac_max: Optional[float] = 0.4,
        vol_field: str = "dilated",
        vol_constraint_over_design_only: bool = True,
        non_design_mask: Optional[np.ndarray] = None,
        peclet_threshold: float = 1e-3,
    ) -> None:
        if not (0.0 < eta_dilated < eta_intermediate < eta_eroded < 1.0):
            raise ValueError(
                "Expected 0 < eta_dilated < eta_intermediate < eta_eroded < 1, got "
                f"({eta_dilated}, {eta_intermediate}, {eta_eroded})."
            )
        if vol_field not in ("eroded", "intermediate", "dilated"):
            raise ValueError(f"vol_field must be 'eroded', 'intermediate', or 'dilated', got {vol_field!r}")
        if ks_rho_robust <= 0.0:
            raise ValueError(f"ks_rho_robust must be > 0, got {ks_rho_robust}")

        self.mesh = mesh
        self.patches = list(patches)
        self.mapping = mapping
        self.cfg = cfg
        self.etas = (float(eta_eroded), float(eta_intermediate), float(eta_dilated))
        self._eta_offsets = (
            float(eta_eroded) - float(eta_intermediate),
            0.0,
            float(eta_dilated) - float(eta_intermediate),
        )
        self.ks_rho_robust = float(ks_rho_robust)
        self.vol_frac_max = float(vol_frac_max) if vol_frac_max is not None else None
        self.vol_field = vol_field
        self._vol_idx = {"eroded": 0, "intermediate": 1, "dilated": 2}[vol_field]
        self.peclet_threshold = float(peclet_threshold)

        nc = int(mesh.num_cells)
        self._cell_volumes = np.ascontiguousarray(mesh.cell_volumes, dtype=np.float64)
        if non_design_mask is not None:
            self._mask: Optional[np.ndarray] = np.ascontiguousarray(non_design_mask, dtype=np.int32)
        else:
            self._mask = mapping.non_design_mask

        if self._mask is not None and vol_constraint_over_design_only:
            self._vol_weights = np.where(self._mask == 0, self._cell_volumes, 0.0)
        else:
            self._vol_weights = self._cell_volumes.copy()
        self._vol_ref = float(np.sum(self._vol_weights))
        if self._vol_ref <= 0.0:
            self._vol_weights = self._cell_volumes.copy()
            self._vol_ref = float(np.sum(self._vol_weights))

        # 3 strictly isolated RAM warm-start state buffers (eroded, intermediate, dilated).
        self._accepted_states: List[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = [
            (
                np.zeros((nc, 3), dtype=np.float64),
                np.zeros(nc, dtype=np.float64),
                np.full(nc, float(cfg.t_ref), dtype=np.float64),
                np.full(nc, 0.5, dtype=np.float64),
            )
            for _ in range(3)
        ]
        self._trial_states: Optional[List[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]] = None
        self._f_scale: Optional[float] = None
        self.forward_evals = 0
        self.adjoint_evals = 0

    @property
    def n_design(self) -> int:
        return self.mapping.n_design

    @property
    def n_constraints(self) -> int:
        return 1 if self.vol_frac_max is not None else 0

    def reset_normalization(self) -> None:
        self._f_scale = None

    def apply_continuation_stage(self, stage: ContinuationStage) -> None:
        """Updates Heaviside beta and Brinkman parameters while preserving 3-field eta spread."""
        self.mapping.set_continuation(stage.beta, stage.eta)
        self.cfg.alpha_max = float(stage.alpha_max)
        self.cfg.q_alpha = float(stage.q_alpha)
        base_eta = float(stage.eta)
        self.etas = tuple(
            float(np.clip(base_eta + off, 0.05, 0.95)) for off in self._eta_offsets
        )

    def _helmholtz_only_cfg(self) -> SolverOptHelmholtzConfigC:
        return SolverOptHelmholtzConfigC(
            max_cg_iters=int(self.mapping.max_cg_iters),
            use_heaviside=0,
            r_filter=float(self.mapping.r_filter),
            beta=float(self.mapping.beta),
            eta=0.5,
            cg_tol=float(self.mapping.cg_tol),
            pad0=0.0,
        )

    def evaluate(self, x: np.ndarray, *, need_grad: bool = True) -> OptEvalResult:
        """Evaluates all 3 realizations, KS-aggregates objectives, and pulls back once."""
        x_arr = np.ascontiguousarray(x, dtype=np.float64)
        h_cfg = self._helmholtz_only_cfg()

        # Single shared Helmholtz filter pass.
        gamma_tilde, _gb_unused, _cg_iters = native_helmholtz_forward(
            self.mesh, x_arr, h_cfg, non_design_mask=None
        )

        beta = float(self.mapping.beta)
        gamma_bars: List[np.ndarray] = []
        dgb_dgts: List[np.ndarray] = []
        for eta in self.etas:
            gb, dgb = _wang_guest_heaviside(gamma_tilde, beta, eta, self._mask)
            gamma_bars.append(gb)
            dgb_dgts.append(dgb)

        trial_bufs: List[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []
        j_vals = np.zeros(3, dtype=np.float64)
        grad_gbs: List[Optional[np.ndarray]] = [None, None, None]
        max_vel_ratio = 0.0
        all_converged = True

        for r in range(3):
            u_acc, p_acc, t_acc, _ = self._accepted_states[r]
            u_try = u_acc.copy()
            p_try = p_acc.copy()
            t_try = t_acc.copy()
            rep, grad_gb = native_brinkman_eval(
                self.mesh,
                self.patches,
                gamma_bars[r],
                self.cfg,
                u_try,
                p_try,
                t_try,
                solve_adjoint=need_grad,
            )
            self.forward_evals += 1
            if need_grad:
                self.adjoint_evals += 1

            ok_r = (
                bool(rep.primal_converged != 0)
                and bool(np.isfinite(rep.objective))
                and bool(np.all(np.isfinite(u_try)))
                and bool(np.all(np.isfinite(p_try)))
                and bool(np.all(np.isfinite(t_try)))
            )
            if need_grad:
                ok_r = ok_r and bool(rep.adjoint_converged != 0) and grad_gb is not None and bool(np.all(np.isfinite(grad_gb)))

            if not ok_r:
                all_converged = False
                break

            j_vals[r] = float(rep.objective)
            grad_gbs[r] = grad_gb
            max_vel_ratio = max(max_vel_ratio, float(rep.max_solid_vel_ratio))
            trial_bufs.append((u_try, p_try, t_try, gamma_bars[r]))

        # Volume constraint on chosen realization (default: dilated).
        v_frac = float(np.dot(self._vol_weights, gamma_bars[self._vol_idx]) / self._vol_ref)
        if self.vol_frac_max is not None:
            v_scale = max(self.vol_frac_max, 1e-6)
            g_vec = np.array([(v_frac - self.vol_frac_max) / v_scale], dtype=np.float64)
        else:
            g_vec = np.zeros(0, dtype=np.float64)

        if not all_converged:
            self._trial_states = None
            return OptEvalResult(
                f=float("nan"),
                g=g_vec,
                df_dx=None,
                dg_dx=None,
                solver_converged=False,
                metrics={"j_eroded": float(j_vals[0]), "j_intermediate": float(j_vals[1]), "j_dilated": float(j_vals[2])},
            )

        self._trial_states = trial_bufs

        # Smooth KS min-max aggregation across the 3 realizations.
        j_max = float(np.max(j_vals))
        exp_r = np.exp(self.ks_rho_robust * (j_vals - j_max))
        sum_exp = float(np.sum(exp_r))
        j_rob = j_max + float(np.log(sum_exp)) / self.ks_rho_robust
        w_r = exp_r / sum_exp

        if self._f_scale is None:
            self._f_scale = max(abs(j_rob), 1e-12)
        f_scale = self._f_scale
        f_norm = j_rob / f_scale

        df_dx: Optional[np.ndarray] = None
        dg_dx: Optional[np.ndarray] = None
        if need_grad:
            # Single-pass Helmholtz adjoint pullback for combined 3-field objective.
            v_gt = np.zeros_like(gamma_tilde)
            for r in range(3):
                assert grad_gbs[r] is not None
                v_gt += (float(w_r[r]) / f_scale) * grad_gbs[r] * dgb_dgts[r]
            df_dx, _ = native_helmholtz_adjoint(
                self.mesh, gamma_tilde, v_gt, h_cfg, non_design_mask=None
            )

            if self.vol_frac_max is not None:
                v_scale = max(self.vol_frac_max, 1e-6)
                dg_dgt = (self._vol_weights / (self._vol_ref * v_scale)) * dgb_dgts[self._vol_idx]
                dg_row, _ = native_helmholtz_adjoint(
                    self.mesh, gamma_tilde, dg_dgt, h_cfg, non_design_mask=None
                )
                dg_dx = dg_row.reshape(1, -1)
            else:
                dg_dx = np.zeros((0, self.n_design), dtype=np.float64)

        peclet = PecletLeakageReport(
            max_solid_vel_ratio=max_vel_ratio,
            threshold=self.peclet_threshold,
        )
        metrics: dict[str, Any] = {
            "f_raw": j_rob,
            "f_scale": f_scale,
            "j_eroded": float(j_vals[0]),
            "j_intermediate": float(j_vals[1]),
            "j_dilated": float(j_vals[2]),
            "weights_ks": w_r.copy(),
            "vol_frac": v_frac,
            "max_solid_vel_ratio": peclet.max_solid_vel_ratio,
            "peclet_passed": peclet.passed,
            "m_nd_pct": compute_grayness_m_nd(gamma_bars[1], self._mask),
            "gamma_bar_eroded": gamma_bars[0],
            "gamma_bar_intermediate": gamma_bars[1],
            "gamma_bar_dilated": gamma_bars[2],
        }
        return OptEvalResult(
            f=f_norm,
            g=g_vec,
            df_dx=df_dx,
            dg_dx=dg_dx,
            solver_converged=True,
            metrics=metrics,
        )

    def accept_trial(self) -> None:
        if self._trial_states is None:
            logger.warning("RobustThreeFieldEvaluator.accept_trial() ignored: no valid trial.")
            return
        self._accepted_states = self._trial_states
        self._trial_states = None

    def discard_trial(self) -> None:
        self._trial_states = None
