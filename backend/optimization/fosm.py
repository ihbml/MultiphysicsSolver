"""Phase 4 · Stage 4B: Generalized First-Order Second-Moment (FOSM) Robust Optimization.

Optimizes the robust objective:
    J_FOSM(x) = mu_J(x) + kappa * sqrt(s(x)^T Sigma_xi s(x) + eps_sigma^2)
where:
    mu_J(x) = J(x, mu_xi)
    s(x)    = grad_xi J(x, mu_xi) in R^P
for P uncertain material or operating parameters xi ~ N(mu_xi, Sigma_xi).

Uses the exact Most-Probable-Point (MPP) directional cross-Hessian-vector product:
    d_xi        = (Sigma_xi s) / sigma_eps
    grad_x J_F  = grad_x J(x, mu_xi) + kappa * (d/dt grad_x J(x, mu_xi + t d_xi))|_{t=0}
which requires AT MOST 3 discrete adjoint solves per outer iteration (1 nominal +
2 along +/- h_t * d_hat), completely independent of the number of uncertain
parameters P. Works seamlessly over both Stage 1 (`ThermoFluidBrinkmanEvaluator`)
and Stage 2 (`ShapeMultiphysicsEvaluator`).
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any, Dict, List, Literal, Optional, Sequence, Tuple

import numpy as np

from backend.optimization.contracts import ContinuationStage, OptEvalResult


@dataclass(frozen=True)
class UncertainParameter:
    """Specification of one uncertain material or operating parameter.

    Attributes:
      name: Human-readable parameter label.
      mean: Nominal mean value ``mu_p``.
      std: Standard deviation ``sigma_p >= 0``.
      target: Where the parameter lives on the base evaluator:
        - ``"cfg"``: attribute on ``base_eval.cfg`` (e.g. ``"mu"``, ``"rho"``,
          ``"k_fluid"``, ``"k_solid"``, ``"t_ref"``).
        - ``"patch_u_mag"``: velocity magnitude on named `PatchBC` (preserves direction).
        - ``"patch_t_val"``: Dirichlet temperature ``t_val`` on named `PatchBC`.
        - ``"patch_q_flux"``: Neumann wall heat flux ``q_flux`` on named `PatchBC`.
      attr_or_patch: Attribute name on ``cfg`` or patch name in ``patches``.
    """

    name: str
    mean: float
    std: float
    target: Literal["cfg", "patch_u_mag", "patch_t_val", "patch_q_flux"]
    attr_or_patch: str


def _snapshot_nominal(base_eval: Any, params: Sequence[UncertainParameter]) -> Dict[str, Any]:
    """Captures nominal parameter values and patch velocity unit directions."""
    cfg_vals: Dict[str, float] = {}
    patch_by_name = {p.name: p for p in base_eval.patches}
    patch_u: Dict[str, Tuple[float, float, float]] = {}
    patch_u_dir: Dict[str, np.ndarray] = {}
    patch_t: Dict[str, float] = {}
    patch_q: Dict[str, float] = {}

    for up in params:
        if up.target == "cfg":
            if not hasattr(base_eval.cfg, up.attr_or_patch):
                raise AttributeError(f"base_eval.cfg has no attribute {up.attr_or_patch!r}")
            cfg_vals[up.attr_or_patch] = float(getattr(base_eval.cfg, up.attr_or_patch))
        else:
            if up.attr_or_patch not in patch_by_name:
                raise KeyError(f"Patch {up.attr_or_patch!r} not found in base_eval.patches")
            bc = patch_by_name[up.attr_or_patch]
            if up.target == "patch_u_mag":
                u_vec = np.asarray(bc.u_val, dtype=np.float64)
                patch_u[up.attr_or_patch] = (float(u_vec[0]), float(u_vec[1]), float(u_vec[2]))
                u_norm = float(np.linalg.norm(u_vec))
                patch_u_dir[up.attr_or_patch] = (
                    u_vec / u_norm if u_norm > 1e-15 else np.array([1.0, 0.0, 0.0], dtype=np.float64)
                )
            elif up.target == "patch_t_val":
                patch_t[up.attr_or_patch] = float(bc.t_val)
            elif up.target == "patch_q_flux":
                patch_q[up.attr_or_patch] = float(bc.q_val)
            else:
                raise ValueError(f"Unsupported target {up.target!r}")

    return {
        "cfg_vals": cfg_vals,
        "patch_by_name": patch_by_name,
        "patch_u": patch_u,
        "patch_u_dir": patch_u_dir,
        "patch_t": patch_t,
        "patch_q": patch_q,
    }


def _apply_uncertain_vector(
    base_eval: Any,
    params: Sequence[UncertainParameter],
    snapshot: Dict[str, Any],
    xi_vec: np.ndarray,
) -> None:
    """Applies parameter vector ``xi_vec`` in-place to ``base_eval``."""
    patch_by_name = snapshot["patch_by_name"]
    for idx, up in enumerate(params):
        val = float(xi_vec[idx])
        if up.target == "cfg":
            setattr(base_eval.cfg, up.attr_or_patch, val)
        elif up.target == "patch_u_mag":
            u_dir = snapshot["patch_u_dir"][up.attr_or_patch]
            u_new = u_dir * val
            patch_by_name[up.attr_or_patch].u_val = (float(u_new[0]), float(u_new[1]), float(u_new[2]))
        elif up.target == "patch_t_val":
            patch_by_name[up.attr_or_patch].t_val = val
        elif up.target == "patch_q_flux":
            patch_by_name[up.attr_or_patch].q_val = val


def _restore_nominal(base_eval: Any, snapshot: Dict[str, Any]) -> None:
    """Restores all mutated config attributes and patch BCs to their snapshot."""
    for attr, val in snapshot["cfg_vals"].items():
        setattr(base_eval.cfg, attr, val)
    patch_by_name = snapshot["patch_by_name"]
    for pname, u_val in snapshot["patch_u"].items():
        patch_by_name[pname].u_val = u_val
    for pname, t_val in snapshot["patch_t"].items():
        patch_by_name[pname].t_val = t_val
    for pname, q_val in snapshot["patch_q"].items():
        patch_by_name[pname].q_val = q_val


def _capture_trial_state(base_eval: Any) -> Dict[str, Any]:
    """Snapshots trial state buffers on either TopOpt or Shape evaluators."""
    if hasattr(base_eval, "_trial_state"):
        ts = base_eval._trial_state
        if ts is None:
            return {"kind": "shape", "state": None}
        return {"kind": "shape", "state": tuple(arr.copy() for arr in ts)}
    if hasattr(base_eval, "_trial_u"):
        return {
            "kind": "topopt",
            "valid": bool(base_eval._trial_valid),
            "u": base_eval._trial_u.copy(),
            "p": base_eval._trial_p.copy(),
            "t": base_eval._trial_t.copy(),
            "gb": base_eval._trial_gamma_bar.copy(),
        }
    return {"kind": "none"}


def _restore_trial_state(base_eval: Any, saved: Dict[str, Any]) -> None:
    """Restores nominal trial state buffers so `accept_trial()` commits nominal state."""
    kind = saved.get("kind")
    if kind == "shape":
        base_eval._trial_state = saved["state"]
    elif kind == "topopt":
        np.copyto(base_eval._trial_u, saved["u"])
        np.copyto(base_eval._trial_p, saved["p"])
        np.copyto(base_eval._trial_t, saved["t"])
        np.copyto(base_eval._trial_gamma_bar, saved["gb"])
        base_eval._trial_valid = bool(saved["valid"])


class FosmRobustEvaluator:
    """Generalized FOSM robust wrapper (`mu_J + kappa * sigma_J`) using <= 3 adjoints/iter."""

    def __init__(
        self,
        base_eval: Any,
        uncertain_params: Sequence[UncertainParameter],
        *,
        cov_matrix: Optional[np.ndarray] = None,
        kappa: float = 2.0,
        eps_sigma: float = 1e-12,
        rel_step_xi: float = 1e-5,
        step_t: float = 1e-5,
    ) -> None:
        if len(uncertain_params) == 0:
            raise ValueError("uncertain_params must contain at least one UncertainParameter.")
        self.base_eval = base_eval
        self.uncertain_params = list(uncertain_params)
        self.mu_xi = np.array([float(p.mean) for p in self.uncertain_params], dtype=np.float64)
        self.stds = np.array([float(p.std) for p in self.uncertain_params], dtype=np.float64)
        n_p = len(self.uncertain_params)

        if cov_matrix is None:
            self.cov = np.diag(self.stds ** 2)
        else:
            cov = np.asarray(cov_matrix, dtype=np.float64)
            if cov.shape != (n_p, n_p):
                raise ValueError(f"cov_matrix shape {cov.shape} != ({n_p}, {n_p})")
            if not np.allclose(cov, cov.T, atol=1e-12):
                raise ValueError("cov_matrix must be symmetric.")
            eigvals = np.linalg.eigvalsh(cov)
            if float(np.min(eigvals)) < -1e-12:
                raise ValueError(f"cov_matrix must be positive semi-definite (min eig={eigvals[0]:.3e}).")
            self.cov = 0.5 * (cov + cov.T)

        self.kappa = float(kappa)
        self.eps_sigma = float(eps_sigma)
        self.rel_step_xi = float(rel_step_xi)
        self.step_t = float(step_t)
        self._f_scale: Optional[float] = None
        self.forward_evals = 0
        self.adjoint_evals = 0
        self.adjoints_last_eval = 0

    @property
    def n_design(self) -> int:
        return int(self.base_eval.n_design)

    @property
    def n_constraints(self) -> int:
        return int(self.base_eval.n_constraints)

    def reset_normalization(self) -> None:
        self._f_scale = None

    def accept_trial(self) -> None:
        self.base_eval.accept_trial()

    def discard_trial(self) -> None:
        self.base_eval.discard_trial()

    def apply_continuation_stage(self, stage: ContinuationStage) -> None:
        self.base_eval.apply_continuation_stage(stage)

    def _eval_raw(self, x: np.ndarray, *, need_grad: bool) -> Tuple[OptEvalResult, float, Optional[np.ndarray]]:
        """Evaluates `base_eval` and unscales `(f_raw, df_raw)` cleanly."""
        res = self.base_eval.evaluate(x, need_grad=need_grad)
        self.forward_evals += 1
        if need_grad:
            self.adjoint_evals += 1
        if not res.solver_converged:
            return res, float("nan"), None
        f_raw = float(res.metrics["f_raw"])
        f_scale = float(res.metrics.get("f_scale", 1.0))
        df_raw = (res.df_dx * f_scale) if (need_grad and res.df_dx is not None) else None
        return res, f_raw, df_raw

    def evaluate(self, x: np.ndarray, *, need_grad: bool = True) -> OptEvalResult:
        """Evaluates `J_FOSM = mu_J + kappa * sigma_J` and its exact gradient in <= 3 adjoints."""
        x_arr = np.ascontiguousarray(x, dtype=np.float64)
        snapshot = _snapshot_nominal(self.base_eval, self.uncertain_params)
        adj_count = 0

        try:
            # 1. Nominal evaluation (Adjoint #1 if need_grad=True).
            _apply_uncertain_vector(self.base_eval, self.uncertain_params, snapshot, self.mu_xi)
            r_nom, mu_j, g_0 = self._eval_raw(x_arr, need_grad=need_grad)
            if need_grad:
                adj_count += 1
            if not r_nom.solver_converged:
                self.adjoints_last_eval = adj_count
                return OptEvalResult(
                    f=float("nan"),
                    g=r_nom.g,
                    df_dx=None,
                    dg_dx=None,
                    solver_converged=False,
                    metrics={"adjoints_last_eval": adj_count},
                )
            nominal_trial = _capture_trial_state(self.base_eval)

            # 2. Forward-only central-FD sensitivities s = dJ/dxi (0 extra adjoints).
            n_p = len(self.uncertain_params)
            s_xi = np.zeros(n_p, dtype=np.float64)
            scales = np.maximum(np.maximum(np.abs(self.mu_xi), self.stds), 1.0)
            for p in range(n_p):
                h_p = max(self.rel_step_xi * float(scales[p]), 1e-7)
                xi_p = self.mu_xi.copy()
                xi_p[p] += h_p
                _apply_uncertain_vector(self.base_eval, self.uncertain_params, snapshot, xi_p)
                rp, fp, _ = self._eval_raw(x_arr, need_grad=False)
                if not rp.solver_converged:
                    _restore_trial_state(self.base_eval, nominal_trial)
                    self.adjoints_last_eval = adj_count
                    return OptEvalResult(
                        f=float("nan"), g=r_nom.g, df_dx=None, dg_dx=None,
                        solver_converged=False, metrics={"adjoints_last_eval": adj_count},
                    )

                xi_m = self.mu_xi.copy()
                xi_m[p] -= h_p
                _apply_uncertain_vector(self.base_eval, self.uncertain_params, snapshot, xi_m)
                rm, fm, _ = self._eval_raw(x_arr, need_grad=False)
                if not rm.solver_converged:
                    _restore_trial_state(self.base_eval, nominal_trial)
                    self.adjoints_last_eval = adj_count
                    return OptEvalResult(
                        f=float("nan"), g=r_nom.g, df_dx=None, dg_dx=None,
                        solver_converged=False, metrics={"adjoints_last_eval": adj_count},
                    )
                s_xi[p] = (fp - fm) / (2.0 * h_p)

            cov_s = self.cov @ s_xi
            sigma_sq = max(float(np.dot(s_xi, cov_s)), 0.0)
            sigma_eps = math.sqrt(sigma_sq + self.eps_sigma * self.eps_sigma)
            f_fosm_raw = mu_j + self.kappa * sigma_eps

            # 3. Exact directional cross-HVP along worst-case MPP direction (Adjoints #2 & #3).
            df_fosm_raw: Optional[np.ndarray] = None
            if need_grad and g_0 is not None:
                d_xi = cov_s / sigma_eps
                d_norm = float(np.linalg.norm(d_xi))
                if self.kappa == 0.0 or d_norm <= 1e-18:
                    df_fosm_raw = g_0.copy()
                else:
                    d_hat = d_xi / d_norm
                    max_rel_comp = max(float(np.max(np.abs(d_hat) / scales)), 1e-12)
                    ht = float(np.clip(self.step_t / max_rel_comp, 1e-7, 1e-3))

                    _apply_uncertain_vector(
                        self.base_eval, self.uncertain_params, snapshot, self.mu_xi + ht * d_hat
                    )
                    rp, _fp, gp = self._eval_raw(x_arr, need_grad=True)
                    adj_count += 1
                    _apply_uncertain_vector(
                        self.base_eval, self.uncertain_params, snapshot, self.mu_xi - ht * d_hat
                    )
                    rm, _fm, gm = self._eval_raw(x_arr, need_grad=True)
                    adj_count += 1

                    if not (rp.solver_converged and rm.solver_converged and gp is not None and gm is not None):
                        _restore_trial_state(self.base_eval, nominal_trial)
                        self.adjoints_last_eval = adj_count
                        return OptEvalResult(
                            f=float("nan"), g=r_nom.g, df_dx=None, dg_dx=None,
                            solver_converged=False, metrics={"adjoints_last_eval": adj_count},
                        )
                    hvp = (gp - gm) / (2.0 * ht)
                    df_fosm_raw = g_0 + self.kappa * d_norm * hvp

            # Restore nominal trial state so accept_trial() commits the nominal solution.
            _restore_trial_state(self.base_eval, nominal_trial)
        finally:
            _restore_nominal(self.base_eval, snapshot)

        self.adjoints_last_eval = adj_count
        if self._f_scale is None:
            self._f_scale = max(abs(f_fosm_raw), 1e-12)
        f_scale = self._f_scale
        f_norm = f_fosm_raw / f_scale
        df_dx = (df_fosm_raw / f_scale) if df_fosm_raw is not None else None

        metrics = dict(r_nom.metrics)
        metrics.update(
            {
                "f_raw": f_fosm_raw,
                "f_scale": f_scale,
                "mu_j": mu_j,
                "sigma_j": math.sqrt(sigma_sq),
                "f_fosm_raw": f_fosm_raw,
                "dJ_dxi": s_xi,
                "adjoints_last_eval": adj_count,
            }
        )
        return OptEvalResult(
            f=f_norm,
            g=r_nom.g,
            df_dx=df_dx,
            dg_dx=r_nom.dg_dx if need_grad else None,
            solver_converged=True,
            metrics=metrics,
        )

    def monte_carlo_validate(
        self,
        x: np.ndarray,
        *,
        n_samples: int = 64,
        seed: int = 0,
    ) -> Dict[str, float]:
        """Cross-checks FOSM `(mu_J, sigma_J)` against direct Monte Carlo sampling."""
        x_arr = np.ascontiguousarray(x, dtype=np.float64)
        fosm_res = self.evaluate(x_arr, need_grad=False)
        if not fosm_res.solver_converged:
            raise RuntimeError("FOSM evaluation did not converge at x.")

        rng = np.random.default_rng(seed)
        samples = rng.multivariate_normal(self.mu_xi, self.cov, size=int(n_samples))
        snapshot = _snapshot_nominal(self.base_eval, self.uncertain_params)
        saved_trial = _capture_trial_state(self.base_eval)
        vals: List[float] = []
        try:
            for xi in samples:
                _apply_uncertain_vector(self.base_eval, self.uncertain_params, snapshot, xi)
                r, f_raw, _ = self._eval_raw(x_arr, need_grad=False)
                if r.solver_converged:
                    vals.append(f_raw)
        finally:
            _restore_nominal(self.base_eval, snapshot)
            _restore_trial_state(self.base_eval, saved_trial)

        arr = np.asarray(vals, dtype=np.float64)
        mc_mean = float(np.mean(arr))
        mc_std = float(np.std(arr, ddof=1)) if arr.size > 1 else 0.0
        fosm_mean = float(fosm_res.metrics["mu_j"])
        fosm_std = float(fosm_res.metrics["sigma_j"])
        return {
            "n_converged": float(arr.size),
            "mc_mean": mc_mean,
            "mc_std": mc_std,
            "fosm_mean": fosm_mean,
            "fosm_std": fosm_std,
            "rel_err_mean": abs(fosm_mean - mc_mean) / max(abs(mc_mean), 1e-12),
            "rel_err_std": abs(fosm_std - mc_std) / max(abs(mc_std), 1e-12),
        }
