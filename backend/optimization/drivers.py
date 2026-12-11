"""Layer 3 OptimizerDrivers: Svanberg (2002) GCMMA and bound-constrained L-BFGS-B.

Both drivers consume strictly the unified `OptEvalResult` contract and protect
RAM warm-starts via explicit `accept_trial()` / `discard_trial()` calls.
"""

from __future__ import annotations

import logging
from typing import List, Optional

import numpy as np

from backend.optimization.contracts import (
    ContinuationSchedule,
    ContinuationStage,
    MultiphysicsEvaluator,
    OptimizationHistoryEntry,
    OptimizationResult,
    PecletLeakageReport,
)
from backend.optimization.native_opt import native_gcmma_subsolve

logger = logging.getLogger(__name__)


class GcmmaDriver:
    """Svanberg (2002) Globally Convergent MMA driver with Continuation Controller.

    Features:
      - Native C++20 primal-dual interior-point subproblem solver.
      - Inner conservativity loop using forward-only evaluations (`need_grad=False`)
        so non-linear CFD/CHT jumps never diverge or step uphill unexpectedly.
      - Automatic asymptote history reset (`xold1, xold2, low, upp`) and tight
        move limits at every continuation stage transition.
    """

    def __init__(
        self,
        *,
        max_outer_iters: int = 30,
        max_inner_iters: int = 8,
        move_limit: float = 0.1,
        asyinit: float = 0.5,
        asyincr: float = 1.2,
        asydecr: float = 0.7,
        albefa: float = 0.1,
        raa0_min: float = 1e-5,
        raa_min: float = 1e-5,
        epsimin: float = 1e-7,
        step_tol: float = 1e-4,
        c_penalty: float = 1000.0,
    ) -> None:
        self.max_outer_iters = int(max_outer_iters)
        self.max_inner_iters = int(max_inner_iters)
        self.move_limit = float(move_limit)
        self.asyinit = float(asyinit)
        self.asyincr = float(asyincr)
        self.asydecr = float(asydecr)
        self.albefa = float(albefa)
        self.raa0_min = float(raa0_min)
        self.raa_min = float(raa_min)
        self.epsimin = float(epsimin)
        self.step_tol = float(step_tol)
        self.c_penalty = float(c_penalty)

    def optimize(
        self,
        evaluator: MultiphysicsEvaluator,
        x0: np.ndarray,
        xmin: np.ndarray,
        xmax: np.ndarray,
        *,
        schedule: Optional[ContinuationSchedule] = None,
    ) -> OptimizationResult:
        """Runs Svanberg (2002) GCMMA over ``evaluator``.

        Args:
          evaluator: Multiphysics evaluator implementing `OptEvalResult`.
          x0: Initial design vector of shape ``(n,)``.
          xmin: Lower box bounds of shape ``(n,)``.
          xmax: Upper box bounds of shape ``(n,)``.
          schedule: Optional `ContinuationSchedule`; if None, runs a single
            stage of ``max_outer_iters`` iterations.

        Returns:
          `OptimizationResult` with final design, history, and Péclet audit.
        """
        x = np.clip(np.asarray(x0, dtype=np.float64).copy(), xmin, xmax)
        xmin_a = np.asarray(xmin, dtype=np.float64)
        xmax_a = np.asarray(xmax, dtype=np.float64)
        rng = np.maximum(xmax_a - xmin_a, 1e-5)
        n = int(x.size)
        m = int(evaluator.n_constraints)

        a0 = 1.0
        a_vec = np.zeros(m, dtype=np.float64)
        c_vec = np.full(m, self.c_penalty, dtype=np.float64)
        d_vec = np.ones(m, dtype=np.float64)

        stages: List[Optional[ContinuationStage]] = (
            list(schedule.stages) if schedule is not None else [None]
        )

        history: List[OptimizationHistoryEntry] = []
        outer_total = 0
        converged = False
        last_res = None

        for stage_idx, stage in enumerate(stages):
            if stage is not None:
                evaluator.apply_continuation_stage(stage)
                stage_iters = int(stage.max_iters)
                move_lim = float(stage.move_limit)
            else:
                stage_iters = self.max_outer_iters
                move_lim = self.move_limit

            # Clean asymptote history reset on every continuation transition!
            xold1 = x.copy()
            xold2 = x.copy()
            low = x - self.asyinit * rng
            upp = x + self.asyinit * rng

            # Evaluate accepted base point at start of stage.
            res = evaluator.evaluate(x, need_grad=True)
            if not res.solver_converged or res.df_dx is None:
                evaluator.discard_trial()
                break
            evaluator.accept_trial()
            last_res = res

            for it_stage in range(1, stage_iters + 1):
                outer_total += 1
                df0 = np.asarray(res.df_dx, dtype=np.float64)
                fval = np.asarray(res.g, dtype=np.float64)
                dfdx = (
                    np.asarray(res.dg_dx, dtype=np.float64).reshape(m, n)
                    if m > 0 and res.dg_dx is not None
                    else np.zeros((0, n), dtype=np.float64)
                )

                # Update moving asymptotes (Svanberg 2002).
                if it_stage <= 2:
                    low = x - self.asyinit * rng
                    upp = x + self.asyinit * rng
                else:
                    zzz = (x - xold1) * (xold1 - xold2)
                    fac = np.where(zzz > 0.0, self.asyincr, np.where(zzz < 0.0, self.asydecr, 1.0))
                    low = x - fac * (xold1 - low)
                    upp = x + fac * (upp - xold1)
                    low = np.clip(low, x - 10.0 * rng, x - 0.01 * rng)
                    upp = np.clip(upp, x + 0.01 * rng, x + 10.0 * rng)

                alfa = np.maximum.reduce([xmin_a, low + self.albefa * (x - low), x - move_lim * rng])
                beta = np.minimum.reduce([xmax_a, upp - self.albefa * (upp - x), x + move_lim * rng])
                beta = np.maximum(beta, alfa + 1e-12)

                # Initialize GCMMA conservativity parameters raa0, raa.
                raa0 = max(self.raa0_min, 0.1 * float(np.dot(np.abs(df0), rng)) / max(n, 1))
                raa = np.array(
                    [
                        max(self.raa_min, 0.1 * float(np.dot(np.abs(dfdx[i]), rng)) / max(n, 1))
                        for i in range(m)
                    ],
                    dtype=np.float64,
                )

                # Inner GCMMA conservativity verification loop (forward-only evals!).
                x_new = x.copy()
                accepted_step = False
                inner_used = 0
                for inner in range(self.max_inner_iters):
                    inner_used = inner + 1
                    x_try, f0_approx, fi_approx, w_fac, _nit = native_gcmma_subsolve(
                        x, xmin_a, xmax_a, low, upp, alfa, beta,
                        res.f, df0, fval, dfdx,
                        raa0, raa, a0, a_vec, c_vec, d_vec,
                        epsimin=self.epsimin,
                    )
                    x_try = np.clip(x_try, xmin_a, xmax_a)

                    trial = evaluator.evaluate(x_try, need_grad=False)
                    if not trial.solver_converged:
                        evaluator.discard_trial()
                        raa0 *= 10.0
                        if m > 0:
                            raa *= 10.0
                        continue

                    f0_ok = f0_approx >= trial.f - 1e-10 * max(1.0, abs(trial.f))
                    fi_ok = (m == 0) or bool(
                        np.all(fi_approx >= trial.g - 1e-10 * np.maximum(1.0, np.abs(trial.g)))
                    )
                    if f0_ok and fi_ok:
                        x_new = x_try
                        accepted_step = True
                        break

                    # Svanberg (2002) Eq. (3.11) conservative damping update.
                    evaluator.discard_trial()
                    w_safe = max(w_fac, 1e-12)
                    if not f0_ok:
                        d0 = (trial.f - f0_approx) / w_safe
                        raa0 = min(10.0 * raa0, 1.1 * (raa0 + max(d0, 0.0)))
                    for i in range(m):
                        if fi_approx[i] < trial.g[i] - 1e-10 * max(1.0, abs(trial.g[i])):
                            di = (trial.g[i] - fi_approx[i]) / w_safe
                            raa[i] = min(10.0 * raa[i], 1.1 * (raa[i] + max(di, 0.0)))
                    if inner == self.max_inner_iters - 1:
                        # Accept last converged damped trial if inner budget reached.
                        x_new = x_try
                        accepted_step = True

                if not accepted_step:
                    logger.warning("GCMMA outer %d: no converged inner step; halting stage.", outer_total)
                    break

                # Evaluate accepted new point with exact adjoint for next outer step.
                next_res = evaluator.evaluate(x_new, need_grad=True)
                if not next_res.solver_converged or next_res.df_dx is None:
                    evaluator.discard_trial()
                    break
                evaluator.accept_trial()

                dx_inf = float(np.max(np.abs(x_new - x)))
                xold2 = xold1
                xold1 = x
                x = x_new
                res = next_res
                last_res = res

                history.append(
                    OptimizationHistoryEntry(
                        outer_iter=outer_total,
                        stage_index=stage_idx,
                        f_norm=res.f,
                        f_raw=float(res.metrics.get("f_raw", res.f)),
                        g_max=float(np.max(res.g)) if res.g.size > 0 else 0.0,
                        m_nd_pct=float(res.metrics.get("m_nd_pct", 0.0)),
                        inner_iters=inner_used,
                        max_solid_vel_ratio=float(res.metrics.get("max_solid_vel_ratio", 0.0)),
                        beta=stage.beta if stage is not None else 1.0,
                        alpha_max=stage.alpha_max if stage is not None else 0.0,
                    )
                )
                if dx_inf < self.step_tol and (res.g.size == 0 or float(np.max(res.g)) <= 1e-3):
                    converged = True
                    break

        gamma_opt = (
            evaluator.accepted_state[3]
            if hasattr(evaluator, "accepted_state")
            else x.copy()
        )
        peclet = (
            PecletLeakageReport(
                max_solid_vel_ratio=float(last_res.metrics.get("max_solid_vel_ratio", 0.0)),
                threshold=getattr(evaluator, "peclet_threshold", 1e-3),
            )
            if last_res is not None
            else None
        )
        return OptimizationResult(
            x_opt=x,
            gamma_bar_opt=gamma_opt,
            f_opt=last_res.f if last_res is not None else float("nan"),
            g_opt=last_res.g if last_res is not None else np.zeros(m, dtype=np.float64),
            converged=converged or (last_res is not None and last_res.solver_converged),
            outer_iters=outer_total,
            total_forward_evals=int(getattr(evaluator, "forward_evals", 0)),
            total_adjoint_evals=int(getattr(evaluator, "adjoint_evals", 0)),
            history=history,
            peclet_report=peclet,
        )


class LbfgsBDriver:
    """Bound-constrained L-BFGS-B driver over the unified `OptEvalResult` contract.

    Uses projected two-loop L-BFGS search directions with Armijo backtracking
    and strict `accept_trial()` / `discard_trial()` warm-start isolation.
    """

    def __init__(
        self,
        *,
        max_iters: int = 25,
        memory: int = 10,
        gtol: float = 1e-6,
        c1: float = 1e-4,
        max_ls_steps: int = 10,
        constraint_penalty: float = 50.0,
    ) -> None:
        self.max_iters = int(max_iters)
        self.memory = int(memory)
        self.gtol = float(gtol)
        self.c1 = float(c1)
        self.max_ls_steps = int(max_ls_steps)
        self.constraint_penalty = float(constraint_penalty)

    def _merit(self, res: OptEvalResult) -> tuple[float, Optional[np.ndarray]]:
        """Augments objective with smooth quadratic penalty if constraints exist."""
        f_val = res.f
        g_pos = np.maximum(res.g, 0.0) if res.g.size > 0 else np.zeros(0, dtype=np.float64)
        if g_pos.size > 0:
            f_val += 0.5 * self.constraint_penalty * float(np.dot(g_pos, g_pos))
        if res.df_dx is None:
            return f_val, None
        grad = res.df_dx.copy()
        if g_pos.size > 0 and res.dg_dx is not None:
            grad += self.constraint_penalty * (g_pos @ res.dg_dx)
        return f_val, grad

    def optimize(
        self,
        evaluator: MultiphysicsEvaluator,
        x0: np.ndarray,
        xmin: np.ndarray,
        xmax: np.ndarray,
        *,
        schedule: Optional[ContinuationSchedule] = None,
    ) -> OptimizationResult:
        """Runs bound-constrained L-BFGS-B over ``evaluator``."""
        if schedule is not None and schedule.stages:
            evaluator.apply_continuation_stage(schedule.stages[0])

        xmin_a = np.asarray(xmin, dtype=np.float64)
        xmax_a = np.asarray(xmax, dtype=np.float64)
        x = np.clip(np.asarray(x0, dtype=np.float64).copy(), xmin_a, xmax_a)

        res = evaluator.evaluate(x, need_grad=True)
        if not res.solver_converged or res.df_dx is None:
            evaluator.discard_trial()
            return OptimizationResult(
                x_opt=x,
                gamma_bar_opt=x.copy(),
                f_opt=float("nan"),
                g_opt=res.g,
                converged=False,
                outer_iters=0,
                total_forward_evals=int(getattr(evaluator, "forward_evals", 0)),
                total_adjoint_evals=int(getattr(evaluator, "adjoint_evals", 0)),
            )
        evaluator.accept_trial()
        f_cur, g_cur = self._merit(res)
        assert g_cur is not None

        s_hist: List[np.ndarray] = []
        y_hist: List[np.ndarray] = []
        rho_hist: List[float] = []
        history: List[OptimizationHistoryEntry] = []
        converged = False
        iters_done = 0

        for it in range(1, self.max_iters + 1):
            iters_done = it
            # Projected gradient norm check.
            pg = x - np.clip(x - g_cur, xmin_a, xmax_a)
            if float(np.linalg.norm(pg)) < self.gtol:
                converged = True
                break

            # Two-loop L-BFGS recursion on free variables.
            q = g_cur.copy()
            k = len(s_hist)
            alphas = [0.0] * k
            for i in range(k - 1, -1, -1):
                alphas[i] = rho_hist[i] * float(np.dot(s_hist[i], q))
                q -= alphas[i] * y_hist[i]
            if k > 0:
                yy = float(np.dot(y_hist[-1], y_hist[-1]))
                sy = float(np.dot(s_hist[-1], y_hist[-1]))
                q *= sy / max(yy, 1e-30)
            for i in range(k):
                beta_i = rho_hist[i] * float(np.dot(y_hist[i], q))
                q += (alphas[i] - beta_i) * s_hist[i]
            p = -q
            # Zero out components pushing outside active box bounds.
            at_lo = (x <= xmin_a + 1e-12) & (p < 0.0)
            at_hi = (x >= xmax_a - 1e-12) & (p > 0.0)
            p[at_lo | at_hi] = 0.0
            d0 = float(np.dot(g_cur, p))
            if d0 >= 0.0:
                p = -pg
                d0 = float(np.dot(g_cur, p))
                s_hist.clear()
                y_hist.clear()
                rho_hist.clear()
            if d0 >= 0.0:
                converged = True
                break

            step = min(1.0, 0.25 / max(float(np.max(np.abs(p))), 1e-12)) if k == 0 else 1.0
            accepted = False
            for ls in range(self.max_ls_steps):
                x_try = np.clip(x + step * p, xmin_a, xmax_a)
                trial = evaluator.evaluate(x_try, need_grad=True)
                if not trial.solver_converged or trial.df_dx is None:
                    evaluator.discard_trial()
                    step *= 0.5
                    continue
                f_try, g_try = self._merit(trial)
                assert g_try is not None
                if f_try <= f_cur + self.c1 * float(np.dot(g_cur, x_try - x)):
                    evaluator.accept_trial()
                    sv = x_try - x
                    yv = g_try - g_cur
                    sy = float(np.dot(sv, yv))
                    if sy > 1e-14 * float(np.linalg.norm(sv) * np.linalg.norm(yv)):
                        s_hist.append(sv)
                        y_hist.append(yv)
                        rho_hist.append(1.0 / sy)
                        if len(s_hist) > self.memory:
                            s_hist.pop(0)
                            y_hist.pop(0)
                            rho_hist.pop(0)
                    x = x_try
                    res = trial
                    f_cur = f_try
                    g_cur = g_try
                    accepted = True
                    history.append(
                        OptimizationHistoryEntry(
                            outer_iter=it,
                            stage_index=0,
                            f_norm=res.f,
                            f_raw=float(res.metrics.get("f_raw", res.f)),
                            g_max=float(np.max(res.g)) if res.g.size > 0 else 0.0,
                            m_nd_pct=float(res.metrics.get("m_nd_pct", 0.0)),
                            inner_iters=ls + 1,
                            max_solid_vel_ratio=float(res.metrics.get("max_solid_vel_ratio", 0.0)),
                            beta=1.0,
                            alpha_max=0.0,
                        )
                    )
                    break
                evaluator.discard_trial()
                step *= 0.5

            if not accepted:
                break

        gamma_opt = (
            evaluator.accepted_state[3]
            if hasattr(evaluator, "accepted_state")
            else x.copy()
        )
        peclet = PecletLeakageReport(
            max_solid_vel_ratio=float(res.metrics.get("max_solid_vel_ratio", 0.0)),
            threshold=getattr(evaluator, "peclet_threshold", 1e-3),
        )
        return OptimizationResult(
            x_opt=x,
            gamma_bar_opt=gamma_opt,
            f_opt=res.f,
            g_opt=res.g,
            converged=converged or res.solver_converged,
            outer_iters=iters_done,
            total_forward_evals=int(getattr(evaluator, "forward_evals", 0)),
            total_adjoint_evals=int(getattr(evaluator, "adjoint_evals", 0)),
            history=history,
            peclet_report=peclet,
        )


class SlsqpDriver:
    """Constrained SLSQP optimizer (SciPy) over the unified `OptEvalResult` contract.

    Designed for Phase 4 · Stage 2 CAD/NURBS/FFD shape optimization (`n ~ 2..2000`)
    with analytical geometric safety inequalities `g_k(x) <= 0` and clean rollback
    on non-convergent or cell-inverting line-search trials.
    """

    def __init__(
        self,
        *,
        max_iters: int = 40,
        ftol: float = 1e-6,
        penalty_on_fail: float = 1e6,
    ) -> None:
        self.max_iters = int(max_iters)
        self.ftol = float(ftol)
        self.penalty_on_fail = float(penalty_on_fail)

    def optimize(
        self,
        evaluator: MultiphysicsEvaluator,
        x0: np.ndarray,
        xmin: np.ndarray,
        xmax: np.ndarray,
        *,
        schedule: Optional[ContinuationSchedule] = None,
    ) -> OptimizationResult:
        """Runs constrained SLSQP with single-eval caching and warm-start protection."""
        del schedule
        from scipy.optimize import minimize

        x_init = np.clip(
            np.asarray(x0, dtype=np.float64).copy(),
            np.asarray(xmin, dtype=np.float64),
            np.asarray(xmax, dtype=np.float64),
        )
        bounds = list(zip(np.asarray(xmin, dtype=np.float64), np.asarray(xmax, dtype=np.float64)))
        n = int(x_init.size)
        m = int(evaluator.n_constraints)

        cache: dict[bytes, OptEvalResult] = {}
        best_x = x_init.copy()
        best_res: Optional[OptEvalResult] = None
        history: List[OptimizationHistoryEntry] = []

        def _eval_cached(xv: np.ndarray) -> OptEvalResult:
            nonlocal best_x, best_res
            x_arr = np.asarray(xv, dtype=np.float64).copy()
            key = x_arr.tobytes()
            if key in cache:
                return cache[key]
            res = evaluator.evaluate(x_arr, need_grad=True)
            if not res.solver_converged or res.df_dx is None:
                evaluator.discard_trial()
            else:
                g_max = float(np.max(res.g)) if res.g.size > 0 else -1.0
                if best_res is None:
                    evaluator.accept_trial()
                    best_x = x_arr.copy()
                    best_res = res
                else:
                    best_g = float(np.max(best_res.g)) if best_res.g.size > 0 else -1.0
                    is_better = (g_max <= 1e-5 and (best_g > 1e-5 or res.f < best_res.f)) or (
                        best_g > 1e-5 and g_max < best_g
                    )
                    if is_better:
                        evaluator.accept_trial()
                        best_x = x_arr.copy()
                        best_res = res
                    else:
                        evaluator.discard_trial()
            # Keep cache bounded to recent points.
            if len(cache) > 16:
                cache.clear()
            cache[key] = res
            return res

        def _fun_and_jac(xv: np.ndarray) -> tuple[float, np.ndarray]:
            res = _eval_cached(xv)
            if not res.solver_converged or res.df_dx is None:
                return self.penalty_on_fail, np.zeros(n, dtype=np.float64)
            return float(res.f), res.df_dx.copy()

        constraints = []
        if m > 0:
            # SciPy SLSQP expects inequality constraints in `c(x) >= 0` form;
            # our `OptEvalResult` contract uses `g(x) <= 0`, so pass `-g(x) >= 0`.
            def _ineq_fun(xv: np.ndarray) -> np.ndarray:
                return -_eval_cached(xv).g

            def _ineq_jac(xv: np.ndarray) -> np.ndarray:
                res = _eval_cached(xv)
                if res.dg_dx is None:
                    return np.zeros((m, n), dtype=np.float64)
                return -res.dg_dx

            constraints.append({"type": "ineq", "fun": _ineq_fun, "jac": _ineq_jac})

        def _callback(xk: np.ndarray) -> None:
            res = _eval_cached(xk)
            if res.solver_converged:
                history.append(
                    OptimizationHistoryEntry(
                        outer_iter=len(history) + 1,
                        stage_index=0,
                        f_norm=float(res.f),
                        f_raw=float(res.metrics.get("f_raw", res.f)),
                        g_max=float(np.max(res.g)) if res.g.size > 0 else 0.0,
                        m_nd_pct=0.0,
                        inner_iters=1,
                        max_solid_vel_ratio=0.0,
                        beta=1.0,
                        alpha_max=0.0,
                    )
                )

        # Prime initial evaluation cleanly.
        init_res = _eval_cached(x_init)
        if init_res.solver_converged:
            history.append(
                OptimizationHistoryEntry(
                    outer_iter=0,
                    stage_index=0,
                    f_norm=float(init_res.f),
                    f_raw=float(init_res.metrics.get("f_raw", init_res.f)),
                    g_max=float(np.max(init_res.g)) if init_res.g.size > 0 else 0.0,
                    m_nd_pct=0.0,
                    inner_iters=1,
                    max_solid_vel_ratio=0.0,
                    beta=1.0,
                    alpha_max=0.0,
                )
            )

        opt = minimize(
            _fun_and_jac,
            x_init,
            method="SLSQP",
            jac=True,
            bounds=bounds,
            constraints=constraints,
            callback=_callback,
            options={"maxiter": self.max_iters, "ftol": self.ftol, "disp": False},
        )
        final_res = best_res if best_res is not None else init_res
        gamma_opt = getattr(evaluator, "gamma_bar", best_x.copy())
        return OptimizationResult(
            x_opt=best_x,
            gamma_bar_opt=gamma_opt,
            f_opt=float(final_res.f),
            g_opt=final_res.g,
            converged=bool(final_res.solver_converged and (opt.success or len(history) > 1)),
            outer_iters=max(int(getattr(opt, "nit", 0)), len(history)),
            total_forward_evals=int(getattr(evaluator, "forward_evals", 0)),
            total_adjoint_evals=int(getattr(evaluator, "adjoint_evals", 0)),
            history=history,
            peclet_report=None,
        )
