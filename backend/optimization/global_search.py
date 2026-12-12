"""Phase 4 · Stage 3: Global Exploration & Local Stage-2 Hand-Off (`backend/optimization/`).

Implements derivative-free global exploration drivers over the unified `OptEvalResult`
contract with strict RAM warm-start isolation (`discard_trial()` on every probe) and
Deb feasibility-first constraint handling:
  - `LatinHypercubeMultiStart`: stratified space-filling multi-start explorer.
  - `DifferentialEvolutionDriver`: DE/current-to-best/1/bin global optimizer.
  - `ParticleSwarmDriver`: Clerc-Kennedy constriction-factor PSO.
  - `HybridGlobalLocalDriver`: runs global exploration (0 adjoints), selects up to
    `top_k` diverse best candidates, and automatically hands them off to Stage-2
    `SlsqpDriver` for exact-adjoint local convergence.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import time
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from backend.optimization.contracts import OptEvalResult, OptimizationResult
from backend.optimization.drivers import SlsqpDriver


@dataclass
class GlobalCandidate:
    """Single evaluated candidate from global exploration."""

    x: np.ndarray
    f: float
    g: np.ndarray
    g_max: float
    feasible: bool
    converged: bool
    metrics: Dict[str, Any] = field(default_factory=dict)


@dataclass
class GlobalOptimizationResult:
    """Outcome of a Stage-3 global or hybrid global->local optimization run."""

    x_opt: np.ndarray
    f_opt: float
    g_opt: np.ndarray
    converged: bool
    global_best: GlobalCandidate
    handoff_candidates: List[GlobalCandidate]
    local_results: List[OptimizationResult]
    total_forward_evals: int
    total_adjoint_evals: int
    elapsed_s: float
    strategy: str


def _deb_rank_key(cand: GlobalCandidate, penalty_weight: float) -> Tuple[int, float]:
    """Deb feasibility-first comparison key (lower is strictly better)."""
    if not cand.converged or not np.isfinite(cand.f):
        return (2, float("inf"))
    if cand.feasible:
        return (0, float(cand.f))
    viol = float(np.sum(np.maximum(cand.g, 0.0) ** 2))
    return (1, float(cand.g_max) + float(penalty_weight) * viol)


def _eval_candidate(
    evaluator: Any,
    x: np.ndarray,
    *,
    feas_tol: float = 1e-6,
) -> GlobalCandidate:
    """Evaluates a probe point forward-only (0 adjoints) without poisoning warm-start RAM."""
    xv = np.ascontiguousarray(x, dtype=np.float64)
    res: OptEvalResult = evaluator.evaluate(xv, need_grad=False)
    evaluator.discard_trial()
    g_arr = np.asarray(res.g, dtype=np.float64).reshape(-1)
    g_max = float(np.max(g_arr)) if g_arr.size > 0 else -1.0
    ok = bool(res.solver_converged) and bool(np.isfinite(res.f))
    feasible = ok and (g_max <= feas_tol)
    return GlobalCandidate(
        x=xv.copy(),
        f=float(res.f) if ok else float("inf"),
        g=g_arr.copy(),
        g_max=g_max,
        feasible=feasible,
        converged=ok,
        metrics=dict(res.metrics),
    )


def _lhs_samples(
    xmin: np.ndarray,
    xmax: np.ndarray,
    n_samples: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Generates stratified Latin Hypercube samples in `[xmin, xmax]`."""
    n_dim = xmin.size
    out = np.empty((n_samples, n_dim), dtype=np.float64)
    for d in range(n_dim):
        perm = rng.permutation(n_samples)
        u = (perm + rng.uniform(0.0, 1.0, size=n_samples)) / float(n_samples)
        out[:, d] = xmin[d] + u * (xmax[d] - xmin[d])
    return out


class LatinHypercubeMultiStart:
    """Space-filling Latin Hypercube global explorer (forward-only, 0 adjoints)."""

    def __init__(
        self,
        *,
        n_samples: int = 24,
        seed: int = 0,
        penalty_weight: float = 1e3,
    ) -> None:
        self.n_samples = max(2, int(n_samples))
        self.seed = int(seed)
        self.penalty_weight = float(penalty_weight)

    def explore(
        self,
        evaluator: Any,
        xmin: np.ndarray,
        xmax: np.ndarray,
        *,
        x0: Optional[np.ndarray] = None,
    ) -> List[GlobalCandidate]:
        lo = np.asarray(xmin, dtype=np.float64).reshape(-1)
        hi = np.asarray(xmax, dtype=np.float64).reshape(-1)
        rng = np.random.default_rng(self.seed)
        pts = _lhs_samples(lo, hi, self.n_samples, rng)
        if x0 is not None:
            pts[0] = np.clip(np.asarray(x0, dtype=np.float64).reshape(-1), lo, hi)
        cands = [_eval_candidate(evaluator, p) for p in pts]
        cands.sort(key=lambda c: _deb_rank_key(c, self.penalty_weight))
        return cands


class DifferentialEvolutionDriver:
    """Constrained `DE/current-to-best/1/bin` global optimizer (forward-only, 0 adjoints)."""

    def __init__(
        self,
        *,
        pop_size: int = 12,
        max_generations: int = 15,
        f_weight: float = 0.7,
        cr_prob: float = 0.85,
        seed: int = 0,
        penalty_weight: float = 1e3,
    ) -> None:
        self.pop_size = max(4, int(pop_size))
        self.max_generations = max(1, int(max_generations))
        self.f_weight = float(f_weight)
        self.cr_prob = float(cr_prob)
        self.seed = int(seed)
        self.penalty_weight = float(penalty_weight)

    def explore(
        self,
        evaluator: Any,
        xmin: np.ndarray,
        xmax: np.ndarray,
        *,
        x0: Optional[np.ndarray] = None,
    ) -> List[GlobalCandidate]:
        lo = np.asarray(xmin, dtype=np.float64).reshape(-1)
        hi = np.asarray(xmax, dtype=np.float64).reshape(-1)
        n_dim = lo.size
        rng = np.random.default_rng(self.seed)

        pop_x = _lhs_samples(lo, hi, self.pop_size, rng)
        if x0 is not None:
            pop_x[0] = np.clip(np.asarray(x0, dtype=np.float64).reshape(-1), lo, hi)
        pop = [_eval_candidate(evaluator, p) for p in pop_x]
        all_cands: List[GlobalCandidate] = list(pop)

        for _gen in range(self.max_generations):
            best_idx = min(range(self.pop_size), key=lambda i: _deb_rank_key(pop[i], self.penalty_weight))
            x_best = pop[best_idx].x
            for i in range(self.pop_size):
                choices = [j for j in range(self.pop_size) if j != i]
                r1, r2 = rng.choice(choices, size=2, replace=False)
                mutant = pop[i].x + self.f_weight * (x_best - pop[i].x) + self.f_weight * (pop[r1].x - pop[r2].x)
                mutant = np.clip(mutant, lo, hi)

                trial_x = pop[i].x.copy()
                j_rand = int(rng.integers(0, n_dim))
                mask = rng.uniform(0.0, 1.0, size=n_dim) < self.cr_prob
                mask[j_rand] = True
                trial_x[mask] = mutant[mask]

                cand = _eval_candidate(evaluator, trial_x)
                all_cands.append(cand)
                if _deb_rank_key(cand, self.penalty_weight) < _deb_rank_key(pop[i], self.penalty_weight):
                    pop[i] = cand

        all_cands.sort(key=lambda c: _deb_rank_key(c, self.penalty_weight))
        return all_cands


class ParticleSwarmDriver:
    """Clerc-Kennedy constriction-factor PSO with feasibility-first selection (0 adjoints)."""

    def __init__(
        self,
        *,
        swarm_size: int = 12,
        max_iters: int = 15,
        inertia: float = 0.729,
        c1: float = 1.494,
        c2: float = 1.494,
        seed: int = 0,
        penalty_weight: float = 1e3,
    ) -> None:
        self.swarm_size = max(4, int(swarm_size))
        self.max_iters = max(1, int(max_iters))
        self.inertia = float(inertia)
        self.c1 = float(c1)
        self.c2 = float(c2)
        self.seed = int(seed)
        self.penalty_weight = float(penalty_weight)

    def explore(
        self,
        evaluator: Any,
        xmin: np.ndarray,
        xmax: np.ndarray,
        *,
        x0: Optional[np.ndarray] = None,
    ) -> List[GlobalCandidate]:
        lo = np.asarray(xmin, dtype=np.float64).reshape(-1)
        hi = np.asarray(xmax, dtype=np.float64).reshape(-1)
        span = np.maximum(hi - lo, 1e-12)
        v_max = 0.25 * span
        rng = np.random.default_rng(self.seed)

        pos = _lhs_samples(lo, hi, self.swarm_size, rng)
        if x0 is not None:
            pos[0] = np.clip(np.asarray(x0, dtype=np.float64).reshape(-1), lo, hi)
        vel = rng.uniform(-v_max, v_max, size=pos.shape)

        pbest = [_eval_candidate(evaluator, p) for p in pos]
        all_cands: List[GlobalCandidate] = list(pbest)
        gbest = min(pbest, key=lambda c: _deb_rank_key(c, self.penalty_weight))

        for _it in range(self.max_iters):
            for i in range(self.swarm_size):
                r1 = rng.uniform(0.0, 1.0, size=lo.size)
                r2 = rng.uniform(0.0, 1.0, size=lo.size)
                vel[i] = (
                    self.inertia * vel[i]
                    + self.c1 * r1 * (pbest[i].x - pos[i])
                    + self.c2 * r2 * (gbest.x - pos[i])
                )
                vel[i] = np.clip(vel[i], -v_max, v_max)
                pos[i] = pos[i] + vel[i]
                # Boundary clamping with velocity reflection.
                below = pos[i] < lo
                above = pos[i] > hi
                pos[i] = np.clip(pos[i], lo, hi)
                vel[i][below | above] *= -0.5

                cand = _eval_candidate(evaluator, pos[i])
                all_cands.append(cand)
                if _deb_rank_key(cand, self.penalty_weight) < _deb_rank_key(pbest[i], self.penalty_weight):
                    pbest[i] = cand
                    if _deb_rank_key(cand, self.penalty_weight) < _deb_rank_key(gbest, self.penalty_weight):
                        gbest = cand

        all_cands.sort(key=lambda c: _deb_rank_key(c, self.penalty_weight))
        return all_cands


class HybridGlobalLocalDriver:
    """Two-stage Stage-3 global exploration + automatic Top-K Stage-2 SLSQP hand-off."""

    def __init__(
        self,
        *,
        global_strategy: str = "de",
        top_k: int = 3,
        min_diversity: float = 0.05,
        local_max_iters: int = 15,
        local_ftol: float = 1e-6,
        penalty_weight: float = 1e3,
        global_kwargs: Optional[Dict[str, Any]] = None,
    ) -> None:
        if global_strategy not in ("de", "pso", "lhs"):
            raise ValueError(f"global_strategy must be 'de', 'pso', or 'lhs', got {global_strategy!r}")
        self.global_strategy = global_strategy
        self.top_k = max(1, int(top_k))
        self.min_diversity = float(min_diversity)
        self.local_max_iters = int(local_max_iters)
        self.local_ftol = float(local_ftol)
        self.penalty_weight = float(penalty_weight)
        self.global_kwargs = dict(global_kwargs or {})

    def _build_explorer(self) -> Any:
        kw = dict(self.global_kwargs)
        kw.setdefault("penalty_weight", self.penalty_weight)
        if self.global_strategy == "de":
            return DifferentialEvolutionDriver(**kw)
        if self.global_strategy == "pso":
            return ParticleSwarmDriver(**kw)
        return LatinHypercubeMultiStart(**kw)

    def _select_diverse_top_k(
        self,
        ranked: Sequence[GlobalCandidate],
        xmin: np.ndarray,
        xmax: np.ndarray,
    ) -> List[GlobalCandidate]:
        span_norm = max(float(np.linalg.norm(xmax - xmin)), 1e-12)
        selected: List[GlobalCandidate] = []
        for cand in ranked:
            if not cand.converged:
                continue
            if all(
                float(np.linalg.norm(cand.x - s.x)) / span_norm >= self.min_diversity
                for s in selected
            ):
                selected.append(cand)
            if len(selected) >= self.top_k:
                break
        if not selected and ranked:
            selected.append(ranked[0])
        return selected

    def optimize(
        self,
        evaluator: Any,
        xmin: np.ndarray,
        xmax: np.ndarray,
        *,
        x0: Optional[np.ndarray] = None,
        evaluator_factory: Optional[Callable[[], Any]] = None,
    ) -> GlobalOptimizationResult:
        """Runs global exploration (0 adjoints) followed by Top-K exact-adjoint SLSQP polish."""
        t0 = time.perf_counter()
        lo = np.asarray(xmin, dtype=np.float64).reshape(-1)
        hi = np.asarray(xmax, dtype=np.float64).reshape(-1)

        fwd0 = int(getattr(evaluator, "forward_evals", 0))
        adj0 = int(getattr(evaluator, "adjoint_evals", 0))

        explorer = self._build_explorer()
        ranked = explorer.explore(evaluator, lo, hi, x0=x0)
        global_best = ranked[0]
        handoff = self._select_diverse_top_k(ranked, lo, hi)

        total_fwd = int(getattr(evaluator, "forward_evals", 0)) - fwd0
        total_adj = int(getattr(evaluator, "adjoint_evals", 0)) - adj0

        local_results: List[OptimizationResult] = []
        best_x = global_best.x.copy()
        best_f = global_best.f
        best_g = global_best.g.copy()
        best_key = _deb_rank_key(global_best, self.penalty_weight)
        any_converged = global_best.converged

        for cand in handoff:
            ev_loc = evaluator_factory() if evaluator_factory is not None else evaluator
            ev_loc.discard_trial()
            lf0 = int(getattr(ev_loc, "forward_evals", 0))
            la0 = int(getattr(ev_loc, "adjoint_evals", 0))
            drv = SlsqpDriver(max_iters=self.local_max_iters, ftol=self.local_ftol)
            lres = drv.optimize(ev_loc, cand.x, lo, hi)
            local_results.append(lres)
            total_fwd += int(getattr(ev_loc, "forward_evals", 0)) - lf0
            total_adj += int(getattr(ev_loc, "adjoint_evals", 0)) - la0

            # Re-evaluate final local point on base evaluator for consistent O(1) comparison.
            l_cand = _eval_candidate(evaluator, lres.x_opt)
            total_fwd += 1
            l_key = _deb_rank_key(l_cand, self.penalty_weight)
            if lres.converged:
                any_converged = True
            if l_key < best_key:
                best_key = l_key
                best_x = l_cand.x.copy()
                best_f = l_cand.f
                best_g = l_cand.g.copy()

        return GlobalOptimizationResult(
            x_opt=best_x,
            f_opt=float(best_f),
            g_opt=best_g,
            converged=bool(any_converged),
            global_best=global_best,
            handoff_candidates=handoff,
            local_results=local_results,
            total_forward_evals=total_fwd,
            total_adjoint_evals=total_adj,
            elapsed_s=time.perf_counter() - t0,
            strategy=self.global_strategy,
        )
