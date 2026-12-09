"""Core 3-layer optimization contracts for Phase 4 (`backend/optimization/`).

Defines the unified `OptEvalResult` contract and protocols separating:
  1. `DesignMapping`: parametrization (`x -> gamma_bar`) and exact VJP pullback.
  2. `MultiphysicsEvaluator`: forward physics + discrete IFT adjoint with RAM
     `accepted_state` vs `trial_state` warm-start isolation.
  3. `OptimizerDriver`: mathematical update loop (GCMMA, L-BFGS-B, etc.).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Protocol, Sequence

import numpy as np


@dataclass
class OptEvalResult:
    """Unified evaluation payload returned by any `MultiphysicsEvaluator`.

    Attributes:
      f: Normalized scalar objective value ``J(x) ~ O(1)``.
      g: Normalized inequality constraints ``g_k(x) <= 0`` of shape ``(m,)``.
      df_dx: Exact objective gradient ``dJ/dx`` of shape ``(n,)`` (or None if
        ``need_grad=False``).
      dg_dx: Exact constraint Jacobian ``dg_k/dx`` of shape ``(m, n)`` row-major
        (or None if ``need_grad=False`` or ``m == 0``).
      solver_converged: Mandatory flag indicating whether primal (and adjoint if
        requested) converged cleanly; ``False`` triggers rollback/damping.
      metrics: Diagnostic physical metrics (unscaled objective, pressure drop,
        mean/KS temperature, Péclet leakage ratio, grayness ``M_nd``).
    """

    f: float
    g: np.ndarray
    df_dx: Optional[np.ndarray]
    dg_dx: Optional[np.ndarray]
    solver_converged: bool
    metrics: Dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class ContinuationStage:
    """Single homotopy continuation stage for density topology optimization.

    Attributes:
      beta: Wang-Guest Heaviside sharpness parameter ``beta > 0``.
      alpha_max: Solid Brinkman inverse permeability penalty ``[kg/(m^3*s)]``.
      q_alpha: Borrvall-Petersson RAMP convexity parameter ``q_alpha > 0``.
      max_iters: Maximum outer optimizer iterations in this stage.
      move_limit: Tight box move limit ``Delta_x_max`` in ``(0, 1]`` for GCMMA.
      eta: Heaviside projection threshold in ``(0, 1)`` (default ``0.5``).
    """

    beta: float
    alpha_max: float
    q_alpha: float = 0.1
    max_iters: int = 12
    move_limit: float = 0.1
    eta: float = 0.5


@dataclass
class ContinuationSchedule:
    """Ordered continuation sequence with asymptote reset at every transition."""

    stages: List[ContinuationStage]

    @classmethod
    def default_thermo_fluid(
        cls,
        alpha_max_final: float = 1.0e5,
        iters_per_stage: int = 10,
    ) -> "ContinuationSchedule":
        """Builds a smooth 6-stage ``beta: 1 -> 2 -> 4 -> 8 -> 16 -> 32`` schedule."""
        betas = (1.0, 2.0, 4.0, 8.0, 16.0, 32.0)
        alpha_fracs = (0.05, 0.15, 0.35, 0.65, 0.90, 1.0)
        q_vals = (0.05, 0.08, 0.10, 0.10, 0.10, 0.10)
        moves = (0.12, 0.10, 0.10, 0.08, 0.06, 0.05)
        return cls(
            stages=[
                ContinuationStage(
                    beta=b,
                    alpha_max=alpha_max_final * af,
                    q_alpha=q,
                    max_iters=iters_per_stage,
                    move_limit=mv,
                )
                for b, af, q, mv in zip(betas, alpha_fracs, q_vals, moves)
            ]
        )


@dataclass(frozen=True)
class PecletLeakageReport:
    """Audit report guarding against unphysical creep flow through solid zones."""

    max_solid_vel_ratio: float
    threshold: float = 1e-3

    @property
    def passed(self) -> bool:
        """Returns True if solid-region creep velocity is below threshold."""
        return bool(np.isfinite(self.max_solid_vel_ratio) and self.max_solid_vel_ratio < self.threshold)


@dataclass
class OptimizationHistoryEntry:
    """Single accepted outer iteration record."""

    outer_iter: int
    stage_index: int
    f_norm: float
    f_raw: float
    g_max: float
    m_nd_pct: float
    inner_iters: int
    max_solid_vel_ratio: float
    beta: float
    alpha_max: float


@dataclass
class OptimizationResult:
    """Final output returned by any `OptimizerDriver`."""

    x_opt: np.ndarray
    gamma_bar_opt: np.ndarray
    f_opt: float
    g_opt: np.ndarray
    converged: bool
    outer_iters: int
    total_forward_evals: int
    total_adjoint_evals: int
    history: List[OptimizationHistoryEntry] = field(default_factory=list)
    peclet_report: Optional[PecletLeakageReport] = None


class DesignMapping(Protocol):
    """Layer 1 protocol translating design vector ``x`` to physical fields."""

    @property
    def n_design(self) -> int:
        """Number of raw design variables."""
        ...

    def forward(self, x: np.ndarray) -> np.ndarray:
        """Maps raw design vector ``x`` to physical density ``gamma_bar``."""
        ...

    def pullback(self, v_gamma_bar: np.ndarray) -> np.ndarray:
        """Computes exact VJP ``(d gamma_bar / dx)^T v_gamma_bar``."""
        ...

    def set_continuation(self, beta: float, eta: float = 0.5) -> None:
        """Updates projection sharpness ``beta`` and threshold ``eta``."""
        ...


class MultiphysicsEvaluator(Protocol):
    """Layer 2 protocol evaluating physics + discrete IFT adjoint over ``x``."""

    @property
    def n_design(self) -> int:
        """Number of design variables."""
        ...

    @property
    def n_constraints(self) -> int:
        """Number of inequality constraints ``g_k(x) <= 0``."""
        ...

    def evaluate(self, x: np.ndarray, *, need_grad: bool = True) -> OptEvalResult:
        """Evaluates objective, constraints, and optional exact gradients."""
        ...

    def accept_trial(self) -> None:
        """Commits the latest converged trial state to ``accepted_state``."""
        ...

    def discard_trial(self) -> None:
        """Discards the latest trial state so future runs start from ``accepted_state``."""
        ...

    def apply_continuation_stage(self, stage: ContinuationStage) -> None:
        """Updates physics/mapping continuation parameters for a new stage."""
        ...


class OptimizerDriver(Protocol):
    """Layer 3 protocol implementing mathematical design updates."""

    def optimize(
        self,
        evaluator: MultiphysicsEvaluator,
        x0: np.ndarray,
        xmin: np.ndarray,
        xmax: np.ndarray,
        *,
        schedule: Optional[ContinuationSchedule] = None,
    ) -> OptimizationResult:
        """Runs optimization over ``evaluator`` starting from ``x0``."""
        ...


def compute_grayness_m_nd(gamma_bar: np.ndarray, mask: Optional[np.ndarray] = None) -> float:
    """Computes the Sigmund discrete grayness indicator ``M_nd`` in percent.

    Args:
      gamma_bar: Physical density field in ``[0, 1]``.
      mask: Optional non-design mask (``0=design``); if provided, evaluates
        grayness strictly over design cells.

    Returns:
      ``M_nd`` in ``[0, 100]`` percent (0% = crisp 0/1 design, 100% = all 0.5).
    """
    arr = np.asarray(gamma_bar, dtype=np.float64)
    if mask is not None:
        design = arr[np.asarray(mask, dtype=np.int32) == 0]
        if design.size > 0:
            arr = design
    if arr.size == 0:
        return 0.0
    return float(100.0 * np.mean(4.0 * arr * (1.0 - arr)))
