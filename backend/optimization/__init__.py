"""Phase 4 Stage 1 — Coupled Thermo-Fluid Topology Optimization (`backend/optimization/`).

Provides the 3-layer optimization contract (`DesignMapping`,
`MultiphysicsEvaluator`, `OptimizerDriver`), native C++20/OpenMP Brinkman
forward + discrete IFT adjoint + FVM Helmholtz + Svanberg (2002) GCMMA
bindings, and `LbfgsBDriver`.
"""

from backend.optimization.contracts import (
    ContinuationSchedule,
    ContinuationStage,
    DesignMapping,
    MultiphysicsEvaluator,
    OptEvalResult,
    OptimizationHistoryEntry,
    OptimizationResult,
    OptimizerDriver,
    PecletLeakageReport,
    compute_grayness_m_nd,
)
from backend.optimization.design_mapping import SimpHelmholtzMapping
from backend.optimization.drivers import GcmmaDriver, LbfgsBDriver
from backend.optimization.evaluator import ThermoFluidBrinkmanEvaluator
from backend.optimization.native_opt import (
    BrinkmanOptConfig,
    SolverOptBrinkmanConfigC,
    SolverOptHelmholtzConfigC,
    SolverOptReportC,
    native_brinkman_eval,
    native_gcmma_subsolve,
    native_helmholtz_adjoint,
    native_helmholtz_forward,
    native_verify_complex_step,
)

__all__ = [
    "BrinkmanOptConfig",
    "ContinuationSchedule",
    "ContinuationStage",
    "DesignMapping",
    "GcmmaDriver",
    "LbfgsBDriver",
    "MultiphysicsEvaluator",
    "OptEvalResult",
    "OptimizationHistoryEntry",
    "OptimizationResult",
    "OptimizerDriver",
    "PecletLeakageReport",
    "SimpHelmholtzMapping",
    "SolverOptBrinkmanConfigC",
    "SolverOptHelmholtzConfigC",
    "SolverOptReportC",
    "ThermoFluidBrinkmanEvaluator",
    "compute_grayness_m_nd",
    "native_brinkman_eval",
    "native_gcmma_subsolve",
    "native_helmholtz_adjoint",
    "native_helmholtz_forward",
    "native_verify_complex_step",
]
