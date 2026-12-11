"""Phase 4 — Coupled Thermo-Fluid Topology & Shape Optimization (`backend/optimization/`).

Provides:
  - Stage 1: Density Topology Optimization (`SimpHelmholtzMapping`,
    `ThermoFluidBrinkmanEvaluator`, `GcmmaDriver`, `LbfgsBDriver`).
  - Stage 2: CAD / NURBS / FFD Shape Optimization (`NurbsSurfacePatch`,
    `FarinContinuityProjector`, `WendlandRbfMorpher`, `NurbsRbfShapeMapping`,
    `FfdLatticeShapeMapping`, `DifferentiableCadShapeMapping`,
    `ShapeMultiphysicsEvaluator`, `SlsqpDriver`).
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
from backend.optimization.drivers import GcmmaDriver, LbfgsBDriver, SlsqpDriver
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
    native_shape_eval,
    native_shape_verify_complex_step,
    native_verify_complex_step,
)
from backend.optimization.shape_evaluator import ShapeMultiphysicsEvaluator
from backend.optimization.shape_mapping import (
    DifferentiableCadShapeMapping,
    FarinContinuityProjector,
    FfdLatticeShapeMapping,
    NurbsRbfShapeMapping,
    NurbsSurfacePatch,
    ShapeDesignMapping,
    WendlandRbfMorpher,
)

__all__ = [
    "BrinkmanOptConfig",
    "ContinuationSchedule",
    "ContinuationStage",
    "DesignMapping",
    "DifferentiableCadShapeMapping",
    "FarinContinuityProjector",
    "FfdLatticeShapeMapping",
    "GcmmaDriver",
    "LbfgsBDriver",
    "MultiphysicsEvaluator",
    "NurbsRbfShapeMapping",
    "NurbsSurfacePatch",
    "OptEvalResult",
    "OptimizationHistoryEntry",
    "OptimizationResult",
    "OptimizerDriver",
    "PecletLeakageReport",
    "ShapeDesignMapping",
    "ShapeMultiphysicsEvaluator",
    "SimpHelmholtzMapping",
    "SlsqpDriver",
    "SolverOptBrinkmanConfigC",
    "SolverOptHelmholtzConfigC",
    "SolverOptReportC",
    "ThermoFluidBrinkmanEvaluator",
    "WendlandRbfMorpher",
    "compute_grayness_m_nd",
    "native_brinkman_eval",
    "native_gcmma_subsolve",
    "native_helmholtz_adjoint",
    "native_helmholtz_forward",
    "native_shape_eval",
    "native_shape_verify_complex_step",
    "native_verify_complex_step",
]
