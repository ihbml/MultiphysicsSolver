"""Phase 4 — Coupled Thermo-Fluid Topology & Shape Optimization (`backend/optimization/`).

Provides:
  - Stage 1: Density Topology Optimization (`SimpHelmholtzMapping`,
    `ThermoFluidBrinkmanEvaluator`, `GcmmaDriver`, `LbfgsBDriver`).
  - Stage 2: CAD / NURBS / FFD Shape Optimization (`NurbsSurfacePatch`,
    `FarinContinuityProjector`, `WendlandRbfMorpher`, `NurbsRbfShapeMapping`,
    `FfdLatticeShapeMapping`, `DifferentiableCadShapeMapping`,
    `ShapeMultiphysicsEvaluator`, `SlsqpDriver`).
  - Stage 3: Global Exploration & Local Hand-Off (`GlobalCandidate`,
    `GlobalOptimizationResult`, `LatinHypercubeMultiStart`,
    `DifferentialEvolutionDriver`, `ParticleSwarmDriver`,
    `HybridGlobalLocalDriver`).
  - Stage 4: Robust Optimization & Body-Fitted Bridge (`RobustThreeFieldEvaluator`,
    `UncertainParameter`, `FosmRobustEvaluator`, `DensityFieldLevelSet`,
    `BodyFittedBridgeResult`, `TopOptBodyFittedBridge`).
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
from backend.optimization.fosm import FosmRobustEvaluator, UncertainParameter
from backend.optimization.global_search import (
    DifferentialEvolutionDriver,
    GlobalCandidate,
    GlobalOptimizationResult,
    HybridGlobalLocalDriver,
    LatinHypercubeMultiStart,
    ParticleSwarmDriver,
)
from backend.optimization.robust_projection import RobustThreeFieldEvaluator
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
from backend.optimization.topopt_to_cad_bridge import (
    BodyFittedBridgeResult,
    DensityFieldLevelSet,
    TopOptBodyFittedBridge,
)
from backend.optimization.topopt_advanced import (
    BrinkmanSstConfig,
    BrinkmanSstResult,
    ConnectivityConfig,
    ConnectivityResult,
    eval_brinkman_sst,
    eval_connectivity,
    verify_brinkman_sst_cs,
    verify_connectivity_cs,
)

__all__ = [
    "BodyFittedBridgeResult",
    "BrinkmanOptConfig",
    "BrinkmanSstConfig",
    "BrinkmanSstResult",
    "ConnectivityConfig",
    "ConnectivityResult",
    "ContinuationSchedule",
    "ContinuationStage",
    "DensityFieldLevelSet",
    "DesignMapping",
    "DifferentialEvolutionDriver",
    "DifferentiableCadShapeMapping",
    "FarinContinuityProjector",
    "FfdLatticeShapeMapping",
    "FosmRobustEvaluator",
    "GcmmaDriver",
    "GlobalCandidate",
    "GlobalOptimizationResult",
    "HybridGlobalLocalDriver",
    "LatinHypercubeMultiStart",
    "LbfgsBDriver",
    "MultiphysicsEvaluator",
    "NurbsRbfShapeMapping",
    "NurbsSurfacePatch",
    "OptEvalResult",
    "OptimizationHistoryEntry",
    "OptimizationResult",
    "OptimizerDriver",
    "ParticleSwarmDriver",
    "PecletLeakageReport",
    "RobustThreeFieldEvaluator",
    "ShapeDesignMapping",
    "ShapeMultiphysicsEvaluator",
    "SimpHelmholtzMapping",
    "SlsqpDriver",
    "SolverOptBrinkmanConfigC",
    "SolverOptHelmholtzConfigC",
    "SolverOptReportC",
    "ThermoFluidBrinkmanEvaluator",
    "TopOptBodyFittedBridge",
    "UncertainParameter",
    "WendlandRbfMorpher",
    "compute_grayness_m_nd",
    "eval_brinkman_sst",
    "eval_connectivity",
    "native_brinkman_eval",
    "native_gcmma_subsolve",
    "native_helmholtz_adjoint",
    "native_helmholtz_forward",
    "native_shape_eval",
    "native_shape_verify_complex_step",
    "native_verify_complex_step",
    "verify_brinkman_sst_cs",
    "verify_connectivity_cs",
]
