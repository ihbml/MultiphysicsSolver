"""Native C++20/OpenMP 4-Quadrant FVM Solver Package."""

from backend.solver.native_driver import (
    NativeFVMSolver,
    NativeSolverConfig,
    PatchBC,
    SolverConfigC,
    SolverCouplingMode,
    SolverLinearMode,
    SolverPatchBcC,
    SolverPatchBcType,
    SolverPreconditionerMode,
    SolverReportC,
    SolverResult,
    SolverThermalBcType,
    get_solver_dll,
)

__all__ = [
    "NativeFVMSolver",
    "NativeSolverConfig",
    "PatchBC",
    "SolverConfigC",
    "SolverCouplingMode",
    "SolverLinearMode",
    "SolverPatchBcC",
    "SolverPatchBcType",
    "SolverPreconditionerMode",
    "SolverReportC",
    "SolverResult",
    "SolverThermalBcType",
    "get_solver_dll",
]
