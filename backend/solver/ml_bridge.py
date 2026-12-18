"""Python bindings for Phase 5H Zero-Copy C++20 ML-Bridge (ONNX Runtime / AIxeleratorService).

Provides:
  - ``get_ml_runtime_info``: probes ONNX Runtime C-API availability & API version.
  - ``OnnxZeroCopySession``: persistent native C++20 ``OrtSession`` handle with
    true zero-copy FP32 (``CreateTensorWithDataAsOrtValue``) and reusable-workspace
    FP64 inference directly on NumPy/SoA buffers.
  - ``MlWarmStartHook`` (TransolverRANS-style initial field predictor with physical
    boundedness guards).
  - ``MlSurrogateEvaluator`` (GLOBE-style batched design-point surrogate).
  - ``verify_spmd_aixelerator``: RWTH AIxeleratorService SPMD work-group verification.
  - ``verify_ml_poisson_precond``: BATransolver-style AI Poisson preconditioner in FGMRES.
"""

from __future__ import annotations

import ctypes
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Dict, Optional, Tuple, Union

import numpy as np

from backend.solver.native_driver import get_solver_dll


@dataclass(frozen=True)
class MlRuntimeInfo:
    has_ort_header: bool
    ort_dll_loaded: bool
    ort_api_version: int
    cuda_ep_available: bool

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class MlInferReport:
    infer_ms: float
    total_ms: float
    zero_copy_in: bool
    zero_copy_out: bool
    input_bytes: int
    output_bytes: int
    cuda_ep_active: bool
    n_rows: int

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class SpmdAixeleratorReport:
    n_cells_total: int
    n_ranks: int
    workgroups: int
    max_abs_diff_vs_1rank: float
    comm_ms: float
    infer_ms: float
    total_ms: float
    fp32_traffic_bytes: int
    fp64_baseline_bytes: int
    bandwidth_saving_ratio: float
    zero_copy_verified: bool
    ort_api_version: int

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class MlPoissonPrecondReport:
    nx: int
    ny: int
    nz: int
    n_cells: int
    final_rel_res: float
    iters_ai_precond: int
    iters_jacobi_only: int
    ort_infer_total_ms: float
    total_solve_ms: float
    max_sol_err_vs_ref: float
    zero_copy_calls: int

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _c_str(path: Optional[Union[str, Path]]) -> Optional[bytes]:
    if path is None:
        return None
    s = str(path)
    return s.encode("utf-8") if s else None


def _bind_ml_symbols(dll: ctypes.CDLL) -> None:
    if getattr(dll, "_phase5h_ml_bound", False):
        return
    dll.cfd_solver_ml_runtime_info.restype = ctypes.c_int32
    dll.cfd_solver_ml_runtime_info.argtypes = [
        ctypes.c_char_p,
        ctypes.POINTER(ctypes.c_double),
    ]

    dll.cfd_solver_ml_session_create.restype = ctypes.c_int32
    dll.cfd_solver_ml_session_create.argtypes = [
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_void_p),
    ]

    dll.cfd_solver_ml_session_destroy.restype = None
    dll.cfd_solver_ml_session_destroy.argtypes = [ctypes.c_void_p]

    dll.cfd_solver_ml_infer_f32.restype = ctypes.c_int32
    dll.cfd_solver_ml_infer_f32.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_float),
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.POINTER(ctypes.c_float),
        ctypes.c_int64,
        ctypes.POINTER(ctypes.c_double),
    ]

    dll.cfd_solver_ml_infer_f64.restype = ctypes.c_int32
    dll.cfd_solver_ml_infer_f64.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int64,
        ctypes.POINTER(ctypes.c_double),
    ]

    dll.cfd_solver_ml_verify_spmd_aixelerator.restype = ctypes.c_int32
    dll.cfd_solver_ml_verify_spmd_aixelerator.argtypes = [
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
    ]

    dll.cfd_solver_ml_verify_poisson_precond.restype = ctypes.c_int32
    dll.cfd_solver_ml_verify_poisson_precond.argtypes = [
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
    ]
    setattr(dll, "_phase5h_ml_bound", True)


def get_ml_runtime_info(ort_lib_path: Optional[Union[str, Path]] = None) -> MlRuntimeInfo:
    """Probe ONNX Runtime C-API availability and version from the native solver DLL."""
    dll = get_solver_dll(strict_native=True)
    _bind_ml_symbols(dll)
    info = np.zeros(8, dtype=np.float64)
    rc = dll.cfd_solver_ml_runtime_info(
        _c_str(ort_lib_path),
        info.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_ml_runtime_info failed with rc={rc}")
    return MlRuntimeInfo(
        has_ort_header=bool(info[0] > 0.5),
        ort_dll_loaded=bool(info[1] > 0.5),
        ort_api_version=int(round(info[2])),
        cuda_ep_available=bool(info[3] > 0.5),
    )


class OnnxZeroCopySession:
    """Persistent native C++20 ONNX Runtime zero-copy session."""

    def __init__(
        self,
        model_path: Union[str, Path],
        ort_lib_path: Optional[Union[str, Path]] = None,
        intra_threads: int = 1,
        use_cuda: bool = False,
    ) -> None:
        self._dll = get_solver_dll(strict_native=True)
        _bind_ml_symbols(self._dll)
        self._handle = ctypes.c_void_p(0)
        rc = self._dll.cfd_solver_ml_session_create(
            _c_str(Path(model_path).resolve()),
            _c_str(ort_lib_path),
            int(intra_threads),
            1 if use_cuda else 0,
            ctypes.byref(self._handle),
        )
        if rc != 0 or not self._handle.value:
            raise RuntimeError(f"cfd_solver_ml_session_create failed with rc={rc} for {model_path}")

    def close(self) -> None:
        if getattr(self, "_handle", None) and self._handle.value:
            self._dll.cfd_solver_ml_session_destroy(self._handle)
            self._handle = ctypes.c_void_p(0)

    def __enter__(self) -> "OnnxZeroCopySession":
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.close()

    def __del__(self) -> None:
        self.close()

    def infer_f32(
        self,
        inputs: np.ndarray,
        n_out_cols: int,
        out: Optional[np.ndarray] = None,
    ) -> Tuple[np.ndarray, MlInferReport]:
        """Run zero-copy FP32 inference directly on caller input/output NumPy buffers."""
        if not self._handle.value:
            raise RuntimeError("OnnxZeroCopySession is closed")
        x = np.ascontiguousarray(inputs, dtype=np.float32)
        if x.ndim != 2:
            raise ValueError(f"inputs must be 2D [N, F_in], got {x.shape}")
        n_rows, n_in = x.shape
        if out is None:
            y = np.empty((n_rows, int(n_out_cols)), dtype=np.float32)
        else:
            if out.dtype != np.float32 or not out.flags["C_CONTIGUOUS"] or out.shape != (n_rows, int(n_out_cols)):
                raise ValueError(f"out must be contiguous float32 with shape {(n_rows, int(n_out_cols))}")
            y = out

        tel = np.zeros(8, dtype=np.float64)
        rc = self._dll.cfd_solver_ml_infer_f32(
            self._handle,
            x.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            int(n_rows),
            int(n_in),
            y.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            int(n_out_cols),
            tel.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_ml_infer_f32 failed with rc={rc}")
        return y, MlInferReport(
            infer_ms=float(tel[0]),
            total_ms=float(tel[1]),
            zero_copy_in=bool(tel[2] > 0.5),
            zero_copy_out=bool(tel[3] > 0.5),
            input_bytes=int(round(tel[4])),
            output_bytes=int(round(tel[5])),
            cuda_ep_active=bool(tel[6] > 0.5),
            n_rows=int(round(tel[7])),
        )

    def infer_f64(
        self,
        inputs: np.ndarray,
        n_out_cols: int,
        out: Optional[np.ndarray] = None,
    ) -> Tuple[np.ndarray, MlInferReport]:
        """Run FP64 FVM inference via C++ reusable 64-byte aligned FP32 workspaces."""
        if not self._handle.value:
            raise RuntimeError("OnnxZeroCopySession is closed")
        x = np.ascontiguousarray(inputs, dtype=np.float64)
        if x.ndim != 2:
            raise ValueError(f"inputs must be 2D [N, F_in], got {x.shape}")
        n_rows, n_in = x.shape
        y = np.empty((n_rows, int(n_out_cols)), dtype=np.float64) if out is None else out
        if y.dtype != np.float64 or not y.flags["C_CONTIGUOUS"] or y.shape != (n_rows, int(n_out_cols)):
            raise ValueError(f"out must be contiguous float64 with shape {(n_rows, int(n_out_cols))}")

        tel = np.zeros(8, dtype=np.float64)
        rc = self._dll.cfd_solver_ml_infer_f64(
            self._handle,
            x.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            int(n_rows),
            int(n_in),
            y.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            int(n_out_cols),
            tel.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_ml_infer_f64 failed with rc={rc}")
        return y, MlInferReport(
            infer_ms=float(tel[0]),
            total_ms=float(tel[1]),
            zero_copy_in=bool(tel[2] > 0.5),
            zero_copy_out=bool(tel[3] > 0.5),
            input_bytes=int(round(tel[4])),
            output_bytes=int(round(tel[5])),
            cuda_ep_active=bool(tel[6] > 0.5),
            n_rows=int(round(tel[7])),
        )


class MlWarmStartHook:
    """TransolverRANS-style AI initial field predictor with physical sanity clamping."""

    def __init__(
        self,
        session: OnnxZeroCopySession,
        n_out_fields: int = 4,
        u_max_clip: float = 500.0,
        p_abs_clip: float = 1e7,
    ) -> None:
        self.session = session
        self.n_out_fields = int(n_out_fields)
        self.u_max_clip = float(u_max_clip)
        self.p_abs_clip = float(p_abs_clip)

    def predict_initial_fields(
        self, cell_features: np.ndarray
    ) -> Tuple[Dict[str, np.ndarray], MlInferReport]:
        """Predict bounded initial ``U`` (N,3) and ``p`` (N,) fields from cell features."""
        pred, rep = self.session.infer_f64(cell_features, n_out_cols=self.n_out_fields)
        pred = np.nan_to_num(pred, nan=0.0, posinf=0.0, neginf=0.0)
        u = np.clip(pred[:, :3], -self.u_max_clip, self.u_max_clip)
        p = np.clip(pred[:, 3], -self.p_abs_clip, self.p_abs_clip) if self.n_out_fields >= 4 else np.zeros(len(pred))
        fields: Dict[str, np.ndarray] = {"U": u, "p": p}
        if self.n_out_fields >= 6:
            fields["k"] = np.clip(pred[:, 4], 1e-8, 1e4)
            fields["omega"] = np.clip(pred[:, 5], 1e-4, 1e8)
        return fields, rep


class MlSurrogateEvaluator:
    """GLOBE-style zero-copy batched aerodynamic/thermal design surrogate."""

    def __init__(self, session: OnnxZeroCopySession, output_names: Tuple[str, ...]) -> None:
        self.session = session
        self.output_names = tuple(output_names)

    def predict_batch(self, design_params: np.ndarray) -> Tuple[Dict[str, np.ndarray], MlInferReport]:
        pred, rep = self.session.infer_f32(
            np.ascontiguousarray(design_params, dtype=np.float32),
            n_out_cols=len(self.output_names),
        )
        return {name: pred[:, idx] for idx, name in enumerate(self.output_names)}, rep


def verify_spmd_aixelerator(
    model_path: Union[str, Path],
    n_cells_total: int = 8192,
    n_in_cols: int = 6,
    n_out_cols: int = 4,
    n_ranks: int = 4,
    n_workers: int = 2,
    ort_lib_path: Optional[Union[str, Path]] = None,
) -> SpmdAixeleratorReport:
    """Run SPMD AIxeleratorService work-group Gatherv -> Zero-Copy ORT -> Scatterv parity test."""
    dll = get_solver_dll(strict_native=True)
    _bind_ml_symbols(dll)
    tel = np.zeros(12, dtype=np.float64)
    rc = dll.cfd_solver_ml_verify_spmd_aixelerator(
        _c_str(Path(model_path).resolve()),
        _c_str(ort_lib_path),
        int(n_cells_total),
        int(n_in_cols),
        int(n_out_cols),
        int(n_ranks),
        int(n_workers),
        tel.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_ml_verify_spmd_aixelerator failed with rc={rc}")
    return SpmdAixeleratorReport(
        n_cells_total=int(round(tel[9])),
        n_ranks=int(round(tel[10])),
        workgroups=int(round(tel[7])),
        max_abs_diff_vs_1rank=float(tel[0]),
        comm_ms=float(tel[1]),
        infer_ms=float(tel[2]),
        total_ms=float(tel[3]),
        fp32_traffic_bytes=int(round(tel[4])),
        fp64_baseline_bytes=int(round(tel[5])),
        bandwidth_saving_ratio=float(tel[6]),
        zero_copy_verified=bool(tel[8] > 0.5),
        ort_api_version=int(round(tel[11])),
    )


def verify_ml_poisson_precond(
    model_path: Union[str, Path],
    nx: int = 8,
    ny: int = 8,
    nz: int = 8,
    ort_lib_path: Optional[Union[str, Path]] = None,
) -> MlPoissonPrecondReport:
    """Run BATransolver-style AI Poisson Preconditioner verification inside 3D FGMRES."""
    dll = get_solver_dll(strict_native=True)
    _bind_ml_symbols(dll)
    tel = np.zeros(8, dtype=np.float64)
    rc = dll.cfd_solver_ml_verify_poisson_precond(
        _c_str(Path(model_path).resolve()),
        _c_str(ort_lib_path),
        int(nx),
        int(ny),
        int(nz),
        tel.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_ml_verify_poisson_precond failed with rc={rc}")
    return MlPoissonPrecondReport(
        nx=int(nx),
        ny=int(ny),
        nz=int(nz),
        n_cells=int(round(tel[7])),
        final_rel_res=float(tel[0]),
        iters_ai_precond=int(round(tel[1])),
        iters_jacobi_only=int(round(tel[2])),
        ort_infer_total_ms=float(tel[3]),
        total_solve_ms=float(tel[4]),
        max_sol_err_vs_ref=float(tel[5]),
        zero_copy_calls=int(round(tel[6])),
    )
