"""GLOBE pre-mesh aerodynamic preview and TransolverRANS warm-start adapters.

References:
  - AI_Surrogate_GLOBE_2511.15856v4.pdf (Karras Morton radix-tree Barnes-Hut Green kernel)
  - AI_WarmStart_TransolverRANS_2611.01240v1.pdf (shifted-log turbulence transform, Eq. 2-5)
"""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from typing import Any, Dict, Optional, Sequence, Tuple

import numpy as np

from backend.solver.ml_bridge import MlInferReport, OnnxZeroCopySession
from backend.solver.native_driver import get_solver_dll


@dataclass(frozen=True)
class GlobePreviewResult:
    cp_surf: np.ndarray
    tau_w_surf: np.ndarray
    u_query: np.ndarray
    cp_query: np.ndarray
    tree_build_ms: float
    surf_eval_ms: float
    query_eval_ms: float
    avg_tree_visits: float
    cl_est: float
    cd_p_est: float
    cd_f_est: float
    reynolds_num: float

    def to_dict(self) -> Dict[str, Any]:
        return {
            "cp_surf": self.cp_surf.tolist(),
            "tau_w_surf": self.tau_w_surf.tolist(),
            "u_query": self.u_query.tolist(),
            "cp_query": self.cp_query.tolist(),
            "tree_build_ms": self.tree_build_ms,
            "surf_eval_ms": self.surf_eval_ms,
            "query_eval_ms": self.query_eval_ms,
            "avg_tree_visits": self.avg_tree_visits,
            "cl_est": self.cl_est,
            "cd_p_est": self.cd_p_est,
            "cd_f_est": self.cd_f_est,
            "reynolds_num": self.reynolds_num,
        }


def _bind_globe_symbols(dll: ctypes.CDLL) -> None:
    if getattr(dll, "_phase5i_globe_bound", False):
        return
    d_ptr = ctypes.POINTER(ctypes.c_double)
    i_ptr = ctypes.POINTER(ctypes.c_int32)
    dll.cfd_solver_globe_preview.restype = ctypes.c_int32
    dll.cfd_solver_globe_preview.argtypes = [
        ctypes.c_int64, d_ptr, ctypes.c_int64, i_ptr, d_ptr,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int64, d_ptr, ctypes.c_double,
        d_ptr, d_ptr, d_ptr, d_ptr, d_ptr,
    ]
    setattr(dll, "_phase5i_globe_bound", True)


def preview_cad_aerodynamics(
    vertices: np.ndarray,
    faces: np.ndarray,
    u_inf: Sequence[float] = (10.0, 0.0, 0.0),
    rho: float = 1.225,
    nu: float = 1.5e-5,
    p_inf: float = 101325.0,
    query_points: Optional[np.ndarray] = None,
    theta_mac: float = 0.5,
) -> GlobePreviewResult:
    """Evaluate GLOBE pre-mesh surface Cp, wall shear stress, and off-body query flow."""
    verts = np.ascontiguousarray(vertices, dtype=np.float64)
    if verts.ndim != 2 or verts.shape[1] != 3:
        raise ValueError(f"vertices must have shape (N, 3), got {verts.shape}")
    tris = np.ascontiguousarray(faces, dtype=np.int32)
    if tris.ndim != 2 or tris.shape[1] != 3:
        raise ValueError(f"faces must have shape (F, 3), got {tris.shape}")
    u_arr = np.ascontiguousarray(u_inf, dtype=np.float64).reshape(-1)
    if u_arr.shape != (3,):
        raise ValueError(f"u_inf must have 3 elements, got {u_arr.shape}")

    n_verts, n_faces = int(verts.shape[0]), int(tris.shape[0])
    if query_points is None:
        q_arr, n_query = None, 0
    else:
        q_cand = np.ascontiguousarray(query_points, dtype=np.float64)
        if q_cand.ndim != 2 or q_cand.shape[1] != 3:
            raise ValueError(f"query_points must have shape (M, 3), got {q_cand.shape}")
        n_query = int(q_cand.shape[0])
        q_arr = q_cand if n_query > 0 else None

    cp_surf = np.empty((n_faces,), dtype=np.float64)
    tau_w_surf = np.empty((n_faces, 3), dtype=np.float64)
    u_query = np.empty((n_query, 3), dtype=np.float64)
    cp_query = np.empty((n_query,), dtype=np.float64)
    tel = np.zeros(8, dtype=np.float64)

    dll = get_solver_dll(strict_native=True)
    assert dll is not None
    _bind_globe_symbols(dll)
    d_ptr, i_ptr = ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int32)
    rc = dll.cfd_solver_globe_preview(
        n_verts,
        verts.ctypes.data_as(d_ptr) if n_verts > 0 else None,
        n_faces,
        tris.ctypes.data_as(i_ptr) if n_faces > 0 else None,
        u_arr.ctypes.data_as(d_ptr),
        float(rho), float(nu), float(p_inf),
        n_query,
        q_arr.ctypes.data_as(d_ptr) if q_arr is not None else None,
        float(theta_mac),
        cp_surf.ctypes.data_as(d_ptr) if n_faces > 0 else None,
        tau_w_surf.ctypes.data_as(d_ptr) if n_faces > 0 else None,
        u_query.ctypes.data_as(d_ptr) if n_query > 0 else None,
        cp_query.ctypes.data_as(d_ptr) if n_query > 0 else None,
        tel.ctypes.data_as(d_ptr),
    )
    if rc != 0:
        err = dll.cfd_solver_last_error()
        msg = err.decode("utf-8", errors="replace") if err else f"status={rc}"
        raise RuntimeError(f"cfd_solver_globe_preview failed (status={rc}): {msg}")

    return GlobePreviewResult(
        cp_surf=cp_surf, tau_w_surf=tau_w_surf, u_query=u_query, cp_query=cp_query,
        tree_build_ms=float(tel[0]), surf_eval_ms=float(tel[1]),
        query_eval_ms=float(tel[2]), avg_tree_visits=float(tel[3]),
        cl_est=float(tel[4]), cd_p_est=float(tel[5]),
        cd_f_est=float(tel[6]), reynolds_num=float(tel[7]),
    )


@dataclass(frozen=True)
class ShiftedLogTurbulenceTransform:
    """Invertible shifted-log transform for strictly positive RANS scalars (Eq. 2-5)."""

    chi_0: float = 1e-3
    shift_f: float = 1e-6
    chi_min: float = 1e-8
    clip_range: Tuple[float, float] = (-30.0, 30.0)

    def __post_init__(self) -> None:
        if self.chi_0 <= 0.0 or self.shift_f < 0.0 or self.chi_min <= 0.0:
            raise ValueError("chi_0 and chi_min must be > 0 and shift_f must be >= 0")
        if self.clip_range[0] >= self.clip_range[1]:
            raise ValueError(f"clip_range must satisfy lo < hi, got {self.clip_range}")

    def encode(self, chi: np.ndarray) -> np.ndarray:
        vals = np.nan_to_num(np.asarray(chi, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0)
        return np.log(np.maximum(np.maximum(vals, 0.0) + self.shift_f, 1e-300) / self.chi_0)

    def decode(self, ell: np.ndarray) -> np.ndarray:
        lo, hi = self.clip_range
        vals = np.nan_to_num(np.asarray(ell, dtype=np.float64), nan=0.0, posinf=hi, neginf=lo)
        return np.maximum(self.chi_min, self.chi_0 * np.exp(np.clip(vals, lo, hi)) - self.shift_f)


class FourierOctaveEncoder:
    """Multi-scale sinusoidal coordinate encoder across dyadic octaves."""

    def __init__(self, base_wavelength: float = 1.0, n_octaves: int = 4) -> None:
        if base_wavelength <= 0.0 or n_octaves < 1:
            raise ValueError("base_wavelength must be > 0 and n_octaves must be >= 1")
        self.base_wavelength = float(base_wavelength)
        self.n_octaves = int(n_octaves)

    def encode(self, coords: np.ndarray) -> np.ndarray:
        pts = np.asarray(coords, dtype=np.float64)
        if pts.ndim != 2:
            raise ValueError(f"coords must be 2D [N, D], got {pts.shape}")
        parts = []
        two_pi = 2.0 * np.pi
        for k in range(self.n_octaves):
            phase = (two_pi / (self.base_wavelength / float(2**k))) * pts
            parts.extend((np.sin(phase), np.cos(phase)))
        return np.concatenate(parts, axis=1)


class TransolverWarmStartAdapter:
    """Adapter turning ONNX Transolver outputs into bounded positive RANS initial fields."""

    def __init__(
        self,
        session: OnnxZeroCopySession,
        u_inf: Sequence[float] = (10.0, 0.0, 0.0),
        p_inf: float = 0.0,
        k_transform: Optional[ShiftedLogTurbulenceTransform] = None,
        omega_transform: Optional[ShiftedLogTurbulenceTransform] = None,
        nut_transform: Optional[ShiftedLogTurbulenceTransform] = None,
        fourier_encoder: Optional[FourierOctaveEncoder] = None,
        residual_outputs: bool = True,
        u_max_clip: float = 500.0,
        p_abs_clip: float = 1e7,
    ) -> None:
        self.session = session
        u_arr = np.asarray(u_inf, dtype=np.float64).reshape(-1)
        if u_arr.shape != (3,):
            raise ValueError(f"u_inf must have 3 elements, got {u_arr.shape}")
        self.u_inf = u_arr
        self.p_inf = float(p_inf)
        self.k_transform = k_transform or ShiftedLogTurbulenceTransform(1e-2, 1e-6, 1e-8)
        self.omega_transform = omega_transform or ShiftedLogTurbulenceTransform(10.0, 1e-4, 1e-4)
        self.nut_transform = nut_transform or ShiftedLogTurbulenceTransform(1e-4, 1e-7, 1e-10)
        self.fourier_encoder = fourier_encoder
        self.residual_outputs = bool(residual_outputs)
        self.u_max_clip = float(u_max_clip)
        self.p_abs_clip = float(p_abs_clip)

    def predict_warm_start(
        self,
        cell_centres: np.ndarray,
        wall_distance: np.ndarray,
        extra_features: Optional[np.ndarray] = None,
    ) -> Tuple[Dict[str, np.ndarray], MlInferReport]:
        """Predict bounded ``u0, p0, k0, omega0, nut0`` initial fields from mesh geometry."""
        centres = np.asarray(cell_centres, dtype=np.float64)
        if centres.ndim != 2 or centres.shape[1] != 3:
            raise ValueError(f"cell_centres must have shape (N, 3), got {centres.shape}")
        n_cells = int(centres.shape[0])
        wd = np.asarray(wall_distance, dtype=np.float64).reshape(-1)
        if wd.shape != (n_cells,):
            raise ValueError(f"wall_distance must have shape ({n_cells},), got {wd.shape}")

        feats = [centres, np.maximum(wd, 0.0)[:, None]]
        if self.fourier_encoder is not None:
            feats.append(self.fourier_encoder.encode(centres))
        if extra_features is not None:
            extra = np.asarray(extra_features, dtype=np.float64)
            if extra.ndim != 2 or extra.shape[0] != n_cells:
                raise ValueError(f"extra_features must have shape ({n_cells}, F), got {extra.shape}")
            feats.append(extra)

        x_in = np.ascontiguousarray(np.concatenate(feats, axis=1), dtype=np.float64)
        pred, report = self.session.infer_f64(x_in, n_out_cols=7)
        mean_pred = np.nan_to_num(pred[:, :4], nan=0.0, posinf=0.0, neginf=0.0)
        u0 = self.u_inf[None, :] + mean_pred[:, :3] if self.residual_outputs else mean_pred[:, :3]
        p0 = self.p_inf + mean_pred[:, 3] if self.residual_outputs else mean_pred[:, 3]
        fields = {
            "u0": np.clip(u0, -self.u_max_clip, self.u_max_clip),
            "p0": np.clip(p0, -self.p_abs_clip, self.p_abs_clip),
            "k0": self.k_transform.decode(pred[:, 4]),
            "omega0": self.omega_transform.decode(pred[:, 5]),
            "nut0": self.nut_transform.decode(pred[:, 6]),
        }
        return fields, report
