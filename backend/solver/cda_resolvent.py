"""Continuous Data Assimilation (CDA) & Resolvent/Stability Adjoint bindings."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from typing import Sequence, Tuple

import numpy as np

from backend.solver.native_driver import SolverPatchBcC, get_solver_dll

SENSOR_PROBE_SIZE_BYTES = 56
CDA_TELEMETRY_LEN = 10
STABILITY_RESOLVENT_TELEMETRY_LEN = 12

_I64_P = ctypes.POINTER(ctypes.c_int64)
_I32_P = ctypes.POINTER(ctypes.c_int32)
_DBL_P = ctypes.POINTER(ctypes.c_double)


class SensorProbeC(ctypes.Structure):
    """C-ABI sensor probe struct matching `cfd_solver::cda::SensorProbeC` (56 bytes)."""

    _fields_ = [
        ("x", ctypes.c_double * 3),
        ("obs_val", ctypes.c_double),
        ("radius", ctypes.c_double),
        ("weight", ctypes.c_double),
        ("field_id", ctypes.c_int32),
        ("pad0", ctypes.c_int32),
    ]


@dataclass(frozen=True)
class SensorProbe:
    """Sparse spatial sensor observation for CDA nudging and parameter inversion."""

    x: Tuple[float, float, float]
    obs_val: float
    radius: float = 0.2
    weight: float = 1.0
    field_id: int = 0

    def to_c(self) -> SensorProbeC:
        return SensorProbeC(
            x=(ctypes.c_double * 3)(float(self.x[0]), float(self.x[1]), float(self.x[2])),
            obs_val=float(self.obs_val),
            radius=float(self.radius),
            weight=float(self.weight),
            field_id=int(self.field_id),
            pad0=0,
        )


@dataclass
class CdaInversionReport:
    """Outputs and telemetry from `run_cda_nudging_and_inversion`."""

    phi_nudged: np.ndarray
    phi_inverted: np.ndarray
    grad_init: np.ndarray
    params: np.ndarray
    misfit_initial: float
    misfit_final: float
    misfit_unnudged: float
    max_grad_diff_vs_cs: float
    recovered_inlet_val: float
    recovered_source_val: float
    recovered_diff_val: float
    elapsed_ms: float
    opt_iters: int
    converged: bool


@dataclass
class StabilityResolventReport:
    """Outputs and telemetry from `verify_stability_resolvent_adjoint`."""

    lambda_re: float
    lambda_im: float
    d_sigma_d_theta: float
    d_sigma_d_theta_fd: float
    d_sigma_abs_err: float
    resolvent_gain: float
    d_gain_d_theta: float
    d_gain_d_theta_fd: float
    d_gain_abs_err: float
    biorthog_err: float
    eigen_residual: float
    elapsed_ms: float


def _bind_cda_resolvent(dll: ctypes.CDLL) -> None:
    if getattr(dll, "_cda_resolvent_bound", False):
        return
    dll.cfd_solver_cda_nudging_and_inversion.argtypes = [
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        ctypes.c_int32, ctypes.POINTER(SolverPatchBcC),
        ctypes.c_int32, ctypes.POINTER(SensorProbeC),
        ctypes.c_double, _DBL_P, ctypes.c_int32,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P,
    ]
    dll.cfd_solver_cda_nudging_and_inversion.restype = ctypes.c_int32
    dll.cfd_solver_verify_stability_resolvent.argtypes = [
        ctypes.c_int32, ctypes.c_int32, ctypes.c_int32,
        ctypes.c_double, ctypes.c_double, _DBL_P,
    ]
    dll.cfd_solver_verify_stability_resolvent.restype = ctypes.c_int32
    dll._cda_resolvent_bound = True


def _last_error(dll: ctypes.CDLL) -> str:
    try:
        raw = dll.cfd_solver_last_error()
        return raw.decode("utf-8", errors="replace") if raw else ""
    except Exception:
        return ""


def run_cda_nudging_and_inversion(
    owner: np.ndarray,
    neighbour: np.ndarray,
    cell_centres: np.ndarray,
    cell_volumes: np.ndarray,
    face_centres: np.ndarray,
    face_areas: np.ndarray,
    patches: Sequence[SolverPatchBcC],
    sensors: Sequence[SensorProbe | SensorProbeC],
    mu_da: float = 10.0,
    init_params: Sequence[float] = (0.0, 0.0, 0.1),
    max_opt_iters: int = 40,
) -> CdaInversionReport:
    """Runs Gaussian-RBF sensor nudging and exact discrete-adjoint parameter inversion."""
    dll = get_solver_dll()
    _bind_cda_resolvent(dll)

    own_a = np.ascontiguousarray(owner, dtype=np.int64)
    nbr_a = np.ascontiguousarray(neighbour, dtype=np.int64)
    cc_a = np.ascontiguousarray(cell_centres, dtype=np.float64)
    cv_a = np.ascontiguousarray(cell_volumes, dtype=np.float64)
    fc_a = np.ascontiguousarray(face_centres, dtype=np.float64)
    fa_a = np.ascontiguousarray(face_areas, dtype=np.float64)
    n_cells, n_faces = int(cv_a.shape[0]), int(own_a.shape[0])

    n_patches = len(patches)
    patch_ptr = (SolverPatchBcC * n_patches)(*patches) if n_patches > 0 else ctypes.POINTER(SolverPatchBcC)()
    c_sensors = [s.to_c() if isinstance(s, SensorProbe) else s for s in sensors]
    n_sensors = len(c_sensors)
    sensor_ptr = (SensorProbeC * n_sensors)(*c_sensors) if n_sensors > 0 else ctypes.POINTER(SensorProbeC)()

    init_a = np.ascontiguousarray(init_params, dtype=np.float64)
    if init_a.shape != (3,):
        raise ValueError("init_params must contain exactly 3 floats: (phi_in, src_q, diff_D)")

    phi_nudged = np.zeros(n_cells, dtype=np.float64)
    phi_inverted = np.zeros(n_cells, dtype=np.float64)
    grad_init = np.zeros(3, dtype=np.float64)
    params_out = np.zeros(3, dtype=np.float64)
    tel = np.zeros(CDA_TELEMETRY_LEN, dtype=np.float64)

    rc = dll.cfd_solver_cda_nudging_and_inversion(
        n_cells, n_faces,
        own_a.ctypes.data_as(_I64_P), nbr_a.ctypes.data_as(_I64_P),
        cc_a.ctypes.data_as(_DBL_P), cv_a.ctypes.data_as(_DBL_P),
        fc_a.ctypes.data_as(_DBL_P), fa_a.ctypes.data_as(_DBL_P),
        n_patches, patch_ptr, n_sensors, sensor_ptr,
        float(mu_da), init_a.ctypes.data_as(_DBL_P), int(max_opt_iters),
        phi_nudged.ctypes.data_as(_DBL_P), phi_inverted.ctypes.data_as(_DBL_P),
        grad_init.ctypes.data_as(_DBL_P), params_out.ctypes.data_as(_DBL_P),
        tel.ctypes.data_as(_DBL_P),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_cda_nudging_and_inversion failed (rc={rc}): {_last_error(dll)}")

    return CdaInversionReport(
        phi_nudged=phi_nudged, phi_inverted=phi_inverted,
        grad_init=grad_init, params=params_out,
        misfit_initial=float(tel[0]), misfit_final=float(tel[1]),
        misfit_unnudged=float(tel[2]), max_grad_diff_vs_cs=float(tel[3]),
        recovered_inlet_val=float(tel[4]), recovered_source_val=float(tel[5]),
        recovered_diff_val=float(tel[6]), elapsed_ms=float(tel[7]),
        opt_iters=int(round(float(tel[8]))), converged=bool(round(float(tel[9])) != 0),
    )


def verify_stability_resolvent_adjoint(
    nx: int = 4, ny: int = 4, nz: int = 4,
    theta_damp: float = 0.35, omega_target: float = 2.0,
) -> StabilityResolventReport:
    """Runs Shift-Invert Arnoldi stability & Resolvent adjoint verification (arXiv:2605.04884)."""
    dll = get_solver_dll()
    _bind_cda_resolvent(dll)
    tel = np.zeros(STABILITY_RESOLVENT_TELEMETRY_LEN, dtype=np.float64)
    rc = dll.cfd_solver_verify_stability_resolvent(
        int(nx), int(ny), int(nz), float(theta_damp), float(omega_target),
        tel.ctypes.data_as(_DBL_P),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_verify_stability_resolvent failed (rc={rc}): {_last_error(dll)}")
    return StabilityResolventReport(
        lambda_re=float(tel[0]), lambda_im=float(tel[1]),
        d_sigma_d_theta=float(tel[2]), d_sigma_d_theta_fd=float(tel[3]),
        d_sigma_abs_err=float(tel[4]), resolvent_gain=float(tel[5]),
        d_gain_d_theta=float(tel[6]), d_gain_d_theta_fd=float(tel[7]),
        d_gain_abs_err=float(tel[8]), biorthog_err=float(tel[9]),
        eigen_residual=float(tel[10]), elapsed_ms=float(tel[11]),
    )
