"""Phase 3G / Cluster C specialty multiphysics solver bindings.

Provides Python ctypes wrappers for:
  - Battery 2-RC Thevenin ECM + 4-stage Hatchard-Spotnitz thermal runaway.
  - Ni et al. (2007) 4-step current-conservative MHD electric potential.
  - Porous PICA TPS 3-component Arrhenius pyrolysis & transpiration ablation.
  - Hybrid OPMIS SPH-FVM Wendland-C2 MLS transfer & ghost-wall completion.
"""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
from typing import Any, Dict, Optional

import numpy as np

from backend.solver.native_driver import SolverReportC, get_solver_dll

BATTERY_MHD_CONFIG_SIZE_BYTES = 112
_I64_P = ctypes.POINTER(ctypes.c_int64)
_I32_P = ctypes.POINTER(ctypes.c_int32)
_DBL_P = ctypes.POINTER(ctypes.c_double)


class ClusterCMode(IntEnum):
    """Cluster C specialty multiphysics mode selector."""

    BATTERY_ECM_ABUSE = 0
    MHD_4STEP = 1
    TPS_PICA = 2
    OPMIS_SPH = 3


class SolverBatteryMhdConfigC(ctypes.Structure):
    """C-ABI configuration struct matching `abi/cfd_abi.toml` (112 bytes)."""

    _fields_ = [
        ("module_mode", ctypes.c_int32),
        ("substeps", ctypes.c_int32),
        ("max_linear_iters", ctypes.c_int32),
        ("dim", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("current_a", ctypes.c_double),
        ("capacity_ah", ctypes.c_double),
        ("rho_cp", ctypes.c_double),
        ("h_coolant", ctypes.c_double),
        ("t_coolant", ctypes.c_double),
        ("sigma_elec", ctypes.c_double),
        ("q_aero_cold", ctypes.c_double),
        ("p_stag_pa", ctypes.c_double),
        ("sph_support_h", ctypes.c_double),
        ("tol_rel", ctypes.c_double),
        ("pad0", ctypes.c_double),
    ]


@dataclass
class ClusterCConfig:
    """High-level configuration for Phase 3G / Cluster C specialty solvers."""

    module_mode: ClusterCMode = ClusterCMode.BATTERY_ECM_ABUSE
    substeps: int = 1
    max_linear_iters: int = 2000
    dim: int = 3
    dt: float = 0.1
    current_a: float = 10.0
    capacity_ah: float = 5.0
    rho_cp: float = 2.5e6
    h_coolant: float = 12.0
    t_coolant: float = 298.15
    sigma_elec: float = 1.0e6
    q_aero_cold: float = 3.2e6
    p_stag_pa: float = 85000.0
    sph_support_h: float = 0.25
    tol_rel: float = 1e-13

    def to_c(self) -> SolverBatteryMhdConfigC:
        """Converts this configuration into its 112-byte C-ABI struct."""
        return SolverBatteryMhdConfigC(
            module_mode=int(self.module_mode),
            substeps=int(self.substeps),
            max_linear_iters=int(self.max_linear_iters),
            dim=int(self.dim),
            dt=float(self.dt),
            current_a=float(self.current_a),
            capacity_ah=float(self.capacity_ah),
            rho_cp=float(self.rho_cp),
            h_coolant=float(self.h_coolant),
            t_coolant=float(self.t_coolant),
            sigma_elec=float(self.sigma_elec),
            q_aero_cold=float(self.q_aero_cold),
            p_stag_pa=float(self.p_stag_pa),
            sph_support_h=float(self.sph_support_h),
            tol_rel=float(self.tol_rel),
            pad0=0.0,
        )


def _bind_cluster_c(dll: ctypes.CDLL) -> None:
    """Binds Phase 3G / Cluster C native C-ABI symbols once per DLL handle."""
    if getattr(dll, "_phase3g_cluster_c_bound", False):
        return
    cfg_p = ctypes.POINTER(SolverBatteryMhdConfigC)
    rep_p = ctypes.POINTER(SolverReportC)

    dll.cfd_solver_step_battery_thermal_runaway.argtypes = [
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        cfg_p, _DBL_P, rep_p,
    ]
    dll.cfd_solver_step_battery_thermal_runaway.restype = ctypes.c_int32

    dll.cfd_solver_step_mhd_electric_potential.argtypes = [
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        _DBL_P, _DBL_P, _DBL_P, _I32_P, _DBL_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        cfg_p, rep_p,
    ]
    dll.cfd_solver_step_mhd_electric_potential.restype = ctypes.c_int32

    dll.cfd_solver_step_tps_pica_ablation.argtypes = [
        ctypes.c_int64, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, cfg_p, _DBL_P,
    ]
    dll.cfd_solver_step_tps_pica_ablation.restype = ctypes.c_int32

    dll.cfd_solver_eval_opmis_sph_mls.argtypes = [
        ctypes.c_int32, _DBL_P, _DBL_P, _DBL_P, ctypes.c_int32,
        ctypes.c_int32, _DBL_P, _I32_P, cfg_p, _DBL_P, _DBL_P, _I32_P,
    ]
    dll.cfd_solver_eval_opmis_sph_mls.restype = ctypes.c_int32
    dll._phase3g_cluster_c_bound = True


def _opt_dbl(arr: Optional[np.ndarray]) -> Any:
    return arr.ctypes.data_as(_DBL_P) if arr is not None else ctypes.cast(0, _DBL_P)


def _opt_i32(arr: Optional[np.ndarray]) -> Any:
    return arr.ctypes.data_as(_I32_P) if arr is not None else ctypes.cast(0, _I32_P)


class ClusterCSolver:
    """High-level wrapper for Phase 3G / Cluster C multiphysics solvers."""

    def __init__(self) -> None:
        self._dll = get_solver_dll(strict_native=True)
        _bind_cluster_c(self._dll)

    def step_battery_thermal_runaway(
        self,
        owner: np.ndarray,
        neighbour: np.ndarray,
        cell_centres: np.ndarray,
        cell_volumes: np.ndarray,
        face_centres: np.ndarray,
        face_areas: np.ndarray,
        t_init: np.ndarray,
        soc_init: np.ndarray,
        v1_init: np.ndarray,
        v2_init: np.ndarray,
        c_sei_init: np.ndarray,
        c_ne_init: np.ndarray,
        alpha_pe_init: np.ndarray,
        c_e_init: np.ndarray,
        t_sei_init: np.ndarray,
        config: ClusterCConfig,
    ) -> Dict[str, Any]:
        """Advances coupled 2-RC ECM, 4-stage Hatchard-Spotnitz abuse, and FVM heat.

        Args:
            owner: Face owner indices `(n_faces,)`.
            neighbour: Face neighbour indices `(n_faces,)` (`-1` on boundaries).
            cell_centres: Cell centroids `(n_cells, 3)`.
            cell_volumes: Cell volumes in m^3 `(n_cells,)`.
            face_centres: Face centroids `(n_faces, 3)`.
            face_areas: Face area vectors `(n_faces, 3)`.
            t_init: Initial temperatures in K `(n_cells,)`.
            soc_init: Initial states of charge `(n_cells,)`.
            v1_init: Fast RC voltages in V `(n_cells,)`.
            v2_init: Slow RC voltages in V `(n_cells,)`.
            c_sei_init: SEI reactant fractions `(n_cells,)`.
            c_ne_init: Anode intercalated Li fractions `(n_cells,)`.
            alpha_pe_init: Cathode conversion fractions `(n_cells,)`.
            c_e_init: Electrolyte concentrations `(n_cells,)`.
            t_sei_init: Dimensionless SEI tunneling thicknesses `(n_cells,)`.
            config: Cluster C solver configuration.

        Returns:
            Dictionary of updated state arrays, `telemetry`, and `report`.

        Raises:
            RuntimeError: If the native call returns a non-zero status code.
        """
        own = np.ascontiguousarray(owner, dtype=np.int64)
        nei = np.ascontiguousarray(neighbour, dtype=np.int64)
        cc = np.ascontiguousarray(cell_centres, dtype=np.float64)
        cv = np.ascontiguousarray(cell_volumes, dtype=np.float64)
        fc = np.ascontiguousarray(face_centres, dtype=np.float64)
        fa = np.ascontiguousarray(face_areas, dtype=np.float64)
        nc, nf = int(cv.shape[0]), int(own.shape[0])

        t_a = np.ascontiguousarray(t_init, dtype=np.float64).reshape(nc).copy()
        soc_a = np.ascontiguousarray(soc_init, dtype=np.float64).reshape(nc).copy()
        v1_a = np.ascontiguousarray(v1_init, dtype=np.float64).reshape(nc).copy()
        v2_a = np.ascontiguousarray(v2_init, dtype=np.float64).reshape(nc).copy()
        csei_a = np.ascontiguousarray(c_sei_init, dtype=np.float64).reshape(nc).copy()
        cne_a = np.ascontiguousarray(c_ne_init, dtype=np.float64).reshape(nc).copy()
        ape_a = np.ascontiguousarray(alpha_pe_init, dtype=np.float64).reshape(nc).copy()
        ce_a = np.ascontiguousarray(c_e_init, dtype=np.float64).reshape(nc).copy()
        tsei_a = np.ascontiguousarray(t_sei_init, dtype=np.float64).reshape(nc).copy()
        tel = np.zeros(6, dtype=np.float64)
        rep = SolverReportC()
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_step_battery_thermal_runaway(
            nc, nf, own.ctypes.data_as(_I64_P), nei.ctypes.data_as(_I64_P),
            cc.ctypes.data_as(_DBL_P), cv.ctypes.data_as(_DBL_P),
            fc.ctypes.data_as(_DBL_P), fa.ctypes.data_as(_DBL_P),
            t_a.ctypes.data_as(_DBL_P), soc_a.ctypes.data_as(_DBL_P),
            v1_a.ctypes.data_as(_DBL_P), v2_a.ctypes.data_as(_DBL_P),
            csei_a.ctypes.data_as(_DBL_P), cne_a.ctypes.data_as(_DBL_P),
            ape_a.ctypes.data_as(_DBL_P), ce_a.ctypes.data_as(_DBL_P),
            tsei_a.ctypes.data_as(_DBL_P), ctypes.byref(c_cfg),
            tel.ctypes.data_as(_DBL_P), ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_step_battery_thermal_runaway failed with rc={rc}")
        return {
            "t": t_a, "soc": soc_a, "v1": v1_a, "v2": v2_a,
            "c_sei": csei_a, "c_ne": cne_a, "alpha_pe": ape_a, "c_e": ce_a, "t_sei": tsei_a,
            "telemetry": {
                "v_term": float(tel[0]), "v_ocv": float(tel[1]), "q_irr_w": float(tel[2]),
                "q_rev_w": float(tel[3]), "q_abuse_w": float(tel[4]), "t_max_k": float(tel[5]),
            },
            "report": rep,
        }

    def step_mhd_electric_potential(
        self,
        owner: np.ndarray,
        neighbour: np.ndarray,
        cell_centres: np.ndarray,
        cell_volumes: np.ndarray,
        face_centres: np.ndarray,
        face_areas: np.ndarray,
        u_cell: np.ndarray,
        b_cell: np.ndarray,
        config: ClusterCConfig,
        *,
        sigma_cell: Optional[np.ndarray] = None,
        bc_type_face: Optional[np.ndarray] = None,
        bc_val_face: Optional[np.ndarray] = None,
        phi_init: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        """Executes Ni et al. (2007) 4-step current-conservative MHD projection.

        Args:
            owner: Face owner indices `(n_faces,)`.
            neighbour: Face neighbour indices `(n_faces,)`.
            cell_centres: Cell centroids `(n_cells, 3)`.
            cell_volumes: Cell volumes in m^3 `(n_cells,)`.
            face_centres: Face centroids `(n_faces, 3)`.
            face_areas: Face area vectors `(n_faces, 3)`.
            u_cell: Cell velocity vectors in m/s `(n_cells, 3)`.
            b_cell: Magnetic flux density vectors in T `(n_cells, 3)`.
            config: Cluster C solver configuration.
            sigma_cell: Optional electrical conductivities in S/m `(n_cells,)`.
            bc_type_face: Optional per-face BC types (`0`=insulating, `1`=Dirichlet).
            bc_val_face: Optional per-face Dirichlet potentials in V.
            phi_init: Optional initial electric potential guess in V `(n_cells,)`.

        Returns:
            Dictionary with `phi`, `face_j`, `j_cell`, `lorentz`, `joule`, and `report`.

        Raises:
            RuntimeError: If the native call returns a non-zero status code.
        """
        own = np.ascontiguousarray(owner, dtype=np.int64)
        nei = np.ascontiguousarray(neighbour, dtype=np.int64)
        cc = np.ascontiguousarray(cell_centres, dtype=np.float64)
        cv = np.ascontiguousarray(cell_volumes, dtype=np.float64)
        fc = np.ascontiguousarray(face_centres, dtype=np.float64)
        fa = np.ascontiguousarray(face_areas, dtype=np.float64)
        nc, nf = int(cv.shape[0]), int(own.shape[0])

        u_a = np.ascontiguousarray(u_cell, dtype=np.float64).reshape(nc, 3)
        b_a = np.ascontiguousarray(b_cell, dtype=np.float64).reshape(nc, 3)
        sig_a = np.ascontiguousarray(sigma_cell, dtype=np.float64).reshape(nc) if sigma_cell is not None else None
        bct_a = np.ascontiguousarray(bc_type_face, dtype=np.int32).reshape(nf) if bc_type_face is not None else None
        bcv_a = np.ascontiguousarray(bc_val_face, dtype=np.float64).reshape(nf) if bc_val_face is not None else None
        phi_a = (
            np.ascontiguousarray(phi_init, dtype=np.float64).reshape(nc).copy()
            if phi_init is not None else np.zeros(nc, dtype=np.float64)
        )
        face_j = np.zeros(nf, dtype=np.float64)
        j_cell = np.zeros((nc, 3), dtype=np.float64)
        lorentz = np.zeros((nc, 3), dtype=np.float64)
        joule = np.zeros(nc, dtype=np.float64)
        rep = SolverReportC()
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_step_mhd_electric_potential(
            nc, nf, own.ctypes.data_as(_I64_P), nei.ctypes.data_as(_I64_P),
            cc.ctypes.data_as(_DBL_P), cv.ctypes.data_as(_DBL_P),
            fc.ctypes.data_as(_DBL_P), fa.ctypes.data_as(_DBL_P),
            u_a.ctypes.data_as(_DBL_P), b_a.ctypes.data_as(_DBL_P),
            _opt_dbl(sig_a), _opt_i32(bct_a), _opt_dbl(bcv_a),
            phi_a.ctypes.data_as(_DBL_P), face_j.ctypes.data_as(_DBL_P),
            j_cell.ctypes.data_as(_DBL_P), lorentz.ctypes.data_as(_DBL_P),
            joule.ctypes.data_as(_DBL_P), ctypes.byref(c_cfg), ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_step_mhd_electric_potential failed with rc={rc}")
        return {
            "phi": phi_a, "face_j": face_j, "j_cell": j_cell,
            "lorentz": lorentz, "joule": joule, "report": rep,
        }

    def step_tps_pica_ablation(
        self,
        y_nodes: np.ndarray,
        t_init: np.ndarray,
        rho_k_init: np.ndarray,
        config: ClusterCConfig,
    ) -> Dict[str, Any]:
        """Advances 1D porous PICA TPS 3-component pyrolysis and ALE ablation.

        Args:
            y_nodes: In-depth ALE node positions in m `(n_cells + 1,)`.
            t_init: Initial in-depth temperatures in K `(n_cells,)`.
            rho_k_init: 3-component resin/char densities `(n_cells, 3)`.
            config: Cluster C solver configuration.

        Returns:
            Dictionary with `y_nodes`, `t`, `rho_k`, `beta_char`, `mdot_pyro`, `telemetry`.

        Raises:
            RuntimeError: If the native call returns a non-zero status code.
        """
        y_a = np.ascontiguousarray(y_nodes, dtype=np.float64).copy()
        nc = int(y_a.shape[0]) - 1
        t_a = np.ascontiguousarray(t_init, dtype=np.float64).reshape(nc).copy()
        rk_a = np.ascontiguousarray(rho_k_init, dtype=np.float64).reshape(nc, 3).copy()
        beta = np.zeros(nc, dtype=np.float64)
        mdot = np.zeros(nc, dtype=np.float64)
        tel = np.zeros(6, dtype=np.float64)
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_step_tps_pica_ablation(
            nc, y_a.ctypes.data_as(_DBL_P), t_a.ctypes.data_as(_DBL_P),
            rk_a.ctypes.data_as(_DBL_P), beta.ctypes.data_as(_DBL_P),
            mdot.ctypes.data_as(_DBL_P), ctypes.byref(c_cfg), tel.ctypes.data_as(_DBL_P),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_step_tps_pica_ablation failed with rc={rc}")
        return {
            "y_nodes": y_a, "t": t_a, "rho_k": rk_a, "beta_char": beta, "mdot_pyro": mdot,
            "telemetry": {
                "t_wall_k": float(tel[0]), "v_rec_m_s": float(tel[1]),
                "mdot_pyro_surf": float(tel[2]), "mdot_char": float(tel[3]),
                "psi_blow": float(tel[4]), "q_rerad": float(tel[5]),
            },
        }

    def eval_opmis_sph_mls(
        self,
        src_pos: np.ndarray,
        src_vol: np.ndarray,
        src_fields: np.ndarray,
        tgt_pos: np.ndarray,
        tgt_anchor_idx: np.ndarray,
        config: ClusterCConfig,
    ) -> Dict[str, np.ndarray]:
        """Evaluates Wendland-C2 MLS affine-exact transfer and ghost-wall completion.

        Args:
            src_pos: Source particle coordinates `(n_src, 3)`.
            src_vol: Source particle volumes `(n_src,)`.
            src_fields: Source field matrix `(n_src, n_fields)`.
            tgt_pos: Target evaluation coordinates `(n_tgt, 3)`.
            tgt_anchor_idx: Anchor index in `[0, n_src)` per target `(n_tgt,)`.
            config: Cluster C solver configuration (`dim`, `sph_support_h`).

        Returns:
            Dictionary with `tgt_fields`, `ghost_area`, and `full_rank`.

        Raises:
            RuntimeError: If the native call returns a non-zero status code.
        """
        sp = np.ascontiguousarray(src_pos, dtype=np.float64).reshape(-1, 3)
        n_src = int(sp.shape[0])
        sv = np.ascontiguousarray(src_vol, dtype=np.float64).reshape(n_src)
        sf = np.ascontiguousarray(src_fields, dtype=np.float64)
        if sf.ndim == 1:
            sf = sf.reshape(n_src, 1)
        n_fields = int(sf.shape[1])
        tp = np.ascontiguousarray(tgt_pos, dtype=np.float64).reshape(-1, 3)
        n_tgt = int(tp.shape[0])
        anc = np.ascontiguousarray(tgt_anchor_idx, dtype=np.int32).reshape(n_tgt)

        tgt_fields = np.zeros((n_tgt, n_fields), dtype=np.float64)
        ghost_area = np.zeros((n_tgt, 3), dtype=np.float64)
        full_rank = np.zeros(n_tgt, dtype=np.int32)
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_eval_opmis_sph_mls(
            n_src, sp.ctypes.data_as(_DBL_P), sv.ctypes.data_as(_DBL_P),
            sf.ctypes.data_as(_DBL_P), n_fields, n_tgt, tp.ctypes.data_as(_DBL_P),
            anc.ctypes.data_as(_I32_P), ctypes.byref(c_cfg),
            tgt_fields.ctypes.data_as(_DBL_P), ghost_area.ctypes.data_as(_DBL_P),
            full_rank.ctypes.data_as(_I32_P),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_eval_opmis_sph_mls failed with rc={rc}")
        return {"tgt_fields": tgt_fields, "ghost_area": ghost_area, "full_rank": full_rank}
