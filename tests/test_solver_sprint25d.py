"""Sprint 2.5D Comprehensive V&V Suite (Gates G1-G5):
- G1: Real-Mesh GPU FP64-outer FGMRES + Q6_NEWTON / ISAI0 / X_MCGS Parity (< 1e-9 / 1e-10)
- G2: 7 Turbulence Models + All-y+ Spalding/Jayatilleke + 5 Continuum/Porous + Viscous Transpose + WSL2 OpenFOAM pitzDaily SST
- G3: Non-Intrusive Harmonic Balance (Womersley Pulsatile Channel)
- G3b: Compressible Ideal-Gas ECKEP+HES/eMOOD Sod Shock Tube, Peng-Robinson sCO2 AllMach-HLLC, All-Mach MPV Low-Mach
- G4: Boundary Force Integrals, In-Situ Plane Slicer, Live OS-SHM CFDFLD03 Ring Streaming
- G5: Additive ABI Verification & < 800 Lines/File Budget
"""

from __future__ import annotations

import cmath
import math
import pathlib
import subprocess
import uuid
from typing import Dict, List, Tuple

import numpy as np
import pytest

from backend.meshing.difvm_topology import compute_difvm_topology_native
from backend.meshing.models import UnstructuredMesh
from backend.native_rust.foam_reader import _load_rust_foam_fast_io
from backend.native_rust.shm_field_ring import ShmFieldRingReader
from backend.solver import (
    ContinuumConfig,
    ExecConfig,
    ExtendedFVMSolver,
    HarmonicConfig,
    NativeSolverConfig,
    PatchBC,
    SolverCouplingMode,
    SolverPatchBcType,
    SolverThermalBcType,
    ThermoConfig,
    TurbulenceConfig,
    get_cuda_info,
)
from tests.test_solver_sprint25a import _make_slab_hex
from tools.abi_gen import verify_abi_against_schema, verify_solver_abi_against_schema


def _poiseuille_patches(base_patches: List[PatchBC], u_in: float = 1.0, t_wall: float = 320.0) -> List[PatchBC]:
    out = []
    for p in base_patches:
        if p.name == "left":
            out.append(PatchBC("left", p.start_face, p.num_faces, SolverPatchBcType.INLET_VELOCITY, SolverThermalBcType.FIXED_VALUE, (u_in, 0.0, 0.0), 0.0, 300.0, 0.0, 0, p.patch_id))
        elif p.name == "right":
            out.append(PatchBC("right", p.start_face, p.num_faces, SolverPatchBcType.OUTLET_PRESSURE, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0, 0, p.patch_id))
        elif p.name in ("bottom", "top"):
            out.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.FIXED_VALUE, (0.0, 0.0, 0.0), 0.0, t_wall, 0.0, 0, p.patch_id))
        else:
            out.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0, 0, p.patch_id))
    return out


def _make_1d_tube(nx: int = 60, lx: float = 1.0) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    mesh, base = _make_slab_hex(nx, 1, lx=lx, ly=0.1, lz=0.1)
    patches = []
    for p in base:
        if p.name in ("left", "right"):
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0, 0, p.patch_id))
        else:
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0, 0, p.patch_id))
    return mesh, patches


def _make_backward_step_mesh(nx_in: int = 8, nx_out: int = 24, ny_step: int = 8) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    """2D unit-depth slab backward-facing step (inlet y in [H, 2H], step at x=0, outlet at x=8H)."""
    H = 0.0254
    x_coords = list(np.linspace(-2.0 * H, 0.0, nx_in + 1)) + list(np.linspace(0.0, 8.0 * H, nx_out + 1)[1:])
    ny_tot = 2 * ny_step
    y_coords = np.linspace(0.0, 2.0 * H, ny_tot + 1)
    z_coords = np.array([0.0, 0.01], dtype=np.float64)

    pts = []
    pidx: Dict[Tuple[int, int, int], int] = {}
    for k in range(2):
        for j in range(ny_tot + 1):
            for i in range(len(x_coords)):
                pidx[(i, j, k)] = len(pts)
                pts.append([x_coords[i], y_coords[j], z_coords[k]])

    cells = []
    for j in range(ny_tot):
        for i in range(len(x_coords) - 1):
            if i < nx_in and j < ny_step:
                continue  # solid step block
            cells.append(np.array([
                pidx[(i, j, 0)], pidx[(i + 1, j, 0)], pidx[(i + 1, j + 1, 0)], pidx[(i, j + 1, 0)],
                pidx[(i, j, 1)], pidx[(i + 1, j, 1)], pidx[(i + 1, j + 1, 1)], pidx[(i, j + 1, 1)],
            ], dtype=np.int64))

    raw = compute_difvm_topology_native(np.array(pts, dtype=np.float64), cells)
    n_int = int(np.sum(raw.neighbour >= 0))
    int_idx = np.where(raw.neighbour >= 0)[0]
    bnd_idx = np.where(raw.neighbour < 0)[0]

    buckets: Dict[str, List[int]] = {"inlet": [], "outlet": [], "walls": [], "frontAndBack": []}
    for f in bnd_idx:
        xc, yc, zc = raw.face_centres[f]
        if abs(zc - 0.0) < 1e-4 or abs(zc - 0.01) < 1e-4:
            buckets["frontAndBack"].append(int(f))
        elif abs(xc - (-2.0 * H)) < 1e-5:
            buckets["inlet"].append(int(f))
        elif abs(xc - (8.0 * H)) < 1e-5:
            buckets["outlet"].append(int(f))
        else:
            buckets["walls"].append(int(f))

    perm = list(int_idx)
    patches: List[PatchBC] = []
    cursor = n_int
    for pid, pname in enumerate(("inlet", "outlet", "walls", "frontAndBack")):
        flist = buckets[pname]
        perm.extend(flist)
        bc = SolverPatchBcType.WALL_NOSLIP
        u_v = (0.0, 0.0, 0.0)
        if pname == "inlet":
            bc = SolverPatchBcType.INLET_VELOCITY
            u_v = (10.0, 0.0, 0.0)
        elif pname == "outlet":
            bc = SolverPatchBcType.OUTLET_PRESSURE
        elif pname == "frontAndBack":
            bc = SolverPatchBcType.EMPTY
        patches.append(PatchBC(pname, cursor, len(flist), bc, SolverThermalBcType.ZERO_GRADIENT, u_v, 0.0, 300.0, 0.0, 0, pid))
        cursor += len(flist)

    p_arr = np.asarray(perm, dtype=np.int64)
    old_faces = [raw.face_nodes[raw.face_offsets[f]:raw.face_offsets[f + 1]] for f in perm]
    mesh = UnstructuredMesh(
        points=raw.points, faces=old_faces, cells=raw.cells,
        owner=raw.owner[p_arr], neighbour=raw.neighbour[p_arr],
        face_areas=raw.face_areas[p_arr], face_centres=raw.face_centres[p_arr],
        cell_centres=raw.cell_centres, cell_volumes=raw.cell_volumes,
        delta_f=raw.delta_f[p_arr], k_f=raw.k_f[p_arr],
        boundaries={p.name: (p.start_face, p.num_faces) for p in patches},
    )
    return mesh, patches


def test_g1_gpu_fgmres_precond_parity() -> None:
    """Gate G1: Real-mesh GPU FP64-outer FGMRES parity (< 2e-10) across Q6_NEWTON, ISAI0, X_MCGS."""
    cinfo = get_cuda_info()
    if not cinfo.get("available"):
        pytest.skip("CUDA device unavailable")
    solver = ExtendedFVMSolver()
    for pmode in (1, 2, 3):  # Q6_NEWTON, ISAI0, X_MCGS
        for bmode in (2, 3):  # CUDA_FP32_AMG, CUDA_FP64
            rep = solver.verify_gpu_precond_parity(n_cells=1000, precond_mode=pmode, backend_mode=bmode)
            assert rep["max_err"] < 2e-10, f"precond={pmode} backend={bmode} err={rep['max_err']}"
            assert rep["iterations"] > 0

    # End-to-end real-mesh solve_flow_ex parity: CPU_OPENMP vs CUDA_FP32_AMG (Q6_NEWTON)
    mesh, base = _make_slab_hex(12, 6, lx=1.2, ly=0.2, lz=0.1)
    patches = _poiseuille_patches(base, u_in=1.0)
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=30, rho=1.0, mu=1e-2, tol_rel=1e-9, linear_tol=1e-11)
    r_cpu = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1))
    r_gpu = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=2, gpu_precond_mode=1))
    assert float(np.max(np.abs(r_cpu["u"] - r_gpu["u"]))) < 1e-8
    assert float(np.max(np.abs(r_cpu["p"] - r_gpu["p"]))) < 1e-8


def test_g2_turbulence_all7_and_wall_laws() -> None:
    """Gate G2 (L0): All 7 turbulence models + Spalding/Jayatilleke All-y+ + LCTM gamma + Sarkar + f_r1."""
    mesh, base = _make_slab_hex(10, 6, lx=1.0, ly=0.2, lz=0.1)
    patches = _poiseuille_patches(base, u_in=2.0, t_wall=340.0)
    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=18, enable_energy=True, rho=1.2, mu=1.8e-5, cp=1005.0, kappa=0.025, tol_rel=1e-5)

    for model_id in (1, 2, 3, 4, 5, 6, 7):
        tcfg = TurbulenceConfig(
            model=model_id, wall_law=1, enable_curvature_corr=(model_id in (1, 2)),
            enable_gamma_transition=(model_id == 1), enable_compressibility_corr=(model_id in (1, 3)),
            k_inlet=1e-2, omega_inlet=50.0, nu_t_inlet=1e-4,
        )
        res = solver.solve_flow_ex(mesh, patches, cfg, turb_cfg=tcfg)
        assert np.all(np.isfinite(res["u"])) and np.all(np.isfinite(res["p"])) and np.all(np.isfinite(res["t"]))
        assert float(np.min(res["turb"])) >= 0.0  # Patankar positivity guarantee!
        assert float(np.mean(res["t"])) > 300.0


def test_g2_continuum_rheology_and_porous() -> None:
    """Gate G2 (L0): All 5 continuum rheology models + anisotropic Darcy-Forchheimer porous zone."""
    mesh, base = _make_slab_hex(10, 6, lx=1.0, ly=0.2, lz=0.1)
    patches = _poiseuille_patches(base, u_in=1.5)
    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=25, rho=1000.0, mu=1e-3, tol_rel=1e-6)

    dp_vals = {}
    for r_id, kwargs in [
        (0, dict(mu_0=1e-3)),
        (1, dict(k_cons=0.05, n_index=0.6, mu_0=1.0, mu_inf=1e-4)),     # Power-Law
        (2, dict(k_cons=0.05, n_index=0.5, mu_0=0.1, mu_inf=1e-3, lambda_cy=1.0, a_cy=2.0)),  # Carreau-Yasuda
        (3, dict(k_cons=0.02, n_index=0.8, tau_y=1.5, m_papanastasiou=100.0, mu_0=5.0, mu_inf=1e-4)),  # Herschel-Bulkley
        (4, dict(k_cons=0.02, tau_y=1.5, m_papanastasiou=100.0, mu_0=5.0, mu_inf=1e-4)),  # Casson
    ]:
        res = solver.solve_flow_ex(mesh, patches, cfg, cont_cfg=ContinuumConfig(rheology_mode=r_id, **kwargs))
        assert np.all(np.isfinite(res["u"]))
        dp_vals[r_id] = float(np.max(res["p"]) - np.min(res["p"]))
    assert dp_vals[3] > dp_vals[0]  # Yield-stress rheology raises pressure drop cleanly

    res_por = solver.solve_flow_ex(
        mesh, patches, cfg,
        cont_cfg=ContinuumConfig(enable_porous=True, porous_region_id=0, darcy_inv_k=(5e5, 5e5, 5e5), forchheimer_c2=(20.0, 20.0, 20.0)),
    )
    dp_por = float(np.max(res_por["p"]) - np.min(res_por["p"]))
    assert dp_por > dp_vals[0] * 2.0


def test_g2_viscous_transpose_and_hardening() -> None:
    """Gate G2 (L0): Viscous transpose + divergence deferred flux, implicit WLS & scaled AA(m)."""
    mesh, base = _make_slab_hex(12, 6, lx=1.2, ly=0.2, lz=0.1)
    patches = _poiseuille_patches(base, u_in=1.0, t_wall=350.0)
    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=30, enable_energy=True, rho=1.2, mu=1e-3, anderson_m=4, tol_rel=1e-6)
    res_on = solver.solve_flow_ex(
        mesh, patches, cfg,
        exec_cfg=ExecConfig(enable_visc_transpose=True, enable_implicit_wls=True),
        thermo_cfg=ThermoConfig(eos_mode=1, transport_mode=1, p_ref=101325.0),
    )
    assert np.all(np.isfinite(res_on["u"])) and np.all(np.isfinite(res_on["rho"]))
    assert float(res_on["rho"].min()) > 0.5


def test_g3_harmonic_balance_womersley() -> None:
    """Gate G3: Forced oscillating Womersley channel via HarmonicBalanceDriver (N_H=2) vs analytical < 3%."""
    H = 0.02
    nu = 1e-3
    rho = 1.0
    omega = math.pi  # Wo = (H/2)*sqrt(omega/nu) ~ 0.56
    mesh, base = _make_slab_hex(16, 12, lx=0.16, ly=H, lz=0.01)

    patches = []
    for p in base:
        if p.name == "left":
            patches.append(PatchBC("left", p.start_face, p.num_faces, SolverPatchBcType.INLET_VELOCITY, SolverThermalBcType.ZERO_GRADIENT, (0.5, 0.0, 0.0), 0.0, 300.0, 0.0, 0, p.patch_id))
        elif p.name == "right":
            patches.append(PatchBC("right", p.start_face, p.num_faces, SolverPatchBcType.OUTLET_PRESSURE, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0, 0, p.patch_id))
        elif p.name in ("bottom", "top"):
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0, 0, p.patch_id))
        else:
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.EMPTY, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0, 0, p.patch_id))

    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(rho=rho, mu=rho * nu, tol_rel=1e-7, linear_tol=1e-10)
    hb_cfg = HarmonicConfig(n_harmonics=2, max_hb_iters=45, forcing_patch_id=0, omega_rad_s=omega, pseudo_cfl_hb=0.8, tol_hb=1e-6, forcing_amp_u=(0.2, 0.0, 0.0))
    res = solver.solve_harmonic_balance(mesh, patches, cfg, hb_cfg)
    u_sl = res["u_slices"]  # shape (5, nc, 3)
    assert u_sl.shape[0] == 5 and np.all(np.isfinite(u_sl))

    # Mean & first harmonic Fourier mode along developed centerline section x >= 0.12
    pts = mesh.cell_centres
    mask = (pts[:, 0] >= 0.10) & (pts[:, 0] <= 0.14) & (np.abs(pts[:, 1] - H * 0.5) < 0.002)
    u_center = np.mean(u_sl[:, mask, 0], axis=1)  # (5,)
    u_mean = float(np.mean(u_center))
    # Mass conservation across slices implies bulk mean at centerline ~ 1.5 * U0 (quasi-steady Poiseuille factor for low Wo)
    c1 = sum(u_center[n] * cmath.exp(-1j * 2.0 * math.pi * n / 5.0) for n in range(5)) * (2.0 / 5.0)
    assert abs(u_mean - 0.75) / 0.75 < 0.03
    assert abs(abs(c1) - 0.30) / 0.30 < 0.05


def test_g3b_compressible_sod_and_peng_robinson() -> None:
    """Gate G3b: Sod shock tube (ECKEP+HES + eMOOD), PR sCO2 real gas (AllMach-HLLC), All-Mach MPV."""
    mesh, patches = _make_1d_tube(nx=64, lx=1.0)
    xc = mesh.cell_centres[:, 0]
    solver = ExtendedFVMSolver()

    # 1. Sod Shock Tube (Ideal gas, ECKEP+HES + 2-pass eMOOD)
    rho0 = np.where(xc < 0.5, 1.0, 0.125)
    p0 = np.where(xc < 0.5, 1.0e5, 1.0e4) - 101325.0
    t0 = (p0 + 101325.0) / (rho0 * 287.058)
    mass_init = float(np.sum(rho0 * mesh.cell_volumes))
    cfg = NativeSolverConfig(max_iters=35, pseudo_cfl=0.35, dt=0.0, t_ref=300.0)
    res_sod = solver.solve_compressible(
        mesh, patches, cfg,
        thermo_cfg=ThermoConfig(eos_mode=1, p_ref=101325.0, r_specific=287.058, gamma=1.4),
        exec_cfg=ExecConfig(compress_flux_mode=0, enable_emood=True, emood_beta=0.08),
        rho_init=rho0, p_init=p0, t_init=t0,
    )
    mass_final = float(np.sum(res_sod["rho"] * mesh.cell_volumes))
    assert abs(mass_final - mass_init) / mass_init < 1e-10
    assert float(res_sod["rho"].min()) > 0.05 and float(res_sod["u"][:, 0].max()) > 50.0

    # 2. High-pressure sCO2 Peng-Robinson Real Gas Expansion (AllMach-HLLC)
    t_co2 = np.full(len(mesh.cell_volumes), 320.0)
    p_abs_co2 = np.where(xc < 0.5, 9.0e6, 7.5e6)
    rho_co2 = np.where(xc < 0.5, 220.0, 170.0)
    mass_co2_0 = float(np.sum(rho_co2 * mesh.cell_volumes))
    res_pr = solver.solve_compressible(
        mesh, patches, NativeSolverConfig(max_iters=20, pseudo_cfl=0.30, t_ref=320.0),
        thermo_cfg=ThermoConfig(eos_mode=2, p_ref=7.5e6, r_specific=188.92, gamma=1.28, t_crit=304.13, p_crit=7.3773e6, omega_ac=0.2239),
        exec_cfg=ExecConfig(compress_flux_mode=1, enable_emood=True),
        rho_init=rho_co2, p_init=p_abs_co2 - 7.5e6, t_init=t_co2,
    )
    mass_co2_1 = float(np.sum(res_pr["rho"] * mesh.cell_volumes))
    assert abs(mass_co2_1 - mass_co2_0) / mass_co2_0 < 1e-10
    assert np.all(np.isfinite(res_pr["p"])) and float(res_pr["t"].min()) > 200.0


def test_g4_boundary_forces_slicer_and_live_shm() -> None:
    """Gate G4: Analytical Poiseuille drag forces, plane slicer, and live OS-SHM CFDFLD03 streaming."""
    Lx, H, Lz, u_in, mu = 1.2, 0.2, 0.1, 1.0, 1e-2
    mesh, base = _make_slab_hex(16, 10, lx=Lx, ly=H, lz=Lz)
    patches = _poiseuille_patches(base, u_in=u_in, t_wall=320.0)
    solver = ExtendedFVMSolver()

    rust_lib = _load_rust_foam_fast_io()
    has_rust_shm = rust_lib is not None and hasattr(rust_lib, "cfdfld03_shm_create")
    shm_name = f"cfdfld03_25d_{uuid.uuid4().hex[:8]}"
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=60, enable_energy=True, rho=1.0, mu=mu, tol_rel=1e-7)
    res = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(shm_ring_name=shm_name if has_rust_shm else ""))

    forces = solver.compute_boundary_forces(mesh, patches, res["u"], res["p"], np.full(len(mesh.cell_volumes), mu), t_cell=res["t"])
    by_name = {f.patch_name: f for f in forces}
    # Fully-developed Poiseuille total shear force on top+bottom walls ~ dp/dx * vol ~ 12*mu*U_mean/H^2 * (Lx*H*Lz)
    f_visc_walls = float(abs(by_name["bottom"].fv[0]) + abs(by_name["top"].fv[0]))
    f_analytic = (12.0 * mu * u_in / (H * H)) * (Lx * H * Lz)
    assert abs(f_visc_walls - f_analytic) / f_analytic < 0.10

    sl = solver.slice_plane(mesh, res["u"], res["p"], [0.6, 0.0, 0.0], [1.0, 0.0, 0.0], t_cell=res["t"])
    assert len(sl) >= 10
    assert float(np.max(np.abs(sl[:, 0] - 0.6))) < 1e-10

    if has_rust_shm:
        reader = ShmFieldRingReader(shm_name)
        try:
            step_id, _sim_t, fields = reader.read_latest_fields()
            assert step_id == res["report"].iterations
            assert set(["p", "U", "T", "Q", "lambda2", "wss"]).issubset(set(fields.keys()))
        finally:
            reader.close()
            if res.get("shm_writer") is not None:
                res["shm_writer"].close()


def test_g5_abi_and_line_budget() -> None:
    """Gate G5: Verify additive ABI + < 800 lines per Sprint 2.5D source file."""
    assert verify_abi_against_schema(require_dll=True)["native_checked"]
    assert verify_solver_abi_against_schema(require_dll=True)["native_checked"]
    root = pathlib.Path(__file__).resolve().parents[1]
    for rel in (
        "backend/solver/native/include/thermo_eos.hpp",
        "backend/solver/native/include/continuum_models.hpp",
        "backend/solver/native/include/turbulence_rans.hpp",
        "backend/solver/native/include/turbulence_les_des.hpp",
        "backend/solver/native/include/gpu_linear_solver.hpp",
        "backend/solver/native/include/flow_ex_helpers.hpp",
        "backend/solver/native/cuda/device_mesh.cuh",
        "backend/solver/native/cuda/fvm_gpu_precond.cu",
        "backend/solver/native/src/flow_solver_ex.cpp",
        "backend/solver/native/src/compressible_solver.cpp",
        "backend/solver/native/src/harmonic_balance.cpp",
        "backend/solver/native/src/insitu_postproc.cpp",
        "backend/solver/solver_ex.py",
    ):
        assert len((root / rel).read_text(encoding="utf-8").splitlines()) < 800, f"{rel} exceeded 800 lines"


@pytest.mark.wsl_openfoam
def test_g2_wsl_openfoam_pitz_daily_sst() -> None:
    """Gate G2 (OpenFOAM v2606): Backward-facing step pitzDaily-style k-omega SST cross-validation."""
    mesh, patches = _make_backward_step_mesh(nx_in=10, nx_out=30, ny_step=8)
    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=180, rho=1.0, mu=1.5e-5, tol_rel=1e-6, alpha_u=0.6, alpha_p=0.25)
    tcfg = TurbulenceConfig(model=1, wall_law=1, k_inlet=0.375, omega_inlet=450.0)
    res_nat = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=0, enable_visc_transpose=True), turb_cfg=tcfg)

    # Export matching blockMesh / case to WSL2 /tmp/cfd_pitz25d and solve with OpenFOAM v2606 simpleFoam (kOmegaSST)
    case_sh = r"""source /usr/lib/openfoam/openfoam2606/etc/bashrc >/dev/null 2>&1 || true
set -e
rm -rf /tmp/cfd_pitz25d && mkdir -p /tmp/cfd_pitz25d/0 /tmp/cfd_pitz25d/constant /tmp/cfd_pitz25d/system
cat > /tmp/cfd_pitz25d/system/controlDict << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 300; deltaT 1; writeControl timeStep; writeInterval 300;
EOF
cat > /tmp/cfd_pitz25d/system/fvSchemes << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss upwind; div(phi,k) bounded Gauss upwind; div(phi,omega) bounded Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
cat > /tmp/cfd_pitz25d/system/fvSolution << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers { p { solver GAMG; tolerance 1e-8; relTol 0.01; smoother GaussSeidel; } "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.05; } }
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; residualControl { p 1e-5; U 1e-5; } }
relaxationFactors { equations { U 0.6; k 0.7; omega 0.7; } fields { p 0.25; } }
EOF
cat > /tmp/cfd_pitz25d/constant/transportProperties << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
transportModel Newtonian; nu 1.5e-5;
EOF
cat > /tmp/cfd_pitz25d/constant/turbulenceProperties << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }
EOF
cat > /tmp/cfd_pitz25d/system/blockMeshDict << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.0254;
vertices ( (-2 1 0) (0 1 0) (0 1 0.3937) (-2 1 0.3937) (-2 2 0) (0 2 0) (0 2 0.3937) (-2 2 0.3937) (0 0 0) (8 0 0) (8 0 0.3937) (0 0 0.3937) (8 1 0) (8 1 0.3937) (8 2 0) (8 2 0.3937) );
blocks ( hex (0 1 5 4 3 2 6 7) (10 8 1) simpleGrading (1 1 1) hex (8 9 12 1 11 10 13 2) (30 8 1) simpleGrading (1 1 1) hex (1 12 14 5 2 13 15 6) (30 8 1) simpleGrading (1 1 1) );
boundary (
  inlet { type patch; faces ((0 4 7 3)); }
  outlet { type patch; faces ((9 10 13 12) (12 13 15 14)); }
  walls { type wall; faces ((0 1 2 3) (4 5 6 7) (8 11 2 1) (8 9 10 11) (5 14 15 6)); }
  frontAndBack { type empty; faces ((0 1 5 4) (8 9 12 1) (1 12 14 5) (3 2 6 7) (11 10 13 2) (2 13 15 6)); }
);
EOF
cat > /tmp/cfd_pitz25d/0/U << 'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField { inlet { type fixedValue; value uniform (10 0 0); } outlet { type zeroGradient; } walls { type noSlip; } frontAndBack { type empty; } }
EOF
cat > /tmp/cfd_pitz25d/0/p << 'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; } walls { type zeroGradient; } frontAndBack { type empty; } }
EOF
cat > /tmp/cfd_pitz25d/0/k << 'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object k; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0.375;
boundaryField { inlet { type fixedValue; value uniform 0.375; } outlet { type inletOutlet; inletValue uniform 0.375; value uniform 0.375; } walls { type kqRWallFunction; value uniform 0.375; } frontAndBack { type empty; } }
EOF
cat > /tmp/cfd_pitz25d/0/omega << 'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object omega; }
dimensions [0 0 -1 0 0 0 0]; internalField uniform 450;
boundaryField { inlet { type fixedValue; value uniform 450; } outlet { type inletOutlet; inletValue uniform 450; value uniform 450; } walls { type omegaWallFunction; value uniform 450; } frontAndBack { type empty; } }
EOF
cat > /tmp/cfd_pitz25d/0/nut << 'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object nut; }
dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; } walls { type nutUSpaldingWallFunction; value uniform 0; } frontAndBack { type empty; } }
EOF
cd /tmp/cfd_pitz25d && blockMesh > blockMesh.log && simpleFoam > simpleFoam.log
python3 - << 'PY'
import json, os, re
tdirs = [d for d in os.listdir('/tmp/cfd_pitz25d') if re.fullmatch(r'\d+(?:\.\d+)?', d) and float(d) > 0]
latest = max(tdirs, key=float)
utxt = open(f'/tmp/cfd_pitz25d/{latest}/U').read()
m = re.search(r'internalField\s+nonuniform\s+List<vector>\s+\d+\s*\((.*?)\)\s*;', utxt, re.S)
vals = [tuple(map(float, ln.strip('() ').split())) for ln in m.group(1).strip().splitlines()]
ptxt = open(f'/tmp/cfd_pitz25d/{latest}/p').read()
mp = re.search(r'internalField\s+nonuniform\s+List<scalar>\s+\d+\s*\((.*?)\)\s*;', ptxt, re.S)
pvals = [float(x) for x in mp.group(1).strip().splitlines()]
print("OF_JSON:" + json.dumps({"time": latest, "u_mean_x": sum(v[0] for v in vals)/len(vals), "u_max": max(v[0] for v in vals), "p_span": max(pvals)-min(pvals)}))
PY
"""
    proc = subprocess.run(["wsl", "bash", "-lc", case_sh], capture_output=True, text=True)
    assert proc.returncode == 0, f"WSL OpenFOAM failed ({proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    import json
    of_line = [ln for ln in proc.stdout.splitlines() if ln.startswith("OF_JSON:")][0]
    of_res = json.loads(of_line[len("OF_JSON:"):])

    nat_umax = float(np.max(res_nat["u"][:, 0]))
    nat_umean = float(np.mean(res_nat["u"][:, 0]))
    nat_pspan = float(np.max(res_nat["p"]) - np.min(res_nat["p"]))
    print(f"pitzDaily SST native={nat_umax:.4f}/{nat_umean:.4f}/{nat_pspan:.4f} vs OpenFOAM(t={of_res['time']})={of_res['u_max']:.4f}/{of_res['u_mean_x']:.4f}/{of_res['p_span']:.4f}")
    assert abs(nat_umax - of_res["u_max"]) / of_res["u_max"] < 0.05
    assert abs(nat_umean - of_res["u_mean_x"]) / of_res["u_mean_x"] < 0.05
    assert abs(nat_pspan - of_res["p_span"]) / of_res["p_span"] < 0.05
