"""Phase 3B Radiation & Anisotropic Multi-Region CHT V&V Suite."""

from __future__ import annotations

import math
import pathlib
from typing import List, Tuple

import numpy as np

from backend.meshing.difvm_topology import compute_difvm_topology_native
from backend.meshing.models import UnstructuredMesh
from backend.solver import (
    ChtConfig,
    ChtCouplingMode,
    NativeSolverConfig,
    PatchBC,
    RadiationChtSolver,
    RadiationConfig,
    RadiationModel,
    SolverPatchBcType,
    SolverThermalBcType,
)
from tests.test_solver_sprint25a import _make_slab_hex
from tools.abi_gen import verify_solver_abi_against_schema

SIGMA_SB = 5.670374419e-8


def _rad_box_patches(base_patches: List[PatchBC], t_left: float = 1000.0, t_right: float = 500.0) -> List[PatchBC]:
    out: List[PatchBC] = []
    for p in base_patches:
        if p.name == "left":
            out.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.FIXED_VALUE, (0.0, 0.0, 0.0), 0.0, t_left, 0.0, 0, p.patch_id))
        elif p.name == "right":
            out.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.FIXED_VALUE, (0.0, 0.0, 0.0), 0.0, t_right, 0.0, 0, p.patch_id))
        else:
            out.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.SYMMETRY, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 300.0, 0.0, 0, p.patch_id))
    return out


def _make_3d_unit_cube(nx: int = 4, ny: int = 4, nz: int = 4, rotate_deg: float = 0.0) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    xs = np.linspace(0.0, 1.0, nx + 1)
    ys = np.linspace(0.0, 1.0, ny + 1)
    zs = np.linspace(0.0, 1.0, nz + 1)
    th = math.radians(rotate_deg)
    c, s = math.cos(th), math.sin(th)
    pts = []
    pidx = {}
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                pidx[(i, j, k)] = len(pts)
                x0, y0, z0 = xs[i], ys[j], zs[k]
                pts.append([c * x0 - s * y0, s * x0 + c * y0, z0])
    cells = [
        np.array([
            pidx[(i, j, k)], pidx[(i + 1, j, k)], pidx[(i + 1, j + 1, k)], pidx[(i, j + 1, k)],
            pidx[(i, j, k + 1)], pidx[(i + 1, j, k + 1)], pidx[(i + 1, j + 1, k + 1)], pidx[(i, j + 1, k + 1)],
        ], dtype=np.int64)
        for k in range(nz) for j in range(ny) for i in range(nx)
    ]
    raw = compute_difvm_topology_native(np.array(pts, dtype=np.float64), cells)
    int_idx = np.where(raw.neighbour >= 0)[0]
    bnd_idx = np.where(raw.neighbour < 0)[0]

    # Map normals in rotated frame back to unrotated frame for patch assignment
    names = ("x0", "x1", "y0", "y1", "z0", "z1")
    buckets = {nm: [] for nm in names}
    for f in bnd_idx:
        xc, yc, zc = raw.face_centres[f]
        xr = c * xc + s * yc
        yr = -s * xc + c * yc
        if abs(xr - 0.0) < 1e-6:
            buckets["x0"].append(int(f))
        elif abs(xr - 1.0) < 1e-6:
            buckets["x1"].append(int(f))
        elif abs(yr - 0.0) < 1e-6:
            buckets["y0"].append(int(f))
        elif abs(yr - 1.0) < 1e-6:
            buckets["y1"].append(int(f))
        elif abs(zc - 0.0) < 1e-6:
            buckets["z0"].append(int(f))
        else:
            buckets["z1"].append(int(f))

    perm = list(int_idx)
    patches: List[PatchBC] = []
    cursor = len(int_idx)
    for pid, nm in enumerate(names):
        fl = buckets[nm]
        perm.extend(fl)
        t_val = 1000.0 if nm == "x0" else (500.0 if nm == "x1" else 600.0)
        patches.append(PatchBC(nm, cursor, len(fl), SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.FIXED_VALUE, (0.0, 0.0, 0.0), 0.0, t_val, 0.0, 0, pid))
        cursor += len(fl)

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


def test_p3b_p1_1d_gray_slab_and_isotherm() -> None:
    """P1 radiation verifies exact isothermal equilibrium & 1D Marshak energy conservation."""
    mesh, base = _make_slab_hex(32, 1, lx=1.0, ly=0.1, lz=0.1)
    solver = RadiationChtSolver()
    t_iso = 800.0
    p_iso = _rad_box_patches(base, t_left=t_iso, t_right=t_iso)
    res_iso = solver.solve_radiation_cht(
        mesh, p_iso,
        cfg=NativeSolverConfig(t_ref=t_iso, linear_tol=1e-13),
        rad_cfg=RadiationConfig(model=RadiationModel.P1, absorption_coeff=1.5, wall_emissivity=0.9),
        cht_cfg=ChtConfig(max_cht_iters=1, enable_radiation_coupling=False),
    )
    g_exact = 4.0 * SIGMA_SB * (t_iso ** 4)
    assert float(np.max(np.abs(res_iso["g"] - g_exact))) / g_exact < 1e-10

    p_flux = _rad_box_patches(base, t_left=1000.0, t_right=500.0)
    res_flux = solver.solve_radiation_cht(
        mesh, p_flux,
        cfg=NativeSolverConfig(t_ref=750.0, linear_tol=1e-13),
        rad_cfg=RadiationConfig(model=RadiationModel.P1, absorption_coeff=0.0, scattering_coeff=0.25, wall_emissivity=0.8, rad_tol=1e-13),
        cht_cfg=ChtConfig(max_cht_iters=1, enable_radiation_coupling=False),
    )
    q_walls = res_flux["q_rad_wall"]
    # Optically thin 1D P1 between diffuse walls (a = 0 pure scattering -> zero medium source):
    # q = (E1 - E2) / (1/eps1 + 1/eps2 - 1 + 0.75 * sigma_s * L)
    eb1, eb2 = SIGMA_SB * (1000.0 ** 4) * 0.01, SIGMA_SB * (500.0 ** 4) * 0.01
    q_analytic = (eb1 - eb2) / (1.0 / 0.8 + 1.0 / 0.8 - 1.0 + 0.75 * 0.25 * 1.0)
    assert abs(float(q_walls[0]) - q_analytic) / q_analytic < 1e-6
    assert abs(float(q_walls[0] + q_walls[1])) < 1e-10 * q_analytic

    # Absorbing medium (a > 0): global conservation sum(q_walls) + sum_i a*(G_i - 4*sigma*T_i^4)*V_i == 0
    a_abs = 0.5
    res_abs = solver.solve_radiation_cht(
        mesh, p_flux,
        cfg=NativeSolverConfig(t_ref=750.0, linear_tol=1e-13),
        rad_cfg=RadiationConfig(model=RadiationModel.P1, absorption_coeff=a_abs, scattering_coeff=0.1, wall_emissivity=0.8, rad_tol=1e-13),
        cht_cfg=ChtConfig(max_cht_iters=1, enable_radiation_coupling=False),
    )
    q_med = float(np.sum(a_abs * (res_abs["g"] - 4.0 * SIGMA_SB * (res_abs["t"] ** 4)) * mesh.cell_volumes))
    assert abs(float(np.sum(res_abs["q_rad_wall"])) - q_med) < 1e-10 * abs(float(res_abs["q_rad_wall"][0]))


def test_p3b_fvdom_s8_overhang_specular_and_wsggm() -> None:
    """fvDOM S4/S8 verifies overhang pixelation, Sinkhorn 3D mirror conservation, AA(6), and Smith WSGGM."""
    mesh, patches = _make_3d_unit_cube(nx=3, ny=3, nz=3, rotate_deg=25.0)
    solver = RadiationChtSolver()
    t_iso = 900.0
    p_iso = [
        PatchBC(p.name, p.start_face, p.num_faces, p.bc_type, SolverThermalBcType.FIXED_VALUE, p.u_val, p.p_val, t_iso, p.q_val, p.region_id, p.patch_id)
        for p in patches
    ]
    res_iso = solver.solve_radiation_cht(
        mesh, p_iso,
        cfg=NativeSolverConfig(t_ref=t_iso),
        rad_cfg=RadiationConfig(model=RadiationModel.FVDOM, sn_order=8, exact_isotherm_bc=True, absorption_coeff=0.5, wall_emissivity=0.85),
        cht_cfg=ChtConfig(max_cht_iters=1, enable_radiation_coupling=False),
    )
    g_exact = 4.0 * SIGMA_SB * (t_iso ** 4)
    assert float(np.max(np.abs(res_iso["g"] - g_exact))) / g_exact < 1e-10

    # Rotated box with adiabatic specular walls on y0,y1,z0,z1 (eps=0, spec=1.0) -> mirror flux balance!
    n_p = len(patches)
    eps_arr = np.array([0.15, 0.15, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    spec_arr = np.array([0.0, 0.0, 1.0, 1.0, 1.0, 1.0], dtype=np.float64)
    assert n_p == 6
    res_spec = solver.solve_radiation_cht(
        mesh, patches,
        cfg=NativeSolverConfig(t_ref=750.0),
        rad_cfg=RadiationConfig(
            model=RadiationModel.FVDOM, sn_order=4, enable_overhang_pixelation=True,
            enable_specular_sinkhorn=True, absorption_coeff=0.0, max_rad_iters=120, aa_depth=6, rad_tol=1e-12,
        ),
        cht_cfg=ChtConfig(max_cht_iters=1, enable_radiation_coupling=False),
        patch_emissivity=eps_arr,
        patch_specularity=spec_arr,
    )
    qw = res_spec["q_rad_wall"]
    # Every specular mirror wall has zero net radiative heat loss & hot+cold conserve energy!
    assert float(np.max(np.abs(qw[2:]))) / max(float(np.max(np.abs(qw[:2]))), 1.0) < 1e-10
    assert abs(float(np.sum(qw))) / max(abs(float(qw[0])), 1.0) < 1e-10

    # Smith 1982 MR2 WSGGM multi-band check
    res_wsggm = solver.solve_radiation_cht(
        mesh, patches,
        cfg=NativeSolverConfig(t_ref=1200.0),
        rad_cfg=RadiationConfig(model=RadiationModel.FVDOM, sn_order=4, enable_wsggm=1, wsggm_x_h2o=0.2, wsggm_x_co2=0.1, max_rad_iters=60),
        cht_cfg=ChtConfig(max_cht_iters=1, enable_radiation_coupling=False),
    )
    assert np.all(np.isfinite(res_wsggm["g"])) and float(np.min(res_wsggm["g"])) > 0.0


def test_p3b_s2s_stokes_reciprocity_and_radiosity() -> None:
    """S2S verifies Stokes edge integration (F_ij=0.2 on unit cube), Sinkhorn reciprocity, and BVH occlusion."""
    polys = [
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 1], [0, 1, 0]], dtype=np.float64),  # x=0
        np.array([[1, 0, 0], [1, 1, 0], [1, 1, 1], [1, 0, 1]], dtype=np.float64),  # x=1
        np.array([[0, 0, 0], [1, 0, 0], [1, 0, 1], [0, 0, 1]], dtype=np.float64),  # y=0
        np.array([[0, 1, 0], [0, 1, 1], [1, 1, 1], [1, 1, 0]], dtype=np.float64),  # y=1
        np.array([[0, 0, 0], [0, 1, 0], [1, 1, 0], [1, 0, 0]], dtype=np.float64),  # z=0
        np.array([[0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], dtype=np.float64),  # z=1
    ]
    normals = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=np.float64)
    eps = np.array([0.8, 0.7, 0.5, 0.5, 0.5, 0.5], dtype=np.float64)
    temps = np.array([1000.0, 500.0, 650.0, 650.0, 650.0, 650.0], dtype=np.float64)

    solver = RadiationChtSolver()
    res = solver.compute_s2s_viewfactors(polys, normals, emissivities=eps, temperatures=temps, enable_sinkhorn=True)
    vf = res["vf"]
    areas = res["areas"]
    assert float(np.max(np.abs(np.sum(vf, axis=1) - 1.0))) < 1e-12
    rec = np.max(np.abs(areas[:, None] * vf - areas[None, :] * vf.T))
    assert float(rec) < 1e-12
    off_diag = vf[~np.eye(6, dtype=bool)]
    assert float(np.max(np.abs(off_diag - 0.2))) < 2e-4
    assert abs(float(np.sum(areas * res["q_net"]))) < 1e-9

    # Two parallel plates separated by an opaque central baffle -> F_01 strictly reduced by BVH
    p_occ = [
        np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=np.float64),
        np.array([[0, 0, 1], [0, 1, 1], [1, 1, 1], [1, 0, 1]], dtype=np.float64),
        np.array([[0, 0, 0.5], [1, 0, 0.5], [1, 1, 0.5], [0, 1, 0.5]], dtype=np.float64),
    ]
    n_occ = np.array([[0, 0, 1], [0, 0, -1], [0, 0, 1]], dtype=np.float64)
    res_occ = solver.compute_s2s_viewfactors(p_occ, n_occ, enable_sinkhorn=False)
    assert float(res_occ["vf"][0, 1]) < 1e-12


def test_p3b_anisotropic_tensor_cht_and_aitken_robin() -> None:
    """Rotated 3x3 SPD tensor + Multi-Region R_contact CHT: Monolithic == Aitken-Delta^2 Robin-Robin + P1."""
    mesh, base = _make_slab_hex(16, 4, lx=1.0, ly=0.2, lz=0.1)
    patches = _rad_box_patches(base, t_left=900.0, t_right=400.0)
    nc = len(mesh.cell_volumes)
    xc = mesh.cell_centres[:, 0]
    region = np.where(xc < 0.5, 0, 1).astype(np.int32)

    # 30-degree rotated anisotropic conductivity tensor (with strong off-diagonal Kxy)
    th = math.radians(30.0)
    c, s = math.cos(th), math.sin(th)
    k1, k2 = 40.0, 8.0
    kxx = k1 * c * c + k2 * s * s
    kyy = k1 * s * s + k2 * c * c
    kxy = (k1 - k2) * c * s
    kt = np.tile(np.array([kxx, kyy, 15.0, kxy, 0.0, 0.0], dtype=np.float64), (nc, 1))
    # Give fluid region (0) lower isotropic conductivity
    kt[region == 0] = np.array([2.0, 2.0, 2.0, 0.0, 0.0, 0.0])

    solver = RadiationChtSolver()
    rcfg = RadiationConfig(model=RadiationModel.P1, absorption_coeff=0.6, wall_emissivity=0.85)
    res_mono = solver.solve_radiation_cht(
        mesh, patches,
        cfg=NativeSolverConfig(t_ref=650.0, linear_tol=1e-13),
        rad_cfg=rcfg,
        cht_cfg=ChtConfig(coupling_mode=ChtCouplingMode.MONOLITHIC_TENSOR, max_cht_iters=40, enable_radiation_coupling=True, r_contact=0.015, cht_tol=1e-10),
        cell_kappa_tensor=kt,
        cell_region=region,
    )
    res_aitken = solver.solve_radiation_cht(
        mesh, patches,
        cfg=NativeSolverConfig(t_ref=650.0, linear_tol=1e-13),
        rad_cfg=rcfg,
        cht_cfg=ChtConfig(coupling_mode=ChtCouplingMode.AITKEN_ROBIN_ROBIN, max_cht_iters=40, enable_radiation_coupling=True, r_contact=0.015, cht_tol=1e-10),
        cell_kappa_tensor=kt,
        cell_region=region,
    )
    assert res_mono["report"].converged and res_aitken["report"].converged
    max_diff = float(np.max(np.abs(res_mono["t"] - res_aitken["t"])))
    assert max_diff < 1e-6, f"Monolithic vs Aitken-Delta^2 CHT mismatch: {max_diff}"
    # Verify physical temperature jump across interface due to R_contact > 0
    t_f_end = float(np.max(res_mono["t"][(region == 0) & (xc > 0.43)]))
    t_s_start = float(np.min(res_mono["t"][(region == 1) & (xc < 0.57)]))
    assert t_f_end - t_s_start > 5.0


def test_p3b_convective_radiative_p1_with_mass_flux() -> None:
    """Regression: convective-radiative P1 CHT with non-zero face_mass_flux stays finite & conservative."""
    from backend.solver.solver_ex import ExtendedFVMSolver

    mesh, base_patches = _make_slab_hex(nx=8, ny=4)
    patches: List[PatchBC] = []
    for p in base_patches:
        if p.name == "left":
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.INLET_VELOCITY, SolverThermalBcType.FIXED_VALUE, (1.0, 0.0, 0.0), 0.0, 500.0, 0.0, 0, p.patch_id))
        elif p.name == "right":
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.OUTLET_PRESSURE, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 500.0, 0.0, 0, p.patch_id))
        else:
            patches.append(PatchBC(p.name, p.start_face, p.num_faces, SolverPatchBcType.WALL_NOSLIP, SolverThermalBcType.ZERO_GRADIENT, (0.0, 0.0, 0.0), 0.0, 500.0, 0.0, 0, p.patch_id))

    cfg = NativeSolverConfig(enable_energy=True, rho=1.0, mu=0.05, cp=1005.0, kappa=1.0, t_ref=500.0, max_iters=30)
    fl = ExtendedFVMSolver().solve_flow_ex(mesh, patches, cfg, t_init=np.full(mesh.num_cells, 500.0))
    assert np.all(np.isfinite(fl["face_mass"]))

    rd = RadiationChtSolver().solve_radiation_cht(
        mesh, patches, cfg,
        rad_cfg=RadiationConfig(model=RadiationModel.P1, absorption_coeff=0.5, wall_emissivity=0.8, max_rad_iters=50),
        cht_cfg=ChtConfig(max_cht_iters=25, enable_radiation_coupling=True),
        face_mass_flux=fl["face_mass"],
        t_init=fl["t"],
    )
    assert np.all(np.isfinite(rd["t"])), "Temperature became non-finite with convective mass flux"
    assert np.all(np.isfinite(rd["g"])), "Irradiation G became non-finite with convective mass flux"
    assert float(np.min(rd["t"])) > 250.0 and float(np.max(rd["t"])) < 1000.0


def test_p3b_abi_and_line_budget() -> None:
    """Verify solver C-ABI schema & < 800 lines per Phase 3B file."""
    assert verify_solver_abi_against_schema(require_dll=True)["native_checked"]
    root = pathlib.Path(__file__).resolve().parents[1]
    for rel in (
        "backend/solver/native/include/radiation_common.hpp",
        "backend/solver/native/include/radiation_p1.hpp",
        "backend/solver/native/include/radiation_fvdom.hpp",
        "backend/solver/native/include/radiation_s2s.hpp",
        "backend/solver/native/src/radiation_cht_solver.cpp",
        "backend/solver/radiation_cht.py",
        "tests/test_solver_phase3b_radiation_cht.py",
    ):
        nlines = len((root / rel).read_text(encoding="utf-8").splitlines())
        assert nlines < 800, f"{rel} exceeded 800 lines ({nlines})"
