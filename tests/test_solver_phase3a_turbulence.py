"""Phase 3A Complete Fluent-Parity Turbulence Verification Suite:
- All 23 models (0..22): RANS, GEKO, WJ-BSL-EARSM, SAS, SBES, DDES, IDDES, LES, Transition 3/4-eqn, RSM SSG/LRR
- Fluent options: Kato-Launder, QCR corner flow, Production Limiter, Low-Re, Wall-Distance-Free, SBES submodels
- OpenFOAM v2606 WSL2 cross-validation for GEKO and RNGkEpsilon
"""

from __future__ import annotations

import json
import pathlib
import subprocess
from typing import Dict, List, Tuple

import numpy as np
import pytest

from backend.meshing.difvm_topology import compute_difvm_topology_native
from backend.meshing.models import UnstructuredMesh
from backend.solver import (
    ExecConfig,
    ExtendedFVMSolver,
    NativeSolverConfig,
    PatchBC,
    SolverCouplingMode,
    SolverPatchBcType,
    SolverThermalBcType,
    SolverTurbulenceModel,
    TurbulenceConfig,
)
from tests.test_solver_sprint25a import _make_slab_hex
from tests.test_solver_sprint25d import _make_backward_step_mesh, _poiseuille_patches
from tools.abi_gen import verify_solver_abi_against_schema


def _make_3d_duct(nx: int = 6, ny: int = 6, nz: int = 6) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    xs = np.linspace(0.0, 0.3, nx + 1)
    ys = np.linspace(0.0, 0.1, ny + 1)
    zs = np.linspace(0.0, 0.1, nz + 1)
    pts = []
    pidx: Dict[Tuple[int, int, int], int] = {}
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                pidx[(i, j, k)] = len(pts)
                pts.append([xs[i], ys[j], zs[k]])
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
    buckets: Dict[str, List[int]] = {"inlet": [], "outlet": [], "walls": []}
    for f in bnd_idx:
        xc = raw.face_centres[f, 0]
        if abs(xc) < 1e-6:
            buckets["inlet"].append(int(f))
        elif abs(xc - 0.3) < 1e-6:
            buckets["outlet"].append(int(f))
        else:
            buckets["walls"].append(int(f))
    perm = list(int_idx)
    patches: List[PatchBC] = []
    cursor = len(int_idx)
    for pid, pname in enumerate(("inlet", "outlet", "walls")):
        flist = buckets[pname]
        perm.extend(flist)
        bc = SolverPatchBcType.INLET_VELOCITY if pname == "inlet" else (
            SolverPatchBcType.OUTLET_PRESSURE if pname == "outlet" else SolverPatchBcType.WALL_NOSLIP
        )
        uv = (5.0, 0.0, 0.0) if pname == "inlet" else (0.0, 0.0, 0.0)
        patches.append(PatchBC(pname, cursor, len(flist), bc, SolverThermalBcType.ZERO_GRADIENT, uv, 0.0, 300.0, 0.0, 0, pid))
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


def test_p3a_all_23_turbulence_models_positivity_and_finiteness() -> None:
    """All 23 SolverTurbulenceModel entries stay finite, positive on k/eps/omega, and energy-safe."""
    mesh, base = _make_slab_hex(8, 5, lx=0.8, ly=0.2, lz=0.1)
    patches = _poiseuille_patches(base, u_in=2.0, t_wall=330.0)
    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=12, enable_energy=True, rho=1.2, mu=1.8e-5, tol_rel=1e-5)

    for m in SolverTurbulenceModel:
        tcfg = TurbulenceConfig(
            model=int(m), wall_law=1, enable_low_re_corr=True,
            k_inlet=0.05, omega_inlet=80.0, nu_t_inlet=1e-4,
        )
        res = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1), turb_cfg=tcfg)
        assert np.all(np.isfinite(res["u"])), f"NaN u for {m.name}"
        assert np.all(np.isfinite(res["p"])), f"NaN p for {m.name}"
        assert np.all(np.isfinite(res["t"])), f"NaN t for {m.name}"
        assert float(np.min(res["turb"])) >= 0.0, f"Negative turb for {m.name}"
        assert float(np.mean(res["t"])) > 300.0, f"Energy sink for {m.name}: {res['t'].mean()}"


def test_p3a_geko_csep_realizability_and_wdf() -> None:
    """GEKO respects C_SEP separation sensitivity, Wall-Distance-Free, and SBES submodels."""
    mesh, patches = _make_backward_step_mesh(nx_in=6, nx_out=16, ny_step=6)
    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=60, rho=1.0, mu=1.5e-5, tol_rel=1e-6, alpha_u=0.6, alpha_p=0.25)

    r_low = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1), turb_cfg=TurbulenceConfig(
        model=SolverTurbulenceModel.GEKO, wall_law=1, k_inlet=0.2, omega_inlet=200.0, geko_c_sep=0.85, geko_c_nw=0.5,
    ))
    r_high = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1), turb_cfg=TurbulenceConfig(
        model=SolverTurbulenceModel.GEKO, wall_law=1, k_inlet=0.2, omega_inlet=200.0, geko_c_sep=2.3, geko_c_nw=0.5,
    ))
    r_wdf = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1), turb_cfg=TurbulenceConfig(
        model=SolverTurbulenceModel.GEKO, wall_law=1, k_inlet=0.2, omega_inlet=200.0, enable_wall_dist_free=True, geko_c_sep=1.75,
    ))
    assert np.max(np.abs(r_low["u"] - r_high["u"])) > 1e-3
    assert np.all(np.isfinite(r_wdf["u"])) and np.min(r_wdf["turb"]) >= 0.0

    for sub in (0, 1, 2):
        r_sbes = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1), turb_cfg=TurbulenceConfig(
            model=SolverTurbulenceModel.SST_SBES, wall_law=1, sbes_les_submodel=sub, k_inlet=0.2, omega_inlet=200.0,
        ))
        assert np.all(np.isfinite(r_sbes["u"])) and np.min(r_sbes["turb"]) >= 0.0


def test_p3a_kato_launder_qcr_earsm_rsm_anisotropy() -> None:
    """QCR, WJ-BSL-EARSM, and RSM SSG/LRR generate secondary corner flow in 3D square duct."""
    mesh, patches = _make_3d_duct(nx=6, ny=5, nz=5)
    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=35, rho=1.0, mu=2e-5, tol_rel=1e-6, alpha_u=0.6, alpha_p=0.25)

    for model, qcr in (
        (SolverTurbulenceModel.K_OMEGA_SST, True),
        (SolverTurbulenceModel.WJ_BSL_EARSM, False),
        (SolverTurbulenceModel.RSM_SSG, False),
        (SolverTurbulenceModel.RSM_LRR, False),
    ):
        res = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1), turb_cfg=TurbulenceConfig(
            model=int(model), wall_law=1, enable_qcr_corner=qcr, qcr_c_cr1=0.3,
            k_inlet=0.1, omega_inlet=120.0,
        ))
        assert np.all(np.isfinite(res["u"])) and float(np.min(res["turb"])) >= 0.0
        # Transverse velocity v/w develops cleanly in 3D duct with anisotropic Reynolds stress models
        v_max = float(np.max(np.abs(res["u"][:, 1:])))
        assert v_max > 1e-4, f"{model.name} (qcr={qcr}) produced zero transverse flow: {v_max}"

    # Verify Kato-Launder option runs cleanly with custom prod_clip_factor and Low-Re corrections
    r_kl = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1), turb_cfg=TurbulenceConfig(
        model=SolverTurbulenceModel.K_OMEGA_SST, wall_law=1, enable_kato_launder=True,
        enable_low_re_corr=True, prod_clip_factor=5.0, a1_sst=0.31, beta_star=0.09, k_inlet=0.1, omega_inlet=120.0,
    ))
    assert np.all(np.isfinite(r_kl["u"])) and float(np.max(r_kl["u"][:, 0])) > 1.0


def test_p3a_transition_3eqn_and_4eqn() -> None:
    """3-eqn k-kl-omega and 4-eqn Transition SST respond physically to inlet Tu."""
    mesh, base = _make_slab_hex(12, 6, lx=1.2, ly=0.2, lz=0.1)
    patches = _poiseuille_patches(base, u_in=6.0, t_wall=300.0)
    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=30, rho=1.2, mu=1.8e-5, tol_rel=1e-6)

    for m in (SolverTurbulenceModel.TRANSITION_KKL_OMEGA, SolverTurbulenceModel.TRANSITION_SST_4EQN):
        r_low_tu = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1), turb_cfg=TurbulenceConfig(
            model=int(m), wall_law=1, k_inlet=1e-4, omega_inlet=120.0,
        ))
        r_high_tu = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1), turb_cfg=TurbulenceConfig(
            model=int(m), wall_law=1, k_inlet=0.5, omega_inlet=120.0,
        ))
        assert np.all(np.isfinite(r_low_tu["u"])) and np.min(r_low_tu["turb"]) >= 0.0
        assert np.all(np.isfinite(r_high_tu["u"])) and np.min(r_high_tu["turb"]) >= 0.0
        assert np.max(np.abs(r_high_tu["turb"] - r_low_tu["turb"])) > 1e-4


def test_p3a_standard_ke_wall_law_and_outlet_transport() -> None:
    """Regression test: STANDARD_KE with wall_law=1 + BC_OUTLET_PRESSURE convective outflow stays bounded and accurate."""
    mesh, patches = _make_backward_step_mesh(nx_in=6, nx_out=18, ny_step=6)
    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(
        coupling_mode=SolverCouplingMode.SIMPLE,
        max_iters=120,
        rho=1.0,
        mu=1e-5,
        tol_rel=1e-5,
        alpha_u=0.7,
        alpha_p=0.3,
    )
    tcfg = TurbulenceConfig(
        model=SolverTurbulenceModel.STANDARD_KE,
        wall_law=1,
        k_inlet=0.375,
        omega_inlet=14.855 / (0.09 * 0.375),
    )
    res = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1), turb_cfg=tcfg)
    u = res["u"]
    p = res["p"]
    k = res["turb"][:, 0]
    eps = res["turb"][:, 1]
    assert np.all(np.isfinite(u)) and np.all(np.isfinite(p))
    assert np.all(np.isfinite(k)) and np.all(np.isfinite(eps))
    assert float(np.min(k)) >= 0.0 and float(np.max(k)) < 25.0
    assert float(np.min(eps)) >= 0.0 and float(np.max(eps)) < 5e4
    assert float(np.max(np.linalg.norm(u, axis=1))) < 15.0
    # Verify convective outflow at outlet cells (k does not pile up at outlet)
    x_max = float(np.max(mesh.cell_centres[:, 0]))
    outlet_mask = mesh.cell_centres[:, 0] > (x_max - 0.1 * (x_max - float(np.min(mesh.cell_centres[:, 0]))))
    assert float(np.mean(k[outlet_mask])) > 1e-4
    assert float(np.max(k[outlet_mask])) < 10.0


def test_p3a_abi_and_line_budget() -> None:
    """Verify ABI compatibility + < 800 lines per Phase 3A file."""
    assert verify_solver_abi_against_schema(require_dll=True)["native_checked"]
    root = pathlib.Path(__file__).resolve().parents[1]
    for rel in (
        "backend/solver/native/include/turbulence_rans.hpp",
        "backend/solver/native/include/turbulence_les_des.hpp",
        "backend/solver/native/include/turbulence_transition_rsm.hpp",
        "backend/solver/native/include/turbulence_step.hpp",
        "backend/solver/native/src/flow_solver_ex.cpp",
        "backend/solver/solver_ex.py",
        "tests/test_solver_phase3a_turbulence.py",
    ):
        nlines = len((root / rel).read_text(encoding="utf-8").splitlines())
        assert nlines < 800, f"{rel} exceeded 800 lines ({nlines})"


@pytest.mark.wsl_openfoam
def test_p3a_wsl_openfoam_geko_and_rng_ke() -> None:
    """Cross-validate GEKO and RNGkEpsilon against OpenFOAM v2606 simpleFoam on backward-facing step (< 5%)."""
    mesh, patches = _make_backward_step_mesh(nx_in=10, nx_out=30, ny_step=8)
    solver = ExtendedFVMSolver()
    cfg = NativeSolverConfig(coupling_mode=SolverCouplingMode.SIMPLE, max_iters=180, rho=1.0, mu=1.5e-5, tol_rel=1e-6, alpha_u=0.6, alpha_p=0.25)

    for label, of_model, tcfg in (
        (
            "GEKO",
            "GEKO",
            TurbulenceConfig(
                model=SolverTurbulenceModel.GEKO, wall_law=1, k_inlet=0.375, omega_inlet=450.0,
                geko_c_sep=1.75, geko_c_nw=0.5, geko_c_mix=0.3, geko_c_jet=0.9, geko_c_bf_lam=1.0,
            ),
        ),
        (
            "RNGkEpsilon",
            "RNGkEpsilon",
            TurbulenceConfig(
                model=SolverTurbulenceModel.RNG_KE, wall_law=1, k_inlet=0.375, omega_inlet=450.0,
            ),
        ),
    ):
        res_nat = solver.solve_flow_ex(mesh, patches, cfg, exec_cfg=ExecConfig(backend_mode=1, enable_visc_transpose=True), turb_cfg=tcfg)
        eps_in = 0.09 * 0.375 * 450.0
        extra_coeffs = "GekoCoeffs { Csep 1.75; Cnw 0.5; Cmix 0.3; Cjet 0.9; }" if of_model == "GEKO" else ""
        of_div = (
            "div(phi,k) bounded Gauss upwind; div(phi,omega) bounded Gauss upwind;"
            if of_model == "GEKO"
            else "div(phi,k) bounded Gauss upwind; div(phi,epsilon) bounded Gauss upwind;"
        )
        case_dir = f"/tmp/cfd_p3a_{label.lower()}"
        case_sh = rf"""source /usr/lib/openfoam/openfoam2606/etc/bashrc >/dev/null 2>&1 || true
set -e
rm -rf {case_dir} && mkdir -p {case_dir}/0 {case_dir}/constant {case_dir}/system
cat > {case_dir}/system/controlDict << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object controlDict; }}
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 300; deltaT 1; writeControl timeStep; writeInterval 300;
EOF
cat > {case_dir}/system/fvSchemes << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object fvSchemes; }}
ddtSchemes {{ default steadyState; }}
gradSchemes {{ default Gauss linear; }}
divSchemes {{ default none; div(phi,U) bounded Gauss upwind; {of_div} div((nuEff*dev2(T(grad(U))))) Gauss linear; }}
laplacianSchemes {{ default Gauss linear corrected; }}
interpolationSchemes {{ default linear; }}
snGradSchemes {{ default corrected; }}
wallDist {{ method meshWave; }}
EOF
cat > {case_dir}/system/fvSolution << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object fvSolution; }}
solvers {{ p {{ solver GAMG; tolerance 1e-8; relTol 0.01; smoother GaussSeidel; }} "(U|k|omega|epsilon)" {{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.05; }} }}
SIMPLE {{ nNonOrthogonalCorrectors 0; consistent yes; residualControl {{ p 1e-5; U 1e-5; }} }}
relaxationFactors {{ equations {{ U 0.6; k 0.7; omega 0.7; epsilon 0.7; }} fields {{ p 0.25; }} }}
EOF
cat > {case_dir}/constant/transportProperties << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object transportProperties; }}
transportModel Newtonian; nu 1.5e-5;
EOF
cat > {case_dir}/constant/turbulenceProperties << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object turbulenceProperties; }}
simulationType RAS; RAS {{ RASModel {of_model}; turbulence on; printCoeffs on; {extra_coeffs} }}
EOF
cat > {case_dir}/system/blockMeshDict << 'EOF'
FoamFile {{ version 2.0; format ascii; class dictionary; object blockMeshDict; }}
scale 0.0254;
vertices ( (-2 1 0) (0 1 0) (0 1 0.3937) (-2 1 0.3937) (-2 2 0) (0 2 0) (0 2 0.3937) (-2 2 0.3937) (0 0 0) (8 0 0) (8 0 0.3937) (0 0 0.3937) (8 1 0) (8 1 0.3937) (8 2 0) (8 2 0.3937) );
blocks ( hex (0 1 5 4 3 2 6 7) (10 8 1) simpleGrading (1 1 1) hex (8 9 12 1 11 10 13 2) (30 8 1) simpleGrading (1 1 1) hex (1 12 14 5 2 13 15 6) (30 8 1) simpleGrading (1 1 1) );
boundary (
  inlet {{ type patch; faces ((0 4 7 3)); }}
  outlet {{ type patch; faces ((9 10 13 12) (12 13 15 14)); }}
  walls {{ type wall; faces ((0 1 2 3) (4 5 6 7) (8 11 2 1) (8 9 10 11) (5 14 15 6)); }}
  frontAndBack {{ type empty; faces ((0 1 5 4) (8 9 12 1) (1 12 14 5) (3 2 6 7) (11 10 13 2) (2 13 15 6)); }}
);
EOF
cat > {case_dir}/0/U << 'EOF'
FoamFile {{ version 2.0; format ascii; class volVectorField; object U; }}
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField {{ inlet {{ type fixedValue; value uniform (10 0 0); }} outlet {{ type zeroGradient; }} walls {{ type noSlip; }} frontAndBack {{ type empty; }} }}
EOF
cat > {case_dir}/0/p << 'EOF'
FoamFile {{ version 2.0; format ascii; class volScalarField; object p; }}
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField {{ inlet {{ type zeroGradient; }} outlet {{ type fixedValue; value uniform 0; }} walls {{ type zeroGradient; }} frontAndBack {{ type empty; }} }}
EOF
cat > {case_dir}/0/k << 'EOF'
FoamFile {{ version 2.0; format ascii; class volScalarField; object k; }}
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0.375;
boundaryField {{ inlet {{ type fixedValue; value uniform 0.375; }} outlet {{ type inletOutlet; inletValue uniform 0.375; value uniform 0.375; }} walls {{ type kqRWallFunction; value uniform 0.375; }} frontAndBack {{ type empty; }} }}
EOF
cat > {case_dir}/0/omega << 'EOF'
FoamFile {{ version 2.0; format ascii; class volScalarField; object omega; }}
dimensions [0 0 -1 0 0 0 0]; internalField uniform 450;
boundaryField {{ inlet {{ type fixedValue; value uniform 450; }} outlet {{ type inletOutlet; inletValue uniform 450; value uniform 450; }} walls {{ type omegaWallFunction; value uniform 450; }} frontAndBack {{ type empty; }} }}
EOF
cat > {case_dir}/0/epsilon << 'EOF'
FoamFile {{ version 2.0; format ascii; class volScalarField; object epsilon; }}
dimensions [0 2 -3 0 0 0 0]; internalField uniform {eps_in};
boundaryField {{ inlet {{ type fixedValue; value uniform {eps_in}; }} outlet {{ type inletOutlet; inletValue uniform {eps_in}; value uniform {eps_in}; }} walls {{ type epsilonWallFunction; value uniform {eps_in}; }} frontAndBack {{ type empty; }} }}
EOF
cat > {case_dir}/0/nut << 'EOF'
FoamFile {{ version 2.0; format ascii; class volScalarField; object nut; }}
dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;
boundaryField {{ inlet {{ type calculated; value uniform 0; }} outlet {{ type calculated; value uniform 0; }} walls {{ type nutkWallFunction; value uniform 0; }} frontAndBack {{ type empty; }} }}
EOF
cd {case_dir} && blockMesh > blockMesh.log && simpleFoam > simpleFoam.log
python3 - << 'PY'
import json, os, re
tdirs = [d for d in os.listdir('{case_dir}') if re.fullmatch(r'\d+(?:\.\d+)?', d) and float(d) > 0]
latest = max(tdirs, key=float)
utxt = open(f'{case_dir}/{{latest}}/U').read()
m = re.search(r'internalField\s+nonuniform\s+List<vector>\s+\d+\s*\((.*?)\)\s*;', utxt, re.S)
vals = [tuple(map(float, ln.strip('() ').split())) for ln in m.group(1).strip().splitlines()]
ptxt = open(f'{case_dir}/{{latest}}/p').read()
mp = re.search(r'internalField\s+nonuniform\s+List<scalar>\s+\d+\s*\((.*?)\)\s*;', ptxt, re.S)
pvals = [float(x) for x in mp.group(1).strip().splitlines()]
print("OF_JSON:" + json.dumps({{"time": latest, "u_mean_x": sum(v[0] for v in vals)/len(vals), "u_max": max(v[0] for v in vals), "p_span": max(pvals)-min(pvals)}}))
PY
"""
        proc = subprocess.run(["wsl", "bash", "-lc", case_sh], capture_output=True, text=True)
        assert proc.returncode == 0, f"WSL {label} failed:\n{proc.stdout}\n{proc.stderr}"
        of_res = json.loads([ln for ln in proc.stdout.splitlines() if ln.startswith("OF_JSON:")][0][len("OF_JSON:"):])
        nat_umax, nat_umean = float(np.max(res_nat["u"][:, 0])), float(np.mean(res_nat["u"][:, 0]))
        nat_pspan = float(np.max(res_nat["p"]) - np.min(res_nat["p"]))
        print(f"{label} native={nat_umax:.4f}/{nat_umean:.4f}/{nat_pspan:.4f} vs OpenFOAM(t={of_res['time']})={of_res['u_max']:.4f}/{of_res['u_mean_x']:.4f}/{of_res['p_span']:.4f}")
        assert abs(nat_umax - of_res["u_max"]) / of_res["u_max"] < 0.05
        assert abs(nat_umean - of_res["u_mean_x"]) / of_res["u_mean_x"] < 0.05


def test_k_omega_sst_high_ar_skewed_wls_stays_bounded() -> None:
    """Mavriplis WLS safeguard keeps k-omega SST bounded on 200:1 wall-graded skewed 2D channel."""
    nx, ny = 16, 12
    lx, ly, lz = 1.6, 0.2, 0.02
    xs = np.linspace(0.0, lx, nx + 1)
    # Symmetric wall clustering (~200:1 aspect ratio between wall row and mid-channel row)
    t = np.linspace(-1.0, 1.0, ny + 1)
    beta = 2.8
    ys = 0.5 * ly * (1.0 + np.tanh(beta * t) / np.tanh(beta))
    zs = np.array([0.0, lz])
    pts = []
    pidx: Dict[Tuple[int, int, int], int] = {}
    for k in range(2):
        for j in range(ny + 1):
            # Alternate slight streamwise skew on interior rows so w=1/d^2 WLS amplification spikes
            dx_skew = 0.012 * (1.0 if (j % 2 == 1) else -1.0) if (0 < j < ny) else 0.0
            for i in range(nx + 1):
                x = xs[i] + (dx_skew if (0 < i < nx) else 0.0)
                pidx[(i, j, k)] = len(pts)
                pts.append([x, ys[j], zs[k]])
    cells = [
        np.array([
            pidx[(i, j, 0)], pidx[(i + 1, j, 0)], pidx[(i + 1, j + 1, 0)], pidx[(i, j + 1, 0)],
            pidx[(i, j, 1)], pidx[(i + 1, j, 1)], pidx[(i + 1, j + 1, 1)], pidx[(i, j + 1, 1)],
        ], dtype=np.int64)
        for j in range(ny) for i in range(nx)
    ]
    raw = compute_difvm_topology_native(np.array(pts, dtype=np.float64), cells)
    int_idx = np.where(raw.neighbour >= 0)[0]
    bnd_idx = np.where(raw.neighbour < 0)[0]
    buckets: Dict[str, List[int]] = {"inlet": [], "outlet": [], "walls": [], "frontAndBack": []}
    for f in bnd_idx:
        xc, yc, zc = raw.face_centres[f]
        if abs(xc) < 1e-6:
            buckets["inlet"].append(int(f))
        elif abs(xc - lx) < 1e-6:
            buckets["outlet"].append(int(f))
        elif abs(zc) < 1e-6 or abs(zc - lz) < 1e-6:
            buckets["frontAndBack"].append(int(f))
        else:
            buckets["walls"].append(int(f))
    perm = list(int_idx)
    patches: List[PatchBC] = []
    cursor = len(int_idx)
    u_in = 10.0
    for pid, pname in enumerate(("inlet", "outlet", "walls", "frontAndBack")):
        flist = buckets[pname]
        perm.extend(flist)
        if pname == "inlet":
            bc, uv = SolverPatchBcType.INLET_VELOCITY, (u_in, 0.0, 0.0)
        elif pname == "outlet":
            bc, uv = SolverPatchBcType.OUTLET_PRESSURE, (0.0, 0.0, 0.0)
        elif pname == "frontAndBack":
            bc, uv = SolverPatchBcType.EMPTY, (0.0, 0.0, 0.0)
        else:
            bc, uv = SolverPatchBcType.WALL_NOSLIP, (0.0, 0.0, 0.0)
        patches.append(PatchBC(pname, cursor, len(flist), bc, SolverThermalBcType.ZERO_GRADIENT, uv, 0.0, 300.0, 0.0, 0, pid))
        cursor += len(flist)
    p_arr = np.asarray(perm, dtype=np.int64)
    faces = [raw.face_nodes[raw.face_offsets[f]:raw.face_offsets[f + 1]] for f in perm]
    mesh = UnstructuredMesh(
        points=raw.points, faces=faces, cells=raw.cells,
        owner=raw.owner[p_arr], neighbour=raw.neighbour[p_arr],
        face_areas=raw.face_areas[p_arr], face_centres=raw.face_centres[p_arr],
        cell_centres=raw.cell_centres, cell_volumes=raw.cell_volumes,
        delta_f=raw.delta_f[p_arr], k_f=raw.k_f[p_arr],
        boundaries={p.name: (p.start_face, p.num_faces) for p in patches},
    )
    cfg = NativeSolverConfig(
        coupling_mode=SolverCouplingMode.SIMPLE, max_iters=30, rho=1.0, mu=1.5e-5,
        alpha_u=0.6, alpha_p=0.25, tol_rel=1e-4, use_wls_grad=1,
    )
    tcfg = TurbulenceConfig(
        model=int(SolverTurbulenceModel.K_OMEGA_SST), wall_law=1,
        k_inlet=0.05, omega_inlet=500.0,
    )
    res = ExtendedFVMSolver().solve_flow_ex(mesh, patches, cfg, turb_cfg=tcfg)
    assert res["report"].status == 0
    assert np.all(np.isfinite(res["u"])) and np.all(np.isfinite(res["p"]))
    u_max = float(np.max(np.linalg.norm(res["u"], axis=1)))
    assert u_max < 10.0 * u_in, f"High-AR skewed WLS SST blew up: u_max={u_max}"

