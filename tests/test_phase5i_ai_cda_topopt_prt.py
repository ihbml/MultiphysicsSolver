"""Phase 5I verification suite:
  1. GLOBE Karras-Morton Barnes-Hut pre-mesh aero preview + E(3) invariance +
     Shifted-Log AdaLN-Transolver warm-start + IPC `geometry.preview_globe`.
  2. CDA implicit Gaussian-RBF sensor nudging & discrete adjoint parameter inversion
     + Shift-Invert Arnoldi stability & Resolvent gain adjoint (arXiv:2605.04884).
  3. TopOpt Virtual Connectivity Diffusion Field (floating island / trapped pocket)
     & Brinkman-consistent k-omega SST turbulence penalization + complex-step adjoints.
  4. Native license-free Siemens NX .prt (SPLMSSTR + ISO-14306 JT v9.4) parser
     against ALL 3 real .prt files in isolation (no companion fallback files!).
"""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest

from backend.geometry.models import SurfaceMesh
from backend.geometry.parsers import PRTParser
from backend.geometry.pipeline import CADGeometryEngine
from backend.ipc.service import IPCService
from backend.meshing.models import UnstructuredMesh
from backend.optimization import (
    BrinkmanSstConfig,
    ConnectivityConfig,
    eval_brinkman_sst,
    eval_connectivity,
    verify_brinkman_sst_cs,
    verify_connectivity_cs,
)
from backend.solver.cda_resolvent import (
    SensorProbe,
    run_cda_nudging_and_inversion,
    verify_stability_resolvent_adjoint,
)
from backend.solver.globe_preview import (
    FourierOctaveEncoder,
    ShiftedLogTurbulenceTransform,
    TransolverWarmStartAdapter,
    preview_cad_aerodynamics,
)
from backend.solver.ml_bridge import OnnxZeroCopySession
from backend.solver.native_driver import PatchBC, SolverPatchBcType
from backend.solver.onnx_mini_builder import write_mlp_onnx_model


def _make_icosphere(subdivisions: int = 2, radius: float = 0.5) -> tuple[np.ndarray, np.ndarray]:
    t = (1.0 + np.sqrt(5.0)) / 2.0
    verts = np.array(
        [
            [-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0],
            [0, -1, t], [0, 1, t], [0, -1, -t], [0, 1, -t],
            [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1],
        ],
        dtype=np.float64,
    )
    verts /= np.linalg.norm(verts, axis=1, keepdims=True)
    faces = np.array(
        [
            [0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11],
            [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
            [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9],
            [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1],
        ],
        dtype=np.int32,
    )
    for _ in range(subdivisions):
        edge_mid: dict[tuple[int, int], int] = {}
        vlist = verts.tolist()
        new_faces = []

        def _mid(a: int, b: int) -> int:
            key = (min(a, b), max(a, b))
            if key not in edge_mid:
                m = 0.5 * (np.asarray(vlist[a]) + np.asarray(vlist[b]))
                m /= np.linalg.norm(m)
                edge_mid[key] = len(vlist)
                vlist.append(m.tolist())
            return edge_mid[key]

        for a, b, c in faces:
            ab, bc, ca = _mid(int(a), int(b)), _mid(int(b), int(c)), _mid(int(c), int(a))
            new_faces.extend([[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]])
        verts = np.asarray(vlist, dtype=np.float64)
        faces = np.asarray(new_faces, dtype=np.int32)
    return verts * radius, faces


def _build_hex_mesh(
    nx: int,
    ny: int,
    nz: int,
    lx: float = 1.0,
    ly: float = 1.0,
    lz: float = 0.5,
    skew: float = 0.0,
) -> tuple[UnstructuredMesh, list[PatchBC]]:
    dx, dy, dz = lx / nx, ly / ny, lz / nz
    pts = np.zeros(((nx + 1) * (ny + 1) * (nz + 1), 3), dtype=np.float64)

    def _pid(i: int, j: int, k: int) -> int:
        return (k * (ny + 1) + j) * (nx + 1) + i

    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                x, y, z = i * dx, j * dy, k * dz
                if skew != 0.0 and 0 < i < nx and 0 < j < ny:
                    x += skew * dx * np.sin(np.pi * y / ly)
                    y += skew * dy * np.sin(np.pi * x / lx)
                pts[_pid(i, j, k)] = (x, y, z)

    def _cid(i: int, j: int, k: int) -> int:
        return (k * ny + j) * nx + i

    owner_list: list[int] = []
    neigh_list: list[int] = []
    fc_list: list[np.ndarray] = []
    fa_list: list[np.ndarray] = []

    def _quad(a: int, b: int, c: int, d: int, own: int, nei: int) -> None:
        pa, pb, pc, pd = pts[a], pts[b], pts[c], pts[d]
        c0 = 0.25 * (pa + pb + pc + pd)
        area = 0.5 * (np.cross(pb - pa, pc - pa) + np.cross(pc - pa, pd - pa))
        owner_list.append(own)
        neigh_list.append(nei)
        fc_list.append(c0)
        fa_list.append(area)

    # Internal faces
    for k in range(nz):
        for j in range(ny):
            for i in range(nx - 1):
                _quad(_pid(i + 1, j, k), _pid(i + 1, j + 1, k), _pid(i + 1, j + 1, k + 1), _pid(i + 1, j, k + 1), _cid(i, j, k), _cid(i + 1, j, k))
    for k in range(nz):
        for j in range(ny - 1):
            for i in range(nx):
                _quad(_pid(i, j + 1, k), _pid(i, j + 1, k + 1), _pid(i + 1, j + 1, k + 1), _pid(i + 1, j + 1, k), _cid(i, j, k), _cid(i, j + 1, k))
    for k in range(nz - 1):
        for j in range(ny):
            for i in range(nx):
                _quad(_pid(i, j, k + 1), _pid(i + 1, j, k + 1), _pid(i + 1, j + 1, k + 1), _pid(i, j + 1, k + 1), _cid(i, j, k), _cid(i, j, k + 1))

    # Boundary patches
    patches: list[PatchBC] = []
    # inlet (-x)
    sf = len(owner_list)
    for k in range(nz):
        for j in range(ny):
            _quad(_pid(0, j, k), _pid(0, j, k + 1), _pid(0, j + 1, k + 1), _pid(0, j + 1, k), _cid(0, j, k), -1)
    patches.append(PatchBC("inlet", sf, len(owner_list) - sf, SolverPatchBcType.INLET_VELOCITY, u_val=(1.0, 0.0, 0.0), patch_id=0))

    # outlet (+x)
    sf = len(owner_list)
    for k in range(nz):
        for j in range(ny):
            _quad(_pid(nx, j, k), _pid(nx, j + 1, k), _pid(nx, j + 1, k + 1), _pid(nx, j, k + 1), _cid(nx - 1, j, k), -1)
    patches.append(PatchBC("outlet", sf, len(owner_list) - sf, SolverPatchBcType.OUTLET_PRESSURE, p_val=0.0, patch_id=1))

    # walls (-y, +y, -z, +z)
    sf = len(owner_list)
    for k in range(nz):
        for i in range(nx):
            _quad(_pid(i, 0, k), _pid(i + 1, 0, k), _pid(i + 1, 0, k + 1), _pid(i, 0, k + 1), _cid(i, 0, k), -1)
            _quad(_pid(i, ny, k), _pid(i, ny, k + 1), _pid(i + 1, ny, k + 1), _pid(i + 1, ny, k), _cid(i, ny - 1, k), -1)
    for j in range(ny):
        for i in range(nx):
            _quad(_pid(i, j, 0), _pid(i, j + 1, 0), _pid(i + 1, j + 1, 0), _pid(i + 1, j, 0), _cid(i, j, 0), -1)
            _quad(_pid(i, j, nz), _pid(i + 1, j, nz), _pid(i + 1, j + 1, nz), _pid(i, j + 1, nz), _cid(i, j, nz - 1), -1)
    patches.append(PatchBC("walls", sf, len(owner_list) - sf, SolverPatchBcType.WALL_NOSLIP, patch_id=2))

    nc = nx * ny * nz
    owner = np.asarray(owner_list, dtype=np.int64)
    neighbour = np.asarray(neigh_list, dtype=np.int64)
    face_centres = np.asarray(fc_list, dtype=np.float64)
    face_areas = np.asarray(fa_list, dtype=np.float64)
    cc = np.zeros((nc, 3), dtype=np.float64)
    cv = np.zeros(nc, dtype=np.float64)
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                cid = _cid(i, j, k)
                nodes = [
                    pts[_pid(i, j, k)], pts[_pid(i + 1, j, k)],
                    pts[_pid(i + 1, j + 1, k)], pts[_pid(i, j + 1, k)],
                    pts[_pid(i, j, k + 1)], pts[_pid(i + 1, j, k + 1)],
                    pts[_pid(i + 1, j + 1, k + 1)], pts[_pid(i, j + 1, k + 1)],
                ]
                cc[cid] = np.mean(nodes, axis=0)
    # Exact cell volumes via divergence sum (x_f . S_f) / 3
    for f in range(len(owner)):
        div_term = float(np.dot(face_centres[f], face_areas[f])) / 3.0
        cv[owner[f]] += div_term
        if neighbour[f] >= 0:
            cv[neighbour[f]] -= div_term
    # Orient outward normals consistency safeguard
    neg = cv < 0
    if np.any(neg):
        face_areas = -face_areas
        cv = -cv

    mesh = UnstructuredMesh(
        points=pts,
        cells=[],
        owner=owner,
        neighbour=neighbour,
        face_areas=face_areas,
        face_centres=face_centres,
        cell_centres=cc,
        cell_volumes=cv,
        delta_f=np.zeros((len(owner), 3), dtype=np.float64),
        k_f=np.zeros((len(owner), 3), dtype=np.float64),
        boundaries={p.name: (p.start_face, p.num_faces) for p in patches},
    )
    return mesh, patches


def test_globe_e3_invariance_nonwatertight_speed_and_ipc():
    verts, faces = _make_icosphere(subdivisions=3, radius=0.5)  # 1280 faces
    q_pts = np.array([[1.2, 0.2, 0.1], [0.0, 0.9, -0.3], [-1.0, 0.0, 0.4]], dtype=np.float64)
    u_inf = np.array([15.0, 2.0, -1.0], dtype=np.float64)

    # Exact E(3) rotation + translation invariance/equivariance (theta_mac = 0)
    rng = np.random.default_rng(123)
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1.0
    shift = np.array([3.5, -2.1, 1.7], dtype=np.float64)

    res0 = preview_cad_aerodynamics(verts, faces, u_inf=tuple(u_inf), query_points=q_pts, theta_mac=0.0)
    res1 = preview_cad_aerodynamics(
        verts @ Q.T + shift,
        faces,
        u_inf=tuple(u_inf @ Q.T),
        query_points=q_pts @ Q.T + shift,
        theta_mac=0.0,
    )
    np.testing.assert_allclose(res0.cp_surf, res1.cp_surf, atol=1e-12)
    np.testing.assert_allclose(res0.cp_query, res1.cp_query, atol=1e-12)
    np.testing.assert_allclose(res0.u_query @ Q.T, res1.u_query, atol=1e-12)
    assert abs(res0.cl_est - res1.cl_est) < 1e-12
    assert abs(res0.cd_p_est - res1.cd_p_est) < 1e-12
    assert abs(res0.cd_f_est - res1.cd_f_est) < 1e-12

    # Non-watertight robustness (drop 50% of triangles!)
    half_faces = faces[::2]
    res_half = preview_cad_aerodynamics(verts, half_faces, u_inf=tuple(u_inf), theta_mac=0.5)
    assert np.all(np.isfinite(res_half.cp_surf))
    assert np.all(np.isfinite(res_half.tau_w_surf))

    # Throughput gate: 5120 faces with Barnes-Hut well under 200 ms
    v_hi, f_hi = _make_icosphere(subdivisions=4, radius=0.5)  # 5120 faces
    res_hi = preview_cad_aerodynamics(v_hi, f_hi, u_inf=(15.0, 0.0, 0.0), query_points=q_pts, theta_mac=0.5)
    total_ms = res_hi.tree_build_ms + res_hi.surf_eval_ms + res_hi.query_eval_ms
    assert total_ms < 200.0, f"GLOBE preview took {total_ms:.2f} ms (limit < 200 ms)"

    # IPC endpoint geometry.preview_globe
    svc = IPCService()
    hello = svc.endpoint_system_hello({})
    for cap in ("globe_premesh_preview", "cda_resolvent_adjoint", "native_prt_jt_parser"):
        assert cap in hello["capabilities"]
    svc._geometry_cache["geo_globe"] = {"mesh": SurfaceMesh(vertices=verts, faces=faces)}
    rpc = svc.endpoint_geometry_preview_globe(
        {"geometry_id": "geo_globe", "u_inf": [10.0, 0.0, 0.0], "theta_mac": 0.5}
    )
    assert rpc["n_faces"] == len(faces)
    assert len(rpc["cp_surf"]) == len(faces)
    assert rpc["elapsed_ms"] < 200.0


def test_transolver_shifted_log_fourier_and_onnx_warmstart(tmp_path: Path):
    tf = ShiftedLogTurbulenceTransform(chi_0=1e-2, shift_f=1e-6, chi_min=1e-8)
    vals = np.array([1e-5, 1e-3, 0.1, 10.0], dtype=np.float64)
    np.testing.assert_allclose(tf.decode(tf.encode(vals)), vals, rtol=1e-12, atol=1e-14)
    # Extreme negative/positive/NaN outputs must remain strictly positive & finite
    bad = np.array([-50.0, 50.0, np.nan, -np.inf, np.inf], dtype=np.float64)
    dec = tf.decode(bad)
    assert np.all(np.isfinite(dec)) and np.all(dec >= tf.chi_min)

    enc = FourierOctaveEncoder(base_wavelength=1.0, n_octaves=4)
    coords = np.array([[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]], dtype=np.float64)
    feats = enc.encode(coords)
    assert feats.shape == (2, 24) and np.all(np.isfinite(feats))

    # End-to-end live OnnxZeroCopySession -> TransolverWarmStartAdapter
    in_dim = 3 + 1 + 24  # xyz + wall_distance + 4-octave Fourier
    rng = np.random.default_rng(1)
    w0 = rng.normal(0.0, 0.1, size=(in_dim, 16)).astype(np.float32)
    b0 = np.zeros(16, dtype=np.float32)
    w1 = rng.normal(0.0, 0.1, size=(16, 7)).astype(np.float32)  # u,v,w,p,k,omega,nut
    b1 = np.array([0.0, 0.0, 0.0, 0.0, -2.0, 4.0, -5.0], dtype=np.float32)
    model_p = write_mlp_onnx_model(tmp_path / "adaln_transolver_mock.onnx", [(w0, b0), (w1, b1)])

    with OnnxZeroCopySession(model_p, intra_threads=1) as sess:
        adapter = TransolverWarmStartAdapter(
            session=sess,
            u_inf=(12.0, 0.0, 0.0),
            p_inf=101325.0,
            fourier_encoder=enc,
        )
        cc = rng.uniform(0.0, 1.0, size=(32, 3))
        wd = rng.uniform(1e-4, 0.5, size=(32,))
        ws, rep = adapter.predict_warm_start(cc, wd)
        assert rep.zero_copy_in is True and rep.zero_copy_out is True
        assert ws["u0"].shape == (32, 3)
        assert np.all(ws["k0"] > 0.0) and np.all(ws["omega0"] > 0.0) and np.all(ws["nut0"] > 0.0)


def test_cda_sensor_nudging_inversion_and_resolvent_adjoint():
    mesh, patches = _build_hex_mesh(6, 3, 2, lx=1.0, ly=0.5, lz=0.4)
    c_patches = [p.to_c() for p in patches]
    cc = mesh.cell_centres
    probe_idx = [1, 4, 8, 12, 16, 22, 28, 33]
    # Run once with mu_da=0 at true params (phi_in=5, src_q=8, diff_D=0.12) to synthesize sensor data
    dummy = [SensorProbe(x=tuple(cc[probe_idx[0]]), obs_val=0.0, radius=0.25, weight=1.0)]
    rep_true = run_cda_nudging_and_inversion(
        mesh.owner, mesh.neighbour, mesh.cell_centres, mesh.cell_volumes,
        mesh.face_centres, mesh.face_areas, c_patches, dummy,
        mu_da=0.0, init_params=(5.0, 8.0, 0.12), max_opt_iters=0,
    )
    probes = [
        SensorProbe(x=tuple(cc[idx]), obs_val=float(rep_true.phi_nudged[idx]), radius=0.03, weight=1.0)
        for idx in probe_idx
    ]
    rep = run_cda_nudging_and_inversion(
        mesh.owner, mesh.neighbour, mesh.cell_centres, mesh.cell_volumes,
        mesh.face_centres, mesh.face_areas, c_patches, probes,
        mu_da=25.0, init_params=(1.5, 2.0, 0.08), max_opt_iters=50,
    )
    assert rep.max_grad_diff_vs_cs < 1e-12
    assert rep.misfit_final < rep.misfit_initial * 1e-4
    assert rep.misfit_final < rep.misfit_unnudged * 1e-4
    assert abs(rep.params[0] - 5.0) < 0.05
    assert abs(rep.params[1] - 8.0) < 0.15

    stab = verify_stability_resolvent_adjoint(nx=4, ny=4, nz=4, theta_damp=1.2, omega_target=1.8)
    assert stab.biorthog_err < 1e-12
    assert stab.eigen_residual < 1e-10
    assert stab.d_sigma_abs_err < 1e-8
    assert stab.d_gain_abs_err < 1e-8


def test_topopt_connectivity_and_brinkman_sst_complex_step():
    mesh, patches = _build_hex_mesh(5, 3, 3, lx=1.0, ly=0.6, lz=0.6, skew=0.08)
    nc = mesh.num_cells

    # Mode 0: true interior floating solid island (i=2, j=1, k=1 — detached from all Dirichlet walls)
    g_island = np.ones(nc, dtype=np.float64)
    g_island[(1 * 3 + 1) * 5 + 2] = 0.0
    res_isl = eval_connectivity(mesh, patches, g_island, ConnectivityConfig(mode=0))
    assert res_isl.converged and res_isl.phi_max > 10.0

    # Smooth intermediate design field for exact complex-step gradient parity
    rng = np.random.default_rng(9)
    g_mid = rng.uniform(0.25, 0.85, size=nc)
    cs_m0 = verify_connectivity_cs(mesh, patches, g_mid, ConnectivityConfig(mode=0))
    cs_m1 = verify_connectivity_cs(mesh, patches, g_mid, ConnectivityConfig(mode=1))
    assert cs_m0 < 1e-12
    assert cs_m1 < 1e-12

    # Brinkman-consistent k-omega SST turbulence suppression + non-frozen complex-step adjoint
    u_field = np.tile(np.array([1.2, 0.15, -0.05], dtype=np.float64), (nc, 1))
    g_sst = np.ones(nc, dtype=np.float64)
    g_sst[:4] = 0.0  # solid block
    cfg_sst = BrinkmanSstConfig(alpha_turb_max=1e4, k_inlet=0.05, omega_inlet=10.0, omega_wall=1e3)
    res_sst = eval_brinkman_sst(mesh, patches, u_field, g_sst, cfg_sst)
    assert res_sst.primal_converged and res_sst.adjoint_converged
    assert res_sst.k_solid_ratio < 1e-3
    assert abs(res_sst.omega_solid_ratio - 1.0) < 0.02
    assert res_sst.nut_solid_max < 1e-10

    cs_sst = verify_brinkman_sst_cs(
        mesh, patches, u_field, g_mid,
        BrinkmanSstConfig(alpha_turb_max=100.0, k_inlet=0.05, omega_inlet=10.0, omega_wall=1e3),
    )
    assert cs_sst < 1e-11


@pytest.mark.parametrize(
    "rel_path,min_verts,min_faces",
    [
        ("resources/CADTestSamples/TestCAD.prt", 8, 12),
        ("resources/CADTestSamples/ComplexGeometryExample/BladeRev1CFD.prt", 1500, 3000),
        ("resources/CADTestSamples/ComplexGeometryExample/BladeFullRev1CFD.prt", 1800, 3500),
    ],
)
def test_native_prt_parser_isolated_no_fallback(tmp_path: Path, rel_path: str, min_verts: int, min_faces: int):
    root = Path(__file__).resolve().parent.parent
    src = root / rel_path
    if not src.is_file():
        pytest.skip(f"Missing sample asset: {src}")

    # Copy ONLY the .prt file into an empty temp directory so fallback is impossible
    isolated = tmp_path / src.name
    shutil.copy2(src, isolated)

    eng = CADGeometryEngine()
    eng.load(isolated, allow_cad_fallback=False, prt_mode="native_jt")
    mesh = eng.current_mesh
    assert mesh is not None
    assert len(mesh.vertices) >= min_verts
    assert len(mesh.faces) >= min_faces
    assert np.all(np.isfinite(mesh.vertices))
    assert mesh.metadata.get("format") == "nx_prt_jt"
    assert mesh.metadata.get("body_count", 0) >= 1

    # Also test direct PRTParser API
    direct = PRTParser().parse(isolated, source="auto")
    assert len(direct.faces) == len(mesh.faces)
    if src.name == "TestCAD.prt":
        assert len(direct.vertices) == 8 and len(direct.faces) == 12
        bmin = np.min(direct.vertices, axis=0)
        bmax = np.max(direct.vertices, axis=0)
        np.testing.assert_allclose(bmin, [-0.11584559, -0.11584559, 0.0], atol=1e-6)
        np.testing.assert_allclose(bmax, [0.11584559, 0.11584559, 0.2], atol=1e-6)


def test_phase5i_file_size_ratchet():
    root = Path(__file__).resolve().parent.parent
    files = [
        root / "backend" / "solver" / "native" / "include" / "cfd_solver_phase5i_abi.h",
        root / "backend" / "solver" / "native" / "include" / "globe_morton_bh.hpp",
        root / "backend" / "solver" / "native" / "include" / "cda_resolvent_adjoint.hpp",
        root / "backend" / "solver" / "native" / "include" / "opt_brinkman_sst_connectivity.hpp",
        root / "backend" / "solver" / "native" / "src" / "phase5i_advanced_kernels.cpp",
        root / "backend" / "solver" / "globe_preview.py",
        root / "backend" / "solver" / "cda_resolvent.py",
        root / "backend" / "optimization" / "topopt_advanced.py",
        root / "backend" / "geometry" / "parsers" / "_jt_codecs.py",
        root / "backend" / "geometry" / "parsers" / "jt_decoder.py",
        root / "backend" / "geometry" / "parsers" / "prt_parser.py",
    ]
    for f in files:
        lines = len(f.read_text(encoding="utf-8").splitlines())
        assert lines < 800, f"{f.name} has {lines} lines (limit < 800)"
