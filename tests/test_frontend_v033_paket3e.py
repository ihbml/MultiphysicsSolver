"""Contract & E2E tests for Frontend Paket 3.E (M9 3D Visualization + NX .prt SI fix)."""

from __future__ import annotations

import json
from pathlib import Path
import struct

import numpy as np
import pytest

from backend.core._case_ext import write_native_results_to_openfoam
from backend.ipc.optimization_ipc import _build_duct_from_params
from backend.ipc.service import IPCService
from backend.meshing.polymesh_io import export_openfoam_polymesh


def _rpc(svc: IPCService, method: str, params=None, req_id: int = 1):
    payload = {"jsonrpc": "2.0", "method": method, "id": req_id}
    if params is not None:
        payload["params"] = params
    resp = json.loads(svc.handle_request_str(json.dumps(payload)))
    assert "error" not in resp, f"{method} returned error: {resp.get('error')}"
    return resp["result"]


def _make_rich_duct_case(case_dir: Path, nx: int = 6, ny: int = 4, nz: int = 4):
    mesh, _ = _build_duct_from_params(
        {"nx": nx, "ny": ny, "nz": nz, "lx": 0.3, "ly": 0.12, "lz": 0.08}
    )
    export_openfoam_polymesh(mesh, case_dir=case_dir)
    (case_dir / "system").mkdir(parents=True, exist_ok=True)
    cc = np.asarray(mesh.cell_centres, dtype=np.float64)
    # Swirl + axial flow for non-trivial Q-criterion & curved streamlines
    yc = cc[:, 1] - 0.06
    zc = cc[:, 2] - 0.04
    u = np.column_stack([
        5.0 + 4.0 * (cc[:, 0] / 0.3),
        -15.0 * zc,
        15.0 * yc,
    ])
    p = 101325.0 - 500.0 * (cc[:, 0] / 0.3)
    t = 300.0 + 400.0 * (cc[:, 0] / 0.3) + 120.0 * (yc / 0.06) ** 2
    write_native_results_to_openfoam(
        case_dir, "1", u, p, t, ["inlet", "outlet", "wall"], is_compressible=True
    )
    return mesh, u, p, t


@pytest.fixture
def svc(tmp_path: Path) -> IPCService:
    return IPCService(materials_db_dir=tmp_path / "materials_db")


def test_system_hello_paket3e_capabilities_preserve_schema_032(svc: IPCService) -> None:
    res = _rpc(svc, "system.hello", {"protocol_version": "2.0"})
    assert res["backend_version"] == "0.2.0"
    assert res["schema_version"] == "0.3.2"
    for cap in (
        "post_volume_grid_cfdvol01",
        "post_isosurface",
        "post_streamlines",
        "post_wall_spline_probe",
        "post_transient_manifest",
        "nx_prt_multibody_si",
    ):
        assert cap in res["capabilities"], f"Missing capability {cap}"


def test_nx_prt_no_double_scaling_and_multibody_options(svc: IPCService) -> None:
    prt_path = Path("resources/CADTestSamples/ComplexGeometryExample/BladeRev1CFD.prt").resolve()
    assert prt_path.is_file(), f"Missing fixture {prt_path}"

    # No explicit source_unit -> must NOT shrink 1000x
    imp = _rpc(svc, "geometry.import", {"file_path": str(prt_path)})
    span = np.asarray(imp["bounding_box"]["max"]) - np.asarray(imp["bounding_box"]["min"])
    assert span[2] > 0.2, f"Expected ~0.41 m Z-span without double scaling, got {span}"
    assert imp["units"] == "m"
    assert imp["jt_source"] == "fastload"
    assert len(imp["bodies"]) == 18

    # Single-body import & display stream switch
    imp_one = _rpc(svc, "geometry.import", {
        "file_path": str(prt_path),
        "prt_source": "display",
        "body_index": 0,
    })
    assert imp_one["jt_source"] == "display"
    assert len(imp_one["bodies"]) == 1
    assert imp_one["n_triangles"] > 0


def test_post_volume_grid_cfdvol01_scalar_vector_and_q(svc: IPCService, tmp_path: Path) -> None:
    cdir = tmp_path / "vol_case"
    _make_rich_duct_case(cdir)

    out_t = tmp_path / "vol_T.cfdvol01"
    res_t = _rpc(svc, "post.volume_grid", {
        "case_dir": str(cdir), "time_dir": "1", "field": "T",
        "nx": 10, "ny": 6, "nz": 5, "output_buffer_path": str(out_t),
    })
    assert res_t["format"] == "CFDVOL01"
    assert res_t["components"] == 1
    assert res_t["binary_buffer_bytes"] == 52 + 10 * 6 * 5 * 4
    raw = out_t.read_bytes()
    magic, ver, nx, ny, nz, xmin, ymin, zmin, xmax, ymax, zmax, comps = struct.unpack_from("<8sI3I6fI", raw, 0)
    assert magic == b"CFDVOL01" and ver == 1 and (nx, ny, nz, comps) == (10, 6, 5, 1)
    assert xmax > xmin and ymax > ymin and zmax > zmin
    arr_t = np.frombuffer(raw, dtype="<f4", offset=52).reshape(nz, ny, nx)
    assert np.all(np.isfinite(arr_t))
    # X-fastest check: temperature increases along +X (last axis)
    assert float(np.mean(arr_t[:, :, -1])) > float(np.mean(arr_t[:, :, 0])) + 200.0

    # Vector field U
    out_u = tmp_path / "vol_U.cfdvol01"
    res_u = _rpc(svc, "post.volume_grid", {
        "case_dir": str(cdir), "time_dir": "1", "field": "U",
        "nx": 8, "ny": 4, "nz": 4, "output_buffer_path": str(out_u),
    })
    assert res_u["components"] == 3
    assert res_u["binary_buffer_bytes"] == 52 + 8 * 4 * 4 * 3 * 4

    # Derived Q_criterion (not on disk -> computed via native C++20 compute_insitu_fields)
    out_q = tmp_path / "vol_Q.cfdvol01"
    res_q = _rpc(svc, "post.volume_grid", {
        "case_dir": str(cdir), "time_dir": "1", "field": "Q_criterion",
        "nx": 8, "ny": 4, "nz": 4, "output_buffer_path": str(out_q),
    })
    assert res_q["dimensions"] == [0, 0, -2, 0, 0, 0, 0]
    assert res_q["max_value"] > 0.0

    # Outside bounds should yield NaN while interior voxels remain finite
    out_oob = tmp_path / "vol_oob.cfdvol01"
    _rpc(svc, "post.volume_grid", {
        "case_dir": str(cdir), "time_dir": "1", "field": "T",
        "nx": 8, "ny": 6, "nz": 6, "bounds_m": [-0.1, -0.1, -0.1, 0.4, 0.22, 0.18],
        "output_buffer_path": str(out_oob),
    })
    arr_oob = np.frombuffer(out_oob.read_bytes(), dtype="<f4", offset=52)
    assert np.any(np.isnan(arr_oob)) and np.any(np.isfinite(arr_oob))


def test_post_isosurface_cfdgeo01_and_cfdfld01(svc: IPCService, tmp_path: Path) -> None:
    cdir = tmp_path / "iso_case"
    _make_rich_duct_case(cdir)
    geo_out = tmp_path / "iso_T.cfdgeo01"
    sca_out = tmp_path / "iso_T_p.cfdfld01"
    res = _rpc(svc, "post.isosurface", {
        "case_dir": str(cdir), "time_dir": "1", "field": "T",
        "iso_values": [420.0, 560.0], "color_by_field": "p",
        "output_geometry_path": str(geo_out), "output_scalar_path": str(sca_out),
    })
    assert res["n_vertices"] > 0 and res["n_triangles"] > 0
    assert res["geometry_format"] == "CFDGEO01"
    assert res["scalar_format"] == "CFDFLD01"
    assert res["scalar_location"] == "point"
    graw = geo_out.read_bytes()
    gmagic, gver, nv, nt, _aj = struct.unpack_from("<8sIIII", graw, 0)
    assert gmagic == b"CFDGEO01" and gver == 1 and nv == res["n_vertices"] and nt == res["n_triangles"]
    fg_off = 32 + nv * 24 + nv * 12 + nt * 12
    fgrps = np.frombuffer(graw, dtype="<u4", count=nt, offset=fg_off)
    assert set(np.unique(fgrps).tolist()).issubset({0, 1}) and len(np.unique(fgrps)) == 2

    sraw = sca_out.read_bytes()
    smagic, sver, nel, ncomp = struct.unpack_from("<8sIQI", sraw, 0)
    assert smagic == b"CFDFLD01" and sver == 1 and nel == nv and ncomp == 1
    assert res["scalar_buffer_bytes"] == 52 + nv * 4


def test_post_streamlines_wall_spline_probes_and_transient_manifest(svc: IPCService, tmp_path: Path) -> None:
    cdir = tmp_path / "sl_case"
    mesh, u, p, t = _make_rich_duct_case(cdir)
    sl = _rpc(svc, "post.streamlines", {
        "case_dir": str(cdir), "time_dir": "1",
        "seeds": [[0.15, 0.06, 0.04], [0.15, 0.09, 0.05]],
        "direction": "both", "max_steps": 40, "step_size_m": 0.005,
        "sample_fields": ["U", "p", "T"],
    })
    assert len(sl["streamlines"]) == 2
    assert sl["dimensions"]["T"] == [0, 0, 0, 1, 0, 0, 0]
    for sline in sl["streamlines"]:
        assert len(sline["points"]) > 1
        assert len(sline["s_m"]) == len(sline["points"])
        assert np.all(np.diff(sline["s_m"]) >= 0.0)
        assert sline["termination_reason"] in ("max_steps", "exit_boundary", "wall_hit", "stagnation", "out_of_domain")
        assert len(sline["fields"]["T"]) == len(sline["points"])

    wp = _rpc(svc, "post.wall_probe", {
        "case_dir": str(cdir), "time_dir": "1",
        "points": [[0.05, 0.0, 0.04], [0.15, 0.0, 0.04], [0.25, 0.0, 0.04]],
        "snap_to_patches": ["wall"], "fields": ["T", "p", "U"],
        "normal_offsets_m": [0.0, 1e-3, 1e-2],
    })
    assert wp["patch_hits"] == ["wall", "wall", "wall"]
    assert wp["value_source"] in ("boundary_field", "owner_cell_fallback")
    assert len(wp["normal_profiles"]) == 3
    for gk in ("dT_dn_k_per_m", "q_w_w_per_m2", "htc_w_per_m2k", "tau_w_pa", "dT_ds_k_per_m", "dp_ds_pa_per_m"):
        assert len(wp["wall_gradients"][gk]) == 3
        assert all(np.isfinite(float(v)) for v in wp["wall_gradients"][gk])

    sp = _rpc(svc, "post.spline_probe", {
        "case_dir": str(cdir), "time_dir": "1",
        "points": [[0.05, 0.0, 0.04], [0.15, 0.0, 0.04], [0.25, 0.0, 0.04]],
        "n_samples": 7, "snap_to_patches": ["wall"], "fields": ["T", "p"],
    })
    assert len(sp["points_snapped"]) == 7
    assert len(sp["wall_gradients"]["dT_ds_k_per_m"]) == 7

    # Write 2 extra time dirs and check global transient manifest ranges
    write_native_results_to_openfoam(cdir, "0", u * 0.5, p, np.full_like(t, 280.0), ["inlet", "outlet", "wall"], is_compressible=True)
    write_native_results_to_openfoam(cdir, "0.5", u * 1.5, p - 100.0, t + 50.0, ["inlet", "outlet", "wall"], is_compressible=True)
    man = _rpc(svc, "post.transient_manifest", {"case_dir": str(cdir), "fields": ["T", "p", "U"]})
    assert man["times"] == [0.0, 0.5, 1.0]
    assert man["time_dirs"] == ["0", "0.5", "1"]
    assert man["field_ranges"]["T"]["min"] == pytest.approx(280.0)
    assert man["field_ranges"]["T"]["max"] == pytest.approx(float(np.max(t) + 50.0), rel=1e-4)
    assert man["field_ranges"]["p"]["min"] == pytest.approx(float(np.min(p) - 100.0), rel=1e-4)
