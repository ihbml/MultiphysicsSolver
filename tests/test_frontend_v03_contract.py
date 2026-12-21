"""Contract tests for Frontend Paket 3.B (v0.3.0), Paket 3.C (v0.3.1), and M2-M4 IPC wishes."""

from __future__ import annotations

import json
from pathlib import Path
import struct
import time
import numpy as np
import pytest

from backend.ipc.service import IPCService


def _rpc(svc: IPCService, method: str, params=None, req_id: int = 1):
    payload = {"jsonrpc": "2.0", "method": method, "id": req_id}
    if params is not None:
        payload["params"] = params
    resp = json.loads(svc.handle_request_str(json.dumps(payload)))
    assert "error" not in resp, f"{method} returned error: {resp.get('error')}"
    return resp["result"]


@pytest.fixture
def svc(tmp_path: Path) -> IPCService:
    return IPCService(materials_db_dir=tmp_path / "materials_db")


def test_system_hello_v03_and_support_matrix(svc: IPCService) -> None:
    res = _rpc(svc, "system.hello", {"protocol_version": "2.0"})
    assert res["backend_version"] == "0.2.0"
    assert res["schema_version"] == "0.3.2"
    for cap in (
        "paket3b_ansys_schemas",
        "paket3c_pro_modules",
        "materials_upsert",
        "spatial_rule_dsl",
        "results_binary_dump",
        "insitu_postproc_slice",
        "solver_async_write_results",
    ):
        assert cap in res["capabilities"]
    mat = res["feature_support_matrix"]
    assert mat["kOmegaSSTCoeffs"] == "supported"
    assert mat["externalWallHeatFluxTemperature"] == "supported"
    assert mat["shellConduction"] == "supported"
    assert mat["solidificationMeltingSource"] == "supported"
    assert mat["Fiber"] == "planned"


def test_schema_get_rust_serde_contract_and_all_modules(svc: IPCService) -> None:
    schemas = _rpc(svc, "schema.get")
    by_id = {s["module_id"]: s for s in schemas}
    expected = {
        "Viscous", "Energy", "Numerics", "OperatingConditions", "MovingMesh",
        "Radiation", "Multiphase", "Species", "DPM", "Battery", "Acoustics",
        "EWF", "Porous", "Structural", "Potential", "VBM", "Fiber",
        "SurfaceMonitors", "Expressions", "Solidification", "Icing",
        "PopulationBalance", "Ablation", "MHD",
    }
    assert expected.issubset(by_id.keys())

    # Every visible_if must match frontend/cockpit_rs/src/ipc/protocol.rs serde types exactly
    for mid, sc in by_id.items():
        assert sc["support_status"] in ("supported", "planned", "unsupported"), mid
        for pk, p in sc["parameters"].items():
            assert p["tab"] and p["group"], f"{mid}.{pk} missing tab/group"
            assert p["support_status"] in ("supported", "planned", "unsupported"), f"{mid}.{pk}"
            assert "default" in p, f"{mid}.{pk} missing default for UI Reset"
            vis = p.get("visible_if")
            if vis is not None:
                if "variant_in" in vis:
                    assert isinstance(vis["variant_in"], list)
                if "variant_not_in" in vis:
                    assert isinstance(vis["variant_not_in"], list)
                if "param_eq" in vis:
                    assert isinstance(vis["param_eq"], dict), f"{mid}.{pk} param_eq must be map"
                    assert all(isinstance(k, str) and isinstance(v, str) for k, v in vis["param_eq"].items())
                if "param_in" in vis:
                    assert isinstance(vis["param_in"], dict), f"{mid}.{pk} param_in must be map"
                    assert all(isinstance(v, list) for v in vis["param_in"].values())
                if "param_bool_true" in vis:
                    assert isinstance(vis["param_bool_true"], list), f"{mid}.{pk} param_bool_true must be list"

    # Legacy keys retained for backward compatibility
    v = by_id["Viscous"]
    assert "turbulence_intensity" in v["parameters"]
    assert "beta_star_inf" in v["parameters"]
    assert "c_mu" in v["parameters"]
    assert "sa_cb1" in v["parameters"]
    e = by_id["Energy"]
    for k in ("eos_model", "cp_model", "k_model", "buoyancy_enabled", "thermal_bc_mode", "shell_conduction_enabled"):
        assert k in e["parameters"]


def test_geometry_patches_update_spatial_rule_dsl(svc: IPCService, tmp_path: Path) -> None:
    obj_path = Path("resources/CADTestSamples/TestCAD.obj").resolve()
    imp = _rpc(svc, "geometry.import", {"file_path": str(obj_path), "source_unit": "mm"})
    gid = imp["geometry_id"]
    upd = _rpc(svc, "geometry.patches.update", {
        "geometry_id": gid,
        "geometry_revision": imp["geometry_revision"],
        "patch_assignments": [
            {
                "patch_name": "top_hot_wall",
                "patch_type": "wall",
                "face_indices": [],
                "flow_bc_kind": "no_slip_wall",
                "thermal_bc_mode": "Mixed",
                "thermal_params": {"h_conv_w_m2k": 1450.0, "t_free_stream_k": 1120.0, "ext_emissivity": 0.82, "t_ext_rad_k": 980.0},
                "shell_conduction": {"enabled": True, "thickness_m": 0.0015, "layers": 3, "k_wm_k": 16.27},
                "spatial_rule_dsl": "patch_type == 'wall' && normal.z > 0.5",
            }
        ],
        "output_buffer_path": str(tmp_path / "updated.cfdgeo01"),
    })
    assert upd["errors"] == []
    assert upd["patches"]["top_hot_wall"] > 0
    assert (tmp_path / "updated.cfdgeo01").is_file()


def test_mesh_generate_forwards_inflation_refinement_and_padding(svc: IPCService) -> None:
    res = _rpc(svc, "mesh.generate", {
        "base_cell_size_m": 0.05,
        "domain_mode": "external_fluid",
        "inflation": {"enabled": True, "n_layers": 6, "first_layer_thickness_m": 5e-4, "growth_ratio": 1.25},
        "refinement_zones": [{"target_patch": "wall", "level": 2, "radius_m": 0.01}],
        "farfield_padding": {"upstream": 3.0, "downstream": 8.0, "lateral_y": 4.0, "lateral_z": 4.0},
    })
    assert res["cell_count"] >= 1
    assert res["inflation_applied"]["num_layers"] == 6
    assert res["inflation_applied"]["first_layer_height"] == pytest.approx(5e-4)
    assert res["farfield_padding_applied"]["downstream"] == pytest.approx(8.0)
    assert len(res["refinement_zones_applied"]) == 1
    assert "min_ortho_quality" in res["quality_report"]

    # In-situ slice endpoint on cached mesh
    sl = _rpc(svc, "post.insitu_slice", {"mesh_id": res["mesh_id"], "mode": "plane", "normal": [0.0, 0.0, 1.0]})
    assert sl["mode"] == "plane"
    assert sl["n_cells_sliced"] >= 1


def test_case_validate_and_generate_full_v03_payloads(svc: IPCService, tmp_path: Path) -> None:
    val = _rpc(svc, "case.validate", {
        "active_modules": ["Energy", "Viscous", "Solidification", "MovingMesh", "OperatingConditions", "SurfaceMonitors"],
        "module_configs": {
            "Viscous": {
                "variant": "k-omega SST",
                "parameters": {"beta_i_inner": 0.077, "a1": 0.32, "prod_limiter_clip": 12.0, "energy_prandtl": 0.88, "wall_prandtl": 0.82},
            },
            "Energy": {
                "variant": "sensibleInternalEnergy",
                "parameters": {"eos_model": "Peng-Robinson", "cp_model": "JANAF Polynomial", "k_model": "Sutherland"},
            },
            "Solidification": {"variant": "Lever Rule", "parameters": {"mushy_zone_const": 2.5e5}},
            "MovingMesh": {"variant": "MRF (Frozen Rotor)", "parameters": {"mrf_rpm": 1200.0}},
        },
        "numerics": {"urf_p": 0.25, "urf_u": 0.65, "div_u_scheme": "QUICK", "n_non_ortho_correctors": 3, "time_scheme": "backward (BDF2)"},
    })
    assert val["is_valid"] is True

    gen = _rpc(svc, "case.generate", {
        "case_name": "v03_case",
        "target_dir": str(tmp_path),
        "solver_name": "chtMultiRegionFoam",
        "mpi_ranks": 8,
        "active_modules": ["Energy", "Viscous", "Solidification", "MovingMesh", "OperatingConditions", "SurfaceMonitors"],
        "module_configs": {
            "Viscous": {
                "variant": "k-omega SST",
                "parameters": {"beta_i_inner": 0.077, "a1": 0.32, "prod_limiter_clip": 12.0, "energy_prandtl": 0.88, "wall_prandtl": 0.82},
            },
            "Energy": {
                "variant": "sensibleInternalEnergy",
                "parameters": {"eos_model": "Peng-Robinson", "cp_model": "JANAF Polynomial", "k_model": "Sutherland"},
            },
            "Solidification": {"variant": "Lever Rule", "parameters": {"mushy_zone_const": 2.5e5}},
            "MovingMesh": {"variant": "MRF (Frozen Rotor)", "parameters": {"mrf_rpm": 1200.0}},
        },
        "numerics": {"urf_p": 0.25, "urf_u": 0.65, "div_u_scheme": "QUICK", "n_non_ortho_correctors": 3, "time_scheme": "backward (BDF2)"},
        "operating_conditions": {"gravity_y_ms2": -9.81, "p_operating_pa": 101325.0},
        "surface_monitors": {"monitor_patches": ["blade_hot_wall"], "report_cl_cd_cm": True},
        "patches": [
            {"patch_name": "inlet", "patch_type": "patch", "flow_bc_kind": "velocity_inlet"},
            {"patch_name": "outlet", "patch_type": "patch", "flow_bc_kind": "pressure_outlet"},
            {
                "patch_name": "blade_hot_wall",
                "patch_type": "wall",
                "flow_bc_kind": "no_slip_wall",
                "thermal_bc_mode": "Mixed",
                "thermal_params": {"h_conv_w_m2k": 1450.0, "t_free_stream_k": 1120.0, "ext_emissivity": 0.82, "t_ext_rad_k": 980.0},
                "shell_conduction": {"enabled": True, "thickness_m": 0.0015, "layers": 3, "k_wm_k": 16.27},
            },
        ],
    })
    cdir = Path(gen["case_dir"])
    turb = (cdir / "constant" / "turbulenceProperties").read_text(encoding="utf-8")
    assert "kOmegaSSTCoeffs" in turb and "0.077" in turb and "0.32" in turb and "12" in turb
    thermo = (cdir / "constant" / "thermophysicalProperties").read_text(encoding="utf-8")
    assert "PengRobinsonGas" in thermo and "janaf" in thermo and "sutherland" in thermo and "sensibleInternalEnergy" in thermo
    t_field = (cdir / "0" / "T").read_text(encoding="utf-8")
    assert "externalWallHeatFluxTemperature" in t_field and "thicknessLayers (0.0005 0.0005 0.0005);" in t_field
    alphat = (cdir / "0" / "alphat").read_text(encoding="utf-8")
    assert "Prt             0.82;" in alphat
    assert "solidificationMeltingSource" in (cdir / "system" / "fvOptions").read_text(encoding="utf-8")
    assert "MRFProperties" in [Path(p).name for p in gen["generated_files"]]
    assert (cdir / "constant" / "g").is_file()
    fv_sol = (cdir / "system" / "fvSolution").read_text(encoding="utf-8")
    assert "p               0.25;" in fv_sol and "nNonOrthogonalCorrectors 3;" in fv_sol
    fv_sch = (cdir / "system" / "fvSchemes").read_text(encoding="utf-8")
    assert "QUICK" in fv_sch and "backward" in fv_sch
    assert (cdir / "system" / "surfaceMonitors").is_file()

    # Check k-epsilon & SA coeffs emission too
    gen_ke = _rpc(svc, "case.generate", {
        "case_name": "ke_case", "target_dir": str(tmp_path), "solver_name": "simpleFoam",
        "module_configs": {"Viscous": {"variant": "k-epsilon (2 eqn)", "parameters": {"c_mu": 0.085, "c1_epsilon": 1.46}}},
    })
    assert "kEpsilonCoeffs" in (Path(gen_ke["case_dir"]) / "constant" / "turbulenceProperties").read_text(encoding="utf-8")
    gen_sa = _rpc(svc, "case.generate", {
        "case_name": "sa_case", "target_dir": str(tmp_path), "solver_name": "simpleFoam",
        "module_configs": {"Viscous": {"variant": "Spalart-Allmaras (1 eqn)", "parameters": {"sa_cb1": 0.14}}},
    })
    assert "SpalartAllmarasCoeffs" in (Path(gen_sa["case_dir"]) / "constant" / "turbulenceProperties").read_text(encoding="utf-8")


def test_materials_upsert_and_expressions_validate(svc: IPCService, tmp_path: Path) -> None:
    up = _rpc(svc, "materials.upsert", {
        "name": "Custom Alloy X",
        "category": "solid",
        "density": 7900.0,
        "specific_heat": 460.0,
        "thermal_conductivity_tensor": [15.0, 15.0, 45.0],
        "sutherland_coeffs": {"As": 1.458e-6, "Ts": 110.4},
        "janaf_coeffs": {"low": [3.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]},
        "piecewise_linear_cp": [[300.0, 450.0], [1000.0, 620.0]],
        "persist": True,
    })
    assert up["persisted"] is True
    assert up["material"]["thermal_conductivity"] == pytest.approx(25.0)
    mats = _rpc(svc, "materials.list", {"category": "solid"})
    assert any(m["name"] == "Custom Alloy X" for m in mats)
    assert (tmp_path / "materials_db" / "custom_alloy_x.json").is_file()

    ex = _rpc(svc, "expressions.validate", {"expression": "10.0 * (1.0 - y * y)", "target_unit_si": "m/s"})
    assert ex["is_valid"] is True
    assert ex["sample_values"][0] == pytest.approx(10.0)


def test_solver_start_shm_async_write_results_and_binary_results_load(svc: IPCService, tmp_path: Path) -> None:
    # Build minimal valid case dir + 1/U & 1/p via write_native_results_to_openfoam directly + multiphysics shm_ring_name check
    from backend.core._case_ext import write_native_results_to_openfoam

    cdir = tmp_path / "res_case"
    (cdir / "system").mkdir(parents=True)
    written = write_native_results_to_openfoam(
        cdir, "1",
        u_field=np.array([[1.0, 0.0, 0.0], [0.5, 0.25, 0.0]]),
        p_field=np.array([101325.0, 101300.0]),
        t_field=np.array([300.0, 310.0]),
        patch_names=["wall"],
        is_compressible=True,
    )
    assert written == ["U", "p", "T"]
    times = _rpc(svc, "results.list_times", {"case_dir": str(cdir)})
    assert any(t["time_dir"] == "1" for t in times["times"])
    fields = _rpc(svc, "results.list_fields", {"case_dir": str(cdir), "time_dir": "1"})
    assert {"U", "p", "T"}.issubset({f["name"] for f in fields["fields"]})

    bin_out = tmp_path / "U_1.cfdfld01"
    loaded = _rpc(svc, "results.load", {
        "case_dir": str(cdir), "time_dir": "1", "field_name": "U",
        "output_buffer_path": str(bin_out), "omit_json_array": True,
    })
    assert loaded["internal_field"] == []
    assert loaded["n_elements"] == 2 and loaded["components"] == 3
    raw = bin_out.read_bytes()
    magic, ver, n_el, n_comp = struct.unpack_from("<8sIQI", raw, 0)
    assert magic == b"CFDFLD01" and ver == 1 and n_el == 2 and n_comp == 3
    arr = np.frombuffer(raw, dtype="<f4", offset=struct.calcsize("<8sIQI7i")).reshape(2, 3)
    np.testing.assert_allclose(arr[0], [1.0, 0.0, 0.0], atol=1e-6)

    # Generate a tiny polyMesh and verify native_cpp20 sync + async both return shm_ring_name & write results
    mesh_res = _rpc(svc, "mesh.generate", {"base_cell_size_m": 0.1, "case_dir": str(tmp_path / "nat_case")})
    assert mesh_res["cell_count"] >= 1
    nat_dir = Path(mesh_res["polyMesh_path"]).parent.parent
    sync_sol = _rpc(svc, "solver.start", {
        "case_dir": str(nat_dir), "solver_name": "simpleFoam", "solver_mode": "native_cpp20",
        "write_results": True, "solver_config": {"max_iters": 2},
    })
    assert sync_sol["shm_ring_name"].startswith("cfd_shm_")
    assert sync_sol["status"] == "completed"
    assert "U" in sync_sol["written_fields"] and "p" in sync_sol["written_fields"]

    async_sol = _rpc(svc, "solver.start", {
        "case_dir": str(nat_dir), "solver_name": "simpleFoam", "solver_mode": "native_cpp20",
        "async": True, "shm_ring_name": "custom_ring_test", "solver_config": {"max_iters": 1},
    })
    assert async_sol["status"] == "started"
    assert async_sol["shm_ring_name"] == "custom_ring_test"
    for _ in range(50):
        st = _rpc(svc, "jobs.status", {"job_id": async_sol["job_id"]})
        if st["status"] in ("completed", "failed"):
            break
        time.sleep(0.05)
    assert st["status"] == "completed"
