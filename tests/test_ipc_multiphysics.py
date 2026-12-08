"""End-to-end IPC Multiphysics Bridge & Port-Hamiltonian Dirac Tests.

Verifies `physics.capabilities`, `solver.run_multiphysics` (with live Rust
CFDFLD03 v3 OS-SHM streaming), `solver.start(solver_mode='multiphysics_cpp20')`,
multi-step warm-start chaining, pre-flight physics validation, and
Port-Hamiltonian Dirac SI/passivity auditing.
"""

from __future__ import annotations

import json
from pathlib import Path
import uuid

import numpy as np
import pytest

from backend.ipc.service import IPCService
from backend.native_rust.shm_field_ring import ShmFieldRingReader
from backend.solver.multiphysics_pipeline import (
    audit_all_port_hamiltonian_contracts,
    audit_dirac_power_balance,
    verify_port_hamiltonian_power_pair,
)


def _rpc(service: IPCService, method: str, params: dict, req_id: int = 1) -> dict:
    """Dispatches a single JSON-RPC 2.0 NDJSON line and parses the reply."""
    line = json.dumps({"jsonrpc": "2.0", "method": method, "params": params, "id": req_id})
    raw = service.handle_request_str(line)
    assert raw is not None
    return json.loads(raw)


def test_ipc_physics_capabilities_and_port_hamiltonian_contracts() -> None:
    """Verifies hardware-aware capability discovery and all SI Dirac ports."""
    svc = IPCService()
    resp = _rpc(svc, "physics.capabilities", {})
    assert "result" in resp, f"Unexpected IPC error: {resp}"
    res = resp["result"]

    assert res["native_solver_available"] is True
    assert res["all_port_hamiltonian_valid"] is True
    assert res["hardware"]["cpu_cores"] >= 1
    for phase_key in (
        "phase3a_turbulence",
        "phase3b_radiation_cht",
        "phase3c_acoustics",
        "phase3d_chemistry",
        "phase3e_multiphase_vof",
        "phase3f_solid_fsi",
        "phase3g_cluster_c",
    ):
        assert phase_key in res["modules"]

    # Port-Hamiltonian SI Watt verifier must accept Watt pairs and reject non-Watt pairs.
    assert all(audit_all_port_hamiltonian_contracts().values())
    assert verify_port_hamiltonian_power_pair((1, 1, -2, 0, 0, 0, 0), (0, 1, -1, 0, 0, 0, 0))
    assert not verify_port_hamiltonian_power_pair((1, 0, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0, 0))

    bal_ok = audit_dirac_power_balance(12.5, -12.5)
    assert bal_ok["lossless_ok"] is True
    assert bal_ok["passive_ok"] is True
    bal_bad = audit_dirac_power_balance(12.5, 5.0)
    assert bal_bad["lossless_ok"] is False
    assert bal_bad["passive_ok"] is False


def test_ipc_run_multiphysics_coupled_with_live_shm_and_multistep() -> None:
    """Verifies coupled 3A-3G JSON-RPC run + multi-step chaining + live OS-SHM v3."""
    svc = IPCService()
    ring_name = f"cfdfld03_ipc_mp_{uuid.uuid4().hex[:8]}"
    params = {
        "box_mesh": {"nx": 4, "ny": 4, "nz": 2, "lx": 0.04, "ly": 0.04, "lz": 0.02},
        "n_steps": 2,
        "dt": 1e-3,
        "flow_config": {"max_iters": 25, "rho": 1.2, "mu": 1.8e-5, "enable_energy": True},
        "vof_config": {"dt": 1e-4, "mules_iters": 3, "enable_csf": False},
        "chem_config": {"dt": 1e-5, "max_substeps": 16},
        "rad_config": {"model": "P1", "absorption_coeff": 1.0, "max_rad_iters": 20},
        "acoustics_config": {"model": "PROUDMAN_RANS", "omega_rad_s": 500.0},
        "solid_config": {"young_modulus": 1.0e9, "poisson_ratio": 0.3, "max_newton_iters": 3},
        "cluster_c_config": {"module_mode": "MHD_4STEP", "sigma_elec": 1.0e4, "dt": 1e-3},
        "shm_ring_name": ring_name,
        "shm_payload_bytes": 524_288,
    }
    resp = _rpc(svc, "solver.run_multiphysics", params, req_id=2)
    assert "result" in resp, f"Unexpected IPC error: {resp}"
    res = resp["result"]

    assert res["status"] == "completed"
    assert res["steps_completed"] == 2
    assert len(res["step_reports"]) == 2
    rep = res["report"]
    assert rep["all_finite"] is True
    assert rep["port_hamiltonian_valid"] is True
    assert rep["shm_published_slot"] is not None
    assert 0.0 <= rep["vof_min"] <= rep["vof_max"] <= 1.0
    assert rep["species_max_sum_err"] < 1e-9
    assert rep["mhd_charge_residual"] < 1e-10
    for mod in (
        "flow_turbulence_3a",
        "multiphase_vof_3e",
        "stiff_chemistry_3d",
        "radiation_cht_3b",
        "acoustics_3c",
        "solid_fvm_3f",
        "mhd_4step_3g",
    ):
        assert mod in res["active_modules"]

    # Verify the live Rust OS-SHM v3 payload written by the IPC call.
    with ShmFieldRingReader(ring_name) as reader:
        step_r, sim_t_r, fdict = reader.read_latest_fields()
        assert step_r == 2
        assert sim_t_r > 0.0
        assert {"U", "p", "T", "alpha", "D_s", "J_mhd"}.issubset(set(fdict.keys()))
        assert np.all(np.isfinite(fdict["U"]))

    # Release the SHM handle cleanly via solver.stop_graceful lifecycle endpoint.
    stop_resp = _rpc(svc, "solver.stop_graceful", {"run_id": res["run_id"]}, req_id=99)
    assert "result" in stop_resp
    assert res["run_id"] not in svc._shm_orchestrators


def test_ipc_solver_start_multiphysics_mode_and_preflight_guard(tmp_path: Path) -> None:
    """Verifies solver.start(solver_mode='multiphysics_cpp20') and invalid-param guard."""
    svc = IPCService()
    case_dir = tmp_path / "mp_case"
    case_dir.mkdir()

    resp = _rpc(
        svc,
        "solver.start",
        {
            "case_dir": str(case_dir),
            "solver_mode": "multiphysics_cpp20",
            "box_mesh": {"nx": 3, "ny": 3, "nz": 2, "lx": 0.03, "ly": 0.03, "lz": 0.02},
            "flow_config": {"max_iters": 20, "rho": 1.2, "mu": 1.8e-5, "enable_energy": True},
            "cluster_c_config": {"module_mode": "BATTERY_ECM_ABUSE", "dt": 0.1, "current_a": 5.0},
        },
        req_id=3,
    )
    assert "result" in resp, f"Unexpected IPC error: {resp}"
    res = resp["result"]
    assert res["status"] == "completed"
    assert res["solver_mode"] == "multiphysics_cpp20"
    assert "battery_runaway_3g" in res["active_modules"]
    assert res["run_id"] in svc._active_solvers

    # Pre-flight validation must reject invalid Poisson ratio >= 0.5 cleanly via JSON-RPC error.
    bad_resp = _rpc(
        svc,
        "solver.run_multiphysics",
        {"solid_config": {"young_modulus": 1.0e9, "poisson_ratio": 0.55}},
        req_id=4,
    )
    assert "error" in bad_resp
    assert "poisson_ratio" in bad_resp["error"]["message"]
