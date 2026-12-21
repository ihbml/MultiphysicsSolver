"""results_compare_handlers.py
=============================
Backend IPC helpers for Frontend Paket 3.D (v0.3.2 / Milestone M8):
  - Shared OpenFOAM polyMesh loader & PatchBC inference
  - Enhanced `post.insitu_slice` with `case_dir` fallback, field values, `dimensions`, & `s_norm`
  - Chunked `native_cpp20` solver runner with real `CFDFLD03` live OS-SHM publishing
  - `results.compute_kpis` aerodynamic/thermal KPI extraction
  - `results.diff_fields` exact or KD-Tree cross-mesh field diff with 52-byte `CFDFLD01` export
"""

from __future__ import annotations

from dataclasses import replace
import os
from pathlib import Path
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.spatial import cKDTree

from backend.core._case_ext import write_native_results_to_openfoam
from backend.ipc.async_checkpoint import AsyncCheckpointWriter
from backend.ipc.async_jobs import JobRecord
from backend.ipc.dimensions import validate_si_dimensions
from backend.ipc.frontend_v03_handlers import pack_field_binary_f32
from backend.ipc.run_persistence import (
    CaseRunLogger,
    MonitorConvergenceTracker,
    interpolate_ip_to_arrays,
)
from backend.meshing.models import UnstructuredMesh
from backend.native_rust.foam_reader import FoamReader, list_time_dirs
from backend.native_rust.mesh_handle import MeshHandle
from backend.native_rust.shm_field_ring import ShmFieldRingWriter
from backend.solver.native_driver import (
    NativeFVMSolver,
    NativeSolverConfig,
    PatchBC,
    SolverPatchBcType,
)


def atomic_write_bytes(path_str: str, data: bytes) -> str:
    """Write ``data`` atomically via a temporary sibling file and ``os.replace``."""
    out_p = Path(str(path_str)).resolve()
    out_p.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = out_p.with_suffix(out_p.suffix + ".tmp")
    tmp_p.write_bytes(data)
    os.replace(tmp_p, out_p)
    return str(out_p)


def _infer_patch_bc_type(patch_name: str, patch_type: str) -> SolverPatchBcType:
    ptype = str(patch_type).lower()
    pname = str(patch_name).lower()
    if ptype == "empty":
        return SolverPatchBcType.EMPTY
    if "symmetry" in ptype:
        return SolverPatchBcType.SYMMETRY
    if "inlet" in pname:
        return SolverPatchBcType.INLET_VELOCITY
    if "outlet" in pname:
        return SolverPatchBcType.OUTLET_PRESSURE
    return SolverPatchBcType.WALL_NOSLIP


def _build_patch_bcs_from_boundaries(
    boundaries: Sequence[Any],
    patch_specs: Optional[Sequence[Any]] = None,
) -> List[PatchBC]:
    if patch_specs:
        return [p if isinstance(p, PatchBC) else PatchBC(**p) for p in patch_specs]
    out: List[PatchBC] = []
    for pid, bp in enumerate(boundaries):
        if isinstance(bp, tuple):
            pname, bmeta = bp
            if isinstance(bmeta, (tuple, list)):
                sf, nf = int(bmeta[0]), int(bmeta[1])
                ptype = "empty" if "empty" in str(pname).lower() else "wall"
            else:
                sf = int(bmeta.get("start_face", bmeta.get("startFace", 0)))
                nf = int(bmeta.get("n_faces", bmeta.get("nFaces", 0)))
                ptype = str(bmeta.get("type", "wall"))
        else:
            pname = str(bp.name)
            sf = int(bp.start_face)
            nf = int(bp.n_faces)
            ptype = str(bp.patch_type)
        bc_t = _infer_patch_bc_type(str(pname), ptype)
        u_val = (1.0, 0.0, 0.0) if bc_t == SolverPatchBcType.INLET_VELOCITY else (0.0, 0.0, 0.0)
        out.append(
            PatchBC(
                name=str(pname),
                start_face=sf,
                num_faces=nf,
                bc_type=bc_t,
                u_val=u_val,
                p_val=0.0,
                patch_id=pid,
            )
        )
    return out


def load_case_mesh_and_bcs(
    case_dir: str | Path,
    patch_specs: Optional[Sequence[Any]] = None,
) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    """Load ``case_dir/constant/polyMesh`` into ``(UnstructuredMesh, List[PatchBC])``."""
    poly_dir = Path(case_dir) / "constant" / "polyMesh"
    if not poly_dir.exists():
        raise FileNotFoundError(f"polyMesh not found in case_dir: {poly_dir}")
    fm = FoamReader.load_mesh(poly_dir)
    n_faces = int(fm.n_faces)
    full_neighbour = np.full(n_faces, -1, dtype=np.int64)
    n_int = int(fm.n_internal_faces)
    if n_int > 0:
        full_neighbour[:n_int] = np.asarray(fm.neighbour[:n_int], dtype=np.int64)
    boundaries_dict = {
        bp.name: {
            "type": bp.patch_type,
            "start_face": int(bp.start_face),
            "n_faces": int(bp.n_faces),
        }
        for bp in getattr(fm, "boundaries", [])
    }
    mesh_obj = UnstructuredMesh(
        points=np.asarray(fm.points, dtype=np.float64),
        cells=[],
        owner=np.asarray(fm.owner, dtype=np.int64),
        neighbour=full_neighbour,
        face_areas=np.asarray(fm.face_areas, dtype=np.float64),
        face_centres=np.asarray(fm.face_centres, dtype=np.float64),
        cell_centres=np.asarray(fm.cell_centres, dtype=np.float64),
        cell_volumes=np.asarray(fm.cell_volumes, dtype=np.float64),
        delta_f=np.asarray(fm.delta_f, dtype=np.float64),
        k_f=np.asarray(fm.k_f, dtype=np.float64),
        face_offsets=np.asarray(fm.face_offsets, dtype=np.int64),
        face_nodes=np.asarray(fm.face_nodes, dtype=np.int64),
        boundaries=boundaries_dict,
    )
    patch_bcs = _build_patch_bcs_from_boundaries(getattr(fm, "boundaries", []), patch_specs)
    return mesh_obj, patch_bcs


def resolve_field_file(case_dir: Path, time_dir: str, field_name: str) -> Path:
    """Resolve an OpenFOAM field file across root and ``processor0`` time directories."""
    cand = case_dir / time_dir / field_name
    if cand.exists() or cand.with_name(field_name + ".gz").exists():
        return cand
    proc_cand = case_dir / "processor0" / time_dir / field_name
    if proc_cand.exists() or proc_cand.with_name(field_name + ".gz").exists():
        return proc_cand
    raise FileNotFoundError(
        f"Field '{field_name}' not found in time directory '{time_dir}' of {case_dir}"
    )


def _resolve_time_dir(case_dir: Path, requested: Optional[Any], fallback: str = "1") -> str:
    if requested is not None and str(requested).strip() != "":
        return str(requested).strip()
    times = list_time_dirs(case_dir)
    if times:
        return str(times[-1].time_dir)
    return fallback


def _expand_field_to_cells(raw: Any, n_cells: int, is_vector: bool) -> np.ndarray:
    arr = np.asarray(raw, dtype=np.float64)
    if is_vector:
        arr2 = arr.reshape(-1, 3)
        if arr2.shape[0] == 1 and n_cells > 1:
            return np.tile(arr2[0], (n_cells, 1))
        return arr2
    arr1 = arr.ravel()
    if arr1.shape[0] == 1 and n_cells > 1:
        return np.full(n_cells, float(arr1[0]), dtype=np.float64)
    return arr1


def _load_slice_mesh(
    params: Dict[str, Any],
    mesh_cache: Dict[str, Dict[str, Any]],
) -> Tuple[str, Any, Optional[str]]:
    mesh_id = params.get("mesh_id")
    case_dir_raw = params.get("case_dir")
    case_dir_str: Optional[str] = str(Path(case_dir_raw).resolve()) if case_dir_raw else None

    if mesh_id and mesh_id in mesh_cache:
        entry = mesh_cache[mesh_id]
        return str(mesh_id), entry["mesh"], case_dir_str or entry.get("case_dir")

    if case_dir_str:
        poly_dir = Path(case_dir_str) / "constant" / "polyMesh"
        if poly_dir.exists():
            cache_key = f"case::{case_dir_str}"
            if cache_key not in mesh_cache:
                fm = FoamReader.load_mesh(poly_dir)
                mesh_cache[cache_key] = {
                    "mesh_id": cache_key,
                    "mesh": fm,
                    "case_dir": case_dir_str,
                }
            return cache_key, mesh_cache[cache_key]["mesh"], case_dir_str

    raise KeyError(f"Mesh ID '{mesh_id}' not found in active session")


def run_insitu_slice_v032(
    params: Dict[str, Any],
    mesh_cache: Dict[str, Dict[str, Any]],
) -> Dict[str, Any]:
    """Compute plane slice or line probe over ``mesh_id`` or ``case_dir`` with optional fields."""
    resolved_id, mesh, case_dir_str = _load_slice_mesh(params, mesh_cache)
    centres = np.asarray(mesh.cell_centres, dtype=np.float64)
    n_cells = int(len(centres))
    if n_cells == 0:
        return {
            "mesh_id": resolved_id,
            "mode": "empty",
            "cell_indices": [],
            "indices": [],
            "points": [],
            "values": [],
        }

    mode = str(params.get("mode", "plane")).lower()
    if mode == "line":
        p0 = np.asarray(params.get("p0", [0.0, 0.0, 0.0]), dtype=np.float64)
        p1 = np.asarray(params.get("p1", [1.0, 0.0, 0.0]), dtype=np.float64)
        n_samples = max(2, int(params.get("n_samples", 32)))
        ts = np.linspace(0.0, 1.0, n_samples)
        qpts = p0[None, :] + ts[:, None] * (p1 - p0)[None, :]
        tree = cKDTree(centres)
        _, nn = tree.query(qpts)
        sel = np.asarray(nn, dtype=np.int64).ravel()
        resp: Dict[str, Any] = {
            "mesh_id": resolved_id,
            "mode": "line",
            "cell_indices": sel.tolist(),
            "points": centres[sel].tolist(),
            "n_samples": int(len(sel)),
            "s_norm": ts.tolist(),
        }
    else:
        origin = np.asarray(params.get("origin", centres.mean(axis=0)), dtype=np.float64)
        normal = np.asarray(params.get("normal", [0.0, 0.0, 1.0]), dtype=np.float64)
        n_len = float(np.linalg.norm(normal))
        if n_len < 1e-15:
            raise ValueError("Slice plane normal must be non-zero")
        normal = normal / n_len
        vols = np.asarray(mesh.cell_volumes, dtype=np.float64)
        h_est = float(np.cbrt(max(float(np.median(vols)), 1e-30)))
        band = float(params.get("thickness_m", 0.75 * h_est))
        signed_dist = (centres - origin[None, :]) @ normal
        sel = np.flatnonzero(np.abs(signed_dist) <= band).astype(np.int64)
        resp = {
            "mesh_id": resolved_id,
            "mode": "plane",
            "origin": origin.tolist(),
            "normal": normal.tolist(),
            "thickness_m": band,
            "cell_indices": sel.tolist(),
            "points": centres[sel].tolist(),
            "n_cells_sliced": int(len(sel)),
        }

    req_fields = params.get("fields")
    if isinstance(req_fields, (list, tuple)) and len(req_fields) > 0 and case_dir_str:
        cdir = Path(case_dir_str)
        time_dir = _resolve_time_dir(cdir, params.get("time_dir"), fallback="0")
        field_values: Dict[str, Any] = {}
        dimensions: Dict[str, List[int]] = {}
        for raw_fname in req_fields:
            fname = str(raw_fname).strip()
            if not fname:
                continue
            fpath = resolve_field_file(cdir, time_dir, fname)
            fdict = FoamReader.load_field(fpath, n_cells=n_cells, mesh=mesh)
            is_vec = bool(fdict["is_vector"])
            arr = _expand_field_to_cells(fdict["internal_field"], n_cells, is_vec)
            field_values[fname] = arr[sel].tolist() if len(sel) > 0 else []
            dimensions[fname] = validate_si_dimensions(fdict["dimensions"])
        resp["case_dir"] = case_dir_str
        resp["time_dir"] = time_dir
        resp["field_values"] = field_values
        resp["dimensions"] = dimensions

    return resp


def _run_chunked_loop(
    *,
    mesh_source: Any,
    cell_centres: np.ndarray,
    n_cells: int,
    h_min: float,
    patch_bcs: List[PatchBC],
    cfg: NativeSolverConfig,
    run_id: str,
    case_dir: str,
    solver_name: str,
    mpi_ranks: int,
    params: Dict[str, Any],
    active_solvers: Dict[str, Dict[str, Any]],
    shm_registry: Dict[str, Any],
    job_rec: Optional[JobRecord],
) -> Dict[str, Any]:
    t0_run = time.perf_counter()
    shm_ring_name = str(params.get("shm_ring_name") or f"cfd_shm_{run_id}")
    enable_shm = bool(params.get("enable_shm", True))
    publish_every = max(1, int(params.get("shm_publish_every", 5)))
    shm_payload_hint = int(params.get("shm_payload_bytes", 262_144))
    write_results = bool(params.get("write_results", True))
    write_time_dir = str(params.get("write_time_dir", "1"))
    enable_run_logs = bool(params.get("enable_run_logs", True))
    autosave_every = max(0, int(params.get("autosave_every", 0)))
    retain_last_k = max(0, int(params.get("retain_last_k", 3)))
    mon_window = int(params.get("monitor_stop_window", 0))
    mon_tol = float(params.get("monitor_stop_tol", 1e-4))
    total_iters = max(1, int(cfg.max_iters))

    shm_writer: Optional[ShmFieldRingWriter] = None
    if enable_shm:
        old = shm_registry.pop(run_id, None)
        if old is not None:
            old.close()
        shm_writer = ShmFieldRingWriter(shm_ring_name, max(shm_payload_hint, n_cells * 24 + 8192))
        shm_registry[run_id] = shm_writer

    run_logger = CaseRunLogger(case_dir) if enable_run_logs else None
    mon_tracker = MonitorConvergenceTracker(window=mon_window, rel_tol=mon_tol)
    ckpt_writer: Optional[AsyncCheckpointWriter] = (
        AsyncCheckpointWriter(Path(case_dir) / "checkpoints", retain_last_k=retain_last_k)
        if autosave_every > 0 else None
    )

    u_cur: Optional[np.ndarray] = None
    p_cur: Optional[np.ndarray] = None
    t_cur: Optional[np.ndarray] = None
    warmstart_mode: Optional[str] = None
    if params.get("warmstart_ip_path"):
        mapped, _dims, warmstart_mode, _md = interpolate_ip_to_arrays(
            str(params["warmstart_ip_path"]),
            cell_centres,
            method=str(params.get("warmstart_method", "idw")),
            k_neighbors=int(params.get("warmstart_k", 4)),
            fields=("U", "p", "T"),
        )
        u_cur = mapped.get("U")
        p_cur = mapped.get("p")
        t_cur = mapped.get("T") if cfg.enable_energy else None

    if run_logger is not None:
        run_logger.log_transcript(
            f"START run_id={run_id} solver={solver_name} n_cells={n_cells} "
            f"max_iters={total_iters} warmstart={warmstart_mode or 'none'}"
        )

    done_iters = 0
    last_autosave_iter = 0
    converged_by_monitor = False
    autosave_written = 0
    last_res = None
    shm_slots: List[int] = []
    try:
        while done_iters < total_iters:
            if job_rec is not None and job_rec.is_cancelled():
                raise RuntimeError(f"Solver job '{run_id}' cancelled")
            chunk = min(publish_every, total_iters - done_iters)
            res = NativeFVMSolver.solve_flow(
                mesh_source, config=replace(cfg, max_iters=chunk), patch_bcs=patch_bcs,
                u_init=u_cur, p_init=p_cur, t_init=t_cur,
            )
            done_iters = min(total_iters, done_iters + (max(1, int(res.iterations)) if res.iterations > 0 else chunk))
            u_cur, p_cur, t_cur = res.u, res.p, res.t
            last_res = res

            u_f32 = np.ascontiguousarray(u_cur, dtype=np.float32).reshape(n_cells, 3) if u_cur is not None else np.zeros((n_cells, 3), dtype=np.float32)
            p_f32 = np.ascontiguousarray(p_cur, dtype=np.float32).ravel() if p_cur is not None else np.zeros(n_cells, dtype=np.float32)
            t_f32 = np.ascontiguousarray(t_cur, dtype=np.float32).ravel() if t_cur is not None else np.full(n_cells, float(cfg.t_ref), dtype=np.float32)
            u_mag_max = float(np.max(np.linalg.norm(u_f32.astype(np.float64), axis=1))) if n_cells > 0 else 0.0
            courant_max = float(u_mag_max * float(cfg.dt) / h_min) if np.isfinite(u_mag_max) else 0.0
            res_u, res_p, res_t, max_cont = float(res.residual_u), float(res.residual_p), float(res.residual_t), float(res.max_continuity_err)
            sim_t = done_iters * float(cfg.dt)

            if shm_writer is not None:
                res_vec = np.array([float(done_iters), res_u, res_p, res_t, courant_max, max_cont], dtype=np.float64)
                shm_slots.append(int(shm_writer.publish_fields(done_iters, sim_t, {"p": p_f32, "T": t_f32, "U": u_f32, "residuals": res_vec})))
            monitors = (
                {"p_mean_pa": float(np.mean(p_f32)), "t_max_k": float(np.max(t_f32)), "t_min_k": float(np.min(t_f32)), "u_max_ms": u_mag_max}
                if n_cells > 0 else {}
            )
            if run_logger is not None:
                run_logger.log_residual(done_iters, sim_t, time.perf_counter() - t0_run, res_u, res_p, res_t, courant_max, max_cont)
                run_logger.log_monitors(done_iters, sim_t, monitors)
            converged_by_monitor = mon_tracker.update(monitors)
            if ckpt_writer is not None and (done_iters == total_iters or res.converged or converged_by_monitor or (done_iters - last_autosave_iter) >= autosave_every):
                ckpt_writer.submit(done_iters, sim_t, {"U": u_f32, "p": p_f32, "T": t_f32})
                last_autosave_iter = done_iters
            if job_rec is not None:
                job_rec.progress = min(0.99, float(done_iters) / float(total_iters))
                job_rec.latest_residuals = {"iter": int(done_iters), "residual_u": res_u, "residual_p": res_p, "residual_t": res_t, "courant_max": courant_max}
            if res.converged or converged_by_monitor:
                break
    except Exception as exc:
        if run_logger is not None:
            run_logger.log_transcript(f"ERROR run_id={run_id} exc={type(exc).__name__}: {exc}")
        if shm_writer is not None:
            shm_registry.pop(run_id, None)
            shm_writer.close()
        raise
    finally:
        if ckpt_writer is not None:
            autosave_written = int(ckpt_writer.close().written_count)

    assert last_res is not None
    written_fields: List[str] = []
    if write_results:
        p_names = [pb.name for pb in patch_bcs] or ["wall"]
        written_fields = write_native_results_to_openfoam(
            Path(case_dir), write_time_dir, last_res.u, last_res.p, last_res.t, p_names,
            is_compressible=any(k in solver_name.lower() for k in ("cht", "rho", "reacting", "buoyant")),
        )
    if run_logger is not None:
        run_logger.log_transcript(
            f"END run_id={run_id} status=completed iters={done_iters} "
            f"converged={bool(last_res.converged)} converged_by_monitor={converged_by_monitor} "
            f"autosave_written={autosave_written}"
        )
    log_files = run_logger.log_paths() if run_logger is not None else None
    active_solvers[run_id] = {
        "run_id": run_id, "job_id": job_rec.job_id if job_rec is not None else None,
        "case_dir": str(case_dir), "solver": solver_name, "mpi_ranks": mpi_ranks,
        "status": "completed", "solver_mode": "native_cpp20", "shm_ring_name": shm_ring_name,
        "iterations": int(done_iters), "converged": bool(last_res.converged),
        "max_continuity_err": float(last_res.max_continuity_err), "written_fields": written_fields,
    }
    return {
        "run_id": run_id, "status": "completed", "case_dir": str(case_dir),
        "solver_mode": "native_cpp20", "shm_ring_name": shm_ring_name,
        "shm_enabled": enable_shm, "shm_published_slots": shm_slots,
        "iterations": int(done_iters), "converged": bool(last_res.converged),
        "converged_by_monitor": bool(converged_by_monitor),
        "residual_u": float(last_res.residual_u), "residual_p": float(last_res.residual_p),
        "residual_t": float(last_res.residual_t), "max_continuity_err": float(last_res.max_continuity_err),
        "written_fields": written_fields, "log_files": log_files,
        "warmstart_mapping_mode": warmstart_mode,
        "autosave_checkpoints_written": autosave_written,
    }


def run_native_cpp20_chunked_with_shm(
    *,
    run_id: str,
    case_dir: str,
    solver_name: str,
    mpi_ranks: int,
    params: Dict[str, Any],
    active_solvers: Dict[str, Dict[str, Any]],
    shm_registry: Dict[str, Any],
    job_rec: Optional[JobRecord] = None,
) -> Dict[str, Any]:
    """Run ``native_cpp20`` in chunks with live ``CFDFLD03`` SHM, logs, autosave & `.ip` warm-start."""
    mphys_path = params.get("mphys_path")
    patch_specs = params.get("patch_bcs") or []
    cfg_dict = params.get("solver_config") or {}
    cfg = NativeSolverConfig(**cfg_dict) if cfg_dict else NativeSolverConfig()
    common = dict(
        cfg=cfg, run_id=run_id, case_dir=case_dir, solver_name=solver_name, mpi_ranks=mpi_ranks,
        params=params, active_solvers=active_solvers, shm_registry=shm_registry, job_rec=job_rec,
    )
    if mphys_path and Path(mphys_path).is_file():
        with MeshHandle.open(mphys_path) as mh:
            patch_bcs = _build_patch_bcs_from_boundaries(list((mh.boundaries or {}).items()), patch_specs)
            vols = np.asarray(mh.cell_volumes_view(), dtype=np.float64)
            n_cells = int(len(vols))
            h_min = float(np.cbrt(max(float(np.min(vols)), 1e-30))) if n_cells > 0 else 1.0
            cc = np.asarray(mh.cell_centres_view(), dtype=np.float64)
            return _run_chunked_loop(mesh_source=mh, cell_centres=cc, n_cells=n_cells, h_min=max(h_min, 1e-12), patch_bcs=patch_bcs, **common)
    mesh_obj, patch_bcs = load_case_mesh_and_bcs(case_dir, patch_specs)
    vols = np.asarray(mesh_obj.cell_volumes, dtype=np.float64)
    n_cells = int(len(vols))
    h_min = float(np.cbrt(max(float(np.min(vols)), 1e-30))) if n_cells > 0 else 1.0
    cc = np.asarray(mesh_obj.cell_centres, dtype=np.float64)
    return _run_chunked_loop(mesh_source=mesh_obj, cell_centres=cc, n_cells=n_cells, h_min=max(h_min, 1e-12), patch_bcs=patch_bcs, **common)


def _finite(val: float, default: float = 0.0) -> float:
    f = float(val)
    return f if np.isfinite(f) else default


def _patch_values(
    fdict: Dict[str, Any],
    patch_name: str,
    start_face: int,
    n_faces: int,
    owner: np.ndarray,
    internal_arr: np.ndarray,
    is_vec: bool,
) -> np.ndarray:
    bf = (fdict.get("boundary_fields") or {}).get(patch_name)
    if bf is not None and bf.get("data") is not None:
        d = bf["data"]
        if np.ndim(d) == 0:
            return np.full(n_faces, float(d), dtype=np.float64)
        arr = np.asarray(d, dtype=np.float64)
        if is_vec:
            arr2 = arr.reshape(-1, 3)
            return np.tile(arr2[0], (n_faces, 1)) if arr2.shape[0] == 1 else arr2[:n_faces]
        arr1 = arr.ravel()
        return np.full(n_faces, float(arr1[0]), dtype=np.float64) if arr1.shape[0] == 1 else arr1[:n_faces]
    own = owner[start_face : start_face + n_faces]
    return internal_arr[own]


def compute_case_kpis(params: Dict[str, Any]) -> Dict[str, Any]:
    """Compute aerodynamic/thermal KPIs for an OpenFOAM case time directory."""
    case_dir_raw = params.get("case_dir")
    if not case_dir_raw:
        raise ValueError("results.compute_kpis requires 'case_dir'")
    cdir = Path(str(case_dir_raw))
    if not cdir.exists():
        raise FileNotFoundError(f"Case directory does not exist: {cdir}")
    time_dir = _resolve_time_dir(cdir, params.get("time_dir"), fallback="1")
    ref = dict(params.get("ref_values") or {})
    u_inf = float(ref.get("u_inf", 10.0))
    rho_inf = float(ref.get("rho_inf", 1.225))
    p_inf = float(ref.get("p_inf", 101325.0))
    a_ref = float(ref.get("a_ref", 1.0))
    mu_inf = float(ref.get("mu_inf", 1.81e-5))
    drag_dir = np.asarray(ref.get("drag_dir", [1.0, 0.0, 0.0]), dtype=np.float64)
    lift_dir = np.asarray(ref.get("lift_dir", [0.0, 1.0, 0.0]), dtype=np.float64)
    drag_dir = drag_dir / max(float(np.linalg.norm(drag_dir)), 1e-12)
    lift_dir = lift_dir / max(float(np.linalg.norm(lift_dir)), 1e-12)

    mesh = None
    poly_dir = cdir / "constant" / "polyMesh"
    if poly_dir.exists():
        mesh = FoamReader.load_mesh(poly_dir)
    n_cells = int(mesh.n_cells) if mesh is not None else 1

    def _try_load(fname: str) -> Optional[Dict[str, Any]]:
        try:
            return FoamReader.load_field(resolve_field_file(cdir, time_dir, fname), n_cells=n_cells, mesh=mesh)
        except FileNotFoundError:
            return None

    p_dict = _try_load("p")
    u_dict = _try_load("U")
    t_dict = _try_load("T")
    yp_dict = _try_load("yPlus")
    wss_dict = _try_load("wallShearStress")

    p_arr = np.zeros(n_cells, dtype=np.float64)
    if p_dict is not None:
        p_arr = _expand_field_to_cells(p_dict["internal_field"], n_cells, False)
        if validate_si_dimensions(p_dict["dimensions"]) == [0, 2, -2, 0, 0, 0, 0]:
            p_arr = p_arr * rho_inf
    u_arr = np.zeros((n_cells, 3), dtype=np.float64)
    if u_dict is not None:
        u_arr = _expand_field_to_cells(u_dict["internal_field"], n_cells, True)
    t_arr = np.full(n_cells, 300.0, dtype=np.float64)
    if t_dict is not None:
        t_arr = _expand_field_to_cells(t_dict["internal_field"], n_cells, False)

    p_mean = _finite(float(np.mean(p_arr))) if p_arr.size else 0.0
    p_ref = p_inf if abs(p_mean - p_inf) < 0.5 * max(abs(p_inf), 1.0) else 0.0
    u_max = _finite(float(np.max(np.linalg.norm(u_arr, axis=1)))) if u_arr.size else 0.0
    t_min = _finite(float(np.min(t_arr))) if t_arr.size else 0.0
    t_max = _finite(float(np.max(t_arr))) if t_arr.size else 0.0

    force_total = np.zeros(3, dtype=np.float64)
    mass_imbalance = 0.0
    p0_in_vals: List[float] = []
    p0_out_vals: List[float] = []
    yplus_vals: List[np.ndarray] = []

    req_walls = {str(w) for w in (params.get("wall_patches") or [])}
    if mesh is not None:
        owner = np.asarray(mesh.owner, dtype=np.int64)
        face_areas = np.asarray(mesh.face_areas, dtype=np.float64)
        face_centres = np.asarray(mesh.face_centres, dtype=np.float64)
        cell_centres = np.asarray(mesh.cell_centres, dtype=np.float64)

        for bp in mesh.boundaries:
            sf, nf = int(bp.start_face), int(bp.n_faces)
            if nf <= 0:
                continue
            ptype = str(bp.patch_type).lower()
            pname = str(bp.name)
            if ptype in ("empty", "symmetry", "symmetryplane"):
                continue
            sf_vec = face_areas[sf : sf + nf]
            sf_mag = np.linalg.norm(sf_vec, axis=1)
            n_hat = sf_vec / np.maximum(sf_mag[:, None], 1e-30)
            p_b = _patch_values(p_dict or {}, pname, sf, nf, owner, p_arr, False)
            if p_dict is not None and validate_si_dimensions(p_dict["dimensions"]) == [0, 2, -2, 0, 0, 0, 0]:
                if (p_dict.get("boundary_fields") or {}).get(pname, {}).get("data") is not None:
                    p_b = p_b * rho_inf
            u_b = _patch_values(u_dict or {}, pname, sf, nf, owner, u_arr, True)
            mass_imbalance += float(np.sum(rho_inf * np.sum(u_b * sf_vec, axis=1)))

            p0_b = p_b + 0.5 * rho_inf * np.sum(u_b * u_b, axis=1)
            if "inlet" in pname.lower():
                p0_in_vals.extend(p0_b.tolist())
            elif "outlet" in pname.lower():
                p0_out_vals.extend(p0_b.tolist())

            is_wall = (pname in req_walls) if req_walls else (ptype == "wall" or "wall" in pname.lower())
            if is_wall:
                force_total += np.sum((p_b - p_ref)[:, None] * sf_vec, axis=0)
                own = owner[sf : sf + nf]
                y_n = np.maximum(np.abs(np.sum((face_centres[sf : sf + nf] - cell_centres[own]) * n_hat, axis=1)), 1e-12)
                if wss_dict is not None:
                    tau_vec = _patch_values(wss_dict, pname, sf, nf, owner, np.zeros((n_cells, 3)), True)
                    force_total += np.sum(tau_vec * sf_mag[:, None], axis=0)
                    tau_mag = np.linalg.norm(tau_vec, axis=1)
                else:
                    u_own = u_arr[own]
                    u_tan = u_own - np.sum(u_own * n_hat, axis=1, keepdims=True) * n_hat
                    tau_vec = mu_inf * u_tan / y_n[:, None]
                    force_total += np.sum(tau_vec * sf_mag[:, None], axis=0)
                    tau_mag = np.linalg.norm(tau_vec, axis=1)
                if yp_dict is not None:
                    yp_internal = _expand_field_to_cells(yp_dict["internal_field"], n_cells, False)
                    yplus_vals.append(_patch_values(yp_dict, pname, sf, nf, owner, yp_internal, False))
                else:
                    u_tau = np.sqrt(np.maximum(tau_mag / max(rho_inf, 1e-12), 0.0))
                    yplus_vals.append(rho_inf * u_tau * y_n / max(mu_inf, 1e-12))

    q_dyn = max(0.5 * rho_inf * u_inf * u_inf * a_ref, 1e-12)
    cd = float(np.dot(force_total, drag_dir) / q_dyn)
    cl = float(np.dot(force_total, lift_dir) / q_dyn)
    if p0_in_vals and p0_out_vals:
        p0_in = float(np.mean(p0_in_vals))
        p0_out = float(np.mean(p0_out_vals))
        denom = max(abs(p0_in), 0.5 * rho_inf * u_inf * u_inf, 1.0)
        dp0_loss_pct = 100.0 * (p0_in - p0_out) / denom
    else:
        p0_all = p_arr + 0.5 * rho_inf * np.sum(u_arr * u_arr, axis=1)
        denom = max(float(np.max(np.abs(p0_all))), 0.5 * rho_inf * u_inf * u_inf, 1.0)
        dp0_loss_pct = 100.0 * float(np.max(p0_all) - np.min(p0_all)) / denom

    if yplus_vals:
        yp_cat = np.concatenate(yplus_vals)
        yp_min, yp_mean, yp_max = float(np.min(yp_cat)), float(np.mean(yp_cat)), float(np.max(yp_cat))
    elif yp_dict is not None:
        yp_all = _expand_field_to_cells(yp_dict["internal_field"], n_cells, False)
        yp_min, yp_mean, yp_max = float(np.min(yp_all)), float(np.mean(yp_all)), float(np.max(yp_all))
    else:
        yp_min = yp_mean = yp_max = 0.0

    return {
        "case_dir": str(cdir),
        "time_dir": time_dir,
        "cd_counts": _finite(cd * 1e4),
        "cl": _finite(cl),
        "dp0_loss_pct": _finite(dp0_loss_pct),
        "tmax_k": t_max,
        "tmin_k": t_min,
        "p_mean_pa": p_mean,
        "u_max_ms": u_max,
        "mass_imbalance_kg_s": _finite(mass_imbalance),
        "yplus_min": _finite(yp_min),
        "yplus_mean": _finite(yp_mean),
        "yplus_max": _finite(yp_max),
    }


def compute_diff_fields(params: Dict[str, Any]) -> Dict[str, Any]:
    """Compute ``phi_B - phi_A`` (exact or KD-Tree mapped onto mesh A) and export ``CFDFLD01``."""
    for key in ("case_dir_a", "case_dir_b", "field_name"):
        if not params.get(key):
            raise ValueError(f"results.diff_fields requires '{key}'")
    cdir_a = Path(str(params["case_dir_a"]))
    cdir_b = Path(str(params["case_dir_b"]))
    if not cdir_a.exists():
        raise FileNotFoundError(f"case_dir_a does not exist: {cdir_a}")
    if not cdir_b.exists():
        raise FileNotFoundError(f"case_dir_b does not exist: {cdir_b}")

    fname = str(params["field_name"])
    tdir_a = _resolve_time_dir(cdir_a, params.get("time_dir_a"), fallback="1")
    tdir_b = _resolve_time_dir(cdir_b, params.get("time_dir_b"), fallback="1")
    out_path = str(params.get("output_buffer_path") or (cdir_a / f"delta_{fname}.cfdfld01"))

    mesh_a = FoamReader.load_mesh(cdir_a / "constant" / "polyMesh") if (cdir_a / "constant" / "polyMesh").exists() else None
    mesh_b = FoamReader.load_mesh(cdir_b / "constant" / "polyMesh") if (cdir_b / "constant" / "polyMesh").exists() else None

    fdict_a = FoamReader.load_field(
        resolve_field_file(cdir_a, tdir_a, fname),
        n_cells=int(mesh_a.n_cells) if mesh_a is not None else None,
        mesh=mesh_a,
    )
    fdict_b = FoamReader.load_field(
        resolve_field_file(cdir_b, tdir_b, fname),
        n_cells=int(mesh_b.n_cells) if mesh_b is not None else None,
        mesh=mesh_b,
    )
    is_vec = bool(fdict_a["is_vector"])
    if is_vec != bool(fdict_b["is_vector"]):
        raise ValueError(f"Field '{fname}' vector/scalar mismatch between case A and case B")

    n_a = int(mesh_a.n_cells) if mesh_a is not None else int(np.asarray(fdict_a["internal_field"]).shape[0])
    n_b = int(mesh_b.n_cells) if mesh_b is not None else int(np.asarray(fdict_b["internal_field"]).shape[0])
    arr_a = _expand_field_to_cells(fdict_a["internal_field"], n_a, is_vec)
    arr_b = _expand_field_to_cells(fdict_b["internal_field"], n_b, is_vec)

    if mesh_a is not None and mesh_b is not None:
        if (
            arr_a.shape == arr_b.shape
            and mesh_a.n_cells == mesh_b.n_cells
            and np.allclose(mesh_a.cell_centres, mesh_b.cell_centres, rtol=1e-7, atol=1e-9)
        ):
            mapping_mode = "exact"
            b_mapped = arr_b
        else:
            mapping_mode = "nearest_cell_kdtree"
            _, nn = cKDTree(np.asarray(mesh_b.cell_centres, dtype=np.float64)).query(
                np.asarray(mesh_a.cell_centres, dtype=np.float64)
            )
            b_mapped = arr_b[np.asarray(nn, dtype=np.int64)]
    elif arr_a.shape == arr_b.shape:
        mapping_mode = "exact"
        b_mapped = arr_b
    else:
        raise ValueError(
            f"Cannot map mismatched field '{fname}' shapes {arr_a.shape} vs {arr_b.shape} without polyMesh"
        )

    delta = b_mapped - arr_a
    dims = validate_si_dimensions(fdict_a["dimensions"])
    buf_bytes, n_elems, _n_comps = pack_field_binary_f32(delta, dims, is_vector=is_vec)
    bin_path = atomic_write_bytes(out_path, buf_bytes)

    return {
        "field_name": fname,
        "mapping_mode": mapping_mode,
        "n_elements": int(n_elems),
        "dimensions": dims,
        "min_delta": _finite(float(np.min(delta))) if delta.size > 0 else 0.0,
        "max_delta": _finite(float(np.max(delta))) if delta.size > 0 else 0.0,
        "binary_buffer_path": bin_path,
        "binary_buffer_bytes": int(len(buf_bytes)),
    }
