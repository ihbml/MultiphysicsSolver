"""run_persistence.py
==================
Fluent-inspired workflow persistence helpers for CFDSolver:
  - CaseRunLogger: persistent `logs/run.log`, `logs/residuals.csv`, `logs/monitors.csv`
  - MonitorConvergenceTracker: sliding-window Report-Definition convergence condition
  - Setup export/import (`setup.export` / `setup.import`, decoupled TOML ≈ `.set`)
  - Interpolation files (`results.export_ip` / `results.interpolate_fields`, ≈ `.ip`)
"""

from __future__ import annotations

from collections import deque
import copy
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import tomllib
from typing import Any, Deque, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from scipy.spatial import cKDTree

from backend.core._case_ext import write_native_results_to_openfoam
from backend.core.project_manifest import compute_project_cache_hash
from backend.ipc.dimensions import validate_si_dimensions
from backend.ipc.frontend_v03_handlers import apply_module_configs
from backend.native_rust.foam_reader import FoamReader, list_time_dirs
from backend.physics_modules.registry import ModuleRegistry


def _atomic_write_text(path: Path, text: str) -> str:
    out_p = path.resolve()
    out_p.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = out_p.with_suffix(out_p.suffix + ".tmp")
    tmp_p.write_text(text, encoding="utf-8")
    os.replace(tmp_p, out_p)
    return str(out_p)


def _resolve_field_path(case_dir: Path, time_dir: str, field_name: str) -> Path:
    cand = case_dir / time_dir / field_name
    if cand.exists() or cand.with_name(field_name + ".gz").exists():
        return cand
    proc = case_dir / "processor0" / time_dir / field_name
    if proc.exists() or proc.with_name(field_name + ".gz").exists():
        return proc
    raise FileNotFoundError(
        f"Field '{field_name}' not found in time directory '{time_dir}' of {case_dir}"
    )


def _resolve_time_dir(case_dir: Path, requested: Optional[Any], fallback: str = "1") -> str:
    if requested is not None and str(requested).strip():
        return str(requested).strip()
    times = list_time_dirs(case_dir)
    return str(times[-1].time_dir) if times else fallback


def _expand_field(raw: Any, n_cells: int, is_vec: bool) -> np.ndarray:
    arr = np.asarray(raw, dtype=np.float64)
    if is_vec:
        arr2 = arr.reshape(-1, 3)
        return np.tile(arr2[0], (n_cells, 1)) if arr2.shape[0] == 1 and n_cells > 1 else arr2
    arr1 = arr.ravel()
    return np.full(n_cells, float(arr1[0]), dtype=np.float64) if arr1.shape[0] == 1 and n_cells > 1 else arr1


# ---------------------------------------------------------------------------
# 1. Persistent CaseRunLogger & MonitorConvergenceTracker
# ---------------------------------------------------------------------------

class CaseRunLogger:
    """Appends transcript, residual, and monitor histories under ``<case_dir>/logs/``."""

    _RES_HEADER = ["iter", "sim_time", "wall_s", "res_u", "res_p", "res_t", "courant_max", "max_cont_err"]

    def __init__(self, case_dir: Union[str, Path]) -> None:
        self._logs_dir = Path(case_dir) / "logs"
        self._logs_dir.mkdir(parents=True, exist_ok=True)
        self.run_log_path = self._logs_dir / "run.log"
        self.residuals_csv_path = self._logs_dir / "residuals.csv"
        self.monitors_csv_path = self._logs_dir / "monitors.csv"
        self._monitor_cols: Optional[List[str]] = None

    def log_paths(self) -> Dict[str, str]:
        return {
            "run_log": str(self.run_log_path.resolve()),
            "residuals_csv": str(self.residuals_csv_path.resolve()),
            "monitors_csv": str(self.monitors_csv_path.resolve()),
        }

    def log_transcript(self, message: str) -> None:
        ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        with self.run_log_path.open("a", encoding="utf-8") as fh:
            fh.write(f"[{ts}] {message}\n")

    def log_residual(
        self,
        step: int,
        sim_time: float,
        wall_s: float,
        res_u: float,
        res_p: float,
        res_t: float,
        courant_max: float,
        max_cont_err: float,
    ) -> None:
        need_header = (not self.residuals_csv_path.exists()) or self.residuals_csv_path.stat().st_size == 0
        with self.residuals_csv_path.open("a", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh)
            if need_header:
                writer.writerow(self._RES_HEADER)
            writer.writerow([
                int(step),
                f"{float(sim_time):.10g}",
                f"{float(wall_s):.6g}",
                f"{float(res_u):.10g}",
                f"{float(res_p):.10g}",
                f"{float(res_t):.10g}",
                f"{float(courant_max):.10g}",
                f"{float(max_cont_err):.10g}",
            ])

    def log_monitors(self, step: int, sim_time: float, monitors: Dict[str, float]) -> None:
        if not monitors:
            return
        if self._monitor_cols is None:
            if self.monitors_csv_path.exists() and self.monitors_csv_path.stat().st_size > 0:
                with self.monitors_csv_path.open("r", encoding="utf-8", newline="") as fh:
                    first = next(csv.reader(fh), [])
                self._monitor_cols = [c for c in first if c not in ("iter", "sim_time")]
            else:
                self._monitor_cols = sorted(str(k) for k in monitors.keys())
        need_header = (not self.monitors_csv_path.exists()) or self.monitors_csv_path.stat().st_size == 0
        with self.monitors_csv_path.open("a", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh)
            if need_header:
                writer.writerow(["iter", "sim_time", *self._monitor_cols])
            row = [int(step), f"{float(sim_time):.10g}"]
            for col in self._monitor_cols:
                val = monitors.get(col, 0.0)
                row.append(f"{float(val):.10g}" if np.isfinite(float(val)) else "")
            writer.writerow(row)


def _read_csv_floats(path: Path) -> List[Dict[str, float]]:
    if not path.is_file():
        return []
    out: List[Dict[str, float]] = []
    with path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            parsed: Dict[str, float] = {}
            for k, v in row.items():
                if k is None or v is None or v == "":
                    continue
                try:
                    parsed[k] = float(v)
                except ValueError:
                    continue
            if parsed:
                out.append(parsed)
    return out


def read_residuals_csv(case_dir: Union[str, Path]) -> List[Dict[str, float]]:
    return _read_csv_floats(Path(case_dir) / "logs" / "residuals.csv")


def read_monitors_csv(case_dir: Union[str, Path]) -> List[Dict[str, float]]:
    return _read_csv_floats(Path(case_dir) / "logs" / "monitors.csv")


class MonitorConvergenceTracker:
    """Sliding-window relative-spread convergence check on scalar monitors."""

    def __init__(
        self,
        window: int = 0,
        rel_tol: float = 1e-4,
        monitor_names: Optional[Sequence[str]] = None,
    ) -> None:
        self._window = int(window)
        self._rel_tol = float(rel_tol)
        self._names = [str(n) for n in monitor_names] if monitor_names else None
        self._history: Dict[str, Deque[float]] = {}

    def update(self, monitors: Dict[str, float]) -> bool:
        if self._window <= 1 or not monitors:
            return False
        keys = self._names if self._names is not None else sorted(monitors.keys())
        if not keys:
            return False
        for k in keys:
            if k not in monitors:
                return False
            fv = float(monitors[k])
            if not np.isfinite(fv):
                return False
            buf = self._history.setdefault(k, deque(maxlen=self._window))
            buf.append(fv)
        for k in keys:
            buf = self._history.get(k)
            if buf is None or len(buf) < self._window:
                return False
            arr = np.asarray(buf, dtype=np.float64)
            scale = max(float(np.abs(np.mean(arr))), 1e-12)
            spread = float(np.max(arr) - np.min(arr))
            if spread / scale > self._rel_tol:
                return False
        return True


# ---------------------------------------------------------------------------
# 2. Decoupled Setup Export / Import (`setup.export` / `setup.import`, ≈ .set)
# ---------------------------------------------------------------------------

def _toml_key(key: str) -> str:
    s = str(key)
    if s and all(c.isalnum() or c in ("_", "-") for c in s):
        return s
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def _toml_scalar(val: Any) -> str:
    if isinstance(val, bool):
        return "true" if val else "false"
    if isinstance(val, (int, np.integer)):
        return str(int(val))
    if isinstance(val, (float, np.floating)):
        fv = float(val)
        return "0.0" if not np.isfinite(fv) else repr(fv)
    if isinstance(val, (list, tuple)):
        return "[" + ", ".join(_toml_scalar(x) for x in val if x is not None) + "]"
    if isinstance(val, dict):
        items = [f"{_toml_key(k)} = {_toml_scalar(v)}" for k, v in sorted(val.items()) if v is not None]
        return "{ " + ", ".join(items) + " }"
    esc = str(val).replace("\\", "\\\\").replace('"', '\\"').replace("\n", "\\n")
    return f'"{esc}"'


def _emit_toml_table(data: Dict[str, Any], prefix: Tuple[str, ...], blocks: List[str]) -> None:
    scalars: List[str] = []
    subtables: List[Tuple[str, Dict[str, Any]]] = []
    for k, v in data.items():
        if v is None:
            continue
        if isinstance(v, dict):
            subtables.append((str(k), v))
        else:
            scalars.append(f"{_toml_key(str(k))} = {_toml_scalar(v)}")
    if prefix and (scalars or not subtables):
        header = "[" + ".".join(_toml_key(p) for p in prefix) + "]"
        blocks.append("\n".join([header, *scalars]))
    elif not prefix and scalars:
        blocks.append("\n".join(scalars))
    for sk, sv in subtables:
        _emit_toml_table(sv, prefix + (sk,), blocks)


def _dump_toml(data: Dict[str, Any]) -> str:
    blocks: List[str] = []
    _emit_toml_table(data, (), blocks)
    return "\n\n".join(blocks) + "\n"


def _apply_dotted_override(target: Dict[str, Any], dotted_key: str, value: Any) -> None:
    parts = [p for p in str(dotted_key).split(".") if p]
    if not parts:
        return
    cur = target
    for part in parts[:-1]:
        nxt = cur.get(part)
        if not isinstance(nxt, dict):
            nxt = {}
            cur[part] = nxt
        cur = nxt
    cur[parts[-1]] = value


def export_setup_payload(registry: ModuleRegistry, params: Dict[str, Any]) -> Dict[str, Any]:
    """Export decoupled physics/numerics/monitor setup (≈ Fluent ``.set``) as TOML."""
    if params.get("module_configs") is not None or params.get("active_modules") is not None:
        apply_module_configs(registry, params.get("active_modules"), params.get("module_configs"))
    mod_configs: Dict[str, Any] = {}
    active_modules: List[str] = []
    for name, mod in registry.get_all_modules().items():
        if mod.config.enabled:
            active_modules.append(name)
        mod_configs[name] = {
            "enabled": bool(mod.config.enabled),
            "variant": str(mod.config.model_variant or ""),
            "parameters": dict(mod.config.parameters),
        }
    setup_doc: Dict[str, Any] = {
        "format": "cfdsolver.setup.v1",
        "solver": str(params.get("solver", params.get("solver_name", "simpleFoam"))),
        "domain_mode": str(params.get("domain_mode", "internal_fluid")),
        "active_modules": sorted(active_modules),
        "module_configs": mod_configs,
        "numerics": dict(params.get("numerics") or {}),
        "operating_conditions": dict(params.get("operating_conditions") or {}),
        "surface_monitors": dict(params.get("surface_monitors") or {}),
        "expressions": dict(params.get("expressions") or {}),
        "boundaries": dict(params.get("boundaries") or {}),
        "input_parameters": dict(params.get("input_parameters") or {}),
        "output_parameters": list(params.get("output_parameters") or []),
        "autosave": dict(params.get("autosave") or {"autosave_every": 0, "retain_last_k": 3}),
    }
    setup_hash = compute_project_cache_hash(setup_doc)
    toml_text = _dump_toml(setup_doc)
    out_path_str: Optional[str] = None
    if params.get("output_path"):
        out_path_str = _atomic_write_text(Path(str(params["output_path"])), toml_text)
    return {
        "setup_hash": setup_hash,
        "output_path": out_path_str,
        "toml_text": toml_text,
        "active_modules": sorted(active_modules),
        "input_parameters": setup_doc["input_parameters"],
        "output_parameters": setup_doc["output_parameters"],
    }


def import_setup_payload(registry: ModuleRegistry, params: Dict[str, Any]) -> Dict[str, Any]:
    """Load a decoupled TOML setup file (or ``toml_text``), apply overrides, and update registry."""
    if params.get("setup_path"):
        p = Path(str(params["setup_path"]))
        if not p.is_file():
            raise FileNotFoundError(f"Setup TOML not found: {p}")
        raw_text = p.read_text(encoding="utf-8")
    elif params.get("toml_text"):
        raw_text = str(params["toml_text"])
    else:
        raise ValueError("setup.import requires 'setup_path' or 'toml_text'")
    setup_doc: Dict[str, Any] = copy.deepcopy(tomllib.loads(raw_text))
    overrides = params.get("parameter_overrides") or {}
    applied_overrides: Dict[str, Any] = {}
    if isinstance(overrides, dict):
        in_params = setup_doc.setdefault("input_parameters", {})
        for k, v in overrides.items():
            ks = str(k)
            if "." in ks:
                _apply_dotted_override(setup_doc, ks, v)
            else:
                in_params[ks] = v
                if ks in setup_doc:
                    setup_doc[ks] = v
            applied_overrides[ks] = v
    errors, active_out = apply_module_configs(
        registry,
        setup_doc.get("active_modules"),
        setup_doc.get("module_configs"),
    )
    setup_hash = compute_project_cache_hash(setup_doc)
    return {
        "setup_hash": setup_hash,
        "active_modules": sorted(active_out),
        "errors": errors,
        "setup": setup_doc,
        "applied_overrides": applied_overrides,
    }


# ---------------------------------------------------------------------------
# 3. Interpolation Files (`results.export_ip` / `results.interpolate_fields`, ≈ .ip)
# ---------------------------------------------------------------------------

def export_interpolation_file(params: Dict[str, Any]) -> Dict[str, Any]:
    """Export topology-independent cell-centre point cloud + fields to ``.ip.npz``."""
    case_dir_raw = params.get("case_dir")
    if not case_dir_raw:
        raise ValueError("results.export_ip requires 'case_dir'")
    cdir = Path(str(case_dir_raw))
    poly_dir = cdir / "constant" / "polyMesh"
    if not poly_dir.exists():
        raise FileNotFoundError(f"polyMesh not found in case_dir: {poly_dir}")
    mesh = FoamReader.load_mesh(poly_dir)
    n_cells = int(mesh.n_cells)
    time_dir = _resolve_time_dir(cdir, params.get("time_dir"), fallback="1")
    req_fields = [str(f) for f in (params.get("fields") or ["U", "p", "T"])]
    out_path = Path(str(params.get("output_path") or (cdir / "warmstart.ip.npz"))).resolve()
    if out_path.suffix.lower() != ".npz":
        out_path = out_path.with_suffix(".ip.npz")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    arrays: Dict[str, np.ndarray] = {
        "cell_centres": np.asarray(mesh.cell_centres, dtype=np.float64),
    }
    meta_fields: Dict[str, Dict[str, Any]] = {}
    for fname in req_fields:
        try:
            fpath = _resolve_field_path(cdir, time_dir, fname)
        except FileNotFoundError:
            continue
        fdict = FoamReader.load_field(fpath, n_cells=n_cells, mesh=mesh)
        is_vec = bool(fdict["is_vector"])
        arr = _expand_field(fdict["internal_field"], n_cells, is_vec)
        arrays[f"field__{fname}"] = np.ascontiguousarray(arr, dtype=np.float64)
        meta_fields[fname] = {
            "is_vector": is_vec,
            "dimensions": validate_si_dimensions(fdict["dimensions"]),
        }
    if not meta_fields:
        raise FileNotFoundError(f"None of requested fields {req_fields} found in {cdir / time_dir}")

    meta = {
        "format": "cfdsolver.ip.v1",
        "source_case_dir": str(cdir.resolve()),
        "source_time_dir": time_dir,
        "n_cells": n_cells,
        "fields": meta_fields,
    }
    arrays["meta_json"] = np.array(json.dumps(meta), dtype=np.str_)
    tmp_path = out_path.with_name(f".{out_path.stem}.{os.getpid()}.tmp.npz")
    np.savez_compressed(tmp_path, **arrays)
    os.replace(tmp_path, out_path)
    return {
        "ip_path": str(out_path),
        "n_cells": n_cells,
        "time_dir": time_dir,
        "fields": sorted(meta_fields.keys()),
        "bytes": int(out_path.stat().st_size),
    }


def interpolate_ip_to_arrays(
    ip_path: Union[str, Path],
    target_centres: np.ndarray,
    *,
    method: str = "idw",
    k_neighbors: int = 4,
    fields: Optional[Sequence[str]] = None,
) -> Tuple[Dict[str, np.ndarray], Dict[str, List[int]], str, float]:
    """Map an ``.ip.npz`` point cloud onto ``target_centres`` via exact, nearest, or IDW KD-Tree."""
    p = Path(ip_path)
    if not p.is_file():
        raise FileNotFoundError(f"Interpolation file not found: {p}")
    tgt = np.asarray(target_centres, dtype=np.float64).reshape(-1, 3)
    with np.load(p, allow_pickle=False) as data:
        src = np.asarray(data["cell_centres"], dtype=np.float64).reshape(-1, 3)
        meta = json.loads(str(data["meta_json"].item()))
        avail = dict(meta.get("fields", {}))
        selected = [str(f) for f in fields if str(f) in avail] if fields else sorted(avail.keys())
        src_arrays = {f: np.asarray(data[f"field__{f}"], dtype=np.float64) for f in selected}

    dims = {f: list(avail[f]["dimensions"]) for f in selected}
    if tgt.shape == src.shape and np.allclose(tgt, src, rtol=1e-7, atol=1e-9):
        return {f: src_arrays[f].copy() for f in selected}, dims, "exact", 0.0

    tree = cKDTree(src)
    mode_req = str(method).lower()
    k_eff = 1 if (mode_req == "nearest" or int(k_neighbors) <= 1 or len(src) == 1) else min(int(k_neighbors), len(src))
    if k_eff == 1:
        dists, nn = tree.query(tgt, k=1)
        nn_idx = np.asarray(nn, dtype=np.int64).ravel()
        mean_d = float(np.mean(np.asarray(dists, dtype=np.float64))) if len(tgt) > 0 else 0.0
        return {f: src_arrays[f][nn_idx].copy() for f in selected}, dims, "kdtree_nearest", mean_d

    dists, nn = tree.query(tgt, k=k_eff)
    dists_arr = np.asarray(dists, dtype=np.float64).reshape(len(tgt), k_eff)
    nn_arr = np.asarray(nn, dtype=np.int64).reshape(len(tgt), k_eff)
    exact_hit = dists_arr[:, 0] < 1e-14
    safe_d = np.maximum(dists_arr, 1e-14)
    weights = 1.0 / (safe_d * safe_d)
    weights /= np.sum(weights, axis=1, keepdims=True)
    if np.any(exact_hit):
        weights[exact_hit] = 0.0
        weights[exact_hit, 0] = 1.0

    mapped: Dict[str, np.ndarray] = {}
    for f in selected:
        vals = src_arrays[f][nn_arr]
        if vals.ndim == 2:
            mapped[f] = np.sum(weights * vals, axis=1)
        else:
            mapped[f] = np.sum(weights[:, :, None] * vals, axis=1)
    mean_d = float(np.mean(dists_arr[:, 0])) if len(tgt) > 0 else 0.0
    return mapped, dims, "kdtree_idw", mean_d


def interpolate_fields_to_case(params: Dict[str, Any]) -> Dict[str, Any]:
    """Map an ``.ip.npz`` file onto ``target_case_dir/constant/polyMesh`` and write fields."""
    ip_path = params.get("ip_path")
    target_dir_raw = params.get("target_case_dir")
    if not ip_path or not target_dir_raw:
        raise ValueError("results.interpolate_fields requires 'ip_path' and 'target_case_dir'")
    tdir = Path(str(target_dir_raw))
    poly_dir = tdir / "constant" / "polyMesh"
    if not poly_dir.exists():
        raise FileNotFoundError(f"polyMesh not found in target_case_dir: {poly_dir}")
    mesh = FoamReader.load_mesh(poly_dir)
    mapped, dims, mode, mean_d = interpolate_ip_to_arrays(
        str(ip_path),
        np.asarray(mesh.cell_centres, dtype=np.float64),
        method=str(params.get("method", "idw")),
        k_neighbors=int(params.get("k_neighbors", 4)),
        fields=params.get("fields"),
    )
    target_time_dir = str(params.get("target_time_dir", "0"))
    write_fields = bool(params.get("write_fields", True))
    written: List[str] = []
    if write_fields:
        p_names = [bp.name for bp in getattr(mesh, "boundaries", [])] or ["wall"]
        is_comp = dims.get("p") == [1, -1, -2, 0, 0, 0, 0]
        written = write_native_results_to_openfoam(
            tdir, target_time_dir, mapped.get("U"), mapped.get("p"), mapped.get("T"), p_names, is_compressible=is_comp
        )
    with np.load(ip_path, allow_pickle=False) as data:
        n_src = int(data["cell_centres"].shape[0])
    return {
        "target_case_dir": str(tdir.resolve()),
        "target_time_dir": target_time_dir,
        "mapping_mode": mode,
        "n_source_cells": n_src,
        "n_target_cells": int(mesh.n_cells),
        "mean_nn_distance_m": mean_d,
        "mapped_fields": sorted(mapped.keys()),
        "written_fields": written,
        "dimensions": dims,
    }
