"""Deterministic benchmark CLI for the native C++20/OpenMP coupled FVM solver."""

from __future__ import annotations

import argparse
import ctypes
import ctypes.wintypes
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time
import tracemalloc
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


class _ProcessMemoryCounters(ctypes.Structure):
    _fields_ = [
        ("cb", ctypes.wintypes.DWORD), ("PageFaultCount", ctypes.wintypes.DWORD),
        ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t),
    ]


def _get_peak_rss_mb() -> float:
    try:
        import psutil  # type: ignore[import-not-found]

        mem = psutil.Process(os.getpid()).memory_info()
        peak = getattr(mem, "peak_wset", getattr(mem, "rss", 0))
        return float(peak) / (1024.0 * 1024.0)
    except Exception:
        pass

    if sys.platform.startswith("win"):
        try:
            k32 = ctypes.windll.kernel32
            k32.GetCurrentProcess.restype = ctypes.wintypes.HANDLE
            fn = getattr(k32, "K32GetProcessMemoryInfo", None) or ctypes.windll.psapi.GetProcessMemoryInfo
            fn.argtypes = [ctypes.wintypes.HANDLE, ctypes.POINTER(_ProcessMemoryCounters), ctypes.wintypes.DWORD]
            fn.restype = ctypes.wintypes.BOOL
            c = _ProcessMemoryCounters(cb=ctypes.sizeof(_ProcessMemoryCounters))
            if fn(k32.GetCurrentProcess(), ctypes.byref(c), c.cb):
                return float(c.PeakWorkingSetSize) / (1024.0 * 1024.0)
        except Exception:
            pass

    if tracemalloc.is_tracing():
        _, peak_bytes = tracemalloc.get_traced_memory()
        return float(peak_bytes) / (1024.0 * 1024.0)
    return 0.0


def _ensure_native_dlls() -> None:
    s_dir, m_dir = REPO_ROOT / "backend" / "solver", REPO_ROOT / "backend" / "meshing"
    env_ov = os.environ.get("CFD_SOLVER_NATIVE_LIB_PATH")
    has_solver = any((s_dir / p).is_file() for p in ("cfd_solver_native.dll", "native/build/Release/cfd_solver_native.dll", "native/build/cfd_solver_native.dll")) or bool(env_ov and Path(env_ov).is_file())
    has_mesher = any((m_dir / p).is_file() for p in ("cfd_mesher_native.dll", "native/build/Release/cfd_mesher_native.dll", "native/build/cfd_mesher_native.dll"))
    if has_solver and has_mesher:
        return
    env = os.environ.copy()
    env.setdefault("CMAKE_BUILD_PARALLEL_LEVEL", "4")
    res = subprocess.run([sys.executable, str(REPO_ROOT / "tools" / "dev.py"), "build"], cwd=str(REPO_ROOT), env=env)
    if res.returncode != 0:
        raise RuntimeError(f"tools/dev.py build failed with exit code {res.returncode}")


def _stretched_axis_coords(length: float, n: int, target_edge_size: float) -> np.ndarray:
    """Return symmetric tanh-stretched coordinates with first-cell height matching target_edge_size."""
    xi = np.linspace(-1.0, 1.0, n + 1)
    uniform = length / n
    if target_edge_size >= uniform * 0.999:
        return np.linspace(0.0, length, n + 1)

    def first_dy(beta: float) -> float:
        return 0.5 * length * (1.0 - math.tanh(beta * (1.0 - 2.0 / n)) / math.tanh(beta))

    lo, hi = 1e-3, 8.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if first_dy(mid) > target_edge_size:
            lo = mid
        else:
            hi = mid
    beta = 0.5 * (lo + hi)
    return 0.5 * length * (1.0 + np.tanh(beta * xi) / np.tanh(beta))


def build_hex_slab_3d(
    nx: int,
    ny: int,
    nz: int,
    lx: float,
    ly: float,
    lz: float,
    y_coords: Optional[np.ndarray] = None,
    split_x_by_y: Optional[float] = None,
) -> Tuple[Any, Dict[str, Tuple[int, int]]]:
    """Build a contiguous-patch 3D structured hex mesh via native diFVM topology."""
    from backend.meshing.difvm_topology import compute_difvm_topology_native
    from backend.meshing.models import UnstructuredMesh

    x = np.linspace(0.0, lx, nx + 1)
    y = np.asarray(y_coords, dtype=np.float64) if y_coords is not None else np.linspace(0.0, ly, ny + 1)
    z = np.linspace(0.0, lz, nz + 1)
    if len(y) != ny + 1:
        raise ValueError("y_coords length must equal ny + 1")

    pts = [[float(x[i]), float(y[j]), float(z[k])] for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)]
    sx, sy = nx + 1, (nx + 1) * (ny + 1)
    def vid(i: int, j: int, k: int) -> int:
        return k * sy + j * sx + i
    cells = [
        np.array([vid(i, j, k), vid(i + 1, j, k), vid(i + 1, j + 1, k), vid(i, j + 1, k),
                  vid(i, j, k + 1), vid(i + 1, j, k + 1), vid(i + 1, j + 1, k + 1), vid(i, j + 1, k + 1)], dtype=np.int64)
        for k in range(nz) for j in range(ny) for i in range(nx)
    ]
    raw = compute_difvm_topology_native(np.asarray(pts, dtype=np.float64), cells)
    int_idx = np.where(raw.neighbour >= 0)[0]
    bnd_idx = np.where(raw.neighbour < 0)[0]
    names = ("left", "right", "bottom", "top", "frontAndBack") if split_x_by_y is None else (
        "left_solid", "left_fluid", "right_solid", "right_fluid", "bottom", "top", "frontAndBack"
    )
    buckets: Dict[str, List[int]] = {name: [] for name in names}
    tol_x = 0.25 * (lx / nx)
    tol_y = 0.25 * float(np.min(np.diff(y)))
    tol_z = 0.25 * (lz / nz)
    for f in bnd_idx:
        xc, yc, zc = raw.face_centres[f]
        if abs(xc) < tol_x:
            key = "left" if split_x_by_y is None else ("left_solid" if yc < split_x_by_y else "left_fluid")
        elif abs(xc - lx) < tol_x:
            key = "right" if split_x_by_y is None else ("right_solid" if yc < split_x_by_y else "right_fluid")
        elif abs(yc) < tol_y:
            key = "bottom"
        elif abs(yc - ly) < tol_y:
            key = "top"
        elif abs(zc) < tol_z or abs(zc - lz) < tol_z:
            key = "frontAndBack"
        else:
            raise RuntimeError(f"Unclassified boundary face at {(xc, yc, zc)}")
        buckets[key].append(int(f))

    order: List[int] = [int(i) for i in int_idx]
    spans: Dict[str, Tuple[int, int]] = {}
    cursor = len(int_idx)
    for name in names:
        flist = buckets[name]
        if not flist:
            continue
        spans[name] = (cursor, len(flist))
        order.extend(flist)
        cursor += len(flist)

    perm = np.asarray(order, dtype=np.int64)
    mesh = UnstructuredMesh(
        points=raw.points, cells=raw.cells, owner=raw.owner[perm], neighbour=raw.neighbour[perm],
        face_areas=raw.face_areas[perm], face_centres=raw.face_centres[perm],
        cell_centres=raw.cell_centres, cell_volumes=raw.cell_volumes,
        delta_f=raw.delta_f[perm], k_f=raw.k_f[perm],
        boundaries={k: {"start_face": v[0], "n_faces": v[1]} for k, v in spans.items()},
    )
    return mesh, spans


def _make_patches(spans: Dict[str, Tuple[int, int]], spec: Dict[str, Dict[str, Any]]) -> List[Any]:
    from backend.solver.native_driver import PatchBC

    patches = []
    for pid, (name, (sf, nf)) in enumerate(spans.items()):
        kw = dict(spec[name])
        patches.append(PatchBC(name=name, start_face=sf, num_faces=nf, patch_id=pid, **kw))
    return patches


def _build_cases() -> List[Tuple[str, Callable[[], Dict[str, Any]]]]:
    from backend.solver.native_driver import (
        NativeSolverConfig,
        SolverCouplingMode,
        SolverLinearMode,
        SolverPatchBcType,
        SolverPreconditionerMode,
        SolverThermalBcType,
    )

    def _run_case_cfg(
        coupling: Any, max_it: int, rho: float, mu: float, tol: float, lin: Any, precond: Any, **kw: Any
    ) -> Any:
        return NativeSolverConfig(
            coupling_mode=coupling, max_iters=max_it, rho=rho, mu=mu, tol_rel=tol,
            linear_solver=lin, preconditioner_mode=precond, **kw,
        )

    def cavity() -> Dict[str, Any]:
        mesh, spans = build_hex_slab_3d(16, 16, 4, 1.0, 1.0, 0.25)
        patches = _make_patches(spans, {
            "top": {"bc_type": SolverPatchBcType.MOVING_WALL, "u_val": (1.0, 0.0, 0.0)},
            "bottom": {"bc_type": SolverPatchBcType.WALL_NOSLIP}, "left": {"bc_type": SolverPatchBcType.WALL_NOSLIP},
            "right": {"bc_type": SolverPatchBcType.WALL_NOSLIP}, "frontAndBack": {"bc_type": SolverPatchBcType.SYMMETRY},
        })
        cfg = _run_case_cfg(SolverCouplingMode.COUPLED_4X4, 30, 1.0, 0.01, 1e-6, SolverLinearMode.CPR_FGMRES, SolverPreconditionerMode.CPR_2STAGE)
        return {"mesh": mesh, "config": cfg, "patch_bcs": patches}

    def duct(nx: int, ny: int, nz: int, ar_target: Optional[float], use_gcro: bool) -> Dict[str, Any]:
        lx, ly, lz = 2.0, 0.2, 0.08 if nz == 4 else 0.04
        y_coords = _stretched_axis_coords(ly, ny, (lx / nx) / ar_target) if ar_target is not None else None
        mesh, spans = build_hex_slab_3d(nx, ny, nz, lx, ly, lz, y_coords=y_coords)
        patches = _make_patches(spans, {
            "left": {"bc_type": SolverPatchBcType.INLET_VELOCITY, "u_val": (1.0, 0.0, 0.0)},
            "right": {"bc_type": SolverPatchBcType.OUTLET_PRESSURE, "p_val": 0.0},
            "bottom": {"bc_type": SolverPatchBcType.WALL_NOSLIP}, "top": {"bc_type": SolverPatchBcType.WALL_NOSLIP},
            "frontAndBack": {"bc_type": SolverPatchBcType.SYMMETRY},
        })
        lin = SolverLinearMode.GCRO_DR if use_gcro else SolverLinearMode.CPR_FGMRES
        cfg = _run_case_cfg(SolverCouplingMode.COUPLED_4X4, 35, 1.0, 0.02, 1e-6, lin, SolverPreconditionerMode.CPR_2STAGE, gcro_dr_k=8)
        extra = {"aspect_ratio": round(float((lx / nx) / np.min(np.diff(y_coords))), 2)} if y_coords is not None else {}
        return {"mesh": mesh, "config": cfg, "patch_bcs": patches, **extra}

    def cht() -> Dict[str, Any]:
        mesh, spans = build_hex_slab_3d(20, 12, 3, 1.0, 0.6, 0.15, split_x_by_y=0.3)
        region = np.where(mesh.cell_centres[:, 1] < 0.3, 1, 0).astype(np.int32)
        kappa = np.where(region == 1, 20.0, 0.1).astype(np.float64)
        patches = _make_patches(spans, {
            "left_solid": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "left_fluid": {"bc_type": SolverPatchBcType.INLET_VELOCITY, "u_val": (0.5, 0.0, 0.0), "t_bc_type": SolverThermalBcType.FIXED_VALUE, "t_val": 300.0},
            "right_solid": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "right_fluid": {"bc_type": SolverPatchBcType.OUTLET_PRESSURE, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "bottom": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.FIXED_VALUE, "t_val": 350.0},
            "top": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "frontAndBack": {"bc_type": SolverPatchBcType.SYMMETRY, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
        })
        cfg = _run_case_cfg(SolverCouplingMode.COUPLED_5X5, 35, 1.0, 0.02, 1e-6, SolverLinearMode.CPR_FGMRES, SolverPreconditionerMode.CPR_2STAGE, enable_energy=True, cp=1000.0, kappa=0.1)
        return {"mesh": mesh, "config": cfg, "patch_bcs": patches, "cell_kappa": kappa, "cell_region": region, "t_init": np.full(mesh.num_cells, 325.0, dtype=np.float64)}

    def buoyancy(precond: SolverPreconditionerMode, lin_mode: SolverLinearMode) -> Dict[str, Any]:
        mesh, spans = build_hex_slab_3d(14, 14, 2, 0.1, 0.1, 0.02)
        patches = _make_patches(spans, {
            "left": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.FIXED_VALUE, "t_val": 301.0},
            "right": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.FIXED_VALUE, "t_val": 300.0},
            "bottom": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "top": {"bc_type": SolverPatchBcType.WALL_NOSLIP, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
            "frontAndBack": {"bc_type": SolverPatchBcType.SYMMETRY, "t_bc_type": SolverThermalBcType.ZERO_GRADIENT},
        })
        cfg = _run_case_cfg(SolverCouplingMode.COUPLED_5X5, 40, 1.2, 1.8e-4, 1e-6, lin_mode, precond, enable_energy=True, cp=1005.0, kappa=0.26, beta_thermal=3.3e-3, gravity=(0.0, -9.81, 0.0), t_ref=300.5)
        return {"mesh": mesh, "config": cfg, "patch_bcs": patches, "t_init": np.full(mesh.num_cells, 300.5, dtype=np.float64)}

    return [
        ("cavity_4x4_re100", cavity),
        ("duct_4x4_channel", lambda: duct(32, 12, 4, None, True)),
        ("high_ar_duct_4x4", lambda: duct(40, 12, 2, 25.0, False)),
        ("extreme_ar100_duct_4x4", lambda: duct(40, 12, 2, 100.0, False)),
        ("cht_5x5_heated", cht),
        ("buoyancy_5x5_pcd", lambda: buoyancy(SolverPreconditionerMode.PCD_SCHUR, SolverLinearMode.BLOCK_PCD_FGMRES)),
        ("buoyancy_5x5_cpr", lambda: buoyancy(SolverPreconditionerMode.CPR_2STAGE, SolverLinearMode.CPR_FGMRES)),
    ]


def _print_table(rows: Sequence[Dict[str, Any]], baseline: Optional[Dict[str, Any]] = None) -> None:
    print("| case | cells | elapsed_ms | iters | lin_iters | conv | res_u | res_p | res_t | max_cont_err | mass_imb | peak_rss_mb |")
    print("| --- | ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for r in rows:
        print(
            f"| {r['name']} | {r['cells']} | {r['elapsed_ms']:.2f} | {r['iterations']} | {r['linear_iters_total']} "
            f"| {'Y' if r['converged'] else 'N'} | {r['residual_u']:.2e} | {r['residual_p']:.2e} | {r['residual_t']:.2e} "
            f"| {r['max_continuity_err']:.2e} | {r['mass_imbalance']:.2e} | {r['peak_rss_mb']:.1f} |"
        )
    if baseline is None:
        return
    base_map = {c["name"]: c for c in baseline.get("cases", [])}
    print("\n| case | base_ms | curr_ms | delta_ms | speedup | delta_% | iter_delta | lin_delta | rss_delta_mb |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for r in rows:
        b = base_map.get(r["name"])
        if not b:
            continue
        b_ms, c_ms = max(float(b["elapsed_ms"]), 1e-9), float(r["elapsed_ms"])
        print(
            f"| {r['name']} | {b_ms:.2f} | {c_ms:.2f} | {c_ms - b_ms:+.2f} | {b_ms / max(c_ms, 1e-9):.2f}x "
            f"| {(c_ms - b_ms) / b_ms * 100.0:+.1f}% | {r['iterations'] - b['iterations']:+d} "
            f"| {r['linear_iters_total'] - b['linear_iters_total']:+d} | {r['peak_rss_mb'] - b['peak_rss_mb']:+.1f} |"
        )


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Benchmark native coupled 4x4/5x5 FVM solver.")
    parser.add_argument("--threads", type=int, default=8, help="OMP_NUM_THREADS (default: 8)")
    parser.add_argument("--json-out", type=Path, default=None, help="Write JSON results to path")
    parser.add_argument("--compare", type=Path, default=None, help="Baseline JSON to compare against")
    args = parser.parse_args(argv)

    os.environ["OMP_NUM_THREADS"] = str(max(1, args.threads))
    tracemalloc.start()
    _ensure_native_dlls()

    from backend.solver.native_driver import NativeFVMSolver

    t_total0 = time.perf_counter()
    rows: List[Dict[str, Any]] = []
    row_keys = ("name", "cells", "elapsed_ms", "iterations", "linear_iters_total", "converged", "residual_u", "residual_p", "residual_t", "max_continuity_err", "mass_imbalance", "peak_rss_mb")
    for name, builder in _build_cases():
        spec = builder()
        mesh, extra_ar = spec.pop("mesh"), spec.pop("aspect_ratio", None)
        res = NativeFVMSolver.solve_flow(mesh, **spec)
        row: Dict[str, Any] = {
            "name": name, "cells": int(mesh.num_cells), "elapsed_ms": float(res.elapsed_ms),
            "iterations": int(res.iterations), "linear_iters_total": int(res.linear_iters_total),
            "converged": bool(res.converged), "residual_u": float(res.residual_u),
            "residual_p": float(res.residual_p), "residual_t": float(res.residual_t),
            "max_continuity_err": float(res.max_continuity_err), "mass_imbalance": float(res.mass_imbalance),
            "peak_rss_mb": round(_get_peak_rss_mb(), 2),
        }
        _ = row_keys
        if extra_ar is not None:
            row["aspect_ratio"] = extra_ar
        rows.append(row)

    total_ms = (time.perf_counter() - t_total0) * 1000.0
    baseline = json.loads(args.compare.read_text(encoding="utf-8")) if args.compare else None
    _print_table(rows, baseline=baseline)
    print(f"\nTotal wall: {total_ms:.1f} ms | OMP_NUM_THREADS={os.environ['OMP_NUM_THREADS']} | Peak RSS: {_get_peak_rss_mb():.1f} MB")

    payload = {"threads": int(os.environ["OMP_NUM_THREADS"]), "total_elapsed_ms": round(total_ms, 2), "cases": rows}
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
