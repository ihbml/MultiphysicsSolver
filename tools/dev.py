"""Unified Developer & Agent CLI Entrypoint (Blueprint §3.3.3).

Commands:
  python tools/dev.py build            # Build C++20 DLL via CMake + check C-ABI layout
  python tools/dev.py verify           # Build + run fast L0 ABI & FVM invariant gates (< 60s)
  python tools/dev.py verify --full    # Build + L0 + reproducible E2E mesher suite
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

REPO_ROOT = Path(__file__).resolve().parents[1]
NATIVE_SRC = REPO_ROOT / "backend" / "meshing" / "native"
NATIVE_BUILD = NATIVE_SRC / "build"
SOLVER_NATIVE_SRC = REPO_ROOT / "backend" / "solver" / "native"
SOLVER_NATIVE_BUILD = SOLVER_NATIVE_SRC / "build"

TIER_BUDGETS: dict[str, dict[str, float | int]] = {
    "L0": {"timeout_s": 60.0, "max_octree_nodes": 4_000_000, "ram_limit_gb": 2.0},
    "L1": {"timeout_s": 300.0, "max_octree_nodes": 4_000_000, "ram_limit_gb": 4.0},
    "L2": {"timeout_s": 600.0, "max_octree_nodes": 12_000_000, "ram_limit_gb": 16.0},
}


def _find_cmake() -> str:
    found = shutil.which("cmake")
    if found and "\\2022\\" not in found:
        return found

    vswhere_paths = [
        Path(r"C:\Program Files (x86)\Microsoft Visual Studio\Installer\vswhere.exe"),
        Path(r"C:\Program Files\Microsoft Visual Studio\Installer\vswhere.exe"),
    ]
    for vswhere in vswhere_paths:
        if vswhere.is_file():
            res = subprocess.run(
                [str(vswhere), "-latest", "-products", "*", "-property", "installationPath"],
                text=True,
                capture_output=True,
            )
            if res.returncode == 0:
                install_dir = res.stdout.strip().splitlines()[0].strip() if res.stdout.strip() else ""
                if install_dir:
                    cand = (
                        Path(install_dir)
                        / "Common7"
                        / "IDE"
                        / "CommonExtensions"
                        / "Microsoft"
                        / "CMake"
                        / "CMake"
                        / "bin"
                        / "cmake.exe"
                    )
                    if cand.is_file():
                        return str(cand)

    vs_candidates = [
        r"C:\Program Files\Microsoft Visual Studio\18\Community\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe",
        r"C:\Program Files\Microsoft Visual Studio\18\Professional\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe",
        r"C:\Program Files\Microsoft Visual Studio\18\Enterprise\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe",
        r"C:\Program Files\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe",
        r"C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe",
        r"C:\Program Files\Microsoft Visual Studio\2022\Professional\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe",
        r"C:\Program Files\Microsoft Visual Studio\2022\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe",
    ]
    for cand in vs_candidates:
        if Path(cand).is_file():
            return cand
    return found or "cmake"


def _is_cache_stale(bld_dir: Path, cmake_bin: str) -> bool:
    cache_file = bld_dir / "CMakeCache.txt"
    if not cache_file.is_file():
        return False
    text = cache_file.read_text(encoding="utf-8", errors="ignore")
    if "\\18\\" in cmake_bin and "Visual Studio 17 2022" in text:
        return True
    for line in text.splitlines():
        if line.startswith("CMAKE_COMMAND:INTERNAL="):
            cached_cmd = line.split("=", 1)[1].strip()
            if cached_cmd and not Path(cached_cmd).is_file():
                return True
            if "\\18\\" in cmake_bin and "\\2022\\" in cached_cmd:
                return True
    return False


def _run(cmd: list[str], env: dict[str, str] | None = None) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        cmd,
        cwd=str(REPO_ROOT),
        env=env,
        text=True,
        capture_output=True,
    )


def _find_cuda_toolkits() -> list[Path]:
    """Return installed `nvcc` binaries sorted newest-first."""
    cands: list[Path] = []
    seen: set[str] = set()

    def _add(p: Path) -> None:
        if p.is_file():
            key = str(p.resolve()).lower()
            if key not in seen:
                seen.add(key)
                cands.append(p.resolve())

    which_nvcc = shutil.which("nvcc")
    if which_nvcc:
        _add(Path(which_nvcc))

    cuda_env = os.environ.get("CUDA_PATH")
    if cuda_env:
        _add(Path(cuda_env) / "bin" / ("nvcc.exe" if sys.platform.startswith("win") else "nvcc"))

    win_root = Path(r"C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA")
    if win_root.is_dir():
        for sub in sorted(win_root.glob("v*"), reverse=True):
            _add(sub / "bin" / "nvcc.exe")

    for posix_c in ("/usr/local/cuda/bin/nvcc",):
        _add(Path(posix_c))

    def _ver_key(p: Path) -> tuple[int, ...]:
        parent = p.parent.parent.name.lstrip("v")
        parts = [int(x) for x in parent.split(".") if x.isdigit()]
        return tuple(parts) if parts else (0,)

    cands.sort(key=_ver_key, reverse=True)
    return cands


def _detect_compatible_cuda(cuda_mode: str) -> tuple[bool, str, str | None]:
    if cuda_mode == "off":
        return False, "cuda=OFF (requested)", None

    toolkits = _find_cuda_toolkits()
    if not toolkits:
        return (cuda_mode == "on"), "nvcc not found", None

    smi_bin = shutil.which("nvidia-smi")
    needed: list[str] = []
    caps: list[str] = []
    if smi_bin:
        cap_res = _run([smi_bin, "--query-gpu=compute_cap", "--format=csv,noheader"])
        if cap_res.returncode == 0 and cap_res.stdout.strip():
            caps = [ln.strip() for ln in cap_res.stdout.splitlines() if ln.strip()]
            needed = [f"compute_{c.replace('.', '')}" for c in caps]

    for nvcc_path in toolkits:
        arch_res = _run([str(nvcc_path), "--list-gpu-arch"])
        supported = set(arch_res.stdout.splitlines()) if arch_res.returncode == 0 else set()
        if not needed or not supported or any(n in supported for n in needed):
            ver_tag = nvcc_path.parent.parent.name
            return True, f"cuda=ON ({ver_tag})", str(nvcc_path)

    if cuda_mode == "on":
        return True, f"cuda=ON (forced {toolkits[0]})", str(toolkits[0])

    min_arch = min(
        _run([str(toolkits[0]), "--list-gpu-arch"]).stdout.splitlines() or ["unknown"],
        key=lambda a: int(a.rsplit("_", 1)[-1]) if "_" in a and a.rsplit("_", 1)[-1].isdigit() else 9999,
    )
    return (
        False,
        f"local GPU {caps[0]} not supported by installed nvcc (min arch {min_arch}); building CPU-only",
        None,
    )


def _find_vs2026_edition(cmake_bin: str) -> str | None:
    if "\\18\\" in cmake_bin:
        idx = cmake_bin.lower().find("\\18\\")
        return cmake_bin[idx + 4 :].split("\\", 1)[0]
    vs_root = Path(r"C:\Program Files\Microsoft Visual Studio\18")
    if vs_root.is_dir():
        for ed in ("Community", "Professional", "Enterprise", "BuildTools"):
            if (vs_root / ed).is_dir():
                return ed
    return None


def _find_vs2026_v143_sxs_version(cmake_bin: str) -> str | None:
    """Locate VS 2026 side-by-side MSVC 14.44 (v143 ABI) version for CUDA 12.x compatibility."""
    ed = _find_vs2026_edition(cmake_bin)
    if not ed:
        return None
    cand = Path(r"C:\Program Files\Microsoft Visual Studio\18") / ed / "VC" / "Tools" / "MSVC"
    if cand.is_dir():
        for d in sorted(cand.glob("14.44*"), reverse=True):
            if (d / "bin" / "Hostx64" / "x64" / "cl.exe").is_file():
                return d.name[:5]  # vcvars_ver expects "14.44"
    return None


def _find_ninja(cmake_bin: str) -> str | None:
    p = Path(cmake_bin)
    for idx in (2, 3):
        if len(p.parents) > idx:
            cand = p.parents[idx] / "Ninja" / "ninja.exe"
            if cand.is_file():
                return str(cand)
    return shutil.which("ninja")


def _capture_vcvars_env(cmake_bin: str, msvc_ver: str) -> dict[str, str] | None:
    ed = _find_vs2026_edition(cmake_bin)
    if not ed:
        return None
    vcvars = (
        Path(r"C:\Program Files\Microsoft Visual Studio\18")
        / ed
        / "VC"
        / "Auxiliary"
        / "Build"
        / "vcvars64.bat"
    )
    if not vcvars.is_file():
        return None
    res = subprocess.run(
        ["cmd", "/c", "call", str(vcvars), f"-vcvars_ver={msvc_ver}", "&&", "set"],
        text=True,
        capture_output=True,
    )
    if res.returncode != 0:
        return None
    env: dict[str, str] = {}
    for line in res.stdout.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            if k:
                env[k] = v
    return env


def _solver_cuda_cache_mismatch(
    bld_dir: Path, enable_cuda: bool, nvcc_path: str | None, expect_ninja: bool
) -> bool:
    cache_file = bld_dir / "CMakeCache.txt"
    if not cache_file.is_file():
        return False
    text = cache_file.read_text(encoding="utf-8", errors="ignore")
    if expect_ninja and "CMAKE_GENERATOR:INTERNAL=Ninja" not in text:
        return True
    if not expect_ninja and "CMAKE_GENERATOR:INTERNAL=Ninja" in text:
        return True
    expected_flag = "CFD_ENABLE_CUDA:BOOL=ON" if enable_cuda else "CFD_ENABLE_CUDA:BOOL=OFF"
    if ("CFD_ENABLE_CUDA:BOOL=" in text) and (expected_flag not in text):
        return True
    if enable_cuda and nvcc_path:
        norm = Path(nvcc_path).as_posix().lower()
        for line in text.splitlines():
            if line.startswith("CMAKE_CUDA_COMPILER:FILEPATH="):
                cached = line.split("=", 1)[1].strip().replace("\\", "/").lower()
                if cached and cached != norm:
                    return True
    return False


def cmd_build(clean: bool = False, cuda_mode: str = "auto") -> int:
    t0 = time.perf_counter()
    cmake_bin = _find_cmake()
    enable_cuda, cuda_reason, nvcc_path = _detect_compatible_cuda(cuda_mode)
    if cuda_mode == "auto" and not enable_cuda and "not supported" in cuda_reason:
        print(f"[CUDA AUTO] {cuda_reason}")
    elif enable_cuda:
        print(f"[CUDA AUTO] Using {nvcc_path} ({cuda_reason})")

    solver_env = os.environ.copy()
    solver_ninja_bin: str | None = None
    solver_toolset_arg: str | None = None
    if enable_cuda and nvcc_path:
        cuda_root = Path(nvcc_path).parent.parent
        ver_tag = cuda_root.name.lstrip("v")
        major_str = ver_tag.split(".")[0]
        if sys.platform.startswith("win") and major_str.isdigit() and int(major_str) < 13:
            sxs_144 = _find_vs2026_v143_sxs_version(cmake_bin)
            ninja_bin = _find_ninja(cmake_bin)
            if sxs_144 and ninja_bin:
                vc_env = _capture_vcvars_env(cmake_bin, sxs_144)
                if vc_env:
                    solver_env = vc_env
                    solver_ninja_bin = ninja_bin
        solver_env["CUDA_PATH"] = str(cuda_root)
        path_key = next((k for k in solver_env if k.lower() == "path"), "PATH")
        solver_env[path_key] = str(cuda_root / "bin") + os.pathsep + solver_env.get(path_key, "")
        if sys.platform.startswith("win") and not solver_ninja_bin:
            solver_toolset_arg = f"cuda={cuda_root.as_posix()}"

    for src_dir, bld_dir in (
        (NATIVE_SRC, NATIVE_BUILD),
        (SOLVER_NATIVE_SRC, SOLVER_NATIVE_BUILD),
    ):
        is_solver = src_dir == SOLVER_NATIVE_SRC
        use_ninja = is_solver and enable_cuda and (solver_ninja_bin is not None)
        cur_env = solver_env if is_solver else None

        stale = clean or _is_cache_stale(bld_dir, cmake_bin)
        if not stale and is_solver:
            stale = _solver_cuda_cache_mismatch(bld_dir, enable_cuda, nvcc_path, use_ninja)
        if stale and bld_dir.exists():
            shutil.rmtree(bld_dir)
        bld_dir.mkdir(parents=True, exist_ok=True)
        if not (bld_dir / "CMakeCache.txt").exists():
            if use_ninja and solver_ninja_bin and nvcc_path:
                nvcc_p = Path(nvcc_path)
                cfg_cmd = [
                    cmake_bin,
                    "-G",
                    "Ninja",
                    f"-DCMAKE_MAKE_PROGRAM={Path(solver_ninja_bin).as_posix()}",
                    "-DCMAKE_BUILD_TYPE=Release",
                    "-DCFD_ENABLE_CUDA=ON",
                    f"-DCMAKE_CUDA_COMPILER={nvcc_p.as_posix()}",
                    f"-DCUDAToolkit_ROOT={nvcc_p.parent.parent.as_posix()}",
                    "-S",
                    str(src_dir),
                    "-B",
                    str(bld_dir),
                ]
            else:
                cfg_cmd = [cmake_bin, "-S", str(src_dir), "-B", str(bld_dir)]
                if is_solver:
                    cfg_cmd.append(f"-DCFD_ENABLE_CUDA={'ON' if enable_cuda else 'OFF'}")
                    if enable_cuda and solver_toolset_arg:
                        cfg_cmd.extend(["-T", solver_toolset_arg])
                    elif enable_cuda and nvcc_path:
                        nvcc_p = Path(nvcc_path)
                        cfg_cmd.append(f"-DCMAKE_CUDA_COMPILER={nvcc_p.as_posix()}")
                        cfg_cmd.append(f"-DCUDAToolkit_ROOT={nvcc_p.parent.parent.as_posix()}")
            cfg = _run(cfg_cmd, env=cur_env)
            if cfg.returncode != 0:
                print(cfg.stdout)
                print(cfg.stderr, file=sys.stderr)
                return cfg.returncode

        bld_cmd = [cmake_bin, "--build", str(bld_dir)]
        if not use_ninja:
            bld_cmd.extend(["--config", "Release"])
        bld = _run(bld_cmd, env=cur_env)
        if bld.returncode != 0:
            print(bld.stdout)
            print(bld.stderr, file=sys.stderr)
            return bld.returncode

    abi = _run([sys.executable, str(REPO_ROOT / "tools" / "abi_gen.py"), "--check"])
    if abi.returncode != 0:
        print(abi.stdout)
        print(abi.stderr, file=sys.stderr)
        return abi.returncode

    dt = time.perf_counter() - t0
    cuda_tag = f"cuda={'ON' if enable_cuda else 'OFF'}"
    print(f"[BUILD OK] cfd_mesher_native & cfd_solver_native Release ({cuda_tag}) built & ABI verified in {dt:.1f}s")
    return 0


def cmd_verify(full: bool = False, skip_build: bool = False, include_slow: bool = False) -> int:
    if skip_build:
        abi = _run([sys.executable, str(REPO_ROOT / "tools" / "abi_gen.py"), "--check"])
        if abi.returncode != 0:
            print(abi.stdout)
            print(abi.stderr, file=sys.stderr)
            return abi.returncode
        print(abi.stdout.strip())
    else:
        rc = cmd_build()
        if rc != 0:
            return rc

    if include_slow:
        tier = "L2"
        targets = [
            "tests/test_sprint1_audit_and_invariants.py",
            "tests/test_sprint2_passes_and_snapping.py",
            "tests/test_sprint2_scale_and_hardening.py",
            "tests/test_sprint3_features_and_scale.py",
            "tests/test_option_a_hardening.py",
            "tests/test_solver_sprint25a.py",
            "tests/test_solver_sprint25b.py",
            "tests/test_solver_sprint25c.py",
            "tests/test_solver_sprint25d.py",
            "tests/test_solver_phase3a_turbulence.py",
            "tests/test_solver_phase3b_radiation_cht.py",
            "tests/e2e_mesher_suite",
        ]
        marker_expr = "not scale_5m and not wsl_checkmesh and not wsl_openfoam and not fluent_ref"
    elif full:
        tier = "L1"
        targets = [
            "tests/test_sprint1_audit_and_invariants.py",
            "tests/test_sprint2_passes_and_snapping.py",
            "tests/test_sprint2_scale_and_hardening.py",
            "tests/test_sprint3_features_and_scale.py",
            "tests/test_option_a_hardening.py",
            "tests/test_solver_sprint25a.py",
            "tests/test_solver_sprint25b.py",
            "tests/test_solver_sprint25c.py",
            "tests/test_solver_sprint25d.py",
            "tests/test_solver_phase3a_turbulence.py",
            "tests/test_solver_phase3b_radiation_cht.py",
            "tests/e2e_mesher_suite",
        ]
        marker_expr = "not slow and not scale_5m and not wsl_checkmesh and not wsl_openfoam and not fluent_ref"
    else:
        tier = "L0"
        targets = [
            "tests/test_sprint1_audit_and_invariants.py",
            "tests/test_sprint2_passes_and_snapping.py",
            "tests/test_sprint2_scale_and_hardening.py",
            "tests/test_sprint3_features_and_scale.py",
            "tests/test_option_a_hardening.py",
            "tests/test_solver_sprint25a.py",
            "tests/test_solver_sprint25b.py",
            "tests/test_solver_sprint25c.py",
            "tests/test_solver_sprint25d.py",
            "tests/test_solver_phase3a_turbulence.py",
            "tests/test_solver_phase3b_radiation_cht.py",
        ]
        marker_expr = "not scale_5m and not wsl_checkmesh and not wsl_openfoam and not fluent_ref"

    budget = TIER_BUDGETS[tier]
    timeout_s = float(budget["timeout_s"])

    env = os.environ.copy()
    env.setdefault("CFD_STRICT_NATIVE", "1")
    env.setdefault("CFD_MAX_OCTREE_NODES", str(int(budget["max_octree_nodes"])))
    env.setdefault("CFD_TEST_RAM_LIMIT_GB", str(budget["ram_limit_gb"]))
    env.setdefault("OMP_NUM_THREADS", str(min(10, os.cpu_count() or 4)))

    pytest_cmd = [
        sys.executable,
        "-m",
        "pytest",
        *targets,
        "-m",
        marker_expr,
        "-q",
        "--tb=short",
    ]
    t0 = time.perf_counter()
    res = _run(pytest_cmd, env=env)
    dt = time.perf_counter() - t0

    cache_dir = REPO_ROOT / ".cache"
    log_path = cache_dir / f"last_verify_{tier}.log"
    try:
        cache_dir.mkdir(parents=True, exist_ok=True)
        log_path.write_text(res.stdout + "\n" + res.stderr, encoding="utf-8")
    except OSError as exc:
        print(f"[WARN] Could not write {log_path}: {exc}", file=sys.stderr)

    lines = [ln for ln in res.stdout.strip().splitlines() if ln.strip()]
    if res.returncode == 0:
        if dt > timeout_s:
            print(
                f"[VERIFY BUDGET EXCEEDED] {tier} took {dt:.1f}s > {timeout_s:.1f}s limit",
                file=sys.stderr,
            )
            return 2
        summary = lines[-1] if lines else "all passed"
        print(f"[VERIFY OK] {tier} {summary} ({dt:.1f}s / {timeout_s:.0f}s budget)")
        return 0

    print(f"[VERIFY FAILED] {tier} ({dt:.1f}s) — full log: {log_path}")
    for ln in lines[-35:]:
        print(ln)
    if res.stderr.strip():
        print(res.stderr.strip()[-1000:], file=sys.stderr)
    return res.returncode


def main() -> int:
    parser = argparse.ArgumentParser(description="CFDSolver unified build & verification runner.")
    sub = parser.add_subparsers(dest="cmd", required=True)
    p_bld = sub.add_parser("build")
    p_bld.add_argument("--clean", action="store_true", help="Purge native CMake build folders before configuring")
    p_bld.add_argument(
        "--cuda",
        choices=("auto", "on", "off"),
        default="auto",
        help="Optional CUDA backend build mode (default: auto-detect nvcc)",
    )
    p_ver = sub.add_parser("verify")
    p_ver.add_argument("--full", action="store_true", help="Run L1 fast E2E suite in addition to L0")
    p_ver.add_argument(
        "--all",
        dest="include_slow",
        action="store_true",
        help="Run L2 E2E suite including @slow tests (excluding scale_5m/wsl_checkmesh/fluent_ref)",
    )
    p_ver.add_argument(
        "--skip-build",
        action="store_true",
        help="Skip CMake build step (still verifies C-ABI layout against native DLL)",
    )
    args = parser.parse_args()

    if args.cmd == "build":
        return cmd_build(clean=args.clean, cuda_mode=args.cuda)
    if args.cmd == "verify":
        return cmd_verify(full=args.full, skip_build=args.skip_build, include_slow=args.include_slow)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
