"""Standalone Local GTX 1070 (sm_61) / Google Colab A100 (sm_80) CUDA Verification Runner."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


def main() -> int:
    parser = argparse.ArgumentParser(description="Build & verify CFDSolver CUDA 4-quadrant parity.")
    parser.add_argument("--cells", type=int, default=4096, help="Cell count for parity benchmark")
    parser.add_argument("--skip-build", action="store_true", help="Skip building with -DCFD_ENABLE_CUDA=ON")
    args = parser.parse_args()

    from tools.dev import _detect_compatible_cuda

    enable_cuda, reason, nvcc_path = _detect_compatible_cuda("auto")
    if not nvcc_path:
        print(f"[CUDA SKIPPED] {reason}. Install CUDA Toolkit 12.x (supports sm_61 & sm_80).")
        return 0
    if not enable_cuda:
        print(f"[CUDA SKIPPED] {reason}")
        return 0

    if not args.skip_build:
        cmd = [sys.executable, str(REPO_ROOT / "tools" / "dev.py"), "build", "--clean", "--cuda", "auto"]
        res = subprocess.run(cmd, cwd=str(REPO_ROOT))
        if res.returncode != 0:
            return res.returncode

    from backend.solver.hardware_autotuner import probe_hardware
    from backend.solver.insitu_postproc import get_cuda_info, verify_cuda_parity

    info = get_cuda_info()
    print("[CUDA INFO]", json.dumps(info, indent=2))
    prof = probe_hardware()
    print("[HW PROFILE] recommended_backend =", prof.recommended_backend)

    if not info.get("compiled") or not info.get("available"):
        print("[CUDA UNAVAILABLE] Build compiled without CUDA or no CUDA device visible.")
        return 1

    max_err, cpu_ms, gpu_ms = verify_cuda_parity(args.cells)
    print(f"[CUDA PARITY 2.5C] n_cells={args.cells} max_err={max_err:.3e} cpu_ms={cpu_ms:.2f} gpu_ms={gpu_ms:.2f}")
    if max_err >= 1e-10:
        print("[CUDA FAIL] Parity error >= 1e-10", file=sys.stderr)
        return 2

    from backend.solver import ExtendedFVMSolver

    solver = ExtendedFVMSolver()
    precond_names = {1: "Q6_NEWTON", 2: "ISAI0", 3: "X_MCGS"}
    backend_names = {2: "FP32_AMG", 3: "FP64"}
    for pmode, pname in precond_names.items():
        for bmode, bname in backend_names.items():
            rep = solver.verify_gpu_precond_parity(n_cells=args.cells, precond_mode=pmode, backend_mode=bmode)
            tol = 1e-9
            print(
                f"[CUDA PARITY 2.5D] precond={pname} backend={bname} "
                f"max_err={rep['max_err']:.3e} iters={rep['iterations']} gpu_ms={rep['gpu_ms']:.2f}"
            )
            if rep["max_err"] >= tol:
                print(f"[CUDA FAIL] {pname}/{bname} max_err >= {tol}", file=sys.stderr)
                return 3

    print("[CUDA OK] Sprint 2.5C + 2.5D GPU FGMRES/Preconditioner parity verified")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
