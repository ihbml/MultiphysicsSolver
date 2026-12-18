"""Idempotent fetcher for the official Microsoft ONNX Runtime C-API SDK.

Downloads and extracts ``onnxruntime-win-x64-1.20.1.zip`` (or Linux x64 on POSIX)
into ``<repo>/.cache/onnxruntime/`` (which is gitignored) so ``cfd_solver_native``
can compile against the exact official ``onnxruntime_c_api.h`` and dynamically
load ``onnxruntime.dll`` / ``libonnxruntime.so`` at runtime with zero link-time
dependency.
"""

from __future__ import annotations

import os
import platform
import shutil
import sys
import tarfile
import urllib.request
import zipfile
from pathlib import Path

ORT_VERSION = os.environ.get("CFD_ORT_VERSION", "1.20.1")


def _repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


def _download_url(version: str) -> tuple[str, str]:
    sys_name = platform.system().lower()
    if sys_name == "windows":
        fname = f"onnxruntime-win-x64-{version}.zip"
    elif sys_name == "linux":
        fname = f"onnxruntime-linux-x64-{version}.tgz"
    else:
        raise RuntimeError(f"Unsupported platform for automatic ORT fetch: {sys_name}")
    url = f"https://github.com/microsoft/onnxruntime/releases/download/v{version}/{fname}"
    return url, fname


def fetch_onnxruntime(version: str = ORT_VERSION, force: bool = False) -> Path:
    """Download and extract official ONNX Runtime C-API headers and shared library."""
    root = _repo_root()
    dest_dir = root / ".cache" / "onnxruntime"
    inc_dir = dest_dir / "include"
    lib_dir = dest_dir / "lib"

    header_dst = inc_dir / "onnxruntime_c_api.h"
    lib_name = "onnxruntime.dll" if platform.system().lower() == "windows" else "libonnxruntime.so"
    lib_dst = lib_dir / lib_name

    if not force and header_dst.is_file() and lib_dst.is_file():
        print(f"[ORT OK] Already present at {dest_dir}")
        return dest_dir

    dest_dir.mkdir(parents=True, exist_ok=True)
    inc_dir.mkdir(parents=True, exist_ok=True)
    lib_dir.mkdir(parents=True, exist_ok=True)

    url, fname = _download_url(version)
    archive_path = dest_dir / fname

    if force or not archive_path.is_file():
        print(f"[ORT] Downloading {url} ...")
        tmp_path = archive_path.with_suffix(archive_path.suffix + ".tmp")
        req = urllib.request.Request(url, headers={"User-Agent": "CFDSolver-ORT-Fetcher/1.0"})
        with urllib.request.urlopen(req, timeout=120) as resp, open(tmp_path, "wb") as out:
            shutil.copyfileobj(resp, out)
        os.replace(tmp_path, archive_path)
        print(f"[ORT] Downloaded {archive_path.stat().st_size / (1024 * 1024):.2f} MiB")

    print(f"[ORT] Extracting C-API headers and runtime library to {dest_dir} ...")
    if fname.endswith(".zip"):
        with zipfile.ZipFile(archive_path, "r") as zf:
            for member in zf.namelist():
                norm = member.replace("\\", "/")
                parts = norm.split("/")
                if len(parts) < 3 or norm.endswith("/"):
                    continue
                sub = "/".join(parts[1:])
                if sub.startswith("include/") and sub.endswith(".h"):
                    out_file = inc_dir / Path(sub).name
                    with zf.open(member, "r") as src, open(out_file, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                elif sub.startswith("lib/") and (
                    sub.endswith(".dll") or sub.endswith(".lib") or sub.endswith(".so") or ".so." in sub
                ):
                    out_file = lib_dir / Path(sub).name
                    with zf.open(member, "r") as src, open(out_file, "wb") as dst:
                        shutil.copyfileobj(src, dst)
    else:
        with tarfile.open(archive_path, "r:gz") as tf:
            for member in tf.getmembers():
                if not member.isfile():
                    continue
                parts = member.name.split("/")
                if len(parts) < 3:
                    continue
                sub = "/".join(parts[1:])
                if sub.startswith("include/") and sub.endswith(".h"):
                    out_file = inc_dir / Path(sub).name
                    src = tf.extractfile(member)
                    if src is not None:
                        with src, open(out_file, "wb") as dst:
                            shutil.copyfileobj(src, dst)
                elif sub.startswith("lib/") and (".so" in sub):
                    out_file = lib_dir / Path(sub).name
                    src = tf.extractfile(member)
                    if src is not None:
                        with src, open(out_file, "wb") as dst:
                            shutil.copyfileobj(src, dst)

    if not header_dst.is_file() or not lib_dst.is_file():
        raise RuntimeError(
            f"Extraction incomplete: header={header_dst.is_file()}, lib={lib_dst.is_file()}"
        )

    print(f"[ORT OK] Header: {header_dst}")
    print(f"[ORT OK] Runtime: {lib_dst} ({lib_dst.stat().st_size / (1024 * 1024):.2f} MiB)")
    return dest_dir


if __name__ == "__main__":
    force_flag = "--force" in sys.argv[1:]
    fetch_onnxruntime(force=force_flag)
