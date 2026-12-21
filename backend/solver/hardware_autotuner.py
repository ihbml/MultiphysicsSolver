"""Cross-Platform Hardware Auto-Tuner & `hardware_profile.json` Generator."""

from __future__ import annotations

import ctypes
from dataclasses import asdict, dataclass, field
import json
import logging
import os
from pathlib import Path
import platform
import shutil
import subprocess
import time
from typing import Any, Dict, List, Optional, Tuple

from backend.solver.insitu_postproc import get_cuda_info

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class ResourceLimits:
    """Resolved CPU thread and host RAM limits honoring CFD_MAX_THREADS / CFD_MAX_RAM_MB."""

    logical_cpus: int
    max_threads: int
    max_ram_mb: Optional[float]
    max_cells_ram: int
    cfd_max_threads_env: Optional[int] = None
    omp_num_threads_env: Optional[int] = None


@dataclass
class GpuDeviceProfile:
    name: str
    compute_capability: str
    vram_mib: int
    driver_version: str = ""
    cuda_compiled: bool = False
    fp64_throttled: bool = False
    has_native_fp64_atomic: bool = True
    max_cells_vram: int = 0
    max_cells_by_mode: Dict[str, int] = field(default_factory=dict)
    recommended_backend: str = "cpu_openmp"


@dataclass
class HardwareProfile:
    platform_system: str
    architecture: str
    logical_cpus: int
    physical_cores: int
    p_cores: int
    e_cores: int
    hybrid_cpu: bool
    total_ram_gib: float
    available_ram_gib: float
    recommended_omp_threads: int
    max_cells_ram: int
    recommended_backend: str
    nvcc_available: bool
    cuda_compiled: bool
    gpus: List[GpuDeviceProfile] = field(default_factory=list)
    probe_ms: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "HardwareProfile":
        gpus = [GpuDeviceProfile(**g) for g in data.get("gpus", [])]
        payload = {k: v for k, v in data.items() if k != "gpus"}
        return cls(**payload, gpus=gpus)


def estimate_max_cells_vram(
    vram_mib: int,
    *,
    coupling_mode: str = "simple",
    krylov_m: int = 32,
    fp32_matrix: bool = False,
    fp32_krylov: bool = False,
    utilization: float = 0.80,
) -> int:
    """Estimate max cell count for a given VRAM size & solver mode using BSR + Krylov workspace formula.

    Formula: bytes_per_cell = 7 * B^2 * s_A + B * s_V * (2*m + 4) for assembled coupled FGMRES,
    or matrix-free B * s_V * (2*m + 4) for JFNK, or 650 B/cell for segregated SIMPLE/PISO.
    """
    usable_bytes = max(0.0, float(int(vram_mib)) * 1024.0 * 1024.0 * float(utilization))
    mode = str(coupling_mode).strip().lower()
    m = max(4, int(krylov_m))
    s_a = 4 if fp32_matrix else 8
    s_v = 4 if fp32_krylov else 8

    if mode in ("simple", "piso", "pimple", "segregated"):
        bytes_per_cell = 650.0
    elif mode in ("jfnk", "jfnk_coupled"):
        b = 4
        bytes_per_cell = float(b * s_v * (2 * m + 4) + 128)
    elif mode in ("coupled_5x5", "5x5"):
        b = 5
        bytes_per_cell = float(7 * b * b * s_a + b * s_v * (2 * m + 4))
    else:
        # Default coupled_4x4 (FGMRES or GMRES-IR when fp32_krylov=True without Z basis)
        b = 4
        k_vecs = (m + 4) if fp32_krylov else (2 * m + 4)
        bytes_per_cell = float(7 * b * b * s_a + b * s_v * k_vecs)

    return int(usable_bytes // max(bytes_per_cell, 1.0))


def classify_gpu_policy(
    compute_cap: str,
    vram_mib: int,
    cuda_compiled: bool,
    *,
    name: str = "GPU",
    driver_version: str = "",
) -> GpuDeviceProfile:
    """Apply architecture-specific precision/atomic rules (e.g. Pascal sm_61 vs Ampere sm_80)."""
    major, minor = 0, 0
    parts = str(compute_cap).strip().split(".")
    if len(parts) >= 2 and parts[0].isdigit() and parts[1].isdigit():
        major, minor = int(parts[0]), int(parts[1])

    # Consumer/workstation Pascal (sm_61), Turing (sm_75), Ampere/Ada desktop (sm_86/89) throttle FP64.
    fp64_throttled = (
        (major == 6 and minor >= 1)
        or (major == 7 and minor == 5)
        or (major >= 8 and minor >= 6)
    )
    # Hardware atomicAdd(double*) exists starting at Compute Capability 6.0 (including Pascal sm_61 at 1/32 FP64 rate).
    has_native_fp64_atomic = major >= 6
    max_cells_by_mode = {
        "simple": estimate_max_cells_vram(vram_mib, coupling_mode="simple"),
        "coupled_4x4_fgmres": estimate_max_cells_vram(vram_mib, coupling_mode="coupled_4x4", krylov_m=30, fp32_matrix=False, fp32_krylov=False),
        "coupled_4x4_gmres_ir": estimate_max_cells_vram(vram_mib, coupling_mode="coupled_4x4", krylov_m=30, fp32_matrix=True, fp32_krylov=True),
        "coupled_5x5_fgmres": estimate_max_cells_vram(vram_mib, coupling_mode="coupled_5x5", krylov_m=30, fp32_matrix=False, fp32_krylov=False),
        "jfnk": estimate_max_cells_vram(vram_mib, coupling_mode="jfnk", krylov_m=30, fp32_krylov=True),
    }
    max_cells_vram = max_cells_by_mode["simple"]

    if not cuda_compiled:
        rec = "cpu_openmp"
    elif fp64_throttled:
        rec = "cuda_fp32_amg"
    else:
        rec = "cuda_fp64"

    return GpuDeviceProfile(
        name=name,
        compute_capability=f"{major}.{minor}",
        vram_mib=int(vram_mib),
        driver_version=driver_version,
        cuda_compiled=bool(cuda_compiled),
        fp64_throttled=fp64_throttled,
        has_native_fp64_atomic=has_native_fp64_atomic,
        max_cells_vram=max_cells_vram,
        max_cells_by_mode=max_cells_by_mode,
        recommended_backend=rec,
    )


def _probe_cpu_topology_windows() -> Tuple[int, int, int, int, bool]:
    logical = max(1, os.cpu_count() or 1)
    try:
        kernel32 = ctypes.windll.kernel32
        buf_len = ctypes.c_uint32(0)
        kernel32.GetLogicalProcessorInformationEx(0, None, ctypes.byref(buf_len))
        if buf_len.value == 0:
            raise OSError("GetLogicalProcessorInformationEx returned size 0")
        raw = (ctypes.c_ubyte * buf_len.value)()
        ok = kernel32.GetLogicalProcessorInformationEx(0, raw, ctypes.byref(buf_len))
        if not ok:
            raise OSError("GetLogicalProcessorInformationEx failed")
        buf = bytes(raw[: buf_len.value])
        offset = 0
        eff_classes: List[int] = []
        while offset + 8 <= len(buf):
            rel = int.from_bytes(buf[offset : offset + 4], "little")
            size = int.from_bytes(buf[offset + 4 : offset + 8], "little")
            if size < 12 or offset + size > len(buf):
                break
            if rel == 0 and offset + 10 <= len(buf):
                eff_classes.append(buf[offset + 9])
            offset += size
        if eff_classes:
            phys = len(eff_classes)
            unique = set(eff_classes)
            if len(unique) > 1:
                mx = max(unique)
                p_cores = sum(1 for e in eff_classes if e == mx)
                e_cores = phys - p_cores
                return logical, phys, p_cores, e_cores, True
            return logical, phys, phys, 0, False
    except Exception:
        pass
    phys_est = max(1, logical // 2) if logical >= 4 else logical
    return logical, phys_est, phys_est, 0, False


def _probe_cpu_topology_posix() -> Tuple[int, int, int, int, bool]:
    logical = max(1, os.cpu_count() or 1)
    p_path = Path("/sys/devices/cpu_core/cpus")
    e_path = Path("/sys/devices/cpu_atom/cpus")
    if p_path.is_file() and e_path.is_file():
        def _count_list(txt: str) -> int:
            cnt = 0
            for part in txt.strip().split(","):
                if not part:
                    continue
                if "-" in part:
                    a, b = part.split("-", 1)
                    cnt += int(b) - int(a) + 1
                else:
                    cnt += 1
            return cnt

        p_cnt = _count_list(p_path.read_text(encoding="utf-8"))
        e_cnt = _count_list(e_path.read_text(encoding="utf-8"))
        phys = max(1, (p_cnt + e_cnt) // 2 if p_cnt > 0 else logical)
        return logical, phys, max(1, p_cnt), e_cnt, e_cnt > 0
    return logical, logical, logical, 0, False


def _probe_ram_gib() -> Tuple[float, float]:
    if platform.system() == "Windows":
        try:
            class _MemStat(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_uint32),
                    ("dwMemoryLoad", ctypes.c_uint32),
                    ("ullTotalPhys", ctypes.c_uint64),
                    ("ullAvailPhys", ctypes.c_uint64),
                    ("ullTotalPageFile", ctypes.c_uint64),
                    ("ullAvailPageFile", ctypes.c_uint64),
                    ("ullTotalVirtual", ctypes.c_uint64),
                    ("ullAvailVirtual", ctypes.c_uint64),
                    ("ullAvailExtendedVirtual", ctypes.c_uint64),
                ]

            ms = _MemStat()
            ms.dwLength = ctypes.sizeof(_MemStat)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(ms)):
                gi = float(1024 ** 3)
                return round(ms.ullTotalPhys / gi, 2), round(ms.ullAvailPhys / gi, 2)
        except Exception:
            pass
    meminfo = Path("/proc/meminfo")
    if meminfo.is_file():
        vals: Dict[str, int] = {}
        for line in meminfo.read_text(encoding="utf-8", errors="ignore").splitlines():
            parts = line.split()
            if len(parts) >= 2 and parts[1].isdigit():
                vals[parts[0].rstrip(":")] = int(parts[1])
        tot = vals.get("MemTotal", 0) / (1024.0 ** 2)
        avail = vals.get("MemAvailable", vals.get("MemFree", 0)) / (1024.0 ** 2)
        if tot > 0:
            return round(tot, 2), round(avail, 2)
    return 16.0, 8.0


def _probe_nvidia_smi() -> List[Tuple[str, str, int, str]]:
    smi = shutil.which("nvidia-smi")
    if not smi:
        return []
    try:
        res = subprocess.run(
            [
                smi,
                "--query-gpu=name,compute_cap,memory.total,driver_version",
                "--format=csv,noheader,nounits",
            ],
            text=True,
            capture_output=True,
            timeout=3.0,
        )
        if res.returncode != 0:
            return []
        rows: List[Tuple[str, str, int, str]] = []
        for line in res.stdout.strip().splitlines():
            cols = [c.strip() for c in line.split(",")]
            if len(cols) >= 4:
                vram = int(float(cols[2])) if cols[2].replace(".", "", 1).isdigit() else 0
                rows.append((cols[0], cols[1], vram, cols[3]))
        return rows
    except Exception:
        return []


def probe_hardware() -> HardwareProfile:
    """Probe CPU topology, RAM, and GPU/CUDA capabilities into a structured HardwareProfile."""
    t0 = time.perf_counter()
    sys_name = platform.system()
    if sys_name == "Windows":
        logical, phys, p_cores, e_cores, hybrid = _probe_cpu_topology_windows()
    else:
        logical, phys, p_cores, e_cores, hybrid = _probe_cpu_topology_posix()

    tot_ram, avail_ram = _probe_ram_gib()
    rec_threads = max(1, min(logical, p_cores if hybrid else phys))
    cfd_max_t = _parse_env_positive_int("CFD_MAX_THREADS")
    omp_env_t = _parse_env_omp_threads("OMP_NUM_THREADS")
    if cfd_max_t is not None:
        rec_threads = min(rec_threads, max(1, min(cfd_max_t, logical)))
    if omp_env_t is not None:
        rec_threads = min(rec_threads, max(1, min(omp_env_t, logical)))

    eff_ram_gib = max(1.0, avail_ram)
    cfd_max_ram_mb = _parse_env_positive_float("CFD_MAX_RAM_MB")
    if cfd_max_ram_mb is not None:
        eff_ram_gib = min(eff_ram_gib, max(1.0 / 1024.0, cfd_max_ram_mb / 1024.0))
    max_cells_ram = int((eff_ram_gib * (1024 ** 3) * 0.70) // 1200)

    nvcc_avail = shutil.which("nvcc") is not None
    cuda_info = get_cuda_info()
    cuda_compiled = bool(cuda_info.get("compiled", False))

    gpus: List[GpuDeviceProfile] = []
    smi_rows = _probe_nvidia_smi()
    if cuda_info.get("available") and cuda_info.get("devices"):
        for idx, dev in enumerate(cuda_info["devices"]):
            drv = smi_rows[idx][3] if idx < len(smi_rows) else ""
            vram_mib = int(dev.get("vram_bytes", 0)) // (1024 * 1024)
            gpus.append(
                classify_gpu_policy(
                    dev.get("compute_capability", "0.0"),
                    vram_mib,
                    cuda_compiled,
                    name=dev.get("name", "CUDA GPU"),
                    driver_version=drv,
                )
            )
    else:
        for name, cc, vram_mib, drv in smi_rows:
            gpus.append(
                classify_gpu_policy(
                    cc, vram_mib, cuda_compiled, name=name, driver_version=drv
                )
            )

    rec_backend = gpus[0].recommended_backend if (gpus and cuda_compiled) else "cpu_openmp"
    dt_ms = round((time.perf_counter() - t0) * 1000.0, 2)
    return HardwareProfile(
        platform_system=sys_name,
        architecture=platform.machine() or "unknown",
        logical_cpus=logical,
        physical_cores=phys,
        p_cores=p_cores,
        e_cores=e_cores,
        hybrid_cpu=hybrid,
        total_ram_gib=tot_ram,
        available_ram_gib=avail_ram,
        recommended_omp_threads=rec_threads,
        max_cells_ram=max_cells_ram,
        recommended_backend=rec_backend,
        nvcc_available=nvcc_avail,
        cuda_compiled=cuda_compiled,
        gpus=gpus,
        probe_ms=dt_ms,
    )


def save_hardware_profile(path: Path | str, profile: Optional[HardwareProfile] = None) -> HardwareProfile:
    prof = profile or probe_hardware()
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(prof.to_dict(), indent=2), encoding="utf-8")
    return prof


def load_hardware_profile(path: Path | str) -> HardwareProfile:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    return HardwareProfile.from_dict(data)


def _parse_env_positive_int(name: str) -> Optional[int]:
    raw = os.environ.get(name, "").strip()
    if not raw:
        return None
    try:
        val = int(raw)
    except ValueError:
        logger.warning("Ignoring invalid integer %s=%r", name, raw)
        return None
    return max(1, val)


def _parse_env_omp_threads(name: str) -> Optional[int]:
    raw = os.environ.get(name, "").strip()
    if not raw:
        return None
    first = raw.split(",", 1)[0].strip()
    try:
        val = int(first)
    except ValueError:
        logger.warning("Ignoring invalid OpenMP thread count %s=%r", name, raw)
        return None
    return max(1, val)


def _parse_env_positive_float(name: str) -> Optional[float]:
    raw = os.environ.get(name, "").strip()
    if not raw:
        return None
    try:
        val = float(raw)
    except ValueError:
        logger.warning("Ignoring invalid float %s=%r", name, raw)
        return None
    if val <= 0.0:
        logger.warning("Ignoring non-positive %s=%r", name, raw)
        return None
    return val


def get_process_rss_mb() -> float:
    """Return current process resident working set in MiB (cross-platform, zero external deps)."""
    if platform.system() == "Windows":
        try:
            class _PMC(ctypes.Structure):
                _fields_ = [
                    ("cb", ctypes.c_uint32),
                    ("PageFaultCount", ctypes.c_uint32),
                    ("PeakWorkingSetSize", ctypes.c_size_t),
                    ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t),
                    ("PeakPagefileUsage", ctypes.c_size_t),
                ]

            k32 = ctypes.windll.kernel32
            k32.GetCurrentProcess.restype = ctypes.c_void_p
            psapi = ctypes.windll.psapi
            psapi.GetProcessMemoryInfo.argtypes = [
                ctypes.c_void_p,
                ctypes.POINTER(_PMC),
                ctypes.c_uint32,
            ]
            psapi.GetProcessMemoryInfo.restype = ctypes.c_int
            pmc = _PMC()
            pmc.cb = ctypes.sizeof(_PMC)
            if psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb):
                return float(pmc.WorkingSetSize) / (1024.0 * 1024.0)
        except Exception:
            return 0.0
    status_path = Path("/proc/self/status")
    if status_path.is_file():
        try:
            for line in status_path.read_text(encoding="utf-8", errors="ignore").splitlines():
                if line.startswith("VmRSS:"):
                    parts = line.split()
                    if len(parts) >= 2 and parts[1].isdigit():
                        return float(int(parts[1])) / 1024.0
        except Exception:
            pass
    try:
        import resource
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return float(rss) / (1024.0 * 1024.0 if platform.system() == "Darwin" else 1024.0)
    except Exception:
        return 0.0


def resolve_resource_limits(profile: Optional[HardwareProfile] = None) -> ResourceLimits:
    """Resolve effective core/RAM budgets from environment guards and host hardware.

    Honors:
    - CFD_MAX_THREADS: hard upper bound on worker/OpenMP/BLAS threads (clamped to [1, logical_cpus]).
    - OMP_NUM_THREADS: respected and never exceeded; clamped down if > CFD_MAX_THREADS or logical_cpus.
    - CFD_MAX_RAM_MB: hard process RSS cap in MiB (clamped to host total RAM when larger).
    """
    logical = max(1, profile.logical_cpus if profile is not None else (os.cpu_count() or 1))
    base_threads = (
        max(1, min(logical, profile.recommended_omp_threads))
        if profile is not None
        else max(1, min(logical, logical // 2 if logical >= 4 else logical))
    )
    cfd_max_t = _parse_env_positive_int("CFD_MAX_THREADS")
    omp_env_t = _parse_env_omp_threads("OMP_NUM_THREADS")

    candidates = [logical]
    if cfd_max_t is not None:
        candidates.append(max(1, min(cfd_max_t, logical)))
    if omp_env_t is not None:
        candidates.append(max(1, min(omp_env_t, logical)))
    if cfd_max_t is None and omp_env_t is None:
        candidates.append(base_threads)
    max_threads = max(1, min(candidates))

    tot_ram_gib, avail_ram_gib = (
        (profile.total_ram_gib, profile.available_ram_gib)
        if profile is not None
        else _probe_ram_gib()
    )
    cfd_max_ram_mb = _parse_env_positive_float("CFD_MAX_RAM_MB")
    max_ram_mb: Optional[float] = None
    eff_ram_mb = max(1.0, avail_ram_gib * 1024.0)
    if cfd_max_ram_mb is not None:
        host_total_mb = max(1.0, tot_ram_gib * 1024.0)
        max_ram_mb = min(cfd_max_ram_mb, host_total_mb)
        eff_ram_mb = min(eff_ram_mb, max_ram_mb)

    max_cells_ram = int((eff_ram_mb * 1024.0 * 1024.0 * 0.70) // 1200.0)
    return ResourceLimits(
        logical_cpus=logical,
        max_threads=max_threads,
        max_ram_mb=max_ram_mb,
        max_cells_ram=max(1, max_cells_ram),
        cfd_max_threads_env=cfd_max_t,
        omp_num_threads_env=omp_env_t,
    )


def apply_resource_guards(profile: Optional[HardwareProfile] = None) -> ResourceLimits:
    """Clamp OpenMP and BLAS thread env vars strictly within CFD_MAX_THREADS / OMP_NUM_THREADS."""
    limits = resolve_resource_limits(profile)
    cap_str = str(limits.max_threads)
    os.environ["OMP_NUM_THREADS"] = cap_str
    for var in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        cur = _parse_env_positive_int(var)
        if cur is None or cur > limits.max_threads:
            os.environ[var] = cap_str
    os.environ.setdefault("OMP_PROC_BIND", "close")
    os.environ.setdefault("OMP_PLACES", "cores")
    return limits


def check_ram_budget(estimated_extra_mb: float = 0.0, *, context: str = "") -> float:
    """Check current RSS + estimated allocation against CFD_MAX_RAM_MB; raise MemoryError if exceeded."""
    limits = resolve_resource_limits()
    rss_mb = get_process_rss_mb()
    if limits.max_ram_mb is not None and rss_mb > 0.0:
        projected = rss_mb + max(0.0, float(estimated_extra_mb))
        if projected > limits.max_ram_mb:
            label = f" ({context})" if context else ""
            raise MemoryError(
                f"RAM resource guard exceeded{label}: rss={rss_mb:.1f} MB + "
                f"est={max(0.0, float(estimated_extra_mb)):.1f} MB > "
                f"CFD_MAX_RAM_MB={limits.max_ram_mb:.1f} MB"
            )
    return rss_mb


def apply_recommended_env(profile: HardwareProfile) -> None:
    apply_resource_guards(profile)
