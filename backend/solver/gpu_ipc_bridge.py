"""Python ctypes bridge for Zero-Copy GPU-IPC & Multi-Path CUDA Graphs.

Wraps the native `cfd_solver_gpu_ipc_verify` C-ABI entrypoint implemented in
`backend/solver/native/cuda/fvm_gpu_ipc_cuda.cu` and decodes the 64-byte GPU
external-memory handle into `GpuIpcHandleDescriptor` ready for `wgpu`, Vulkan,
or DX12 external-memory handoff.
"""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import Enum
import struct
import sys
from typing import Any, Dict, Optional

from backend.solver.native_driver import get_solver_dll

GPU_IPC_HANDLE_SIZE = 64
GPU_IPC_ALIGNMENT_BYTES = 256
_PLATFORM_HANDLE_MAGIC = b"CFDGIPC1"
_PLATFORM_HANDLE_FMT = "<8sIIIIQQII16s"


class GpuIpcHandleKind(str, Enum):
    """Supported GPU external-memory handle formats."""

    NONE = "NONE"
    CUDA_IPC_64B = "CUDA_IPC_64B"
    WIN32_HANDLE = "WIN32_HANDLE"
    POSIX_FD = "POSIX_FD"


_KIND_CODE_MAP: Dict[int, GpuIpcHandleKind] = {
    0: GpuIpcHandleKind.NONE,
    1: GpuIpcHandleKind.CUDA_IPC_64B,
    2: GpuIpcHandleKind.WIN32_HANDLE,
    3: GpuIpcHandleKind.POSIX_FD,
}


@dataclass(frozen=True)
class GpuIpcHandleDescriptor:
    """Descriptor for zero-copy GPU external-memory handoff (wgpu/Vulkan/DX12).

    Attributes:
        handle_kind: Platform handle category (`CUDA_IPC_64B`, `WIN32_HANDLE`,
            `POSIX_FD`, or `NONE`).
        raw_handle_bytes: Raw 64-byte opaque `cudaIpcMemHandle_t` or structured
            platform metadata payload.
        device_id: CUDA device ordinal owning the exported allocation.
        compute_capability: GPU compute capability (e.g., `6.1` for GTX 1070).
        device_ptr: 256-byte aligned device pointer address (0 if opaque IPC).
        byte_size: Aligned byte size of the exported device buffer.
        alignment_bytes: Device memory alignment in bytes (256).
        owner_pid: OS process ID that exported the handle.
        gpu_uuid: 16-byte GPU hardware UUID formatted as hex string for adapter
            matching in Vulkan/DX12/`wgpu`.
        external_memory_api: Target graphics/compute external-memory API name.
    """

    handle_kind: GpuIpcHandleKind
    raw_handle_bytes: bytes
    device_id: int = 0
    compute_capability: float = 0.0
    device_ptr: int = 0
    byte_size: int = 0
    alignment_bytes: int = GPU_IPC_ALIGNMENT_BYTES
    owner_pid: int = 0
    gpu_uuid: str = ""
    external_memory_api: str = "none"

    @property
    def is_valid(self) -> bool:
        """Returns True if a non-empty GPU-IPC handle was exported."""
        return (
            self.handle_kind != GpuIpcHandleKind.NONE
            and len(self.raw_handle_bytes) == GPU_IPC_HANDLE_SIZE
            and any(b != 0 for b in self.raw_handle_bytes)
        )

    @property
    def raw_handle_hex(self) -> str:
        """Returns lowercase hexadecimal encoding of the 64-byte handle."""
        return self.raw_handle_bytes.hex()

    @classmethod
    def from_raw_bytes(
        cls,
        raw_bytes: bytes,
        *,
        compute_capability: float = 0.0,
        byte_size: int = 0,
        device_id: int = 0,
    ) -> "GpuIpcHandleDescriptor":
        """Decodes a 64-byte native output buffer into a handle descriptor.

        Args:
            raw_bytes: Exact 64-byte buffer populated by
                `cfd_solver_gpu_ipc_verify`.
            compute_capability: Fallback compute capability reported in
                telemetry when decoding opaque `cudaIpcMemHandle_t`.
            byte_size: Fallback aligned byte size of the allocation.
            device_id: Fallback CUDA device ordinal.

        Returns:
            Populated `GpuIpcHandleDescriptor`.

        Raises:
            ValueError: If `raw_bytes` is not exactly 64 bytes.
        """
        if len(raw_bytes) != GPU_IPC_HANDLE_SIZE:
            raise ValueError(
                f"Expected {GPU_IPC_HANDLE_SIZE}-byte GPU IPC handle, "
                f"got {len(raw_bytes)} bytes"
            )

        if not any(b != 0 for b in raw_bytes):
            return cls(
                handle_kind=GpuIpcHandleKind.NONE,
                raw_handle_bytes=bytes(raw_bytes),
                device_id=device_id,
                compute_capability=compute_capability,
                byte_size=byte_size,
                external_memory_api="none",
            )

        if raw_bytes[:8] == _PLATFORM_HANDLE_MAGIC:
            (
                _magic,
                kind_code,
                dev_id,
                cc_major,
                cc_minor,
                dev_ptr,
                aligned_bytes,
                align_bytes,
                pid,
                uuid_bytes,
            ) = struct.unpack(_PLATFORM_HANDLE_FMT, raw_bytes)
            kind = _KIND_CODE_MAP.get(kind_code, GpuIpcHandleKind.NONE)
            if kind == GpuIpcHandleKind.WIN32_HANDLE:
                ext_api = "dx12_nt_handle_or_vulkan_opaque_win32"
            elif kind == GpuIpcHandleKind.POSIX_FD:
                ext_api = "vulkan_opaque_fd"
            else:
                ext_api = "cuda_ipc"
            cc = float(cc_major) + 0.1 * float(cc_minor)
            return cls(
                handle_kind=kind,
                raw_handle_bytes=bytes(raw_bytes),
                device_id=int(dev_id),
                compute_capability=cc if cc > 0.0 else float(compute_capability),
                device_ptr=int(dev_ptr),
                byte_size=int(aligned_bytes),
                alignment_bytes=int(align_bytes),
                owner_pid=int(pid),
                gpu_uuid=uuid_bytes.hex(),
                external_memory_api=ext_api,
            )

        # Native 64-byte opaque cudaIpcMemHandle_t (Linux or Windows TCC).
        return cls(
            handle_kind=GpuIpcHandleKind.CUDA_IPC_64B,
            raw_handle_bytes=bytes(raw_bytes),
            device_id=int(device_id),
            compute_capability=float(compute_capability),
            device_ptr=0,
            byte_size=int(byte_size),
            alignment_bytes=GPU_IPC_ALIGNMENT_BYTES,
            owner_pid=0,
            gpu_uuid="",
            external_memory_api="cuda_ipc",
        )

    def to_wgpu_handoff_dict(self) -> Dict[str, Any]:
        """Returns metadata payload for wgpu/Vulkan/DX12 external-memory import."""
        return {
            "protocol": "cfdgipc.v1",
            "handle_kind": self.handle_kind.value,
            "external_memory_api": self.external_memory_api,
            "platform": sys.platform,
            "device_id": self.device_id,
            "compute_capability": self.compute_capability,
            "gpu_uuid": self.gpu_uuid,
            "device_ptr": self.device_ptr,
            "byte_size": self.byte_size,
            "alignment_bytes": self.alignment_bytes,
            "owner_pid": self.owner_pid,
            "raw_handle_hex": self.raw_handle_hex,
            "is_valid": self.is_valid,
        }

    def to_dict(self) -> Dict[str, Any]:
        """Serializes descriptor fields into a JSON-safe dictionary."""
        return self.to_wgpu_handoff_dict()


@dataclass(frozen=True)
class GpuIpcVerifyResult:
    """Quantitative telemetry from `verify_gpu_ipc_multipath`."""

    status: int
    ipc_handle_exported: float
    ipc_roundtrip_max_err: float
    single_stream_ms: float
    multipath_graph_ms: float
    graph_speedup_ratio: float
    bytes_transferred: int
    gpu_compute_cap: float
    cuda_graph_nodes: int
    n_elements: int
    n_chunks: int
    handle: GpuIpcHandleDescriptor

    def to_dict(self) -> Dict[str, Any]:
        """Serializes verification telemetry and handle descriptor."""
        return {
            "status": self.status,
            "ipc_handle_exported": self.ipc_handle_exported,
            "ipc_roundtrip_max_err": self.ipc_roundtrip_max_err,
            "single_stream_ms": self.single_stream_ms,
            "multipath_graph_ms": self.multipath_graph_ms,
            "graph_speedup_ratio": self.graph_speedup_ratio,
            "bytes_transferred": self.bytes_transferred,
            "gpu_compute_cap": self.gpu_compute_cap,
            "cuda_graph_nodes": self.cuda_graph_nodes,
            "n_elements": self.n_elements,
            "n_chunks": self.n_chunks,
            "handle": self.handle.to_dict(),
        }


def _configure_gpu_ipc_symbol(dll: ctypes.CDLL) -> Any:
    """Configures ctypes signature for `cfd_solver_gpu_ipc_verify`."""
    if not hasattr(dll, "cfd_solver_gpu_ipc_verify"):
        raise RuntimeError(
            "Native solver library does not export `cfd_solver_gpu_ipc_verify`. "
            "Rebuild with tools/dev.py build."
        )
    fn = dll.cfd_solver_gpu_ipc_verify
    fn.argtypes = [
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double),
    ]
    fn.restype = ctypes.c_int32
    return fn


def verify_gpu_ipc_multipath(
    n_elements: int = 262144,
    n_chunks: int = 4,
    dll: Optional[ctypes.CDLL] = None,
) -> GpuIpcVerifyResult:
    """Runs native GPU-IPC export and Multi-Path CUDA Graph verification.

    Args:
        n_elements: Number of float64 elements in the verification payload.
        n_chunks: Number of chunks split across concurrent CUDA streams.
        dll: Optional pre-loaded `cfd_solver_native` ctypes library handle.

    Returns:
        `GpuIpcVerifyResult` containing timing, speedup, roundtrip error,
        graph node count, and decoded `GpuIpcHandleDescriptor`.

    Raises:
        ValueError: If `n_elements <= 0` or `n_chunks <= 0`.
        RuntimeError: If the native symbol is unavailable or returns an error.
    """
    if n_elements <= 0:
        raise ValueError(f"n_elements must be positive, got {n_elements}")
    if n_chunks <= 0:
        raise ValueError(f"n_chunks must be positive, got {n_chunks}")

    solver_dll = dll if dll is not None else get_solver_dll()
    if solver_dll is None:
        raise RuntimeError(
            "Native cfd_solver_native library could not be loaded."
        )

    fn = _configure_gpu_ipc_symbol(solver_dll)
    handle_buf = (ctypes.c_uint8 * GPU_IPC_HANDLE_SIZE)()
    telemetry = (ctypes.c_double * 8)()

    status = int(fn(int(n_elements), int(n_chunks), handle_buf, telemetry))
    raw_bytes = bytes(handle_buf)
    aligned_bytes = (
        ((int(n_elements) * 8) + (GPU_IPC_ALIGNMENT_BYTES - 1))
        & ~(GPU_IPC_ALIGNMENT_BYTES - 1)
    )
    handle_desc = GpuIpcHandleDescriptor.from_raw_bytes(
        raw_bytes,
        compute_capability=float(telemetry[6]),
        byte_size=aligned_bytes,
        device_id=0,
    )

    if status != 0:
        raise RuntimeError(
            f"cfd_solver_gpu_ipc_verify failed with status={status} "
            f"(ipc_handle_exported={telemetry[0]}, cc={telemetry[6]})"
        )

    return GpuIpcVerifyResult(
        status=status,
        ipc_handle_exported=float(telemetry[0]),
        ipc_roundtrip_max_err=float(telemetry[1]),
        single_stream_ms=float(telemetry[2]),
        multipath_graph_ms=float(telemetry[3]),
        graph_speedup_ratio=float(telemetry[4]),
        bytes_transferred=int(round(float(telemetry[5]))),
        gpu_compute_cap=float(telemetry[6]),
        cuda_graph_nodes=int(round(float(telemetry[7]))),
        n_elements=int(n_elements),
        n_chunks=int(n_chunks),
        handle=handle_desc,
    )


__all__ = [
    "GPU_IPC_ALIGNMENT_BYTES",
    "GPU_IPC_HANDLE_SIZE",
    "GpuIpcHandleDescriptor",
    "GpuIpcHandleKind",
    "GpuIpcVerifyResult",
    "verify_gpu_ipc_multipath",
]
