"""Python bindings for Phase 5E MPI-4.0 HPC Layer (Stufen 1-4).

Exposes native C++20/OpenMP/MPI verification and orchestration routines for:
  - Stufe 1: 2-stage persistent partitioned halo exchange (`HaloPlan`) with
    Seg0/Seg1/Seg2/Seg3 overlap and deterministic 2-stage tree reduction.
  - Stufe 2: 3-stream triple-overlap Pipelined PCG / Pipelined BiCGStab +
    Low-Sync Forward Gauss-Seidel (FGS) AMG + Coarse-Grid Rank-Agglomeration.
  - Stufe 3: CPU->GPU sparse matrix repartitioning (`UpdateMap U` + `P`) and
    dynamic topology-aware CRUX load rebalancer.
  - Stufe 4: GPU-Initiated Communication (`GiccDoorbellContract`) capability
    descriptor (gracefully disabled on single-node workstations).
"""

from __future__ import annotations

import ctypes
from dataclasses import asdict, dataclass
from enum import IntEnum
from typing import Any, Dict

import numpy as np

from backend.solver.native_driver import get_solver_dll


class GiccTransportMode(IntEnum):
    """GPU-Initiated Communication (GICC) NIC doorbell transport modes."""

    NONE = 0
    NVSHMEM_IBGDA = 1
    ROCSHMEM_GDA = 2
    SLINGSHOT_DWQ = 3


@dataclass(frozen=True)
class Halo2StageReport:
    """Telemetry from Stufe 1 2-stage partitioned halo parity verification."""

    nx: int
    ny: int
    nz: int
    n_ranks: int
    max_flux_diff_vs_1rank: float
    max_grad_diff_vs_1rank: float
    deterministic_reduce_diff: float
    seg2_faces: int
    seg3_faces: int
    halo_bytes_stage1: int
    halo_bytes_stage2: int
    elapsed_ms: float

    def to_dict(self) -> Dict[str, Any]:
        """Returns report fields as a plain dictionary."""
        return asdict(self)

    def __getitem__(self, key: str) -> Any:
        return getattr(self, key)


@dataclass(frozen=True)
class KrylovAmgReport:
    """Telemetry from Stufe 2 3-stream triple-overlap Krylov + Low-Sync AMG."""

    nx: int
    ny: int
    nz: int
    n_ranks: int
    solver_name: str
    final_rel_res: float
    iters: int
    max_sol_diff_vs_1rank: float
    coarse_agglom_triggered: bool
    fgs_sweeps: int
    overlap_lanes: int
    elapsed_ms: float
    mpi_compiled: bool

    def to_dict(self) -> Dict[str, Any]:
        """Returns report fields as a plain dictionary."""
        return asdict(self)

    def __getitem__(self, key: str) -> Any:
        return getattr(self, key)


@dataclass(frozen=True)
class RepartitionCruxReport:
    """Telemetry from Stufe 3 CPU->GPU repartitioning, CRUX, and Stufe 4 GICC."""

    n_cells: int
    n_cpu_ranks: int
    n_gpu_ranks: int
    repartition_spmv_rel_err: float
    imbalance_before: float
    imbalance_after: float
    edge_cut_before: float
    edge_cut_after: float
    gicc_supported: bool
    elapsed_ms: float
    mapped_rows: int

    def to_dict(self) -> Dict[str, Any]:
        """Returns report fields as a plain dictionary."""
        return asdict(self)

    def __getitem__(self, key: str) -> Any:
        return getattr(self, key)


@dataclass(frozen=True)
class GiccDoorbellContract:
    """Stufe 4 GICC GPU-initiated doorbell capability descriptor."""

    supported: bool
    transport: GiccTransportMode
    double_buffered_dwq: bool
    max_dwq_depth: int
    slot_bytes: int
    status_note: str

    def to_dict(self) -> Dict[str, Any]:
        """Returns capability fields as a JSON-serializable dictionary."""
        d = asdict(self)
        d["transport"] = self.transport.name
        return d

    def __getitem__(self, key: str) -> Any:
        return getattr(self, key)


def _dptr(arr: np.ndarray) -> ctypes.POINTER(ctypes.c_double):
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def _bind_mpi_hpc_symbols(dll: ctypes.CDLL) -> None:
    """Configures ctypes signatures for Phase 5E MPI-HPC C-ABI entrypoints."""
    dll.cfd_solver_mpi_verify_halo_2stage.restype = ctypes.c_int32
    dll.cfd_solver_mpi_verify_halo_2stage.argtypes = [
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
    ]

    dll.cfd_solver_mpi_verify_krylov_amg.restype = ctypes.c_int32
    dll.cfd_solver_mpi_verify_krylov_amg.argtypes = [
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
    ]

    dll.cfd_solver_mpi_verify_repartition_crux.restype = ctypes.c_int32
    dll.cfd_solver_mpi_verify_repartition_crux.argtypes = [
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
    ]


def verify_mpi_halo_2stage(
    nx: int = 8,
    ny: int = 8,
    nz: int = 8,
    n_ranks: int = 4,
) -> Halo2StageReport:
    """Runs Stufe 1 2-stage partitioned halo parity check against 1-rank baseline.

    Args:
        nx: Grid cell count along X (>= 2).
        ny: Grid cell count along Y (>= 2).
        nz: Grid cell count along Z (>= 2).
        n_ranks: Number of MPI/in-process domain ranks (>= 1).

    Returns:
        Halo2StageReport containing flux/grad parity, tree-reduction diff,
        Seg2/Seg3 counts, Stage-1/Stage-2 halo byte counts, and elapsed time.

    Raises:
        ValueError: If grid extents or rank count are invalid.
        RuntimeError: If the native C-ABI call returns a non-zero status code.
    """
    if nx < 2 or ny < 2 or nz < 2 or n_ranks < 1:
        raise ValueError(
            f"Invalid halo verification dimensions: ({nx}, {ny}, {nz}), n_ranks={n_ranks}"
        )
    dll = get_solver_dll(strict_native=True)
    _bind_mpi_hpc_symbols(dll)
    tel = np.zeros(8, dtype=np.float64)
    rc = dll.cfd_solver_mpi_verify_halo_2stage(
        int(nx), int(ny), int(nz), int(n_ranks), _dptr(tel)
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_mpi_verify_halo_2stage failed with rc={rc}")
    return Halo2StageReport(
        nx=int(nx),
        ny=int(ny),
        nz=int(nz),
        n_ranks=int(n_ranks),
        max_flux_diff_vs_1rank=float(tel[0]),
        max_grad_diff_vs_1rank=float(tel[1]),
        deterministic_reduce_diff=float(tel[2]),
        seg2_faces=int(round(tel[3])),
        seg3_faces=int(round(tel[4])),
        halo_bytes_stage1=int(round(tel[5])),
        halo_bytes_stage2=int(round(tel[6])),
        elapsed_ms=float(tel[7]),
    )


def verify_mpi_krylov_amg(
    nx: int = 8,
    ny: int = 8,
    nz: int = 8,
    n_ranks: int = 4,
    use_bicgstab: bool = False,
) -> KrylovAmgReport:
    """Runs Stufe 2 3-stream triple-overlap Krylov + Low-Sync FGS AMG check.

    Args:
        nx: Grid cell count along X (>= 2).
        ny: Grid cell count along Y (>= 2).
        nz: Grid cell count along Z (>= 2).
        n_ranks: Number of domain ranks (>= 1).
        use_bicgstab: False selects Pipe-PCG (3D SPD Poisson); True selects
            Pipe-BiCGStab (3D non-symmetric convection-diffusion).

    Returns:
        KrylovAmgReport with final relative residual, iteration count, multi-rank
        parity error vs 1-rank, coarse agglomeration flag, and FGS sweep count.

    Raises:
        ValueError: If grid extents or rank count are invalid.
        RuntimeError: If the native C-ABI call returns a non-zero status code.
    """
    if nx < 2 or ny < 2 or nz < 2 or n_ranks < 1:
        raise ValueError(
            f"Invalid Krylov-AMG dimensions: ({nx}, {ny}, {nz}), n_ranks={n_ranks}"
        )
    dll = get_solver_dll(strict_native=True)
    _bind_mpi_hpc_symbols(dll)
    tel = np.zeros(8, dtype=np.float64)
    rc = dll.cfd_solver_mpi_verify_krylov_amg(
        int(nx),
        int(ny),
        int(nz),
        int(n_ranks),
        1 if use_bicgstab else 0,
        _dptr(tel),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_mpi_verify_krylov_amg failed with rc={rc}")
    return KrylovAmgReport(
        nx=int(nx),
        ny=int(ny),
        nz=int(nz),
        n_ranks=int(n_ranks),
        solver_name="Pipe-BiCGStab" if use_bicgstab else "Pipe-PCG",
        final_rel_res=float(tel[0]),
        iters=int(round(tel[1])),
        max_sol_diff_vs_1rank=float(tel[2]),
        coarse_agglom_triggered=bool(tel[3] >= 0.5),
        fgs_sweeps=int(round(tel[4])),
        overlap_lanes=int(round(tel[5])),
        elapsed_ms=float(tel[6]),
        mpi_compiled=bool(tel[7] >= 0.5),
    )


def verify_mpi_repartition_crux(
    n_cells: int = 512,
    n_cpu_ranks: int = 8,
    n_gpu_ranks: int = 2,
) -> RepartitionCruxReport:
    """Runs Stufe 3 CPU->GPU matrix repartitioning, CRUX rebalancer & Stufe 4 GICC.

    Args:
        n_cells: Total number of cells in the 3D test graph (>= 16).
        n_cpu_ranks: Number of CPU assembly ranks (>= 1).
        n_gpu_ranks: Number of GPU solver ranks (1 <= n_gpu_ranks <= n_cpu_ranks).

    Returns:
        RepartitionCruxReport with SpMV equivalence error, CRUX before/after
        imbalance and topology-weighted edge-cut, GICC status, and mapped rows.

    Raises:
        ValueError: If cell or rank parameters violate contract preconditions.
        RuntimeError: If the native C-ABI call returns a non-zero status code.
    """
    if n_cells < 16 or n_cpu_ranks < 1 or n_gpu_ranks < 1 or n_gpu_ranks > n_cpu_ranks:
        raise ValueError(
            f"Invalid repartition/CRUX args: n_cells={n_cells}, "
            f"n_cpu_ranks={n_cpu_ranks}, n_gpu_ranks={n_gpu_ranks}"
        )
    dll = get_solver_dll(strict_native=True)
    _bind_mpi_hpc_symbols(dll)
    tel = np.zeros(8, dtype=np.float64)
    rc = dll.cfd_solver_mpi_verify_repartition_crux(
        int(n_cells), int(n_cpu_ranks), int(n_gpu_ranks), _dptr(tel)
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_mpi_verify_repartition_crux failed with rc={rc}")
    return RepartitionCruxReport(
        n_cells=int(n_cells),
        n_cpu_ranks=int(n_cpu_ranks),
        n_gpu_ranks=int(n_gpu_ranks),
        repartition_spmv_rel_err=float(tel[0]),
        imbalance_before=float(tel[1]),
        imbalance_after=float(tel[2]),
        edge_cut_before=float(tel[3]),
        edge_cut_after=float(tel[4]),
        gicc_supported=bool(tel[5] >= 0.5),
        elapsed_ms=float(tel[6]),
        mapped_rows=int(round(tel[7])),
    )


def get_gicc_doorbell_contract(
    n_cells: int = 64,
    n_cpu_ranks: int = 4,
    n_gpu_ranks: int = 1,
) -> GiccDoorbellContract:
    """Probes the native Stufe 4 GICC GPU-initiated doorbell capability contract."""
    rep = verify_mpi_repartition_crux(
        n_cells=n_cells, n_cpu_ranks=n_cpu_ranks, n_gpu_ranks=n_gpu_ranks
    )
    if rep.gicc_supported:
        return GiccDoorbellContract(
            supported=True,
            transport=GiccTransportMode.NVSHMEM_IBGDA,
            double_buffered_dwq=True,
            max_dwq_depth=32,
            slot_bytes=64,
            status_note="NVSHMEM IBGDA GPU-initiated doorbell active",
        )
    return GiccDoorbellContract(
        supported=False,
        transport=GiccTransportMode.NONE,
        double_buffered_dwq=True,
        max_dwq_depth=32,
        slot_bytes=64,
        status_note="single-node fallback (NVSHMEM/IBGDA disabled)",
    )


@dataclass(frozen=True)
class DistributedOctreeReport:
    """Telemetry from Distributed Multi-Node Morton Octree (`MPI_Exscan` + `MPI_Alltoallv`)."""

    rx: int
    ry: int
    rz: int
    max_level: int
    n_ranks: int
    global_leaves_1r: int
    global_leaves_nr: int
    morton_key_mismatches: int
    balance_violations: int
    balance_rounds: int
    global_faces_1r: int
    global_faces_nr: int
    seg2_halo_faces: int
    seg3_halo_faces: int
    imbalance_before: float
    imbalance_after: float
    max_flux_diff_vs_1rank: float
    exscan_id_contiguous: bool
    collective_bytes: int
    elapsed_ms: float
    mpi_compiled: bool

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    def __getitem__(self, key: str) -> Any:
        return getattr(self, key)


def verify_distributed_octree(
    rx: int = 4,
    ry: int = 4,
    rz: int = 4,
    max_level: int = 3,
    n_ranks: int = 4,
) -> DistributedOctreeReport:
    """Verifies multi-rank Morton octree partitioning, 2:1 balance, MPI_Exscan IDs, and FVM parity."""
    dll = get_solver_dll()
    fn = dll.cfd_solver_mpi_verify_distributed_octree
    fn.argtypes = [
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
    ]
    fn.restype = ctypes.c_int32
    tel = np.zeros(16, dtype=np.float64)
    rc = int(
        fn(
            int(rx),
            int(ry),
            int(rz),
            int(max_level),
            int(n_ranks),
            tel.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_mpi_verify_distributed_octree failed with rc={rc}")
    return DistributedOctreeReport(
        rx=int(rx),
        ry=int(ry),
        rz=int(rz),
        max_level=int(max_level),
        n_ranks=int(n_ranks),
        global_leaves_1r=int(round(tel[0])),
        global_leaves_nr=int(round(tel[1])),
        morton_key_mismatches=int(round(tel[2])),
        balance_violations=int(round(tel[3])),
        balance_rounds=int(round(tel[4])),
        global_faces_1r=int(round(tel[5])),
        global_faces_nr=int(round(tel[6])),
        seg2_halo_faces=int(round(tel[7])),
        seg3_halo_faces=int(round(tel[8])),
        imbalance_before=float(tel[9]),
        imbalance_after=float(tel[10]),
        max_flux_diff_vs_1rank=float(tel[11]),
        exscan_id_contiguous=bool(tel[12] >= 0.5),
        collective_bytes=int(round(tel[13])),
        elapsed_ms=float(tel[14]),
        mpi_compiled=bool(tel[15] >= 0.5),
    )


def run_mpi_hpc_self_check(
    nx: int = 8,
    ny: int = 8,
    nz: int = 8,
    n_ranks: int = 4,
) -> Dict[str, Any]:
    """Executes all 4 MPI-HPC Stufen and returns a consolidated metrics report."""
    halo = verify_mpi_halo_2stage(nx=nx, ny=ny, nz=nz, n_ranks=n_ranks)
    pcg = verify_mpi_krylov_amg(
        nx=nx, ny=ny, nz=nz, n_ranks=n_ranks, use_bicgstab=False
    )
    bicg = verify_mpi_krylov_amg(
        nx=nx, ny=ny, nz=nz, n_ranks=n_ranks, use_bicgstab=True
    )
    rep = verify_mpi_repartition_crux(
        n_cells=max(64, nx * ny * nz),
        n_cpu_ranks=max(4, n_ranks * 2),
        n_gpu_ranks=max(1, n_ranks // 2),
    )
    gicc = get_gicc_doorbell_contract()
    return {
        "halo_2stage": halo.to_dict(),
        "pipe_pcg_amg": pcg.to_dict(),
        "pipe_bicgstab_amg": bicg.to_dict(),
        "repartition_crux": rep.to_dict(),
        "gicc_contract": gicc.to_dict(),
    }
