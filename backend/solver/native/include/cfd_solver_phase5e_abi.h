#pragma once

/* Phase 5E: MPI-4.0 Persistent Partitioned Halo (Stufe 1),
 * 3-Stream Triple-Overlap Krylov + Low-Sync AMG (Stufe 2),
 * CPU->GPU Matrix Repartitioning & CRUX Rebalancer + GICC Contract (Stufe 3-4),
 * and Zero-Copy GPU-IPC Multi-Path CUDA Graphs C-ABI.
 */

#include <stdint.h>

/* Exported GPU-IPC Handle + Multi-Path CUDA Graph transfer/overlap verification.
 * Implemented in `cuda/fvm_gpu_ipc_cuda.cu` when `CFD_ENABLE_CUDA` is enabled,
 * with a graceful CPU fallback stub in `src/mpi_hpc_layer.cpp` otherwise.
 *  handle_bytes_out: optional [64] receives raw cudaIpcMemHandle_t bytes
 *                    (or Win32/POSIX metadata)
 *  telemetry_out: optional [8]:
 *    [0] ipc_handle_exported (1.0/0.0)
 *    [1] ipc_roundtrip_max_err
 *    [2] single_stream_ms
 *    [3] multipath_graph_ms
 *    [4] graph_speedup_ratio
 *    [5] bytes_transferred
 *    [6] gpu_compute_cap (e.g. 6.1)
 *    [7] cuda_graph_nodes
 */
CFD_SOLVER_API int32_t cfd_solver_gpu_ipc_verify(
    int32_t n_elements,
    int32_t n_chunks,
    uint8_t* handle_bytes_out,
    double* telemetry_out
);

/* Stufe 1: 2-Stage Partitioned Halo Exchange & 4-Quadrant FVM Parity.
 * Verifies exact multi-rank flux & WLS gradient parity against 1-rank baseline
 * with Seg0/Seg1/Seg2/Seg3 overlap and deterministic 2-stage tree reduction.
 *  telemetry_out: optional [8]:
 *    [0] max_flux_diff_vs_1rank
 *    [1] max_grad_diff_vs_1rank
 *    [2] deterministic_reduce_diff
 *    [3] seg2_faces
 *    [4] seg3_faces
 *    [5] halo_bytes_stage1
 *    [6] halo_bytes_stage2
 *    [7] elapsed_ms
 */
CFD_SOLVER_API int32_t cfd_solver_mpi_verify_halo_2stage(
    int32_t nx,
    int32_t ny,
    int32_t nz,
    int32_t n_ranks,
    double* telemetry_out
);

/* Stufe 2: 3-Stream Triple-Overlap Pipe-PCG / Pipe-BiCGStab + Low-Sync FGS AMG
 * + Coarse-Grid Rank-Agglomeration (Nc < 10_000).
 *  use_bicgstab: 0 = Pipe-PCG (3D Poisson SPD), 1 = Pipe-BiCGStab (3D Conv-Diff)
 *  telemetry_out: optional [8]:
 *    [0] final_rel_res
 *    [1] iters
 *    [2] max_sol_diff_vs_1rank
 *    [3] coarse_agglom_triggered (1.0/0.0)
 *    [4] fgs_sweeps
 *    [5] overlap_lanes (3.0)
 *    [6] elapsed_ms
 *    [7] mpi_compiled (1.0 if CFD_ENABLE_MPI else 0.0)
 */
CFD_SOLVER_API int32_t cfd_solver_mpi_verify_krylov_amg(
    int32_t nx,
    int32_t ny,
    int32_t nz,
    int32_t n_ranks,
    int32_t use_bicgstab,
    double* telemetry_out
);

/* Stufe 3 & 4: CPU->GPU Matrix Repartitioning (UpdateMap U + Permutation P),
 * Dynamic Topology-Aware CRUX Rebalancer, and GICC Doorbell Contract probe.
 *  telemetry_out: optional [8]:
 *    [0] repartition_spmv_rel_err
 *    [1] imbalance_before
 *    [2] imbalance_after
 *    [3] edge_cut_before
 *    [4] edge_cut_after
 *    [5] gicc_supported (1.0/0.0)
 *    [6] elapsed_ms
 *    [7] mapped_rows
 */
CFD_SOLVER_API int32_t cfd_solver_mpi_verify_repartition_crux(
    int32_t n_cells,
    int32_t n_cpu_ranks,
    int32_t n_gpu_ranks,
    double* telemetry_out
);

/* Distributed Multi-Node Linear Morton Octree (MPI_Exscan + MPI_Alltoallv +
 * 1-layer ghost exchange + iterative cross-rank 2:1 balance + FvmMeshLayout Seg0..3).
 *  telemetry_out: optional [16]:
 *    [0]  global_leaves_1r
 *    [1]  global_leaves_nr
 *    [2]  morton_key_mismatches
 *    [3]  balance_violations
 *    [4]  balance_rounds
 *    [5]  global_faces_1r
 *    [6]  global_faces_nr
 *    [7]  seg2_halo_faces
 *    [8]  seg3_halo_faces
 *    [9]  imbalance_before
 *    [10] imbalance_after
 *    [11] max_flux_diff_vs_1rank
 *    [12] exscan_id_contiguous (1.0/0.0)
 *    [13] collective_bytes
 *    [14] elapsed_ms
 *    [15] mpi_compiled (1.0 if CFD_ENABLE_MPI else 0.0)
 */
CFD_SOLVER_API int32_t cfd_solver_mpi_verify_distributed_octree(
    int32_t rx,
    int32_t ry,
    int32_t rz,
    int32_t max_level,
    int32_t n_ranks,
    double* telemetry_out
);
