#pragma once

/* Phase 5H: Zero-Copy C++20 ML-Bridge (ONNX Runtime C-API / AIxeleratorService).
 *
 * Implements the RWTH Aachen AIxeleratorService SPMD principle:
 *   - Dynamic runtime loading of onnxruntime.dll / libonnxruntime.so via
 *     OrtGetApiBase()->GetApi(ORT_API_VERSION) (zero link-time dependency).
 *   - True zero-copy tensor attachment (CreateTensorWithDataAsOrtValue) on
 *     both input and pre-allocated output caller buffers.
 *   - Reusable 64-byte aligned FP32 workspaces for FP64 FVM field bridging
 *     (zero per-step heap allocations + 50% SPMD MPI bandwidth reduction).
 *   - Round-robin SPMD workgroup distribution (work_group_comm) on top of
 *     mpi_comm_backend.hpp and norm-scaled AI Poisson preconditioner hook
 *     inside right-preconditioned FGMRES.
 */

#include <stdint.h>

/* Probe ONNX Runtime C-API availability and version.
 *  ort_lib_path: optional explicit path to onnxruntime.dll / libonnxruntime.so (NULL = auto)
 *  info_out: optional [8]:
 *    [0] has_ort_header (1.0 / 0.0)
 *    [1] ort_dll_loaded (1.0 / 0.0)
 *    [2] ort_api_version (e.g. 20.0)
 *    [3] cuda_ep_available (1.0 / 0.0)
 *    [4..7] reserved (0.0)
 */
CFD_SOLVER_API int32_t cfd_solver_ml_runtime_info(
    const char* ort_lib_path,
    double* info_out
);

/* Create a persistent zero-copy ONNX Runtime session handle.
 *  model_path: UTF-8 path to .onnx model file
 *  ort_lib_path: optional path to onnxruntime shared library (NULL = auto-locate)
 *  intra_threads: intra-op thread count (<= 0 -> default 1 for low latency)
 *  use_cuda: 1 to request CUDA Execution Provider if available (falls back to CPU)
 *  handle_out: receives opaque session handle (must be freed with cfd_solver_ml_session_destroy)
 */
CFD_SOLVER_API int32_t cfd_solver_ml_session_create(
    const char* model_path,
    const char* ort_lib_path,
    int32_t intra_threads,
    int32_t use_cuda,
    void** handle_out
);

/* Destroy a persistent ONNX Runtime session handle. */
CFD_SOLVER_API void cfd_solver_ml_session_destroy(void* handle);

/* Execute true zero-copy FP32 inference directly on caller input/output buffers.
 *  telemetry_out: optional [8]:
 *    [0] infer_ms (pure OrtApi::Run time)
 *    [1] total_ms (including OrtValue tensor wrapping)
 *    [2] zero_copy_in (1.0)
 *    [3] zero_copy_out (1.0)
 *    [4] input_bytes
 *    [5] output_bytes
 *    [6] cuda_ep_active (1.0 / 0.0)
 *    [7] n_rows
 */
CFD_SOLVER_API int32_t cfd_solver_ml_infer_f32(
    void* handle,
    const float* input_ptr,
    int64_t n_rows,
    int64_t n_in_cols,
    float* output_ptr,
    int64_t n_out_cols,
    double* telemetry_out
);

/* Execute FP64 FVM field inference through reusable 64-B aligned FP32 workspaces.
 * Zero heap allocations after the first call at a given size.
 *  telemetry_out: optional [8] (same layout as cfd_solver_ml_infer_f32).
 */
CFD_SOLVER_API int32_t cfd_solver_ml_infer_f64(
    void* handle,
    const double* input_ptr,
    int64_t n_rows,
    int64_t n_in_cols,
    double* output_ptr,
    int64_t n_out_cols,
    double* telemetry_out
);

/* Verify SPMD AIxeleratorService work-group Gatherv -> Zero-Copy ORT -> Scatterv.
 * Splits n_ranks round-robin into n_workers workgroups, gathers FP32 local cell
 * slices to each workgroup server rank, executes one batched zero-copy OrtSession::Run,
 * scatters FP32 predictions back, and verifies exact parity vs 1-rank reference.
 *  telemetry_out: optional [12]:
 *    [0]  max_abs_diff_vs_1rank
 *    [1]  comm_ms
 *    [2]  infer_ms
 *    [3]  total_ms
 *    [4]  fp32_traffic_bytes
 *    [5]  fp64_baseline_bytes
 *    [6]  bandwidth_saving_ratio
 *    [7]  workgroups
 *    [8]  zero_copy_verified (1.0 / 0.0)
 *    [9]  n_cells_total
 *    [10] n_ranks
 *    [11] ort_api_version
 */
CFD_SOLVER_API int32_t cfd_solver_ml_verify_spmd_aixelerator(
    const char* model_path,
    const char* ort_lib_path,
    int64_t n_cells_total,
    int64_t n_in_cols,
    int64_t n_out_cols,
    int32_t n_ranks,
    int32_t n_workers,
    double* telemetry_out
);

/* Verify BATransolver-style AI Poisson Preconditioner inside right-preconditioned FGMRES.
 * Solves a 3D Dirichlet Poisson problem using norm-scaled ONNX inference + Jacobi
 * high-frequency smoothing vs Jacobi-only baseline.
 *  telemetry_out: optional [8]:
 *    [0] final_rel_res
 *    [1] iters_ai_precond
 *    [2] iters_jacobi_only
 *    [3] ort_infer_total_ms
 *    [4] total_solve_ms
 *    [5] max_sol_err_vs_ref
 *    [6] zero_copy_calls
 *    [7] n_cells
 */
CFD_SOLVER_API int32_t cfd_solver_ml_verify_poisson_precond(
    const char* model_path,
    const char* ort_lib_path,
    int32_t nx,
    int32_t ny,
    int32_t nz,
    double* telemetry_out
);
