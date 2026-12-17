#include "cfd_solver_abi.h"
#include "distributed_octree_mpi.hpp"
#include "mpi_comm_backend.hpp"
#include "mpi_halo_plan.hpp"
#include "mpi_repartition_crux.hpp"
#include "mpi_triple_overlap_amg.hpp"

#include <chrono>
#include <cmath>
#include <cstring>
#include <exception>

namespace {

inline double elapsed_ms_since(const std::chrono::steady_clock::time_point& t0) noexcept {
    return std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - t0).count();
}

}  // namespace

extern "C" {

#ifndef CFD_ENABLE_CUDA
CFD_SOLVER_API int32_t cfd_solver_gpu_ipc_verify(
    int32_t n_elements,
    int32_t n_chunks,
    uint8_t* handle_bytes_out,
    double* telemetry_out) {
    if (n_elements <= 0 || n_chunks <= 0) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        if (handle_bytes_out) {
            std::memset(handle_bytes_out, 0, 64);
        }
        if (telemetry_out) {
            for (int i = 0; i < 8; ++i) telemetry_out[i] = 0.0;
            telemetry_out[5] = static_cast<double>(n_elements) * sizeof(double);
        }
        return CFD_SOLVER_OK;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}
#endif

CFD_SOLVER_API int32_t cfd_solver_mpi_verify_halo_2stage(
    int32_t nx,
    int32_t ny,
    int32_t nz,
    int32_t n_ranks,
    double* telemetry_out) {
    if (nx < 2 || ny < 2 || nz < 2 || n_ranks < 1) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    const int64_t total_cells = static_cast<int64_t>(nx) * ny * nz;
    if (static_cast<int64_t>(n_ranks) > total_cells) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto t0 = std::chrono::steady_clock::now();
        const auto tel = cfd_solver::mpi_hpc::verify_halo_2stage_parity(nx, ny, nz, n_ranks);
        const double ms = elapsed_ms_since(t0);
        if (telemetry_out) {
            telemetry_out[0] = tel.max_flux_diff_vs_1rank;
            telemetry_out[1] = tel.max_grad_diff_vs_1rank;
            telemetry_out[2] = tel.deterministic_reduce_diff;
            telemetry_out[3] = static_cast<double>(tel.seg2_faces);
            telemetry_out[4] = static_cast<double>(tel.seg3_faces);
            telemetry_out[5] = static_cast<double>(tel.halo_bytes_stage1);
            telemetry_out[6] = static_cast<double>(tel.halo_bytes_stage2);
            telemetry_out[7] = ms;
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_mpi_verify_krylov_amg(
    int32_t nx,
    int32_t ny,
    int32_t nz,
    int32_t n_ranks,
    int32_t use_bicgstab,
    double* telemetry_out) {
    if (nx < 2 || ny < 2 || nz < 2 || n_ranks < 1) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    const int64_t total_cells = static_cast<int64_t>(nx) * ny * nz;
    if (static_cast<int64_t>(n_ranks) > total_cells) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto t0 = std::chrono::steady_clock::now();
        const auto tel = cfd_solver::mpi_hpc::verify_krylov_amg_parity(
            nx, ny, nz, n_ranks, use_bicgstab != 0);
        const double ms = elapsed_ms_since(t0);
        if (telemetry_out) {
            telemetry_out[0] = tel.final_rel_res;
            telemetry_out[1] = static_cast<double>(tel.iters);
            telemetry_out[2] = tel.max_sol_diff_vs_1rank;
            telemetry_out[3] = tel.coarse_agglom_triggered ? 1.0 : 0.0;
            telemetry_out[4] = static_cast<double>(tel.fgs_sweeps);
            telemetry_out[5] = static_cast<double>(tel.overlap_lanes);
            telemetry_out[6] = ms;
            telemetry_out[7] = cfd_solver::mpi_hpc::kMpiCompiled ? 1.0 : 0.0;
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_mpi_verify_repartition_crux(
    int32_t n_cells,
    int32_t n_cpu_ranks,
    int32_t n_gpu_ranks,
    double* telemetry_out) {
    if (n_cells < 16 || n_cpu_ranks < 1 || n_gpu_ranks < 1 || n_gpu_ranks > n_cpu_ranks ||
        n_cpu_ranks > n_cells) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto t0 = std::chrono::steady_clock::now();
        const auto tel = cfd_solver::mpi_hpc::verify_repartition_crux_and_gicc(
            n_cells, n_cpu_ranks, n_gpu_ranks);
        const double ms = elapsed_ms_since(t0);
        if (telemetry_out) {
            telemetry_out[0] = tel.repartition_spmv_rel_err;
            telemetry_out[1] = tel.imbalance_before;
            telemetry_out[2] = tel.imbalance_after;
            telemetry_out[3] = tel.edge_cut_before;
            telemetry_out[4] = tel.edge_cut_after;
            telemetry_out[5] = tel.gicc_supported ? 1.0 : 0.0;
            telemetry_out[6] = ms;
            telemetry_out[7] = static_cast<double>(tel.mapped_rows);
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_mpi_verify_distributed_octree(
    int32_t rx,
    int32_t ry,
    int32_t rz,
    int32_t max_level,
    int32_t n_ranks,
    double* telemetry_out) {
    if (rx < 1 || ry < 1 || rz < 1 || max_level < 0 || max_level > 6 || n_ranks < 1) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto t0 = std::chrono::steady_clock::now();
        const auto tel = cfd_solver::mpi_hpc::verify_distributed_octree_parity(
            rx, ry, rz, max_level, n_ranks);
        const double ms = elapsed_ms_since(t0);
        if (telemetry_out) {
            telemetry_out[0] = static_cast<double>(tel.global_leaves_1r);
            telemetry_out[1] = static_cast<double>(tel.global_leaves_nr);
            telemetry_out[2] = static_cast<double>(tel.morton_key_mismatches);
            telemetry_out[3] = static_cast<double>(tel.balance_violations);
            telemetry_out[4] = static_cast<double>(tel.balance_rounds);
            telemetry_out[5] = static_cast<double>(tel.global_faces_1r);
            telemetry_out[6] = static_cast<double>(tel.global_faces_nr);
            telemetry_out[7] = static_cast<double>(tel.seg2_halo_faces);
            telemetry_out[8] = static_cast<double>(tel.seg3_halo_faces);
            telemetry_out[9] = tel.imbalance_before;
            telemetry_out[10] = tel.imbalance_after;
            telemetry_out[11] = tel.max_flux_diff_vs_1rank;
            telemetry_out[12] = tel.exscan_id_contiguous ? 1.0 : 0.0;
            telemetry_out[13] = static_cast<double>(tel.collective_bytes);
            telemetry_out[14] = ms;
            telemetry_out[15] = cfd_solver::mpi_hpc::kMpiCompiled ? 1.0 : 0.0;
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

}  // extern "C"
