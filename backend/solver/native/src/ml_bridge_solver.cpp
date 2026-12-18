#include "cfd_solver_abi.h"
#include "ml_bridge_aixelerator.hpp"
#include "ml_bridge_poisson_precond.hpp"

#include <exception>
#include <stdexcept>
#include <string>

namespace {

inline void write_infer_telemetry(
    const cfd_solver::ml_bridge::MlInferTelemetry& tel,
    double* out) noexcept {
    if (!out) return;
    out[0] = tel.infer_ms;
    out[1] = tel.total_ms;
    out[2] = tel.zero_copy_in ? 1.0 : 0.0;
    out[3] = tel.zero_copy_out ? 1.0 : 0.0;
    out[4] = static_cast<double>(tel.input_bytes);
    out[5] = static_cast<double>(tel.output_bytes);
    out[6] = tel.cuda_ep_active ? 1.0 : 0.0;
    out[7] = static_cast<double>(tel.n_rows);
}

}  // namespace

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_ml_runtime_info(
    const char* ort_lib_path,
    double* info_out) {
    try {
        const auto probe = cfd_solver::ml_bridge::probe_runtime(ort_lib_path);
        if (info_out) {
            info_out[0] = probe.has_ort_header ? 1.0 : 0.0;
            info_out[1] = probe.ort_dll_loaded ? 1.0 : 0.0;
            info_out[2] = static_cast<double>(probe.ort_api_version);
            info_out[3] = probe.cuda_ep_available ? 1.0 : 0.0;
            info_out[4] = 0.0;
            info_out[5] = 0.0;
            info_out[6] = 0.0;
            info_out[7] = 0.0;
        }
        return CFD_SOLVER_OK;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_ml_session_create(
    const char* model_path,
    const char* ort_lib_path,
    int32_t intra_threads,
    int32_t use_cuda,
    void** handle_out) {
    if (!model_path || model_path[0] == '\0' || !handle_out) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    *handle_out = nullptr;
    try {
        auto* sess = new cfd_solver::ml_bridge::OrtZeroCopySession(
            std::string(model_path), ort_lib_path, intra_threads, use_cuda != 0);
        *handle_out = static_cast<void*>(sess);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API void cfd_solver_ml_session_destroy(void* handle) {
    if (!handle) return;
    try {
        auto* sess = static_cast<cfd_solver::ml_bridge::OrtZeroCopySession*>(handle);
        delete sess;
    } catch (...) {
        // Never propagate exceptions across C-ABI boundary.
    }
}

CFD_SOLVER_API int32_t cfd_solver_ml_infer_f32(
    void* handle,
    const float* input_ptr,
    int64_t n_rows,
    int64_t n_in_cols,
    float* output_ptr,
    int64_t n_out_cols,
    double* telemetry_out) {
    if (!handle || !input_ptr || !output_ptr || n_rows <= 0 || n_in_cols <= 0 || n_out_cols <= 0) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        auto* sess = static_cast<cfd_solver::ml_bridge::OrtZeroCopySession*>(handle);
        const auto tel = sess->run_f32_zero_copy(input_ptr, n_rows, n_in_cols, output_ptr, n_out_cols);
        write_infer_telemetry(tel, telemetry_out);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_ml_infer_f64(
    void* handle,
    const double* input_ptr,
    int64_t n_rows,
    int64_t n_in_cols,
    double* output_ptr,
    int64_t n_out_cols,
    double* telemetry_out) {
    if (!handle || !input_ptr || !output_ptr || n_rows <= 0 || n_in_cols <= 0 || n_out_cols <= 0) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        auto* sess = static_cast<cfd_solver::ml_bridge::OrtZeroCopySession*>(handle);
        const auto tel = sess->run_f64_bridged(input_ptr, n_rows, n_in_cols, output_ptr, n_out_cols);
        write_infer_telemetry(tel, telemetry_out);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_ml_verify_spmd_aixelerator(
    const char* model_path,
    const char* ort_lib_path,
    int64_t n_cells_total,
    int64_t n_in_cols,
    int64_t n_out_cols,
    int32_t n_ranks,
    int32_t n_workers,
    double* telemetry_out) {
    if (!model_path || model_path[0] == '\0' || n_cells_total <= 0 || n_in_cols <= 0 ||
        n_out_cols <= 0 || n_ranks < 1 || n_workers < 1) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto tel = cfd_solver::ml_bridge::verify_spmd_aixelerator_service(
            std::string(model_path), ort_lib_path, n_cells_total, n_in_cols, n_out_cols,
            n_ranks, n_workers);
        if (telemetry_out) {
            telemetry_out[0] = tel.max_abs_diff_vs_1rank;
            telemetry_out[1] = tel.comm_ms;
            telemetry_out[2] = tel.infer_ms;
            telemetry_out[3] = tel.total_ms;
            telemetry_out[4] = static_cast<double>(tel.fp32_traffic_bytes);
            telemetry_out[5] = static_cast<double>(tel.fp64_baseline_bytes);
            telemetry_out[6] = tel.bandwidth_saving_ratio;
            telemetry_out[7] = static_cast<double>(tel.workgroups);
            telemetry_out[8] = tel.zero_copy_verified ? 1.0 : 0.0;
            telemetry_out[9] = static_cast<double>(tel.n_cells_total);
            telemetry_out[10] = static_cast<double>(tel.n_ranks);
            telemetry_out[11] = static_cast<double>(tel.ort_api_version);
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_ml_verify_poisson_precond(
    const char* model_path,
    const char* ort_lib_path,
    int32_t nx,
    int32_t ny,
    int32_t nz,
    double* telemetry_out) {
    if (!model_path || model_path[0] == '\0' || nx < 3 || ny < 3 || nz < 3) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto tel = cfd_solver::ml_bridge::verify_poisson_ai_preconditioner(
            std::string(model_path), ort_lib_path, nx, ny, nz);
        if (telemetry_out) {
            telemetry_out[0] = tel.final_rel_res;
            telemetry_out[1] = static_cast<double>(tel.iters_ai_precond);
            telemetry_out[2] = static_cast<double>(tel.iters_jacobi_only);
            telemetry_out[3] = tel.ort_infer_total_ms;
            telemetry_out[4] = tel.total_solve_ms;
            telemetry_out[5] = tel.max_sol_err_vs_ref;
            telemetry_out[6] = static_cast<double>(tel.zero_copy_calls);
            telemetry_out[7] = static_cast<double>(tel.n_cells);
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

}  // extern "C"
