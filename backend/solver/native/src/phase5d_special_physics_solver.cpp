#include "cfd_solver_abi.h"
#include "phase5d_biot_vibro.hpp"
#include "phase5d_cuda_kernels.cuh"
#include "phase5d_icing.hpp"
#include "phase5d_vdugks_ablation.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <exception>
#include <vector>

namespace cfd_solver::phase5d {

#ifdef CFD_ENABLE_CUDA
int32_t verify_phase5d_cuda_parity_gpu(
    int32_t n_items,
    double* max_err_out,
    double* cpu_ms_out,
    double* gpu_ms_out,
    int32_t* gpu_used_out);
#endif

namespace {

inline void init_report(SolverReportC* report_out) noexcept {
    if (report_out) {
        std::memset(report_out, 0, sizeof(SolverReportC));
        report_out->status = CFD_SOLVER_OK;
    }
}

inline void finalize_report(SolverReportC* report_out, int32_t status,
                            int32_t iters, double res,
                            const std::chrono::steady_clock::time_point& t0) noexcept {
    if (!report_out) return;
    report_out->status = status;
    report_out->iterations = iters;
    report_out->converged = (status == CFD_SOLVER_OK) ? 1 : 0;
    report_out->residual_u = res;
    report_out->elapsed_ms = std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - t0).count();
}

}  // namespace

}  // namespace cfd_solver::phase5d

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_phase5d_icing_eval(
    int32_t n_faces,
    const double* area_in,
    const double* h_c_in,
    const double* beta_in,
    const double* q_anti_in,
    const int32_t* up_row_ptr,
    const int32_t* up_col_idx,
    const double* up_frac,
    const SolverPhase5dIcingConfigC* cfg,
    double* b_ice_io,
    double* t_surf_out,
    double* f_freeze_out,
    double* m_ice_out,
    double* m_evap_out,
    double* m_rb_out,
    int32_t* regime_out,
    double* telemetry_out,
    SolverReportC* report_out) {
    const auto t0 = std::chrono::steady_clock::now();
    cfd_solver::phase5d::init_report(report_out);
    if (!cfg) {
        cfd_solver::phase5d::finalize_report(report_out, CFD_SOLVER_INVALID_ARGUMENT, 0, 1.0, t0);
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        double local_tel[8] = {0.0};
        const int32_t rc = cfd_solver::phase5d::run_icing_famesh(
            n_faces, area_in, h_c_in, beta_in, q_anti_in,
            up_row_ptr, up_col_idx, up_frac, *cfg,
            b_ice_io, t_surf_out, f_freeze_out, m_ice_out, m_evap_out, m_rb_out,
            regime_out, local_tel);
        if (telemetry_out) {
            std::memcpy(telemetry_out, local_tel, sizeof(local_tel));
        }
        cfd_solver::phase5d::finalize_report(
            report_out, rc, std::max<int32_t>(cfg->n_sweeps, 1),
            std::max(local_tel[0], local_tel[1]), t0);
        return rc;
    } catch (...) {
        cfd_solver::phase5d::finalize_report(report_out, CFD_SOLVER_EXCEPTION_OR_OOM, 0, 1.0, t0);
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5d_vdugks_eval(
    int32_t ny_cells,
    const SolverPhase5dDugksAblationConfigC* cfg,
    double* ux_out,
    double* qx_out,
    double* kn_gll_out,
    int32_t* active_dvs_out,
    double* telemetry_out,
    SolverReportC* report_out) {
    const auto t0 = std::chrono::steady_clock::now();
    cfd_solver::phase5d::init_report(report_out);
    if (!cfg) {
        cfd_solver::phase5d::finalize_report(report_out, CFD_SOLVER_INVALID_ARGUMENT, 0, 1.0, t0);
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        double local_tel[8] = {0.0};
        const int32_t rc = cfd_solver::phase5d::run_vdugks_channel(
            ny_cells, *cfg, ux_out, qx_out, kn_gll_out, active_dvs_out, local_tel);
        if (telemetry_out) {
            std::memcpy(telemetry_out, local_tel, sizeof(local_tel));
        }
        cfd_solver::phase5d::finalize_report(
            report_out, rc, std::max<int32_t>(cfg->n_steps, 1),
            std::max(local_tel[2], local_tel[3]), t0);
        return rc;
    } catch (...) {
        cfd_solver::phase5d::finalize_report(report_out, CFD_SOLVER_EXCEPTION_OR_OOM, 0, 1.0, t0);
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5d_ablation_eval(
    int32_t n_cells,
    const SolverPhase5dDugksAblationConfigC* cfg,
    double* t_out,
    double* rho_out,
    double* mdot_g_out,
    double* telemetry_out,
    SolverReportC* report_out) {
    const auto t0 = std::chrono::steady_clock::now();
    cfd_solver::phase5d::init_report(report_out);
    if (!cfg) {
        cfd_solver::phase5d::finalize_report(report_out, CFD_SOLVER_INVALID_ARGUMENT, 0, 1.0, t0);
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        double local_tel[8] = {0.0};
        const int32_t rc = cfd_solver::phase5d::run_charring_ablation(
            n_cells, *cfg, t_out, rho_out, mdot_g_out, local_tel);
        if (telemetry_out) {
            std::memcpy(telemetry_out, local_tel, sizeof(local_tel));
        }
        cfd_solver::phase5d::finalize_report(
            report_out, rc, std::max<int32_t>(cfg->n_steps, 1),
            std::max(local_tel[3], local_tel[4]), t0);
        return rc;
    } catch (...) {
        cfd_solver::phase5d::finalize_report(report_out, CFD_SOLVER_EXCEPTION_OR_OOM, 0, 1.0, t0);
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5d_biot_vibro_eval(
    int32_t n_cells,
    const SolverPhase5dBiotVibroConfigC* cfg,
    double* field_a_out,
    double* field_b_out,
    double* field_c_out,
    double* telemetry_out,
    SolverReportC* report_out) {
    const auto t0 = std::chrono::steady_clock::now();
    cfd_solver::phase5d::init_report(report_out);
    if (!cfg) {
        cfd_solver::phase5d::finalize_report(report_out, CFD_SOLVER_INVALID_ARGUMENT, 0, 1.0, t0);
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        double local_tel[8] = {0.0};
        int32_t rc = CFD_SOLVER_INVALID_ARGUMENT;
        if (cfg->mode == PHASE5D_BV_LTNE_HEX) {
            rc = cfd_solver::phase5d::run_ltne_hex(
                n_cells, *cfg, field_a_out, field_b_out, field_c_out, local_tel);
        } else if (cfg->mode == PHASE5D_BV_BIOT_POROELASTIC) {
            rc = cfd_solver::phase5d::run_biot_poroelastic(
                n_cells, *cfg, field_a_out, field_b_out, field_c_out, local_tel);
        } else if (cfg->mode == PHASE5D_BV_VIBROACOUSTIC_FSI) {
            rc = cfd_solver::phase5d::run_vibroacoustic_fsi(
                *cfg, field_a_out, field_b_out, field_c_out, local_tel);
        }
        if (telemetry_out) {
            std::memcpy(telemetry_out, local_tel, sizeof(local_tel));
        }
        cfd_solver::phase5d::finalize_report(
            report_out, rc, std::max<int32_t>(cfg->n_steps, 1), local_tel[0], t0);
        return rc;
    } catch (...) {
        cfd_solver::phase5d::finalize_report(report_out, CFD_SOLVER_EXCEPTION_OR_OOM, 0, 1.0, t0);
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5d_verify_cuda_parity(
    int32_t n_items,
    double* max_err_out,
    double* cpu_ms_out,
    double* gpu_ms_out,
    int32_t* gpu_used_out) {
    if (n_items < 16 || !max_err_out || !cpu_ms_out || !gpu_ms_out) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
#ifdef CFD_ENABLE_CUDA
        return cfd_solver::phase5d::verify_phase5d_cuda_parity_gpu(
            n_items, max_err_out, cpu_ms_out, gpu_ms_out, gpu_used_out);
#else
        if (gpu_used_out) *gpu_used_out = 0;
        for (int i = 0; i < 4; ++i) {
            max_err_out[i] = 0.0;
            cpu_ms_out[i] = 0.0;
            gpu_ms_out[i] = 0.0;
        }
        return CFD_SOLVER_OK;
#endif
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

}  // extern "C"
