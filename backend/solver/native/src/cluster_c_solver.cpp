#include "cfd_solver_abi.h"

#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "cluster_c_battery_mhd_tps.hpp"
#include "cluster_c_opmis_sph.hpp"
#include "fvm_mesh_layout.hpp"

static_assert(sizeof(SolverBatteryMhdConfigC) == 112,
              "SolverBatteryMhdConfigC ABI size mismatch");
static_assert(offsetof(SolverBatteryMhdConfigC, dt) == 16,
              "SolverBatteryMhdConfigC.dt ABI offset mismatch");
static_assert(offsetof(SolverBatteryMhdConfigC, tol_rel) == 96,
              "SolverBatteryMhdConfigC.tol_rel ABI offset mismatch");

namespace {

bool IsAllFiniteRaw(const double* ptr, int64_t n) noexcept {
    if (!ptr || n < 0) return false;
    for (int64_t i = 0; i < n; ++i) {
        if (!std::isfinite(ptr[i])) return false;
    }
    return true;
}

}  // namespace

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_step_battery_thermal_runaway(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    double* t_io,
    double* soc_io,
    double* v1_io,
    double* v2_io,
    double* c_sei_io,
    double* c_ne_io,
    double* alpha_pe_io,
    double* c_e_io,
    double* t_sei_io,
    const SolverBatteryMhdConfigC* cfg,
    double* telemetry_out,
    SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour ||
            !cell_centres || !cell_volumes || !face_centres || !face_areas ||
            !t_io || !soc_io || !v1_io || !v2_io || !c_sei_io || !c_ne_io ||
            !alpha_pe_io || !c_e_io || !t_sei_io || !cfg) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!(cfg->dt > 0.0) || !std::isfinite(cfg->dt) ||
            !std::isfinite(cfg->current_a)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!IsAllFiniteRaw(t_io, n_cells) || !IsAllFiniteRaw(soc_io, n_cells) ||
            !IsAllFiniteRaw(v1_io, n_cells) || !IsAllFiniteRaw(v2_io, n_cells) ||
            !IsAllFiniteRaw(c_sei_io, n_cells) || !IsAllFiniteRaw(c_ne_io, n_cells) ||
            !IsAllFiniteRaw(alpha_pe_io, n_cells) || !IsAllFiniteRaw(c_e_io, n_cells) ||
            !IsAllFiniteRaw(t_sei_io, n_cells)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }

        const cfd_solver::FvmMeshLayout mesh = cfd_solver::build_fvm_mesh_layout(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, nullptr
        );

        int lin_iters = 0;
        const auto tel = cfd_solver::cluster_c::step_battery_coupled(
            mesh, t_io, soc_io, v1_io, v2_io, c_sei_io, c_ne_io,
            alpha_pe_io, c_e_io, t_sei_io, *cfg, lin_iters
        );

        if (telemetry_out) {
            telemetry_out[0] = tel.v_term;
            telemetry_out[1] = tel.v_ocv;
            telemetry_out[2] = tel.q_irr_w;
            telemetry_out[3] = tel.q_rev_w;
            telemetry_out[4] = tel.q_abuse_w;
            telemetry_out[5] = tel.t_max_k;
        }
        if (report_out) {
            const auto t1 = std::chrono::steady_clock::now();
            *report_out = SolverReportC{};
            report_out->status = CFD_SOLVER_OK;
            report_out->iterations = lin_iters;
            report_out->converged = 1;
            report_out->n_seg0_fast = mesh.n_seg0();
            report_out->n_seg1_corr = mesh.n_seg1();
            report_out->n_seg2_halo_fast = mesh.n_seg2();
            report_out->n_seg3_halo_corr = mesh.n_seg3();
            report_out->linear_iters_total = lin_iters;
            report_out->elapsed_ms =
                std::chrono::duration<double, std::milli>(t1 - t0).count();
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::domain_error&) {
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_step_mhd_electric_potential(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* u_cell,
    const double* b_cell,
    const double* sigma_cell,
    const int32_t* bc_type_face,
    const double* bc_val_face,
    double* phi_io,
    double* face_j_out,
    double* j_cell_out,
    double* lorentz_out,
    double* joule_out,
    const SolverBatteryMhdConfigC* cfg,
    SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour ||
            !cell_centres || !cell_volumes || !face_centres || !face_areas ||
            !u_cell || !b_cell || !phi_io || !face_j_out || !j_cell_out ||
            !lorentz_out || !joule_out || !cfg) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!IsAllFiniteRaw(u_cell, 3 * n_cells) ||
            !IsAllFiniteRaw(b_cell, 3 * n_cells) ||
            !IsAllFiniteRaw(phi_io, n_cells)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }

        const cfd_solver::FvmMeshLayout mesh = cfd_solver::build_fvm_mesh_layout(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, nullptr
        );

        const auto stats = cfd_solver::cluster_c::step_mhd_4step(
            mesh, u_cell, b_cell, sigma_cell, bc_type_face, bc_val_face,
            phi_io, face_j_out, j_cell_out, lorentz_out, joule_out, *cfg
        );

        if (report_out) {
            const auto t1 = std::chrono::steady_clock::now();
            *report_out = SolverReportC{};
            report_out->status = CFD_SOLVER_OK;
            report_out->iterations = stats.nonorth_iters;
            report_out->converged = 1;
            report_out->n_seg0_fast = mesh.n_seg0();
            report_out->n_seg1_corr = mesh.n_seg1();
            report_out->n_seg2_halo_fast = mesh.n_seg2();
            report_out->n_seg3_halo_corr = mesh.n_seg3();
            report_out->max_continuity_err = stats.max_div_j;
            report_out->linear_iters_total = stats.linear_iters;
            report_out->elapsed_ms =
                std::chrono::duration<double, std::milli>(t1 - t0).count();
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::domain_error&) {
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_step_tps_pica_ablation(
    int64_t n_cells,
    double* y_nodes_io,
    double* t_io,
    double* rho_k_io,
    double* beta_char_out,
    double* mdot_pyro_out,
    const SolverBatteryMhdConfigC* cfg,
    double* telemetry_out
) {
    try {
        if (n_cells < 2 || !y_nodes_io || !t_io || !rho_k_io ||
            !beta_char_out || !mdot_pyro_out || !cfg) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!(cfg->dt > 0.0) || !std::isfinite(cfg->dt) ||
            !IsAllFiniteRaw(y_nodes_io, n_cells + 1) ||
            !IsAllFiniteRaw(t_io, n_cells) ||
            !IsAllFiniteRaw(rho_k_io, 3 * n_cells)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }

        const auto tel = cfd_solver::cluster_c::step_tps_pica(
            n_cells, y_nodes_io, t_io, rho_k_io,
            beta_char_out, mdot_pyro_out, *cfg
        );

        if (telemetry_out) {
            telemetry_out[0] = tel.t_wall_k;
            telemetry_out[1] = tel.v_rec_m_s;
            telemetry_out[2] = tel.mdot_pyro_surf;
            telemetry_out[3] = tel.mdot_char;
            telemetry_out[4] = tel.psi_blow;
            telemetry_out[5] = tel.q_rerad;
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::domain_error&) {
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_eval_opmis_sph_mls(
    int32_t n_src,
    const double* src_pos,
    const double* src_vol,
    const double* src_fields,
    int32_t n_fields,
    int32_t n_tgt,
    const double* tgt_pos,
    const int32_t* tgt_anchor_idx,
    const SolverBatteryMhdConfigC* cfg,
    double* tgt_fields_out,
    double* ghost_area_out,
    int32_t* full_rank_out
) {
    try {
        if (n_src <= 0 || n_tgt <= 0 || n_fields <= 0 || !src_pos || !src_vol ||
            !src_fields || !tgt_pos || !tgt_anchor_idx || !cfg || !tgt_fields_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!(cfg->sph_support_h > 0.0) || !std::isfinite(cfg->sph_support_h)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        const int dim = (cfg->dim == 2) ? 2 : 3;
        cfd_solver::cluster_c::sph::eval_opmis_mls_transfer(
            n_src, src_pos, src_vol, src_fields, n_fields, n_tgt, tgt_pos,
            tgt_anchor_idx, cfg->sph_support_h, dim, tgt_fields_out,
            ghost_area_out, full_rank_out
        );
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::domain_error&) {
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

}  // extern "C"
