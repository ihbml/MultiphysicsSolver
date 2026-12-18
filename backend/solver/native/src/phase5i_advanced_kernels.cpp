#include "cfd_solver_abi.h"
#include "cda_resolvent_adjoint.hpp"
#include "globe_morton_bh.hpp"
#include "opt_brinkman_sst_connectivity.hpp"

#include <exception>
#include <stdexcept>
#include <vector>

namespace {

cfd_solver::opt::BrinkmanSstConfig unpack_sst_config(
    const double* cfg_doubles,
    const int32_t* cfg_ints) {
    cfd_solver::opt::BrinkmanSstConfig cfg;
    if (cfg_ints) {
        cfg.max_newton_iters = cfg_ints[0];
        cfg.max_lin_iters = cfg_ints[1];
    }
    if (cfg_doubles) {
        cfg.rho = cfg_doubles[0];
        cfg.nu = cfg_doubles[1];
        cfg.alpha_turb_max = cfg_doubles[2];
        cfg.q_turb = cfg_doubles[3];
        cfg.omega_wall = cfg_doubles[4];
        cfg.k_inlet = cfg_doubles[5];
        cfg.omega_inlet = cfg_doubles[6];
        cfg.y_wall_min = cfg_doubles[7];
        cfg.tol_primal = cfg_doubles[8];
        cfg.tol_adjoint = cfg_doubles[9];
        cfg.w_k_obj = cfg_doubles[10];
        cfg.w_nut_obj = cfg_doubles[11];
    }
    return cfg;
}

}  // namespace

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_globe_preview(
    int64_t n_verts,
    const double* verts_xyz,
    int64_t n_faces,
    const int32_t* faces,
    const double* u_inf,
    double rho,
    double nu,
    double p_inf,
    int64_t n_query,
    const double* query_xyz,
    double theta_mac,
    double* cp_surf_out,
    double* tau_w_surf_out,
    double* u_query_out,
    double* cp_query_out,
    double* telemetry_out) {
    if (n_verts < 0 || n_faces < 0 || n_query < 0 || !u_inf) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    if (n_faces > 0 && (!verts_xyz || !faces)) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    if (n_query > 0 && !query_xyz) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto tel = cfd_solver::globe::evaluate_globe_preview(
            n_verts, verts_xyz, n_faces, faces, u_inf, rho, nu, p_inf,
            n_query, query_xyz, theta_mac,
            cp_surf_out, tau_w_surf_out, u_query_out, cp_query_out);
        if (telemetry_out) {
            telemetry_out[0] = tel.tree_build_ms;
            telemetry_out[1] = tel.surf_eval_ms;
            telemetry_out[2] = tel.query_eval_ms;
            telemetry_out[3] = tel.avg_tree_visits;
            telemetry_out[4] = tel.cl_est;
            telemetry_out[5] = tel.cd_p_est;
            telemetry_out[6] = tel.cd_f_est;
            telemetry_out[7] = tel.reynolds_num;
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_cda_nudging_and_inversion(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    int32_t n_sensors,
    const CdaSensorProbeC* sensors,
    double mu_da,
    const double* init_params,
    int32_t max_opt_iters,
    double* phi_nudged_out,
    double* phi_inverted_out,
    double* grad_init_out,
    double* params_out,
    double* telemetry_out) {
    if (n_cells <= 0 || n_faces <= 0 || !init_params || (n_sensors > 0 && !sensors)) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto mesh = cfd_solver::opt::build_opt_mesh_view(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, n_patches, patches);
        std::vector<cfd_solver::cda::SensorProbeC> probes(static_cast<size_t>(std::max(0, n_sensors)));
        for (int32_t i = 0; i < n_sensors; ++i) {
            probes[static_cast<size_t>(i)].x[0] = sensors[i].x[0];
            probes[static_cast<size_t>(i)].x[1] = sensors[i].x[1];
            probes[static_cast<size_t>(i)].x[2] = sensors[i].x[2];
            probes[static_cast<size_t>(i)].obs_val = sensors[i].obs_val;
            probes[static_cast<size_t>(i)].radius = sensors[i].radius;
            probes[static_cast<size_t>(i)].weight = sensors[i].weight;
            probes[static_cast<size_t>(i)].field_id = sensors[i].field_id;
            probes[static_cast<size_t>(i)].pad0 = 0;
        }
        cfd_solver::cda::CdaInversionTelemetry tel{};
        cfd_solver::cda::run_cda_nudging_and_inversion(
            mesh, n_sensors, probes.empty() ? nullptr : probes.data(),
            mu_da, init_params, max_opt_iters,
            phi_nudged_out, phi_inverted_out, grad_init_out, params_out, &tel);
        if (telemetry_out) {
            telemetry_out[0] = tel.misfit_initial;
            telemetry_out[1] = tel.misfit_final;
            telemetry_out[2] = tel.misfit_unnudged;
            telemetry_out[3] = tel.max_grad_diff_vs_cs;
            telemetry_out[4] = tel.recovered_inlet_val;
            telemetry_out[5] = tel.recovered_source_val;
            telemetry_out[6] = tel.recovered_diff_val;
            telemetry_out[7] = tel.elapsed_ms;
            telemetry_out[8] = static_cast<double>(tel.opt_iters);
            telemetry_out[9] = static_cast<double>(tel.converged);
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_verify_stability_resolvent(
    int32_t nx,
    int32_t ny,
    int32_t nz,
    double theta_damp,
    double omega_target,
    double* telemetry_out) {
    if (nx < 2 || ny < 2 || nz < 2) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        cfd_solver::cda::StabilityResolventTelemetry tel{};
        cfd_solver::cda::verify_stability_resolvent_adjoint(nx, ny, nz, theta_damp, omega_target, &tel);
        if (telemetry_out) {
            telemetry_out[0] = tel.lambda_re;
            telemetry_out[1] = tel.lambda_im;
            telemetry_out[2] = tel.d_sigma_d_theta;
            telemetry_out[3] = tel.d_sigma_d_theta_fd;
            telemetry_out[4] = tel.d_sigma_abs_err;
            telemetry_out[5] = tel.resolvent_gain;
            telemetry_out[6] = tel.d_gain_d_theta;
            telemetry_out[7] = tel.d_gain_d_theta_fd;
            telemetry_out[8] = tel.d_gain_abs_err;
            telemetry_out[9] = tel.biorthog_err;
            telemetry_out[10] = tel.eigen_residual;
            telemetry_out[11] = tel.elapsed_ms;
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_opt_connectivity_eval(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* gamma_bar,
    int32_t mode,
    int32_t max_cg_iters,
    double d_min,
    double d_max,
    double p_interp,
    double ks_rho,
    double phi_limit,
    double cg_tol,
    double* phi_out,
    double* dg_dgamma_out,
    double* tel_out) {
    if (n_cells <= 0 || n_faces <= 0 || !gamma_bar) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto mesh = cfd_solver::opt::build_opt_mesh_view(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, n_patches, patches);
        std::vector<double> gb(gamma_bar, gamma_bar + n_cells);
        cfd_solver::opt::ConnectivityConfig cfg;
        cfg.mode = mode;
        cfg.max_cg_iters = max_cg_iters;
        cfg.d_min = d_min;
        cfg.d_max = d_max;
        cfg.p_interp = p_interp;
        cfg.ks_rho = ks_rho;
        cfg.phi_limit = phi_limit;
        cfg.cg_tol = cg_tol;
        cfd_solver::opt::ConnectivityReport rep{};
        cfd_solver::opt::eval_connectivity(mesh, gb, cfg, phi_out, dg_dgamma_out, &rep);
        if (tel_out) {
            tel_out[0] = static_cast<double>(rep.cg_iters);
            tel_out[1] = static_cast<double>(rep.converged);
            tel_out[2] = rep.rel_res;
            tel_out[3] = rep.phi_max;
            tel_out[4] = rep.phi_ks;
            tel_out[5] = rep.g_conn;
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_opt_connectivity_verify_cs(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* gamma_bar,
    int32_t mode,
    double d_min,
    double d_max,
    double p_interp,
    double ks_rho,
    double phi_limit,
    double* max_diff_out) {
    if (n_cells <= 0 || n_faces <= 0 || !gamma_bar || !max_diff_out) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto mesh = cfd_solver::opt::build_opt_mesh_view(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, n_patches, patches);
        std::vector<double> gb(gamma_bar, gamma_bar + n_cells);
        cfd_solver::opt::ConnectivityConfig cfg;
        cfg.mode = mode;
        cfg.d_min = d_min;
        cfg.d_max = d_max;
        cfg.p_interp = p_interp;
        cfg.ks_rho = ks_rho;
        cfg.phi_limit = phi_limit;
        *max_diff_out = cfd_solver::opt::verify_connectivity_complex_step(mesh, gb, cfg);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_opt_brinkman_sst_eval(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* u_field,
    const double* gamma_bar,
    const double* cfg_doubles,
    const int32_t* cfg_ints,
    double* k_io,
    double* omega_io,
    double* nut_out,
    double* dJ_dgamma_out,
    double* tel_out) {
    if (n_cells <= 0 || n_faces <= 0 || !u_field || !gamma_bar || !k_io || !omega_io) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto mesh = cfd_solver::opt::build_opt_mesh_view(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, n_patches, patches);
        std::vector<double> gb(gamma_bar, gamma_bar + n_cells);
        const auto cfg = unpack_sst_config(cfg_doubles, cfg_ints);
        cfd_solver::opt::BrinkmanSstReport rep{};
        cfd_solver::opt::eval_brinkman_sst_adjoint(
            mesh, u_field, gb, cfg, k_io, omega_io, nut_out, dJ_dgamma_out, &rep);
        if (tel_out) {
            tel_out[0] = static_cast<double>(rep.newton_iters);
            tel_out[1] = static_cast<double>(rep.primal_converged);
            tel_out[2] = static_cast<double>(rep.adjoint_converged);
            tel_out[3] = rep.primal_res;
            tel_out[4] = rep.adjoint_res;
            tel_out[5] = rep.objective;
            tel_out[6] = rep.k_solid_ratio;
            tel_out[7] = rep.omega_solid_ratio;
            tel_out[8] = rep.nut_solid_max;
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_opt_brinkman_sst_verify_cs(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* u_field,
    const double* gamma_bar,
    const double* cfg_doubles,
    const int32_t* cfg_ints,
    double* max_diff_out) {
    if (n_cells <= 0 || n_faces <= 0 || !u_field || !gamma_bar || !max_diff_out) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    try {
        const auto mesh = cfd_solver::opt::build_opt_mesh_view(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, n_patches, patches);
        std::vector<double> gb(gamma_bar, gamma_bar + n_cells);
        const auto cfg = unpack_sst_config(cfg_doubles, cfg_ints);
        *max_diff_out = cfd_solver::opt::verify_brinkman_sst_complex_step(mesh, u_field, gb, cfg);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

}  // extern "C"
