// Phase 3F C-ABI Entry Points: 3D Cell-Centered Solid-FVM, Partitioned FSI
// (IQN-ILS / Wendland-C2 RBF / Simpson-BDF2-DGCL), Monolithic Eulerian
// Log-Conformation FSI, and Turbomachinery Rodrigues / 2*pi-AMI / Skew-HB.

#include "cfd_solver_abi.h"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "fsi_ale_coupled.hpp"
#include "fsi_ale_eulerian.hpp"
#include "fvm_mesh_layout.hpp"
#include "solid_fvm.hpp"
#include "turbomachinery_ami_hb.hpp"

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_run_solid_fvm(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const int32_t* bc_type_face,
    const double* bc_val_face,
    const double* t_cell,
    double* u_io,
    double* v_io,
    double* a_io,
    double* sigma_out,
    const SolverSolidConfigC* solid_cfg,
    SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour || !cell_centres ||
            !cell_volumes || !face_centres || !face_areas || !u_io || !solid_cfg || !report_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!(solid_cfg->young_modulus > 0.0) || !(solid_cfg->poisson_ratio > -1.0 && solid_cfg->poisson_ratio < 0.5)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (solid_cfg->material_model < SOLID_MAT_LINEAR_ELASTIC ||
            solid_cfg->material_model > SOLID_MAT_NEO_HOOKEAN) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }

        std::vector<int32_t> dummy_patch(static_cast<size_t>(n_faces), -1);
        const cfd_solver::FvmMeshLayout mesh = cfd_solver::build_fvm_mesh_layout(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, dummy_patch.data()
        );
        const auto cache = cfd_solver::solid_fsi::build_solid_wls_cache(mesh, bc_type_face, bc_val_face);

        cfd_solver::solid_fsi::SolidMaterial mat;
        mat.E = solid_cfg->young_modulus;
        mat.nu = solid_cfg->poisson_ratio;
        mat.rho = (solid_cfg->rho_solid > 0.0) ? solid_cfg->rho_solid : 7850.0;
        mat.alpha_T = solid_cfg->alpha_thermal;
        if (!std::isfinite(mat.alpha_T) || !std::isfinite(solid_cfg->t_ref)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }

        const size_t nc = static_cast<size_t>(n_cells);
        std::vector<double> cell_dT(nc, 0.0);
        if (t_cell) {
            for (size_t c = 0; c < nc; ++c) {
                if (!std::isfinite(t_cell[c])) return CFD_SOLVER_INVALID_ARGUMENT;
                cell_dT[c] = t_cell[c] - solid_cfg->t_ref;
            }
        }

        std::vector<cfd_solver::Vec3> u(nc), v(nc), a(nc);
        for (size_t c = 0; c < nc; ++c) {
            u[c] = {u_io[3 * c + 0], u_io[3 * c + 1], u_io[3 * c + 2]};
            if (v_io) v[c] = {v_io[3 * c + 0], v_io[3 * c + 1], v_io[3 * c + 2]};
            if (a_io) a[c] = {a_io[3 * c + 0], a_io[3 * c + 1], a_io[3 * c + 2]};
        }

        std::vector<cfd_solver::solid_fsi::Mat3> sigma_cauchy;
        const auto stats = cfd_solver::solid_fsi::solve_solid_fvm_system(
            mesh, cache, mat, *solid_cfg, cell_dT, u, v, a, sigma_cauchy
        );

        for (size_t c = 0; c < nc; ++c) {
            u_io[3 * c + 0] = u[c].x;
            u_io[3 * c + 1] = u[c].y;
            u_io[3 * c + 2] = u[c].z;
            if (v_io) {
                v_io[3 * c + 0] = v[c].x;
                v_io[3 * c + 1] = v[c].y;
                v_io[3 * c + 2] = v[c].z;
            }
            if (a_io) {
                a_io[3 * c + 0] = a[c].x;
                a_io[3 * c + 1] = a[c].y;
                a_io[3 * c + 2] = a[c].z;
            }
            if (sigma_out) {
                const auto& s = sigma_cauchy[c];
                sigma_out[6 * c + 0] = s(0, 0);
                sigma_out[6 * c + 1] = s(1, 1);
                sigma_out[6 * c + 2] = s(2, 2);
                sigma_out[6 * c + 3] = s(0, 1);
                sigma_out[6 * c + 4] = s(0, 2);
                sigma_out[6 * c + 5] = s(1, 2);
            }
        }

        const auto t1 = std::chrono::steady_clock::now();
        *report_out = SolverReportC{};
        report_out->status = CFD_SOLVER_OK;
        report_out->iterations = stats.newton_iters;
        report_out->converged = stats.converged ? 1 : 0;
        report_out->n_seg0_fast = mesh.n_seg0();
        report_out->n_seg1_corr = mesh.n_seg1();
        report_out->n_seg2_halo_fast = mesh.n_seg2();
        report_out->n_seg3_halo_corr = mesh.n_seg3();
        report_out->residual_u = stats.rel_res;
        report_out->residual_p = stats.min_det_F;
        report_out->max_continuity_err = stats.max_sym_tang_err;
        report_out->linear_iters_total = stats.linear_iters;
        report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_run_fsi_ale_step(
    int32_t n_fluid_pts,
    int32_t n_solid_pts,
    const double* solid_pts,
    const double* fluid_pts,
    const double* u_solid_in,
    const double* f_fluid_in,
    double* u_fluid_out,
    double* f_solid_out,
    int32_t n_tri_faces,
    const int32_t* tri_n0,
    const int32_t* tri_n1,
    const int32_t* tri_n2,
    const double* pts_old,
    const double* pts_new,
    const double* dV_prev,
    double* dV_curr_out,
    double* vdot_bdf2_out,
    int32_t n_iqn_dof,
    const double* iqn_x_in,
    const double* iqn_r_in,
    int32_t n_iqn_hist,
    const double* iqn_v_hist,
    const double* iqn_w_hist,
    double* iqn_x_out,
    const SolverFsiConfigC* fsi_cfg,
    double* metrics_out
) {
    try {
        if (!fsi_cfg || n_fluid_pts < 0 || n_solid_pts < 0 || n_tri_faces < 0 ||
            n_iqn_dof < 0 || n_iqn_hist < 0) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }

        cfd_solver::solid_fsi::RbfTransferMetrics rbf_m;
        if (n_fluid_pts > 0 && n_solid_pts > 0) {
            rbf_m = cfd_solver::solid_fsi::eval_dual_conservative_rbf(
                n_fluid_pts, n_solid_pts, solid_pts, fluid_pts,
                u_solid_in, f_fluid_in, fsi_cfg->rbf_radius, u_fluid_out, f_solid_out
            );
        }

        double total_dv = 0.0;
        if (n_tri_faces > 0) {
            const double dt = (fsi_cfg->dt > 0.0) ? fsi_cfg->dt : 1.0;
            total_dv = cfd_solver::solid_fsi::eval_simpson_bdf2_dgcl(
                n_tri_faces, tri_n0, tri_n1, tri_n2, pts_old, pts_new,
                dV_prev, dt, dV_curr_out, vdot_bdf2_out
            );
        }

        int32_t iqn_rank = 0;
        if (n_iqn_dof > 0) {
            iqn_rank = cfd_solver::solid_fsi::eval_iqn_ils_or_aitken_step(
                n_iqn_dof, iqn_x_in, iqn_r_in, n_iqn_hist,
                iqn_v_hist, iqn_w_hist, *fsi_cfg, iqn_x_out
            );
        }

        if (metrics_out) {
            metrics_out[0] = rbf_m.force_err;
            metrics_out[1] = rbf_m.work_err;
            metrics_out[2] = total_dv;
            metrics_out[3] = static_cast<double>(iqn_rank);
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_step_eulerian_fsi_logconf(
    int64_t n_cells,
    const double* grad_u_cell,
    const int32_t* solid_mask,
    double* psi_io,
    double* b_out,
    double* tau_out,
    const SolverFsiConfigC* fsi_cfg,
    double* min_eig_b_out
) {
    try {
        if (n_cells <= 0 || !grad_u_cell || !solid_mask || !psi_io || !b_out || !tau_out || !fsi_cfg) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!(fsi_cfg->dt >= 0.0) || !std::isfinite(fsi_cfg->dt) || !std::isfinite(fsi_cfg->shear_modulus)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        const double min_eig = cfd_solver::solid_fsi::step_eulerian_logconf_cells(
            n_cells, grad_u_cell, solid_mask, psi_io, b_out, tau_out, *fsi_cfg
        );
        if (min_eig_b_out) *min_eig_b_out = min_eig;
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_eval_turbomachinery_ami_hb(
    const double* omega_axis,
    double theta_rad,
    double* t_nb_4x4_out,
    int32_t n_rotor,
    const double* rotor_theta0,
    const double* rotor_theta1,
    int32_t n_stator,
    const double* stator_theta0,
    const double* stator_theta1,
    double* ami_weights_out,
    int32_t n_harmonics,
    double hb_omega,
    double* hb_e_mat_out
) {
    try {
        if (n_rotor < 0 || n_stator < 0 || n_harmonics < 0 ||
            !std::isfinite(theta_rad) || !std::isfinite(hb_omega)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (t_nb_4x4_out) {
            if (!omega_axis) return CFD_SOLVER_INVALID_ARGUMENT;
            cfd_solver::solid_fsi::eval_rodrigues_4x4(omega_axis, theta_rad, t_nb_4x4_out);
        }
        if (ami_weights_out && n_rotor > 0 && n_stator > 0) {
            cfd_solver::solid_fsi::eval_ami_periodic_weights(
                n_rotor, rotor_theta0, rotor_theta1,
                n_stator, stator_theta0, stator_theta1,
                theta_rad, ami_weights_out
            );
        }
        if (hb_e_mat_out && n_harmonics > 0) {
            cfd_solver::solid_fsi::eval_hb_skew_matrix(n_harmonics, hb_omega, hb_e_mat_out);
        }
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_run_fsi_2way_step(
    int64_t n_f_cells, int64_t n_f_faces, int64_t n_f_pts,
    const int64_t* f_owner, const int64_t* f_neighbour,
    const int64_t* f_face_pts_off, const int64_t* f_face_pts,
    const double* f_pts_ref, const double* f_pts_prev, double* f_pts_curr_io,
    const int32_t* f_face_patch, int32_t n_f_patches, const SolverPatchBcC* f_patches,
    const int32_t* f_pt_bc_type,
    const double* f_u_old, const double* f_vol_old, const double* f_dV_prev,
    double* f_u_io, double* f_p_io, double* f_vol_curr_out, double* f_dV_curr_out,
    double* f_phi_fluid_io, double* f_phi_mesh_out,
    int64_t n_s_cells, int64_t n_s_faces,
    const int64_t* s_owner, const int64_t* s_neighbour,
    const double* s_cell_centres, const double* s_cell_volumes,
    const double* s_face_centres, const double* s_face_areas,
    const int32_t* s_bc_type_face, const double* s_bc_val_face,
    int32_t n_s_fsi_faces, const int64_t* s_fsi_face_ids,
    double* s_u_io, double* s_v_io, double* s_a_io, double* s_sigma_out,
    int32_t step_index, int32_t fsi_patch_id,
    const SolverConfigC* flow_cfg, const SolverSolidConfigC* solid_cfg, const SolverFsiConfigC* fsi_cfg,
    double* metrics_out, SolverReportC* report_out
) {
    try {
        return cfd_solver::solid_fsi::run_fsi_2way_step_impl(
            n_f_cells, n_f_faces, n_f_pts, f_owner, f_neighbour, f_face_pts_off, f_face_pts,
            f_pts_ref, f_pts_prev, f_pts_curr_io, f_face_patch, n_f_patches, f_patches,
            f_pt_bc_type, f_u_old, f_vol_old, f_dV_prev, f_u_io, f_p_io,
            f_vol_curr_out, f_dV_curr_out, f_phi_fluid_io, f_phi_mesh_out,
            n_s_cells, n_s_faces, s_owner, s_neighbour, s_cell_centres, s_cell_volumes,
            s_face_centres, s_face_areas, s_bc_type_face, s_bc_val_face,
            n_s_fsi_faces, s_fsi_face_ids, s_u_io, s_v_io, s_a_io, s_sigma_out,
            step_index, fsi_patch_id, flow_cfg, solid_cfg, fsi_cfg, metrics_out, report_out
        );
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::domain_error&) {
        return CFD_SOLVER_DIVERGED;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

}  // extern "C"
