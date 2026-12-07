#include "acoustics_fwh.hpp"
#include "acoustics_helmholtz.hpp"
#include "cfd_solver_abi.h"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "linear_solvers.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <vector>

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_run_acoustics_helmholtz(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* rho_cell,
    const double* c_cell,
    const double* src_re,
    const double* src_im,
    const int32_t* patch_bc_type,
    const double* patch_bc_re,
    const double* patch_bc_im,
    const double* pml_box_inner,
    const double* k_turb_cell,
    const double* eps_turb_cell,
    const SolverAcousticsConfigC* ac_cfg,
    double* p_re_out,
    double* p_im_out,
    double* gorkov_u_out,
    double* f_rad_out,
    double* proudman_pa_out,
    SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour || !cell_centres ||
            !cell_volumes || !face_centres || !face_areas || !ac_cfg || !p_re_out || !p_im_out || !report_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!(ac_cfg->omega_rad_s > 0.0) || !(ac_cfg->rho0 > 0.0) || !(ac_cfg->c0 > 0.0)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }

        std::vector<int32_t> dummy_patch(static_cast<size_t>(n_faces), -1);
        const cfd_solver::FvmMeshLayout mesh = cfd_solver::build_fvm_mesh_layout(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, dummy_patch.data()
        );
        const cfd_solver::linear::SparsityMap sp = cfd_solver::linear::build_cell_sparsity(mesh);

        cfd_solver::acoustics::Bsr2Matrix a_mat, csl_mat;
        std::vector<double> rhs;
        cfd_solver::acoustics::assemble_helmholtz_bsr2(
            mesh, sp, rho_cell, c_cell, src_re, src_im,
            patch_bc_type, patch_bc_re, patch_bc_im, pml_box_inner,
            *ac_cfg, 0.0, a_mat, &rhs
        );

        const double beta_csl = (ac_cfg->csl_beta > 0.0) ? ac_cfg->csl_beta : 0.5;
        if (ac_cfg->precond_mode != ACOUSTICS_PRECOND_JACOBI) {
            cfd_solver::acoustics::assemble_helmholtz_bsr2(
                mesh, sp, rho_cell, c_cell, nullptr, nullptr,
                patch_bc_type, nullptr, nullptr, pml_box_inner,
                *ac_cfg, beta_csl, csl_mat, nullptr
            );
        }

        cfd_solver::acoustics::Bsr2Precond precond;
        precond.build(
            ac_cfg->precond_mode == ACOUSTICS_PRECOND_JACOBI ? a_mat : csl_mat,
            ac_cfg->precond_mode
        );

        std::vector<double> sol;
        const int32_t max_it = (ac_cfg->max_iters > 0) ? ac_cfg->max_iters : 400;
        const int32_t rst_m = (ac_cfg->restart_m > 0) ? ac_cfg->restart_m : 30;
        const double tol = (ac_cfg->tol_rel > 0.0) ? ac_cfg->tol_rel : 1e-9;
        const auto stats = cfd_solver::acoustics::solve_bsr2_fgmres(a_mat, precond, rhs, sol, max_it, rst_m, tol);

        std::vector<double> p_re(static_cast<size_t>(n_cells));
        std::vector<double> p_im(static_cast<size_t>(n_cells));
        for (int64_t i = 0; i < n_cells; ++i) {
            p_re[static_cast<size_t>(i)] = sol[static_cast<size_t>(2 * i + 0)];
            p_im[static_cast<size_t>(i)] = sol[static_cast<size_t>(2 * i + 1)];
            p_re_out[i] = p_re[static_cast<size_t>(i)];
            p_im_out[i] = p_im[static_cast<size_t>(i)];
        }

        // Optional Gor'kov acoustic radiation potential U and force F_rad = -grad(U)
        if (gorkov_u_out || f_rad_out) {
            auto neumann_bc = [](int64_t, double v, double& ov) -> cfd_solver::ops::ScalarBcKind {
                ov = v;
                return cfd_solver::ops::ScalarBcKind::empty;
            };
            const auto gp_re = cfd_solver::ops::compute_gradients_wls(mesh, p_re, neumann_bc);
            const auto gp_im = cfd_solver::ops::compute_gradients_wls(mesh, p_im, neumann_bc);
            const double a_rad = (ac_cfg->particle_radius > 0.0) ? ac_cfg->particle_radius : 1e-5;
            const double rho_p = (ac_cfg->rho_particle > 0.0) ? ac_cfg->rho_particle : 1050.0;
            const double c_p = (ac_cfg->c_particle > 0.0) ? ac_cfg->c_particle : 2350.0;
            std::vector<double> u_gork(static_cast<size_t>(n_cells), 0.0);
            for (int64_t i = 0; i < n_cells; ++i) {
                const size_t si = static_cast<size_t>(i);
                const double rho_i = rho_cell ? rho_cell[si] : ac_cfg->rho0;
                const double c_i = c_cell ? c_cell[si] : ac_cfg->c0;
                const double p_abs2 = p_re[si] * p_re[si] + p_im[si] * p_im[si];
                const double gp_abs2 = cfd_solver::norm2(gp_re[si]) + cfd_solver::norm2(gp_im[si]);
                const double v_abs2 = gp_abs2 / (ac_cfg->omega_rad_s * ac_cfg->omega_rad_s * rho_i * rho_i);
                u_gork[si] = cfd_solver::acoustics::gorkov_potential_phasor(
                    a_rad, rho_i, c_i, rho_p, c_p, p_abs2, v_abs2
                );
                if (gorkov_u_out) gorkov_u_out[si] = u_gork[si];
            }
            if (f_rad_out) {
                const auto gu = cfd_solver::ops::compute_gradients_wls(mesh, u_gork, neumann_bc);
                for (int64_t i = 0; i < n_cells; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    f_rad_out[3 * si + 0] = -gu[si].x;
                    f_rad_out[3 * si + 1] = -gu[si].y;
                    f_rad_out[3 * si + 2] = -gu[si].z;
                }
            }
        }

        // Optional Proudman RANS broadband acoustic power
        if (proudman_pa_out && k_turb_cell && eps_turb_cell) {
            for (int64_t i = 0; i < n_cells; ++i) {
                const size_t si = static_cast<size_t>(i);
                const double rho_i = rho_cell ? rho_cell[si] : ac_cfg->rho0;
                const double c_i = c_cell ? c_cell[si] : ac_cfg->c0;
                proudman_pa_out[si] = cfd_solver::acoustics::proudman_acoustic_power(
                    rho_i, c_i, k_turb_cell[si], eps_turb_cell[si]
                );
            }
        }

        const auto t1 = std::chrono::steady_clock::now();
        *report_out = SolverReportC{};
        report_out->status = CFD_SOLVER_OK;
        report_out->iterations = stats.iterations;
        report_out->converged = stats.converged ? 1 : 0;
        report_out->residual_p = stats.rel_res;
        report_out->linear_iters_total = stats.iterations;
        report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        return CFD_SOLVER_OK;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_eval_fwh_farassat1a(
    int32_t n_patches,
    int32_t n_times,
    int32_t n_observers,
    const double* times,
    const double* patch_pos,
    const double* patch_normal,
    const double* patch_area,
    const double* patch_vel_surf,
    const double* patch_vel_fluid,
    const double* patch_rho,
    const double* patch_p,
    int32_t permeable,
    const double* observer_pos,
    int32_t n_obs_times,
    const double* obs_times,
    const SolverAcousticsConfigC* ac_cfg,
    double* p_thickness_out,
    double* p_loading_out,
    double* oaspl_db_out,
    int32_t n_third_oct,
    const double* third_oct_fc,
    double* third_oct_spl_out
) {
    try {
        if (n_patches <= 0 || n_times < 2 || n_observers <= 0 || n_obs_times <= 0 ||
            !times || !patch_pos || !patch_normal || !patch_area || !patch_p ||
            !observer_pos || !obs_times || !ac_cfg || !p_thickness_out || !p_loading_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        const double c0 = (ac_cfg->c0 > 0.0) ? ac_cfg->c0 : 343.0;
        const double rho0 = (ac_cfg->rho0 > 0.0) ? ac_cfg->rho0 : 1.225;
        const double p_ref = (ac_cfg->p_ref > 0.0) ? ac_cfg->p_ref : 20e-6;

        for (int32_t t = 1; t < n_times; ++t) {
            if (!(times[t] > times[t - 1])) return CFD_SOLVER_INVALID_ARGUMENT;
        }

        // Build per-frame FwhPatchSample with 2nd-order central (1st-order endpoint) source-time derivatives
        std::vector<std::vector<cfd_solver::acoustics::FwhPatchSample>> frames(
            static_cast<size_t>(n_times),
            std::vector<cfd_solver::acoustics::FwhPatchSample>(static_cast<size_t>(n_patches))
        );
        for (int32_t t = 0; t < n_times; ++t) {
            for (int32_t f = 0; f < n_patches; ++f) {
                const size_t idx = static_cast<size_t>(t) * static_cast<size_t>(n_patches) + static_cast<size_t>(f);
                auto& s = frames[static_cast<size_t>(t)][static_cast<size_t>(f)];
                s.position = {patch_pos[3 * idx + 0], patch_pos[3 * idx + 1], patch_pos[3 * idx + 2]};
                s.normal = {patch_normal[3 * idx + 0], patch_normal[3 * idx + 1], patch_normal[3 * idx + 2]};
                const double nn = cfd_solver::norm(s.normal);
                if (nn > 1e-14) s.normal = s.normal / nn;
                s.area = patch_area[idx];
                if (patch_vel_surf) {
                    s.surface_velocity = {patch_vel_surf[3 * idx + 0], patch_vel_surf[3 * idx + 1], patch_vel_surf[3 * idx + 2]};
                }
                if (patch_vel_fluid) {
                    s.fluid_velocity = {patch_vel_fluid[3 * idx + 0], patch_vel_fluid[3 * idx + 1], patch_vel_fluid[3 * idx + 2]};
                }
                s.rho = patch_rho ? patch_rho[idx] : rho0;
                s.pressure = patch_p[idx];
                s.permeable = (permeable != 0);
            }
        }
        for (int32_t t = 0; t < n_times; ++t) {
            const int32_t tm = std::max<int32_t>(0, t - 1);
            const int32_t tp = std::min<int32_t>(n_times - 1, t + 1);
            const double inv_dt = 1.0 / (times[tp] - times[tm]);
            for (int32_t f = 0; f < n_patches; ++f) {
                auto& s = frames[static_cast<size_t>(t)][static_cast<size_t>(f)];
                const auto& sm = frames[static_cast<size_t>(tm)][static_cast<size_t>(f)];
                const auto& sp = frames[static_cast<size_t>(tp)][static_cast<size_t>(f)];
                s.normal_dot = (sp.normal - sm.normal) * inv_dt;
                s.surface_acceleration = (sp.surface_velocity - sm.surface_velocity) * inv_dt;
                s.fluid_acceleration = (sp.fluid_velocity - sm.fluid_velocity) * inv_dt;
                s.area_dot = (sp.area - sm.area) * inv_dt;
                s.rho_dot = (sp.rho - sm.rho) * inv_dt;
                s.pressure_dot = (sp.pressure - sm.pressure) * inv_dt;
            }
        }

        auto sample_patch = [&](int32_t f, double tau) -> cfd_solver::acoustics::FwhPatchSample {
            const double* it = std::upper_bound(times, times + n_times, tau);
            int32_t j = (it == times + n_times) ? (n_times - 1) : std::max<int32_t>(1, static_cast<int32_t>(it - times));
            const double w = std::clamp((tau - times[j - 1]) / (times[j] - times[j - 1]), 0.0, 1.0);
            return cfd_solver::acoustics::lerp_fwh_patch(
                frames[static_cast<size_t>(j - 1)][static_cast<size_t>(f)],
                frames[static_cast<size_t>(j)][static_cast<size_t>(f)],
                w
            );
        };

        for (int32_t m = 0; m < n_observers; ++m) {
            const cfd_solver::Vec3 mic{observer_pos[3 * m + 0], observer_pos[3 * m + 1], observer_pos[3 * m + 2]};
            std::vector<double> p_tot(static_cast<size_t>(n_obs_times), 0.0);
            for (int32_t ot = 0; ot < n_obs_times; ++ot) {
                const double tobs = obs_times[ot];
                double pt_sum = 0.0, pl_sum = 0.0;
                for (int32_t f = 0; f < n_patches; ++f) {
                    double lo = times[0], hi = times[n_times - 1];
                    auto arrival = [&](double tau) -> double {
                        return tau + cfd_solver::norm(mic - sample_patch(f, tau).position) / c0;
                    };
                    if (tobs < arrival(lo) || tobs > arrival(hi)) continue;
                    for (int it = 0; it < 60; ++it) {
                        const double mid = 0.5 * (lo + hi);
                        if (arrival(mid) > tobs) hi = mid;
                        else lo = mid;
                    }
                    const auto pp = cfd_solver::acoustics::eval_farassat1a_patch(
                        sample_patch(f, 0.5 * (lo + hi)), mic, c0, rho0
                    );
                    pt_sum += pp.thickness;
                    pl_sum += pp.loading;
                }
                const size_t oidx = static_cast<size_t>(m) * static_cast<size_t>(n_obs_times) + static_cast<size_t>(ot);
                p_thickness_out[oidx] = pt_sum;
                p_loading_out[oidx] = pl_sum;
                p_tot[static_cast<size_t>(ot)] = pt_sum + pl_sum;
            }
            if ((oaspl_db_out || third_oct_spl_out) && n_obs_times >= 2) {
                const double dt_obs = (obs_times[n_obs_times - 1] - obs_times[0]) / static_cast<double>(n_obs_times - 1);
                cfd_solver::acoustics::compute_oaspl_and_third_octave(
                    p_tot.data(), n_obs_times, dt_obs, p_ref,
                    oaspl_db_out ? &oaspl_db_out[m] : nullptr,
                    n_third_oct, third_oct_fc,
                    third_oct_spl_out ? &third_oct_spl_out[static_cast<size_t>(m) * static_cast<size_t>(std::max(0, n_third_oct))] : nullptr
                );
            }
        }
        return CFD_SOLVER_OK;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

} // extern "C"
