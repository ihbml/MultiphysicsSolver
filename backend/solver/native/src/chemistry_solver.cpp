#include "cfd_solver_abi.h"
#include "chemistry_kinetics.hpp"
#include "chemistry_transport.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <vector>

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_step_stiff_chemistry(
    int64_t n_cells,
    int32_t n_species,
    const SolverChemistryConfigC* chem_cfg,
    const double* k_turb_cell,
    const double* eps_turb_cell,
    const double* nu_lam_cell,
    double* y_io,
    double* t_io,
    double* rho_io,
    double* jacobian_fd_err_out,
    SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || !chem_cfg || !y_io || !t_io || !rho_io || !report_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        const auto mech = cfd_solver::chem::get_mechanism(chem_cfg->mechanism_id);
        if (n_species != mech.ns || !(chem_cfg->dt > 0.0)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }

        const bool const_p = (chem_cfg->reactor_mode == CHEM_REACTOR_CONST_P);
        const double P_pa = (chem_cfg->pressure_pa > 0.0) ? chem_cfg->pressure_pa : cfd_solver::chem::kPstd;
        const double rtol = (chem_cfg->rtol > 0.0) ? chem_cfg->rtol : 1e-8;
        const double atol = (chem_cfg->atol > 0.0) ? chem_cfg->atol : 1e-14;
        const int max_sub = (chem_cfg->max_substeps > 0) ? chem_cfg->max_substeps : 5000;
        const double mprk_alpha = (chem_cfg->mprk_alpha >= 0.5) ? chem_cfg->mprk_alpha : 1.0;

        if (jacobian_fd_err_out) {
            *jacobian_fd_err_out = cfd_solver::chem::verify_reactor_jacobian_fd(
                mech, y_io, t_io[0], rho_io[0], const_p
            );
        }

        std::atomic<bool> failed{false};
        std::atomic<int64_t> total_substeps{0};

        #pragma omp parallel for schedule(dynamic, 16) if (n_cells > 64)
        for (int64_t i = 0; i < n_cells; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                const size_t ns = static_cast<size_t>(n_species);
                std::vector<double> Y0(ns), Y1(ns);
                for (size_t k = 0; k < ns; ++k) Y0[k] = std::max(y_io[si * ns + k], 0.0);
                Y1 = Y0;
                double T = t_io[si];
                double rho = rho_io[si];
                if (const_p) rho = P_pa * mech.mean_mw(Y0.data()) / (cfd_solver::chem::kRgas * std::max(T, 200.0));

                // Dormant-cell skip (DLBFoam policy: T < 400 K has negligible Arrhenius rates)
                if (T < 400.0) continue;

                const double T_old = T;
                int sub = 0;
                if (chem_cfg->integrator_mode == CHEM_INT_MPRK22) {
                    sub = cfd_solver::chem::integrate_mprk22(mech, const_p, P_pa, chem_cfg->dt, mprk_alpha, max_sub, Y1, T, rho);
                } else {
                    sub = cfd_solver::chem::integrate_ros3p(mech, const_p, P_pa, chem_cfg->dt, rtol, atol, max_sub, Y1, T, rho);
                }
                total_substeps.fetch_add(sub, std::memory_order_relaxed);

                // Optional EDC / PaSR turbulence-chemistry scaling
                if (chem_cfg->tci_mode != CHEM_TCI_LAMINAR && k_turb_cell && eps_turb_cell) {
                    const double nu_l = nu_lam_cell ? nu_lam_cell[si] : 1.8e-5;
                    // Estimate effective chemical timescale from fuel/temperature change
                    double max_dy = 1e-12;
                    for (size_t k = 0; k < ns; ++k) max_dy = std::max(max_dy, std::abs(Y1[k] - Y0[k]));
                    const double tau_chem = std::clamp(chem_cfg->dt / std::max(max_dy * 10.0, 1e-6), 1e-9, 1.0);
                    const double kappa_tci = cfd_solver::chem::eval_tci_kappa(
                        chem_cfg->tci_mode, k_turb_cell[si], eps_turb_cell[si], nu_l, tau_chem
                    );
                    for (size_t k = 0; k < ns; ++k) Y1[k] = Y0[k] + kappa_tci * (Y1[k] - Y0[k]);
                    T = T_old + kappa_tci * (T - T_old);
                    if (const_p) rho = P_pa * mech.mean_mw(Y1.data()) / (cfd_solver::chem::kRgas * std::max(T, 200.0));
                }

                for (size_t k = 0; k < ns; ++k) y_io[si * ns + k] = Y1[k];
                t_io[si] = T;
                rho_io[si] = rho;
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) return CFD_SOLVER_EXCEPTION_OR_OOM;

        const auto t1 = std::chrono::steady_clock::now();
        *report_out = SolverReportC{};
        report_out->status = CFD_SOLVER_OK;
        report_out->iterations = static_cast<int32_t>(std::min<int64_t>(total_substeps.load(), 1000000000));
        report_out->converged = 1;
        report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        return CFD_SOLVER_OK;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_eval_species_transport_catalysis(
    int64_t n_cells,
    int32_t n_species,
    const SolverChemistryConfigC* chem_cfg,
    const double* y_cell,
    const double* grad_y_cell,
    const double* grad_t_cell,
    const double* t_cell,
    const double* p_cell,
    const double* wall_dn_cell,
    double* mu_mix_out,
    double* d_km_out,
    double* j_diff_out,
    double* y_wall_out,
    double* eta_thiele_out
) {
    try {
        if (n_cells <= 0 || !chem_cfg || !y_cell || !t_cell || !p_cell || !mu_mix_out || !d_km_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        const auto mech = cfd_solver::chem::get_mechanism(chem_cfg->mechanism_id);
        if (n_species != mech.ns) return CFD_SOLVER_INVALID_ARGUMENT;

        const size_t ns = static_cast<size_t>(n_species);
        const bool soret = (chem_cfg->enable_soret != 0);
        const bool cat = (chem_cfg->enable_wall_catalysis != 0);

        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_cells > 256)
        for (int64_t i = 0; i < n_cells; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                const double* y_i = &y_cell[si * ns];
                double* d_i = &d_km_out[si * ns];
                cfd_solver::chem::eval_wilke_hc_transport(mech, y_i, t_cell[si], p_cell[si], mu_mix_out[si], d_i);

                const double rho_i = p_cell[si] * mech.mean_mw(y_i) / (cfd_solver::chem::kRgas * std::max(t_cell[si], 200.0));
                if (j_diff_out && grad_y_cell) {
                    cfd_solver::chem::eval_diffusive_fluxes_with_vc(
                        mech, y_i, &grad_y_cell[si * ns * 3],
                        grad_t_cell ? &grad_t_cell[si * 3] : nullptr,
                        rho_i, t_cell[si], d_i, soret, &j_diff_out[si * ns * 3]
                    );
                }
                if (cat && y_wall_out && wall_dn_cell) {
                    cfd_solver::chem::eval_wall_catalysis_robin(
                        mech, y_i, t_cell[si], rho_i, d_i, wall_dn_cell[si],
                        chem_cfg->wall_washcoat_thickness, chem_cfg->wall_tortuosity,
                        &y_wall_out[si * ns],
                        eta_thiele_out ? &eta_thiele_out[si * ns] : nullptr
                    );
                }
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        return failed.load() ? CFD_SOLVER_EXCEPTION_OR_OOM : CFD_SOLVER_OK;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

} // extern "C"
