#pragma once

#include "cfd_solver_abi.h"
#include "continuum_models.hpp"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "gpu_linear_solver.hpp"
#include "krylov_advanced.hpp"
#include "linear_solvers.hpp"
#include "turbulence_rans.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

struct FlowExDivergenceState {
    double u_scale_ref = 1.0;
    double p_scale_ref = 1e5;
    double u_div_limit = 1e6;
    double p_div_limit = 1e12;
    double t_min_limit = 1.0;
    double t_max_limit = 1e5;
    int rollback_count = 0;
    bool has_valid_prev = false;
    std::vector<double> ux_good, uy_good, uz_good, p_good, t_good;
    std::vector<double> turb1_good, turb2_good, rho_good, fm_good;
    std::vector<Vec3> uf_good, ubar_good;

    FlowExDivergenceState(const PatchMap& pm, double rho, const double* u_init = nullptr, int64_t n_cells = 0) {
        double p_bc_ref = 0.0;
        for (const auto& pbc : pm.patches) {
            if (pbc.bc_type == BC_INLET_VELOCITY || pbc.bc_type == BC_MOVING_WALL) {
                u_scale_ref = std::max(u_scale_ref, std::hypot(pbc.u_val[0], std::hypot(pbc.u_val[1], pbc.u_val[2])));
            }
            if (pbc.bc_type == BC_OUTLET_PRESSURE) {
                p_bc_ref = std::max(p_bc_ref, std::abs(pbc.p_val));
            }
        }
        if (u_init && n_cells > 0) {
            for (int64_t i = 0; i < n_cells; ++i) {
                const double um = std::hypot(u_init[3 * i + 0], std::hypot(u_init[3 * i + 1], u_init[3 * i + 2]));
                if (std::isfinite(um)) u_scale_ref = std::max(u_scale_ref, um);
            }
        }
        p_scale_ref = std::max({1e5, std::abs(rho) * u_scale_ref * u_scale_ref, p_bc_ref});
        u_div_limit = std::max(1e6, 1e4 * u_scale_ref);
        p_div_limit = std::max(1e12, 1e6 * p_scale_ref);
    }

    bool is_diverged(
        int outer, const std::vector<int32_t>& region, bool stats_finite, double res_u,
        const std::vector<double>& ux, const std::vector<double>& uy, const std::vector<double>& uz,
        const std::vector<double>& p, const std::vector<double>& temp,
        bool check_temp_bounds = false, bool has_transient = false
    ) const noexcept {
        if (!stats_finite) return true;
        double u_max = 0.0, p_abs_max = 0.0;
        for (size_t i = 0; i < ux.size(); ++i) {
            if (region[i] != 0) continue;
            const double um = std::hypot(ux[i], std::hypot(uy[i], uz[i]));
            const double pa = std::abs(p[i]);
            const double tv = temp[i];
            if (!std::isfinite(um) || !std::isfinite(pa) || !std::isfinite(tv)) return true;
            if (check_temp_bounds && (tv < t_min_limit || tv > t_max_limit)) return true;
            u_max = std::max(u_max, um);
            p_abs_max = std::max(p_abs_max, pa);
        }
        if (has_transient && (u_max > 1e2 * u_scale_ref || p_abs_max > 1e5 * p_scale_ref)) return true;
        return (u_max > u_div_limit) || (p_abs_max > p_div_limit) ||
               (outer >= 5 && std::isfinite(res_u) && res_u > 1e4 && u_max > 1e3 * u_scale_ref);
    }

    void snapshot(
        const std::vector<double>& ux, const std::vector<double>& uy, const std::vector<double>& uz,
        const std::vector<double>& p, const std::vector<double>& temp,
        const std::vector<double>& t1, const std::vector<double>& t2,
        const std::vector<double>& rho, const std::vector<double>& fm,
        const std::vector<Vec3>& uf, const std::vector<Vec3>& ub
    ) {
        has_valid_prev = true;
        ux_good = ux; uy_good = uy; uz_good = uz; p_good = p; t_good = temp;
        turb1_good = t1; turb2_good = t2; rho_good = rho; fm_good = fm;
        uf_good = uf; ubar_good = ub;
    }

    void restore(
        std::vector<double>& ux, std::vector<double>& uy, std::vector<double>& uz,
        std::vector<double>& p, std::vector<double>& temp,
        std::vector<double>& t1, std::vector<double>& t2,
        std::vector<double>& rho, std::vector<double>& fm,
        std::vector<Vec3>* uf, std::vector<Vec3>* ub
    ) const {
        if (!has_valid_prev) return;
        ux = ux_good; uy = uy_good; uz = uz_good; p = p_good; temp = t_good;
        t1 = turb1_good; t2 = turb2_good; rho = rho_good; fm = fm_good;
        if (uf) *uf = uf_good;
        if (ub) *ub = ubar_good;
    }
};

inline void write_flow_ex_outputs(
    const FvmMeshLayout& mesh, const std::vector<double>& ux, const std::vector<double>& uy,
    const std::vector<double>& uz, const std::vector<double>& p, const std::vector<double>& temp,
    const std::vector<double>& turb1, const std::vector<double>& turb2,
    const std::vector<double>& rho_cell, const std::vector<double>& face_mass,
    double* u_io, double* p_io, double* t_io, double* turb_io, double* rho_io, double* face_mass_out
) {
    const size_t nc = ux.size();
    for (size_t i = 0; i < nc; ++i) {
        u_io[3 * i + 0] = ux[i]; u_io[3 * i + 1] = uy[i]; u_io[3 * i + 2] = uz[i];
        p_io[i] = p[i];
        if (t_io) t_io[i] = temp[i];
        if (turb_io) { turb_io[2 * i + 0] = turb1[i]; turb_io[2 * i + 1] = turb2[i]; }
        if (rho_io) rho_io[i] = rho_cell[i];
    }
    if (face_mass_out) {
        for (int64_t f = 0; f < mesh.n_faces; ++f) {
            face_mass_out[mesh.faces.orig_face_id[static_cast<size_t>(f)]] = face_mass[static_cast<size_t>(f)];
        }
    }
}

inline double bounded_linear_upwind_dc(
    double m_orig,
    double phi_p,
    double phi_n,
    const Vec3& grad_p,
    const Vec3& grad_n,
    const Vec3& xf_minus_xp,
    const Vec3& xf_minus_xn,
    double blend = 1.0
) noexcept {
    const double w = std::clamp(blend, 0.0, 1.0);
    if (w <= 0.0) return 0.0;
    const double phi_upw = (m_orig >= 0.0) ? phi_p : phi_n;
    const double phi_lu = (m_orig >= 0.0)
        ? (phi_p + dot(grad_p, xf_minus_xp))
        : (phi_n + dot(grad_n, xf_minus_xn));
    const double phi_ho = std::clamp(phi_lu, std::min(phi_p, phi_n), std::max(phi_p, phi_n));
    return w * m_orig * (phi_ho - phi_upw);
}

inline void snapshot_corrected_face_vel(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& rho_cell,
    const std::vector<double>& face_mass,
    const std::vector<Vec3>& u_bar_curr,
    std::vector<Vec3>& u_face_prev,
    std::vector<Vec3>& u_bar_prev,
    int64_t f
) noexcept {
    const size_t sf = static_cast<size_t>(f);
    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
    const Vec3 s_f = mesh.farea(f);
    const double s2 = std::max(norm2(s_f), 1e-30);
    const double smag = std::sqrt(s2);
    const Vec3 n_unit = s_f / smag;
    const double beta = mesh.faces.beta[sf];
    const double rho_f = (nb >= 0) ? (rho_cell[pn] * (1.0 - beta) + rho_cell[nb] * beta) : rho_cell[pn];
    Vec3 ub_corr = u_bar_curr[sf];
    if (nb >= 0 && region[pn] == 0 && region[nb] == 0) {
        ub_corr = Vec3{ux[pn], uy[pn], uz[pn]} * (1.0 - beta) + Vec3{ux[nb], uy[nb], uz[nb]} * beta;
    } else if (nb < 0 && region[pn] == 0) {
        const int32_t pi = mesh.faces.patch_idx[sf];
        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
            ub_corr = Vec3{ux[pn], uy[pn], uz[pn]};
        }
    }
    const double u_n_corr = face_mass[sf] / std::max(rho_f * smag, 1e-30);
    u_face_prev[sf] = (ub_corr - n_unit * dot(ub_corr, n_unit)) + n_unit * u_n_corr;
    u_bar_prev[sf] = ub_corr;
}

inline double compute_max_courant(
    const FvmMeshLayout& mesh,
    const std::vector<int32_t>& region,
    const std::vector<double>& rho_cell,
    const std::vector<double>& face_mass,
    double dt
) noexcept {
    double co_max = 0.0;
    const int64_t nc = mesh.n_cells;
    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (region[si] != 0) continue;
        double sum_abs = 0.0;
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            sum_abs += std::abs(face_mass[static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)])]);
        }
        const double co_i = 0.5 * sum_abs * dt / std::max(rho_cell[si] * mesh.volume[si], 1e-30);
        if (std::isfinite(co_i)) co_max = std::max(co_max, co_i);
    }
    return co_max;
}

struct FastSimpleCtrl {
    double mom_rel_drop = 0.1, p_rel_drop = 0.1, best_res = 1e30;
    int mom_max_it = 25, p_max_it = 40, stall_cnt = 0;
    bool active = false;
    explicit FastSimpleCtrl(bool fast) : active(fast) {
        if (!fast) { mom_rel_drop = 0.0; p_rel_drop = 0.0; mom_max_it = 400; p_max_it = 250; }
    }
    void update(int outer, double res_u, double res_p, double tol_rel) noexcept {
        if (!active) return;
        const double r = std::max(res_u, res_p);
        if (!std::isfinite(r)) return;
        if (r < 0.95 * best_res) { best_res = r; stall_cnt = 0; }
        else if (outer >= 25) { ++stall_cnt; }
        if (stall_cnt >= 40) {
            mom_rel_drop = 0.005; mom_max_it = 120; p_rel_drop = 0.005; p_max_it = 150;
        } else if (stall_cnt >= 15 || (r < 5e-3 && tol_rel < 1e-4 && outer >= 60)) {
            mom_rel_drop = std::min(mom_rel_drop, 0.02); mom_max_it = std::max(mom_max_it, 60);
            p_rel_drop = std::min(p_rel_drop, 0.02); p_max_it = std::max(p_max_it, 100);
        }
    }
};

inline void apply_flow_ex_anderson(
    linear::AndersonAccelerator& anderson,
    const std::vector<int32_t>& region,
    double rho,
    bool include_temp,
    const std::vector<double>& ux_prev,
    const std::vector<double>& uy_prev,
    const std::vector<double>& uz_prev,
    const std::vector<double>& p_prev,
    const std::vector<double>& t_prev,
    std::vector<double>& ux,
    std::vector<double>& uy,
    std::vector<double>& uz,
    std::vector<double>& p,
    std::vector<double>& temp
) {
    const size_t nc = ux.size();
    const size_t stride = include_temp ? 5 : 4;
    std::vector<double> xk(nc * stride), gk_v(nc * stride), inv_sc(nc * stride, 1.0);
    // Preserve exact original umax/pmax scaling when isothermal (zero regression on FAIR-01/FAIR-03/SST).
    double umax = 1.0, pmax = 1.0, t_min = 1e30, t_max = -1e30;
    for (size_t i = 0; i < nc; ++i) {
        umax = std::max(umax, std::hypot(ux[i], std::hypot(uy[i], uz[i])));
        pmax = std::max(pmax, std::abs(p[i]));
        if (include_temp && region[i] == 0) {
            t_min = std::min(t_min, temp[i]);
            t_max = std::max(t_max, temp[i]);
        }
    }
    const double inv_u = 1.0 / umax;
    const double inv_p = 1.0 / std::max(pmax, rho * umax * umax);
    const double inv_t = (include_temp && t_max >= t_min) ? (1.0 / std::max(t_max - t_min, 1.0)) : 1.0;
    for (size_t i = 0; i < nc; ++i) {
        const size_t base = i * stride;
        xk[base + 0] = ux_prev[i]; gk_v[base + 0] = ux[i]; inv_sc[base + 0] = inv_u;
        xk[base + 1] = uy_prev[i]; gk_v[base + 1] = uy[i]; inv_sc[base + 1] = inv_u;
        xk[base + 2] = uz_prev[i]; gk_v[base + 2] = uz[i]; inv_sc[base + 2] = inv_u;
        xk[base + 3] = p_prev[i];  gk_v[base + 3] = p[i];  inv_sc[base + 3] = inv_p;
        if (include_temp) {
            xk[base + 4] = t_prev[i]; gk_v[base + 4] = temp[i]; inv_sc[base + 4] = inv_t;
        }
    }
    const auto xm = anderson.step_scaled(xk, gk_v, inv_sc.data());
    for (size_t i = 0; i < nc; ++i) {
        if (region[i] != 0) continue;
        const size_t base = i * stride;
        ux[i] = xm[base + 0];
        uy[i] = xm[base + 1];
        uz[i] = xm[base + 2];
        p[i] = xm[base + 3];
        if (include_temp) temp[i] = xm[base + 4];
    }
}

inline Vec3 face_k_corr(const FvmMeshLayout& mesh, int64_t f) noexcept {
    if (!mesh.is_corrected(f)) return {0.0, 0.0, 0.0};
    const size_t ci = static_cast<size_t>(mesh.correction_index(f));
    return {mesh.corr.kx[ci], mesh.corr.ky[ci], mesh.corr.kz[ci]};
}

// OpenFOAM limitedSnGrad ("limited corrected 0.5"): bounds explicit non-orthogonal cross-diffusion
// flux |gamma * (k_corr . grad_f)| <= (psi / (1 - psi)) * |gamma * alpha_f * (phi_n - phi_p)|.
inline double limited_nonorth_flux(
    double gamma_f,
    double alpha_f,
    double dphi_pn,
    const Vec3& grad_f,
    const Vec3& k_corr,
    double limit_coeff = 0.5
) noexcept {
    const double raw = gamma_f * dot(grad_f, k_corr);
    if (raw == 0.0) return 0.0;
    const double psi = std::clamp(limit_coeff, 0.0, 0.99);
    const double factor = psi / (1.0 - psi);
    const double mag_lim = factor * std::abs(gamma_f * alpha_f * dphi_pn);
    return std::clamp(raw, -mag_lim, mag_lim);
}

inline double effective_alpha(const FvmMeshLayout& mesh, int64_t f, bool implicit_wls) noexcept {
    const size_t sf = static_cast<size_t>(f);
    const double base = mesh.faces.alpha[sf];
    if (!implicit_wls) return base;
    const double s_mag = std::max(mesh.faces.area_mag[sf], 1e-30);
    const double k_ratio = norm(face_k_corr(mesh, f)) / s_mag;
    if (k_ratio <= 0.35) return base;
    // Stabilized over-relaxed implicit diffusion for high-skewness faces (theta_f > 20-40 deg)
    const double cos_est = std::clamp(1.0 / std::sqrt(1.0 + k_ratio * k_ratio), 0.35, 1.0);
    return base / cos_est;
}

inline std::vector<double> compute_wall_distance(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const double* wall_dist_in
) {
    const size_t nc = static_cast<size_t>(mesh.n_cells);
    std::vector<double> wd(nc, 1.0);
    if (wall_dist_in) {
        for (size_t i = 0; i < nc; ++i) wd[i] = std::max(std::abs(wall_dist_in[i]), 1e-8);
        return wd;
    }
    std::vector<Vec3> wall_fc;
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        if (mesh.faces.neighbor[sf] >= 0) continue;
        const int32_t pi = mesh.faces.patch_idx[sf];
        if (pi < 0) continue;
        const auto bt = pm.patches[static_cast<size_t>(pi)].bc_type;
        if (bt == BC_WALL_NOSLIP || bt == BC_MOVING_WALL) {
            wall_fc.push_back(mesh.fcenter(f));
        }
    }
    if (wall_fc.empty()) return wd;

    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (mesh.n_cells > 512)
    for (int64_t i = 0; i < mesh.n_cells; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const Vec3 xc = mesh.cell(i);
            double d2_min = 1e30;
            for (const Vec3& wf : wall_fc) {
                d2_min = std::min(d2_min, norm2(xc - wf));
            }
            wd[static_cast<size_t>(i)] = std::max(std::sqrt(d2_min), 1e-8);
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("OpenMP failure in compute_wall_distance");
    return wd;
}

inline linear::SolveReport dispatch_linear_solve(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sparsity,
    const linear::CSR<double>& mat,
    const std::vector<double>& rhs,
    const std::vector<double>* x_init,
    bool is_pressure,
    const SolverConfigC& cfg,
    const SolverExecConfigC* exec_cfg,
    double tol_rel,
    int max_iters,
    const linear::AMG* cached_amg = nullptr,
    double rel_drop = 0.0
) {
    const int backend = exec_cfg ? exec_cfg->backend_mode : BACKEND_CPU_OPENMP;
    const int precond = exec_cfg ? exec_cfg->gpu_precond_mode : GPU_PRECOND_Q6_NEWTON;
    const bool thomas = exec_cfg ? (exec_cfg->enable_thomas_lines != 0) : false;

#ifdef CFD_ENABLE_CUDA
    const bool try_gpu = (backend == BACKEND_CUDA_FP32_AMG || backend == BACKEND_CUDA_FP64 ||
                          (backend == BACKEND_AUTO && mesh.n_cells >= 100000));
    if (try_gpu) {
        std::vector<double> diag(static_cast<size_t>(mesh.n_cells), 1.0);
        std::vector<double> a_on(static_cast<size_t>(mesh.n_faces), 0.0);
        std::vector<double> a_no(static_cast<size_t>(mesh.n_faces), 0.0);
        for (int64_t i = 0; i < mesh.n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            diag[si] = mat.val[static_cast<size_t>(sparsity.diag_pos[si])];
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                if (mesh.faces.neighbor[sf] < 0) continue;
                const double av = mat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])];
                if (mesh.faces.owner[sf] == i) a_on[sf] = av;
                else a_no[sf] = av;
            }
        }
        std::vector<double> xg = x_init ? *x_init : std::vector<double>(static_cast<size_t>(mesh.n_cells), 0.0);
        const int eff_backend = (backend == BACKEND_AUTO) ? BACKEND_CUDA_FP32_AMG : backend;
        int32_t gpu_iters = 0;
        double gpu_res = 1e30;
        double gpu_ms = 0.0;
        const int32_t rc = solve_scalar_linear_gpu_impl(
            mesh, diag.data(), a_on.data(), a_no.data(), rhs.data(), xg.data(),
            precond, eff_backend, thomas, tol_rel, max_iters,
            &gpu_iters, &gpu_res, &gpu_ms
        );
        const double bnorm = std::max(tree_norm(rhs), 1e-30);
        const double rel_res = gpu_res / bnorm;
        if (rc == CFD_SOLVER_OK && std::isfinite(rel_res) && rel_res <= std::max({tol_rel * 10.0, 1e-8, rel_drop})) {
            linear::SolveReport rep{};
            rep.x = std::move(xg);
            rep.iterations = gpu_iters;
            rep.converged = true;
            rep.eta_round = rel_res;
            return rep;
        }
    }
#else
    (void)mesh; (void)sparsity; (void)backend; (void)precond; (void)thomas;
#endif

    if (is_pressure) {
        return linear::solve_pressure_system(mat, rhs, cfg.linear_solver, tol_rel, max_iters, cached_amg, rel_drop);
    }
    if (!cached_amg && rel_drop > 0.0) {
        auto srep = linear::solve_sym_gs(mat, rhs, tol_rel, std::min(max_iters, 16), x_init, rel_drop);
        if (srep.converged && is_all_finite(srep.x)) return srep;
        const auto* seed = is_all_finite(srep.x) ? &srep.x : x_init;
        auto brep = linear::solve_bicgstab(mat, rhs, nullptr, tol_rel, max_iters, seed, rel_drop);
        if (is_all_finite(brep.x)) return brep;
        auto fallback = linear::solve_sym_gs(mat, rhs, tol_rel, 32, x_init, rel_drop);
        if (!std::isfinite(fallback.eta_round)) fallback.eta_round = 1.0;
        return fallback;
    }
    auto brep = linear::solve_bicgstab(mat, rhs, cached_amg, tol_rel, max_iters, x_init, rel_drop);
    if (!is_all_finite(brep.x)) {
        auto fallback = linear::solve_sym_gs(mat, rhs, tol_rel, 32, x_init, rel_drop);
        if (!std::isfinite(fallback.eta_round)) fallback.eta_round = 1.0;
        return fallback;
    }
    return brep;
}

inline void solve_transport_scalar(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sparsity,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const std::vector<double>& face_mass,
    const std::vector<double>& gamma_cell,
    const std::vector<double>& src_diag,
    const std::vector<double>& src_rhs,
    const std::vector<double>& bc_wall_val,
    bool fix_wall_dirichlet,
    double inlet_val,
    double urf,
    double dt_safe,
    bool has_transient,
    const std::vector<double>& rho_cell,
    const std::vector<double>& phi_old_time,
    std::vector<double>& phi_io,
    const SolverConfigC& cfg,
    const SolverExecConfigC* exec_cfg,
    double floor_val,
    int& lin_iters_acc,
    bool fix_wall_cell = false,
    const std::vector<uint8_t>* is_wall_cell = nullptr,
    linear::CSR<double>* work_mat = nullptr
) {
    const int64_t n_cells = mesh.n_cells;
    const size_t nc = static_cast<size_t>(n_cells);
    linear::CSR<double> local_mat;
    linear::CSR<double>& mat = work_mat ? *work_mat : (local_mat = sparsity.create_zero_matrix());
    if (work_mat) std::fill(mat.val.begin(), mat.val.end(), 0.0);
    std::vector<double> rhs(nc, 0.0);

    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n_cells > 1024)
    for (int64_t i = 0; i < n_cells; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0) {
                mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = 1.0;
                rhs[si] = floor_val;
                continue;
            }
            if (fix_wall_cell && is_wall_cell && (*is_wall_cell)[si] != 0) {
                mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = 1.0;
                rhs[si] = std::max(bc_wall_val[si], floor_val);
                continue;
            }
            const double v_i = std::max(mesh.volume[si], 1e-30);
            double div_m_i = 0.0;
            {
                int64_t r0d = 0, r1d = 0;
                mesh.cell_faces.row_bounds(i, r0d, r1d);
                for (int64_t kd = r0d; kd < r1d; ++kd) {
                    const size_t skd = static_cast<size_t>(kd);
                    div_m_i += static_cast<double>(mesh.cell_faces.signs[skd]) * face_mass[static_cast<size_t>(mesh.cell_faces.faces[skd])];
                }
            }
            const double a_time = has_transient ? (rho_cell[si] * v_i / dt_safe) : 0.0;
            double diag_raw = a_time + std::max(src_diag[si], 0.0) + std::max(-div_m_i, 0.0);
            double b_i = a_time * phi_old_time[si] + std::max(src_rhs[si], 0.0);

            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;

                if (other >= 0) {
                    const size_t so = static_cast<size_t>(other);
                    if (region[so] != 0) continue;
                    const double beta = mesh.faces.beta[sf];
                    const double gam_f = harmonic_kappa(gamma_cell[pn], gamma_cell[nb], beta);
                    const double df_diff = gam_f * mesh.faces.alpha[sf];
                    const double mf = sgn * face_mass[sf];
                    diag_raw += df_diff + std::max(mf, 0.0);
                    mat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] = -(df_diff + std::max(-mf, 0.0));
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    const auto bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                    if (bt == BC_INLET_VELOCITY) {
                        const double mf = sgn * face_mass[sf];
                        const double df_diff = gamma_cell[si] * mesh.faces.alpha[sf];
                        const double c_in = df_diff + std::max(-mf, 0.0);
                        diag_raw += df_diff + std::max(mf, 0.0);
                        b_i += c_in * inlet_val;
                    } else if (bt == BC_OUTLET_PRESSURE) {
                        const double mf = sgn * face_mass[sf];
                        diag_raw += std::max(mf, 0.0);
                        b_i -= std::min(mf, 0.0) * phi_io[si];
                    } else if ((bt == BC_WALL_NOSLIP || bt == BC_MOVING_WALL) && fix_wall_dirichlet) {
                        const double df_diff = gamma_cell[si] * mesh.faces.alpha[sf];
                        diag_raw += df_diff;
                        b_i += df_diff * bc_wall_val[si];
                    }
                }
            }
            const double diag_tot = std::max(diag_raw, 1e-30);
            const double diag_rel = diag_tot / urf;
            b_i += (diag_rel - diag_tot) * phi_io[si];
            mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = diag_rel;
            rhs[si] = b_i;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("OpenMP failure in solve_transport_scalar");

    const bool fast_simple = (cfg.coupling_mode == SOLVER_MODE_SIMPLE) && (n_cells >= 512);
    const auto rep = dispatch_linear_solve(
        mesh, sparsity, mat, rhs, &phi_io, false, cfg, exec_cfg,
        1e-8, fast_simple ? 25 : 250, nullptr, fast_simple ? 0.1 : 0.0
    );
    lin_iters_acc += rep.iterations;
    for (size_t i = 0; i < nc; ++i) {
        phi_io[i] = (region[i] == 0) ? std::max(rep.x[i], floor_val) : floor_val;
    }
}

inline void evaluate_wall_law_cells(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& temp,
    const std::vector<double>& rho_cell,
    const std::vector<double>& mu_lam,
    const std::vector<double>& cp_cell,
    const std::vector<double>& kappa_base,
    double pr_t,
    std::vector<double>& wall_omega_val,
    std::vector<double>& wall_mu_t,
    std::vector<double>& wall_h_eff,
    std::vector<uint8_t>& is_wall_cell,
    std::vector<double>* wall_eps_val = nullptr,
    const std::vector<double>* k_cell = nullptr,
    double c_mu_wall = 0.09,
    std::vector<double>* wall_k_prod = nullptr
) {
    const size_t nc = static_cast<size_t>(mesh.n_cells);
    std::vector<int32_t> wall_cnt(nc, 0);
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        if (mesh.faces.neighbor[sf] >= 0) continue;
        const int32_t pi = mesh.faces.patch_idx[sf];
        if (pi < 0) continue;
        const auto& pbc = pm.patches[static_cast<size_t>(pi)];
        if (pbc.bc_type != BC_WALL_NOSLIP && pbc.bc_type != BC_MOVING_WALL) continue;
        const int64_t p_id = mesh.faces.owner[sf];
        const size_t sp = static_cast<size_t>(p_id);
        if (region[sp] != 0) continue;
        const Vec3 s_f = mesh.farea(f);
        const double smag = std::max(mesh.faces.area_mag[sf], 1e-30);
        const Vec3 n_hat = s_f / smag;
        const double yp = std::max(std::abs(dot(mesh.cell(p_id) - mesh.fcenter(f), n_hat)), 1e-8);
        const Vec3 uw = (pbc.bc_type == BC_MOVING_WALL) ? Vec3{pbc.u_val[0], pbc.u_val[1], pbc.u_val[2]} : Vec3{};
        const Vec3 du{ux[sp] - uw.x, uy[sp] - uw.y, uz[sp] - uw.z};
        const Vec3 dut = du - n_hat * dot(du, n_hat);
        const double pr_loc = cp_cell[sp] * mu_lam[sp] / std::max(kappa_base[sp], 1e-12);
        const auto ws = turb::eval_all_yplus_wall(
            rho_cell[sp], mu_lam[sp], cp_cell[sp], pr_loc,
            pr_t > 0.0 ? pr_t : 0.85, norm(dut), yp, temp[sp], pbc.t_val,
            k_cell ? (*k_cell)[sp] : 0.0, c_mu_wall
        );
        const double h_eff = (ws.t_plus > 0.0) ? (rho_cell[sp] * cp_cell[sp] * ws.utau / ws.t_plus) : 0.0;
        if (wall_cnt[sp] == 0) {
            is_wall_cell[sp] = 1;
            wall_omega_val[sp] = ws.omega_wall;
            if (wall_eps_val) (*wall_eps_val)[sp] = ws.eps_wall;
            if (wall_k_prod) (*wall_k_prod)[sp] = ws.k_prod_wall;
            wall_mu_t[sp] = ws.mu_t_wall;
            wall_h_eff[sp] = h_eff;
        } else {
            wall_omega_val[sp] += ws.omega_wall;
            if (wall_eps_val) (*wall_eps_val)[sp] += ws.eps_wall;
            if (wall_k_prod) (*wall_k_prod)[sp] += ws.k_prod_wall;
            wall_mu_t[sp] += ws.mu_t_wall;
            wall_h_eff[sp] += h_eff;
        }
        ++wall_cnt[sp];
    }
    for (size_t i = 0; i < nc; ++i) {
        if (wall_cnt[i] > 1) {
            const double inv_c = 1.0 / static_cast<double>(wall_cnt[i]);
            wall_omega_val[i] *= inv_c;
            if (wall_eps_val) (*wall_eps_val)[i] *= inv_c;
            if (wall_k_prod) (*wall_k_prod)[i] *= inv_c;
            wall_mu_t[i] *= inv_c;
            wall_h_eff[i] *= inv_c;
        }
    }
}

inline void solve_energy_equation(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sparsity,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& p,
    const std::vector<double>& p_old_n,
    const std::vector<double>& t_old_n,
    const std::vector<double>& face_mass,
    const std::vector<double>& rho_cell,
    const std::vector<double>& cp_cell,
    const std::vector<double>& kap_eff,
    const std::vector<double>& mu_eff,
    const std::vector<Vec3>& gux,
    const std::vector<Vec3>& guy,
    const std::vector<Vec3>& guz,
    const std::vector<Vec3>& gp_t,
    const std::vector<uint8_t>& is_wall_cell,
    const std::vector<double>& wall_h_eff,
    bool has_transient,
    double dt_safe,
    double alpha_t,
    const SolverConfigC& cfg,
    const SolverExecConfigC* exec_cfg,
    const SolverThermoConfigC* thermo_cfg,
    std::vector<double>& temp,
    int& total_lin_iters
) {
    const int64_t n_cells = mesh.n_cells;
    const size_t nc = static_cast<size_t>(n_cells);
    linear::CSR<double> emat = sparsity.create_zero_matrix();
    std::vector<double> erhs(nc, 0.0);
    const bool add_visc = thermo_cfg ? (thermo_cfg->enable_viscous_heating != 0) : false;
    const bool add_pwork = thermo_cfg ? (thermo_cfg->enable_pressure_work != 0) : false;

    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        const double v_i = std::max(mesh.volume[si], 1e-30);
        double diag_e = has_transient && region[si] == 0 ? (rho_cell[si] * cp_cell[si] * v_i / dt_safe) : 0.0;
        double b_e = has_transient && region[si] == 0 ? (diag_e * t_old_n[si]) : 0.0;

        if (region[si] == 0) {
            if (add_visc) b_e += continuum::viscous_heating_rate(mu_eff[si], gux[si], guy[si], guz[si]) * v_i;
            if (add_pwork) {
                const double dp_dt = has_transient ? ((p[si] - p_old_n[si]) / dt_safe) : 0.0;
                b_e += (dp_dt + dot(Vec3{ux[si], uy[si], uz[si]}, gp_t[si])) * v_i;
            }
        }

        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const size_t sk = static_cast<size_t>(k);
            const int64_t f = mesh.cell_faces.faces[sk];
            const size_t sf = static_cast<size_t>(f);
            const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            const int64_t other = (pn == i) ? nb : pn;
            if (other >= 0) {
                const double beta = mesh.faces.beta[sf];
                const double cond = harmonic_kappa(kap_eff[pn], kap_eff[nb], beta) * mesh.faces.alpha[sf];
                const double mf_cp = (region[pn] == 0 && region[nb] == 0) ? (sgn * face_mass[sf] * 0.5 * (cp_cell[pn] + cp_cell[nb])) : 0.0;
                // Bounded non-conservative form: div(rho*u*cp*T) - T*div(rho*u*cp)
                // Strictly preserves M-matrix discrete maximum principle even when div_m != 0.
                const double m_in = std::max(-mf_cp, 0.0);
                diag_e += cond + m_in;
                emat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] = -(cond + m_in);
            } else {
                const int32_t pi = mesh.faces.patch_idx[sf];
                if (pi >= 0) {
                    const auto& pbc = pm.patches[static_cast<size_t>(pi)];
                    const double mf_cp = (region[si] == 0) ? (sgn * face_mass[sf] * cp_cell[si]) : 0.0;
                    double cond = kap_eff[si] * mesh.faces.alpha[sf];
                    if ((pbc.bc_type == BC_WALL_NOSLIP || pbc.bc_type == BC_MOVING_WALL) &&
                        is_wall_cell[si] && wall_h_eff[si] > 0.0) {
                        cond = wall_h_eff[si] * mesh.faces.area_mag[sf];
                    }
                    if (pbc.bc_type == BC_OUTLET_PRESSURE) {
                        // Zero-gradient outlet/backflow: mf_cp * (T_i - T_i) = 0 in non-conservative form
                    } else if (pbc.bc_type == BC_INLET_VELOCITY && pbc.t_bc_type == TBC_FIXED_VALUE) {
                        const double m_in = std::max(-mf_cp, 0.0);
                        diag_e += cond + m_in;
                        b_e += (cond + m_in) * pbc.t_val;
                    } else if (pbc.t_bc_type == TBC_FIXED_VALUE) {
                        diag_e += cond;
                        b_e += cond * pbc.t_val;
                    } else if (pbc.t_bc_type == TBC_FIXED_FLUX) {
                        b_e += pbc.q_val * mesh.faces.area_mag[sf];
                    } else if (pbc.t_bc_type == TBC_ROBIN_CHT) {
                        const double ha = pbc.q_val * mesh.faces.area_mag[sf];
                        const double geff = (cond * ha) / std::max(cond + ha, 1e-30);
                        diag_e += geff;
                        b_e += geff * pbc.t_val;
                    }
                }
            }
        }
        const double diag_tot = std::max(diag_e, 1e-30);
        const double diag_rel = diag_tot / alpha_t;
        b_e += (diag_rel - diag_tot) * temp[si];
        emat.val[static_cast<size_t>(sparsity.diag_pos[si])] = diag_rel;
        erhs[si] = b_e;
    }
    const bool fast_simple = (cfg.coupling_mode == SOLVER_MODE_SIMPLE) && (n_cells >= 512);
    const auto erep = dispatch_linear_solve(
        mesh, sparsity, emat, erhs, &temp, false, cfg, exec_cfg,
        1e-10, fast_simple ? 50 : 400, nullptr, fast_simple ? 0.05 : 0.0
    );
    total_lin_iters += erep.iterations;
    temp = erep.x;
}

} // namespace cfd_solver
