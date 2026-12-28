#pragma once

#include "opt_cpr_precond.hpp"
#include "opt_mesh_view.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <vector>

namespace cfd_solver::opt {

template <typename Scalar>
inline Scalar bilinear_dot(const std::vector<Scalar>& a, const std::vector<Scalar>& b) {
    if constexpr (!kIsComplexV<Scalar>) {
        double s = 0.0;
        const int n = static_cast<int>(a.size());
        #pragma omp parallel for reduction(+ : s) schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) s += a[i] * b[i];
        return s;
    } else {
        Scalar s{0};
        for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
        return s;
    }
}

template <typename Scalar>
inline double real_l2_norm(const std::vector<Scalar>& v) {
    double s = 0.0;
    const int n = static_cast<int>(v.size());
    #pragma omp parallel for reduction(+ : s) schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) {
        const double r = to_real(v[i]);
        s += r * r;
    }
    return std::sqrt(s);
}

template <typename Scalar>
inline double imag_l2_norm(const std::vector<Scalar>& v) {
    if constexpr (!kIsComplexV<Scalar>) {
        (void)v;
        return 0.0;
    } else {
        double s = 0.0;
        for (const auto& x : v) {
            const double im = to_imag(x);
            s += im * im;
        }
        return std::sqrt(s);
    }
}

template <typename Scalar>
inline bool is_converged_residual(const std::vector<Scalar>& r,
                                  double tol_real,
                                  double ref_real,
                                  double ref_imag) {
    const double scale_r = (ref_real > 1e-300) ? ref_real : 1.0;
    if (real_l2_norm(r) > tol_real * scale_r) return false;
    if constexpr (kIsComplexV<Scalar>) {
        const double scale_i = std::max(ref_imag, 1e-30 * scale_r);
        if (imag_l2_norm(r) > tol_real * scale_i) return false;
    }
    return true;
}

template <typename Scalar>
inline void eval_jvp_dual_ws(
    const OptMeshView<OptDual<Scalar>>& dmesh,
    const std::vector<Scalar>& U,
    const std::vector<OptDual<Scalar>>& dgamma,
    const SolverOptBrinkmanConfigC& cfg,
    const std::vector<Scalar>& v,
    std::vector<OptDual<Scalar>>& dU,
    std::vector<OptDual<Scalar>>& dR,
    OptResidualWorkspace<OptDual<Scalar>>& dwk,
    std::vector<Scalar>& jv) {
    const int ndof = static_cast<int>(U.size());
    dU.resize(ndof);
    #pragma omp parallel for schedule(static) if (ndof > 4096)
    for (int i = 0; i < ndof; ++i) dU[i] = OptDual<Scalar>(U[i], v[i]);
    eval_coupled_residual_ws(dmesh, dU, dgamma, cfg, dwk, dR);
    jv.resize(ndof);
    #pragma omp parallel for schedule(static) if (ndof > 4096)
    for (int i = 0; i < ndof; ++i) jv[i] = dR[i].d;
}

template <typename Scalar, typename MatVecFn, typename PrecondFn>
inline bool gmres_solve(
    int n,
    MatVecFn&& matvec,
    PrecondFn&& apply_m_inv,
    const std::vector<Scalar>& rhs,
    std::vector<Scalar>& x,
    double rel_tol,
    int max_iters,
    int restart,
    int* iters_out = nullptr) {
    if (static_cast<int>(x.size()) != n) x.assign(n, Scalar(0));
    std::vector<Scalar> r(n), ax(n), w(n);
    const double rhs_r = real_l2_norm(rhs);
    const double rhs_i = imag_l2_norm(rhs);

    int total_iters = 0;
    const int m_max = std::min(restart, max_iters);
    std::vector<std::vector<Scalar>> V(m_max + 1, std::vector<Scalar>(n, Scalar(0)));
    std::vector<std::vector<Scalar>> Z(m_max, std::vector<Scalar>(n, Scalar(0)));
    std::vector<Scalar> H((m_max + 1) * m_max, Scalar(0));
    std::vector<Scalar> cs(m_max, Scalar(0)), sn(m_max, Scalar(0));
    std::vector<Scalar> g(m_max + 1, Scalar(0));

    while (total_iters < max_iters) {
        matvec(x, ax);
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) r[i] = rhs[i] - ax[i];
        if (is_converged_residual(r, rel_tol, rhs_r, rhs_i)) {
            if (iters_out) *iters_out = total_iters;
            return true;
        }
        const int m = std::min(restart, max_iters - total_iters);
        std::fill(H.begin(), H.end(), Scalar(0));
        std::fill(cs.begin(), cs.end(), Scalar(0));
        std::fill(sn.begin(), sn.end(), Scalar(0));
        std::fill(g.begin(), g.end(), Scalar(0));

        const Scalar beta = cs_sqrt(bilinear_dot(r, r));
        if (std::abs(to_real(beta)) < 1e-300) {
            if (iters_out) *iters_out = total_iters;
            return true;
        }
        const Scalar inv_beta = Scalar(1.0) / beta;
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) V[0][i] = r[i] * inv_beta;
        g[0] = beta;

        int k_done = 0;
        for (int k = 0; k < m; ++k) {
            apply_m_inv(V[k], Z[k]);
            matvec(Z[k], w);
            for (int pass = 0; pass < 2; ++pass) {
                for (int j = 0; j <= k; ++j) {
                    const Scalar hij = bilinear_dot(w, V[j]);
                    H[j * m + k] += hij;
                    const auto& vj = V[j];
                    #pragma omp parallel for schedule(static) if (n > 4096)
                    for (int i = 0; i < n; ++i) w[i] -= hij * vj[i];
                }
            }
            const Scalar h_next = cs_sqrt(bilinear_dot(w, w));
            H[(k + 1) * m + k] = h_next;
            if (std::abs(to_real(h_next)) > 1e-300) {
                const Scalar inv_h = Scalar(1.0) / h_next;
                auto& vk1 = V[k + 1];
                #pragma omp parallel for schedule(static) if (n > 4096)
                for (int i = 0; i < n; ++i) vk1[i] = w[i] * inv_h;
            }
            for (int j = 0; j < k; ++j) {
                const Scalar t = cs[j] * H[j * m + k] + sn[j] * H[(j + 1) * m + k];
                H[(j + 1) * m + k] = -sn[j] * H[j * m + k] + cs[j] * H[(j + 1) * m + k];
                H[j * m + k] = t;
            }
            const Scalar hkk = H[k * m + k];
            const Scalar hk1k = H[(k + 1) * m + k];
            Scalar denom = cs_sqrt(hkk * hkk + hk1k * hk1k);
            if (std::abs(to_real(denom)) < 1e-300) denom = Scalar(1.0);
            cs[k] = hkk / denom;
            sn[k] = hk1k / denom;
            H[k * m + k] = cs[k] * hkk + sn[k] * hk1k;
            H[(k + 1) * m + k] = Scalar(0);
            g[k + 1] = -sn[k] * g[k];
            g[k] = cs[k] * g[k];

            ++total_iters;
            k_done = k + 1;
            const double est_r = std::abs(to_real(g[k + 1]));
            const double est_i = std::abs(to_imag(g[k + 1]));
            const double scale_r = (rhs_r > 1e-300) ? rhs_r : 1.0;
            const double scale_i = std::max(rhs_i, 1e-30 * scale_r);
            if (est_r <= rel_tol * scale_r &&
                (!kIsComplexV<Scalar> || est_i <= rel_tol * scale_i)) {
                break;
            }
        }

        std::vector<Scalar> y(k_done, Scalar(0));
        for (int i = k_done - 1; i >= 0; --i) {
            Scalar s = g[i];
            for (int j = i + 1; j < k_done; ++j) s -= H[i * m + j] * y[j];
            y[i] = s / H[i * m + i];
        }
        for (int k = 0; k < k_done; ++k) {
            const Scalar yk = y[k];
            const auto& zk = Z[k];
            #pragma omp parallel for schedule(static) if (n > 4096)
            for (int i = 0; i < n; ++i) x[i] += yk * zk[i];
        }
        matvec(x, ax);
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) r[i] = rhs[i] - ax[i];
        if (is_converged_residual(r, rel_tol, rhs_r, rhs_i)) {
            if (iters_out) *iters_out = total_iters;
            return true;
        }
    }
    if (iters_out) *iters_out = total_iters;
    return false;
}

template <typename Scalar>
inline std::array<double, 5> compute_component_row_scales(const Block5SparseCSR<Scalar>& j_csr) {
    std::array<double, 5> sum_sq = {0.0, 0.0, 0.0, 0.0, 0.0};
    const int nc = j_csr.n_cells;
    for (int c = 0; c < nc; ++c) {
        const auto& d = j_csr.val[j_csr.diag_ptr[c]];
        for (int m = 0; m < 5; ++m) {
            const double v = to_real(d[m * 5 + m]);
            sum_sq[m] += v * v;
        }
    }
    std::array<double, 5> inv_scale = {1.0, 1.0, 1.0, 1.0, 1.0};
    for (int m = 0; m < 5; ++m) {
        const double rms = std::sqrt(sum_sq[m] / std::max(1, nc));
        inv_scale[m] = (rms > 1e-12) ? (1.0 / rms) : 1.0;
    }
    return inv_scale;
}

struct PrimalSolveStats {
    bool converged = false;
    int newton_iters = 0;
    int gmres_iters = 0;
    double rel_res = 0.0;
};

template <typename Scalar>
inline bool solve_coupled_primal_real_core(
    const OptMeshView<double>& mesh,
    const std::vector<double>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    std::vector<double>& U,
    PrimalSolveStats& stats) {
    const int nc = mesh.n_cells;
    const int ndof = 5 * nc;
    const int max_newton = std::max(1, cfg.max_newton_iters);
    const int max_gmres = std::max(20, cfg.max_gmres_iters);
    const int base_restart = std::max(10, cfg.gmres_restart);
    const int restart = (cfg.alpha_max >= 1e5 && nc <= 4096)
        ? std::max(base_restart, std::min(max_gmres, 180))
        : base_restart;
    const double tol = (cfg.tol_primal > 0.0) ? cfg.tol_primal : 1e-12;

    std::vector<double> R(ndof), y_eq(ndof), dU(ndof), rhs_scaled(ndof), U_try(ndof), R_try(ndof), v_phys(ndof);
    OptResidualWorkspace<double> res_wk;
    OptResidualWorkspace<OptDual<double>> dual_wk;
    std::vector<OptDual<double>> dual_U(ndof), dual_R(ndof);
    Block5SparseCSR<double> j_raw, j_eq;
    Block5Equilibration eq;
    const auto dmesh = mesh.lift_dual<double>();
    std::vector<OptDual<double>> dgamma(nc);
    for (int c = 0; c < nc; ++c) dgamma[c] = OptDual<double>(gamma_bar[c]);

    auto compute_scaled_norms = [&](const std::vector<double>& vec,
                                    double& r_flow, double& r_therm) {
        double rf = 0.0, rt = 0.0;
        for (int c = 0; c < nc; ++c) {
            for (int m = 0; m < 4; ++m) {
                const double vr = vec[5 * c + m];
                rf += vr * vr;
            }
            const double tr = vec[5 * c + 4];
            rt += tr * tr;
        }
        r_flow = std::sqrt(rf);
        r_therm = std::sqrt(rt);
    };

    eval_coupled_residual_ws(mesh, U, gamma_bar, cfg, res_wk, R);
    double r0_flow = 0.0, r0_therm = 0.0;
    compute_scaled_norms(R, r0_flow, r0_therm);
    const double flow_ref = std::max(1.0, r0_flow);
    const double therm_ref = std::max({1.0, r0_therm, std::abs(cfg.cp) * std::max(1.0, std::abs(cfg.t_ref))});

    for (int it = 0; it < max_newton; ++it) {
        if (it > 0) eval_coupled_residual_ws(mesh, U, gamma_bar, cfg, res_wk, R);
        double r_flow = 0.0, r_therm = 0.0;
        compute_scaled_norms(R, r_flow, r_therm);
        const double rel_max = std::max(r_flow / flow_ref, r_therm / therm_ref);

        if (rel_max < tol) {
            stats.converged = true;
            stats.newton_iters += it;
            stats.rel_res = rel_max;
            return true;
        }

        assemble_block_jacobian_d1_fast(mesh, U, gamma_bar, cfg, j_raw);
        eq.build(mesh, U, j_raw, cfg);
        eq.apply_to_bsr(j_raw, j_eq);
        j_eq.factorize_ilu0();

        #pragma omp parallel for schedule(static) if (ndof > 4096)
        for (int i = 0; i < ndof; ++i) rhs_scaled[i] = -eq.Dr[i] * R[i];
        const double r_scaled_norm = real_l2_norm(rhs_scaled);
        y_eq.assign(ndof, 0.0);

        auto matvec = [&](const std::vector<double>& v, std::vector<double>& y) {
            #pragma omp parallel for schedule(static) if (ndof > 4096)
            for (int i = 0; i < ndof; ++i) v_phys[i] = eq.Dc[i] * v[i];
            eval_jvp_dual_ws(dmesh, U, dgamma, cfg, v_phys, dual_U, dual_R, dual_wk, y);
            #pragma omp parallel for schedule(static) if (ndof > 4096)
            for (int i = 0; i < ndof; ++i) y[i] *= eq.Dr[i];
        };

        std::unique_ptr<OptCprPreconditioner> cpr;
        if (nc >= 64) {
            cpr = std::make_unique<OptCprPreconditioner>(j_raw, j_eq, eq, false);
        }
        auto prec = [&](const std::vector<double>& b, std::vector<double>& x) {
            if (cpr) {
                cpr->apply(b, x);
                return;
            }
            j_eq.apply_ilu0(b, x);
        };

        int g_it = 0;
        // Quadratic Eisenstat-Walker near the solution for lower GMRES iterations.
        const double ew_tol = (rel_max < 1e-5) ? (0.01 * rel_max * rel_max) : (0.05 * rel_max);
        const double lin_tol = std::clamp(ew_tol, tol * 0.01, 1e-2);
        const bool g_ok = gmres_solve(ndof, matvec, prec, rhs_scaled, y_eq, lin_tol, max_gmres, restart, &g_it);
        stats.gmres_iters += g_it;

        #pragma omp parallel for schedule(static) if (ndof > 4096)
        for (int i = 0; i < ndof; ++i) dU[i] = eq.Dc[i] * y_eq[i];

        double step = 1.0;
        bool accepted = false;
        for (int ls = 0; ls < 10; ++ls) {
            #pragma omp parallel for schedule(static) if (ndof > 4096)
            for (int i = 0; i < ndof; ++i) U_try[i] = U[i] + step * dU[i];
            eval_coupled_residual_ws(mesh, U_try, gamma_bar, cfg, res_wk, R_try);
            double rn_try_sq = 0.0;
            for (int i = 0; i < ndof; ++i) {
                const double v = eq.Dr[i] * R_try[i];
                rn_try_sq += v * v;
            }
            const double rn_try = std::sqrt(rn_try_sq);
            if (std::isfinite(rn_try) && rn_try < (1.0 - 1e-4 * step) * r_scaled_norm) {
                U.swap(U_try);
                R.swap(R_try);
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) {
            if (!g_ok) {
                stats.newton_iters += it + 1;
                stats.rel_res = rel_max;
                stats.converged = false;
                return false;
            }
            #pragma omp parallel for schedule(static) if (ndof > 4096)
            for (int i = 0; i < ndof; ++i) U[i] += 0.25 * dU[i];
            eval_coupled_residual_ws(mesh, U, gamma_bar, cfg, res_wk, R);
        }
    }

    eval_coupled_residual_ws(mesh, U, gamma_bar, cfg, res_wk, R);
    double r_flow = 0.0, r_therm = 0.0;
    compute_scaled_norms(R, r_flow, r_therm);
    const double rel_final = std::max(r_flow / flow_ref, r_therm / therm_ref);
    stats.newton_iters += max_newton;
    stats.rel_res = rel_final;
    stats.converged = std::isfinite(rel_final) && (rel_final < std::max(tol * 10.0, 1e-10));
    return stats.converged;
}

template <typename Scalar>
inline bool solve_coupled_primal_single(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    std::vector<Scalar>& U,
    PrimalSolveStats& stats) {
    if constexpr (!kIsComplexV<Scalar>) {
        return solve_coupled_primal_real_core<double>(mesh, gamma_bar, cfg, U, stats);
    } else {
        // FP32-safe complex-step Real-Refinement:
        // 1) Solve real primal U_r with equilibrated Two-Stage CPR.
        // 2) Lift U_c = U_r + i*h*U_i, extract O(1) rhs_r = -Im(R(U_c, gamma_c))/h
        //    so FP32-AMG never sees 1e-30 subnormals, and solve in pure double.
        const int nc = mesh.n_cells;
        const int ndof = 5 * nc;
        const auto rmesh = mesh.template cast_scalar<double>();
        std::vector<double> rgamma(nc), U_r(ndof);
        for (int c = 0; c < nc; ++c) rgamma[c] = to_real(gamma_bar[c]);
        for (int i = 0; i < ndof; ++i) U_r[i] = to_real(U[i]);

        bool r_ok = solve_coupled_primal_real_core<double>(rmesh, rgamma, cfg, U_r, stats);
        if (!r_ok && cfg.alpha_max > 1e4) {
            std::vector<double> u_hom(ndof, 0.0);
            for (int c = 0; c < nc; ++c) u_hom[5 * c + 4] = cfg.t_ref;
            PrimalSolveStats hom_s{};
            double a_cur = std::min(1e3, cfg.alpha_max);
            bool hom_ok = true;
            while (hom_ok) {
                SolverOptBrinkmanConfigC sc = cfg;
                sc.alpha_max = a_cur;
                const bool is_final = (a_cur >= cfg.alpha_max * 0.999);
                if (is_final) sc.alpha_max = cfg.alpha_max;
                sc.tol_primal = is_final ? cfg.tol_primal : std::max(cfg.tol_primal, 1e-8);
                PrimalSolveStats step_s{};
                hom_ok = solve_coupled_primal_real_core<double>(rmesh, rgamma, sc, u_hom, step_s);
                hom_s.newton_iters += step_s.newton_iters;
                hom_s.gmres_iters += step_s.gmres_iters;
                hom_s.rel_res = step_s.rel_res;
                hom_s.converged = step_s.converged;
                if (is_final) break;
                a_cur = std::min(a_cur * 20.0, cfg.alpha_max);
            }
            if (hom_ok) {
                U_r.swap(u_hom);
                stats = hom_s;
                r_ok = true;
            }
        }
        if (!r_ok) {
            for (int i = 0; i < ndof; ++i) U[i] = Scalar(U_r[i], 0.0);
            return false;
        }

        // Probe imaginary residual directly so perturbations in gamma_bar, vertex
        // coordinates (shape complex-step), or BCs are all normalized to O(1).
        OptResidualWorkspace<Scalar> res_wk_c;
        std::vector<Scalar> R_c(ndof);
        for (int i = 0; i < ndof; ++i) U[i] = Scalar(U_r[i], 0.0);
        eval_coupled_residual_ws(mesh, U, gamma_bar, cfg, res_wk_c, R_c);
        double h_probe = 0.0;
        for (int i = 0; i < ndof; ++i) {
            h_probe = std::max(h_probe, std::abs(to_imag(R_c[i])));
        }
        if (!(h_probe > 0.0)) {
            return true;
        }

        const int max_gmres = std::max(50, cfg.max_gmres_iters);
        const int base_restart = std::max(10, cfg.gmres_restart);
        const int restart = (cfg.alpha_max >= 1e5 && nc <= 4096)
            ? std::max(base_restart, std::min(max_gmres, 180))
            : base_restart;
        const double lin_tol = std::min(cfg.tol_primal * 0.05, 1e-13);

        Block5SparseCSR<double> j_raw, j_eq;
        Block5Equilibration eq;
        assemble_block_jacobian_d1_fast(rmesh, U_r, rgamma, cfg, j_raw);
        eq.build(rmesh, U_r, j_raw, cfg);
        eq.apply_to_bsr(j_raw, j_eq);
        j_eq.factorize_ilu0();
        std::unique_ptr<OptCprPreconditioner> cpr;
        if (nc >= 64) {
            cpr = std::make_unique<OptCprPreconditioner>(j_raw, j_eq, eq, false);
        }

        const auto dmesh_r = rmesh.template lift_dual<double>();
        std::vector<OptDual<double>> dgamma_r(nc);
        for (int c = 0; c < nc; ++c) dgamma_r[c] = OptDual<double>(rgamma[c]);
        OptResidualWorkspace<OptDual<double>> dual_wk;
        std::vector<OptDual<double>> dual_U(ndof), dual_R(ndof);
        std::vector<double> v_phys(ndof), rhs_eq(ndof), y_eq(ndof), U_i(ndof, 0.0);

        auto matvec_r = [&](const std::vector<double>& v, std::vector<double>& y) {
            #pragma omp parallel for schedule(static) if (ndof > 4096)
            for (int i = 0; i < ndof; ++i) v_phys[i] = eq.Dc[i] * v[i];
            eval_jvp_dual_ws(dmesh_r, U_r, dgamma_r, cfg, v_phys, dual_U, dual_R, dual_wk, y);
            #pragma omp parallel for schedule(static) if (ndof > 4096)
            for (int i = 0; i < ndof; ++i) y[i] *= eq.Dr[i];
        };
        auto prec_r = [&](const std::vector<double>& b, std::vector<double>& x) {
            if (cpr) {
                cpr->apply(b, x);
                return;
            }
            j_eq.apply_ilu0(b, x);
        };

        double ref_rhs = 0.0;
        bool tan_ok = true;
        for (int ref = 0; ref < 3; ++ref) {
            if (ref > 0) eval_coupled_residual_ws(mesh, U, gamma_bar, cfg, res_wk_c, R_c);
            for (int i = 0; i < ndof; ++i) {
                rhs_eq[i] = eq.Dr[i] * (-to_imag(R_c[i]) / h_probe);
            }
            const double rn = real_l2_norm(rhs_eq);
            if (ref == 0) ref_rhs = std::max(rn, 1e-30);
            if (ref > 0 && rn <= std::max(cfg.tol_primal, 1e-12) * ref_rhs) {
                tan_ok = true;
                break;
            }
            y_eq.assign(ndof, 0.0);
            int g_it = 0;
            tan_ok = gmres_solve(ndof, matvec_r, prec_r, rhs_eq, y_eq, lin_tol, max_gmres, restart, &g_it);
            stats.gmres_iters += g_it;
            for (int i = 0; i < ndof; ++i) {
                U_i[i] += eq.Dc[i] * y_eq[i];
                U[i] = Scalar(U_r[i], h_probe * U_i[i]);
            }
            if (!tan_ok) break;
        }
        stats.converged = r_ok && tan_ok;
        return stats.converged;
    }
}

template <typename Scalar>
inline bool solve_coupled_primal(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    std::vector<Scalar>& U,
    PrimalSolveStats& stats) {
    stats = PrimalSolveStats{};
    if (solve_coupled_primal_single(mesh, gamma_bar, cfg, U, stats)) {
        return true;
    }
    // Automatic 2-stage sqrt(alpha_max) homotopy, falling back to a multi-stage geometric ladder (<= 20x/stage)
    // for hard Brinkman cold starts (Da ~ 1e-5..1e-7).
    if constexpr (!kIsComplexV<Scalar>) {
        if (cfg.alpha_max > 1e4) {
            auto run_ladder = [&](const std::vector<double>& ladder) -> bool {
                std::vector<Scalar> u_hom(U.size(), Scalar(0));
                for (int c = 0; c < mesh.n_cells; ++c) u_hom[5 * c + 4] = Scalar(cfg.t_ref);
                PrimalSolveStats acc_stats{};
                for (size_t s = 0; s < ladder.size(); ++s) {
                    SolverOptBrinkmanConfigC stage_cfg = cfg;
                    stage_cfg.alpha_max = ladder[s];
                    const bool is_final = (s + 1 == ladder.size());
                    stage_cfg.tol_primal = is_final ? cfg.tol_primal : std::max(cfg.tol_primal, 1e-8);
                    PrimalSolveStats step_s{};
                    const bool ok = solve_coupled_primal_single(mesh, gamma_bar, stage_cfg, u_hom, step_s);
                    acc_stats.newton_iters += step_s.newton_iters;
                    acc_stats.gmres_iters += step_s.gmres_iters;
                    acc_stats.rel_res = step_s.rel_res;
                    acc_stats.converged = step_s.converged;
                    if (!ok) return false;
                }
                U.swap(u_hom);
                stats = acc_stats;
                return true;
            };

            if (run_ladder({std::sqrt(cfg.alpha_max), cfg.alpha_max})) {
                return true;
            }
            std::vector<double> alpha_ladder;
            double a_cur = std::min(1e3, cfg.alpha_max);
            while (a_cur < cfg.alpha_max * 0.999) {
                alpha_ladder.push_back(a_cur);
                a_cur = std::min(a_cur * 20.0, cfg.alpha_max);
            }
            alpha_ladder.push_back(cfg.alpha_max);
            if (run_ladder(alpha_ladder)) {
                return true;
            }
        }
    }
    return stats.converged;
}

}  // namespace cfd_solver::opt
