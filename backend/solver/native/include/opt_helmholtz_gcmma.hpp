#pragma once

#include "opt_discrete_adjoint.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver::opt {

// Wang-Guest smooth Heaviside projection (holomorphic for complex-step).
template <typename Scalar>
inline Scalar heaviside_project(const Scalar& x, double beta, double eta) {
    using std::tanh;
    const double a = std::tanh(beta * eta);
    const double den = a + std::tanh(beta * (1.0 - eta));
    return (Scalar(a) + tanh(Scalar(beta) * (x - Scalar(eta)))) / Scalar(den);
}

inline double heaviside_deriv(double x, double beta, double eta) noexcept {
    const double den = std::tanh(beta * eta) + std::tanh(beta * (1.0 - eta));
    const double t = std::tanh(beta * (x - eta));
    return beta * (1.0 - t * t) / den;
}

// Volume-weighted FVM Helmholtz PDE filter:
//   Forward: (M + r^2 K) gamma_tilde = M gamma_in,   M = diag(V_i)
//   Adjoint: (M + r^2 K^T) lambda    = dJ/dgamma_tilde;  dJ/dgamma = M lambda
struct FvmHelmholtzOperator {
    int n_cells = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<double> val;
    std::vector<double> diag;
    std::vector<double> volume;

    void build(const OptMeshView<double>& mesh, double r_filter) {
        n_cells = mesh.n_cells;
        volume = mesh.cell_volume;
        row_ptr.assign(n_cells + 1, 0);
        col_idx.clear();
        val.clear();
        diag.assign(n_cells, 0.0);
        const double r2 = r_filter * r_filter;

        for (int c = 0; c < n_cells; ++c) {
            double dsum = volume[c];
            for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
                const int nbr = mesh.cell_face_csr.nbr[k];
                if (nbr < 0) continue;
                const int f = mesh.cell_face_csr.face_idx[k];
                const double a = r2 * mesh.face_e_over_d[f];
                col_idx.push_back(nbr);
                val.push_back(-a);
                dsum += a;
            }
            col_idx.push_back(c);
            val.push_back(dsum);
            diag[c] = dsum;
            row_ptr[c + 1] = static_cast<int>(col_idx.size());
        }
    }

    void spmv(const std::vector<double>& x, std::vector<double>& y) const {
        y.assign(n_cells, 0.0);
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_cells > 4096)
        for (int i = 0; i < n_cells; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                double s = 0.0;
                for (int p = row_ptr[i]; p < row_ptr[i + 1]; ++p) {
                    s += val[p] * x[col_idx[p]];
                }
                y[i] = s;
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) throw std::runtime_error("Helmholtz spmv OpenMP failure");
    }

    int solve_pcg(const std::vector<double>& rhs,
                  std::vector<double>& x,
                  double tol,
                  int max_iters) const {
        x.assign(n_cells, 0.0);
        double bn2 = 0.0;
        for (double v : rhs) bn2 += v * v;
        const double bn = std::sqrt(bn2);
        if (bn <= 1e-300) return 0;

        std::vector<double> r = rhs;
        std::vector<double> z(n_cells), p(n_cells), q(n_cells);
        double rz = 0.0;
        for (int i = 0; i < n_cells; ++i) {
            z[i] = r[i] / diag[i];
            p[i] = z[i];
            rz += r[i] * z[i];
        }
        const int cap = (max_iters > 0) ? max_iters : std::max(500, 10 * n_cells);
        int it = 0;
        for (; it < cap; ++it) {
            spmv(p, q);
            double pq = 0.0;
            for (int i = 0; i < n_cells; ++i) pq += p[i] * q[i];
            if (std::abs(pq) <= 1e-300) break;
            const double alpha = rz / pq;
            double rn2 = 0.0;
            for (int i = 0; i < n_cells; ++i) {
                x[i] += alpha * p[i];
                r[i] -= alpha * q[i];
                rn2 += r[i] * r[i];
            }
            if (std::sqrt(rn2) <= tol * bn) {
                ++it;
                break;
            }
            double rz_new = 0.0;
            for (int i = 0; i < n_cells; ++i) {
                z[i] = r[i] / diag[i];
                rz_new += r[i] * z[i];
            }
            const double beta = rz_new / rz;
            for (int i = 0; i < n_cells; ++i) p[i] = z[i] + beta * p[i];
            rz = rz_new;
        }
        return it;
    }

    int forward(const std::vector<double>& gamma_in,
                std::vector<double>& gamma_tilde,
                double tol = 1e-14,
                int max_iters = 0) const {
        std::vector<double> rhs(n_cells);
        for (int i = 0; i < n_cells; ++i) rhs[i] = volume[i] * gamma_in[i];
        return solve_pcg(rhs, gamma_tilde, tol, max_iters);
    }

    int forward_complex(const std::vector<std::complex<double>>& gamma_in,
                        std::vector<std::complex<double>>& gamma_tilde,
                        double tol = 1e-14,
                        int max_iters = 0) const {
        std::vector<double> xr(n_cells), xi(n_cells), yr, yi;
        for (int i = 0; i < n_cells; ++i) {
            xr[i] = gamma_in[i].real();
            xi[i] = gamma_in[i].imag();
        }
        const int it1 = forward(xr, yr, tol, max_iters);
        const int it2 = forward(xi, yi, tol, max_iters);
        gamma_tilde.resize(n_cells);
        for (int i = 0; i < n_cells; ++i) gamma_tilde[i] = {yr[i], yi[i]};
        return it1 + it2;
    }

    int adjoint(const std::vector<double>& dJ_dgt,
                std::vector<double>& dJ_dg,
                double tol = 1e-14,
                int max_iters = 0) const {
        // K is symmetric SPD with orthogonal face diffusivity, so A^T = A.
        std::vector<double> lam;
        const int it = solve_pcg(dJ_dgt, lam, tol, max_iters);
        dJ_dg.resize(n_cells);
        for (int i = 0; i < n_cells; ++i) dJ_dg[i] = volume[i] * lam[i];
        return it;
    }
};

inline void apply_helmholtz_heaviside_forward(
    const FvmHelmholtzOperator& op,
    const std::vector<double>& x_in,
    const int32_t* non_design_mask,
    const SolverOptHelmholtzConfigC& cfg,
    std::vector<double>& gamma_tilde,
    std::vector<double>& gamma_bar,
    int* cg_iters_out = nullptr) {
    const int n = op.n_cells;
    std::vector<double> x_eff(n);
    for (int i = 0; i < n; ++i) {
        if (non_design_mask && non_design_mask[i] == 1) {
            x_eff[i] = 1.0;
        } else if (non_design_mask && non_design_mask[i] == 2) {
            x_eff[i] = 0.0;
        } else {
            x_eff[i] = x_in[i];
        }
    }
    int iters = 0;
    if (cfg.r_filter > 0.0) {
        const double tol = (cfg.cg_tol > 0.0) ? cfg.cg_tol : 1e-14;
        iters = op.forward(x_eff, gamma_tilde, tol, cfg.max_cg_iters);
    } else {
        gamma_tilde = x_eff;
    }
    gamma_bar.resize(n);
    const bool use_h = (cfg.use_heaviside != 0) && (cfg.beta > 0.0);
    for (int i = 0; i < n; ++i) {
        if (non_design_mask && non_design_mask[i] == 1) {
            gamma_bar[i] = 1.0;
        } else if (non_design_mask && non_design_mask[i] == 2) {
            gamma_bar[i] = 0.0;
        } else {
            gamma_bar[i] = use_h ? heaviside_project(gamma_tilde[i], cfg.beta, cfg.eta)
                                 : gamma_tilde[i];
        }
    }
    if (cg_iters_out) *cg_iters_out = iters;
}

inline void apply_helmholtz_heaviside_adjoint(
    const FvmHelmholtzOperator& op,
    const std::vector<double>& gamma_tilde,
    const std::vector<double>& v_gamma_bar,
    const int32_t* non_design_mask,
    const SolverOptHelmholtzConfigC& cfg,
    std::vector<double>& dJ_dx,
    int* cg_iters_out = nullptr) {
    const int n = op.n_cells;
    std::vector<double> dJ_dgt(n, 0.0);
    const bool use_h = (cfg.use_heaviside != 0) && (cfg.beta > 0.0);
    for (int i = 0; i < n; ++i) {
        if (non_design_mask && non_design_mask[i] != 0) {
            dJ_dgt[i] = 0.0;
        } else {
            const double dh = use_h ? heaviside_deriv(gamma_tilde[i], cfg.beta, cfg.eta) : 1.0;
            dJ_dgt[i] = v_gamma_bar[i] * dh;
        }
    }
    int iters = 0;
    if (cfg.r_filter > 0.0) {
        const double tol = (cfg.cg_tol > 0.0) ? cfg.cg_tol : 1e-14;
        iters = op.adjoint(dJ_dgt, dJ_dx, tol, cfg.max_cg_iters);
    } else {
        dJ_dx = dJ_dgt;
    }
    if (non_design_mask) {
        for (int i = 0; i < n; ++i) {
            if (non_design_mask[i] != 0) dJ_dx[i] = 0.0;
        }
    }
    if (cg_iters_out) *cg_iters_out = iters;
}

// 3-field robust projection (Wang-Lazarov-Sigmund: eroded / intermediate / dilated)
// and 6-stage Brinkman-CHT continuation schedule (no C-ABI changes).
struct ThreeFieldProjectionConfig {
    double r_filter = 0.0;
    double beta = 1.0;
    double eta_i = 0.5;
    double delta_eta = 0.25;
    double cg_tol = 1e-14;
    int max_cg_iters = 0;
};

struct ThreeFieldProjectionResult {
    std::vector<double> gamma_tilde;
    std::vector<double> gamma_eroded;
    std::vector<double> gamma_intermediate;
    std::vector<double> gamma_dilated;
    int cg_iters = 0;
};

inline void apply_three_field_projections(
    const FvmHelmholtzOperator& op,
    const std::vector<double>& x_in,
    const int32_t* non_design_mask,
    const ThreeFieldProjectionConfig& cfg,
    ThreeFieldProjectionResult& out) {
    const int n = op.n_cells;
    std::vector<double> x_eff(n);
    for (int i = 0; i < n; ++i) {
        if (non_design_mask && non_design_mask[i] == 1) x_eff[i] = 1.0;
        else if (non_design_mask && non_design_mask[i] == 2) x_eff[i] = 0.0;
        else x_eff[i] = x_in[i];
    }
    out.cg_iters = 0;
    if (cfg.r_filter > 0.0) {
        const double tol = (cfg.cg_tol > 0.0) ? cfg.cg_tol : 1e-14;
        out.cg_iters = op.forward(x_eff, out.gamma_tilde, tol, cfg.max_cg_iters);
    } else {
        out.gamma_tilde = x_eff;
    }

    const double eta_i = std::clamp(cfg.eta_i, 0.05, 0.95);
    const double eta_e = std::clamp(eta_i + cfg.delta_eta, 0.05, 0.95);
    const double eta_d = std::clamp(eta_i - cfg.delta_eta, 0.05, 0.95);
    const bool use_h = (cfg.beta > 0.0);

    out.gamma_eroded.resize(n);
    out.gamma_intermediate.resize(n);
    out.gamma_dilated.resize(n);
    for (int i = 0; i < n; ++i) {
        if (non_design_mask && non_design_mask[i] == 1) {
            out.gamma_eroded[i] = out.gamma_intermediate[i] = out.gamma_dilated[i] = 1.0;
        } else if (non_design_mask && non_design_mask[i] == 2) {
            out.gamma_eroded[i] = out.gamma_intermediate[i] = out.gamma_dilated[i] = 0.0;
        } else if (use_h) {
            out.gamma_eroded[i] = heaviside_project(out.gamma_tilde[i], cfg.beta, eta_e);
            out.gamma_intermediate[i] = heaviside_project(out.gamma_tilde[i], cfg.beta, eta_i);
            out.gamma_dilated[i] = heaviside_project(out.gamma_tilde[i], cfg.beta, eta_d);
        } else {
            out.gamma_eroded[i] = out.gamma_intermediate[i] = out.gamma_dilated[i] = out.gamma_tilde[i];
        }
    }
}

inline void apply_three_field_projection_adjoint(
    const FvmHelmholtzOperator& op,
    const std::vector<double>& gamma_tilde,
    const std::vector<double>& v_eroded,
    const std::vector<double>& v_intermediate,
    const std::vector<double>& v_dilated,
    const int32_t* non_design_mask,
    const ThreeFieldProjectionConfig& cfg,
    std::vector<double>& dJ_dx,
    int* cg_iters_out = nullptr) {
    const int n = op.n_cells;
    const double eta_i = std::clamp(cfg.eta_i, 0.05, 0.95);
    const double eta_e = std::clamp(eta_i + cfg.delta_eta, 0.05, 0.95);
    const double eta_d = std::clamp(eta_i - cfg.delta_eta, 0.05, 0.95);
    const bool use_h = (cfg.beta > 0.0);

    std::vector<double> dJ_dgt(n, 0.0);
    for (int i = 0; i < n; ++i) {
        if (non_design_mask && non_design_mask[i] != 0) continue;
        const double dh_e = use_h ? heaviside_deriv(gamma_tilde[i], cfg.beta, eta_e) : 1.0;
        const double dh_i = use_h ? heaviside_deriv(gamma_tilde[i], cfg.beta, eta_i) : 1.0;
        const double dh_d = use_h ? heaviside_deriv(gamma_tilde[i], cfg.beta, eta_d) : 1.0;
        double s = 0.0;
        if (!v_eroded.empty()) s += v_eroded[i] * dh_e;
        if (!v_intermediate.empty()) s += v_intermediate[i] * dh_i;
        if (!v_dilated.empty()) s += v_dilated[i] * dh_d;
        dJ_dgt[i] = s;
    }
    int iters = 0;
    if (cfg.r_filter > 0.0) {
        const double tol = (cfg.cg_tol > 0.0) ? cfg.cg_tol : 1e-14;
        iters = op.adjoint(dJ_dgt, dJ_dx, tol, cfg.max_cg_iters);
    } else {
        dJ_dx = dJ_dgt;
    }
    if (non_design_mask) {
        for (int i = 0; i < n; ++i) {
            if (non_design_mask[i] != 0) dJ_dx[i] = 0.0;
        }
    }
    if (cg_iters_out) *cg_iters_out = iters;
}

struct BrinkmanContinuationStage {
    char label = 'A';
    double darcy_number = 1e-3;
    double q_alpha = 0.01;
    double q_k = 1.0;
    double beta = 1.0;
    double move_limit = 0.20;
};

inline std::array<BrinkmanContinuationStage, 6> default_six_stage_continuation(
    double r_filter,
    double h_cell) {
    const double beta_cap = std::max(
        1.0, std::min(16.0, (h_cell > 0.0 && r_filter > 0.0) ? (2.0 * r_filter / h_cell) : 16.0));
    return {{
        {'A', 1e-3, 0.01, 1.0, std::min(1.0, beta_cap), 0.20},
        {'B', 1e-4, 0.01, 1.0, std::min(2.0, beta_cap), 0.20},
        {'C', 1e-5, 0.03, 0.3, std::min(4.0, beta_cap), 0.15},
        {'D', 1e-6, 0.10, 0.1, std::min(4.0, beta_cap), 0.10},
        {'E', 1e-7, 0.10, 0.1, std::min(8.0, beta_cap), 0.10},
        {'F', 1e-7, 0.10, 0.1, beta_cap, 0.05},
    }};
}

inline void dense_lu_solve(std::vector<double>& A, std::vector<double>& b, int N) {
    for (int k = 0; k < N; ++k) {
        int piv = k;
        for (int i = k + 1; i < N; ++i) {
            if (std::abs(A[static_cast<size_t>(i) * N + k]) >
                std::abs(A[static_cast<size_t>(piv) * N + k])) {
                piv = i;
            }
        }
        if (piv != k) {
            for (int j = 0; j < N; ++j) {
                std::swap(A[static_cast<size_t>(k) * N + j],
                          A[static_cast<size_t>(piv) * N + j]);
            }
            std::swap(b[k], b[piv]);
        }
        double akk = A[static_cast<size_t>(k) * N + k];
        if (std::abs(akk) < 1e-30) akk = (akk >= 0.0) ? 1e-30 : -1e-30;
        for (int i = k + 1; i < N; ++i) {
            const double f = A[static_cast<size_t>(i) * N + k] / akk;
            for (int j = k; j < N; ++j) {
                A[static_cast<size_t>(i) * N + j] -= f * A[static_cast<size_t>(k) * N + j];
            }
            b[i] -= f * b[k];
        }
    }
    for (int i = N - 1; i >= 0; --i) {
        for (int j = i + 1; j < N; ++j) {
            b[i] -= A[static_cast<size_t>(i) * N + j] * b[j];
        }
        double aii = A[static_cast<size_t>(i) * N + i];
        if (std::abs(aii) < 1e-30) aii = (aii >= 0.0) ? 1e-30 : -1e-30;
        b[i] /= aii;
    }
}

// Svanberg (2002) GCMMA convex separable subproblem solver via primal-dual interior-point Newton.
inline int gcmma_subsolve_impl(
    int n,
    int m,
    const double* xval,
    const double* xmin,
    const double* xmax,
    const double* low,
    const double* upp,
    const double* alfa,
    const double* beta,
    double f0val,
    const double* df0dx,
    const double* fval,
    const double* dfdx,
    double raa0,
    const double* raa,
    double a0,
    const double* a,
    const double* c,
    const double* d,
    double epsimin,
    double* x_new_out,
    double* f0_approx_out,
    double* fi_approx_out,
    double* w_factor_out) {
    const size_t un = static_cast<size_t>(n);
    const size_t um = static_cast<size_t>(m);

    std::vector<double> p0(un), q0(un);
    std::vector<double> P(um * un, 0.0), Q(um * un, 0.0);
    std::vector<double> b(um, 0.0), ri(um, 0.0);
    double r0 = f0val;

    for (int j = 0; j < n; ++j) {
        const double ux = upp[j] - xval[j];
        const double xl = xval[j] - low[j];
        const double ux2 = ux * ux;
        const double xl2 = xl * xl;
        const double xmami = std::max(xmax[j] - xmin[j], 1e-5);
        const double df0p = std::max(df0dx[j], 0.0);
        const double df0m = std::max(-df0dx[j], 0.0);
        const double pq0 = 0.001 * (df0p + df0m) + raa0 / xmami;
        p0[j] = (df0p + pq0) * ux2;
        q0[j] = (df0m + pq0) * xl2;
        r0 -= p0[j] / ux + q0[j] / xl;
        for (int i = 0; i < m; ++i) {
            const double gij = dfdx[static_cast<size_t>(i) * un + j];
            const double dfp = std::max(gij, 0.0);
            const double dfm = std::max(-gij, 0.0);
            const double pqi = 0.001 * (dfp + dfm) + raa[i] / xmami;
            P[static_cast<size_t>(i) * un + j] = (dfp + pqi) * ux2;
            Q[static_cast<size_t>(i) * un + j] = (dfm + pqi) * xl2;
        }
    }
    for (int i = 0; i < m; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) {
            s += P[static_cast<size_t>(i) * un + j] / (upp[j] - xval[j]) +
                 Q[static_cast<size_t>(i) * un + j] / (xval[j] - low[j]);
        }
        ri[i] = fval[i] - s;
        b[i] = -ri[i];
    }

    std::vector<double> x(un);
    int total_newton = 0;
    if (m == 0) {
        // Closed-form analytic minimizer for unconstrained separable convex surrogate!
        for (int j = 0; j < n; ++j) {
            const double sp = std::sqrt(std::max(p0[j], 1e-30));
            const double sq = std::sqrt(std::max(q0[j], 1e-30));
            const double x_star = (sq * upp[j] + sp * low[j]) / (sp + sq);
            x[j] = std::clamp(x_star, alfa[j], beta[j]);
        }
    } else {
        std::vector<double> y(um, 1.0), lam(um, 1.0), mu(um), s(um, 1.0);
        std::vector<double> xsi(un), eta(un);
        double z = 1.0, zet = 1.0, epsi = 1.0;
        for (int j = 0; j < n; ++j) {
            x[j] = 0.5 * (alfa[j] + beta[j]);
            xsi[j] = std::max(1.0 / std::max(x[j] - alfa[j], 1e-12), 1.0);
            eta[j] = std::max(1.0 / std::max(beta[j] - x[j], 1e-12), 1.0);
        }
        for (int i = 0; i < m; ++i) mu[i] = std::max(1.0, 0.5 * c[i]);

        std::vector<double> plam(un), qlam(un), gvec(um), dpsidx(un);
        auto eval_resid = [&](double& rn, double& rmax) {
            for (int j = 0; j < n; ++j) {
                plam[j] = p0[j];
                qlam[j] = q0[j];
            }
            for (int i = 0; i < m; ++i) {
                for (int j = 0; j < n; ++j) {
                    plam[j] += P[static_cast<size_t>(i) * un + j] * lam[i];
                    qlam[j] += Q[static_cast<size_t>(i) * un + j] * lam[i];
                }
            }
            rn = 0.0;
            rmax = 0.0;
            auto acc = [&](double r) {
                rn += r * r;
                rmax = std::max(rmax, std::abs(r));
            };
            for (int j = 0; j < n; ++j) {
                const double ux1 = upp[j] - x[j];
                const double xl1 = x[j] - low[j];
                dpsidx[j] = plam[j] / (ux1 * ux1) - qlam[j] / (xl1 * xl1);
                acc(dpsidx[j] - xsi[j] + eta[j]);
                acc(xsi[j] * (x[j] - alfa[j]) - epsi);
                acc(eta[j] * (beta[j] - x[j]) - epsi);
            }
            double rez = a0 - zet;
            for (int i = 0; i < m; ++i) {
                double gv = 0.0;
                for (int j = 0; j < n; ++j) {
                    gv += P[static_cast<size_t>(i) * un + j] / (upp[j] - x[j]) +
                          Q[static_cast<size_t>(i) * un + j] / (x[j] - low[j]);
                }
                gvec[i] = gv;
                acc(c[i] + d[i] * y[i] - mu[i] - lam[i]);
                rez -= a[i] * lam[i];
                acc(gv - a[i] * z - y[i] + s[i] - b[i]);
                acc(mu[i] * y[i] - epsi);
                acc(lam[i] * s[i] - epsi);
            }
            acc(rez);
            acc(zet * z - epsi);
            rn = std::sqrt(rn);
        };

        std::vector<double> GG(um * un), delx(un), diagx(un);
        std::vector<double> dely(um), dellam(um), diagy(um), diaglamyi(um);
        std::vector<double> dx(un), dy(um), dxsi(un), deta(un), dmu(um), ds(um);
        const int N = m + 1;
        std::vector<double> AA(static_cast<size_t>(N) * N), bb(N);

        while (epsi > epsimin) {
            double rn = 0.0, rmax = 0.0;
            eval_resid(rn, rmax);
            for (int ittt = 0; ittt < 200 && rmax > 0.9 * epsi; ++ittt) {
                ++total_newton;
                for (int j = 0; j < n; ++j) {
                    const double ux1 = upp[j] - x[j];
                    const double xl1 = x[j] - low[j];
                    for (int i = 0; i < m; ++i) {
                        GG[static_cast<size_t>(i) * un + j] =
                            P[static_cast<size_t>(i) * un + j] / (ux1 * ux1) -
                            Q[static_cast<size_t>(i) * un + j] / (xl1 * xl1);
                    }
                    delx[j] = dpsidx[j] - epsi / (x[j] - alfa[j]) + epsi / (beta[j] - x[j]);
                    diagx[j] = 2.0 * (plam[j] / (ux1 * ux1 * ux1) + qlam[j] / (xl1 * xl1 * xl1)) +
                               xsi[j] / (x[j] - alfa[j]) + eta[j] / (beta[j] - x[j]);
                }
                double delz = a0 - epsi / z;
                for (int i = 0; i < m; ++i) {
                    dely[i] = c[i] + d[i] * y[i] - lam[i] - epsi / y[i];
                    delz -= a[i] * lam[i];
                    dellam[i] = gvec[i] - a[i] * z - y[i] - b[i] + epsi / lam[i];
                    diagy[i] = d[i] + mu[i] / y[i];
                    diaglamyi[i] = s[i] / lam[i] + 1.0 / diagy[i];
                }
                std::fill(AA.begin(), AA.end(), 0.0);
                for (int i = 0; i < m; ++i) {
                    double bl = dellam[i] + dely[i] / diagy[i];
                    for (int j = 0; j < n; ++j) {
                        bl -= GG[static_cast<size_t>(i) * un + j] * delx[j] / diagx[j];
                    }
                    bb[i] = bl;
                    for (int k = 0; k < m; ++k) {
                        double v = (i == k) ? diaglamyi[i] : 0.0;
                        for (int j = 0; j < n; ++j) {
                            v += GG[static_cast<size_t>(i) * un + j] *
                                 GG[static_cast<size_t>(k) * un + j] / diagx[j];
                        }
                        AA[static_cast<size_t>(i) * N + k] = v;
                    }
                    AA[static_cast<size_t>(i) * N + m] = a[i];
                    AA[static_cast<size_t>(m) * N + i] = a[i];
                }
                AA[static_cast<size_t>(m) * N + m] = -zet / z;
                bb[m] = delz;
                dense_lu_solve(AA, bb, N);

                const double dz = bb[m];
                double stmx = 0.0;
                for (int j = 0; j < n; ++j) {
                    double gl = 0.0;
                    for (int i = 0; i < m; ++i) {
                        gl += GG[static_cast<size_t>(i) * un + j] * bb[i];
                    }
                    dx[j] = -(delx[j] + gl) / diagx[j];
                    dxsi[j] = -xsi[j] + epsi / (x[j] - alfa[j]) - xsi[j] * dx[j] / (x[j] - alfa[j]);
                    deta[j] = -eta[j] + epsi / (beta[j] - x[j]) + eta[j] * dx[j] / (beta[j] - x[j]);
                    stmx = std::max({stmx,
                                     -1.01 * dxsi[j] / xsi[j],
                                     -1.01 * deta[j] / eta[j],
                                     -1.01 * dx[j] / (x[j] - alfa[j]),
                                     1.01 * dx[j] / (beta[j] - x[j])});
                }
                for (int i = 0; i < m; ++i) {
                    dy[i] = (-dely[i] + bb[i]) / diagy[i];
                    dmu[i] = -mu[i] + epsi / y[i] - mu[i] * dy[i] / y[i];
                    ds[i] = -s[i] + epsi / lam[i] - s[i] * bb[i] / lam[i];
                    stmx = std::max({stmx,
                                     -1.01 * dy[i] / y[i],
                                     -1.01 * bb[i] / lam[i],
                                     -1.01 * dmu[i] / mu[i],
                                     -1.01 * ds[i] / s[i]});
                }
                const double dzet = -zet + epsi / z - zet * dz / z;
                stmx = std::max({stmx, -1.01 * dz / z, -1.01 * dzet / zet, 1.0});
                double steg = 1.0 / stmx;

                const std::vector<double> xo = x, yo = y, lo = lam, xso = xsi, eo = eta, mo = mu, so = s;
                const double zo = z, zeto = zet;
                double rnew = 2.0 * rn, rmax_new = rmax;
                for (int itto = 0; itto < 50 && rnew > rn; ++itto) {
                    for (int j = 0; j < n; ++j) {
                        x[j] = xo[j] + steg * dx[j];
                        xsi[j] = xso[j] + steg * dxsi[j];
                        eta[j] = eo[j] + steg * deta[j];
                    }
                    for (int i = 0; i < m; ++i) {
                        y[i] = yo[i] + steg * dy[i];
                        lam[i] = lo[i] + steg * bb[i];
                        mu[i] = mo[i] + steg * dmu[i];
                        s[i] = so[i] + steg * ds[i];
                    }
                    z = zo + steg * dz;
                    zet = zeto + steg * dzet;
                    eval_resid(rnew, rmax_new);
                    steg *= 0.5;
                }
                rn = rnew;
                rmax = rmax_new;
            }
            epsi *= 0.1;
        }
    }

    double f0_approx = r0;
    double w_fac = 0.0;
    for (int j = 0; j < n; ++j) {
        x_new_out[j] = x[j];
        const double ux_n = upp[j] - x[j];
        const double xl_n = x[j] - low[j];
        f0_approx += p0[j] / ux_n + q0[j] / xl_n;
        const double xmami = std::max(xmax[j] - xmin[j], 1e-5);
        const double dxj = x[j] - xval[j];
        w_fac += 0.5 * (dxj * dxj) * (upp[j] - low[j]) /
                 std::max(ux_n * xl_n * xmami, 1e-30);
    }
    if (f0_approx_out) *f0_approx_out = f0_approx;
    if (w_factor_out) *w_factor_out = w_fac;
    if (fi_approx_out) {
        for (int i = 0; i < m; ++i) {
            double fi_a = ri[i];
            for (int j = 0; j < n; ++j) {
                fi_a += P[static_cast<size_t>(i) * un + j] / (upp[j] - x[j]) +
                        Q[static_cast<size_t>(i) * un + j] / (x[j] - low[j]);
            }
            fi_approx_out[i] = fi_a;
        }
    }
    return total_newton;
}

}  // namespace cfd_solver::opt
