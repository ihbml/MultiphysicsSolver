#pragma once

#include "ml_bridge_aixelerator.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace cfd_solver::ml_bridge {

#if defined(CFD_HAS_ORT_HEADER)

/* BATransolver-style AI Poisson Preconditioner inside right-preconditioned FGMRES.
 * Solves a multi-frequency 7-point 3D Dirichlet Poisson problem on an nx x ny x nz grid.
 * Preconditioner: z = ||r||_2 * f_ONNX(r / ||r||_2) + omega * D^{-1} r
 * (norm-scaled zero-copy ONNX inference + Jacobi high-frequency smoother).
 */
inline PoissonPrecondTelemetry verify_poisson_ai_preconditioner(
    const std::string& model_path,
    const char* ort_lib_path,
    int32_t nx,
    int32_t ny,
    int32_t nz) {
    if (nx < 3 || ny < 3 || nz < 3) {
        throw std::invalid_argument("Poisson grid dimensions must be >= 3");
    }
    const int32_t n = nx * ny * nz;
    const double hx = 1.0 / static_cast<double>(nx + 1);
    const double hy = 1.0 / static_cast<double>(ny + 1);
    const double hz = 1.0 / static_cast<double>(nz + 1);
    const double inv_hx2 = 1.0 / (hx * hx);
    const double inv_hy2 = 1.0 / (hy * hy);
    const double inv_hz2 = 1.0 / (hz * hz);
    const double diag_val = 2.0 * (inv_hx2 + inv_hy2 + inv_hz2);
    const double inv_diag = 1.0 / diag_val;

    auto idx3 = [nx, ny](int32_t i, int32_t j, int32_t k) -> int32_t {
        return (k * ny + j) * nx + i;
    };

    // Non-eigenfunction smooth manufactured solution exciting all Fourier modes
    constexpr double kPi = 3.14159265358979323846;
    std::vector<double> u_exact(static_cast<size_t>(n), 0.0);
    for (int32_t k = 0; k < nz; ++k) {
        const double z = (k + 1) * hz;
        for (int32_t j = 0; j < ny; ++j) {
            const double y = (j + 1) * hy;
            for (int32_t i = 0; i < nx; ++i) {
                const double x = (i + 1) * hx;
                const double poly = x * (1.0 - x) * y * (1.0 - y) * z * (1.0 - z);
                u_exact[static_cast<size_t>(idx3(i, j, k))] =
                    64.0 * poly * (1.0 + 0.7 * x + 0.4 * y * z) +
                    0.15 * std::sin(2.0 * kPi * x) * std::cos(kPi * y) * std::sin(kPi * z);
            }
        }
    }

    auto spmv = [&](const std::vector<double>& x, std::vector<double>& y) {
        for (int32_t k = 0; k < nz; ++k) {
            for (int32_t j = 0; j < ny; ++j) {
                for (int32_t i = 0; i < nx; ++i) {
                    const int32_t id = idx3(i, j, k);
                    double acc = diag_val * x[static_cast<size_t>(id)];
                    if (i > 0) acc -= inv_hx2 * x[static_cast<size_t>(idx3(i - 1, j, k))];
                    if (i + 1 < nx) acc -= inv_hx2 * x[static_cast<size_t>(idx3(i + 1, j, k))];
                    if (j > 0) acc -= inv_hy2 * x[static_cast<size_t>(idx3(i, j - 1, k))];
                    if (j + 1 < ny) acc -= inv_hy2 * x[static_cast<size_t>(idx3(i, j + 1, k))];
                    if (k > 0) acc -= inv_hz2 * x[static_cast<size_t>(idx3(i, j, k - 1))];
                    if (k + 1 < nz) acc -= inv_hz2 * x[static_cast<size_t>(idx3(i, j, k + 1))];
                    y[static_cast<size_t>(id)] = acc;
                }
            }
        }
    };

    std::vector<double> rhs(static_cast<size_t>(n), 0.0);
    spmv(u_exact, rhs);

    auto l2_norm = [](const std::vector<double>& v) -> double {
        double s = 0.0;
        for (double x : v) s += x * x;
        return std::sqrt(s);
    };

    auto run_fgmres = [&](auto&& apply_precond, int32_t max_iters, double tol,
                          std::vector<double>& x_out, double& rel_res_out) -> int32_t {
        x_out.assign(static_cast<size_t>(n), 0.0);
        const double bnorm = std::max(1e-30, l2_norm(rhs));
        constexpr int32_t kRestart = 30;
        std::vector<double> r(static_cast<size_t>(n), 0.0);
        std::vector<double> w(static_cast<size_t>(n), 0.0);
        std::vector<std::vector<double>> V(
            static_cast<size_t>(kRestart + 1), std::vector<double>(static_cast<size_t>(n), 0.0));
        std::vector<std::vector<double>> Z(
            static_cast<size_t>(kRestart), std::vector<double>(static_cast<size_t>(n), 0.0));
        std::vector<double> H(static_cast<size_t>((kRestart + 1) * kRestart), 0.0);
        std::vector<double> cs(static_cast<size_t>(kRestart), 0.0);
        std::vector<double> sn(static_cast<size_t>(kRestart), 0.0);
        std::vector<double> g(static_cast<size_t>(kRestart + 1), 0.0);

        int32_t total_it = 0;
        while (total_it < max_iters) {
            spmv(x_out, w);
            for (int32_t i = 0; i < n; ++i) {
                r[static_cast<size_t>(i)] = rhs[static_cast<size_t>(i)] - w[static_cast<size_t>(i)];
            }
            const double beta = l2_norm(r);
            rel_res_out = beta / bnorm;
            if (rel_res_out <= tol) break;

            for (int32_t i = 0; i < n; ++i) V[0][static_cast<size_t>(i)] = r[static_cast<size_t>(i)] / beta;
            std::fill(g.begin(), g.end(), 0.0);
            g[0] = beta;
            std::fill(H.begin(), H.end(), 0.0);

            int32_t m_used = 0;
            for (int32_t j = 0; j < kRestart && total_it < max_iters; ++j) {
                apply_precond(V[static_cast<size_t>(j)], Z[static_cast<size_t>(j)]);
                spmv(Z[static_cast<size_t>(j)], w);
                for (int32_t i = 0; i <= j; ++i) {
                    double hij = 0.0;
                    for (int32_t k = 0; k < n; ++k) {
                        hij += w[static_cast<size_t>(k)] * V[static_cast<size_t>(i)][static_cast<size_t>(k)];
                    }
                    H[static_cast<size_t>(i * kRestart + j)] = hij;
                    for (int32_t k = 0; k < n; ++k) {
                        w[static_cast<size_t>(k)] -= hij * V[static_cast<size_t>(i)][static_cast<size_t>(k)];
                    }
                }
                const double h_next = l2_norm(w);
                H[static_cast<size_t>((j + 1) * kRestart + j)] = h_next;
                if (h_next > 1e-30) {
                    for (int32_t k = 0; k < n; ++k) {
                        V[static_cast<size_t>(j + 1)][static_cast<size_t>(k)] = w[static_cast<size_t>(k)] / h_next;
                    }
                }
                for (int32_t i = 0; i < j; ++i) {
                    const double h1 = H[static_cast<size_t>(i * kRestart + j)];
                    const double h2 = H[static_cast<size_t>((i + 1) * kRestart + j)];
                    H[static_cast<size_t>(i * kRestart + j)] = cs[static_cast<size_t>(i)] * h1 + sn[static_cast<size_t>(i)] * h2;
                    H[static_cast<size_t>((i + 1) * kRestart + j)] = -sn[static_cast<size_t>(i)] * h1 + cs[static_cast<size_t>(i)] * h2;
                }
                const double hjj = H[static_cast<size_t>(j * kRestart + j)];
                const double hj1 = H[static_cast<size_t>((j + 1) * kRestart + j)];
                const double denom = std::hypot(hjj, hj1);
                cs[static_cast<size_t>(j)] = (denom > 1e-30) ? (hjj / denom) : 1.0;
                sn[static_cast<size_t>(j)] = (denom > 1e-30) ? (hj1 / denom) : 0.0;
                H[static_cast<size_t>(j * kRestart + j)] = cs[static_cast<size_t>(j)] * hjj + sn[static_cast<size_t>(j)] * hj1;
                H[static_cast<size_t>((j + 1) * kRestart + j)] = 0.0;
                const double gj = g[static_cast<size_t>(j)];
                g[static_cast<size_t>(j)] = cs[static_cast<size_t>(j)] * gj;
                g[static_cast<size_t>(j + 1)] = -sn[static_cast<size_t>(j)] * gj;

                ++total_it;
                m_used = j + 1;
                rel_res_out = std::abs(g[static_cast<size_t>(j + 1)]) / bnorm;
                if (rel_res_out <= tol) break;
            }

            std::vector<double> y_sol(static_cast<size_t>(m_used), 0.0);
            for (int32_t i = m_used - 1; i >= 0; --i) {
                double s = g[static_cast<size_t>(i)];
                for (int32_t j = i + 1; j < m_used; ++j) {
                    s -= H[static_cast<size_t>(i * kRestart + j)] * y_sol[static_cast<size_t>(j)];
                }
                const double hii = H[static_cast<size_t>(i * kRestart + i)];
                y_sol[static_cast<size_t>(i)] = (std::abs(hii) > 1e-30) ? (s / hii) : 0.0;
            }
            for (int32_t j = 0; j < m_used; ++j) {
                for (int32_t k = 0; k < n; ++k) {
                    x_out[static_cast<size_t>(k)] += y_sol[static_cast<size_t>(j)] * Z[static_cast<size_t>(j)][static_cast<size_t>(k)];
                }
            }
        }
        return total_it;
    };

    // Baseline: Jacobi-only FGMRES
    std::vector<double> x_jac;
    double res_jac = 1.0;
    const int32_t it_jac = run_fgmres(
        [&](const std::vector<double>& v, std::vector<double>& z) {
            for (int32_t i = 0; i < n; ++i) z[static_cast<size_t>(i)] = inv_diag * v[static_cast<size_t>(i)];
        },
        200, 1e-10, x_jac, res_jac);

    // AI-Preconditioned FGMRES: norm-scaled zero-copy ONNX model [n, 4] -> [n, 1]
    OrtZeroCopySession session(model_path, ort_lib_path, 1, false);
    AlignedFloatVec feat_in(static_cast<size_t>(n * 4), 0.0f);
    AlignedFloatVec pred_out(static_cast<size_t>(n), 0.0f);
    double ort_ms_total = 0.0;
    int32_t zc_calls = 0;

    const auto t_solve0 = std::chrono::steady_clock::now();
    std::vector<double> x_ai;
    double res_ai = 1.0;
    const int32_t it_ai = run_fgmres(
        [&](const std::vector<double>& v, std::vector<double>& z) {
            const double vn = std::max(1e-30, l2_norm(v));
            const double inv_vn = 1.0 / vn;
            for (int32_t k = 0; k < nz; ++k) {
                for (int32_t j = 0; j < ny; ++j) {
                    for (int32_t i = 0; i < nx; ++i) {
                        const int32_t id = idx3(i, j, k);
                        const double vc = v[static_cast<size_t>(id)] * inv_vn;
                        double nb = 0.0;
                        if (i > 0) nb += v[static_cast<size_t>(idx3(i - 1, j, k))];
                        if (i + 1 < nx) nb += v[static_cast<size_t>(idx3(i + 1, j, k))];
                        if (j > 0) nb += v[static_cast<size_t>(idx3(i, j - 1, k))];
                        if (j + 1 < ny) nb += v[static_cast<size_t>(idx3(i, j + 1, k))];
                        if (k > 0) nb += v[static_cast<size_t>(idx3(i, j, k - 1))];
                        if (k + 1 < nz) nb += v[static_cast<size_t>(idx3(i, j, k + 1))];
                        nb *= (inv_vn / 6.0);
                        const size_t base = static_cast<size_t>(id) * 4;
                        feat_in[base + 0] = static_cast<float>(vc);
                        feat_in[base + 1] = static_cast<float>(nb);
                        feat_in[base + 2] = static_cast<float>(vc * inv_diag);
                        feat_in[base + 3] = static_cast<float>((i + 1) * hx);
                    }
                }
            }
            const auto tel = session.run_f32_zero_copy(feat_in.data(), n, 4, pred_out.data(), 1);
            ort_ms_total += tel.infer_ms;
            if (tel.zero_copy_in && tel.zero_copy_out) ++zc_calls;
            for (int32_t i = 0; i < n; ++i) {
                z[static_cast<size_t>(i)] =
                    vn * inv_diag * static_cast<double>(pred_out[static_cast<size_t>(i)]) +
                    0.5 * inv_diag * v[static_cast<size_t>(i)];
            }
        },
        200, 1e-10, x_ai, res_ai);
    const double total_solve_ms = elapsed_ms_since(t_solve0);

    double max_err = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        const double e = std::abs(x_ai[static_cast<size_t>(i)] - u_exact[static_cast<size_t>(i)]);
        if (e > max_err) max_err = e;
    }

    PoissonPrecondTelemetry out;
    out.final_rel_res = res_ai;
    out.iters_ai_precond = it_ai;
    out.iters_jacobi_only = it_jac;
    out.ort_infer_total_ms = ort_ms_total;
    out.total_solve_ms = total_solve_ms;
    out.max_sol_err_vs_ref = max_err;
    out.zero_copy_calls = zc_calls;
    out.n_cells = n;
    return out;
}

#else  // !CFD_HAS_ORT_HEADER

inline PoissonPrecondTelemetry verify_poisson_ai_preconditioner(
    const std::string&, const char*, int32_t, int32_t, int32_t) {
    throw std::runtime_error("ONNX Runtime header not available at compile time");
}

#endif  // CFD_HAS_ORT_HEADER

}  // namespace cfd_solver::ml_bridge
