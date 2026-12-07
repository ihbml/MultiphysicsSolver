#pragma once

#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cfd_solver::linear {

inline std::vector<double> solve_small_dense_reg(
    int m,
    std::vector<double> a,
    std::vector<double> b,
    double reg_scale = 1e-12
) {
    if (m <= 0) return {};
    double trace = 0.0;
    for (int i = 0; i < m; ++i) {
        trace += std::abs(a[static_cast<size_t>(i) * m + i]);
    }
    const double reg = reg_scale * std::max(trace / std::max(m, 1), 1e-30);
    for (int i = 0; i < m; ++i) {
        a[static_cast<size_t>(i) * m + i] += reg;
    }
    for (int k = 0; k < m; ++k) {
        int piv = k;
        double best = std::abs(a[static_cast<size_t>(k) * m + k]);
        for (int i = k + 1; i < m; ++i) {
            const double v = std::abs(a[static_cast<size_t>(i) * m + k]);
            if (v > best) {
                best = v;
                piv = i;
            }
        }
        if (best < 1e-30) {
            a[static_cast<size_t>(k) * m + k] = 1e-18;
        } else if (piv != k) {
            for (int j = k; j < m; ++j) {
                std::swap(a[static_cast<size_t>(k) * m + j], a[static_cast<size_t>(piv) * m + j]);
            }
            std::swap(b[static_cast<size_t>(k)], b[static_cast<size_t>(piv)]);
        }
        const double inv_d = 1.0 / a[static_cast<size_t>(k) * m + k];
        for (int i = k + 1; i < m; ++i) {
            const double q = a[static_cast<size_t>(i) * m + k] * inv_d;
            for (int j = k + 1; j < m; ++j) {
                a[static_cast<size_t>(i) * m + j] -= q * a[static_cast<size_t>(k) * m + j];
            }
            b[static_cast<size_t>(i)] -= q * b[static_cast<size_t>(k)];
        }
    }
    std::vector<double> x(static_cast<size_t>(m), 0.0);
    for (int i = m - 1; i >= 0; --i) {
        double s = b[static_cast<size_t>(i)];
        for (int j = i + 1; j < m; ++j) {
            s -= a[static_cast<size_t>(i) * m + j] * x[static_cast<size_t>(j)];
        }
        x[static_cast<size_t>(i)] = s / a[static_cast<size_t>(i) * m + i];
    }
    return x;
}

// Walker & Ni (2011) / Pollock & Rebholz (2019) Anderson Acceleration AA(m)
// for segregated SIMPLE/CHT fixed-point maps g(x) with safeguarding.
class AndersonAccelerator {
    int m_max_ = 0;
    double beta_ = 1.0;
    bool has_prev_ = false;
    double f_last_norm_ = 0.0;
    std::vector<double> x_last_;
    std::vector<double> f_last_;
    std::vector<std::vector<double>> dx_hist_;
    std::vector<std::vector<double>> df_hist_;

public:
    int accepted_steps = 0;

    explicit AndersonAccelerator(int m = 5, double beta = 1.0)
        : m_max_(std::clamp(m, 0, 10)), beta_(beta) {}

    void reset() {
        has_prev_ = false;
        f_last_norm_ = 0.0;
        x_last_.clear();
        f_last_.clear();
        dx_hist_.clear();
        df_hist_.clear();
    }

    std::vector<double> step(const std::vector<double>& x_k, const std::vector<double>& g_k) {
        return step_scaled(x_k, g_k, nullptr);
    }

    std::vector<double> step_scaled(
        const std::vector<double>& x_k,
        const std::vector<double>& g_k,
        const double* inv_scale
    ) {
        const size_t n = x_k.size();
        if (m_max_ <= 0 || g_k.size() != n || n == 0) {
            return g_k;
        }
        auto dot_w = [&](const std::vector<double>& a, const std::vector<double>& b) -> double {
            if (!inv_scale) return tree_dot(a, b);
            double acc = 0.0;
            for (size_t i = 0; i < n; ++i) {
                const double w = inv_scale[i];
                acc += (a[i] * w) * (b[i] * w);
            }
            return acc;
        };
        std::vector<double> f_k(n);
        for (size_t i = 0; i < n; ++i) {
            f_k[i] = g_k[i] - x_k[i];
        }
        const double fk2 = dot_w(f_k, f_k);
        if (!std::isfinite(fk2)) {
            reset();
            return g_k;
        }
        const double f_norm = std::sqrt(std::max(fk2, 0.0));
        if (!has_prev_) {
            x_last_ = x_k;
            f_last_ = f_k;
            f_last_norm_ = f_norm;
            has_prev_ = true;
            return g_k;
        }

        if (f_last_norm_ > 1e-30 && f_norm > 10.0 * f_last_norm_) {
            dx_hist_.clear();
            df_hist_.clear();
            x_last_ = x_k;
            f_last_ = f_k;
            f_last_norm_ = f_norm;
            return g_k;
        }

        std::vector<double> dx(n), df(n);
        for (size_t i = 0; i < n; ++i) {
            dx[i] = x_k[i] - x_last_[i];
            df[i] = f_k[i] - f_last_[i];
        }
        const double df2 = dot_w(df, df);
        x_last_ = x_k;
        f_last_ = f_k;
        f_last_norm_ = f_norm;

        if (!std::isfinite(df2) || !(df2 > 1e-60)) {
            return g_k;
        }
        if (static_cast<int>(dx_hist_.size()) >= m_max_) {
            dx_hist_.erase(dx_hist_.begin());
            df_hist_.erase(df_hist_.begin());
        }
        dx_hist_.push_back(std::move(dx));
        df_hist_.push_back(std::move(df));

        const int mk = static_cast<int>(df_hist_.size());
        std::vector<double> gram(static_cast<size_t>(mk) * mk, 0.0);
        std::vector<double> rhs(static_cast<size_t>(mk), 0.0);
        for (int a = 0; a < mk; ++a) {
            rhs[static_cast<size_t>(a)] = dot_w(df_hist_[static_cast<size_t>(a)], f_k);
            for (int b = a; b < mk; ++b) {
                const double dab = dot_w(df_hist_[static_cast<size_t>(a)], df_hist_[static_cast<size_t>(b)]);
                gram[static_cast<size_t>(a) * mk + b] = dab;
                gram[static_cast<size_t>(b) * mk + a] = dab;
            }
        }
        const std::vector<double> gamma = solve_small_dense_reg(mk, std::move(gram), std::move(rhs), 1e-11);
        double gnorm2 = 0.0;
        for (double v : gamma) {
            if (!std::isfinite(v)) {
                reset();
                return g_k;
            }
            gnorm2 += v * v;
        }
        if (gnorm2 > 100.0 * 100.0) {
            dx_hist_.clear();
            df_hist_.clear();
            return g_k;
        }

        std::vector<double> x_next(n);
        for (size_t i = 0; i < n; ++i) {
            x_next[i] = (1.0 - beta_) * x_k[i] + beta_ * g_k[i];
        }
        for (int a = 0; a < mk; ++a) {
            const double ga = gamma[static_cast<size_t>(a)];
            const auto& dxa = dx_hist_[static_cast<size_t>(a)];
            const auto& dfa = df_hist_[static_cast<size_t>(a)];
            for (size_t i = 0; i < n; ++i) {
                x_next[i] -= ga * ((1.0 - beta_) * dxa[i] + beta_ * (dxa[i] + dfa[i]));
            }
        }
        for (size_t i = 0; i < n; ++i) {
            if (!std::isfinite(x_next[i])) {
                reset();
                return g_k;
            }
        }
        ++accepted_steps;
        return x_next;
    }
};

struct KrylovReport {
    int iterations = 0;
    bool converged = false;
    double initial_res = 0.0;
    double final_res = 0.0;
};

template <typename MatVec, typename Precond>
inline KrylovReport solve_fgmres_generic(
    int dof_n,
    const std::vector<double>& b,
    std::vector<double>& x,
    MatVec&& matvec,
    Precond&& precond,
    double tol = 1e-7,
    int max_iters = 120,
    int restart = 30
) {
    KrylovReport rep;
    if (static_cast<int>(x.size()) != dof_n) x.assign(static_cast<size_t>(dof_n), 0.0);

    std::vector<double> ax, r(static_cast<size_t>(dof_n), 0.0);
    matvec(x, ax);
    for (int i = 0; i < dof_n; ++i) {
        r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
    }
    const double b_norm = std::max(tree_norm(b), 1e-30);
    double rnorm = tree_norm(r);
    rep.initial_res = rnorm;
    rep.final_res = rnorm;
    if (!std::isfinite(rnorm) || !std::isfinite(b_norm)) return rep;
    const double target = std::max(tol * b_norm, 1e-14);
    if (std::isfinite(rnorm) && rnorm <= target) {
        rep.converged = true;
        return rep;
    }

    int total_its = 0;
    while (total_its < max_iters) {
        const int m = std::min(restart, max_iters - total_its);
        std::vector<std::vector<double>> V(static_cast<size_t>(m + 1), std::vector<double>(static_cast<size_t>(dof_n), 0.0));
        std::vector<std::vector<double>> Z(static_cast<size_t>(m));
        std::vector<std::vector<double>> H(static_cast<size_t>(m + 1), std::vector<double>(static_cast<size_t>(m), 0.0));
        std::vector<double> g(static_cast<size_t>(m + 1), 0.0);
        std::vector<double> cs(static_cast<size_t>(m), 0.0), sn(static_cast<size_t>(m), 0.0);

        for (int i = 0; i < dof_n; ++i) V[0][static_cast<size_t>(i)] = r[static_cast<size_t>(i)] / rnorm;
        g[0] = rnorm;

        int k_done = 0;
        std::vector<double> w;
        for (int k = 0; k < m; ++k) {
            precond(V[static_cast<size_t>(k)], Z[static_cast<size_t>(k)]);
            matvec(Z[static_cast<size_t>(k)], w);
            const double w_before = tree_norm(w);

            for (int j = 0; j <= k; ++j) {
                const double hij = tree_dot(w, V[static_cast<size_t>(j)]);
                H[static_cast<size_t>(j)][static_cast<size_t>(k)] = hij;
                for (int i = 0; i < dof_n; ++i) {
                    w[static_cast<size_t>(i)] -= hij * V[static_cast<size_t>(j)][static_cast<size_t>(i)];
                }
            }
            // DGKS re-orthogonalization pass to guarantee V orthogonality
            double h_next = tree_norm(w);
            if (h_next < 0.7 * w_before) {
                for (int j = 0; j <= k; ++j) {
                    const double dh = tree_dot(w, V[static_cast<size_t>(j)]);
                    H[static_cast<size_t>(j)][static_cast<size_t>(k)] += dh;
                    for (int i = 0; i < dof_n; ++i) {
                        w[static_cast<size_t>(i)] -= dh * V[static_cast<size_t>(j)][static_cast<size_t>(i)];
                    }
                }
                h_next = tree_norm(w);
            }
            H[static_cast<size_t>(k + 1)][static_cast<size_t>(k)] = h_next;
            if (h_next > 1e-300) {
                for (int i = 0; i < dof_n; ++i) {
                    V[static_cast<size_t>(k + 1)][static_cast<size_t>(i)] = w[static_cast<size_t>(i)] / h_next;
                }
            }
            for (int j = 0; j < k; ++j) {
                const double temp = cs[static_cast<size_t>(j)] * H[static_cast<size_t>(j)][static_cast<size_t>(k)] +
                                    sn[static_cast<size_t>(j)] * H[static_cast<size_t>(j + 1)][static_cast<size_t>(k)];
                H[static_cast<size_t>(j + 1)][static_cast<size_t>(k)] =
                    -sn[static_cast<size_t>(j)] * H[static_cast<size_t>(j)][static_cast<size_t>(k)] +
                    cs[static_cast<size_t>(j)] * H[static_cast<size_t>(j + 1)][static_cast<size_t>(k)];
                H[static_cast<size_t>(j)][static_cast<size_t>(k)] = temp;
            }
            const double hk = H[static_cast<size_t>(k)][static_cast<size_t>(k)];
            const double hk1 = H[static_cast<size_t>(k + 1)][static_cast<size_t>(k)];
            const double denom = std::hypot(hk, hk1);
            if (denom < 1e-300) {
                break;
            }
            cs[static_cast<size_t>(k)] = hk / denom;
            sn[static_cast<size_t>(k)] = hk1 / denom;
            H[static_cast<size_t>(k)][static_cast<size_t>(k)] = denom;
            H[static_cast<size_t>(k + 1)][static_cast<size_t>(k)] = 0.0;
            g[static_cast<size_t>(k + 1)] = -sn[static_cast<size_t>(k)] * g[static_cast<size_t>(k)];
            g[static_cast<size_t>(k)] = cs[static_cast<size_t>(k)] * g[static_cast<size_t>(k)];

            k_done = k + 1;
            ++total_its;
            if (std::abs(g[static_cast<size_t>(k + 1)]) <= target) break;
        }

        if (k_done == 0) break;
        std::vector<double> y(static_cast<size_t>(k_done), 0.0);
        for (int i = k_done - 1; i >= 0; --i) {
            double s = g[static_cast<size_t>(i)];
            for (int j = i + 1; j < k_done; ++j) {
                s -= H[static_cast<size_t>(i)][static_cast<size_t>(j)] * y[static_cast<size_t>(j)];
            }
            const double dii = H[static_cast<size_t>(i)][static_cast<size_t>(i)];
            y[static_cast<size_t>(i)] = (std::abs(dii) > 1e-30) ? (s / dii) : 0.0;
        }
        for (int j = 0; j < k_done; ++j) {
            const double yj = y[static_cast<size_t>(j)];
            const auto& zj = Z[static_cast<size_t>(j)];
            for (int i = 0; i < dof_n; ++i) {
                x[static_cast<size_t>(i)] += yj * zj[static_cast<size_t>(i)];
            }
        }
        matvec(x, ax);
        for (int i = 0; i < dof_n; ++i) r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
        const double new_rnorm = tree_norm(r);
        rep.iterations = total_its;
        rep.final_res = new_rnorm;
        if (!std::isfinite(new_rnorm)) break;
        if (new_rnorm <= target) {
            rep.converged = true;
            break;
        }
        if (new_rnorm >= 0.99999 * rnorm && k_done < m) break;
        rnorm = new_rnorm;
    }
    return rep;
}

// Symmetric Jacobi eigensolver for small matrices G (p <= 40) to extract k smallest modes in GCRO-DR.
inline void smallest_symmetric_eigenvectors(
    int p,
    std::vector<double> g_mat,
    int k_want,
    std::vector<std::vector<double>>& vecs_out
) {
    std::vector<double> v_mat(static_cast<size_t>(p) * p, 0.0);
    for (int i = 0; i < p; ++i) v_mat[static_cast<size_t>(i) * p + i] = 1.0;

    for (int sweep = 0; sweep < 20; ++sweep) {
        double off_max = 0.0;
        for (int r = 0; r < p; ++r) {
            for (int c = r + 1; c < p; ++c) {
                const double grc = g_mat[static_cast<size_t>(r) * p + c];
                off_max = std::max(off_max, std::abs(grc));
                if (std::abs(grc) <= 1e-15) continue;
                const double grr = g_mat[static_cast<size_t>(r) * p + r];
                const double gcc = g_mat[static_cast<size_t>(c) * p + c];
                const double tau = (gcc - grr) / (2.0 * grc);
                const double t = (tau >= 0.0)
                    ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                    : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                const double cs = 1.0 / std::sqrt(1.0 + t * t);
                const double sn = t * cs;

                g_mat[static_cast<size_t>(r) * p + r] = grr - t * grc;
                g_mat[static_cast<size_t>(c) * p + c] = gcc + t * grc;
                g_mat[static_cast<size_t>(r) * p + c] = 0.0;
                g_mat[static_cast<size_t>(c) * p + r] = 0.0;
                for (int q = 0; q < p; ++q) {
                    if (q == r || q == c) continue;
                    const double gqr = g_mat[static_cast<size_t>(q) * p + r];
                    const double gqc = g_mat[static_cast<size_t>(q) * p + c];
                    const double nr = cs * gqr - sn * gqc;
                    const double nc = sn * gqr + cs * gqc;
                    g_mat[static_cast<size_t>(q) * p + r] = nr;
                    g_mat[static_cast<size_t>(r) * p + q] = nr;
                    g_mat[static_cast<size_t>(q) * p + c] = nc;
                    g_mat[static_cast<size_t>(c) * p + q] = nc;
                }
                for (int q = 0; q < p; ++q) {
                    const double vqr = v_mat[static_cast<size_t>(q) * p + r];
                    const double vqc = v_mat[static_cast<size_t>(q) * p + c];
                    v_mat[static_cast<size_t>(q) * p + r] = cs * vqr - sn * vqc;
                    v_mat[static_cast<size_t>(q) * p + c] = sn * vqr + cs * vqc;
                }
            }
        }
        if (off_max <= 1e-13) break;
    }

    std::vector<int> order(static_cast<size_t>(p));
    for (int i = 0; i < p; ++i) order[static_cast<size_t>(i)] = i;
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        return g_mat[static_cast<size_t>(a) * p + a] < g_mat[static_cast<size_t>(b) * p + b];
    });
    const int k = std::min(k_want, p);
    vecs_out.assign(static_cast<size_t>(k), std::vector<double>(static_cast<size_t>(p), 0.0));
    for (int col = 0; col < k; ++col) {
        const int src = order[static_cast<size_t>(col)];
        for (int row = 0; row < p; ++row) {
            vecs_out[static_cast<size_t>(col)][static_cast<size_t>(row)] = v_mat[static_cast<size_t>(row) * p + src];
        }
    }
}

struct GcroDrState {
    std::vector<std::vector<double>> U;
    std::vector<std::vector<double>> C;

    void clear() {
        U.clear();
        C.clear();
    }
};

// Parks et al. (2006) Flexible GCRO-DR with recycled Krylov subspace across outer/time steps.
template <typename MatVec, typename Precond>
inline KrylovReport solve_gcro_dr(
    int dof_n,
    const std::vector<double>& b,
    std::vector<double>& x,
    MatVec&& matvec,
    Precond&& precond,
    GcroDrState& state,
    int k_recycle = 8,
    double tol = 1e-7,
    int max_iters = 120,
    int m_cycle = 24
) {
    KrylovReport rep;
    if (static_cast<int>(x.size()) != dof_n) x.assign(static_cast<size_t>(dof_n), 0.0);
    k_recycle = std::clamp(k_recycle, 1, 16);

    std::vector<double> ax, r(static_cast<size_t>(dof_n), 0.0);
    matvec(x, ax);
    for (int i = 0; i < dof_n; ++i) r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];

    const double b_norm = std::max(tree_norm(b), 1e-30);
    double rnorm = tree_norm(r);
    rep.initial_res = rnorm;
    rep.final_res = rnorm;
    if (!std::isfinite(rnorm) || !std::isfinite(b_norm)) return rep;
    const double target = std::max(tol * b_norm, 1e-14);
    if (std::isfinite(rnorm) && rnorm <= target) {
        rep.converged = true;
        return rep;
    }

    int total_its = 0;
    // Re-align recycled U, C with potentially updated nonlinear operator A: C_j = A * U_j, orthonormalized.
    if (!state.U.empty() && static_cast<int>(state.U[0].size()) == dof_n) {
        std::vector<std::vector<double>> new_U, new_C;
        std::vector<double> ctmp;
        for (size_t idx = 0; idx < state.U.size(); ++idx) {
            std::vector<double> u_cand = state.U[idx];
            const double un = tree_norm(u_cand);
            if (!std::isfinite(un) || un <= 1e-30) continue;
            for (int i = 0; i < dof_n; ++i) u_cand[static_cast<size_t>(i)] /= un;
            matvec(u_cand, ctmp);
            ++total_its;
            for (size_t q = 0; q < new_C.size(); ++q) {
                const double hq = tree_dot(ctmp, new_C[q]);
                for (int i = 0; i < dof_n; ++i) {
                    ctmp[static_cast<size_t>(i)] -= hq * new_C[q][static_cast<size_t>(i)];
                    u_cand[static_cast<size_t>(i)] -= hq * new_U[q][static_cast<size_t>(i)];
                }
            }
            const double cn = tree_norm(ctmp);
            if (std::isfinite(cn) && cn > 1e-12) {
                for (int i = 0; i < dof_n; ++i) {
                    ctmp[static_cast<size_t>(i)] /= cn;
                    u_cand[static_cast<size_t>(i)] /= cn;
                }
                new_U.push_back(std::move(u_cand));
                new_C.push_back(std::move(ctmp));
            }
        }
        state.U = std::move(new_U);
        state.C = std::move(new_C);
    } else {
        state.clear();
    }

    while (total_its < max_iters) {
        const int k_cur = static_cast<int>(state.C.size());
        // Project residual onto C_k^\perp: x <- x + U_k (C_k^T r), r <- r - C_k (C_k^T r)
        for (int q = 0; q < k_cur; ++q) {
            const double alpha_q = tree_dot(state.C[static_cast<size_t>(q)], r);
            for (int i = 0; i < dof_n; ++i) {
                x[static_cast<size_t>(i)] += alpha_q * state.U[static_cast<size_t>(q)][static_cast<size_t>(i)];
                r[static_cast<size_t>(i)] -= alpha_q * state.C[static_cast<size_t>(q)][static_cast<size_t>(i)];
            }
        }
        rnorm = tree_norm(r);
        rep.final_res = rnorm;
        if (rnorm <= target) {
            rep.converged = true;
            break;
        }

        const int m = std::min(m_cycle, max_iters - total_its);
        std::vector<std::vector<double>> V(static_cast<size_t>(m + 1), std::vector<double>(static_cast<size_t>(dof_n), 0.0));
        std::vector<std::vector<double>> Z(static_cast<size_t>(m));
        std::vector<std::vector<double>> B(static_cast<size_t>(k_cur), std::vector<double>(static_cast<size_t>(m), 0.0));
        std::vector<std::vector<double>> H(static_cast<size_t>(m + 1), std::vector<double>(static_cast<size_t>(m), 0.0));
        std::vector<std::vector<double>> H_raw(static_cast<size_t>(m + 1), std::vector<double>(static_cast<size_t>(m), 0.0));
        std::vector<double> g(static_cast<size_t>(m + 1), 0.0), cs(static_cast<size_t>(m), 0.0), sn(static_cast<size_t>(m), 0.0);

        for (int i = 0; i < dof_n; ++i) V[0][static_cast<size_t>(i)] = r[static_cast<size_t>(i)] / rnorm;
        g[0] = rnorm;

        int j_done = 0;
        std::vector<double> w;
        for (int j = 0; j < m; ++j) {
            precond(V[static_cast<size_t>(j)], Z[static_cast<size_t>(j)]);
            matvec(Z[static_cast<size_t>(j)], w);
            const double w_before = tree_norm(w);

            for (int q = 0; q < k_cur; ++q) {
                const double bqj = tree_dot(w, state.C[static_cast<size_t>(q)]);
                B[static_cast<size_t>(q)][static_cast<size_t>(j)] = bqj;
                for (int i = 0; i < dof_n; ++i) w[static_cast<size_t>(i)] -= bqj * state.C[static_cast<size_t>(q)][static_cast<size_t>(i)];
            }
            for (int l = 0; l <= j; ++l) {
                const double hlj = tree_dot(w, V[static_cast<size_t>(l)]);
                H[static_cast<size_t>(l)][static_cast<size_t>(j)] = hlj;
                H_raw[static_cast<size_t>(l)][static_cast<size_t>(j)] = hlj;
                for (int i = 0; i < dof_n; ++i) w[static_cast<size_t>(i)] -= hlj * V[static_cast<size_t>(l)][static_cast<size_t>(i)];
            }
            double h_next = tree_norm(w);
            if (h_next < 0.7 * w_before) {
                for (int q = 0; q < k_cur; ++q) {
                    const double db = tree_dot(w, state.C[static_cast<size_t>(q)]);
                    B[static_cast<size_t>(q)][static_cast<size_t>(j)] += db;
                    for (int i = 0; i < dof_n; ++i) w[static_cast<size_t>(i)] -= db * state.C[static_cast<size_t>(q)][static_cast<size_t>(i)];
                }
                for (int l = 0; l <= j; ++l) {
                    const double dh = tree_dot(w, V[static_cast<size_t>(l)]);
                    H[static_cast<size_t>(l)][static_cast<size_t>(j)] += dh;
                    H_raw[static_cast<size_t>(l)][static_cast<size_t>(j)] += dh;
                    for (int i = 0; i < dof_n; ++i) w[static_cast<size_t>(i)] -= dh * V[static_cast<size_t>(l)][static_cast<size_t>(i)];
                }
                h_next = tree_norm(w);
            }
            H[static_cast<size_t>(j + 1)][static_cast<size_t>(j)] = h_next;
            H_raw[static_cast<size_t>(j + 1)][static_cast<size_t>(j)] = h_next;
            if (h_next > 1e-300) {
                for (int i = 0; i < dof_n; ++i) V[static_cast<size_t>(j + 1)][static_cast<size_t>(i)] = w[static_cast<size_t>(i)] / h_next;
            }

            for (int l = 0; l < j; ++l) {
                const double temp = cs[static_cast<size_t>(l)] * H[static_cast<size_t>(l)][static_cast<size_t>(j)] +
                                    sn[static_cast<size_t>(l)] * H[static_cast<size_t>(l + 1)][static_cast<size_t>(j)];
                H[static_cast<size_t>(l + 1)][static_cast<size_t>(j)] =
                    -sn[static_cast<size_t>(l)] * H[static_cast<size_t>(l)][static_cast<size_t>(j)] +
                    cs[static_cast<size_t>(l)] * H[static_cast<size_t>(l + 1)][static_cast<size_t>(j)];
                H[static_cast<size_t>(l)][static_cast<size_t>(j)] = temp;
            }
            const double hj = H[static_cast<size_t>(j)][static_cast<size_t>(j)];
            const double hj1 = H[static_cast<size_t>(j + 1)][static_cast<size_t>(j)];
            const double denom = std::hypot(hj, hj1);
            if (denom < 1e-300) break;
            cs[static_cast<size_t>(j)] = hj / denom;
            sn[static_cast<size_t>(j)] = hj1 / denom;
            H[static_cast<size_t>(j)][static_cast<size_t>(j)] = denom;
            H[static_cast<size_t>(j + 1)][static_cast<size_t>(j)] = 0.0;
            g[static_cast<size_t>(j + 1)] = -sn[static_cast<size_t>(j)] * g[static_cast<size_t>(j)];
            g[static_cast<size_t>(j)] = cs[static_cast<size_t>(j)] * g[static_cast<size_t>(j)];

            j_done = j + 1;
            ++total_its;
            if (std::abs(g[static_cast<size_t>(j + 1)]) <= target) break;
        }
        if (j_done == 0) break;

        std::vector<double> y(static_cast<size_t>(j_done), 0.0);
        for (int i = j_done - 1; i >= 0; --i) {
            double s = g[static_cast<size_t>(i)];
            for (int l = i + 1; l < j_done; ++l) s -= H[static_cast<size_t>(i)][static_cast<size_t>(l)] * y[static_cast<size_t>(l)];
            const double dii = H[static_cast<size_t>(i)][static_cast<size_t>(i)];
            y[static_cast<size_t>(i)] = (std::abs(dii) > 1e-30) ? (s / dii) : 0.0;
        }
        // Solve decoupled upper-triangular component u = -B * y so A(U_k u + Z y) minimizes ||r||
        for (int q = 0; q < k_cur; ++q) {
            double uq = 0.0;
            for (int j = 0; j < j_done; ++j) uq -= B[static_cast<size_t>(q)][static_cast<size_t>(j)] * y[static_cast<size_t>(j)];
            for (int i = 0; i < dof_n; ++i) x[static_cast<size_t>(i)] += uq * state.U[static_cast<size_t>(q)][static_cast<size_t>(i)];
        }
        for (int j = 0; j < j_done; ++j) {
            const double yj = y[static_cast<size_t>(j)];
            for (int i = 0; i < dof_n; ++i) x[static_cast<size_t>(i)] += yj * Z[static_cast<size_t>(j)][static_cast<size_t>(i)];
        }

        // Update recycled subspace from smallest singular modes of H_tilde^T H_tilde
        const int p = k_cur + j_done;
        if (p > 0) {
            const int rows_ht = k_cur + j_done + 1;
            std::vector<double> ht(static_cast<size_t>(rows_ht) * p, 0.0);
            for (int q = 0; q < k_cur; ++q) {
                ht[static_cast<size_t>(q) * p + q] = 1.0;
                for (int j = 0; j < j_done; ++j) ht[static_cast<size_t>(q) * p + (k_cur + j)] = B[static_cast<size_t>(q)][static_cast<size_t>(j)];
            }
            for (int l = 0; l <= j_done; ++l) {
                for (int j = 0; j < j_done; ++j) {
                    ht[static_cast<size_t>(k_cur + l) * p + (k_cur + j)] = H_raw[static_cast<size_t>(l)][static_cast<size_t>(j)];
                }
            }
            std::vector<double> g_mat(static_cast<size_t>(p) * p, 0.0);
            for (int a = 0; a < p; ++a) {
                for (int b_col = a; b_col < p; ++b_col) {
                    double s = 0.0;
                    for (int row = 0; row < rows_ht; ++row) {
                        s += ht[static_cast<size_t>(row) * p + a] * ht[static_cast<size_t>(row) * p + b_col];
                    }
                    g_mat[static_cast<size_t>(a) * p + b_col] = s;
                    g_mat[static_cast<size_t>(b_col) * p + a] = s;
                }
            }
            std::vector<std::vector<double>> p_vecs;
            smallest_symmetric_eigenvectors(p, std::move(g_mat), k_recycle, p_vecs);

            std::vector<std::vector<double>> next_U, next_C;
            for (size_t idx = 0; idx < p_vecs.size(); ++idx) {
                std::vector<double> u_vec(static_cast<size_t>(dof_n), 0.0);
                std::vector<double> c_vec(static_cast<size_t>(dof_n), 0.0);
                for (int q = 0; q < k_cur; ++q) {
                    const double pq = p_vecs[idx][static_cast<size_t>(q)];
                    for (int i = 0; i < dof_n; ++i) u_vec[static_cast<size_t>(i)] += pq * state.U[static_cast<size_t>(q)][static_cast<size_t>(i)];
                }
                for (int j = 0; j < j_done; ++j) {
                    const double pj = p_vecs[idx][static_cast<size_t>(k_cur + j)];
                    for (int i = 0; i < dof_n; ++i) u_vec[static_cast<size_t>(i)] += pj * Z[static_cast<size_t>(j)][static_cast<size_t>(i)];
                }
                for (int row = 0; row < k_cur; ++row) {
                    double coeff = 0.0;
                    for (int col = 0; col < p; ++col) coeff += ht[static_cast<size_t>(row) * p + col] * p_vecs[idx][static_cast<size_t>(col)];
                    for (int i = 0; i < dof_n; ++i) c_vec[static_cast<size_t>(i)] += coeff * state.C[static_cast<size_t>(row)][static_cast<size_t>(i)];
                }
                for (int row = 0; row <= j_done; ++row) {
                    double coeff = 0.0;
                    for (int col = 0; col < p; ++col) coeff += ht[static_cast<size_t>(k_cur + row) * p + col] * p_vecs[idx][static_cast<size_t>(col)];
                    for (int i = 0; i < dof_n; ++i) c_vec[static_cast<size_t>(i)] += coeff * V[static_cast<size_t>(row)][static_cast<size_t>(i)];
                }
                for (size_t q = 0; q < next_C.size(); ++q) {
                    const double dq = tree_dot(c_vec, next_C[q]);
                    for (int i = 0; i < dof_n; ++i) {
                        c_vec[static_cast<size_t>(i)] -= dq * next_C[q][static_cast<size_t>(i)];
                        u_vec[static_cast<size_t>(i)] -= dq * next_U[q][static_cast<size_t>(i)];
                    }
                }
                const double cn = tree_norm(c_vec);
                if (cn > 1e-12) {
                    for (int i = 0; i < dof_n; ++i) {
                        c_vec[static_cast<size_t>(i)] /= cn;
                        u_vec[static_cast<size_t>(i)] /= cn;
                    }
                    next_U.push_back(std::move(u_vec));
                    next_C.push_back(std::move(c_vec));
                }
            }
            state.U = std::move(next_U);
            state.C = std::move(next_C);
        }

        matvec(x, ax);
        for (int i = 0; i < dof_n; ++i) r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
        const double new_rnorm = tree_norm(r);
        rep.iterations = total_its;
        rep.final_res = new_rnorm;
        if (!std::isfinite(new_rnorm)) break;
        if (new_rnorm <= target) {
            rep.converged = true;
            break;
        }
        if (new_rnorm >= 0.99999 * rnorm && j_done < m) break;
        rnorm = new_rnorm;
    }
    return rep;
}

// Mimetic Polyhedral Hodge-Star conductance matrix entry M_P(f1, f2) for skewed Class-1 polyhedra (Snippet 23).
inline double mimetic_polyhedral_conductance_entry(
    int f1,
    int f2,
    double v_p,
    double kappa_iso,
    const Vec3* n_p,
    const Vec3* r_p,
    const double rtr_inv[3][3]
) noexcept {
    const double consistency = (kappa_iso / std::max(v_p, 1e-30)) * dot(n_p[f1], n_p[f2]);
    const double gamma_p = (3.0 * kappa_iso) / std::cbrt(std::max(v_p, 1e-30));
    const Vec3 rf2 = r_p[f2];
    const Vec3 g_rf2{
        rtr_inv[0][0] * rf2.x + rtr_inv[0][1] * rf2.y + rtr_inv[0][2] * rf2.z,
        rtr_inv[1][0] * rf2.x + rtr_inv[1][1] * rf2.y + rtr_inv[1][2] * rf2.z,
        rtr_inv[2][0] * rf2.x + rtr_inv[2][1] * rf2.y + rtr_inv[2][2] * rf2.z,
    };
    const double proj = (f1 == f2 ? 1.0 : 0.0) - dot(r_p[f1], g_rf2);
    return consistency + gamma_p * proj;
}

} // namespace cfd_solver::linear
