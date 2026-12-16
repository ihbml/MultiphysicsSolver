#pragma once

#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cfd_solver::linear {

template <class T>
struct CSR {
    int n = 0;
    int cols = 0; // Optional column count for rectangular prolongation/restriction CSR
    std::vector<int> row;
    std::vector<int> col;
    std::vector<T> val;

    int num_cols() const noexcept { return (cols > 0) ? cols : n; }

    void multiply_into(const std::vector<T>& x, std::vector<T>& y) const {
        if (static_cast<int>(x.size()) < num_cols()) {
            throw std::invalid_argument("CSR multiply vector too small");
        }
        y.resize(static_cast<size_t>(n));
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n > 2048)
        for (int i = 0; i < n; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                T sum = T(0);
                for (int k = row[static_cast<size_t>(i)]; k < row[static_cast<size_t>(i) + 1]; ++k) {
                    sum += val[static_cast<size_t>(k)] * x[static_cast<size_t>(col[static_cast<size_t>(k)])];
                }
                y[static_cast<size_t>(i)] = sum;
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("CSR multiply failed in OpenMP region");
        }
    }

    std::vector<T> multiply(const std::vector<T>& x) const {
        std::vector<T> y;
        multiply_into(x, y);
        return y;
    }

    T infinity_norm() const noexcept {
        T m = T(0);
        for (int i = 0; i < n; ++i) {
            T s = T(0);
            for (int k = row[static_cast<size_t>(i)]; k < row[static_cast<size_t>(i) + 1]; ++k) {
                s += std::abs(val[static_cast<size_t>(k)]);
            }
            m = std::max(m, s);
        }
        return m;
    }
};

struct SparsityMap {
    int n = 0;
    std::vector<int> row;
    std::vector<int> col;
    std::vector<int> diag_pos;
    // Flat incidence -> CSR entry index for rapid lock-free cell row assembly
    std::vector<int> cell_face_csr_pos;

    CSR<double> create_zero_matrix() const {
        CSR<double> m;
        m.n = n;
        m.row = row;
        m.col = col;
        m.val.assign(col.size(), 0.0);
        return m;
    }
};

inline SparsityMap build_cell_sparsity(const FvmMeshLayout& mesh) {
    SparsityMap sp;
    const int n = static_cast<int>(mesh.n_cells);
    sp.n = n;
    sp.row.resize(static_cast<size_t>(n) + 1, 0);
    sp.diag_pos.resize(static_cast<size_t>(n), -1);
    const size_t inc_size = mesh.cell_faces.faces.size();
    sp.cell_face_csr_pos.resize(inc_size, -1);

    std::vector<std::vector<int>> row_cols(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        int64_t b = 0, e = 0;
        mesh.cell_faces.row_bounds(i, b, e);
        auto& cols = row_cols[static_cast<size_t>(i)];
        cols.reserve(static_cast<size_t>(e - b) + 1);
        cols.push_back(i);
        for (int64_t k = b; k < e; ++k) {
            const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
            const int64_t p = mesh.faces.owner[static_cast<size_t>(f)];
            const int64_t q = mesh.faces.neighbor[static_cast<size_t>(f)];
            const int64_t other = (p == i) ? q : p;
            if (other >= 0) {
                cols.push_back(static_cast<int>(other));
            }
        }
        std::sort(cols.begin(), cols.end());
        cols.erase(std::unique(cols.begin(), cols.end()), cols.end());
        sp.row[static_cast<size_t>(i) + 1] = sp.row[static_cast<size_t>(i)] + static_cast<int>(cols.size());
    }

    sp.col.resize(static_cast<size_t>(sp.row[static_cast<size_t>(n)]));
    for (int i = 0; i < n; ++i) {
        const int r0 = sp.row[static_cast<size_t>(i)];
        const auto& cols = row_cols[static_cast<size_t>(i)];
        for (size_t j = 0; j < cols.size(); ++j) {
            const int pos = r0 + static_cast<int>(j);
            sp.col[static_cast<size_t>(pos)] = cols[j];
            if (cols[j] == i) {
                sp.diag_pos[static_cast<size_t>(i)] = pos;
            }
        }
        int64_t b = 0, e = 0;
        mesh.cell_faces.row_bounds(i, b, e);
        for (int64_t k = b; k < e; ++k) {
            const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
            const int64_t p = mesh.faces.owner[static_cast<size_t>(f)];
            const int64_t q = mesh.faces.neighbor[static_cast<size_t>(f)];
            const int64_t other = (p == i) ? q : p;
            if (other >= 0) {
                const int target = static_cast<int>(other);
                auto it = std::lower_bound(cols.begin(), cols.end(), target);
                sp.cell_face_csr_pos[static_cast<size_t>(k)] =
                    r0 + static_cast<int>(std::distance(cols.begin(), it));
            }
        }
    }
    return sp;
}

template <class T>
inline CSR<T> build_csr_from_triplets(
    int n,
    const std::vector<std::pair<int, std::pair<int, T>>>& triplets,
    int cols = 0
) {
    CSR<T> a;
    a.n = n;
    a.cols = cols;
    a.row.assign(static_cast<size_t>(n) + 1, 0);
    if (triplets.empty()) return a;

    std::vector<std::vector<std::pair<int, T>>> by_row(static_cast<size_t>(n));
    for (const auto& t : triplets) {
        by_row[static_cast<size_t>(t.first)].push_back(t.second);
    }
    for (int i = 0; i < n; ++i) {
        auto& r = by_row[static_cast<size_t>(i)];
        std::sort(r.begin(), r.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        int merged = 0;
        for (size_t k = 0; k < r.size(); ++k) {
            if (merged > 0 && r[static_cast<size_t>(merged) - 1].first == r[k].first) {
                r[static_cast<size_t>(merged) - 1].second += r[k].second;
            } else {
                r[static_cast<size_t>(merged)] = r[k];
                ++merged;
            }
        }
        r.resize(static_cast<size_t>(merged));
        a.row[static_cast<size_t>(i) + 1] = a.row[static_cast<size_t>(i)] + merged;
    }
    a.col.resize(static_cast<size_t>(a.row[static_cast<size_t>(n)]));
    a.val.resize(static_cast<size_t>(a.row[static_cast<size_t>(n)]));
    for (int i = 0; i < n; ++i) {
        const int r0 = a.row[static_cast<size_t>(i)];
        const auto& r = by_row[static_cast<size_t>(i)];
        for (size_t k = 0; k < r.size(); ++k) {
            a.col[static_cast<size_t>(r0) + k] = r[k].first;
            a.val[static_cast<size_t>(r0) + k] = r[k].second;
        }
    }
    return a;
}

template <class T>
inline CSR<T> transpose_csr(const CSR<T>& a, int cols) {
    std::vector<std::pair<int, std::pair<int, T>>> trips;
    trips.reserve(a.val.size());
    for (int i = 0; i < a.n; ++i) {
        for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
            const T v = a.val[static_cast<size_t>(k)];
            if (std::abs(v) > T(0)) {
                trips.push_back({a.col[static_cast<size_t>(k)], {i, v}});
            }
        }
    }
    return build_csr_from_triplets(cols, trips, a.n);
}

template <class T>
inline std::vector<T> dense_solve(const CSR<T>& a, std::vector<T> b) {
    const int n = a.n;
    if (n <= 0) return {};
    std::vector<T> m(static_cast<size_t>(n) * static_cast<size_t>(n), T(0));
    for (int i = 0; i < n; ++i) {
        for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
            m[static_cast<size_t>(i) * static_cast<size_t>(n) + static_cast<size_t>(a.col[static_cast<size_t>(k)])] +=
                a.val[static_cast<size_t>(k)];
        }
    }
    for (int k = 0; k < n; ++k) {
        int pivot = k;
        for (int i = k + 1; i < n; ++i) {
            if (std::abs(m[static_cast<size_t>(i) * n + k]) > std::abs(m[static_cast<size_t>(pivot) * n + k])) {
                pivot = i;
            }
        }
        if (std::abs(m[static_cast<size_t>(pivot) * n + k]) < T(1e-24)) {
            m[static_cast<size_t>(k) * n + k] += T(1e-12);
        } else if (pivot != k) {
            for (int j = k; j < n; ++j) {
                std::swap(m[static_cast<size_t>(k) * n + j], m[static_cast<size_t>(pivot) * n + j]);
            }
            std::swap(b[static_cast<size_t>(k)], b[static_cast<size_t>(pivot)]);
        }
        const T d = m[static_cast<size_t>(k) * n + k];
        for (int i = k + 1; i < n; ++i) {
            const T f = m[static_cast<size_t>(i) * n + k] / d;
            for (int j = k + 1; j < n; ++j) {
                m[static_cast<size_t>(i) * n + j] -= f * m[static_cast<size_t>(k) * n + j];
            }
            b[static_cast<size_t>(i)] -= f * b[static_cast<size_t>(k)];
        }
    }
    std::vector<T> x(static_cast<size_t>(n), T(0));
    for (int i = n - 1; i >= 0; --i) {
        T s = b[static_cast<size_t>(i)];
        for (int j = i + 1; j < n; ++j) {
            s -= m[static_cast<size_t>(i) * n + j] * x[static_cast<size_t>(j)];
        }
        x[static_cast<size_t>(i)] = s / m[static_cast<size_t>(i) * n + i];
    }
    return x;
}

} // namespace cfd_solver::linear

#include "amg_precond.hpp"

namespace cfd_solver::linear {

struct SolveReport {
    std::vector<double> x;
    int iterations = 0;
    bool converged = false;
    bool stagnated = false;
    bool round_limited = false;
    double eta_round = 0.0;
    double fp32_floor = 0.0;
};

inline void assess_residual(const CSR<double>& a, const std::vector<double>& b, SolveReport& out) {
    const auto ax = a.multiply(out.x);
    double rn = 0.0, xn = 0.0, bn = 0.0;
    for (int i = 0; i < a.n; ++i) {
        rn = std::max(rn, std::abs(b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)]));
        xn = std::max(xn, std::abs(out.x[static_cast<size_t>(i)]));
        bn = std::max(bn, std::abs(b[static_cast<size_t>(i)]));
    }
    const double a_inf = a.infinity_norm();
    const double denom = a_inf * xn + bn + std::numeric_limits<double>::min();
    out.eta_round = rn / denom;
    out.fp32_floor = static_cast<double>(std::numeric_limits<float>::epsilon()) * a_inf * xn / denom;
    out.round_limited = out.stagnated && (out.eta_round <= 8.0 * out.fp32_floor);
}

inline SolveReport solve_bicgstab(
    const CSR<double>& a,
    const std::vector<double>& b,
    const AMG* amg_pre = nullptr,
    double tol = 1e-11,
    int max_steps = 500,
    const std::vector<double>* x_init = nullptr,
    double rel_drop = 0.0
) {
    const int n = a.n;
    SolveReport out;
    out.x = x_init ? *x_init : std::vector<double>(static_cast<size_t>(n), 0.0);

    std::vector<double> inv_diag(static_cast<size_t>(n), 1.0);
    if (!amg_pre) {
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
                if (a.col[static_cast<size_t>(k)] == i && std::abs(a.val[static_cast<size_t>(k)]) > 1e-30) {
                    inv_diag[static_cast<size_t>(i)] = 1.0 / a.val[static_cast<size_t>(k)];
                    break;
                }
            }
        }
    }

    AMGWorkspace amg_wk;
    auto apply_pre_into = [&](const std::vector<double>& vin, std::vector<double>& zout) {
        if (amg_pre) {
            amg_pre->apply_fp32_into(vin, zout, amg_wk, 1);
            return;
        }
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            zout[static_cast<size_t>(i)] = vin[static_cast<size_t>(i)] * inv_diag[static_cast<size_t>(i)];
        }
    };

    std::vector<double> ax(static_cast<size_t>(n), 0.0);
    a.multiply_into(out.x, ax);
    std::vector<double> r(static_cast<size_t>(n));
    #pragma omp parallel for schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) {
        r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
    }
    const double b_norm = std::max(tree_norm(b), 1e-30);
    const double r0_norm = tree_norm(r);
    const double target = std::max(tol * b_norm, (rel_drop > 0.0) ? (rel_drop * r0_norm) : 0.0);
    if (r0_norm <= tol * b_norm) {
        out.converged = true;
        assess_residual(a, b, out);
        return out;
    }

    std::vector<double> r0 = r;
    std::vector<double> p(static_cast<size_t>(n), 0.0);
    std::vector<double> v(static_cast<size_t>(n), 0.0);
    std::vector<double> s(static_cast<size_t>(n), 0.0);
    std::vector<double> ph(static_cast<size_t>(n), 0.0);
    std::vector<double> sh(static_cast<size_t>(n), 0.0);
    std::vector<double> t(static_cast<size_t>(n), 0.0);
    double rho_old = 1.0, alpha = 1.0, omega = 1.0;

    for (int it = 0; it < max_steps; ++it) {
        const double rn = tree_norm(r);
        if (it > 0 && rn <= target) {
            out.converged = true;
            break;
        }
        const double rho = tree_dot(r0, r);
        if (std::abs(rho) < 1e-300 || std::abs(omega) < 1e-300) {
            out.stagnated = true;
            break;
        }
        const double beta = (rho / rho_old) * (alpha / omega);
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            p[static_cast<size_t>(i)] = r[static_cast<size_t>(i)] +
                beta * (p[static_cast<size_t>(i)] - omega * v[static_cast<size_t>(i)]);
        }
        apply_pre_into(p, ph);
        a.multiply_into(ph, v);
        const double den = tree_dot(r0, v);
        if (std::abs(den) < 1e-300) {
            out.stagnated = true;
            break;
        }
        alpha = rho / den;
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            s[static_cast<size_t>(i)] = r[static_cast<size_t>(i)] - alpha * v[static_cast<size_t>(i)];
        }
        if (tree_norm(s) <= target) {
            #pragma omp parallel for schedule(static) if (n > 4096)
            for (int i = 0; i < n; ++i) {
                out.x[static_cast<size_t>(i)] += alpha * ph[static_cast<size_t>(i)];
            }
            ++out.iterations;
            out.converged = true;
            break;
        }
        apply_pre_into(s, sh);
        a.multiply_into(sh, t);
        const double tt = tree_dot(t, t);
        if (tt < 1e-300) {
            out.stagnated = true;
            break;
        }
        omega = tree_dot(t, s) / tt;
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            out.x[static_cast<size_t>(i)] += alpha * ph[static_cast<size_t>(i)] + omega * sh[static_cast<size_t>(i)];
            r[static_cast<size_t>(i)] = s[static_cast<size_t>(i)] - omega * t[static_cast<size_t>(i)];
        }
        rho_old = rho;
        ++out.iterations;

        if (it % 8 == 7) {
            a.multiply_into(out.x, ax);
            #pragma omp parallel for schedule(static) if (n > 4096)
            for (int i = 0; i < n; ++i) {
                r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
            }
        }
    }
    if (rel_drop <= 0.0) assess_residual(a, b, out);
    return out;
}

inline SolveReport solve_fgmres_amg(
    const CSR<double>& a,
    const std::vector<double>& b,
    const AMG& pre,
    double tol = 1e-11,
    int max_iters = 120,
    int restart = 25,
    double rel_drop = 0.0
) {
    const int n = a.n;
    SolveReport out;
    out.x.assign(static_cast<size_t>(n), 0.0);
    const double b_norm = std::max(tree_norm(b), 1e-30);
    std::vector<double> r = b;
    double rnorm = tree_norm(r);
    const double target = std::max(tol * b_norm, (rel_drop > 0.0) ? (rel_drop * rnorm) : 0.0);
    if (rnorm <= tol * b_norm) {
        out.converged = true;
        assess_residual(a, b, out);
        return out;
    }

    AMGWorkspace amg_wk;
    std::vector<double> w(static_cast<size_t>(n), 0.0);
    std::vector<double> ax(static_cast<size_t>(n), 0.0);
    int total_its = 0;
    while (total_its < max_iters) {
        const int m = std::min(restart, max_iters - total_its);
        std::vector<std::vector<double>> V(static_cast<size_t>(m + 1), std::vector<double>(static_cast<size_t>(n), 0.0));
        std::vector<std::vector<double>> Z(static_cast<size_t>(m), std::vector<double>(static_cast<size_t>(n), 0.0));
        std::vector<std::vector<double>> H(static_cast<size_t>(m + 1), std::vector<double>(static_cast<size_t>(m), 0.0));
        std::vector<double> g(static_cast<size_t>(m + 1), 0.0);
        std::vector<double> cs(static_cast<size_t>(m), 0.0), sn(static_cast<size_t>(m), 0.0);

        const double inv_rn = 1.0 / rnorm;
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) V[0][static_cast<size_t>(i)] = r[static_cast<size_t>(i)] * inv_rn;
        g[0] = rnorm;

        int k_done = 0;
        for (int k = 0; k < m; ++k) {
            pre.apply_fp32_into(V[static_cast<size_t>(k)], Z[static_cast<size_t>(k)], amg_wk, 1);
            a.multiply_into(Z[static_cast<size_t>(k)], w);
            for (int j = 0; j <= k; ++j) {
                const double hij = tree_dot(w, V[static_cast<size_t>(j)]);
                H[static_cast<size_t>(j)][static_cast<size_t>(k)] = hij;
                const auto& vj = V[static_cast<size_t>(j)];
                #pragma omp parallel for schedule(static) if (n > 4096)
                for (int i = 0; i < n; ++i) {
                    w[static_cast<size_t>(i)] -= hij * vj[static_cast<size_t>(i)];
                }
            }
            const double h_next = tree_norm(w);
            H[static_cast<size_t>(k + 1)][static_cast<size_t>(k)] = h_next;
            if (h_next > 1e-300) {
                const double inv_h = 1.0 / h_next;
                auto& vk1 = V[static_cast<size_t>(k + 1)];
                #pragma omp parallel for schedule(static) if (n > 4096)
                for (int i = 0; i < n; ++i) vk1[static_cast<size_t>(i)] = w[static_cast<size_t>(i)] * inv_h;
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
                out.stagnated = true;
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

        std::vector<double> y(static_cast<size_t>(k_done), 0.0);
        for (int i = k_done - 1; i >= 0; --i) {
            double s = g[static_cast<size_t>(i)];
            for (int j = i + 1; j < k_done; ++j) {
                s -= H[static_cast<size_t>(i)][static_cast<size_t>(j)] * y[static_cast<size_t>(j)];
            }
            y[static_cast<size_t>(i)] = s / H[static_cast<size_t>(i)][static_cast<size_t>(i)];
        }
        for (int j = 0; j < k_done; ++j) {
            const double yj = y[static_cast<size_t>(j)];
            const auto& zj = Z[static_cast<size_t>(j)];
            #pragma omp parallel for schedule(static) if (n > 4096)
            for (int i = 0; i < n; ++i) {
                out.x[static_cast<size_t>(i)] += yj * zj[static_cast<size_t>(i)];
            }
        }
        a.multiply_into(out.x, ax);
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
        const double new_rnorm = tree_norm(r);
        out.iterations = total_its;
        if (new_rnorm <= target) {
            out.converged = true;
            break;
        }
        if (new_rnorm >= 0.9999 * rnorm) {
            out.stagnated = true;
            break;
        }
        rnorm = new_rnorm;
    }

    if (rel_drop <= 0.0) assess_residual(a, b, out);
    return out;
}

inline SolveReport solve_sym_gs(
    const CSR<double>& a,
    const std::vector<double>& b,
    double tol = 1e-8,
    int max_iters = 20,
    const std::vector<double>* x_init = nullptr,
    double rel_drop = 0.1
) {
    const int n = a.n;
    SolveReport out;
    out.x = x_init ? *x_init : std::vector<double>(static_cast<size_t>(n), 0.0);
    std::vector<double> inv_d(static_cast<size_t>(n), 1.0);
    for (int i = 0; i < n; ++i) {
        for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
            if (a.col[static_cast<size_t>(k)] == i) {
                const double d = a.val[static_cast<size_t>(k)];
                if (std::abs(d) > 1e-30) inv_d[static_cast<size_t>(i)] = 1.0 / d;
                break;
            }
        }
    }
    const double b_norm = std::max(tree_norm(b), 1e-30);
    std::vector<double> ax(static_cast<size_t>(n), 0.0);
    auto calc_rnorm = [&]() -> double {
        a.multiply_into(out.x, ax);
        double s = 0.0;
        for (int i = 0; i < n; ++i) {
            const double ri = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
            s += ri * ri;
        }
        return std::sqrt(s);
    };
    const double r0 = calc_rnorm();
    const double target = std::max(tol * b_norm, (rel_drop > 0.0) ? (rel_drop * r0) : 0.0);
    if (r0 <= tol * b_norm) {
        out.converged = true;
        return out;
    }
    for (int it = 1; it <= max_iters; ++it) {
        for (int i = 0; i < n; ++i) {
            double s = b[static_cast<size_t>(i)];
            const int r_beg = a.row[static_cast<size_t>(i)];
            const int r_end = a.row[static_cast<size_t>(i) + 1];
            for (int k = r_beg; k < r_end; ++k) {
                const int j = a.col[static_cast<size_t>(k)];
                if (j != i) s -= a.val[static_cast<size_t>(k)] * out.x[static_cast<size_t>(j)];
            }
            out.x[static_cast<size_t>(i)] = s * inv_d[static_cast<size_t>(i)];
        }
        for (int i = n - 1; i >= 0; --i) {
            double s = b[static_cast<size_t>(i)];
            const int r_beg = a.row[static_cast<size_t>(i)];
            const int r_end = a.row[static_cast<size_t>(i) + 1];
            for (int k = r_beg; k < r_end; ++k) {
                const int j = a.col[static_cast<size_t>(k)];
                if (j != i) s -= a.val[static_cast<size_t>(k)] * out.x[static_cast<size_t>(j)];
            }
            out.x[static_cast<size_t>(i)] = s * inv_d[static_cast<size_t>(i)];
        }
        out.iterations = it;
        if (it == 1 || (it % 2 == 0) || it == max_iters) {
            const double rn = calc_rnorm();
            if (rn <= target) {
                out.converged = true;
                break;
            }
        }
    }
    return out;
}

inline SolveReport solve_pressure_system(
    const CSR<double>& a,
    const std::vector<double>& b,
    int linear_mode,
    double tol = 1e-11,
    int max_iters = 250,
    const AMG* cached_amg = nullptr,
    double rel_drop = 0.0
) {
    const double b_norm = tree_norm(b);
    if (b_norm == 0.0) {
        SolveReport zero;
        zero.x.assign(static_cast<size_t>(a.n), 0.0);
        zero.converged = true;
        return zero;
    }
    AMG local_amg;
    const AMG* amg_ptr = cached_amg;
    if (!amg_ptr) {
        local_amg = AMG(a);
        amg_ptr = &local_amg;
    }
    SolveReport rep = solve_fgmres_amg(a, b, *amg_ptr, tol, max_iters, 25, rel_drop);
    if ((!rep.converged || linear_mode == 1) && rel_drop <= 0.0) {
        auto rep2 = solve_bicgstab(a, b, amg_ptr, tol, max_iters * 2, &rep.x, rel_drop);
        if (rep2.converged || rep2.eta_round < rep.eta_round) {
            rep = std::move(rep2);
        }
    }
    if (!rep.converged && rel_drop <= 0.0) {
        // FP64 Jacobi-preconditioned BiCGStab fallback prevents FP32 floor stagnation
        auto rep3 = solve_bicgstab(a, b, nullptr, tol, std::max(600, max_iters * 4), &rep.x, 0.0);
        if (rep3.converged || rep3.eta_round < rep.eta_round) {
            rep = std::move(rep3);
        }
    }
    return rep;
}

// Explicit pressure null-space contract for all-Neumann/closed domains (e.g. Lid-Driven Cavity):
// Deterministic volume-weighted mean projection prevents FP32-AMG null-space drift.
inline void project_volume_weighted_zero_mean(
    std::vector<double>& field,
    const AlignedDoubleVec& volume,
    const std::vector<int32_t>& region,
    int32_t active_region = 0
) {
    const int64_t n = static_cast<int64_t>(field.size());
    const double sum_vp = deterministic_tree_reduce(n, [&](int64_t i) -> double {
        const size_t si = static_cast<size_t>(i);
        return (region[si] == active_region) ? (volume[si] * field[si]) : 0.0;
    });
    const double sum_v = deterministic_tree_reduce(n, [&](int64_t i) -> double {
        const size_t si = static_cast<size_t>(i);
        return (region[si] == active_region) ? volume[si] : 0.0;
    });
    if (sum_v > 0.0) {
        const double mean = sum_vp / sum_v;
        for (int64_t i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] == active_region) field[si] -= mean;
        }
    }
}

} // namespace cfd_solver::linear
