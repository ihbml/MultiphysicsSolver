#pragma once

#include "linear_solvers.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cfd_solver::linear {

template <int B>
struct alignas(64) BlockMat {
    double m[B][B]{};

    void set_zero() noexcept {
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) m[r][c] = 0.0;
        }
    }

    void set_identity(double scale = 1.0) noexcept {
        set_zero();
        for (int i = 0; i < B; ++i) m[i][i] = scale;
    }

    void add_scaled(const BlockMat<B>& other, double s) noexcept {
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) m[r][c] += s * other.m[r][c];
        }
    }

    double frobenius_norm_sq() const noexcept {
        double acc = 0.0;
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) acc += m[r][c] * m[r][c];
        }
        return acc;
    }
};

template <int B>
inline void solve_small_block(BlockMat<B> a, const double rhs[B], double x[B]) noexcept {
    double b[B]{};
    for (int i = 0; i < B; ++i) b[i] = rhs[i];

    for (int k = 0; k < B; ++k) {
        int piv = k;
        double best = std::abs(a.m[k][k]);
        for (int i = k + 1; i < B; ++i) {
            const double v = std::abs(a.m[i][k]);
            if (v > best) {
                best = v;
                piv = i;
            }
        }
        if (best < 1e-24) {
            a.m[k][k] = (a.m[k][k] >= 0.0) ? 1e-18 : -1e-18;
        } else if (piv != k) {
            for (int j = k; j < B; ++j) std::swap(a.m[k][j], a.m[piv][j]);
            std::swap(b[k], b[piv]);
        }
        const double inv_d = 1.0 / a.m[k][k];
        for (int i = k + 1; i < B; ++i) {
            const double factor = a.m[i][k] * inv_d;
            for (int j = k + 1; j < B; ++j) {
                a.m[i][j] -= factor * a.m[k][j];
            }
            b[i] -= factor * b[k];
        }
    }
    for (int i = B - 1; i >= 0; --i) {
        double s = b[i];
        for (int j = i + 1; j < B; ++j) s -= a.m[i][j] * x[j];
        x[i] = s / a.m[i][i];
    }
}

template <int B>
inline void invert_small_block(const BlockMat<B>& a, BlockMat<B>& inv) noexcept {
    BlockMat<B> aug = a;
    inv.set_identity(1.0);
    for (int k = 0; k < B; ++k) {
        int piv = k;
        double best = std::abs(aug.m[k][k]);
        for (int i = k + 1; i < B; ++i) {
            const double v = std::abs(aug.m[i][k]);
            if (v > best) {
                best = v;
                piv = i;
            }
        }
        if (best < 1e-24) {
            aug.m[k][k] = (aug.m[k][k] >= 0.0) ? 1e-18 : -1e-18;
        } else if (piv != k) {
            for (int j = 0; j < B; ++j) {
                std::swap(aug.m[k][j], aug.m[piv][j]);
                std::swap(inv.m[k][j], inv.m[piv][j]);
            }
        }
        const double inv_d = 1.0 / aug.m[k][k];
        for (int j = 0; j < B; ++j) {
            aug.m[k][j] *= inv_d;
            inv.m[k][j] *= inv_d;
        }
        for (int i = 0; i < B; ++i) {
            if (i == k) continue;
            const double factor = aug.m[i][k];
            for (int j = 0; j < B; ++j) {
                aug.m[i][j] -= factor * aug.m[k][j];
                inv.m[i][j] -= factor * inv.m[k][j];
            }
        }
    }
}

template <int B>
struct BSR {
    int n = 0;
    std::vector<int> row;
    std::vector<int> col;
    std::vector<int> diag_pos;
    std::vector<BlockMat<B>> val;

    static BSR<B> from_sparsity(const SparsityMap& sp) {
        BSR<B> mat;
        mat.n = sp.n;
        mat.row = sp.row;
        mat.col = sp.col;
        mat.diag_pos = sp.diag_pos;
        mat.val.resize(sp.col.size());
        return mat;
    }

    int dof_size() const noexcept { return n * B; }

    void set_zero_values() {
        const int64_t nnz = static_cast<int64_t>(val.size());
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (nnz > 4096)
        for (int64_t k = 0; k < nnz; ++k) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                val[static_cast<size_t>(k)].set_zero();
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("BSR::set_zero_values failed in OpenMP region");
        }
    }

    void multiply_into(const std::vector<double>& x, std::vector<double>& y) const {
        const size_t expected = static_cast<size_t>(n) * static_cast<size_t>(B);
        if (x.size() < expected) {
            throw std::invalid_argument("BSR multiply vector too small");
        }
        if (y.size() != expected) {
            y.resize(expected);
        }
        std::atomic<bool> failed{false};

        #pragma omp parallel for schedule(static) if (n > 1024)
        for (int i = 0; i < n; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                double acc[B]{};
                const int r0 = row[static_cast<size_t>(i)];
                const int r1 = row[static_cast<size_t>(i) + 1];
                for (int k = r0; k < r1; ++k) {
                    const int j = col[static_cast<size_t>(k)];
                    const BlockMat<B>& blk = val[static_cast<size_t>(k)];
                    const double* xj = &x[static_cast<size_t>(j) * B];
                    for (int r = 0; r < B; ++r) {
                        double s = 0.0;
                        for (int c = 0; c < B; ++c) {
                            s += blk.m[r][c] * xj[c];
                        }
                        acc[r] += s;
                    }
                }
                double* yi = &y[static_cast<size_t>(i) * B];
                for (int r = 0; r < B; ++r) yi[r] = acc[r];
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("BSR::multiply_into failed in OpenMP region");
        }
    }

    std::vector<double> multiply(const std::vector<double>& x) const {
        std::vector<double> y;
        multiply_into(x, y);
        return y;
    }

    CSR<double> extract_scalar_component(int comp_r, int comp_c = -1) const {
        const int cc = (comp_c < 0) ? comp_r : comp_c;
        CSR<double> out;
        out.n = n;
        out.cols = n;
        out.row = row;
        out.col = col;
        out.val.resize(val.size(), 0.0);
        std::atomic<bool> failed{false};
        const int64_t nnz = static_cast<int64_t>(val.size());

        #pragma omp parallel for schedule(static) if (nnz > 4096)
        for (int64_t k = 0; k < nnz; ++k) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                out.val[static_cast<size_t>(k)] = val[static_cast<size_t>(k)].m[comp_r][cc];
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("BSR::extract_scalar_component failed");
        }
        return out;
    }

    // Quasi-IMPES pressure Schur approximation (Stuben / Gries / Two-Stage CPR):
    // For each cell row i, w_c = -A_ii[3][c] / A_ii[c][c] cancels the dominant
    // velocity-pressure coupling on row 3 before scalar AMG coarsening.
    CSR<double> extract_quasi_impes_pressure_csr(
        std::vector<double>& w_u,
        std::vector<double>& w_v,
        std::vector<double>& w_w
    ) const {
        w_u.assign(static_cast<size_t>(n), 0.0);
        w_v.assign(static_cast<size_t>(n), 0.0);
        w_w.assign(static_cast<size_t>(n), 0.0);

        CSR<double> app;
        app.n = n;
        app.cols = n;
        app.row = row;
        app.col = col;
        app.val.assign(val.size(), 0.0);

        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n > 1024)
        for (int i = 0; i < n; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                const BlockMat<B>& dblk = val[static_cast<size_t>(diag_pos[si])];
                auto safe_weight = [&](int c) -> double {
                    const double dc = dblk.m[c][c];
                    if (std::abs(dc) < 1e-20) return 0.0;
                    return -dblk.m[3][c] / dc;
                };
                const double wu = safe_weight(0);
                const double wv = safe_weight(1);
                const double ww = safe_weight(2);
                w_u[si] = wu;
                w_v[si] = wv;
                w_w[si] = ww;

                const int r0 = row[si];
                const int r1 = row[si + 1];
                for (int k = r0; k < r1; ++k) {
                    const BlockMat<B>& blk = val[static_cast<size_t>(k)];
                    const double entry =
                        blk.m[3][3] + wu * blk.m[0][3] + wv * blk.m[1][3] + ww * blk.m[2][3];
                    app.val[static_cast<size_t>(k)] = entry;
                }
                // Guard against near-zero diagonal on decoupled/solid cells
                const size_t dpos = static_cast<size_t>(diag_pos[si]);
                if (std::abs(app.val[dpos]) < 1e-18) {
                    app.val[dpos] = (app.val[dpos] >= 0.0) ? 1.0 : -1.0;
                }
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("extract_quasi_impes_pressure_csr failed in OpenMP region");
        }
        return app;
    }
};

template <int B>
class BlockJacobiSmoother {
    int n_ = 0;
    std::vector<BlockMat<B>> inv_diag_;

public:
    BlockJacobiSmoother() = default;

    explicit BlockJacobiSmoother(const BSR<B>& a) : n_(a.n), inv_diag_(static_cast<size_t>(a.n)) {
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_ > 1024)
        for (int i = 0; i < n_; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                invert_small_block<B>(a.val[static_cast<size_t>(a.diag_pos[si])], inv_diag_[si]);
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("BlockJacobiSmoother construction failed in OpenMP region");
        }
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const size_t dof = static_cast<size_t>(n_) * static_cast<size_t>(B);
        if (z.size() != dof) z.resize(dof);
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_ > 1024)
        for (int i = 0; i < n_; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const BlockMat<B>& inv = inv_diag_[static_cast<size_t>(i)];
                const double* ri = &r[static_cast<size_t>(i) * B];
                double* zi = &z[static_cast<size_t>(i) * B];
                for (int row = 0; row < B; ++row) {
                    double s = 0.0;
                    for (int col = 0; col < B; ++col) {
                        s += inv.m[row][col] * ri[col];
                    }
                    zi[row] = s;
                }
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("BlockJacobiSmoother::apply failed in OpenMP region");
        }
    }

    void apply_sweeps(
        const BSR<B>& a,
        const std::vector<double>& r,
        std::vector<double>& z,
        int sweeps,
        double omega,
        std::vector<double>& ax_wk
    ) const {
        apply(r, z);
        if (sweeps <= 1) return;
        const size_t dof = static_cast<size_t>(n_) * static_cast<size_t>(B);
        if (ax_wk.size() != dof) ax_wk.resize(dof);
        for (int sw = 1; sw < sweeps; ++sw) {
            a.multiply_into(z, ax_wk);
            std::atomic<bool> failed{false};
            #pragma omp parallel for schedule(static) if (n_ > 1024)
            for (int i = 0; i < n_; ++i) {
                if (failed.load(std::memory_order_relaxed)) continue;
                try {
                    const BlockMat<B>& inv = inv_diag_[static_cast<size_t>(i)];
                    const size_t base = static_cast<size_t>(i) * B;
                    double def[B]{};
                    for (int row = 0; row < B; ++row) {
                        def[row] = r[base + row] - ax_wk[base + row];
                    }
                    for (int row = 0; row < B; ++row) {
                        double dz = 0.0;
                        for (int col = 0; col < B; ++col) dz += inv.m[row][col] * def[col];
                        z[base + row] += omega * dz;
                    }
                } catch (...) {
                    failed.store(true, std::memory_order_relaxed);
                }
            }
            if (failed.load()) {
                throw std::runtime_error("BlockJacobiSmoother::apply_sweeps failed in OpenMP region");
            }
        }
    }

    void apply_sweeps(const BSR<B>& a, const std::vector<double>& r, std::vector<double>& z, int sweeps = 2, double omega = 0.85) const {
        std::vector<double> ax_wk;
        apply_sweeps(a, r, z, sweeps, omega, ax_wk);
    }
};

template <int B>
class BlockGaussSeidelSmoother {
    int n_ = 0;
    std::vector<BlockMat<B>> inv_diag_;

    void relax_row(const BSR<B>& a, const std::vector<double>& r, std::vector<double>& z, int i, double omega) const noexcept {
        const size_t si = static_cast<size_t>(i);
        const size_t base = si * static_cast<size_t>(B);
        double rhs_eff[B]{};
        for (int row = 0; row < B; ++row) rhs_eff[row] = r[base + static_cast<size_t>(row)];

        const int r0 = a.row[si];
        const int r1 = a.row[si + 1];
        for (int k = r0; k < r1; ++k) {
            const int j = a.col[static_cast<size_t>(k)];
            if (j == i) continue;
            const BlockMat<B>& blk = a.val[static_cast<size_t>(k)];
            const double* zj = &z[static_cast<size_t>(j) * static_cast<size_t>(B)];
            for (int row = 0; row < B; ++row) {
                double s = 0.0;
                for (int col = 0; col < B; ++col) {
                    s += blk.m[row][col] * zj[col];
                }
                rhs_eff[row] -= s;
            }
        }

        const BlockMat<B>& inv = inv_diag_[si];
        const double one_m_w = 1.0 - omega;
        for (int row = 0; row < B; ++row) {
            double gs_val = 0.0;
            for (int col = 0; col < B; ++col) {
                gs_val += inv.m[row][col] * rhs_eff[col];
            }
            z[base + static_cast<size_t>(row)] =
                one_m_w * z[base + static_cast<size_t>(row)] + omega * gs_val;
        }
    }

public:
    BlockGaussSeidelSmoother() = default;

    explicit BlockGaussSeidelSmoother(const BSR<B>& a) : n_(a.n), inv_diag_(static_cast<size_t>(a.n)) {
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_ > 1024)
        for (int i = 0; i < n_; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                invert_small_block<B>(a.val[static_cast<size_t>(a.diag_pos[si])], inv_diag_[si]);
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("BlockGaussSeidelSmoother construction failed in OpenMP region");
        }
    }

    // Deterministic damped symmetric forward+backward Block-GS sweeps with zero per-sweep heap allocations.
    void apply_sweeps(
        const BSR<B>& a,
        const std::vector<double>& r,
        std::vector<double>& z,
        int sweeps = 1,
        double omega = 0.9
    ) const {
        const size_t dof = static_cast<size_t>(n_) * static_cast<size_t>(B);
        if (r.size() < dof) {
            throw std::invalid_argument("BlockGaussSeidelSmoother rhs vector too small");
        }
        if (z.size() != dof) z.resize(dof);
        std::fill(z.begin(), z.end(), 0.0);
        if (sweeps <= 0 || n_ <= 0) return;

        for (int sw = 0; sw < sweeps; ++sw) {
            for (int i = 0; i < n_; ++i) {
                relax_row(a, r, z, i, omega);
            }
            for (int i = n_ - 1; i >= 0; --i) {
                relax_row(a, r, z, i, omega);
            }
        }
    }

    void apply(const BSR<B>& a, const std::vector<double>& r, std::vector<double>& z, double omega = 0.9) const {
        apply_sweeps(a, r, z, 1, omega);
    }
};

} // namespace cfd_solver::linear
