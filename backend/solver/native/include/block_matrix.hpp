#pragma once

#include "linear_solvers.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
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

// Row-scaled Gauss-Jordan partial-pivoting inverse (returns false if near-singular).
template <int B>
inline bool invert_small_block_safe(const BlockMat<B>& a, BlockMat<B>& inv, double piv_tol = 1e-10) noexcept {
    double m[B][2 * B]{};
    for (int r = 0; r < B; ++r) {
        double s = 0.0;
        for (int c = 0; c < B; ++c) s = std::max(s, std::abs(a.m[r][c]));
        if (!(s > 0.0) || !std::isfinite(s)) return false;
        const double inv_s = 1.0 / s;
        for (int c = 0; c < B; ++c) {
            m[r][c] = a.m[r][c] * inv_s;
            m[r][B + c] = (r == c) ? inv_s : 0.0;
        }
    }
    for (int p = 0; p < B; ++p) {
        int q = p;
        double best = std::abs(m[p][p]);
        for (int r = p + 1; r < B; ++r) {
            const double v = std::abs(m[r][p]);
            if (v > best) {
                best = v;
                q = r;
            }
        }
        if (!(best >= piv_tol) || !std::isfinite(best)) return false;
        if (q != p) {
            for (int c = 0; c < 2 * B; ++c) std::swap(m[p][c], m[q][c]);
        }
        const double inv_d = 1.0 / m[p][p];
        for (int c = 0; c < 2 * B; ++c) m[p][c] *= inv_d;
        for (int r = 0; r < B; ++r) {
            if (r == p) continue;
            const double f = m[r][p];
            for (int c = 0; c < 2 * B; ++c) m[r][c] -= f * m[p][c];
        }
    }
    for (int r = 0; r < B; ++r) {
        for (int c = 0; c < B; ++c) inv.m[r][c] = m[r][B + c];
    }
    return true;
}

// Bidirectional strong-connection anisotropic line set with unbounded std::vector<int> coloring.
struct AnisotropicLines {
    std::vector<int> cell;       // cells stored contiguously line after line
    std::vector<int> line_ptr;   // n_lines + 1 offsets into cell
    std::vector<int> line_of;    // cell -> line id
    std::vector<int> color_ptr;  // n_colors + 1 offsets into color_line
    std::vector<int> color_line; // line ids grouped by color
    int max_line_len = 1;

    int n_lines() const noexcept { return (line_ptr.empty()) ? 0 : (static_cast<int>(line_ptr.size()) - 1); }
    int n_colors() const noexcept { return (color_ptr.empty()) ? 0 : (static_cast<int>(color_ptr.size()) - 1); }
};

inline AnisotropicLines build_anisotropic_lines(
    const FvmMeshLayout& mesh,
    const std::vector<int32_t>& region,
    const std::vector<double>& face_omega,
    double beta = 0.5,
    double min_ratio = 10.0,
    double cos_min = 0.7
) {
    AnisotropicLines out;
    const int n = static_cast<int>(mesh.n_cells);
    if (n <= 0) return out;

    std::vector<double> w_max(static_cast<size_t>(n), 0.0);
    std::vector<double> w_min(static_cast<size_t>(n), std::numeric_limits<double>::max());
    std::vector<double> ratio(static_cast<size_t>(n), 1.0);
    for (int i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (region[si] != 0) continue;
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
            const size_t sf = static_cast<size_t>(f);
            const int64_t nb = mesh.faces.neighbor[sf];
            if (nb < 0) continue;
            const int64_t other = (mesh.faces.owner[sf] == i) ? nb : mesh.faces.owner[sf];
            if (region[static_cast<size_t>(other)] != 0) continue;
            const double w = face_omega[sf];
            if (w > 0.0) {
                w_max[si] = std::max(w_max[si], w);
                w_min[si] = std::min(w_min[si], w);
            }
        }
        if (w_min[si] < std::numeric_limits<double>::max() && w_min[si] > 0.0 && w_max[si] > 0.0) {
            ratio[si] = w_max[si] / w_min[si];
        }
    }

    std::vector<int> seeds(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) seeds[static_cast<size_t>(i)] = i;
    std::sort(seeds.begin(), seeds.end(), [&](int a, int b) {
        const double ra = ratio[static_cast<size_t>(a)];
        const double rb = ratio[static_cast<size_t>(b)];
        return (ra != rb) ? (ra > rb) : (a < b);
    });

    out.line_of.assign(static_cast<size_t>(n), -1);
    out.line_ptr.assign(1, 0);
    out.cell.reserve(static_cast<size_t>(n));
    std::vector<int> fwd, bwd;

    auto extend = [&](std::vector<int>& dst, int cur, Vec3 dir, bool has_dir, int line_id) -> Vec3 {
        Vec3 first_dir{};
        bool have_first = false;
        for (;;) {
            int best = -1;
            double bw = 0.0;
            Vec3 bt{};
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(cur, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const size_t sf = static_cast<size_t>(f);
                const int64_t nb = mesh.faces.neighbor[sf];
                if (nb < 0) continue;
                const int j = static_cast<int>((mesh.faces.owner[sf] == cur) ? nb : mesh.faces.owner[sf]);
                const size_t sj = static_cast<size_t>(j);
                if (region[sj] != 0 || out.line_of[sj] >= 0 || ratio[sj] < min_ratio) continue;
                const double w = face_omega[sf];
                if (w < beta * std::max(w_max[static_cast<size_t>(cur)], w_max[sj]) || w <= bw) continue;
                const Vec3 d = mesh.cell(j) - mesh.cell(cur);
                const double len = norm(d);
                if (!(len > 0.0)) continue;
                const Vec3 e = d * (1.0 / len);
                if (has_dir && dot(e, dir) < cos_min) continue;
                best = j;
                bw = w;
                bt = e;
            }
            if (best < 0) return first_dir;
            if (!have_first) {
                first_dir = bt;
                have_first = true;
            }
            out.line_of[static_cast<size_t>(best)] = line_id;
            dst.push_back(best);
            cur = best;
            dir = bt;
            has_dir = true;
        }
    };

    for (int s : seeds) {
        if (out.line_of[static_cast<size_t>(s)] >= 0) continue;
        const int lid = out.n_lines();
        out.line_of[static_cast<size_t>(s)] = lid;
        fwd.clear();
        bwd.clear();
        if (region[static_cast<size_t>(s)] == 0 && ratio[static_cast<size_t>(s)] >= min_ratio) {
            const Vec3 t = extend(fwd, s, Vec3{}, false, lid);
            if (!fwd.empty()) {
                extend(bwd, s, t * (-1.0), true, lid);
            }
        }
        out.cell.insert(out.cell.end(), bwd.rbegin(), bwd.rend());
        out.cell.push_back(s);
        out.cell.insert(out.cell.end(), fwd.begin(), fwd.end());
        const int len = static_cast<int>(bwd.size() + 1 + fwd.size());
        out.max_line_len = std::max(out.max_line_len, len);
        out.line_ptr.push_back(static_cast<int>(out.cell.size()));
    }

    // Greedy first-fit line graph coloring using unbounded std::vector<int> stamp array
    const int nl = out.n_lines();
    std::vector<int> color(static_cast<size_t>(nl), -1);
    std::vector<int> used_stamp(16, -1);
    int nc = 0;
    for (int l = 0; l < nl; ++l) {
        for (int k = out.line_ptr[static_cast<size_t>(l)]; k < out.line_ptr[static_cast<size_t>(l) + 1]; ++k) {
            const int i = out.cell[static_cast<size_t>(k)];
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t s = r0; s < r1; ++s) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(s)];
                const size_t sf = static_cast<size_t>(f);
                const int64_t nb = mesh.faces.neighbor[sf];
                if (nb < 0) continue;
                const int j = static_cast<int>((mesh.faces.owner[sf] == i) ? nb : mesh.faces.owner[sf]);
                const int m = out.line_of[static_cast<size_t>(j)];
                if (m != l && m >= 0 && color[static_cast<size_t>(m)] >= 0) {
                    const int cm = color[static_cast<size_t>(m)];
                    if (cm >= static_cast<int>(used_stamp.size())) used_stamp.resize(static_cast<size_t>(cm) + 16, -1);
                    used_stamp[static_cast<size_t>(cm)] = l;
                }
            }
        }
        int chosen = 0;
        while (chosen < static_cast<int>(used_stamp.size()) && used_stamp[static_cast<size_t>(chosen)] == l) ++chosen;
        if (chosen >= static_cast<int>(used_stamp.size())) used_stamp.resize(static_cast<size_t>(chosen) + 16, -1);
        color[static_cast<size_t>(l)] = chosen;
        nc = std::max(nc, chosen + 1);
    }

    out.color_ptr.assign(static_cast<size_t>(nc) + 1, 0);
    for (int c : color) ++out.color_ptr[static_cast<size_t>(c) + 1];
    for (int c = 0; c < nc; ++c) out.color_ptr[static_cast<size_t>(c) + 1] += out.color_ptr[static_cast<size_t>(c)];
    out.color_line.resize(static_cast<size_t>(nl));
    std::vector<int> at(out.color_ptr.begin(), out.color_ptr.end() - 1);
    for (int l = 0; l < nl; ++l) {
        const int cl = color[static_cast<size_t>(l)];
        out.color_line[static_cast<size_t>(at[static_cast<size_t>(cl)]++)] = l;
    }
    return out;
}

// Contiguous zero-alloc block-tridiagonal line smoother (Anisotropic1Opus56High).
template <int B>
class LineSmoother {
    static constexpr int BB = B * B;
    const AnisotropicLines* lines_ = nullptr;
    int n_ = 0;
    std::vector<int> di_, lo_, up_;
    std::vector<double> dinv_, w_;
    mutable std::vector<double> z_;

    static void row_sum_inv(const BSR<B>& a, int i, int dslot, BlockMat<B>& out) noexcept {
        out.set_zero();
        for (int r = 0; r < B; ++r) {
            double s = 0.0;
            for (int p = a.row[static_cast<size_t>(i)]; p < a.row[static_cast<size_t>(i) + 1]; ++p) {
                for (int c = 0; c < B; ++c) s += std::abs(a.val[static_cast<size_t>(p)].m[r][c]);
            }
            const double diag = a.val[static_cast<size_t>(dslot)].m[r][r];
            out.m[r][r] = (s > 0.0) ? ((diag < 0.0) ? -1.0 / s : 1.0 / s) : 0.0;
        }
    }

    static void mat_mul(const BlockMat<B>& a, const BlockMat<B>& b, BlockMat<B>& out) noexcept {
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) {
                double s = 0.0;
                for (int k = 0; k < B; ++k) s += a.m[r][k] * b.m[k][c];
                out.m[r][c] = s;
            }
        }
    }

public:
    LineSmoother() = default;

    LineSmoother(const BSR<B>& a, const AnisotropicLines& lines)
        : lines_(&lines), n_(a.n),
          di_(static_cast<size_t>(a.n), -1), lo_(static_cast<size_t>(a.n), -1), up_(static_cast<size_t>(a.n), -1),
          dinv_(static_cast<size_t>(a.n) * BB, 0.0), w_(static_cast<size_t>(a.n) * BB, 0.0),
          z_(static_cast<size_t>(a.n) * B, 0.0) {
        const int nl = lines.n_lines();
        for (int l = 0; l < nl; ++l) {
            const int b = lines.line_ptr[static_cast<size_t>(l)];
            const int e = lines.line_ptr[static_cast<size_t>(l) + 1];
            for (int k = b; k < e; ++k) {
                const int i = lines.cell[static_cast<size_t>(k)];
                for (int p = a.row[static_cast<size_t>(i)]; p < a.row[static_cast<size_t>(i) + 1]; ++p) {
                    const int j = a.col[static_cast<size_t>(p)];
                    if (j == i) di_[static_cast<size_t>(k)] = p;
                    else if (k > b && j == lines.cell[static_cast<size_t>(k) - 1]) lo_[static_cast<size_t>(k)] = p;
                    else if (k + 1 < e && j == lines.cell[static_cast<size_t>(k) + 1]) up_[static_cast<size_t>(k)] = p;
                }
            }
        }
        factor(a);
    }

    void factor(const BSR<B>& a) {
        const int nl = lines_->n_lines();
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static, 16) if (nl > 64)
        for (int l = 0; l < nl; ++l) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                BlockMat<B> W{}, D{}, Di{}, T{};
                const int b = lines_->line_ptr[static_cast<size_t>(l)];
                const int e = lines_->line_ptr[static_cast<size_t>(l) + 1];
                for (int k = b; k < e; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    D = a.val[static_cast<size_t>(di_[sk])];
                    if (lo_[sk] >= 0) {
                        mat_mul(a.val[static_cast<size_t>(lo_[sk])], W, T);
                        for (int r = 0; r < B; ++r) {
                            for (int c = 0; c < B; ++c) D.m[r][c] -= T.m[r][c];
                        }
                    }
                    if (!invert_small_block_safe<B>(D, Di, 1e-10)) {
                        row_sum_inv(a, lines_->cell[sk], di_[sk], Di);
                    }
                    if (up_[sk] >= 0) {
                        mat_mul(Di, a.val[static_cast<size_t>(up_[sk])], W);
                    } else {
                        W.set_zero();
                    }
                    for (int r = 0; r < B; ++r) {
                        for (int c = 0; c < B; ++c) {
                            dinv_[sk * BB + r * B + c] = Di.m[r][c];
                            w_[sk * BB + r * B + c] = W.m[r][c];
                        }
                    }
                }
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) throw std::runtime_error("LineSmoother::factor failed in OpenMP region");
    }

    void sweep(const BSR<B>& a, const std::vector<double>& r, std::vector<double>& x, bool forward, double omega = 1.0) const {
        const AnisotropicLines& L = *lines_;
        const int nc = L.n_colors();
        for (int q = 0; q < nc; ++q) {
            const int c = forward ? q : (nc - 1 - q);
            const int c0 = L.color_ptr[static_cast<size_t>(c)];
            const int c1 = L.color_ptr[static_cast<size_t>(c) + 1];
            std::atomic<bool> failed{false};
            #pragma omp parallel for schedule(static) if ((c1 - c0) > 64)
            for (int t = c0; t < c1; ++t) {
                if (failed.load(std::memory_order_relaxed)) continue;
                try {
                    const int l = L.color_line[static_cast<size_t>(t)];
                    const int b = L.line_ptr[static_cast<size_t>(l)];
                    const int e = L.line_ptr[static_cast<size_t>(l) + 1];
                    for (int k = b; k < e; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        const int i = L.cell[sk];
                        double y[B]{};
                        const double* ri = &r[static_cast<size_t>(i) * B];
                        for (int m = 0; m < B; ++m) y[m] = ri[m];
                        for (int p = a.row[static_cast<size_t>(i)]; p < a.row[static_cast<size_t>(i) + 1]; ++p) {
                            if (p == di_[sk] || p == lo_[sk] || p == up_[sk]) continue;
                            const BlockMat<B>& blk = a.val[static_cast<size_t>(p)];
                            const double* xj = &x[static_cast<size_t>(a.col[static_cast<size_t>(p)]) * B];
                            for (int row = 0; row < B; ++row) {
                                double s = 0.0;
                                for (int col = 0; col < B; ++col) s += blk.m[row][col] * xj[col];
                                y[row] -= s;
                            }
                        }
                        if (lo_[sk] >= 0) {
                            const BlockMat<B>& lblk = a.val[static_cast<size_t>(lo_[sk])];
                            const double* zprev = &z_[(sk - 1) * B];
                            for (int row = 0; row < B; ++row) {
                                double s = 0.0;
                                for (int col = 0; col < B; ++col) s += lblk.m[row][col] * zprev[col];
                                y[row] -= s;
                            }
                        }
                        const double* di_ptr = &dinv_[sk * BB];
                        double* zk = &z_[sk * B];
                        for (int row = 0; row < B; ++row) {
                            double s = 0.0;
                            for (int col = 0; col < B; ++col) s += di_ptr[row * B + col] * y[col];
                            zk[row] = s;
                        }
                    }
                    for (int k = e - 2; k >= b; --k) {
                        const size_t sk = static_cast<size_t>(k);
                        const double* wk = &w_[sk * BB];
                        const double* zn = &z_[(sk + 1) * B];
                        double* zk = &z_[sk * B];
                        for (int row = 0; row < B; ++row) {
                            double s = 0.0;
                            for (int col = 0; col < B; ++col) s += wk[row * B + col] * zn[col];
                            zk[row] -= s;
                        }
                    }
                    for (int k = b; k < e; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        double* xi = &x[static_cast<size_t>(L.cell[sk]) * B];
                        const double* zk = &z_[sk * B];
                        for (int m = 0; m < B; ++m) xi[m] += omega * (zk[m] - xi[m]);
                    }
                } catch (...) {
                    failed.store(true, std::memory_order_relaxed);
                }
            }
            if (failed.load()) throw std::runtime_error("LineSmoother::sweep failed in OpenMP region");
        }
    }
};

// Bug-free right-factorized zero-fill Block-ILU(0) smoother (Anisotropic2Fable52Max#L303-L330):
//   L_{ik} = (A_{ik} - sum_{m<k} L_{im} U_{mk}) * D_tilde_k^{-1}
template <int B>
class BlockILU0Smoother {
    int n_ = 0;
    std::vector<int> row_, col_, diag_pos_;
    std::vector<BlockMat<B>> lu_;
    int guarded_rows_ = 0;

    static void mul_mat(const BlockMat<B>& a, const BlockMat<B>& b, BlockMat<B>& out) noexcept {
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) {
                double s = 0.0;
                for (int k = 0; k < B; ++k) s += a.m[r][k] * b.m[k][c];
                out.m[r][c] = s;
            }
        }
    }

    static void mul_sub_mat(const BlockMat<B>& a, const BlockMat<B>& b, BlockMat<B>& dst) noexcept {
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) {
                double s = 0.0;
                for (int k = 0; k < B; ++k) s += a.m[r][k] * b.m[k][c];
                dst.m[r][c] -= s;
            }
        }
    }

public:
    BlockILU0Smoother() = default;

    explicit BlockILU0Smoother(const BSR<B>& a)
        : n_(a.n), row_(a.row), col_(a.col), diag_pos_(a.diag_pos), lu_(a.val) {
        std::vector<int> pos(static_cast<size_t>(n_), -1);
        BlockMat<B> lik{}, inv_d{};
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            for (int p = row_[si]; p < row_[si + 1]; ++p) pos[static_cast<size_t>(col_[static_cast<size_t>(p)])] = p;
            for (int p = row_[si]; p < diag_pos_[si]; ++p) {
                const int k = col_[static_cast<size_t>(p)];
                const size_t sk = static_cast<size_t>(k);
                mul_mat(lu_[static_cast<size_t>(p)], lu_[static_cast<size_t>(diag_pos_[sk])], lik);
                lu_[static_cast<size_t>(p)] = lik;
                for (int q = diag_pos_[sk] + 1; q < row_[sk + 1]; ++q) {
                    const int t = pos[static_cast<size_t>(col_[static_cast<size_t>(q)])];
                    if (t >= 0) mul_sub_mat(lik, lu_[static_cast<size_t>(q)], lu_[static_cast<size_t>(t)]);
                }
            }
            const size_t dp = static_cast<size_t>(diag_pos_[si]);
            if (!invert_small_block_safe<B>(lu_[dp], inv_d, 1e-10)) {
                ++guarded_rows_;
                if (!invert_small_block_safe<B>(a.val[dp], inv_d, 1e-14)) {
                    invert_small_block<B>(a.val[dp], inv_d);
                }
            }
            lu_[dp] = inv_d;
            for (int p = row_[si]; p < row_[si + 1]; ++p) pos[static_cast<size_t>(col_[static_cast<size_t>(p)])] = -1;
        }
    }

    int guarded_rows() const noexcept { return guarded_rows_; }

    void apply(const std::vector<double>& r, std::vector<double>& z) const noexcept {
        const size_t dof = static_cast<size_t>(n_) * static_cast<size_t>(B);
        if (z.size() != dof) z.resize(dof);
        std::copy_n(r.data(), dof, z.data());
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            double* zi = &z[si * B];
            for (int p = row_[si]; p < diag_pos_[si]; ++p) {
                const BlockMat<B>& l = lu_[static_cast<size_t>(p)];
                const double* zk = &z[static_cast<size_t>(col_[static_cast<size_t>(p)]) * B];
                for (int row = 0; row < B; ++row) {
                    double s = 0.0;
                    for (int col = 0; col < B; ++col) s += l.m[row][col] * zk[col];
                    zi[row] -= s;
                }
            }
        }
        for (int i = n_ - 1; i >= 0; --i) {
            const size_t si = static_cast<size_t>(i);
            double* zi = &z[si * B];
            double rhs[B]{};
            for (int m = 0; m < B; ++m) rhs[m] = zi[m];
            for (int p = diag_pos_[si] + 1; p < row_[si + 1]; ++p) {
                const BlockMat<B>& u = lu_[static_cast<size_t>(p)];
                const double* zj = &z[static_cast<size_t>(col_[static_cast<size_t>(p)]) * B];
                for (int row = 0; row < B; ++row) {
                    double s = 0.0;
                    for (int col = 0; col < B; ++col) s += u.m[row][col] * zj[col];
                    rhs[row] -= s;
                }
            }
            const BlockMat<B>& inv_d = lu_[static_cast<size_t>(diag_pos_[si])];
            for (int row = 0; row < B; ++row) {
                double s = 0.0;
                for (int col = 0; col < B; ++col) s += inv_d.m[row][col] * rhs[col];
                zi[row] = s;
            }
        }
    }
};

} // namespace cfd_solver::linear
