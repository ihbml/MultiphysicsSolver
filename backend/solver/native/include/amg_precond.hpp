#pragma once

// Fast O(nnz) GAMG-style unsmoothed aggregation FP32-AMG preconditioner.
// Intended to be included by linear_solvers.hpp after CSR<T> and dense_solve.

namespace cfd_solver::linear {

struct AMGOptions {
    bool smoothed_aggregation = false;
    bool chebyshev_smoother = true;
    bool sgs_smoother = false;
    bool flex_cycle = false;
    float strength = 0.25f;
    int min_coarse = 48;
    int max_levels = 12;
};

struct AMGWorkspace {
    std::vector<float> b0, x0;
    std::vector<std::vector<float>> ax, r, rc, ec;
    std::vector<float> coarse_rhs;
};

class AMG {
    struct Level {
        CSR<float> a;
        std::vector<int> agg;
        int n_coarse = 0;
        std::vector<float> l1;
        std::vector<int> diag_pos;
        // Pre-factored dense LU for coarsest level (when a.n <= 96) to avoid per-cycle allocations
        int coarse_n = 0;
        std::vector<float> coarse_lu;
        std::vector<int> coarse_piv;
    };

    std::vector<Level> levels_;
    AMGOptions options_;
    double mat_scale_ = 1.0;

    static std::vector<int> aggregate(const CSR<float>& a, float threshold) {
        const int n = a.n;
        std::vector<int> strong_deg(static_cast<size_t>(n), 0);
        for (int i = 0; i < n; ++i) {
            float largest = 0.0f;
            const int r0 = a.row[static_cast<size_t>(i)], r1 = a.row[static_cast<size_t>(i) + 1];
            for (int k = r0; k < r1; ++k)
                if (a.col[static_cast<size_t>(k)] != i) largest = std::max(largest, std::abs(a.val[static_cast<size_t>(k)]));
            const float cut = threshold * largest;
            if (largest <= 0.0f) continue;
            for (int k = r0; k < r1; ++k) {
                const int j = a.col[static_cast<size_t>(k)];
                if (j != i && std::abs(a.val[static_cast<size_t>(k)]) >= cut) {
                    ++strong_deg[static_cast<size_t>(i)];
                    ++strong_deg[static_cast<size_t>(j)];
                }
            }
        }
        std::vector<int> s_row(static_cast<size_t>(n) + 1, 0);
        for (int i = 0; i < n; ++i) s_row[static_cast<size_t>(i) + 1] = s_row[static_cast<size_t>(i)] + strong_deg[static_cast<size_t>(i)];
        std::vector<int> s_col(static_cast<size_t>(s_row[static_cast<size_t>(n)])), cur = s_row;
        for (int i = 0; i < n; ++i) {
            float largest = 0.0f;
            const int r0 = a.row[static_cast<size_t>(i)], r1 = a.row[static_cast<size_t>(i) + 1];
            for (int k = r0; k < r1; ++k)
                if (a.col[static_cast<size_t>(k)] != i) largest = std::max(largest, std::abs(a.val[static_cast<size_t>(k)]));
            const float cut = threshold * largest;
            if (largest <= 0.0f) continue;
            for (int k = r0; k < r1; ++k) {
                const int j = a.col[static_cast<size_t>(k)];
                if (j != i && std::abs(a.val[static_cast<size_t>(k)]) >= cut) {
                    s_col[static_cast<size_t>(cur[static_cast<size_t>(i)]++)] = j;
                    s_col[static_cast<size_t>(cur[static_cast<size_t>(j)]++)] = i;
                }
            }
        }

        // Fast deterministic greedy aggregation (GAMG-style: O(nnz), ~4-8x coarsening per level)
        std::vector<int> agg(static_cast<size_t>(n), -1);
        int nc = 0;
        for (int i = 0; i < n; ++i) {
            if (agg[static_cast<size_t>(i)] >= 0) continue;
            bool all_free = true;
            for (int k = s_row[static_cast<size_t>(i)]; k < s_row[static_cast<size_t>(i) + 1]; ++k) {
                if (agg[static_cast<size_t>(s_col[static_cast<size_t>(k)])] >= 0) {
                    all_free = false;
                    break;
                }
            }
            if (all_free) {
                const int cid = nc++;
                agg[static_cast<size_t>(i)] = cid;
                for (int k = s_row[static_cast<size_t>(i)]; k < s_row[static_cast<size_t>(i) + 1]; ++k) {
                    agg[static_cast<size_t>(s_col[static_cast<size_t>(k)])] = cid;
                }
            }
        }
        // Pass 2: attach remaining unaggregated nodes to strongest aggregated neighbor
        for (int i = 0; i < n; ++i) {
            if (agg[static_cast<size_t>(i)] >= 0) continue;
            float best = -1.0f;
            int best_cid = -1;
            for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
                const int j = a.col[static_cast<size_t>(k)];
                const int cj = agg[static_cast<size_t>(j)];
                if (cj >= 0 && j != i && std::abs(a.val[static_cast<size_t>(k)]) > best) {
                    best = std::abs(a.val[static_cast<size_t>(k)]);
                    best_cid = cj;
                }
            }
            if (best_cid >= 0) {
                agg[static_cast<size_t>(i)] = best_cid;
            } else {
                const int cid = nc++;
                agg[static_cast<size_t>(i)] = cid;
                for (int k = s_row[static_cast<size_t>(i)]; k < s_row[static_cast<size_t>(i) + 1]; ++k) {
                    const int j = s_col[static_cast<size_t>(k)];
                    if (agg[static_cast<size_t>(j)] < 0) agg[static_cast<size_t>(j)] = cid;
                }
            }
        }
        return agg;
    }

    static CSR<float> build_coarse_unsmoothed(const CSR<float>& a, const std::vector<int>& agg, int nc) {
        std::vector<int> row_est(static_cast<size_t>(nc), 0);
        for (int i = 0; i < a.n; ++i) {
            row_est[static_cast<size_t>(agg[static_cast<size_t>(i)])] +=
                (a.row[static_cast<size_t>(i) + 1] - a.row[static_cast<size_t>(i)]);
        }
        std::vector<int> off(static_cast<size_t>(nc) + 1, 0);
        for (int c = 0; c < nc; ++c) off[static_cast<size_t>(c) + 1] = off[static_cast<size_t>(c)] + row_est[static_cast<size_t>(c)];
        std::vector<std::pair<int, float>> flat(static_cast<size_t>(off[static_cast<size_t>(nc)]));
        std::vector<int> cur = off;
        for (int i = 0; i < a.n; ++i) {
            const int ci = agg[static_cast<size_t>(i)];
            int pos = cur[static_cast<size_t>(ci)];
            for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
                flat[static_cast<size_t>(pos++)] = {agg[static_cast<size_t>(a.col[static_cast<size_t>(k)])], a.val[static_cast<size_t>(k)]};
            }
            cur[static_cast<size_t>(ci)] = pos;
        }
        CSR<float> ac;
        ac.n = nc;
        ac.cols = nc;
        ac.row.assign(static_cast<size_t>(nc) + 1, 0);
        for (int c = 0; c < nc; ++c) {
            auto beg = flat.begin() + off[static_cast<size_t>(c)];
            auto end = flat.begin() + off[static_cast<size_t>(c) + 1];
            std::sort(beg, end, [](const auto& x, const auto& y) { return x.first < y.first; });
            int merged = 0;
            for (auto it = beg; it != end; ++it) {
                if (merged > 0 && beg[merged - 1].first == it->first) {
                    beg[merged - 1].second += it->second;
                } else {
                    beg[merged++] = *it;
                }
            }
            ac.row[static_cast<size_t>(c) + 1] = ac.row[static_cast<size_t>(c)] + merged;
        }
        const int nnz = ac.row[static_cast<size_t>(nc)];
        ac.col.resize(static_cast<size_t>(nnz));
        ac.val.resize(static_cast<size_t>(nnz));
        for (int c = 0; c < nc; ++c) {
            const int r0 = ac.row[static_cast<size_t>(c)];
            const int cnt = ac.row[static_cast<size_t>(c) + 1] - r0;
            const int f0 = off[static_cast<size_t>(c)];
            for (int k = 0; k < cnt; ++k) {
                ac.col[static_cast<size_t>(r0 + k)] = flat[static_cast<size_t>(f0 + k)].first;
                ac.val[static_cast<size_t>(r0 + k)] = flat[static_cast<size_t>(f0 + k)].second;
            }
        }
        return ac;
    }

    static void factor_coarse_lu(Level& lev) {
        const int n = lev.a.n;
        lev.coarse_n = n;
        lev.coarse_lu.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0f);
        lev.coarse_piv.resize(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            lev.coarse_piv[static_cast<size_t>(i)] = i;
            for (int k = lev.a.row[static_cast<size_t>(i)]; k < lev.a.row[static_cast<size_t>(i) + 1]; ++k) {
                lev.coarse_lu[static_cast<size_t>(i) * static_cast<size_t>(n) + static_cast<size_t>(lev.a.col[static_cast<size_t>(k)])] +=
                    lev.a.val[static_cast<size_t>(k)];
            }
        }
        auto& m = lev.coarse_lu;
        for (int k = 0; k < n; ++k) {
            int pivot = k;
            for (int i = k + 1; i < n; ++i) {
                if (std::abs(m[static_cast<size_t>(i) * n + k]) > std::abs(m[static_cast<size_t>(pivot) * n + k])) {
                    pivot = i;
                }
            }
            if (std::abs(m[static_cast<size_t>(pivot) * n + k]) < 1e-24f) {
                m[static_cast<size_t>(k) * n + k] += 1e-12f;
            } else if (pivot != k) {
                for (int j = 0; j < n; ++j) {
                    std::swap(m[static_cast<size_t>(k) * n + j], m[static_cast<size_t>(pivot) * n + j]);
                }
                std::swap(lev.coarse_piv[static_cast<size_t>(k)], lev.coarse_piv[static_cast<size_t>(pivot)]);
            }
            const float d = m[static_cast<size_t>(k) * n + k];
            for (int i = k + 1; i < n; ++i) {
                const float f = m[static_cast<size_t>(i) * n + k] / d;
                m[static_cast<size_t>(i) * n + k] = f;
                for (int j = k + 1; j < n; ++j) {
                    m[static_cast<size_t>(i) * n + j] -= f * m[static_cast<size_t>(k) * n + j];
                }
            }
        }
    }

    static void solve_coarse_lu(const Level& lev, const std::vector<float>& b, std::vector<float>& x, std::vector<float>& rhs_wk) noexcept {
        const int n = lev.coarse_n;
        const auto& m = lev.coarse_lu;
        for (int i = 0; i < n; ++i) {
            rhs_wk[static_cast<size_t>(i)] = b[static_cast<size_t>(lev.coarse_piv[static_cast<size_t>(i)])];
        }
        for (int k = 0; k < n; ++k) {
            const float rk = rhs_wk[static_cast<size_t>(k)];
            for (int i = k + 1; i < n; ++i) {
                rhs_wk[static_cast<size_t>(i)] -= m[static_cast<size_t>(i) * n + k] * rk;
            }
        }
        for (int i = n - 1; i >= 0; --i) {
            float s = rhs_wk[static_cast<size_t>(i)];
            for (int j = i + 1; j < n; ++j) {
                s -= m[static_cast<size_t>(i) * n + j] * x[static_cast<size_t>(j)];
            }
            x[static_cast<size_t>(i)] = s / m[static_cast<size_t>(i) * n + i];
        }
    }

    static void smooth_sgs(const Level& lev, std::vector<float>& x, const std::vector<float>& b, int steps) noexcept {
        const int n = lev.a.n;
        for (int it = 0; it < steps; ++it) {
            for (int i = 0; i < n; ++i) {
                const size_t si = static_cast<size_t>(i);
                const int r0 = lev.a.row[si];
                const int r1 = lev.a.row[si + 1];
                float s = b[si];
                for (int k = r0; k < r1; ++k) {
                    const int j = lev.a.col[static_cast<size_t>(k)];
                    if (j != i) s -= lev.a.val[static_cast<size_t>(k)] * x[static_cast<size_t>(j)];
                }
                const int dp = lev.diag_pos[si];
                const float d = (dp >= 0) ? lev.a.val[static_cast<size_t>(dp)] : lev.l1[si];
                x[si] = (std::abs(d) > 1e-20f) ? (s / d) : (s / lev.l1[si]);
            }
            for (int i = n - 1; i >= 0; --i) {
                const size_t si = static_cast<size_t>(i);
                const int r0 = lev.a.row[si];
                const int r1 = lev.a.row[si + 1];
                float s = b[si];
                for (int k = r0; k < r1; ++k) {
                    const int j = lev.a.col[static_cast<size_t>(k)];
                    if (j != i) s -= lev.a.val[static_cast<size_t>(k)] * x[static_cast<size_t>(j)];
                }
                const int dp = lev.diag_pos[si];
                const float d = (dp >= 0) ? lev.a.val[static_cast<size_t>(dp)] : lev.l1[si];
                x[si] = (std::abs(d) > 1e-20f) ? (s / d) : (s / lev.l1[si]);
            }
        }
    }

    static float vec_norm_sq_f(const std::vector<float>& v, int n) noexcept {
        double acc = 0.0;
        for (int i = 0; i < n; ++i) {
            const double val = static_cast<double>(v[static_cast<size_t>(i)]);
            acc += val * val;
        }
        return static_cast<float>(std::sqrt(acc));
    }

    void smooth(const Level& lev, std::vector<float>& x, const std::vector<float>& b, std::vector<float>& ax, int steps) const {
        if (options_.sgs_smoother) {
            smooth_sgs(lev, x, b, steps);
            return;
        }
        const int n = lev.a.n;
        for (int it = 0; it < steps; ++it) {
            lev.a.multiply_into(x, ax);
            float tau = 0.8f;
            if (options_.chebyshev_smoother) {
                constexpr float pi = 3.14159265358979323846f;
                constexpr float lo = 0.08f;
                constexpr float hi = 1.02f;
                tau = 1.0f / (0.5f * (hi + lo) - 0.5f * (hi - lo) *
                                  std::cos(pi * (2.0f * it + 1.0f) / (2.0f * steps)));
            }
            std::atomic<bool> failed{false};
            #pragma omp parallel for schedule(static) if (n > 4096)
            for (int i = 0; i < n; ++i) {
                if (failed.load(std::memory_order_relaxed)) continue;
                try {
                    x[static_cast<size_t>(i)] +=
                        tau * (b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)]) / lev.l1[static_cast<size_t>(i)];
                } catch (...) {
                    failed.store(true, std::memory_order_relaxed);
                }
            }
            if (failed.load()) {
                throw std::runtime_error("AMG::smooth failed in OpenMP region");
            }
        }
    }

    void compute_residual(const Level& lev, const std::vector<float>& b, const std::vector<float>& x,
                          std::vector<float>& ax, std::vector<float>& r) const {
        lev.a.multiply_into(x, ax);
        const int n = lev.a.n;
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("AMG::compute_residual failed in OpenMP region");
        }
    }

    void prolongate_add(const Level& lev, const std::vector<float>& ec, std::vector<float>& x) const {
        const int n = lev.a.n;
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                x[static_cast<size_t>(i)] += ec[static_cast<size_t>(lev.agg[static_cast<size_t>(i)])];
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("AMG::prolongate_add failed in OpenMP region");
        }
    }

    void cycle(int depth, const std::vector<float>& b, std::vector<float>& x, AMGWorkspace& wk) const {
        const auto& lev = levels_[static_cast<size_t>(depth)];
        auto& ax = wk.ax[static_cast<size_t>(depth)];
        if (depth + 1 == static_cast<int>(levels_.size())) {
            if (lev.coarse_n > 0) {
                solve_coarse_lu(lev, b, x, wk.coarse_rhs);
            } else {
                smooth(lev, x, b, ax, 20);
            }
            return;
        }
        const int n = lev.a.n;
        const int pre_steps = options_.sgs_smoother ? 1 : 2;
        smooth(lev, x, b, ax, pre_steps);
        auto& r = wk.r[static_cast<size_t>(depth)];
        compute_residual(lev, b, x, ax, r);

        auto& rc = wk.rc[static_cast<size_t>(depth)];
        auto& ec = wk.ec[static_cast<size_t>(depth)];
        std::fill(rc.begin(), rc.end(), 0.0f);
        for (int i = 0; i < n; ++i) rc[static_cast<size_t>(lev.agg[static_cast<size_t>(i)])] += r[static_cast<size_t>(i)];
        std::fill(ec.begin(), ec.end(), 0.0f);

        if (options_.flex_cycle) {
            const float r_pre = vec_norm_sq_f(r, n);
            cycle(depth + 1, rc, ec, wk);
            prolongate_add(lev, ec, x);
            if (r_pre > 0.0f) {
                compute_residual(lev, b, x, ax, r);
                const float r_post = vec_norm_sq_f(r, n);
                if (r_post > 0.7f * r_pre) {
                    std::fill(rc.begin(), rc.end(), 0.0f);
                    for (int i = 0; i < n; ++i) rc[static_cast<size_t>(lev.agg[static_cast<size_t>(i)])] += r[static_cast<size_t>(i)];
                    std::fill(ec.begin(), ec.end(), 0.0f);
                    cycle(depth + 1, rc, ec, wk);
                    prolongate_add(lev, ec, x);
                }
            }
        } else {
            cycle(depth + 1, rc, ec, wk);
            prolongate_add(lev, ec, x);
        }
        smooth(lev, x, b, ax, pre_steps);
    }

public:
    AMG() = default;

    explicit AMG(const CSR<double>& a, AMGOptions options = {}) : options_(options) {
        if (a.n == 0 || a.row.size() != static_cast<size_t>(a.n + 1)) {
            throw std::invalid_argument("empty AMG matrix");
        }
        CSR<float> first;
        first.n = a.n; first.row = a.row; first.col = a.col;
        first.val.resize(a.val.size());
        double max_diag = 0.0;
        for (int i = 0; i < a.n; ++i) {
            for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k)
                if (a.col[static_cast<size_t>(k)] == i) max_diag = std::max(max_diag, std::abs(a.val[static_cast<size_t>(k)]));
        }
        mat_scale_ = (max_diag > 0.0) ? max_diag : 1.0;
        const double inv_scale = 1.0 / mat_scale_;
        const int64_t nnz0 = static_cast<int64_t>(a.val.size());
        std::atomic<bool> failed0{false};
        #pragma omp parallel for schedule(static) if (nnz0 > 4096)
        for (int64_t k = 0; k < nnz0; ++k) {
            if (failed0.load(std::memory_order_relaxed)) continue;
            try {
                first.val[static_cast<size_t>(k)] = static_cast<float>(a.val[static_cast<size_t>(k)] * inv_scale);
            } catch (...) {
                failed0.store(true, std::memory_order_relaxed);
            }
        }
        if (failed0.load()) {
            throw std::runtime_error("AMG scaling failed in OpenMP region");
        }
        levels_.push_back({std::move(first), {}, 0, {}, {}, 0, {}, {}});

        for (int depth = 0; depth < options_.max_levels; ++depth) {
            auto& lev = levels_.back();
            lev.l1.resize(static_cast<size_t>(lev.a.n));
            lev.diag_pos.assign(static_cast<size_t>(lev.a.n), -1);
            std::atomic<bool> failed_l{false};
            #pragma omp parallel for schedule(static) if (lev.a.n > 4096)
            for (int i = 0; i < lev.a.n; ++i) {
                if (failed_l.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    float sum = 0.0f;
                    const int r0 = lev.a.row[si];
                    const int r1 = lev.a.row[si + 1];
                    for (int k = r0; k < r1; ++k) {
                        if (lev.a.col[static_cast<size_t>(k)] == i) {
                            lev.diag_pos[si] = k;
                        }
                        sum += std::abs(lev.a.val[static_cast<size_t>(k)]);
                    }
                    lev.l1[si] = std::max(sum, 1e-20f);
                } catch (...) {
                    failed_l.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_l.load()) {
                throw std::runtime_error("AMG level metadata failed in OpenMP region");
            }
            if (lev.a.n <= options_.min_coarse || depth + 1 == options_.max_levels) break;

            auto agg = aggregate(lev.a, options_.strength);
            const int nc = *std::max_element(agg.begin(), agg.end()) + 1;
            if (nc >= static_cast<int>(0.85 * lev.a.n)) break;
            lev.n_coarse = nc;
            CSR<float> ac = build_coarse_unsmoothed(lev.a, agg, nc);
            lev.agg = std::move(agg);
            levels_.push_back({std::move(ac), {}, 0, {}, {}, 0, {}, {}});
        }

        if (!levels_.empty() && levels_.back().a.n <= 96) {
            factor_coarse_lu(levels_.back());
        }
    }

    int levels() const noexcept { return static_cast<int>(levels_.size()); }

    void prepare_workspace(AMGWorkspace& wk) const {
        const size_t nl = levels_.size();
        const size_t n0 = levels_.empty() ? 0 : static_cast<size_t>(levels_[0].a.n);
        const size_t cn = levels_.empty() ? 0 : static_cast<size_t>(levels_.back().coarse_n);
        if (wk.ax.size() == nl && wk.b0.size() == n0 && wk.coarse_rhs.size() >= cn) {
            bool ok = true;
            for (size_t d = 0; d + 1 < nl; ++d) {
                if (wk.rc[d].size() != static_cast<size_t>(levels_[d].n_coarse)) {
                    ok = false;
                    break;
                }
            }
            if (ok) return;
        }
        wk.b0.resize(n0);
        wk.x0.resize(n0);
        wk.ax.resize(nl);
        wk.r.resize(nl);
        wk.rc.resize(nl);
        wk.ec.resize(nl);
        wk.coarse_rhs.resize(cn);
        for (size_t d = 0; d < nl; ++d) {
            const size_t nd = static_cast<size_t>(levels_[d].a.n);
            wk.ax[d].resize(nd);
            wk.r[d].resize(nd);
            if (d + 1 < nl) {
                const size_t nc = static_cast<size_t>(levels_[d].n_coarse);
                wk.rc[d].resize(nc);
                wk.ec[d].resize(nc);
            }
        }
    }

    void apply_fp32_into(const std::vector<double>& r, std::vector<double>& out, AMGWorkspace& wk, int cycles = 1) const {
        if (out.size() != r.size()) out.resize(r.size());
        const double r_inf = tree_max_abs(r);
        if (r_inf == 0.0) {
            std::fill(out.begin(), out.end(), 0.0);
            return;
        }
        prepare_workspace(wk);
        const int n = static_cast<int>(r.size());
        const double inv_rinf = 1.0 / r_inf;
        std::atomic<bool> failed_in{false};
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            if (failed_in.load(std::memory_order_relaxed)) continue;
            try {
                wk.b0[static_cast<size_t>(i)] = static_cast<float>(r[static_cast<size_t>(i)] * inv_rinf);
                wk.x0[static_cast<size_t>(i)] = 0.0f;
            } catch (...) {
                failed_in.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_in.load()) {
            throw std::runtime_error("AMG::apply_fp32_into pack failed in OpenMP region");
        }
        for (int c = 0; c < cycles; ++c) {
            cycle(0, wk.b0, wk.x0, wk);
        }
        const double factor = r_inf / mat_scale_;
        std::atomic<bool> failed_out{false};
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            if (failed_out.load(std::memory_order_relaxed)) continue;
            try {
                out[static_cast<size_t>(i)] = static_cast<double>(wk.x0[static_cast<size_t>(i)]) * factor;
            } catch (...) {
                failed_out.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_out.load()) {
            throw std::runtime_error("AMG::apply_fp32_into unpack failed in OpenMP region");
        }
    }

    std::vector<double> apply_fp32(const std::vector<double>& r, int cycles = 1) const {
        AMGWorkspace wk;
        std::vector<double> out;
        apply_fp32_into(r, out, wk, cycles);
        return out;
    }
};

} // namespace cfd_solver::linear
