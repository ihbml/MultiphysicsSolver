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

// Difference-form symmetric M-matrix FP32-AMG (Anisotropic1Opus56High):
// Stores (sigma_i, g_ij) with (S*x)_i = sigma_i * x_i + sum_j g_ij * (x_i - x_j)
// so constant vectors evaluate bit-exactly in FP32 even at AR=100.
// Uses Napov-Notay kappa_bar=8 double-pairwise aggregation, fixed-16-chunk l1-SGS,
// and FCG(2) K-cycle with explicit r_inf scaling before FP32 cast.
class DiffFormAMG {
    static constexpr double kKappa = 8.0;
    static constexpr int kChunks = 16;
    static constexpr int kDenseMax = 256;
    static constexpr int kMaxLevels = 16;

    struct DiffCsr {
        int n = 0;
        std::vector<int> ptr, col;
        std::vector<double> g, s;
        double diag(int i) const noexcept {
            double d = s[static_cast<size_t>(i)];
            for (int k = ptr[static_cast<size_t>(i)]; k < ptr[static_cast<size_t>(i) + 1]; ++k) {
                d += g[static_cast<size_t>(k)];
            }
            return d;
        }
    };

    struct Level {
        DiffCsr a;
        std::vector<float> g, s, inv_d;
        std::vector<int> agg, mem_ptr, mem, slot;
        std::vector<int> ch_b;
        int coarse_n = 0;
        std::vector<double> chol;
    };

    struct LevelWorkspace {
        std::vector<float> x, b, r, c, v, d, w;
        std::vector<double> y_chol;
    };

    std::vector<Level> levels_;
    double mat_scale_ = 1.0;

    static double pair_quality(double g, double di, double dj, double si, double sj) noexcept {
        const double t = ((si + sj) > 0.0) ? (si * sj / (si + sj)) : 0.0;
        return 2.0 * (di * dj / std::max(di + dj, 1e-300)) / std::max(g + t, 1e-300);
    }

    static std::vector<int> make_chunks(int n) {
        std::vector<int> b(kChunks + 1, 0);
        for (int c = 0; c <= kChunks; ++c) {
            b[static_cast<size_t>(c)] = static_cast<int>((static_cast<int64_t>(n) * c) / kChunks);
        }
        return b;
    }

    static double det_dot_f(const std::vector<int>& ch_b, const std::vector<float>& a, const std::vector<float>& b) noexcept {
        double part[kChunks]{};
        for (int c = 0; c < kChunks; ++c) {
            double acc = 0.0;
            const int lo = ch_b[static_cast<size_t>(c)];
            const int hi = ch_b[static_cast<size_t>(c) + 1];
            for (int i = lo; i < hi; ++i) {
                acc += static_cast<double>(a[static_cast<size_t>(i)]) * static_cast<double>(b[static_cast<size_t>(i)]);
            }
            part[c] = acc;
        }
        double total = 0.0;
        for (int c = 0; c < kChunks; ++c) total += part[c];
        return total;
    }

    static void match_pass(const DiffCsr& a, double kappa, std::vector<int>& mate) {
        const int n = a.n;
        std::vector<double> d(static_cast<size_t>(n), 0.0);
        std::vector<int> prop(static_cast<size_t>(n), -1);
        for (int i = 0; i < n; ++i) d[static_cast<size_t>(i)] = a.diag(i);
        struct MatchKey {
            int64_t k0, k1, k2, k3;
            bool operator<(const MatchKey& o) const noexcept {
                if (k0 != o.k0) return k0 < o.k0;
                if (k1 != o.k1) return k1 < o.k1;
                if (k2 != o.k2) return k2 < o.k2;
                return k3 < o.k3;
            }
        };
        for (int round = 0; round < 16; ++round) {
            for (int i = 0; i < n; ++i) {
                const size_t si = static_cast<size_t>(i);
                prop[si] = -1;
                if (mate[si] != -1) continue;
                constexpr int64_t kInf = std::numeric_limits<int64_t>::max();
                MatchKey best{kInf, kInf, kInf, kInf};
                for (int k = a.ptr[si]; k < a.ptr[si + 1]; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const int j = a.col[sk];
                    const size_t sj = static_cast<size_t>(j);
                    if (mate[sj] != -1 || !(a.g[sk] > 0.0)) continue;
                    const double mu = pair_quality(a.g[sk], d[si], d[sj], a.s[si], a.s[sj]);
                    if (!(mu <= kappa)) continue;
                    const int ia = std::min(i, j), ib = std::max(i, j);
                    const uint32_t h = (static_cast<uint32_t>(ia) * 73856093u) ^ (static_cast<uint32_t>(ib) * 19349663u);
                    const MatchKey key{static_cast<int64_t>(std::llround(32.0 * mu)), static_cast<int64_t>(h), ia, ib};
                    if (key < best) {
                        best = key;
                        prop[si] = j;
                    }
                }
            }
            int made = 0;
            for (int i = 0; i < n; ++i) {
                const size_t si = static_cast<size_t>(i);
                const int p = prop[si];
                if (p >= 0 && prop[static_cast<size_t>(p)] == i) {
                    mate[si] = p;
                    ++made;
                }
            }
            if (made == 0) break;
        }
    }

    static bool aggregate_ok(const DiffCsr& a, const int* m, int n, double kappa) noexcept {
        double z[4][4]{}, d[4]{}, sum = 0.0;
        for (int ia = 0; ia < n; ++ia) {
            const int ma = m[ia];
            const size_t sma = static_cast<size_t>(ma);
            d[ia] = a.diag(ma);
            sum += d[ia];
            z[ia][ia] += kappa * a.s[sma];
            for (int k = a.ptr[sma]; k < a.ptr[sma + 1]; ++k) {
                const size_t sk = static_cast<size_t>(k);
                for (int ib = 0; ib < n; ++ib) {
                    if (a.col[sk] == m[ib]) {
                        z[ia][ia] += kappa * a.g[sk];
                        z[ia][ib] -= kappa * a.g[sk];
                    }
                }
            }
        }
        if (!(sum > 0.0)) return true;
        for (int ia = 0; ia < n; ++ia) {
            for (int ib = 0; ib < n; ++ib) {
                z[ia][ib] -= 2.0 * ((ia == ib ? d[ia] : 0.0) - d[ia] * d[ib] / sum);
            }
        }
        const double tol = 1e-10 * kappa * sum;
        for (int p = 0; p < n; ++p) {
            if (z[p][p] < -tol) return false;
            if (z[p][p] <= tol) {
                for (int q = p + 1; q < n; ++q) {
                    if (std::abs(z[p][q]) > 1e4 * tol) return false;
                }
                continue;
            }
            for (int r = p + 1; r < n; ++r) {
                for (int c = p + 1; c < n; ++c) z[r][c] -= z[r][p] * z[p][c] / z[p][p];
            }
        }
        return true;
    }

    static void build_pattern(Level& f, int nc, DiffCsr& c) {
        const DiffCsr& a = f.a;
        f.mem_ptr.assign(static_cast<size_t>(nc) + 1, 0);
        for (int ag : f.agg) {
            if (ag >= 0) ++f.mem_ptr[static_cast<size_t>(ag) + 1];
        }
        for (int i = 0; i < nc; ++i) f.mem_ptr[static_cast<size_t>(i) + 1] += f.mem_ptr[static_cast<size_t>(i)];
        f.mem.resize(static_cast<size_t>(f.mem_ptr[static_cast<size_t>(nc)]));
        std::vector<int> at(f.mem_ptr.begin(), f.mem_ptr.end() - 1);
        for (int i = 0; i < a.n; ++i) {
            const int ag = f.agg[static_cast<size_t>(i)];
            if (ag >= 0) f.mem[static_cast<size_t>(at[static_cast<size_t>(ag)]++)] = i;
        }
        f.slot.assign(a.col.size(), -1);
        c = DiffCsr{};
        c.n = nc;
        c.ptr.assign(1, 0);
        std::vector<int> mark(static_cast<size_t>(nc), -1);
        for (int ci = 0; ci < nc; ++ci) {
            const int start = static_cast<int>(c.col.size());
            for (int k = f.mem_ptr[static_cast<size_t>(ci)]; k < f.mem_ptr[static_cast<size_t>(ci) + 1]; ++k) {
                const int i = f.mem[static_cast<size_t>(k)];
                for (int q = a.ptr[static_cast<size_t>(i)]; q < a.ptr[static_cast<size_t>(i) + 1]; ++q) {
                    const size_t sq = static_cast<size_t>(q);
                    const int cj = f.agg[static_cast<size_t>(a.col[sq])];
                    if (cj < 0) {
                        f.slot[sq] = -2;
                        continue;
                    }
                    if (cj == ci) continue;
                    if (mark[static_cast<size_t>(cj)] < start) {
                        mark[static_cast<size_t>(cj)] = static_cast<int>(c.col.size());
                        c.col.push_back(cj);
                    }
                    f.slot[sq] = mark[static_cast<size_t>(cj)];
                }
            }
            c.ptr.push_back(static_cast<int>(c.col.size()));
        }
        c.g.assign(c.col.size(), 0.0);
        c.s.assign(static_cast<size_t>(nc), 0.0);
    }

    static void galerkin(const Level& f, DiffCsr& c) {
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (c.n > 2048)
        for (int ci = 0; ci < c.n; ++ci) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t sci = static_cast<size_t>(ci);
                for (int k = c.ptr[sci]; k < c.ptr[sci + 1]; ++k) c.g[static_cast<size_t>(k)] = 0.0;
                double s_acc = 0.0;
                for (int k = f.mem_ptr[sci]; k < f.mem_ptr[sci + 1]; ++k) {
                    const int i = f.mem[static_cast<size_t>(k)];
                    const size_t si = static_cast<size_t>(i);
                    s_acc += f.a.s[si];
                    for (int q = f.a.ptr[si]; q < f.a.ptr[si + 1]; ++q) {
                        const size_t sq = static_cast<size_t>(q);
                        const int sl = f.slot[sq];
                        if (sl >= 0) c.g[static_cast<size_t>(sl)] += f.a.g[sq];
                        else if (sl == -2) s_acc += f.a.g[sq];
                    }
                }
                c.s[sci] = s_acc;
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) throw std::runtime_error("DiffFormAMG::galerkin failed in OpenMP region");
    }

    static int aggregate_level(Level& f) {
        const DiffCsr& a = f.a;
        std::vector<int> mate(static_cast<size_t>(a.n), -1);
        for (int i = 0; i < a.n; ++i) {
            const size_t si = static_cast<size_t>(i);
            const double sum_g = a.diag(i) - a.s[si];
            if (a.s[si] >= (2.0 / (kKappa - 2.0)) * sum_g) mate[si] = -2;
        }
        match_pass(a, kKappa, mate);

        Level p;
        p.a = a;
        p.agg.assign(static_cast<size_t>(a.n), -1);
        int np = 0;
        for (int i = 0; i < a.n; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (mate[si] != -2 && p.agg[si] < 0) {
                p.agg[si] = np;
                if (mate[si] >= 0) p.agg[static_cast<size_t>(mate[si])] = np;
                ++np;
            }
        }
        if (np == 0) return 0;
        DiffCsr c;
        build_pattern(p, np, c);
        galerkin(p, c);
        std::vector<int> mate2(static_cast<size_t>(np), -1);
        match_pass(c, kKappa, mate2);

        f.agg.assign(static_cast<size_t>(a.n), -1);
        int nc = 0;
        for (int ia = 0; ia < np; ++ia) {
            const int ib = mate2[static_cast<size_t>(ia)];
            if (ib >= 0 && ib < ia) continue;
            int m[4]{};
            int cnt = 0;
            for (int k = p.mem_ptr[static_cast<size_t>(ia)]; k < p.mem_ptr[static_cast<size_t>(ia) + 1]; ++k) {
                m[cnt++] = p.mem[static_cast<size_t>(k)];
            }
            const int na = cnt;
            if (ib >= 0) {
                for (int k = p.mem_ptr[static_cast<size_t>(ib)]; k < p.mem_ptr[static_cast<size_t>(ib) + 1]; ++k) {
                    m[cnt++] = p.mem[static_cast<size_t>(k)];
                }
            }
            const bool merged = (ib < 0) || aggregate_ok(a, m, cnt, kKappa);
            for (int q = 0; q < cnt; ++q) {
                f.agg[static_cast<size_t>(m[q])] = nc + ((!merged && q >= na) ? 1 : 0);
            }
            nc += merged ? 1 : 2;
        }
        return nc;
    }

    static void factor_coarsest(Level& lev) {
        const DiffCsr& a = lev.a;
        const int n = a.n;
        lev.coarse_n = n;
        lev.chol.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);
        double slack = 0.0, trace = 0.0;
        for (int i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            const double d = a.diag(i);
            lev.chol[si * n + si] = (d > 0.0) ? d : 1.0;
            slack += a.s[si];
            trace += d;
            for (int k = a.ptr[si]; k < a.ptr[si + 1]; ++k) {
                lev.chol[si * n + static_cast<size_t>(a.col[static_cast<size_t>(k)])] -= a.g[static_cast<size_t>(k)];
            }
        }
        if (slack <= 1e-13 * trace) lev.chol[0] *= 2.0;
        const double diag_floor = 1e-14 * std::max(trace / std::max(n, 1), 1e-300);
        for (int j = 0; j < n; ++j) {
            double* lj = &lev.chol[static_cast<size_t>(j) * n];
            double d = lj[j];
            for (int k = 0; k < j; ++k) d -= lj[k] * lj[k];
            lj[j] = std::sqrt(std::max(d, diag_floor));
            const double inv_ljj = 1.0 / lj[j];
            for (int i = j + 1; i < n; ++i) {
                double* li = &lev.chol[static_cast<size_t>(i) * n];
                double s = li[j];
                for (int k = 0; k < j; ++k) s -= li[k] * lj[k];
                li[j] = s * inv_ljj;
            }
        }
    }

    static void op_diff(const Level& lev, const float* b, const float* x, float* y) {
        const int n = lev.a.n;
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n > 2048)
        for (int i = 0; i < n; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                double acc = static_cast<double>(lev.s[si]) * static_cast<double>(x[si]);
                for (int k = lev.a.ptr[si]; k < lev.a.ptr[si + 1]; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    acc += static_cast<double>(lev.g[sk]) * (static_cast<double>(x[si]) - static_cast<double>(x[static_cast<size_t>(lev.a.col[sk])]));
                }
                y[si] = static_cast<float>(b ? (static_cast<double>(b[si]) - acc) : acc);
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) throw std::runtime_error("DiffFormAMG::op_diff failed in OpenMP region");
    }

    static void sweep_l1_sgs(const Level& lev, const float* b, float* x, const float* old, bool fwd) {
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (lev.a.n > 2048)
        for (int c = 0; c < kChunks; ++c) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const int lo = lev.ch_b[static_cast<size_t>(c)];
                const int hi = lev.ch_b[static_cast<size_t>(c) + 1];
                for (int t = lo; t < hi; ++t) {
                    const int i = fwd ? t : (hi - 1 - (t - lo));
                    const size_t si = static_cast<size_t>(i);
                    double acc = static_cast<double>(b[si]) - static_cast<double>(lev.s[si]) * static_cast<double>(x[si]);
                    for (int k = lev.a.ptr[si]; k < lev.a.ptr[si + 1]; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        const int j = lev.a.col[sk];
                        const float xj = (j >= lo && j < hi) ? x[static_cast<size_t>(j)] : (old ? old[static_cast<size_t>(j)] : 0.0f);
                        acc -= static_cast<double>(lev.g[sk]) * (static_cast<double>(x[si]) - static_cast<double>(xj));
                    }
                    x[si] += static_cast<float>(acc * static_cast<double>(lev.inv_d[si]));
                }
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) throw std::runtime_error("DiffFormAMG::sweep_l1_sgs failed in OpenMP region");
    }

    void solve_coarsest(const Level& lev, const float* b, float* x, std::vector<float>& r_wk, std::vector<double>& y_wk) const {
        const int n = lev.a.n;
        if (lev.coarse_n <= 0) {
            std::fill_n(x, n, 0.0f);
            for (int k = 0; k < 8; ++k) {
                std::copy_n(x, n, r_wk.data());
                sweep_l1_sgs(lev, b, x, r_wk.data(), true);
                std::copy_n(x, n, r_wk.data());
                sweep_l1_sgs(lev, b, x, r_wk.data(), false);
            }
            return;
        }
        for (int i = 0; i < n; ++i) {
            double s = static_cast<double>(b[i]);
            for (int k = 0; k < i; ++k) s -= lev.chol[static_cast<size_t>(i) * n + k] * y_wk[static_cast<size_t>(k)];
            y_wk[static_cast<size_t>(i)] = s / lev.chol[static_cast<size_t>(i) * n + i];
        }
        for (int i = n - 1; i >= 0; --i) {
            double s = y_wk[static_cast<size_t>(i)];
            for (int k = i + 1; k < n; ++k) s -= lev.chol[static_cast<size_t>(k) * n + i] * y_wk[static_cast<size_t>(k)];
            y_wk[static_cast<size_t>(i)] = s / lev.chol[static_cast<size_t>(i) * n + i];
            x[i] = static_cast<float>(y_wk[static_cast<size_t>(i)]);
        }
    }

    void cycle(int l, const float* b, float* x, std::vector<LevelWorkspace>& wks) const {
        const Level& lev = levels_[static_cast<size_t>(l)];
        LevelWorkspace& lw = wks[static_cast<size_t>(l)];
        if (l + 1 == static_cast<int>(levels_.size())) {
            solve_coarsest(lev, b, x, lw.r, lw.y_chol);
            return;
        }
        const Level& c_lev = levels_[static_cast<size_t>(l + 1)];
        LevelWorkspace& cw = wks[static_cast<size_t>(l + 1)];
        std::fill_n(x, lev.a.n, 0.0f);
        sweep_l1_sgs(lev, b, x, nullptr, true);
        op_diff(lev, b, x, lw.r.data());
        for (int ci = 0; ci < c_lev.a.n; ++ci) {
            const size_t sci = static_cast<size_t>(ci);
            double s = 0.0;
            for (int k = lev.mem_ptr[sci]; k < lev.mem_ptr[sci + 1]; ++k) {
                s += static_cast<double>(lw.r[static_cast<size_t>(lev.mem[static_cast<size_t>(k)])]);
            }
            cw.b[sci] = static_cast<float>(s);
        }
        kcycle(l + 1, wks);
        for (int i = 0; i < lev.a.n; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (lev.agg[si] >= 0) x[si] += cw.x[static_cast<size_t>(lev.agg[si])];
            lw.r[si] = x[si];
        }
        sweep_l1_sgs(lev, b, x, lw.r.data(), false);
    }

    void kcycle(int l, std::vector<LevelWorkspace>& wks) const {
        const Level& lev = levels_[static_cast<size_t>(l)];
        LevelWorkspace& lw = wks[static_cast<size_t>(l)];
        if (l + 1 == static_cast<int>(levels_.size())) {
            solve_coarsest(lev, lw.b.data(), lw.x.data(), lw.r, lw.y_chol);
            return;
        }
        const int n = lev.a.n;
        cycle(l, lw.b.data(), lw.c.data(), wks);
        op_diff(lev, nullptr, lw.c.data(), lw.v.data());
        const double rho1 = det_dot_f(lev.ch_b, lw.c, lw.v);
        const double a1 = det_dot_f(lev.ch_b, lw.c, lw.b);
        const double bb = det_dot_f(lev.ch_b, lw.b, lw.b);
        if (!(rho1 > 0.0)) {
            std::copy_n(lw.c.data(), n, lw.x.data());
            return;
        }
        const double t1 = a1 / rho1;
        for (int i = 0; i < n; ++i) lw.b[static_cast<size_t>(i)] = static_cast<float>(lw.b[static_cast<size_t>(i)] - t1 * lw.v[static_cast<size_t>(i)]);
        double cc = t1, cd = 0.0;
        if (det_dot_f(lev.ch_b, lw.b, lw.b) > 0.0625 * bb) {
            cycle(l, lw.b.data(), lw.d.data(), wks);
            op_diff(lev, nullptr, lw.d.data(), lw.w.data());
            const double gam = det_dot_f(lev.ch_b, lw.d, lw.v);
            const double bet = det_dot_f(lev.ch_b, lw.d, lw.w);
            const double a2 = det_dot_f(lev.ch_b, lw.d, lw.b);
            const double rho2 = bet - gam * gam / rho1;
            if (rho2 > 1e-10 * bet) {
                cc = t1 - gam * a2 / (rho1 * rho2);
                cd = a2 / rho2;
            }
        }
        for (int i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            lw.x[si] = static_cast<float>((cd != 0.0) ? (cc * lw.c[si] + cd * lw.d[si]) : (cc * lw.c[si]));
        }
    }

public:
    struct Workspace {
        std::vector<LevelWorkspace> levels;
    };

    DiffFormAMG() = default;

    // Build from symmetric off-diagonal CSR weights g_ij >= 0 and slack/anchor diagonal s_i >= 0.
    DiffFormAMG(int n, std::vector<int> ptr, std::vector<int> col, std::vector<double> g, std::vector<double> s) {
        if (n <= 0) return;
        double max_d = 0.0;
        for (int i = 0; i < n; ++i) {
            double d = s[static_cast<size_t>(i)];
            for (int k = ptr[static_cast<size_t>(i)]; k < ptr[static_cast<size_t>(i) + 1]; ++k) d += g[static_cast<size_t>(k)];
            max_d = std::max(max_d, d);
        }
        mat_scale_ = (max_d > 0.0) ? max_d : 1.0;
        const double inv_s = 1.0 / mat_scale_;
        for (double& v : g) v *= inv_s;
        for (double& v : s) v *= inv_s;

        levels_.reserve(kMaxLevels);
        levels_.emplace_back();
        levels_[0].a = DiffCsr{n, std::move(ptr), std::move(col), std::move(g), std::move(s)};
        while (levels_.back().a.n > kDenseMax && static_cast<int>(levels_.size()) < kMaxLevels) {
            Level& f = levels_.back();
            const int nc = aggregate_level(f);
            if (nc <= 0 || nc > static_cast<int>(0.75 * f.a.n)) {
                f.agg.clear();
                break;
            }
            levels_.emplace_back();
            build_pattern(f, nc, levels_.back().a);
            galerkin(f, levels_.back().a);
        }
        for (Level& lev : levels_) {
            const int ln = lev.a.n;
            lev.ch_b = make_chunks(ln);
            lev.g.resize(lev.a.g.size());
            lev.s.resize(static_cast<size_t>(ln));
            lev.inv_d.resize(static_cast<size_t>(ln));
            for (int c = 0; c < kChunks; ++c) {
                const int lo = lev.ch_b[static_cast<size_t>(c)];
                const int hi = lev.ch_b[static_cast<size_t>(c) + 1];
                for (int i = lo; i < hi; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    double d = lev.a.s[si];
                    for (int k = lev.a.ptr[si]; k < lev.a.ptr[si + 1]; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        const int j = lev.a.col[sk];
                        const bool off = (j < lo || j >= hi);
                        d += lev.a.g[sk] * (off ? 2.0 : 1.0);
                        lev.g[sk] = static_cast<float>(lev.a.g[sk]);
                    }
                    lev.s[si] = static_cast<float>(lev.a.s[si]);
                    lev.inv_d[si] = (d > 0.0) ? static_cast<float>(1.0 / d) : 0.0f;
                }
            }
        }
        if (!levels_.empty() && levels_.back().a.n <= 1500) {
            factor_coarsest(levels_.back());
        }
    }

    bool empty() const noexcept { return levels_.empty(); }

    void prepare_workspace(Workspace& wk) const {
        if (wk.levels.size() == levels_.size() && !levels_.empty() &&
            wk.levels[0].b.size() == static_cast<size_t>(levels_[0].a.n)) {
            return;
        }
        wk.levels.resize(levels_.size());
        for (size_t l = 0; l < levels_.size(); ++l) {
            const size_t ln = static_cast<size_t>(levels_[l].a.n);
            auto& lw = wk.levels[l];
            lw.x.assign(ln, 0.0f);
            lw.b.assign(ln, 0.0f);
            lw.r.assign(ln, 0.0f);
            lw.c.assign(ln, 0.0f);
            lw.v.assign(ln, 0.0f);
            lw.d.assign(ln, 0.0f);
            lw.w.assign(ln, 0.0f);
            lw.y_chol.assign(static_cast<size_t>(levels_[l].coarse_n), 0.0);
        }
    }

    void apply_fp32_into(const std::vector<double>& r, std::vector<double>& out, Workspace& wk) const {
        const size_t n = r.size();
        if (out.size() != n) out.resize(n);
        if (levels_.empty() || n == 0) {
            std::fill(out.begin(), out.end(), 0.0);
            return;
        }
        const double r_inf = tree_max_abs(r);
        if (r_inf == 0.0) {
            std::fill(out.begin(), out.end(), 0.0);
            return;
        }
        prepare_workspace(wk);
        const double inv_rinf = 1.0 / r_inf;
        auto& b0 = wk.levels[0].b;
        auto& x0 = wk.levels[0].x;
        for (size_t i = 0; i < n; ++i) {
            b0[i] = static_cast<float>(r[i] * inv_rinf);
            x0[i] = 0.0f;
        }
        cycle(0, b0.data(), x0.data(), wk.levels);
        const double factor = r_inf / mat_scale_;
        for (size_t i = 0; i < n; ++i) {
            out[i] = static_cast<double>(x0[i]) * factor;
        }
    }
};

} // namespace cfd_solver::linear
