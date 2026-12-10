#pragma once

// Fast O(nnz) GAMG-style unsmoothed aggregation FP32-AMG preconditioner.
// Intended to be included by linear_solvers.hpp after CSR<T> and dense_solve.

namespace cfd_solver::linear {

struct AMGOptions {
    bool smoothed_aggregation = false;
    bool chebyshev_smoother = true;
    float strength = 0.25f;
    int min_coarse = 48;
    int max_levels = 12;
};

struct AMGWorkspace {
    std::vector<float> b0, x0;
    std::vector<std::vector<float>> ax, r, rc, ec;
};

class AMG {
    struct Level {
        CSR<float> a;
        std::vector<int> agg;
        int n_coarse = 0;
        std::vector<float> l1;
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

    void smooth(const Level& lev, std::vector<float>& x, const std::vector<float>& b, std::vector<float>& ax, int steps) const {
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
            #pragma omp parallel for schedule(static) if (lev.a.n > 4096)
            for (int i = 0; i < lev.a.n; ++i) {
                x[static_cast<size_t>(i)] +=
                    tau * (b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)]) / lev.l1[static_cast<size_t>(i)];
            }
        }
    }

    void cycle(int depth, const std::vector<float>& b, std::vector<float>& x, AMGWorkspace& wk) const {
        const auto& lev = levels_[static_cast<size_t>(depth)];
        auto& ax = wk.ax[static_cast<size_t>(depth)];
        if (depth + 1 == static_cast<int>(levels_.size())) {
            if (lev.a.n <= 96) {
                x = dense_solve(lev.a, b);
            } else {
                smooth(lev, x, b, ax, 20);
            }
            return;
        }
        smooth(lev, x, b, ax, 2);
        lev.a.multiply_into(x, ax);
        auto& r = wk.r[static_cast<size_t>(depth)];
        const int n = lev.a.n;
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];

        auto& rc = wk.rc[static_cast<size_t>(depth)];
        auto& ec = wk.ec[static_cast<size_t>(depth)];
        std::fill(rc.begin(), rc.end(), 0.0f);
        for (int i = 0; i < n; ++i) rc[static_cast<size_t>(lev.agg[static_cast<size_t>(i)])] += r[static_cast<size_t>(i)];
        std::fill(ec.begin(), ec.end(), 0.0f);
        cycle(depth + 1, rc, ec, wk);
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) x[static_cast<size_t>(i)] += ec[static_cast<size_t>(lev.agg[static_cast<size_t>(i)])];
        smooth(lev, x, b, ax, 2);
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
        for (size_t k = 0; k < a.val.size(); ++k) first.val[k] = static_cast<float>(a.val[k] * inv_scale);
        levels_.push_back({std::move(first), {}, 0, {}});

        for (int depth = 0; depth < options_.max_levels; ++depth) {
            auto& lev = levels_.back();
            lev.l1.resize(static_cast<size_t>(lev.a.n));
            for (int i = 0; i < lev.a.n; ++i) {
                float sum = 0.0f;
                for (int k = lev.a.row[static_cast<size_t>(i)]; k < lev.a.row[static_cast<size_t>(i) + 1]; ++k)
                    sum += std::abs(lev.a.val[static_cast<size_t>(k)]);
                lev.l1[static_cast<size_t>(i)] = std::max(sum, 1e-20f);
            }
            if (lev.a.n <= options_.min_coarse || depth + 1 == options_.max_levels) break;

            auto agg = aggregate(lev.a, options_.strength);
            const int nc = *std::max_element(agg.begin(), agg.end()) + 1;
            if (nc >= static_cast<int>(0.85 * lev.a.n)) break;
            lev.n_coarse = nc;
            CSR<float> ac = build_coarse_unsmoothed(lev.a, agg, nc);
            lev.agg = std::move(agg);
            levels_.push_back({std::move(ac), {}, 0, {}});
        }
    }

    int levels() const noexcept { return static_cast<int>(levels_.size()); }

    void prepare_workspace(AMGWorkspace& wk) const {
        const size_t nl = levels_.size();
        if (wk.ax.size() == nl && !levels_.empty() && wk.b0.size() == static_cast<size_t>(levels_[0].a.n)) return;
        wk.b0.resize(levels_.empty() ? 0 : static_cast<size_t>(levels_[0].a.n));
        wk.x0.resize(wk.b0.size());
        wk.ax.resize(nl);
        wk.r.resize(nl);
        wk.rc.resize(nl);
        wk.ec.resize(nl);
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
        out.resize(r.size());
        const double r_inf = tree_max_abs(r);
        if (r_inf == 0.0) {
            std::fill(out.begin(), out.end(), 0.0);
            return;
        }
        prepare_workspace(wk);
        const int n = static_cast<int>(r.size());
        const double inv_rinf = 1.0 / r_inf;
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            wk.b0[static_cast<size_t>(i)] = static_cast<float>(r[static_cast<size_t>(i)] * inv_rinf);
            wk.x0[static_cast<size_t>(i)] = 0.0f;
        }
        for (int c = 0; c < cycles; ++c) {
            cycle(0, wk.b0, wk.x0, wk);
        }
        const double factor = r_inf / mat_scale_;
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            out[static_cast<size_t>(i)] = static_cast<double>(wk.x0[static_cast<size_t>(i)]) * factor;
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
