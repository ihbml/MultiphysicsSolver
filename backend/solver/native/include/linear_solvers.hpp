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

struct AMGOptions {
    bool smoothed_aggregation = true;
    bool chebyshev_smoother = true;
    float strength = 0.25f;
    int min_coarse = 16;
    int max_levels = 12;
};

class AMG {
    struct Level {
        CSR<float> a;
        CSR<float> p;
        CSR<float> pt;
        std::vector<float> l1;
    };

    std::vector<Level> levels_;
    AMGOptions options_;

    static std::vector<int> aggregate(const CSR<float>& a, float threshold) {
        const int n = a.n;
        std::vector<std::vector<int>> strong(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            float largest = 0.0f;
            for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k)
                if (a.col[static_cast<size_t>(k)] != i) largest = std::max(largest, std::abs(a.val[static_cast<size_t>(k)]));
            for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
                const int j = a.col[static_cast<size_t>(k)];
                if (j != i && largest > 0.0f && std::abs(a.val[static_cast<size_t>(k)]) >= threshold * largest) {
                    strong[static_cast<size_t>(i)].push_back(j);
                    strong[static_cast<size_t>(j)].push_back(i);
                }
            }
        }
        for (auto& nb : strong) { std::sort(nb.begin(), nb.end()); nb.erase(std::unique(nb.begin(), nb.end()), nb.end()); }
        std::vector<double> priority(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            uint32_t h = static_cast<uint32_t>(i + 1) * 2654435761u;
            h ^= h >> 16;
            priority[static_cast<size_t>(i)] = static_cast<double>(strong[static_cast<size_t>(i)].size()) + static_cast<double>(h) / 4294967296.0;
        }
        std::vector<int> state(static_cast<size_t>(n), -1);
        int undecided = n;
        while (undecided > 0) {
            std::vector<int> seeds;
            for (int i = 0; i < n; ++i) {
                if (state[static_cast<size_t>(i)] != -1) continue;
                bool maximal = true;
                for (int j : strong[static_cast<size_t>(i)]) {
                    if (state[static_cast<size_t>(j)] == -1 &&
                        (priority[static_cast<size_t>(j)] > priority[static_cast<size_t>(i)] ||
                         (priority[static_cast<size_t>(j)] == priority[static_cast<size_t>(i)] && j > i))) {
                        maximal = false; break;
                    }
                }
                if (maximal) seeds.push_back(i);
            }
            if (seeds.empty()) break;
            for (int i : seeds) { state[static_cast<size_t>(i)] = 1; --undecided; }
            for (int i : seeds)
                for (int j : strong[static_cast<size_t>(i)])
                    if (state[static_cast<size_t>(j)] == -1) { state[static_cast<size_t>(j)] = 0; --undecided; }
        }
        std::vector<int> seed_id(static_cast<size_t>(n), -1);
        int nc = 0;
        for (int i = 0; i < n; ++i) if (state[static_cast<size_t>(i)] == 1) seed_id[static_cast<size_t>(i)] = nc++;
        std::vector<int> agg = seed_id;
        for (int i = 0; i < n; ++i) {
            if (agg[static_cast<size_t>(i)] >= 0) continue;
            float best = -1.0f;
            for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
                const int j = a.col[static_cast<size_t>(k)];
                if (seed_id[static_cast<size_t>(j)] >= 0 && std::abs(a.val[static_cast<size_t>(k)]) > best) {
                    best = std::abs(a.val[static_cast<size_t>(k)]); agg[static_cast<size_t>(i)] = seed_id[static_cast<size_t>(j)];
                }
            }
            if (agg[static_cast<size_t>(i)] < 0) agg[static_cast<size_t>(i)] = nc++;
        }
        return agg;
    }

    void smooth(const Level& lev, std::vector<float>& x, const std::vector<float>& b, int steps) const {
        std::vector<float> ax;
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
            #pragma omp parallel for schedule(static) if (lev.a.n > 2048)
            for (int i = 0; i < lev.a.n; ++i) {
                x[static_cast<size_t>(i)] +=
                    tau * (b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)]) / lev.l1[static_cast<size_t>(i)];
            }
        }
    }

    void cycle(int depth, const std::vector<float>& b, std::vector<float>& x) const {
        const auto& lev = levels_[static_cast<size_t>(depth)];
        if (depth + 1 == static_cast<int>(levels_.size())) {
            x = dense_solve(lev.a, b);
            return;
        }
        smooth(lev, x, b, 3);
        const auto ax = lev.a.multiply(x);
        std::vector<float> r(b.size());
        for (size_t i = 0; i < b.size(); ++i) r[i] = b[i] - ax[i];
        const auto rc = lev.pt.multiply(r);
        std::vector<float> ec(rc.size(), 0.0f);
        cycle(depth + 1, rc, ec);
        const auto corr = lev.p.multiply(ec);
        for (size_t i = 0; i < x.size(); ++i) x[i] += corr[i];
        smooth(lev, x, b, 3);
    }

public:
    AMG() = default;

    explicit AMG(const CSR<double>& a, AMGOptions options = {}) : options_(options) {
        if (a.n == 0 || a.row.size() != static_cast<size_t>(a.n + 1)) {
            throw std::invalid_argument("empty AMG matrix");
        }
        CSR<float> first;
        first.n = a.n;
        first.row = a.row;
        first.col = a.col;
        first.val.resize(a.val.size());
        // Scale matrix into FP32 safely by max diag so extreme units never overflow/underflow float
        double max_diag = 0.0;
        for (int i = 0; i < a.n; ++i) {
            for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
                if (a.col[static_cast<size_t>(k)] == i) {
                    max_diag = std::max(max_diag, std::abs(a.val[static_cast<size_t>(k)]));
                }
            }
        }
        mat_scale_ = (max_diag > 0.0) ? max_diag : 1.0;
        const double inv_scale = 1.0 / mat_scale_;
        for (size_t k = 0; k < a.val.size(); ++k) {
            first.val[k] = static_cast<float>(a.val[k] * inv_scale);
        }
        levels_.push_back({std::move(first), {}, {}, {}});

        for (int depth = 0; depth < options_.max_levels; ++depth) {
            auto& lev = levels_.back();
            lev.l1.resize(static_cast<size_t>(lev.a.n));
            for (int i = 0; i < lev.a.n; ++i) {
                float sum = 0.0f;
                for (int k = lev.a.row[static_cast<size_t>(i)]; k < lev.a.row[static_cast<size_t>(i) + 1]; ++k) {
                    sum += std::abs(lev.a.val[static_cast<size_t>(k)]);
                }
                lev.l1[static_cast<size_t>(i)] = std::max(sum, 1e-20f);
            }
            if (lev.a.n <= options_.min_coarse || depth + 1 == options_.max_levels) break;

            const auto agg = aggregate(lev.a, options_.strength);
            const int nc = *std::max_element(agg.begin(), agg.end()) + 1;
            if (nc >= static_cast<int>(0.85 * lev.a.n)) break;

            std::vector<std::pair<int, std::pair<int, float>>> p_trips;
            p_trips.reserve(static_cast<size_t>(lev.a.n) * 4);
            for (int i = 0; i < lev.a.n; ++i) {
                p_trips.push_back({i, {agg[static_cast<size_t>(i)], 1.0f}});
                if (options_.smoothed_aggregation) {
                    float diag = 0.0f;
                    for (int k = lev.a.row[static_cast<size_t>(i)]; k < lev.a.row[static_cast<size_t>(i) + 1]; ++k) {
                        if (lev.a.col[static_cast<size_t>(k)] == i) diag = lev.a.val[static_cast<size_t>(k)];
                    }
                    if (std::abs(diag) >= 1e-20f) {
                        for (int k = lev.a.row[static_cast<size_t>(i)]; k < lev.a.row[static_cast<size_t>(i) + 1]; ++k) {
                            const int cj = agg[static_cast<size_t>(lev.a.col[static_cast<size_t>(k)])];
                            p_trips.push_back({i, {cj, -0.66f * lev.a.val[static_cast<size_t>(k)] / diag}});
                        }
                    }
                }
            }
            lev.p = build_csr_from_triplets(lev.a.n, p_trips, nc);
            lev.pt = transpose_csr(lev.p, nc);

            std::vector<std::pair<int, std::pair<int, float>>> c_trips;
            c_trips.reserve(lev.a.val.size() * 2);
            for (int i = 0; i < lev.a.n; ++i) {
                for (int pk = lev.p.row[static_cast<size_t>(i)]; pk < lev.p.row[static_cast<size_t>(i) + 1]; ++pk) {
                    const int ci = lev.p.col[static_cast<size_t>(pk)];
                    const float pval = lev.p.val[static_cast<size_t>(pk)];
                    for (int ak = lev.a.row[static_cast<size_t>(i)]; ak < lev.a.row[static_cast<size_t>(i) + 1]; ++ak) {
                        const int j = lev.a.col[static_cast<size_t>(ak)];
                        const float aval = lev.a.val[static_cast<size_t>(ak)];
                        for (int qk = lev.p.row[static_cast<size_t>(j)]; qk < lev.p.row[static_cast<size_t>(j) + 1]; ++qk) {
                            const int cj = lev.p.col[static_cast<size_t>(qk)];
                            c_trips.push_back({ci, {cj, pval * aval * lev.p.val[static_cast<size_t>(qk)]}});
                        }
                    }
                }
            }
            levels_.push_back({build_csr_from_triplets(nc, c_trips), {}, {}, {}});
        }
    }

    int levels() const noexcept { return static_cast<int>(levels_.size()); }

    std::vector<double> apply_fp32(const std::vector<double>& r, int cycles = 1) const {
        const double r_inf = tree_max_abs(r);
        if (r_inf == 0.0) return std::vector<double>(r.size(), 0.0);
        std::vector<float> b(r.size()), x(r.size(), 0.0f);
        for (size_t i = 0; i < r.size(); ++i) {
            b[i] = static_cast<float>(r[i] / r_inf);
        }
        for (int c = 0; c < cycles; ++c) {
            cycle(0, b, x);
        }
        std::vector<double> out(r.size());
        const double factor = r_inf / mat_scale_;
        for (size_t i = 0; i < r.size(); ++i) {
            out[i] = static_cast<double>(x[i]) * factor;
        }
        return out;
    }

private:
    double mat_scale_ = 1.0;
};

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
    const std::vector<double>* x_init = nullptr
) {
    const int n = a.n;
    SolveReport out;
    out.x = x_init ? *x_init : std::vector<double>(static_cast<size_t>(n), 0.0);

    std::vector<double> inv_diag(static_cast<size_t>(n), 1.0);
    for (int i = 0; i < n; ++i) {
        for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
            if (a.col[static_cast<size_t>(k)] == i && std::abs(a.val[static_cast<size_t>(k)]) > 1e-30) {
                inv_diag[static_cast<size_t>(i)] = 1.0 / a.val[static_cast<size_t>(k)];
            }
        }
    }

    auto apply_pre = [&](const std::vector<double>& v) -> std::vector<double> {
        if (amg_pre) return amg_pre->apply_fp32(v, 1);
        std::vector<double> z(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            z[static_cast<size_t>(i)] = v[static_cast<size_t>(i)] * inv_diag[static_cast<size_t>(i)];
        }
        return z;
    };

    const auto ax0 = a.multiply(out.x);
    std::vector<double> r(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax0[static_cast<size_t>(i)];
    }
    const double b_norm = std::max(tree_norm(b), 1e-30);
    const double target = tol * b_norm;
    if (tree_norm(r) <= target) {
        out.converged = true;
        assess_residual(a, b, out);
        return out;
    }

    std::vector<double> r0 = r;
    std::vector<double> p(static_cast<size_t>(n), 0.0);
    std::vector<double> v(static_cast<size_t>(n), 0.0);
    std::vector<double> s(static_cast<size_t>(n), 0.0);
    double rho_old = 1.0, alpha = 1.0, omega = 1.0;

    for (int it = 0; it < max_steps; ++it) {
        const double rn = tree_norm(r);
        if (rn <= target) {
            out.converged = true;
            break;
        }
        const double rho = tree_dot(r0, r);
        if (std::abs(rho) < 1e-300 || std::abs(omega) < 1e-300) {
            out.stagnated = true;
            break;
        }
        const double beta = (rho / rho_old) * (alpha / omega);
        for (int i = 0; i < n; ++i) {
            p[static_cast<size_t>(i)] = r[static_cast<size_t>(i)] +
                beta * (p[static_cast<size_t>(i)] - omega * v[static_cast<size_t>(i)]);
        }
        const auto ph = apply_pre(p);
        a.multiply_into(ph, v);
        const double den = tree_dot(r0, v);
        if (std::abs(den) < 1e-300) {
            out.stagnated = true;
            break;
        }
        alpha = rho / den;
        for (int i = 0; i < n; ++i) {
            s[static_cast<size_t>(i)] = r[static_cast<size_t>(i)] - alpha * v[static_cast<size_t>(i)];
        }
        if (tree_norm(s) <= target) {
            for (int i = 0; i < n; ++i) {
                out.x[static_cast<size_t>(i)] += alpha * ph[static_cast<size_t>(i)];
            }
            ++out.iterations;
            out.converged = true;
            break;
        }
        const auto sh = apply_pre(s);
        const auto t = a.multiply(sh);
        const double tt = tree_dot(t, t);
        if (tt < 1e-300) {
            out.stagnated = true;
            break;
        }
        omega = tree_dot(t, s) / tt;
        for (int i = 0; i < n; ++i) {
            out.x[static_cast<size_t>(i)] += alpha * ph[static_cast<size_t>(i)] + omega * sh[static_cast<size_t>(i)];
            r[static_cast<size_t>(i)] = s[static_cast<size_t>(i)] - omega * t[static_cast<size_t>(i)];
        }
        rho_old = rho;
        ++out.iterations;

        if (it % 8 == 7) {
            const auto ax = a.multiply(out.x);
            for (int i = 0; i < n; ++i) {
                r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
            }
        }
    }
    assess_residual(a, b, out);
    return out;
}

inline SolveReport solve_fgmres_amg(
    const CSR<double>& a,
    const std::vector<double>& b,
    const AMG& pre,
    double tol = 1e-11,
    int max_iters = 120,
    int restart = 25
) {
    const int n = a.n;
    SolveReport out;
    out.x.assign(static_cast<size_t>(n), 0.0);
    const double b_norm = std::max(tree_norm(b), 1e-30);
    const double target = tol * b_norm;

    std::vector<double> r = b;
    double rnorm = tree_norm(r);
    if (rnorm <= target) {
        out.converged = true;
        assess_residual(a, b, out);
        return out;
    }

    int total_its = 0;
    while (total_its < max_iters) {
        const int m = std::min(restart, max_iters - total_its);
        std::vector<std::vector<double>> V(static_cast<size_t>(m + 1), std::vector<double>(static_cast<size_t>(n), 0.0));
        std::vector<std::vector<double>> Z(static_cast<size_t>(m));
        std::vector<std::vector<double>> H(static_cast<size_t>(m + 1), std::vector<double>(static_cast<size_t>(m), 0.0));
        std::vector<double> g(static_cast<size_t>(m + 1), 0.0);
        std::vector<double> cs(static_cast<size_t>(m), 0.0), sn(static_cast<size_t>(m), 0.0);

        for (int i = 0; i < n; ++i) V[0][static_cast<size_t>(i)] = r[static_cast<size_t>(i)] / rnorm;
        g[0] = rnorm;

        int k_done = 0;
        for (int k = 0; k < m; ++k) {
            Z[static_cast<size_t>(k)] = pre.apply_fp32(V[static_cast<size_t>(k)], 1);
            auto w = a.multiply(Z[static_cast<size_t>(k)]);
            for (int j = 0; j <= k; ++j) {
                H[static_cast<size_t>(j)][static_cast<size_t>(k)] = tree_dot(w, V[static_cast<size_t>(j)]);
                const double hij = H[static_cast<size_t>(j)][static_cast<size_t>(k)];
                for (int i = 0; i < n; ++i) {
                    w[static_cast<size_t>(i)] -= hij * V[static_cast<size_t>(j)][static_cast<size_t>(i)];
                }
            }
            const double h_next = tree_norm(w);
            H[static_cast<size_t>(k + 1)][static_cast<size_t>(k)] = h_next;
            if (h_next > 1e-300) {
                for (int i = 0; i < n; ++i) V[static_cast<size_t>(k + 1)][static_cast<size_t>(i)] = w[static_cast<size_t>(i)] / h_next;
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
            for (int i = 0; i < n; ++i) {
                out.x[static_cast<size_t>(i)] += yj * Z[static_cast<size_t>(j)][static_cast<size_t>(i)];
            }
        }
        const auto ax = a.multiply(out.x);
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

    assess_residual(a, b, out);
    return out;
}

inline SolveReport solve_pressure_system(
    const CSR<double>& a,
    const std::vector<double>& b,
    int linear_mode,
    double tol = 1e-11,
    int max_iters = 250
) {
    const double b_norm = tree_norm(b);
    if (b_norm == 0.0) {
        SolveReport zero;
        zero.x.assign(static_cast<size_t>(a.n), 0.0);
        zero.converged = true;
        return zero;
    }
    AMG amg(a);
    SolveReport rep = solve_fgmres_amg(a, b, amg, tol, max_iters, 25);
    if (!rep.converged || linear_mode == 1) {
        auto rep2 = solve_bicgstab(a, b, &amg, tol, max_iters * 2, &rep.x);
        if (rep2.converged || rep2.eta_round < rep.eta_round) {
            rep = std::move(rep2);
        }
    }
    if (!rep.converged) {
        // FP64 Jacobi-preconditioned BiCGStab fallback prevents FP32 floor stagnation
        auto rep3 = solve_bicgstab(a, b, nullptr, tol, std::max(600, max_iters * 4), &rep.x);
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
