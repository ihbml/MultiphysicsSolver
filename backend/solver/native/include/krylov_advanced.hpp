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

#if defined(__AVX2__)
#include <immintrin.h>
#define CFD_KRYLOV_AVX2 1
#else
#define CFD_KRYLOV_AVX2 0
#endif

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

struct GcroDrState {
    std::vector<std::vector<double>> U;
    std::vector<std::vector<double>> C;

    void clear() {
        U.clear();
        C.clear();
    }
};

namespace krylov_detail {

constexpr int64_t kDetBlock = 256;
// Below 16k DOFs (128 KB), single-threaded AVX2 runs entirely in L1/L2 in ~1-3 us,
// avoiding Windows OpenMP fork/join overhead (~5-15 us per region).
constexpr int64_t kOmpDofThreshold = 16384;
constexpr size_t kMaxRetainedWorkspaceBytes = 128ULL * 1024ULL * 1024ULL;

#if CFD_KRYLOV_AVX2
inline double hsum256(__m256d v) noexcept {
    const __m128d hi = _mm256_extractf128_pd(v, 1);
    const __m128d lo = _mm256_castpd256_pd128(v);
    const __m128d s = _mm_add_pd(lo, hi);
    return _mm_cvtsd_f64(_mm_add_sd(s, _mm_unpackhi_pd(s, s)));
}
#endif

// Exact pairwise binary tree reduction matching fvm_mesh_layout.hpp (1T == 8T bit-identical).
inline double pairwise_reduce_strided(double* buf, int64_t count, int64_t stride) noexcept {
    if (count <= 0) return 0.0;
    int64_t len = count;
    while (len > 1) {
        const int64_t next_len = (len + 1) / 2;
        for (int64_t i = 0; i < next_len; ++i) {
            const int64_t i0 = 2 * i;
            const int64_t i1 = i0 + 1;
            buf[i * stride] = (i1 < len) ? (buf[i0 * stride] + buf[i1 * stride]) : buf[i0 * stride];
        }
        len = next_len;
    }
    return buf[0];
}

inline double block_dot(const double* a, const double* b, int64_t len) noexcept {
#if CFD_KRYLOV_AVX2
    __m256d s0 = _mm256_setzero_pd();
    __m256d s1 = _mm256_setzero_pd();
    int64_t i = 0;
    for (; i + 8 <= len; i += 8) {
        s0 = _mm256_add_pd(s0, _mm256_mul_pd(_mm256_loadu_pd(a + i), _mm256_loadu_pd(b + i)));
        s1 = _mm256_add_pd(s1, _mm256_mul_pd(_mm256_loadu_pd(a + i + 4), _mm256_loadu_pd(b + i + 4)));
    }
    double tail = hsum256(_mm256_add_pd(s0, s1));
    for (; i < len; ++i) tail += a[i] * b[i];
    return tail;
#else
    double acc = 0.0;
    for (int64_t i = 0; i < len; ++i) acc += a[i] * b[i];
    return acc;
#endif
}

inline double block_norm_sq(const double* a, int64_t len) noexcept {
#if CFD_KRYLOV_AVX2
    __m256d s0 = _mm256_setzero_pd();
    __m256d s1 = _mm256_setzero_pd();
    int64_t i = 0;
    for (; i + 8 <= len; i += 8) {
        const __m256d v0 = _mm256_loadu_pd(a + i);
        const __m256d v1 = _mm256_loadu_pd(a + i + 4);
        s0 = _mm256_add_pd(s0, _mm256_mul_pd(v0, v0));
        s1 = _mm256_add_pd(s1, _mm256_mul_pd(v1, v1));
    }
    double tail = hsum256(_mm256_add_pd(s0, s1));
    for (; i < len; ++i) tail += a[i] * a[i];
    return tail;
#else
    double acc = 0.0;
    for (int64_t i = 0; i < len; ++i) acc += a[i] * a[i];
    return acc;
#endif
}

inline double det_dot(int dof_n, const double* a, const double* b, std::vector<double>& partials) {
    if (dof_n <= 0) return 0.0;
    const int64_t n = dof_n;
    const int64_t num_blocks = (n + kDetBlock - 1) / kDetBlock;
    if (partials.size() < static_cast<size_t>(num_blocks)) partials.resize(static_cast<size_t>(num_blocks));
    double* p_buf = partials.data();
    std::atomic<bool> failed{false};

    #pragma omp parallel if (n > kOmpDofThreshold)
    {
        try {
            #pragma omp for schedule(static)
            for (int64_t blk = 0; blk < num_blocks; ++blk) {
                const int64_t start = blk * kDetBlock;
                const int64_t len = std::min(n - start, kDetBlock);
                p_buf[blk] = block_dot(a + start, b + start, len);
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("krylov_detail::det_dot failed in OpenMP region");
    return pairwise_reduce_strided(p_buf, num_blocks, 1);
}

inline double det_norm_sq(int dof_n, const double* a, std::vector<double>& partials) {
    if (dof_n <= 0) return 0.0;
    const int64_t n = dof_n;
    const int64_t num_blocks = (n + kDetBlock - 1) / kDetBlock;
    if (partials.size() < static_cast<size_t>(num_blocks)) partials.resize(static_cast<size_t>(num_blocks));
    double* p_buf = partials.data();
    std::atomic<bool> failed{false};

    #pragma omp parallel if (n > kOmpDofThreshold)
    {
        try {
            #pragma omp for schedule(static)
            for (int64_t blk = 0; blk < num_blocks; ++blk) {
                const int64_t start = blk * kDetBlock;
                const int64_t len = std::min(n - start, kDetBlock);
                p_buf[blk] = block_norm_sq(a + start, len);
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("krylov_detail::det_norm_sq failed in OpenMP region");
    return pairwise_reduce_strided(p_buf, num_blocks, 1);
}

inline double det_norm(int dof_n, const double* a, std::vector<double>& partials) {
    const double d = det_norm_sq(dof_n, a, partials);
    if (!std::isfinite(d)) return std::numeric_limits<double>::quiet_NaN();
    return std::sqrt(std::max(0.0, d));
}

inline double det_sub_and_norm(
    int dof_n,
    const double* b,
    const double* ax,
    double* r,
    std::vector<double>& partials
) {
    if (dof_n <= 0) return 0.0;
    const int64_t n = dof_n;
    const int64_t num_blocks = (n + kDetBlock - 1) / kDetBlock;
    if (partials.size() < static_cast<size_t>(num_blocks)) partials.resize(static_cast<size_t>(num_blocks));
    double* p_buf = partials.data();
    std::atomic<bool> failed{false};

    #pragma omp parallel if (n > kOmpDofThreshold)
    {
        try {
            #pragma omp for schedule(static)
            for (int64_t blk = 0; blk < num_blocks; ++blk) {
                const int64_t start = blk * kDetBlock;
                const int64_t len = std::min(n - start, kDetBlock);
                const double* bp = b + start;
                const double* ap = ax + start;
                double* rp = r + start;
#if CFD_KRYLOV_AVX2
                __m256d s0 = _mm256_setzero_pd();
                __m256d s1 = _mm256_setzero_pd();
                int64_t i = 0;
                for (; i + 8 <= len; i += 8) {
                    const __m256d d0 = _mm256_sub_pd(_mm256_loadu_pd(bp + i), _mm256_loadu_pd(ap + i));
                    const __m256d d1 = _mm256_sub_pd(_mm256_loadu_pd(bp + i + 4), _mm256_loadu_pd(ap + i + 4));
                    _mm256_storeu_pd(rp + i, d0);
                    _mm256_storeu_pd(rp + i + 4, d1);
                    s0 = _mm256_add_pd(s0, _mm256_mul_pd(d0, d0));
                    s1 = _mm256_add_pd(s1, _mm256_mul_pd(d1, d1));
                }
                double acc = hsum256(_mm256_add_pd(s0, s1));
                for (; i < len; ++i) {
                    const double d = bp[i] - ap[i];
                    rp[i] = d;
                    acc += d * d;
                }
                p_buf[blk] = acc;
#else
                double acc = 0.0;
                for (int64_t i = 0; i < len; ++i) {
                    const double d = bp[i] - ap[i];
                    rp[i] = d;
                    acc += d * d;
                }
                p_buf[blk] = acc;
#endif
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("krylov_detail::det_sub_and_norm failed in OpenMP region");
    const double d = pairwise_reduce_strided(p_buf, num_blocks, 1);
    if (!std::isfinite(d)) return std::numeric_limits<double>::quiet_NaN();
    return std::sqrt(std::max(0.0, d));
}

inline void scale_copy(int dof_n, const double* src, double inv_s, double* dst) {
    const int64_t n = dof_n;
    std::atomic<bool> failed{false};
    #pragma omp parallel if (n > kOmpDofThreshold)
    {
        try {
            #pragma omp for schedule(static)
            for (int64_t blk = 0; blk < (n + kDetBlock - 1) / kDetBlock; ++blk) {
                const int64_t start = blk * kDetBlock;
                const int64_t len = std::min(n - start, kDetBlock);
                const double* sp = src + start;
                double* dp = dst + start;
#if CFD_KRYLOV_AVX2
                const __m256d vs = _mm256_set1_pd(inv_s);
                int64_t i = 0;
                for (; i + 8 <= len; i += 8) {
                    _mm256_storeu_pd(dp + i, _mm256_mul_pd(_mm256_loadu_pd(sp + i), vs));
                    _mm256_storeu_pd(dp + i + 4, _mm256_mul_pd(_mm256_loadu_pd(sp + i + 4), vs));
                }
                for (; i < len; ++i) dp[i] = sp[i] * inv_s;
#else
                for (int64_t i = 0; i < len; ++i) dp[i] = sp[i] * inv_s;
#endif
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("krylov_detail::scale_copy failed in OpenMP region");
}

inline void scale_inplace(int dof_n, double* x, double inv_s) {
    scale_copy(dof_n, x, inv_s, x);
}

// Single-pass L1-tiled deterministic multi-dot + ||w||^2 (replaces k+2 separate scans & barriers).
inline void fused_multi_dot_and_norm_sq(
    int dof_n,
    const double* w,
    const double* const* vecs,
    int num_vecs,
    double* out_dots,
    double* out_w_sq,
    std::vector<double>& block_partials
) {
    const int64_t n = dof_n;
    if (n <= 0) {
        for (int j = 0; j < num_vecs; ++j) out_dots[j] = 0.0;
        if (out_w_sq) *out_w_sq = 0.0;
        return;
    }
    const int64_t num_blocks = (n + kDetBlock - 1) / kDetBlock;
    const int n_out = num_vecs + (out_w_sq ? 1 : 0);
    // Pad stride to 8 doubles (64B) to eliminate false sharing between adjacent thread blocks.
    const int64_t stride = ((static_cast<int64_t>(n_out) + 7) / 8) * 8;
    const size_t needed = static_cast<size_t>(num_blocks * stride);
    if (block_partials.size() < needed) block_partials.resize(needed);
    double* bp_all = block_partials.data();
    std::atomic<bool> failed{false};

    #pragma omp parallel if (n > kOmpDofThreshold)
    {
        try {
            #pragma omp for schedule(static)
            for (int64_t blk = 0; blk < num_blocks; ++blk) {
                const int64_t start = blk * kDetBlock;
                const int64_t len = std::min(n - start, kDetBlock);
                const double* wp = w + start;
                double* bp = bp_all + blk * stride;

                int j = 0;
                for (; j + 4 <= num_vecs; j += 4) {
                    const double* v0 = vecs[j + 0] + start;
                    const double* v1 = vecs[j + 1] + start;
                    const double* v2 = vecs[j + 2] + start;
                    const double* v3 = vecs[j + 3] + start;
#if CFD_KRYLOV_AVX2
                    __m256d d0 = _mm256_setzero_pd();
                    __m256d d1 = _mm256_setzero_pd();
                    __m256d d2 = _mm256_setzero_pd();
                    __m256d d3 = _mm256_setzero_pd();
                    int64_t i = 0;
                    for (; i + 4 <= len; i += 4) {
                        const __m256d wv = _mm256_loadu_pd(wp + i);
                        d0 = _mm256_add_pd(d0, _mm256_mul_pd(wv, _mm256_loadu_pd(v0 + i)));
                        d1 = _mm256_add_pd(d1, _mm256_mul_pd(wv, _mm256_loadu_pd(v1 + i)));
                        d2 = _mm256_add_pd(d2, _mm256_mul_pd(wv, _mm256_loadu_pd(v2 + i)));
                        d3 = _mm256_add_pd(d3, _mm256_mul_pd(wv, _mm256_loadu_pd(v3 + i)));
                    }
                    double a0 = hsum256(d0), a1 = hsum256(d1), a2 = hsum256(d2), a3 = hsum256(d3);
                    for (; i < len; ++i) {
                        const double wi = wp[i];
                        a0 += wi * v0[i]; a1 += wi * v1[i]; a2 += wi * v2[i]; a3 += wi * v3[i];
                    }
                    bp[j + 0] = a0; bp[j + 1] = a1; bp[j + 2] = a2; bp[j + 3] = a3;
#else
                    double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
                    for (int64_t i = 0; i < len; ++i) {
                        const double wi = wp[i];
                        a0 += wi * v0[i]; a1 += wi * v1[i]; a2 += wi * v2[i]; a3 += wi * v3[i];
                    }
                    bp[j + 0] = a0; bp[j + 1] = a1; bp[j + 2] = a2; bp[j + 3] = a3;
#endif
                }
                for (; j < num_vecs; ++j) {
                    bp[j] = block_dot(wp, vecs[j] + start, len);
                }
                if (out_w_sq) {
                    bp[num_vecs] = block_norm_sq(wp, len);
                }
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("krylov_detail::fused_multi_dot_and_norm_sq failed");

    for (int j = 0; j < num_vecs; ++j) {
        out_dots[j] = pairwise_reduce_strided(bp_all + j, num_blocks, stride);
    }
    if (out_w_sq) {
        *out_w_sq = pairwise_reduce_strided(bp_all + num_vecs, num_blocks, stride);
    }
}

// Single-pass L1-tiled fused w -= sum_j coeffs[j] * vecs[j] with optional returned ||w||_2.
inline double fused_multi_axpy_sub_norm(
    int dof_n,
    double* w,
    const double* const* vecs,
    const double* coeffs,
    int num_vecs,
    bool compute_norm,
    std::vector<double>& partials
) {
    const int64_t n = dof_n;
    if (n <= 0) return 0.0;
    const int64_t num_blocks = (n + kDetBlock - 1) / kDetBlock;
    if (compute_norm && partials.size() < static_cast<size_t>(num_blocks)) {
        partials.resize(static_cast<size_t>(num_blocks));
    }
    double* p_buf = compute_norm ? partials.data() : nullptr;
    std::atomic<bool> failed{false};

    #pragma omp parallel if (n > kOmpDofThreshold)
    {
        try {
            #pragma omp for schedule(static)
            for (int64_t blk = 0; blk < num_blocks; ++blk) {
                const int64_t start = blk * kDetBlock;
                const int64_t len = std::min(n - start, kDetBlock);
                double* wp = w + start;

                int j = 0;
                for (; j + 4 <= num_vecs; j += 4) {
                    const double c0 = coeffs[j + 0], c1 = coeffs[j + 1], c2 = coeffs[j + 2], c3 = coeffs[j + 3];
                    const double* v0 = vecs[j + 0] + start;
                    const double* v1 = vecs[j + 1] + start;
                    const double* v2 = vecs[j + 2] + start;
                    const double* v3 = vecs[j + 3] + start;
#if CFD_KRYLOV_AVX2
                    const __m256d vc0 = _mm256_set1_pd(c0);
                    const __m256d vc1 = _mm256_set1_pd(c1);
                    const __m256d vc2 = _mm256_set1_pd(c2);
                    const __m256d vc3 = _mm256_set1_pd(c3);
                    int64_t i = 0;
                    for (; i + 4 <= len; i += 4) {
                        __m256d wv = _mm256_loadu_pd(wp + i);
                        wv = _mm256_sub_pd(wv, _mm256_mul_pd(vc0, _mm256_loadu_pd(v0 + i)));
                        wv = _mm256_sub_pd(wv, _mm256_mul_pd(vc1, _mm256_loadu_pd(v1 + i)));
                        wv = _mm256_sub_pd(wv, _mm256_mul_pd(vc2, _mm256_loadu_pd(v2 + i)));
                        wv = _mm256_sub_pd(wv, _mm256_mul_pd(vc3, _mm256_loadu_pd(v3 + i)));
                        _mm256_storeu_pd(wp + i, wv);
                    }
                    for (; i < len; ++i) wp[i] -= (c0 * v0[i] + c1 * v1[i] + c2 * v2[i] + c3 * v3[i]);
#else
                    for (int64_t i = 0; i < len; ++i) wp[i] -= (c0 * v0[i] + c1 * v1[i] + c2 * v2[i] + c3 * v3[i]);
#endif
                }
                for (; j < num_vecs; ++j) {
                    const double cj = coeffs[j];
                    const double* vj = vecs[j] + start;
#if CFD_KRYLOV_AVX2
                    const __m256d vc = _mm256_set1_pd(cj);
                    int64_t i = 0;
                    for (; i + 4 <= len; i += 4) {
                        const __m256d wv = _mm256_loadu_pd(wp + i);
                        _mm256_storeu_pd(wp + i, _mm256_sub_pd(wv, _mm256_mul_pd(vc, _mm256_loadu_pd(vj + i))));
                    }
                    for (; i < len; ++i) wp[i] -= cj * vj[i];
#else
                    for (int64_t i = 0; i < len; ++i) wp[i] -= cj * vj[i];
#endif
                }
                if (compute_norm) {
                    p_buf[blk] = block_norm_sq(wp, len);
                }
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("krylov_detail::fused_multi_axpy_sub_norm failed");
    if (!compute_norm) return 0.0;
    const double d = pairwise_reduce_strided(p_buf, num_blocks, 1);
    if (!std::isfinite(d)) return std::numeric_limits<double>::quiet_NaN();
    return std::sqrt(std::max(0.0, d));
}

// Single-pass L1-tiled fused dst (+)= sum_j coeffs[j] * vecs[j].
inline void fused_multi_axpy_add(
    int dof_n,
    double* dst,
    const double* const* vecs,
    const double* coeffs,
    int num_vecs,
    bool zero_dst
) {
    const int64_t n = dof_n;
    if (n <= 0) return;
    const int64_t num_blocks = (n + kDetBlock - 1) / kDetBlock;
    std::atomic<bool> failed{false};

    #pragma omp parallel if (n > kOmpDofThreshold)
    {
        try {
            #pragma omp for schedule(static)
            for (int64_t blk = 0; blk < num_blocks; ++blk) {
                const int64_t start = blk * kDetBlock;
                const int64_t len = std::min(n - start, kDetBlock);
                double* dp = dst + start;
                if (zero_dst) {
                    std::fill_n(dp, static_cast<size_t>(len), 0.0);
                }
                int j = 0;
                for (; j + 4 <= num_vecs; j += 4) {
                    const double c0 = coeffs[j + 0], c1 = coeffs[j + 1], c2 = coeffs[j + 2], c3 = coeffs[j + 3];
                    const double* v0 = vecs[j + 0] + start;
                    const double* v1 = vecs[j + 1] + start;
                    const double* v2 = vecs[j + 2] + start;
                    const double* v3 = vecs[j + 3] + start;
#if CFD_KRYLOV_AVX2
                    const __m256d vc0 = _mm256_set1_pd(c0);
                    const __m256d vc1 = _mm256_set1_pd(c1);
                    const __m256d vc2 = _mm256_set1_pd(c2);
                    const __m256d vc3 = _mm256_set1_pd(c3);
                    int64_t i = 0;
                    for (; i + 4 <= len; i += 4) {
                        __m256d dv = _mm256_loadu_pd(dp + i);
                        dv = _mm256_add_pd(dv, _mm256_mul_pd(vc0, _mm256_loadu_pd(v0 + i)));
                        dv = _mm256_add_pd(dv, _mm256_mul_pd(vc1, _mm256_loadu_pd(v1 + i)));
                        dv = _mm256_add_pd(dv, _mm256_mul_pd(vc2, _mm256_loadu_pd(v2 + i)));
                        dv = _mm256_add_pd(dv, _mm256_mul_pd(vc3, _mm256_loadu_pd(v3 + i)));
                        _mm256_storeu_pd(dp + i, dv);
                    }
                    for (; i < len; ++i) dp[i] += (c0 * v0[i] + c1 * v1[i] + c2 * v2[i] + c3 * v3[i]);
#else
                    for (int64_t i = 0; i < len; ++i) dp[i] += (c0 * v0[i] + c1 * v1[i] + c2 * v2[i] + c3 * v3[i]);
#endif
                }
                for (; j < num_vecs; ++j) {
                    const double cj = coeffs[j];
                    const double* vj = vecs[j] + start;
#if CFD_KRYLOV_AVX2
                    const __m256d vc = _mm256_set1_pd(cj);
                    int64_t i = 0;
                    for (; i + 4 <= len; i += 4) {
                        const __m256d dv = _mm256_loadu_pd(dp + i);
                        _mm256_storeu_pd(dp + i, _mm256_add_pd(dv, _mm256_mul_pd(vc, _mm256_loadu_pd(vj + i))));
                    }
                    for (; i < len; ++i) dp[i] += cj * vj[i];
#else
                    for (int64_t i = 0; i < len; ++i) dp[i] += cj * vj[i];
#endif
                }
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("krylov_detail::fused_multi_axpy_add failed");
}

// Also fuse simultaneous x += a * u, r -= a * c (GCRO-DR / FGMRES-DR projection onto C_k^perp).
inline void fused_project_pair_sub(
    int dof_n,
    double* x,
    double* r,
    const double* const* u_vecs,
    const double* const* c_vecs,
    const double* alphas,
    int k_cur
) {
    if (dof_n <= 0 || k_cur <= 0) return;
    const int64_t n = dof_n;
    const int64_t num_blocks = (n + kDetBlock - 1) / kDetBlock;
    std::atomic<bool> failed{false};

    #pragma omp parallel if (n > kOmpDofThreshold)
    {
        try {
            #pragma omp for schedule(static)
            for (int64_t blk = 0; blk < num_blocks; ++blk) {
                const int64_t start = blk * kDetBlock;
                const int64_t len = std::min(n - start, kDetBlock);
                double* xp = x + start;
                double* rp = r + start;
                for (int q = 0; q < k_cur; ++q) {
                    const double aq = alphas[q];
                    const double* uq = u_vecs[q] + start;
                    const double* cq = c_vecs[q] + start;
#if CFD_KRYLOV_AVX2
                    const __m256d va = _mm256_set1_pd(aq);
                    int64_t i = 0;
                    for (; i + 4 <= len; i += 4) {
                        _mm256_storeu_pd(xp + i, _mm256_add_pd(_mm256_loadu_pd(xp + i), _mm256_mul_pd(va, _mm256_loadu_pd(uq + i))));
                        _mm256_storeu_pd(rp + i, _mm256_sub_pd(_mm256_loadu_pd(rp + i), _mm256_mul_pd(va, _mm256_loadu_pd(cq + i))));
                    }
                    for (; i < len; ++i) {
                        xp[i] += aq * uq[i];
                        rp[i] -= aq * cq[i];
                    }
#else
                    for (int64_t i = 0; i < len; ++i) {
                        xp[i] += aq * uq[i];
                        rp[i] -= aq * cq[i];
                    }
#endif
                }
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("krylov_detail::fused_project_pair_sub failed");
}

// Persistent zero-allocation workspace (re-entrancy safe via in_use flag).
struct KrylovWorkspace {
    bool in_use = false;
    std::vector<double> ax, r, w;
    std::vector<std::vector<double>> V, Z;
    std::vector<std::vector<double>> U_tmp, C_tmp, U_fg, C_fg;
    std::vector<double> H, H_raw, B;
    std::vector<double> g, cs, sn, y;
    std::vector<double> ht, g_mat, v_mat, p_vecs_flat;
    std::vector<double> dots, dh, coeffs, c_coeffs;
    std::vector<const double*> ptrs_a, ptrs_b;
    std::vector<double> partials, block_partials;
    std::vector<int> order;

    void ensure_vec_list(std::vector<std::vector<double>>& list, size_t count, size_t dof_n) {
        if (list.size() < count) list.resize(count);
        for (size_t i = 0; i < count; ++i) {
            if (list[i].size() != dof_n) list[i].resize(dof_n);
        }
    }

    void ensure_krylov(size_t dof_n, int m_cap, int k_cap) {
        if (ax.size() != dof_n) ax.resize(dof_n);
        if (r.size() != dof_n) r.resize(dof_n);
        if (w.size() != dof_n) w.resize(dof_n);
        ensure_vec_list(V, static_cast<size_t>(m_cap + 1), dof_n);
        ensure_vec_list(Z, static_cast<size_t>(m_cap), dof_n);
        if (k_cap > 0) {
            ensure_vec_list(U_tmp, static_cast<size_t>(k_cap), dof_n);
            ensure_vec_list(C_tmp, static_cast<size_t>(k_cap), dof_n);
        }
        const size_t hm = static_cast<size_t>(m_cap + 1) * static_cast<size_t>(m_cap);
        if (H.size() < hm) H.resize(hm);
        if (H_raw.size() < hm) H_raw.resize(hm);
        const size_t bm = static_cast<size_t>(std::max(k_cap, 1)) * static_cast<size_t>(m_cap);
        if (B.size() < bm) B.resize(bm);
        if (g.size() < static_cast<size_t>(m_cap + 1)) g.resize(static_cast<size_t>(m_cap + 1));
        if (cs.size() < static_cast<size_t>(m_cap)) cs.resize(static_cast<size_t>(m_cap));
        if (sn.size() < static_cast<size_t>(m_cap)) sn.resize(static_cast<size_t>(m_cap));
        if (y.size() < static_cast<size_t>(m_cap)) y.resize(static_cast<size_t>(m_cap));
        const int p_cap = k_cap + m_cap;
        const size_t htsz = static_cast<size_t>(p_cap + 1) * static_cast<size_t>(std::max(p_cap, 1));
        const size_t gsz = static_cast<size_t>(std::max(p_cap, 1)) * static_cast<size_t>(std::max(p_cap, 1));
        if (ht.size() < htsz) ht.resize(htsz);
        if (g_mat.size() < gsz) g_mat.resize(gsz);
        if (v_mat.size() < gsz) v_mat.resize(gsz);
        if (p_vecs_flat.size() < static_cast<size_t>(std::max(k_cap, 1)) * static_cast<size_t>(std::max(p_cap, 1))) {
            p_vecs_flat.resize(static_cast<size_t>(std::max(k_cap, 1)) * static_cast<size_t>(std::max(p_cap, 1)));
        }
        const size_t p_sz = static_cast<size_t>(p_cap + 2);
        if (dots.size() < p_sz) dots.resize(p_sz);
        if (dh.size() < p_sz) dh.resize(p_sz);
        if (coeffs.size() < p_sz) coeffs.resize(p_sz);
        if (c_coeffs.size() < p_sz) c_coeffs.resize(p_sz);
        if (ptrs_a.size() < p_sz) ptrs_a.resize(p_sz);
        if (ptrs_b.size() < p_sz) ptrs_b.resize(p_sz);
        if (order.size() < p_sz) order.resize(p_sz);
    }

    size_t retained_bytes() const noexcept {
        size_t total = (ax.capacity() + r.capacity() + w.capacity() + block_partials.capacity() + partials.capacity()) * sizeof(double);
        auto add_vv = [&](const std::vector<std::vector<double>>& vv) {
            for (const auto& v : vv) total += v.capacity() * sizeof(double);
        };
        add_vv(V); add_vv(Z); add_vv(U_tmp); add_vv(C_tmp); add_vv(U_fg); add_vv(C_fg);
        return total;
    }

    void maybe_trim() {
        if (retained_bytes() <= kMaxRetainedWorkspaceBytes) return;
        std::vector<std::vector<double>>().swap(V);
        std::vector<std::vector<double>>().swap(Z);
        std::vector<std::vector<double>>().swap(U_tmp);
        std::vector<std::vector<double>>().swap(C_tmp);
        std::vector<std::vector<double>>().swap(U_fg);
        std::vector<std::vector<double>>().swap(C_fg);
        std::vector<double>().swap(ax);
        std::vector<double>().swap(r);
        std::vector<double>().swap(w);
        std::vector<double>().swap(block_partials);
        std::vector<double>().swap(partials);
    }
};

struct WorkspaceHandle {
    KrylovWorkspace* ptr = nullptr;
    bool is_tls = false;
    KrylovWorkspace local;

    WorkspaceHandle() {
        static thread_local KrylovWorkspace tls_ws;
        if (!tls_ws.in_use) {
            tls_ws.in_use = true;
            ptr = &tls_ws;
            is_tls = true;
        } else {
            ptr = &local;
            is_tls = false;
        }
    }

    ~WorkspaceHandle() {
        if (is_tls && ptr) {
            ptr->maybe_trim();
            ptr->in_use = false;
        }
    }

    KrylovWorkspace& operator*() noexcept { return *ptr; }
    KrylovWorkspace* operator->() noexcept { return ptr; }
};

// Zero-alloc symmetric Jacobi eigensolver returning k smallest eigenvectors in row-major p_vecs_flat[k * p].
inline int smallest_symmetric_eigenvectors_flat(
    int p,
    double* g_mat,
    double* v_mat,
    int k_want,
    std::vector<int>& order,
    double* p_vecs_flat
) noexcept {
    std::fill_n(v_mat, static_cast<size_t>(p) * p, 0.0);
    double max_diag = 0.0;
    for (int i = 0; i < p; ++i) {
        v_mat[static_cast<size_t>(i) * p + i] = 1.0;
        max_diag = std::max(max_diag, std::abs(g_mat[static_cast<size_t>(i) * p + i]));
    }
    const double eps_skip = 1e-15 * std::max(max_diag, 1.0);
    const double eps_stop = 1e-13 * std::max(max_diag, 1.0);

    for (int sweep = 0; sweep < 20; ++sweep) {
        double off_max = 0.0;
        for (int r = 0; r < p; ++r) {
            const size_t rp = static_cast<size_t>(r) * p;
            for (int c = r + 1; c < p; ++c) {
                const double grc = g_mat[rp + c];
                const double abs_grc = std::abs(grc);
                if (abs_grc > off_max) off_max = abs_grc;
                if (abs_grc <= eps_skip) continue;
                const size_t cp = static_cast<size_t>(c) * p;
                const double grr = g_mat[rp + r];
                const double gcc = g_mat[cp + c];
                const double tau = (gcc - grr) / (2.0 * grc);
                const double t = (tau >= 0.0)
                    ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                    : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                const double cs = 1.0 / std::sqrt(1.0 + t * t);
                const double sn = t * cs;

                g_mat[rp + r] = grr - t * grc;
                g_mat[cp + c] = gcc + t * grc;
                g_mat[rp + c] = 0.0;
                g_mat[cp + r] = 0.0;
                for (int q = 0; q < p; ++q) {
                    if (q == r || q == c) continue;
                    const size_t qp = static_cast<size_t>(q) * p;
                    const double gqr = g_mat[qp + r];
                    const double gqc = g_mat[qp + c];
                    const double nr = cs * gqr - sn * gqc;
                    const double nc = sn * gqr + cs * gqc;
                    g_mat[qp + r] = nr;
                    g_mat[rp + q] = nr;
                    g_mat[qp + c] = nc;
                    g_mat[cp + q] = nc;
                }
                for (int q = 0; q < p; ++q) {
                    const size_t qp = static_cast<size_t>(q) * p;
                    const double vqr = v_mat[qp + r];
                    const double vqc = v_mat[qp + c];
                    v_mat[qp + r] = cs * vqr - sn * vqc;
                    v_mat[qp + c] = sn * vqr + cs * vqc;
                }
            }
        }
        if (off_max <= eps_stop) break;
    }

    for (int i = 0; i < p; ++i) order[static_cast<size_t>(i)] = i;
    std::sort(order.begin(), order.begin() + p, [&](int a, int b) {
        return g_mat[static_cast<size_t>(a) * p + a] < g_mat[static_cast<size_t>(b) * p + b];
    });
    const int k = std::min(k_want, p);
    for (int col = 0; col < k; ++col) {
        const int src = order[static_cast<size_t>(col)];
        double* dst = p_vecs_flat + static_cast<size_t>(col) * p;
        for (int row = 0; row < p; ++row) {
            dst[row] = v_mat[static_cast<size_t>(row) * p + src];
        }
    }
    return k;
}

} // namespace krylov_detail

// Symmetric Jacobi eigensolver for small matrices G (p <= 40) to extract k smallest modes in GCRO-DR.
inline void smallest_symmetric_eigenvectors(
    int p,
    std::vector<double> g_mat,
    int k_want,
    std::vector<std::vector<double>>& vecs_out
) {
    if (p <= 0 || k_want <= 0) {
        vecs_out.clear();
        return;
    }
    const int k = std::min(k_want, p);
    std::vector<double> v_mat(static_cast<size_t>(p) * p, 0.0);
    std::vector<int> order(static_cast<size_t>(p), 0);
    std::vector<double> flat(static_cast<size_t>(k) * p, 0.0);
    const int k_got = krylov_detail::smallest_symmetric_eigenvectors_flat(
        p, g_mat.data(), v_mat.data(), k, order, flat.data()
    );
    vecs_out.assign(static_cast<size_t>(k_got), std::vector<double>(static_cast<size_t>(p), 0.0));
    for (int col = 0; col < k_got; ++col) {
        std::copy_n(flat.data() + static_cast<size_t>(col) * p, p, vecs_out[static_cast<size_t>(col)].data());
    }
}

namespace krylov_detail {

// Clean zero-alloc recycled-subspace builder (C_k orthonormal, A * U_k = C_k, zero extra matvecs).
inline int build_recycled_subspace_zero_alloc(
    int dof_n,
    int k_cur,
    int j_done,
    int k_recycle,
    int m_stride,
    const std::vector<std::vector<double>>& U_cur,
    const std::vector<std::vector<double>>& C_cur,
    const std::vector<std::vector<double>>& V,
    const std::vector<std::vector<double>>& Z,
    const double* B_mat,
    const double* H_raw,
    KrylovWorkspace& ws,
    std::vector<std::vector<double>>& next_U,
    std::vector<std::vector<double>>& next_C
) {
    const int p = k_cur + j_done;
    if (p <= 0 || k_recycle <= 0) return 0;
    const int rows_ht = k_cur + j_done + 1;
    double* ht = ws.ht.data();
    double* g_mat = ws.g_mat.data();
    std::fill_n(ht, static_cast<size_t>(rows_ht) * p, 0.0);

    for (int q = 0; q < k_cur; ++q) {
        ht[static_cast<size_t>(q) * p + q] = 1.0;
        for (int j = 0; j < j_done; ++j) {
            ht[static_cast<size_t>(q) * p + (k_cur + j)] = B_mat[static_cast<size_t>(q) * m_stride + j];
        }
    }
    for (int l = 0; l <= j_done; ++l) {
        for (int j = 0; j < j_done; ++j) {
            ht[static_cast<size_t>(k_cur + l) * p + (k_cur + j)] = H_raw[static_cast<size_t>(l) * m_stride + j];
        }
    }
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

    const int k_got = smallest_symmetric_eigenvectors_flat(
        p, g_mat, ws.v_mat.data(), std::min(k_recycle, 32), ws.order, ws.p_vecs_flat.data()
    );
    ws.ensure_vec_list(next_U, static_cast<size_t>(k_got), static_cast<size_t>(dof_n));
    ws.ensure_vec_list(next_C, static_cast<size_t>(k_got), static_cast<size_t>(dof_n));

    const int n_u_basis = k_cur + j_done;
    const int n_c_basis = k_cur + j_done + 1;
    const double** u_ptrs = ws.ptrs_a.data();
    const double** c_ptrs = ws.ptrs_b.data();
    for (int q = 0; q < k_cur; ++q) {
        u_ptrs[q] = U_cur[static_cast<size_t>(q)].data();
        c_ptrs[q] = C_cur[static_cast<size_t>(q)].data();
    }
    for (int j = 0; j < j_done; ++j) {
        u_ptrs[k_cur + j] = Z[static_cast<size_t>(j)].data();
        c_ptrs[k_cur + j] = V[static_cast<size_t>(j)].data();
    }
    c_ptrs[k_cur + j_done] = V[static_cast<size_t>(j_done)].data();

    // Scratch arrays on stack for accepted U/C pointers (k_got <= 32).
    const double* p_flat = ws.p_vecs_flat.data();
    // Precompute C coefficient matrix c_mat[idx * n_c_basis + row] = (H_tilde * p_idx)[row]
    double c_mat_stack[32 * 64]{};
    const bool use_stack_cmat = (k_got <= 32 && n_c_basis <= 64);
    std::vector<double> c_mat_heap;
    double* c_mat = c_mat_stack;
    if (!use_stack_cmat) {
        c_mat_heap.resize(static_cast<size_t>(k_got) * static_cast<size_t>(n_c_basis));
        c_mat = c_mat_heap.data();
    }
    for (int idx = 0; idx < k_got; ++idx) {
        const double* pvec = p_flat + static_cast<size_t>(idx) * p;
        double* crow = c_mat + static_cast<size_t>(idx) * n_c_basis;
        for (int row = 0; row < n_c_basis; ++row) {
            double csum = 0.0;
            const double* hrow = ht + static_cast<size_t>(row) * p;
            for (int col = 0; col < p; ++col) csum += hrow[col] * pvec[col];
            crow[row] = csum;
        }
    }

    // Single L1-tiled pass reading [U_cur, Z] and [C_cur, V] once for all k_got output vectors.
    double* u_outs[32]{};
    double* c_outs[32]{};
    for (int idx = 0; idx < k_got; ++idx) {
        u_outs[idx] = next_U[static_cast<size_t>(idx)].data();
        c_outs[idx] = next_C[static_cast<size_t>(idx)].data();
    }
    const int64_t n64 = dof_n;
    const int64_t num_blocks = (n64 + kDetBlock - 1) / kDetBlock;
    std::atomic<bool> failed_t{false};
    #pragma omp parallel if (n64 >= 4096)
    {
        try {
            #pragma omp for schedule(static)
            for (int64_t blk = 0; blk < num_blocks; ++blk) {
                const int64_t start = blk * kDetBlock;
                const int64_t len = std::min(n64 - start, kDetBlock);
                for (int idx = 0; idx < k_got; ++idx) {
                    std::fill_n(u_outs[idx] + start, static_cast<size_t>(len), 0.0);
                    std::fill_n(c_outs[idx] + start, static_cast<size_t>(len), 0.0);
                }
                for (int q = 0; q < n_u_basis; ++q) {
                    const double* src = u_ptrs[q] + start;
                    for (int idx = 0; idx < k_got; ++idx) {
                        const double cf = p_flat[static_cast<size_t>(idx) * p + q];
                        if (cf == 0.0) continue;
                        double* dst = u_outs[idx] + start;
#if CFD_KRYLOV_AVX2
                        const __m256d vc = _mm256_set1_pd(cf);
                        int64_t i = 0;
                        for (; i + 4 <= len; i += 4) {
                            _mm256_storeu_pd(dst + i, _mm256_add_pd(_mm256_loadu_pd(dst + i), _mm256_mul_pd(vc, _mm256_loadu_pd(src + i))));
                        }
                        for (; i < len; ++i) dst[i] += cf * src[i];
#else
                        for (int64_t i = 0; i < len; ++i) dst[i] += cf * src[i];
#endif
                    }
                }
                for (int q = 0; q < n_c_basis; ++q) {
                    const double* src = c_ptrs[q] + start;
                    for (int idx = 0; idx < k_got; ++idx) {
                        const double cf = c_mat[static_cast<size_t>(idx) * n_c_basis + q];
                        if (cf == 0.0) continue;
                        double* dst = c_outs[idx] + start;
#if CFD_KRYLOV_AVX2
                        const __m256d vc = _mm256_set1_pd(cf);
                        int64_t i = 0;
                        for (; i + 4 <= len; i += 4) {
                            _mm256_storeu_pd(dst + i, _mm256_add_pd(_mm256_loadu_pd(dst + i), _mm256_mul_pd(vc, _mm256_loadu_pd(src + i))));
                        }
                        for (; i < len; ++i) dst[i] += cf * src[i];
#else
                        for (int64_t i = 0; i < len; ++i) dst[i] += cf * src[i];
#endif
                    }
                }
            }
        } catch (...) {
            failed_t.store(true, std::memory_order_relaxed);
        }
    }
    if (failed_t.load()) throw std::runtime_error("build_recycled_subspace_zero_alloc failed");

    const double* out_u_ptrs[32]{};
    const double* out_c_ptrs[32]{};
    int n_out = 0;
    for (int idx = 0; idx < k_got; ++idx) {
        if (n_out != idx) {
            next_U[static_cast<size_t>(n_out)].swap(next_U[static_cast<size_t>(idx)]);
            next_C[static_cast<size_t>(n_out)].swap(next_C[static_cast<size_t>(idx)]);
        }
        double* u_dst = next_U[static_cast<size_t>(n_out)].data();
        double* c_dst = next_C[static_cast<size_t>(n_out)].data();

        double cn = 0.0;
        if (n_out > 0) {
            double c_before_sq = 0.0;
            fused_multi_dot_and_norm_sq(dof_n, c_dst, out_c_ptrs, n_out, ws.dots.data(), &c_before_sq, ws.block_partials);
            const double c_before = std::sqrt(std::max(0.0, c_before_sq));
            cn = fused_multi_axpy_sub_norm(dof_n, c_dst, out_c_ptrs, ws.dots.data(), n_out, true, ws.partials);
            fused_multi_axpy_sub_norm(dof_n, u_dst, out_u_ptrs, ws.dots.data(), n_out, false, ws.partials);
            if (cn < 0.7 * c_before) {
                fused_multi_dot_and_norm_sq(dof_n, c_dst, out_c_ptrs, n_out, ws.dh.data(), nullptr, ws.block_partials);
                cn = fused_multi_axpy_sub_norm(dof_n, c_dst, out_c_ptrs, ws.dh.data(), n_out, true, ws.partials);
                fused_multi_axpy_sub_norm(dof_n, u_dst, out_u_ptrs, ws.dh.data(), n_out, false, ws.partials);
            }
        } else {
            cn = det_norm(dof_n, c_dst, ws.partials);
        }
        if (std::isfinite(cn) && cn > 1e-12) {
            const double inv_cn = 1.0 / cn;
            scale_inplace(dof_n, c_dst, inv_cn);
            scale_inplace(dof_n, u_dst, inv_cn);
            out_u_ptrs[n_out] = u_dst;
            out_c_ptrs[n_out] = c_dst;
            ++n_out;
        }
    }
    return n_out;
}

} // namespace krylov_detail

// Zero-allocation Flexible GMRES with fused CGS2 (DGKS-guarded) and in-call
// deflated restarting FGMRES-DR(m, k) (Parks et al. 2006) using identical memory budget.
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
    if (dof_n <= 0 || max_iters <= 0) return rep;
    restart = std::max(1, restart);

    krylov_detail::WorkspaceHandle ws_h;
    krylov_detail::KrylovWorkspace& ws = *ws_h;
    const int k_def_cap = (restart >= 8) ? std::min(8, restart / 3) : 0;
    ws.ensure_krylov(static_cast<size_t>(dof_n), restart, k_def_cap);

    matvec(x, ws.ax);
    const double b_norm = std::max(krylov_detail::det_norm(dof_n, b.data(), ws.partials), 1e-30);
    double rnorm = krylov_detail::det_sub_and_norm(dof_n, b.data(), ws.ax.data(), ws.r.data(), ws.partials);
    rep.initial_res = rnorm;
    rep.final_res = rnorm;
    if (!std::isfinite(rnorm) || !std::isfinite(b_norm)) return rep;
    const double target = std::max(tol * b_norm, 1e-14);
    if (rnorm <= target) {
        rep.converged = true;
        return rep;
    }

    int total_its = 0;
    int k_cur = 0;
    // Active recycled buffers alternate with scratch U/C buffers inside persistent workspace.
    if (k_def_cap > 0) {
        ws.ensure_vec_list(ws.U_fg, static_cast<size_t>(k_def_cap), static_cast<size_t>(dof_n));
        ws.ensure_vec_list(ws.C_fg, static_cast<size_t>(k_def_cap), static_cast<size_t>(dof_n));
    }
    std::vector<std::vector<double>>* u_cur_p = &ws.U_fg;
    std::vector<std::vector<double>>* c_cur_p = &ws.C_fg;
    std::vector<std::vector<double>>* u_nxt_p = &ws.U_tmp;
    std::vector<std::vector<double>>* c_nxt_p = &ws.C_tmp;

    while (total_its < max_iters) {
        if (k_cur > 0) {
            for (int q = 0; q < k_cur; ++q) {
                ws.ptrs_a[static_cast<size_t>(q)] = (*u_cur_p)[static_cast<size_t>(q)].data();
                ws.ptrs_b[static_cast<size_t>(q)] = (*c_cur_p)[static_cast<size_t>(q)].data();
            }
            krylov_detail::fused_multi_dot_and_norm_sq(
                dof_n, ws.r.data(), ws.ptrs_b.data(), k_cur, ws.dots.data(), nullptr, ws.block_partials
            );
            krylov_detail::fused_project_pair_sub(
                dof_n, x.data(), ws.r.data(), ws.ptrs_a.data(), ws.ptrs_b.data(), ws.dots.data(), k_cur
            );
            rnorm = krylov_detail::det_norm(dof_n, ws.r.data(), ws.partials);
            rep.final_res = rnorm;
            if (!std::isfinite(rnorm)) break;
            if (rnorm <= target) {
                rep.converged = true;
                break;
            }
        }

        const int m_budget = (k_cur > 0) ? std::max(1, restart - k_cur) : restart;
        const int m = std::min(m_budget, max_iters - total_its);
        std::fill_n(ws.H.data(), static_cast<size_t>(m + 1) * m, 0.0);
        std::fill_n(ws.H_raw.data(), static_cast<size_t>(m + 1) * m, 0.0);
        if (k_cur > 0) {
            std::fill_n(ws.B.data(), static_cast<size_t>(k_cur) * m, 0.0);
        }
        std::fill_n(ws.g.data(), static_cast<size_t>(m + 1), 0.0);

        krylov_detail::scale_copy(dof_n, ws.r.data(), 1.0 / rnorm, ws.V[0].data());
        ws.g[0] = rnorm;

        // Pre-populate orthogonalization pointer array with C_k followed by V_0..V_k.
        for (int q = 0; q < k_cur; ++q) {
            ws.ptrs_a[static_cast<size_t>(q)] = (*c_cur_p)[static_cast<size_t>(q)].data();
        }

        int k_done = 0;
        for (int k = 0; k < m; ++k) {
            precond(ws.V[static_cast<size_t>(k)], ws.Z[static_cast<size_t>(k)]);
            matvec(ws.Z[static_cast<size_t>(k)], ws.w);

            ws.ptrs_a[static_cast<size_t>(k_cur + k)] = ws.V[static_cast<size_t>(k)].data();
            const int n_orth = k_cur + k + 1;

            double w_before_sq = 0.0;
            krylov_detail::fused_multi_dot_and_norm_sq(
                dof_n, ws.w.data(), ws.ptrs_a.data(), n_orth, ws.dots.data(), &w_before_sq, ws.block_partials
            );
            const double w_before = std::sqrt(std::max(0.0, w_before_sq));
            double h_next = krylov_detail::fused_multi_axpy_sub_norm(
                dof_n, ws.w.data(), ws.ptrs_a.data(), ws.dots.data(), n_orth, true, ws.partials
            );
            // DGKS / CGS2 second pass ("twice is enough" for full machine-precision orthogonality)
            if (h_next < 0.7 * w_before) {
                krylov_detail::fused_multi_dot_and_norm_sq(
                    dof_n, ws.w.data(), ws.ptrs_a.data(), n_orth, ws.dh.data(), nullptr, ws.block_partials
                );
                h_next = krylov_detail::fused_multi_axpy_sub_norm(
                    dof_n, ws.w.data(), ws.ptrs_a.data(), ws.dh.data(), n_orth, true, ws.partials
                );
                for (int t = 0; t < n_orth; ++t) ws.dots[static_cast<size_t>(t)] += ws.dh[static_cast<size_t>(t)];
            }
            for (int q = 0; q < k_cur; ++q) {
                ws.B[static_cast<size_t>(q) * m + k] = ws.dots[static_cast<size_t>(q)];
            }
            for (int j = 0; j <= k; ++j) {
                const double hjk = ws.dots[static_cast<size_t>(k_cur + j)];
                ws.H[static_cast<size_t>(j) * m + k] = hjk;
                ws.H_raw[static_cast<size_t>(j) * m + k] = hjk;
            }
            ws.H[static_cast<size_t>(k + 1) * m + k] = h_next;
            ws.H_raw[static_cast<size_t>(k + 1) * m + k] = h_next;
            if (h_next > 1e-300) {
                krylov_detail::scale_copy(dof_n, ws.w.data(), 1.0 / h_next, ws.V[static_cast<size_t>(k + 1)].data());
            }

            for (int j = 0; j < k; ++j) {
                const double hj_k = ws.H[static_cast<size_t>(j) * m + k];
                const double hj1_k = ws.H[static_cast<size_t>(j + 1) * m + k];
                const double cj = ws.cs[static_cast<size_t>(j)];
                const double sj = ws.sn[static_cast<size_t>(j)];
                ws.H[static_cast<size_t>(j) * m + k] = cj * hj_k + sj * hj1_k;
                ws.H[static_cast<size_t>(j + 1) * m + k] = -sj * hj_k + cj * hj1_k;
            }
            const double hk = ws.H[static_cast<size_t>(k) * m + k];
            const double hk1 = ws.H[static_cast<size_t>(k + 1) * m + k];
            const double denom = std::hypot(hk, hk1);
            if (denom < 1e-300) break;
            const double ck = hk / denom;
            const double sk = hk1 / denom;
            ws.cs[static_cast<size_t>(k)] = ck;
            ws.sn[static_cast<size_t>(k)] = sk;
            ws.H[static_cast<size_t>(k) * m + k] = denom;
            ws.H[static_cast<size_t>(k + 1) * m + k] = 0.0;
            ws.g[static_cast<size_t>(k + 1)] = -sk * ws.g[static_cast<size_t>(k)];
            ws.g[static_cast<size_t>(k)] = ck * ws.g[static_cast<size_t>(k)];

            k_done = k + 1;
            ++total_its;
            if (std::abs(ws.g[static_cast<size_t>(k + 1)]) <= target) break;
        }

        if (k_done == 0) break;
        for (int i = k_done - 1; i >= 0; --i) {
            double s = ws.g[static_cast<size_t>(i)];
            for (int j = i + 1; j < k_done; ++j) {
                s -= ws.H[static_cast<size_t>(i) * m + j] * ws.y[static_cast<size_t>(j)];
            }
            const double dii = ws.H[static_cast<size_t>(i) * m + i];
            ws.y[static_cast<size_t>(i)] = (std::abs(dii) > 1e-30) ? (s / dii) : 0.0;
        }
        if (k_cur > 0) {
            for (int q = 0; q < k_cur; ++q) {
                double uq = 0.0;
                for (int j = 0; j < k_done; ++j) {
                    uq -= ws.B[static_cast<size_t>(q) * m + j] * ws.y[static_cast<size_t>(j)];
                }
                ws.coeffs[static_cast<size_t>(q)] = uq;
                ws.ptrs_b[static_cast<size_t>(q)] = (*u_cur_p)[static_cast<size_t>(q)].data();
            }
            krylov_detail::fused_multi_axpy_add(dof_n, x.data(), ws.ptrs_b.data(), ws.coeffs.data(), k_cur, false);
        }
        for (int j = 0; j < k_done; ++j) {
            ws.ptrs_b[static_cast<size_t>(j)] = ws.Z[static_cast<size_t>(j)].data();
        }
        krylov_detail::fused_multi_axpy_add(dof_n, x.data(), ws.ptrs_b.data(), ws.y.data(), k_done, false);

        matvec(x, ws.ax);
        const double new_rnorm = krylov_detail::det_sub_and_norm(dof_n, b.data(), ws.ax.data(), ws.r.data(), ws.partials);
        rep.iterations = total_its;
        rep.final_res = new_rnorm;
        if (!std::isfinite(new_rnorm)) break;
        if (new_rnorm <= target) {
            rep.converged = true;
            break;
        }
        if (new_rnorm >= 0.99999 * rnorm && k_done < m) break;
        rnorm = new_rnorm;

        // If restarting and budget allows, deflate k_def_cap smallest modes with zero extra matvecs.
        if (k_def_cap > 0 && total_its < max_iters && (k_cur + k_done) > k_def_cap) {
            const int k_new = krylov_detail::build_recycled_subspace_zero_alloc(
                dof_n, k_cur, k_done, k_def_cap, m,
                *u_cur_p, *c_cur_p, ws.V, ws.Z,
                ws.B.data(), ws.H_raw.data(), ws,
                *u_nxt_p, *c_nxt_p
            );
            std::swap(u_cur_p, u_nxt_p);
            std::swap(c_cur_p, c_nxt_p);
            k_cur = k_new;
        }
    }
    return rep;
}

// Parks et al. (2006) Flexible GCRO-DR with zero-allocation persistent workspace,
// fused CGS2 (DGKS-guarded), and recycled Krylov subspace across outer/time steps.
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
    if (dof_n <= 0 || max_iters <= 0) return rep;
    k_recycle = std::clamp(k_recycle, 1, 16);
    m_cycle = std::max(1, m_cycle);

    krylov_detail::WorkspaceHandle ws_h;
    krylov_detail::KrylovWorkspace& ws = *ws_h;
    ws.ensure_krylov(static_cast<size_t>(dof_n), m_cycle, k_recycle);

    matvec(x, ws.ax);
    const double b_norm = std::max(krylov_detail::det_norm(dof_n, b.data(), ws.partials), 1e-30);
    double rnorm = krylov_detail::det_sub_and_norm(dof_n, b.data(), ws.ax.data(), ws.r.data(), ws.partials);
    rep.initial_res = rnorm;
    rep.final_res = rnorm;
    if (!std::isfinite(rnorm) || !std::isfinite(b_norm)) return rep;
    const double target = std::max(tol * b_norm, 1e-14);
    if (rnorm <= target) {
        rep.converged = true;
        return rep;
    }

    int total_its = 0;
    // Re-align recycled U, C with potentially updated nonlinear operator A: C_j = A * U_j,
    // orthonormalized with DGKS-guarded fused CGS2.
    if (!state.U.empty() && static_cast<int>(state.U[0].size()) == dof_n) {
        const size_t n_old = std::min(state.U.size(), static_cast<size_t>(k_recycle));
        ws.ensure_vec_list(ws.U_tmp, n_old, static_cast<size_t>(dof_n));
        ws.ensure_vec_list(ws.C_tmp, n_old, static_cast<size_t>(dof_n));
        const double* new_u_ptrs[16]{};
        const double* new_c_ptrs[16]{};
        int n_new = 0;
        for (size_t idx = 0; idx < n_old; ++idx) {
            const double un = krylov_detail::det_norm(dof_n, state.U[idx].data(), ws.partials);
            if (!std::isfinite(un) || un <= 1e-30) continue;
            double* u_dst = ws.U_tmp[static_cast<size_t>(n_new)].data();
            double* c_dst = ws.C_tmp[static_cast<size_t>(n_new)].data();
            krylov_detail::scale_copy(dof_n, state.U[idx].data(), 1.0 / un, u_dst);
            matvec(ws.U_tmp[static_cast<size_t>(n_new)], ws.C_tmp[static_cast<size_t>(n_new)]);
            ++total_its;

            double cn = 0.0;
            if (n_new > 0) {
                double c_before_sq = 0.0;
                krylov_detail::fused_multi_dot_and_norm_sq(
                    dof_n, c_dst, new_c_ptrs, n_new, ws.dots.data(), &c_before_sq, ws.block_partials
                );
                const double c_before = std::sqrt(std::max(0.0, c_before_sq));
                cn = krylov_detail::fused_multi_axpy_sub_norm(
                    dof_n, c_dst, new_c_ptrs, ws.dots.data(), n_new, true, ws.partials
                );
                krylov_detail::fused_multi_axpy_sub_norm(
                    dof_n, u_dst, new_u_ptrs, ws.dots.data(), n_new, false, ws.partials
                );
                if (cn < 0.7 * c_before) {
                    krylov_detail::fused_multi_dot_and_norm_sq(
                        dof_n, c_dst, new_c_ptrs, n_new, ws.dh.data(), nullptr, ws.block_partials
                    );
                    cn = krylov_detail::fused_multi_axpy_sub_norm(
                        dof_n, c_dst, new_c_ptrs, ws.dh.data(), n_new, true, ws.partials
                    );
                    krylov_detail::fused_multi_axpy_sub_norm(
                        dof_n, u_dst, new_u_ptrs, ws.dh.data(), n_new, false, ws.partials
                    );
                }
            } else {
                cn = krylov_detail::det_norm(dof_n, c_dst, ws.partials);
            }
            if (std::isfinite(cn) && cn > 1e-12) {
                const double inv_cn = 1.0 / cn;
                krylov_detail::scale_inplace(dof_n, c_dst, inv_cn);
                krylov_detail::scale_inplace(dof_n, u_dst, inv_cn);
                new_u_ptrs[n_new] = u_dst;
                new_c_ptrs[n_new] = c_dst;
                ++n_new;
            }
        }
        state.U.resize(static_cast<size_t>(n_new));
        state.C.resize(static_cast<size_t>(n_new));
        for (int q = 0; q < n_new; ++q) {
            state.U[static_cast<size_t>(q)].swap(ws.U_tmp[static_cast<size_t>(q)]);
            state.C[static_cast<size_t>(q)].swap(ws.C_tmp[static_cast<size_t>(q)]);
        }
    } else {
        state.clear();
    }

    while (total_its < max_iters) {
        const int k_cur = static_cast<int>(state.C.size());
        if (k_cur > 0) {
            for (int q = 0; q < k_cur; ++q) {
                ws.ptrs_a[static_cast<size_t>(q)] = state.U[static_cast<size_t>(q)].data();
                ws.ptrs_b[static_cast<size_t>(q)] = state.C[static_cast<size_t>(q)].data();
            }
            krylov_detail::fused_multi_dot_and_norm_sq(
                dof_n, ws.r.data(), ws.ptrs_b.data(), k_cur, ws.dots.data(), nullptr, ws.block_partials
            );
            krylov_detail::fused_project_pair_sub(
                dof_n, x.data(), ws.r.data(), ws.ptrs_a.data(), ws.ptrs_b.data(), ws.dots.data(), k_cur
            );
            rnorm = krylov_detail::det_norm(dof_n, ws.r.data(), ws.partials);
            rep.final_res = rnorm;
            if (!std::isfinite(rnorm)) break;
            if (rnorm <= target) {
                rep.converged = true;
                break;
            }
        }

        const int m = std::min(m_cycle, max_iters - total_its);
        std::fill_n(ws.H.data(), static_cast<size_t>(m + 1) * m, 0.0);
        std::fill_n(ws.H_raw.data(), static_cast<size_t>(m + 1) * m, 0.0);
        if (k_cur > 0) {
            std::fill_n(ws.B.data(), static_cast<size_t>(k_cur) * m, 0.0);
        }
        std::fill_n(ws.g.data(), static_cast<size_t>(m + 1), 0.0);

        krylov_detail::scale_copy(dof_n, ws.r.data(), 1.0 / rnorm, ws.V[0].data());
        ws.g[0] = rnorm;

        for (int q = 0; q < k_cur; ++q) {
            ws.ptrs_a[static_cast<size_t>(q)] = state.C[static_cast<size_t>(q)].data();
        }

        int j_done = 0;
        for (int j = 0; j < m; ++j) {
            precond(ws.V[static_cast<size_t>(j)], ws.Z[static_cast<size_t>(j)]);
            matvec(ws.Z[static_cast<size_t>(j)], ws.w);

            ws.ptrs_a[static_cast<size_t>(k_cur + j)] = ws.V[static_cast<size_t>(j)].data();
            const int n_orth = k_cur + j + 1;

            double w_before_sq = 0.0;
            krylov_detail::fused_multi_dot_and_norm_sq(
                dof_n, ws.w.data(), ws.ptrs_a.data(), n_orth, ws.dots.data(), &w_before_sq, ws.block_partials
            );
            const double w_before = std::sqrt(std::max(0.0, w_before_sq));
            double h_next = krylov_detail::fused_multi_axpy_sub_norm(
                dof_n, ws.w.data(), ws.ptrs_a.data(), ws.dots.data(), n_orth, true, ws.partials
            );
            if (h_next < 0.7 * w_before) {
                krylov_detail::fused_multi_dot_and_norm_sq(
                    dof_n, ws.w.data(), ws.ptrs_a.data(), n_orth, ws.dh.data(), nullptr, ws.block_partials
                );
                h_next = krylov_detail::fused_multi_axpy_sub_norm(
                    dof_n, ws.w.data(), ws.ptrs_a.data(), ws.dh.data(), n_orth, true, ws.partials
                );
                for (int t = 0; t < n_orth; ++t) ws.dots[static_cast<size_t>(t)] += ws.dh[static_cast<size_t>(t)];
            }
            for (int q = 0; q < k_cur; ++q) {
                ws.B[static_cast<size_t>(q) * m + j] = ws.dots[static_cast<size_t>(q)];
            }
            for (int l = 0; l <= j; ++l) {
                const double hlj = ws.dots[static_cast<size_t>(k_cur + l)];
                ws.H[static_cast<size_t>(l) * m + j] = hlj;
                ws.H_raw[static_cast<size_t>(l) * m + j] = hlj;
            }
            ws.H[static_cast<size_t>(j + 1) * m + j] = h_next;
            ws.H_raw[static_cast<size_t>(j + 1) * m + j] = h_next;
            if (h_next > 1e-300) {
                krylov_detail::scale_copy(dof_n, ws.w.data(), 1.0 / h_next, ws.V[static_cast<size_t>(j + 1)].data());
            }

            for (int l = 0; l < j; ++l) {
                const double hl_j = ws.H[static_cast<size_t>(l) * m + j];
                const double hl1_j = ws.H[static_cast<size_t>(l + 1) * m + j];
                const double cl = ws.cs[static_cast<size_t>(l)];
                const double sl = ws.sn[static_cast<size_t>(l)];
                ws.H[static_cast<size_t>(l) * m + j] = cl * hl_j + sl * hl1_j;
                ws.H[static_cast<size_t>(l + 1) * m + j] = -sl * hl_j + cl * hl1_j;
            }
            const double hj = ws.H[static_cast<size_t>(j) * m + j];
            const double hj1 = ws.H[static_cast<size_t>(j + 1) * m + j];
            const double denom = std::hypot(hj, hj1);
            if (denom < 1e-300) break;
            const double cj = hj / denom;
            const double sj = hj1 / denom;
            ws.cs[static_cast<size_t>(j)] = cj;
            ws.sn[static_cast<size_t>(j)] = sj;
            ws.H[static_cast<size_t>(j) * m + j] = denom;
            ws.H[static_cast<size_t>(j + 1) * m + j] = 0.0;
            ws.g[static_cast<size_t>(j + 1)] = -sj * ws.g[static_cast<size_t>(j)];
            ws.g[static_cast<size_t>(j)] = cj * ws.g[static_cast<size_t>(j)];

            j_done = j + 1;
            ++total_its;
            if (std::abs(ws.g[static_cast<size_t>(j + 1)]) <= target) break;
        }
        if (j_done == 0) break;

        for (int i = j_done - 1; i >= 0; --i) {
            double s = ws.g[static_cast<size_t>(i)];
            for (int l = i + 1; l < j_done; ++l) {
                s -= ws.H[static_cast<size_t>(i) * m + l] * ws.y[static_cast<size_t>(l)];
            }
            const double dii = ws.H[static_cast<size_t>(i) * m + i];
            ws.y[static_cast<size_t>(i)] = (std::abs(dii) > 1e-30) ? (s / dii) : 0.0;
        }
        if (k_cur > 0) {
            for (int q = 0; q < k_cur; ++q) {
                double uq = 0.0;
                for (int j = 0; j < j_done; ++j) {
                    uq -= ws.B[static_cast<size_t>(q) * m + j] * ws.y[static_cast<size_t>(j)];
                }
                ws.coeffs[static_cast<size_t>(q)] = uq;
                ws.ptrs_b[static_cast<size_t>(q)] = state.U[static_cast<size_t>(q)].data();
            }
            krylov_detail::fused_multi_axpy_add(dof_n, x.data(), ws.ptrs_b.data(), ws.coeffs.data(), k_cur, false);
        }
        for (int j = 0; j < j_done; ++j) {
            ws.ptrs_b[static_cast<size_t>(j)] = ws.Z[static_cast<size_t>(j)].data();
        }
        krylov_detail::fused_multi_axpy_add(dof_n, x.data(), ws.ptrs_b.data(), ws.y.data(), j_done, false);

        const int p = k_cur + j_done;
        if (p > 0) {
            const int n_new = krylov_detail::build_recycled_subspace_zero_alloc(
                dof_n, k_cur, j_done, k_recycle, m,
                state.U, state.C, ws.V, ws.Z,
                ws.B.data(), ws.H_raw.data(), ws,
                ws.U_tmp, ws.C_tmp
            );
            state.U.resize(static_cast<size_t>(n_new));
            state.C.resize(static_cast<size_t>(n_new));
            for (int q = 0; q < n_new; ++q) {
                state.U[static_cast<size_t>(q)].swap(ws.U_tmp[static_cast<size_t>(q)]);
                state.C[static_cast<size_t>(q)].swap(ws.C_tmp[static_cast<size_t>(q)]);
            }
        }

        matvec(x, ws.ax);
        const double new_rnorm = krylov_detail::det_sub_and_norm(dof_n, b.data(), ws.ax.data(), ws.r.data(), ws.partials);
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
