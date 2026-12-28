#pragma once

#include "block_matrix.hpp"
#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "linear_solvers.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace cfd_solver::linear {

// Tightly-packed B x B block without alignment tail padding (saves 22% footprint for B=5).
template <int B>
struct alignas(B == 4 ? 32 : 8) TightBlock {
    double m[B * B]{};
};

template <int B>
inline void tight_mul(const TightBlock<B>& a, const TightBlock<B>& b, TightBlock<B>& out) noexcept {
#if defined(__AVX2__)
    if constexpr (B == 4) {
        const __m256d b0 = _mm256_load_pd(&b.m[0]);
        const __m256d b1 = _mm256_load_pd(&b.m[4]);
        const __m256d b2 = _mm256_load_pd(&b.m[8]);
        const __m256d b3 = _mm256_load_pd(&b.m[12]);
        for (int r = 0; r < 4; ++r) {
            const double* ar = &a.m[r * 4];
            __m256d acc = _mm256_mul_pd(_mm256_set1_pd(ar[0]), b0);
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(ar[1]), b1));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(ar[2]), b2));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(ar[3]), b3));
            _mm256_store_pd(&out.m[r * 4], acc);
        }
    } else if constexpr (B == 5) {
        const __m256d b0 = _mm256_loadu_pd(&b.m[0]);   const double s0 = b.m[4];
        const __m256d b1 = _mm256_loadu_pd(&b.m[5]);   const double s1 = b.m[9];
        const __m256d b2 = _mm256_loadu_pd(&b.m[10]);  const double s2 = b.m[14];
        const __m256d b3 = _mm256_loadu_pd(&b.m[15]);  const double s3 = b.m[19];
        const __m256d b4 = _mm256_loadu_pd(&b.m[20]);  const double s4 = b.m[24];
        for (int r = 0; r < 5; ++r) {
            const double* ar = &a.m[r * 5];
            const double a0 = ar[0], a1 = ar[1], a2 = ar[2], a3 = ar[3], a4 = ar[4];
            __m256d acc = _mm256_mul_pd(_mm256_set1_pd(a0), b0);
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a1), b1));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a2), b2));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a3), b3));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a4), b4));
            _mm256_storeu_pd(&out.m[r * 5], acc);
            out.m[r * 5 + 4] = a0 * s0 + a1 * s1 + a2 * s2 + a3 * s3 + a4 * s4;
        }
    } else
#endif
    {
        for (int r = 0; r < B; ++r) {
            const double* ar = &a.m[r * B];
            double* orow = &out.m[r * B];
            for (int c = 0; c < B; ++c) orow[c] = ar[0] * b.m[c];
            for (int k = 1; k < B; ++k) {
                const double ark = ar[k];
                const double* bk = &b.m[k * B];
                for (int c = 0; c < B; ++c) orow[c] += ark * bk[c];
            }
        }
    }
}

template <int B>
inline void tight_mul_sub(const TightBlock<B>& a, const TightBlock<B>& b, TightBlock<B>& dst) noexcept {
#if defined(__AVX2__)
    if constexpr (B == 4) {
        const __m256d b0 = _mm256_load_pd(&b.m[0]);
        const __m256d b1 = _mm256_load_pd(&b.m[4]);
        const __m256d b2 = _mm256_load_pd(&b.m[8]);
        const __m256d b3 = _mm256_load_pd(&b.m[12]);
        for (int r = 0; r < 4; ++r) {
            const double* ar = &a.m[r * 4];
            __m256d acc = _mm256_mul_pd(_mm256_set1_pd(ar[0]), b0);
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(ar[1]), b1));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(ar[2]), b2));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(ar[3]), b3));
            const __m256d d = _mm256_load_pd(&dst.m[r * 4]);
            _mm256_store_pd(&dst.m[r * 4], _mm256_sub_pd(d, acc));
        }
    } else if constexpr (B == 5) {
        const __m256d b0 = _mm256_loadu_pd(&b.m[0]);   const double s0 = b.m[4];
        const __m256d b1 = _mm256_loadu_pd(&b.m[5]);   const double s1 = b.m[9];
        const __m256d b2 = _mm256_loadu_pd(&b.m[10]);  const double s2 = b.m[14];
        const __m256d b3 = _mm256_loadu_pd(&b.m[15]);  const double s3 = b.m[19];
        const __m256d b4 = _mm256_loadu_pd(&b.m[20]);  const double s4 = b.m[24];
        for (int r = 0; r < 5; ++r) {
            const double* ar = &a.m[r * 5];
            const double a0 = ar[0], a1 = ar[1], a2 = ar[2], a3 = ar[3], a4 = ar[4];
            __m256d acc = _mm256_mul_pd(_mm256_set1_pd(a0), b0);
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a1), b1));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a2), b2));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a3), b3));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a4), b4));
            const __m256d d = _mm256_loadu_pd(&dst.m[r * 5]);
            _mm256_storeu_pd(&dst.m[r * 5], _mm256_sub_pd(d, acc));
            dst.m[r * 5 + 4] -= a0 * s0 + a1 * s1 + a2 * s2 + a3 * s3 + a4 * s4;
        }
    } else
#endif
    {
        for (int r = 0; r < B; ++r) {
            const double* ar = &a.m[r * B];
            double* drow = &dst.m[r * B];
            for (int k = 0; k < B; ++k) {
                const double ark = ar[k];
                const double* bk = &b.m[k * B];
                for (int c = 0; c < B; ++c) drow[c] -= ark * bk[c];
            }
        }
    }
}

#if defined(__AVX2__)
inline double hsum_avx2_pd(__m256d v) noexcept {
    const __m128d lo = _mm256_castpd256_pd128(v);
    const __m128d hi = _mm256_extractf128_pd(v, 1);
    const __m128d s2 = _mm_add_pd(lo, hi);
    const __m128d s1 = _mm_add_sd(s2, _mm_unpackhi_pd(s2, s2));
    return _mm_cvtsd_f64(s1);
}
#endif

template <int B>
inline void tight_matvec_sub(const TightBlock<B>& a, const double* x, double* dst) noexcept {
#if defined(__AVX2__)
    if constexpr (B == 4) {
        const __m256d xv = _mm256_loadu_pd(x);
        const __m256d p0 = _mm256_mul_pd(_mm256_load_pd(&a.m[0]), xv);
        const __m256d p1 = _mm256_mul_pd(_mm256_load_pd(&a.m[4]), xv);
        const __m256d p2 = _mm256_mul_pd(_mm256_load_pd(&a.m[8]), xv);
        const __m256d p3 = _mm256_mul_pd(_mm256_load_pd(&a.m[12]), xv);
        const __m256d h01 = _mm256_hadd_pd(p0, p1);
        const __m256d h23 = _mm256_hadd_pd(p2, p3);
        const __m256d lo = _mm256_permute2f128_pd(h01, h23, 0x20);
        const __m256d hi = _mm256_permute2f128_pd(h01, h23, 0x31);
        const __m256d res = _mm256_add_pd(lo, hi);
        const __m256d dv = _mm256_loadu_pd(dst);
        _mm256_storeu_pd(dst, _mm256_sub_pd(dv, res));
    } else if constexpr (B == 5) {
        const __m256d xv = _mm256_loadu_pd(x);
        const double x4 = x[4];
        for (int r = 0; r < 5; ++r) {
            const double* ar = &a.m[r * 5];
            dst[r] -= hsum_avx2_pd(_mm256_mul_pd(_mm256_loadu_pd(ar), xv)) + ar[4] * x4;
        }
    } else
#endif
    {
        for (int r = 0; r < B; ++r) {
            const double* ar = &a.m[r * B];
            double s = 0.0;
            for (int c = 0; c < B; ++c) s += ar[c] * x[c];
            dst[r] -= s;
        }
    }
}

template <int B>
inline void tight_matvec(const TightBlock<B>& a, const double* x, double* dst) noexcept {
#if defined(__AVX2__)
    if constexpr (B == 4) {
        const __m256d xv = _mm256_loadu_pd(x);
        const __m256d p0 = _mm256_mul_pd(_mm256_load_pd(&a.m[0]), xv);
        const __m256d p1 = _mm256_mul_pd(_mm256_load_pd(&a.m[4]), xv);
        const __m256d p2 = _mm256_mul_pd(_mm256_load_pd(&a.m[8]), xv);
        const __m256d p3 = _mm256_mul_pd(_mm256_load_pd(&a.m[12]), xv);
        const __m256d h01 = _mm256_hadd_pd(p0, p1);
        const __m256d h23 = _mm256_hadd_pd(p2, p3);
        const __m256d lo = _mm256_permute2f128_pd(h01, h23, 0x20);
        const __m256d hi = _mm256_permute2f128_pd(h01, h23, 0x31);
        _mm256_storeu_pd(dst, _mm256_add_pd(lo, hi));
    } else if constexpr (B == 5) {
        const __m256d xv = _mm256_loadu_pd(x);
        const double x4 = x[4];
        for (int r = 0; r < 5; ++r) {
            const double* ar = &a.m[r * 5];
            dst[r] = hsum_avx2_pd(_mm256_mul_pd(_mm256_loadu_pd(ar), xv)) + ar[4] * x4;
        }
    } else
#endif
    {
        for (int r = 0; r < B; ++r) {
            const double* ar = &a.m[r * B];
            double s = 0.0;
            for (int c = 0; c < B; ++c) s += ar[c] * x[c];
            dst[r] = s;
        }
    }
}

template <int B>
inline bool invert_tight_safe(const TightBlock<B>& a, TightBlock<B>& inv, double piv_tol = 1e-10) noexcept {
    double m[B][2 * B]{};
    for (int r = 0; r < B; ++r) {
        double s = 0.0;
        for (int c = 0; c < B; ++c) s = std::max(s, std::abs(a.m[r * B + c]));
        if (!(s > 0.0) || !std::isfinite(s)) return false;
        const double inv_s = 1.0 / s;
        for (int c = 0; c < B; ++c) {
            m[r][c] = a.m[r * B + c] * inv_s;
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
        for (int c = 0; c < B; ++c) inv.m[r * B + c] = m[r][B + c];
    }
    return true;
}

template <int B>
inline void copy_block_to_tight(const BlockMat<B>& src, TightBlock<B>& dst) noexcept {
    for (int r = 0; r < B; ++r) {
        for (int c = 0; c < B; ++c) dst.m[r * B + c] = src.m[r][c];
    }
}

// Fast zero-alloc, tightly-packed right-factorized zero-fill Block-ILU(0) smoother:
//   L_{ik} = (A_{ik} - sum_{m<k} L_{im} U_{mk}) * D_tilde_k^{-1}
// Strictly deterministic (1T == 8T bit-identical) with reusable symbolic pattern & pos_ scratch.
template <int B>
class FastBlockILU0 {
    int n_ = 0;
    bool fill1_ = false;
    std::vector<int> row_, col_, diag_pos_;
    std::vector<int> orig_row_, orig_col_;
    std::vector<int> bsr_to_lu_; // empty when fill1_ == false (identity mapping)
    std::vector<TightBlock<B>> lu_;
    std::vector<int> pos_wk_;

    void build_fill1_pattern(const BSR<B>& a) {
        orig_row_ = a.row;
        orig_col_ = a.col;
        row_.assign(static_cast<size_t>(n_) + 1, 0);
        diag_pos_.assign(static_cast<size_t>(n_), -1);
        col_.clear();
        col_.reserve(a.col.size() * 3);
        bsr_to_lu_.assign(a.col.size(), -1);
        std::vector<int> mark(static_cast<size_t>(n_), -1);
        std::vector<int> rcols;
        rcols.reserve(32);

        for (int i = 0; i < n_; ++i) {
            rcols.clear();
            const int r0 = a.row[static_cast<size_t>(i)];
            const int r1 = a.row[static_cast<size_t>(i) + 1];
            const int dpi = a.diag_pos[static_cast<size_t>(i)];
            for (int p = r0; p < r1; ++p) {
                const int j = a.col[static_cast<size_t>(p)];
                mark[static_cast<size_t>(j)] = i;
                rcols.push_back(j);
            }
            for (int p = r0; p < dpi; ++p) {
                const int k = a.col[static_cast<size_t>(p)];
                const int q0 = a.diag_pos[static_cast<size_t>(k)] + 1;
                const int q1 = a.row[static_cast<size_t>(k) + 1];
                for (int q = q0; q < q1; ++q) {
                    const int j = a.col[static_cast<size_t>(q)];
                    if (mark[static_cast<size_t>(j)] != i) {
                        mark[static_cast<size_t>(j)] = i;
                        rcols.push_back(j);
                    }
                }
            }
            std::sort(rcols.begin(), rcols.end());
            const int base = static_cast<int>(col_.size());
            for (size_t t = 0; t < rcols.size(); ++t) {
                const int j = rcols[t];
                col_.push_back(j);
                mark[static_cast<size_t>(j)] = base + static_cast<int>(t);
                if (j == i) diag_pos_[static_cast<size_t>(i)] = base + static_cast<int>(t);
            }
            for (int p = r0; p < r1; ++p) {
                bsr_to_lu_[static_cast<size_t>(p)] = mark[static_cast<size_t>(a.col[static_cast<size_t>(p)])];
            }
            for (int j : rcols) mark[static_cast<size_t>(j)] = -1;
            row_[static_cast<size_t>(i) + 1] = static_cast<int>(col_.size());
        }
    }

    void copy_and_factor(const BSR<B>& a) {
        const size_t nnz_lu = col_.size();
        if (lu_.size() != nnz_lu) lu_.resize(nnz_lu);
        if (fill1_) {
            std::fill(lu_.begin(), lu_.end(), TightBlock<B>{});
            const size_t nnz_a = a.val.size();
            for (size_t k = 0; k < nnz_a; ++k) {
                copy_block_to_tight<B>(a.val[k], lu_[static_cast<size_t>(bsr_to_lu_[k])]);
            }
        } else {
            for (size_t k = 0; k < nnz_lu; ++k) {
                copy_block_to_tight<B>(a.val[k], lu_[k]);
            }
        }
        if (static_cast<int>(pos_wk_.size()) != n_) {
            pos_wk_.assign(static_cast<size_t>(n_), -1);
        }
        int* pos = pos_wk_.data();
        const int* row_p = row_.data();
        const int* col_p = col_.data();
        const int* dp_p = diag_pos_.data();
        TightBlock<B>* lu_p = lu_.data();
        TightBlock<B> lik{}, inv_d{}, raw_d{};

        for (int i = 0; i < n_; ++i) {
            const int r0 = row_p[i];
            const int r1 = row_p[i + 1];
            const int dpi = dp_p[i];
            for (int p = r0; p < r1; ++p) pos[col_p[p]] = p;
            for (int p = r0; p < dpi; ++p) {
                const int k = col_p[p];
                tight_mul<B>(lu_p[p], lu_p[dp_p[k]], lik);
                lu_p[p] = lik;
                const int q0 = dp_p[k] + 1;
                const int q1 = row_p[k + 1];
                for (int q = q0; q < q1; ++q) {
                    const int t = pos[col_p[q]];
                    if (t >= 0) tight_mul_sub<B>(lik, lu_p[q], lu_p[t]);
                }
            }
            if (!invert_tight_safe<B>(lu_p[dpi], inv_d, 1e-10)) {
                const size_t adp = static_cast<size_t>(a.diag_pos[static_cast<size_t>(i)]);
                copy_block_to_tight<B>(a.val[adp], raw_d);
                if (!invert_tight_safe<B>(raw_d, inv_d, 1e-14)) {
                    BlockMat<B> fallback_inv{};
                    invert_small_block<B>(a.val[adp], fallback_inv);
                    copy_block_to_tight<B>(fallback_inv, inv_d);
                }
            }
            lu_p[dpi] = inv_d;
            for (int p = r0; p < r1; ++p) pos[col_p[p]] = -1;
        }
    }

public:
    FastBlockILU0() = default;

    explicit FastBlockILU0(const BSR<B>& a, bool enable_fill1 = false)
        : n_(a.n), fill1_(enable_fill1 && a.n <= 4096) {
        if (fill1_) {
            build_fill1_pattern(a);
        } else {
            row_ = a.row;
            col_ = a.col;
            diag_pos_ = a.diag_pos;
        }
        pos_wk_.assign(static_cast<size_t>(n_), -1);
        copy_and_factor(a);
    }

    bool can_update(const BSR<B>& a) const noexcept {
        if (n_ != a.n) return false;
        if (fill1_) return orig_row_ == a.row && orig_col_ == a.col;
        return col_.size() == a.col.size() && row_ == a.row && col_ == a.col;
    }

    bool update(const BSR<B>& a) {
        if (!can_update(a)) return false;
        copy_and_factor(a);
        return true;
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const noexcept {
        const size_t dof = static_cast<size_t>(n_) * static_cast<size_t>(B);
        if (z.size() != dof) z.resize(dof);
        std::copy_n(r.data(), dof, z.data());
        const int* row_p = row_.data();
        const int* col_p = col_.data();
        const int* dp_p = diag_pos_.data();
        const TightBlock<B>* lu_p = lu_.data();
        double* zp = z.data();

        for (int i = 0; i < n_; ++i) {
            const int r0 = row_p[i];
            const int dpi = dp_p[i];
            double* zi = zp + static_cast<size_t>(i) * static_cast<size_t>(B);
            for (int p = r0; p < dpi; ++p) {
                tight_matvec_sub<B>(lu_p[p], zp + static_cast<size_t>(col_p[p]) * static_cast<size_t>(B), zi);
            }
        }
        for (int i = n_ - 1; i >= 0; --i) {
            const int dpi = dp_p[i];
            const int r1 = row_p[i + 1];
            double* zi = zp + static_cast<size_t>(i) * static_cast<size_t>(B);
            double rhs[B]{};
            for (int m = 0; m < B; ++m) rhs[m] = zi[m];
            for (int p = dpi + 1; p < r1; ++p) {
                tight_matvec_sub<B>(lu_p[p], zp + static_cast<size_t>(col_p[p]) * static_cast<size_t>(B), rhs);
            }
            tight_matvec<B>(lu_p[dpi], rhs, zi);
        }
    }
};

// Direct BSR partial-column/row kernels (avoid allocating full B*B SpMVs & CSR copies).
// Fast local BSR matvec avoiding OpenMP fork/join overhead below n=4096.
template <int B>
inline void bsr_mul_local(const BSR<B>& bsr, const std::vector<double>& x, std::vector<double>& y) {
    const int n = bsr.n;
    const size_t sdof = static_cast<size_t>(n) * static_cast<size_t>(B);
    if (y.size() != sdof) y.resize(sdof);
    const int* row_p = bsr.row.data();
    const int* col_p = bsr.col.data();
    const BlockMat<B>* val_p = bsr.val.data();
    const double* xp = x.data();
    double* yp = y.data();
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            double* yi = yp + static_cast<size_t>(i) * static_cast<size_t>(B);
#if defined(__AVX2__)
            if constexpr (B == 4) {
                __m256d acc0 = _mm256_setzero_pd(), acc1 = _mm256_setzero_pd();
                __m256d acc2 = _mm256_setzero_pd(), acc3 = _mm256_setzero_pd();
                for (int k = row_p[i]; k < row_p[i + 1]; ++k) {
                    const BlockMat<4>& blk = val_p[k];
                    const __m256d xv = _mm256_loadu_pd(xp + static_cast<size_t>(col_p[k]) * 4);
                    acc0 = _mm256_add_pd(acc0, _mm256_mul_pd(_mm256_load_pd(blk.m[0]), xv));
                    acc1 = _mm256_add_pd(acc1, _mm256_mul_pd(_mm256_load_pd(blk.m[1]), xv));
                    acc2 = _mm256_add_pd(acc2, _mm256_mul_pd(_mm256_load_pd(blk.m[2]), xv));
                    acc3 = _mm256_add_pd(acc3, _mm256_mul_pd(_mm256_load_pd(blk.m[3]), xv));
                }
                const __m256d h01 = _mm256_hadd_pd(acc0, acc1);
                const __m256d h23 = _mm256_hadd_pd(acc2, acc3);
                _mm256_storeu_pd(yi, _mm256_add_pd(_mm256_permute2f128_pd(h01, h23, 0x20),
                                                   _mm256_permute2f128_pd(h01, h23, 0x31)));
            } else if constexpr (B == 5) {
                __m256d acc0 = _mm256_setzero_pd(), acc1 = _mm256_setzero_pd();
                __m256d acc2 = _mm256_setzero_pd(), acc3 = _mm256_setzero_pd(), acc4 = _mm256_setzero_pd();
                double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0;
                for (int k = row_p[i]; k < row_p[i + 1]; ++k) {
                    const BlockMat<5>& blk = val_p[k];
                    const double* xj = xp + static_cast<size_t>(col_p[k]) * 5;
                    const __m256d xv = _mm256_loadu_pd(xj);
                    const double x4 = xj[4];
                    acc0 = _mm256_add_pd(acc0, _mm256_mul_pd(_mm256_loadu_pd(blk.m[0]), xv)); s0 += blk.m[0][4] * x4;
                    acc1 = _mm256_add_pd(acc1, _mm256_mul_pd(_mm256_loadu_pd(blk.m[1]), xv)); s1 += blk.m[1][4] * x4;
                    acc2 = _mm256_add_pd(acc2, _mm256_mul_pd(_mm256_loadu_pd(blk.m[2]), xv)); s2 += blk.m[2][4] * x4;
                    acc3 = _mm256_add_pd(acc3, _mm256_mul_pd(_mm256_loadu_pd(blk.m[3]), xv)); s3 += blk.m[3][4] * x4;
                    acc4 = _mm256_add_pd(acc4, _mm256_mul_pd(_mm256_loadu_pd(blk.m[4]), xv)); s4 += blk.m[4][4] * x4;
                }
                yi[0] = hsum_avx2_pd(acc0) + s0;
                yi[1] = hsum_avx2_pd(acc1) + s1;
                yi[2] = hsum_avx2_pd(acc2) + s2;
                yi[3] = hsum_avx2_pd(acc3) + s3;
                yi[4] = hsum_avx2_pd(acc4) + s4;
            } else
#endif
            {
                double acc[B]{};
                for (int k = row_p[i]; k < row_p[i + 1]; ++k) {
                    const BlockMat<B>& blk = val_p[k];
                    const double* xj = xp + static_cast<size_t>(col_p[k]) * static_cast<size_t>(B);
                    for (int r = 0; r < B; ++r) {
                        double s = 0.0;
                        for (int c = 0; c < B; ++c) s += blk.m[r][c] * xj[c];
                        acc[r] += s;
                    }
                }
                for (int r = 0; r < B; ++r) yi[r] = acc[r];
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("bsr_mul_local failed");
}

template <int B>
inline void bsr_extract_scalar_into(const BSR<B>& bsr, int comp_r, int comp_c, CSR<double>& out) {
    const size_t nnz = bsr.val.size();
    if (out.n != bsr.n || out.val.size() != nnz) {
        out.n = bsr.n;
        out.cols = bsr.n;
        out.row = bsr.row;
        out.col = bsr.col;
        out.val.resize(nnz);
    }
    const int64_t n64 = static_cast<int64_t>(nnz);
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n64 > 4096)
    for (int64_t k = 0; k < n64; ++k) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            out.val[static_cast<size_t>(k)] = bsr.val[static_cast<size_t>(k)].m[comp_r][comp_c];
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("bsr_extract_scalar_into failed");
}

// Builds exact algebraic Schur complement S = C - D * diag(F)^{-1} * G on the 2-hop stencil
// for collocated FVM CPR Stage 1 (where A_ii[3][0..2] == 0 cancels diagonal Q-IMPES).
// Uses exact marker-array accumulation; pins solid rows to mean fluid diagonal for FP32 safety.
template <int B>
inline void bsr_build_schur_csr(
    const BSR<B>& bsr,
    const std::vector<int32_t>& region,
    CSR<double>& s_mat,
    std::vector<double>& inv_f0,
    std::vector<double>& inv_f1,
    std::vector<double>& inv_f2,
    std::vector<int>& mark_wk,
    std::vector<int>& diag_slot_wk
) {
    const int n = bsr.n;
    const size_t sn = static_cast<size_t>(n);
    if (inv_f0.size() != sn) inv_f0.resize(sn);
    if (inv_f1.size() != sn) inv_f1.resize(sn);
    if (inv_f2.size() != sn) inv_f2.resize(sn);
    const int* row_p = bsr.row.data();
    const int* col_p = bsr.col.data();
    const int* dp_p = bsr.diag_pos.data();
    const BlockMat<B>* val_p = bsr.val.data();

    for (int i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (region[si] != 0) {
            inv_f0[si] = 0.0;
            inv_f1[si] = 0.0;
            inv_f2[si] = 0.0;
            continue;
        }
        const BlockMat<B>& d = val_p[dp_p[i]];
        auto inv_pos = [](double v) noexcept -> double {
            return (std::abs(v) > 1e-20) ? (1.0 / v) : 0.0;
        };
        inv_f0[si] = inv_pos(d.m[0][0]);
        inv_f1[si] = inv_pos(d.m[1][1]);
        inv_f2[si] = inv_pos(d.m[2][2]);
    }

    s_mat.n = n;
    s_mat.cols = n;
    s_mat.row.assign(sn + 1, 0);
    s_mat.col.clear();
    s_mat.val.clear();
    s_mat.col.reserve(bsr.col.size() * 3);
    s_mat.val.reserve(bsr.col.size() * 3);
    if (static_cast<int>(mark_wk.size()) != n) mark_wk.assign(sn, -1);
    int* mark = mark_wk.data();

    double sum_fluid_d = 0.0;
    int cnt_fluid_d = 0;
    if (static_cast<int>(diag_slot_wk.size()) != n) diag_slot_wk.assign(sn, -1);
    int* diag_slot = diag_slot_wk.data();

    for (int i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i);
        const int r_start = static_cast<int>(s_mat.col.size());
        if (region[si] != 0) {
            diag_slot[si] = r_start;
            s_mat.col.push_back(i);
            s_mat.val.push_back(0.0);
            s_mat.row[si + 1] = r_start + 1;
            continue;
        }
        auto add_entry = [&](int col_j, double v) {
            int pos = mark[col_j];
            if (pos < r_start) {
                pos = static_cast<int>(s_mat.col.size());
                mark[col_j] = pos;
                s_mat.col.push_back(col_j);
                s_mat.val.push_back(v);
            } else {
                s_mat.val[static_cast<size_t>(pos)] += v;
            }
        };
        // Ensure diagonal is first inserted cleanly so diag_slot is always valid.
        add_entry(i, 0.0);
        diag_slot[si] = r_start;
        for (int p = row_p[i]; p < row_p[i + 1]; ++p) {
            const int k = col_p[p];
            const size_t sk = static_cast<size_t>(k);
            if (region[sk] != 0) continue;
            const BlockMat<B>& aik = val_p[p];
            if (aik.m[3][3] != 0.0) {
                add_entry(k, aik.m[3][3]);
            }
            const double d0 = aik.m[3][0] * inv_f0[sk];
            const double d1 = aik.m[3][1] * inv_f1[sk];
            const double d2 = aik.m[3][2] * inv_f2[sk];
            if (d0 == 0.0 && d1 == 0.0 && d2 == 0.0) continue;
            for (int q = row_p[k]; q < row_p[k + 1]; ++q) {
                const int j = col_p[q];
                if (region[static_cast<size_t>(j)] != 0) continue;
                const BlockMat<B>& akj = val_p[q];
                const double sub = d0 * akj.m[0][3] + d1 * akj.m[1][3] + d2 * akj.m[2][3];
                if (sub != 0.0) add_entry(j, -sub);
            }
        }
        const double dv = std::abs(s_mat.val[static_cast<size_t>(r_start)]);
        if (dv >= 1e-18) {
            sum_fluid_d += dv;
            ++cnt_fluid_d;
        }
        s_mat.row[si + 1] = static_cast<int>(s_mat.col.size());
    }
    const double pin_diag = (cnt_fluid_d > 0) ? (sum_fluid_d / cnt_fluid_d) : 1.0;
    for (int i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i);
        const size_t ds = static_cast<size_t>(diag_slot[si]);
        if (region[si] != 0 || std::abs(s_mat.val[ds]) < 1e-18) {
            s_mat.val[ds] = (region[si] == 0 && s_mat.val[ds] < 0.0) ? -pin_diag : pin_diag;
        }
    }
}

template <int B>
inline void bsr_extract_qimpes_into(
    const BSR<B>& bsr,
    const std::vector<int32_t>& region,
    std::vector<double>& wu,
    std::vector<double>& wv,
    std::vector<double>& ww,
    CSR<double>& app
) {
    const int n = bsr.n;
    const size_t sn = static_cast<size_t>(n);
    if (wu.size() != sn) wu.resize(sn);
    if (wv.size() != sn) wv.resize(sn);
    if (ww.size() != sn) ww.resize(sn);
    if (app.n != n || app.val.size() != bsr.val.size()) {
        app.n = n;
        app.cols = n;
        app.row = bsr.row;
        app.col = bsr.col;
        app.val.resize(bsr.val.size());
    }

    // First pass: compute Q-IMPES weights & pressure entries + mean fluid diagonal for precision-safe solid pinning.
    double sum_fluid_d = 0.0;
    int cnt_fluid_d = 0;
    for (int i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (region[si] != 0) {
            wu[si] = 0.0;
            wv[si] = 0.0;
            ww[si] = 0.0;
            const int r0 = bsr.row[si], r1 = bsr.row[si + 1];
            for (int k = r0; k < r1; ++k) app.val[static_cast<size_t>(k)] = 0.0;
            continue;
        }
        const BlockMat<B>& dblk = bsr.val[static_cast<size_t>(bsr.diag_pos[si])];
        auto sw = [&](int c) noexcept -> double {
            const double dc = dblk.m[c][c];
            return (std::abs(dc) < 1e-20) ? 0.0 : (-dblk.m[3][c] / dc);
        };
        const double w0 = sw(0), w1 = sw(1), w2 = sw(2);
        wu[si] = w0;
        wv[si] = w1;
        ww[si] = w2;
        const int r0 = bsr.row[si], r1 = bsr.row[si + 1];
        for (int k = r0; k < r1; ++k) {
            const BlockMat<B>& blk = bsr.val[static_cast<size_t>(k)];
            app.val[static_cast<size_t>(k)] =
                blk.m[3][3] + w0 * blk.m[0][3] + w1 * blk.m[1][3] + w2 * blk.m[2][3];
        }
        const size_t dpos = static_cast<size_t>(bsr.diag_pos[si]);
        const double ad = std::abs(app.val[dpos]);
        if (ad >= 1e-18) {
            sum_fluid_d += ad;
            ++cnt_fluid_d;
        }
    }
    const double pin_diag = (cnt_fluid_d > 0) ? (sum_fluid_d / cnt_fluid_d) : 1.0;
    for (int i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i);
        const size_t dpos = static_cast<size_t>(bsr.diag_pos[si]);
        if (region[si] != 0 || std::abs(app.val[dpos]) < 1e-18) {
            app.val[dpos] = (app.val[dpos] < 0.0 && region[si] == 0) ? -pin_diag : pin_diag;
        }
    }
}

template <int B>
inline void bsr_sub_col_into(
    const BSR<B>& bsr,
    const std::vector<double>& r_in,
    int col_c,
    const std::vector<double>& xc,
    std::vector<double>& r_out
) {
    const int n = bsr.n;
    const size_t sdof = static_cast<size_t>(n) * static_cast<size_t>(B);
    if (r_out.size() != sdof) r_out.resize(sdof);
    const int* row_p = bsr.row.data();
    const int* col_p = bsr.col.data();
    const BlockMat<B>* val_p = bsr.val.data();
    const double* xp = xc.data();
    const double* rp = r_in.data();
    double* op = r_out.data();

    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t base = static_cast<size_t>(i) * static_cast<size_t>(B);
            double acc[B];
            for (int m = 0; m < B; ++m) acc[m] = rp[base + static_cast<size_t>(m)];
            const int r0 = row_p[i], r1 = row_p[i + 1];
            for (int k = r0; k < r1; ++k) {
                const double xj = xp[col_p[k]];
                const BlockMat<B>& blk = val_p[k];
                for (int m = 0; m < B; ++m) acc[m] -= blk.m[m][col_c] * xj;
            }
            for (int m = 0; m < B; ++m) op[base + static_cast<size_t>(m)] = acc[m];
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("bsr_sub_col_into failed");
}

template <int B>
inline void bsr_sub_two_cols_into(
    const BSR<B>& bsr,
    const std::vector<double>& r_in,
    const std::vector<double>& xp,
    const std::vector<double>& xt,
    std::vector<double>& r_out
) {
    static_assert(B == 5, "bsr_sub_two_cols_into requires B == 5");
    const int n = bsr.n;
    const size_t sdof = static_cast<size_t>(n) * 5;
    if (r_out.size() != sdof) r_out.resize(sdof);
    const int* row_p = bsr.row.data();
    const int* col_p = bsr.col.data();
    const BlockMat<B>* val_p = bsr.val.data();
    const double* xpp = xp.data();
    const double* xtp = xt.data();
    const double* rp = r_in.data();
    double* op = r_out.data();

    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t base = static_cast<size_t>(i) * 5;
            double a0 = rp[base + 0], a1 = rp[base + 1], a2 = rp[base + 2];
            double a3 = rp[base + 3], a4 = rp[base + 4];
            const int r0 = row_p[i], r1 = row_p[i + 1];
            for (int k = r0; k < r1; ++k) {
                const int j = col_p[k];
                const double pj = xpp[j];
                const double tj = xtp[j];
                const BlockMat<B>& blk = val_p[k];
                a0 -= blk.m[0][3] * pj + blk.m[0][4] * tj;
                a1 -= blk.m[1][3] * pj + blk.m[1][4] * tj;
                a2 -= blk.m[2][3] * pj + blk.m[2][4] * tj;
                a3 -= blk.m[3][3] * pj + blk.m[3][4] * tj;
                a4 -= blk.m[4][3] * pj + blk.m[4][4] * tj;
            }
            op[base + 0] = a0; op[base + 1] = a1; op[base + 2] = a2;
            op[base + 3] = a3; op[base + 4] = a4;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("bsr_sub_two_cols_into failed");
}

template <int B>
inline void bsr_mul_col_3vec(
    const BSR<B>& bsr,
    int col_c,
    const std::vector<double>& x,
    std::vector<double>& y0,
    std::vector<double>& y1,
    std::vector<double>& y2
) {
    const int n = bsr.n;
    const size_t sn = static_cast<size_t>(n);
    if (y0.size() != sn) y0.resize(sn);
    if (y1.size() != sn) y1.resize(sn);
    if (y2.size() != sn) y2.resize(sn);
    const int* row_p = bsr.row.data();
    const int* col_p = bsr.col.data();
    const BlockMat<B>* val_p = bsr.val.data();
    const double* xp = x.data();
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            double s0 = 0.0, s1 = 0.0, s2 = 0.0;
            for (int k = row_p[i]; k < row_p[i + 1]; ++k) {
                const double xj = xp[col_p[k]];
                const BlockMat<B>& blk = val_p[k];
                s0 += blk.m[0][col_c] * xj;
                s1 += blk.m[1][col_c] * xj;
                s2 += blk.m[2][col_c] * xj;
            }
            y0[static_cast<size_t>(i)] = s0;
            y1[static_cast<size_t>(i)] = s1;
            y2[static_cast<size_t>(i)] = s2;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("bsr_mul_col_3vec failed");
}

template <int B>
inline void bsr_sub_cols_pt_3vec(
    const BSR<B>& bsr,
    const std::vector<double>& r,
    const std::vector<double>& dp,
    const std::vector<double>* ut,
    std::vector<double>& rhs_x,
    std::vector<double>& rhs_y,
    std::vector<double>& rhs_z
) {
    const int n = bsr.n;
    const size_t sn = static_cast<size_t>(n);
    if (rhs_x.size() != sn) rhs_x.resize(sn);
    if (rhs_y.size() != sn) rhs_y.resize(sn);
    if (rhs_z.size() != sn) rhs_z.resize(sn);
    const int* row_p = bsr.row.data();
    const int* col_p = bsr.col.data();
    const BlockMat<B>* val_p = bsr.val.data();
    const double* dpp = dp.data();
    const double* utp = ut ? ut->data() : nullptr;
    const double* rp = r.data();
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t base = static_cast<size_t>(i) * static_cast<size_t>(B);
            double s0 = rp[base + 0], s1 = rp[base + 1], s2 = rp[base + 2];
            for (int k = row_p[i]; k < row_p[i + 1]; ++k) {
                const int j = col_p[k];
                const double pj = dpp[j];
                const BlockMat<B>& blk = val_p[k];
                s0 -= blk.m[0][3] * pj;
                s1 -= blk.m[1][3] * pj;
                s2 -= blk.m[2][3] * pj;
                if constexpr (B == 5) {
                    if (utp) {
                        const double tj = utp[j];
                        s0 -= blk.m[0][4] * tj;
                        s1 -= blk.m[1][4] * tj;
                        s2 -= blk.m[2][4] * tj;
                    }
                }
            }
            const size_t si = static_cast<size_t>(i);
            rhs_x[si] = s0;
            rhs_y[si] = s1;
            rhs_z[si] = s2;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("bsr_sub_cols_pt_3vec failed");
}

template <int B>
inline void bsr_mul_row_3vec(
    const BSR<B>& bsr,
    int row_r,
    const std::vector<double>& x0,
    const std::vector<double>& x1,
    const std::vector<double>& x2,
    std::vector<double>& y
) {
    const int n = bsr.n;
    const size_t sn = static_cast<size_t>(n);
    if (y.size() != sn) y.resize(sn);
    const int* row_p = bsr.row.data();
    const int* col_p = bsr.col.data();
    const BlockMat<B>* val_p = bsr.val.data();
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            double s = 0.0;
            for (int k = row_p[i]; k < row_p[i + 1]; ++k) {
                const int j = col_p[k];
                const BlockMat<B>& blk = val_p[k];
                s += blk.m[row_r][0] * x0[static_cast<size_t>(j)]
                   + blk.m[row_r][1] * x1[static_cast<size_t>(j)]
                   + blk.m[row_r][2] * x2[static_cast<size_t>(j)];
            }
            y[static_cast<size_t>(i)] = s;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("bsr_mul_row_3vec failed");
}

template <int B>
inline void bsr_mul_mom_3x3(
    const BSR<B>& bsr,
    bool with_coriolis,
    const std::vector<double>& x0,
    const std::vector<double>& x1,
    const std::vector<double>& x2,
    std::vector<double>& y0,
    std::vector<double>& y1,
    std::vector<double>& y2
) {
    const int n = bsr.n;
    const size_t sn = static_cast<size_t>(n);
    if (y0.size() != sn) y0.resize(sn);
    if (y1.size() != sn) y1.resize(sn);
    if (y2.size() != sn) y2.resize(sn);
    const int* row_p = bsr.row.data();
    const int* col_p = bsr.col.data();
    const BlockMat<B>* val_p = bsr.val.data();
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            double s0 = 0.0, s1 = 0.0, s2 = 0.0;
            for (int k = row_p[i]; k < row_p[i + 1]; ++k) {
                const size_t sj = static_cast<size_t>(col_p[k]);
                const double vx = x0[sj], vy = x1[sj], vz = x2[sj];
                const BlockMat<B>& blk = val_p[k];
                if (with_coriolis) {
                    s0 += blk.m[0][0] * vx + blk.m[0][1] * vy + blk.m[0][2] * vz;
                    s1 += blk.m[1][0] * vx + blk.m[1][1] * vy + blk.m[1][2] * vz;
                    s2 += blk.m[2][0] * vx + blk.m[2][1] * vy + blk.m[2][2] * vz;
                } else {
                    s0 += blk.m[0][0] * vx;
                    s1 += blk.m[1][1] * vy;
                    s2 += blk.m[2][2] * vz;
                }
            }
            const size_t si = static_cast<size_t>(i);
            y0[si] = s0;
            y1[si] = s1;
            y2[si] = s2;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("bsr_mul_mom_3x3 failed");
}

template <int B>
inline void bsr_mul_scalar(
    const BSR<B>& bsr,
    int row_r,
    int col_c,
    const std::vector<double>& x,
    std::vector<double>& y
) {
    const int n = bsr.n;
    const size_t sn = static_cast<size_t>(n);
    if (y.size() != sn) y.resize(sn);
    const int* row_p = bsr.row.data();
    const int* col_p = bsr.col.data();
    const BlockMat<B>* val_p = bsr.val.data();
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            double s = 0.0;
            for (int k = row_p[i]; k < row_p[i + 1]; ++k) {
                s += val_p[k].m[row_r][col_c] * x[static_cast<size_t>(col_p[k])];
            }
            y[static_cast<size_t>(i)] = s;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("bsr_mul_scalar failed");
}

template <int B>
inline bool bsr_has_coriolis(const BSR<B>& bsr) noexcept {
    const size_t nnz = bsr.val.size();
    for (size_t k = 0; k < nnz; ++k) {
        const auto& m = bsr.val[k].m;
        if (m[0][1] != 0.0 || m[0][2] != 0.0 || m[1][2] != 0.0 ||
            m[1][0] != 0.0 || m[2][0] != 0.0 || m[2][1] != 0.0) {
            return true;
        }
    }
    return false;
}

// Two-Stage CPR (Constrained Pressure Residual):
// - Isotropic B=4/5: Q-IMPES pressure AMG (+ thermal AMG for B==5 CHT/buoyancy) with
//   SGS smoothing + direct partial-column defect update + FastBlockILU0<B> Stage 2.
// - High-AR B=4/5: Pre-smoothed FastBlockILU0 (or LineSmoother) + DiffFormAMG on Schur
//   pressure residual (r - A z)[3] + post-smoothed FastBlockILU0 (exact 1-SpMV identity).
template <int B>
class TwoStageCPR {
    struct Workspace {
        AMGWorkspace amg_p;
        AMGWorkspace amg_t;
        DiffFormAMG::Workspace diff_amg_p;
        std::vector<double> rp, dp;
        std::vector<double> rt, dt;
        std::vector<double> r1, r_corr, z_loc;
        std::vector<double> utx, uty, utz, dut;

        void ensure_size(int n, int dof) {
            const size_t sn = static_cast<size_t>(n);
            const size_t sd = static_cast<size_t>(dof);
            if (rp.size() != sn) rp.resize(sn);
            if (dp.size() != sn) dp.resize(sd == 0 ? 0 : sn);
            if constexpr (B == 5) {
                if (rt.size() != sn) rt.resize(sn);
                if (dt.size() != sn) dt.resize(sd == 0 ? 0 : sn);
            }
            if (r1.size() != sd) r1.resize(sd);
            if (r_corr.size() != sd) r_corr.resize(sd);
            if (z_loc.size() != sd) z_loc.resize(sd);
            if (utx.size() != sn) utx.resize(sn);
            if (uty.size() != sn) uty.resize(sn);
            if (utz.size() != sn) utz.resize(sn);
            if (dut.size() != sn) dut.resize(sn);
        }
    };

    const BSR<B>* bsr_ = nullptr;
    const std::vector<int32_t>* region_ = nullptr;
    int n_ = 0;
    std::vector<double> wu_, wv_, ww_;
    std::vector<double> inv_f0_, inv_f1_, inv_f2_;
    std::vector<int> schur_mark_wk_;
    std::vector<int> schur_diag_wk_;
    bool use_schur_amg_ = false;
    CSR<double> app_buf_;
    CSR<double> att_buf_;
    AMG amg_p_;
    AMG amg_t_;
    bool has_amg_t_ = false;
    DiffFormAMG diff_amg_p_;
    BlockGaussSeidelSmoother<B> bgs_;
    LineSmoother<B> line_sm_;
    FastBlockILU0<B> bilu0_;
    bool use_aniso_diff_amg_ = false;
    bool use_line_smoother_ = false;
    bool use_bilu0_smoother_ = false;
    mutable Workspace wk_;

    static AMGOptions make_amg_opts(int n) noexcept {
        AMGOptions opts;
        opts.chebyshev_smoother = true;
        opts.sgs_smoother = (n <= 4096);
        opts.min_coarse = 48;
        return opts;
    }

public:
    TwoStageCPR() = default;

    TwoStageCPR(const BSR<B>& bsr, const std::vector<int32_t>& region)
        : bsr_(&bsr), region_(&region), n_(bsr.n) {
        const AMGOptions opts = make_amg_opts(n_);
        if (n_ <= 8192) {
            bsr_build_schur_csr(bsr, region, app_buf_, inv_f0_, inv_f1_, inv_f2_, schur_mark_wk_, schur_diag_wk_);
            use_schur_amg_ = true;
        } else {
            bsr_extract_qimpes_into(bsr, region, wu_, wv_, ww_, app_buf_);
        }
        amg_p_ = AMG(app_buf_, opts);
        if constexpr (B == 5) {
            bsr_extract_scalar_into(bsr, 4, 4, att_buf_);
            amg_t_ = AMG(att_buf_, opts);
            has_amg_t_ = true;
        }
        if (n_ <= 20000) {
            bilu0_ = FastBlockILU0<B>(bsr, n_ <= 2048);
            use_bilu0_smoother_ = true;
        } else {
            bgs_ = BlockGaussSeidelSmoother<B>(bsr);
        }
        wk_.ensure_size(n_, n_ * B);
        amg_p_.prepare_workspace(wk_.amg_p);
        if constexpr (B == 5) {
            if (has_amg_t_) amg_t_.prepare_workspace(wk_.amg_t);
        }
    }

    // High-AR Two-Stage CPR: DiffFormAMG on symmetric M-matrix g_s_face + FastBlockILU0/LineSmoother.
    TwoStageCPR(
        const BSR<B>& bsr,
        const std::vector<int32_t>& region,
        const FvmMeshLayout& mesh,
        const PatchMap& pm,
        const PressureAnchorState& pa,
        double rho,
        const std::vector<double>& g_s_face,
        const AnisotropicLines& lines,
        bool prefer_bilu0
    ) : bsr_(&bsr), region_(&region), n_(bsr.n), use_aniso_diff_amg_(true) {
        std::vector<int> ptr(static_cast<size_t>(n_) + 1, 0);
        std::vector<int> col;
        std::vector<double> g_off;
        std::vector<double> s_diag(static_cast<size_t>(n_), 0.0);
        col.reserve(bsr.col.size());
        g_off.reserve(bsr.col.size());

        double sum_diag = 0.0;
        int cnt_diag = 0;
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            ptr[si] = static_cast<int>(col.size());
            if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) continue;
            double d_tot = 0.0;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf];
                const int64_t nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;
                const double gs = rho * std::max(g_s_face[sf], 0.0);
                if (other >= 0) {
                    const size_t so = static_cast<size_t>(other);
                    if (region[so] != 0 || (pa.any_anchor && pa.is_anchor[so] != 0)) {
                        if (pa.any_anchor && pa.is_anchor[so] != 0 && gs > 0.0) {
                            s_diag[si] += gs;
                            d_tot += gs;
                        }
                        continue;
                    }
                    if (gs > 0.0) {
                        col.push_back(static_cast<int>(other));
                        g_off.push_back(gs);
                        d_tot += gs;
                    }
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE && gs > 0.0) {
                        s_diag[si] += gs;
                        d_tot += gs;
                    }
                }
            }
            sum_diag += d_tot;
            ++cnt_diag;
        }
        ptr[static_cast<size_t>(n_)] = static_cast<int>(col.size());
        const double pin_s = (cnt_diag > 0 && sum_diag > 0.0) ? (sum_diag / cnt_diag) : 1.0;
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                s_diag[si] = pin_s;
            } else if (s_diag[si] == 0.0 && ptr[si] == ptr[si + 1]) {
                s_diag[si] = pin_s;
            }
        }
        diff_amg_p_ = DiffFormAMG(n_, std::move(ptr), std::move(col), std::move(g_off), std::move(s_diag));
        if constexpr (B == 5) {
            bsr_extract_scalar_into(bsr, 4, 4, att_buf_);
            amg_t_ = AMG(att_buf_, make_amg_opts(n_));
            has_amg_t_ = true;
        }
        if (prefer_bilu0) {
            bilu0_ = FastBlockILU0<B>(bsr, n_ <= 2048);
            use_bilu0_smoother_ = true;
        } else if (lines.max_line_len >= 2) {
            line_sm_ = LineSmoother<B>(bsr, lines);
            use_line_smoother_ = true;
        } else {
            bgs_ = BlockGaussSeidelSmoother<B>(bsr);
        }
        wk_.ensure_size(n_, n_ * B);
        diff_amg_p_.prepare_workspace(wk_.diff_amg_p);
        if constexpr (B == 5) {
            if (has_amg_t_) amg_t_.prepare_workspace(wk_.amg_t);
        }
    }

    // Optional numeric-only refresh reusing symbolic aggregation & ILU(0) sparsity.
    bool update(const BSR<B>& bsr, const std::vector<int32_t>& region) {
        if (use_aniso_diff_amg_ || bsr.n != n_ || !use_bilu0_smoother_) return false;
        bsr_ = &bsr;
        region_ = &region;
        if (use_schur_amg_) {
            bsr_build_schur_csr(bsr, region, app_buf_, inv_f0_, inv_f1_, inv_f2_, schur_mark_wk_, schur_diag_wk_);
        } else {
            bsr_extract_qimpes_into(bsr, region, wu_, wv_, ww_, app_buf_);
        }
        if (!amg_p_.update_values(app_buf_)) return false;
        if constexpr (B == 5) {
            if (has_amg_t_) {
                bsr_extract_scalar_into(bsr, 4, 4, att_buf_);
                if (!amg_t_.update_values(att_buf_)) return false;
            }
        }
        return bilu0_.update(bsr);
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const int dof = n_ * B;
        const size_t sdof = static_cast<size_t>(dof);
        if (z.size() != sdof) z.resize(sdof);
        wk_.ensure_size(n_, dof);

        if (use_aniso_diff_amg_ && use_line_smoother_) {
            // Split-sweep CPR with contiguous LineSmoother + DiffFormAMG
            std::fill(z.begin(), z.end(), 0.0);
            line_sm_.sweep(*bsr_, r, z, true, 1.0);
            std::atomic<bool> failed_lr{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_lr.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    if ((*region_)[si] != 0) {
                        wk_.rp[si] = 0.0;
                        continue;
                    }
                    double s = r[si * static_cast<size_t>(B) + 3];
                    for (int p = bsr_->row[si]; p < bsr_->row[si + 1]; ++p) {
                        const BlockMat<B>& blk = bsr_->val[static_cast<size_t>(p)];
                        const double* xj = &z[static_cast<size_t>(bsr_->col[static_cast<size_t>(p)]) * static_cast<size_t>(B)];
                        for (int c = 0; c < B; ++c) s -= blk.m[3][c] * xj[c];
                    }
                    wk_.rp[si] = s;
                } catch (...) {
                    failed_lr.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_lr.load()) throw std::runtime_error("TwoStageCPR::apply line restrict failed");
            diff_amg_p_.apply_fp32_into(wk_.rp, wk_.dp, wk_.diff_amg_p);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                if ((*region_)[si] == 0) z[si * static_cast<size_t>(B) + 3] += wk_.dp[si];
            }
            line_sm_.sweep(*bsr_, r, z, false, 1.0);
            return;
        }

        if (use_bilu0_smoother_) {
            // Symmetric pre-ILU(0) -> Q-IMPES/Schur AMG pressure (+ thermal AMG for B==5) -> post-ILU(0).
            // Uses exact identity r_corr = r1 - A_{:,3} dp (- A_{:,4} dt) to avoid a second full SpMV.
            bilu0_.apply(r, z);
            bsr_mul_local(*bsr_, z, wk_.z_loc);
            std::atomic<bool> failed_r1{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_r1.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    const size_t base = si * static_cast<size_t>(B);
                    for (int c = 0; c < B; ++c) {
                        wk_.r1[base + static_cast<size_t>(c)] = r[base + static_cast<size_t>(c)] - wk_.z_loc[base + static_cast<size_t>(c)];
                    }
                    if ((*region_)[si] != 0) {
                        wk_.rp[si] = 0.0;
                        if (use_schur_amg_) {
                            wk_.utx[si] = 0.0;
                            wk_.uty[si] = 0.0;
                            wk_.utz[si] = 0.0;
                        }
                    } else if (use_aniso_diff_amg_) {
                        wk_.rp[si] = wk_.r1[base + 3];
                    } else if (use_schur_amg_) {
                        wk_.utx[si] = wk_.r1[base + 0] * inv_f0_[si];
                        wk_.uty[si] = wk_.r1[base + 1] * inv_f1_[si];
                        wk_.utz[si] = wk_.r1[base + 2] * inv_f2_[si];
                    } else {
                        wk_.rp[si] = wk_.r1[base + 3] + wu_[si] * wk_.r1[base + 0] + wv_[si] * wk_.r1[base + 1] + ww_[si] * wk_.r1[base + 2];
                    }
                    if constexpr (B == 5) {
                        wk_.rt[si] = wk_.r1[base + 4];
                    }
                } catch (...) {
                    failed_r1.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_r1.load()) throw std::runtime_error("TwoStageCPR::apply sym restrict failed");

            if (!use_aniso_diff_amg_ && use_schur_amg_) {
                bsr_mul_row_3vec(*bsr_, 3, wk_.utx, wk_.uty, wk_.utz, wk_.dut);
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    wk_.rp[si] = ((*region_)[si] == 0) ? (wk_.r1[si * static_cast<size_t>(B) + 3] - wk_.dut[si]) : 0.0;
                }
            }

            if (use_aniso_diff_amg_) {
                diff_amg_p_.apply_fp32_into(wk_.rp, wk_.dp, wk_.diff_amg_p);
            } else {
                amg_p_.apply_fp32_into(wk_.rp, wk_.dp, wk_.amg_p, 1);
            }
            for (int i = 0; i < n_; ++i) {
                if ((*region_)[static_cast<size_t>(i)] != 0) wk_.dp[static_cast<size_t>(i)] = 0.0;
            }
            if constexpr (B == 5) {
                if (has_amg_t_) {
                    amg_t_.apply_fp32_into(wk_.rt, wk_.dt, wk_.amg_t, 1);
                    bsr_sub_two_cols_into(*bsr_, wk_.r1, wk_.dp, wk_.dt, wk_.r_corr);
                } else {
                    bsr_sub_col_into(*bsr_, wk_.r1, 3, wk_.dp, wk_.r_corr);
                }
            } else {
                bsr_sub_col_into(*bsr_, wk_.r1, 3, wk_.dp, wk_.r_corr);
            }
            bilu0_.apply(wk_.r_corr, wk_.z_loc);
            std::atomic<bool> failed_up{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_up.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    const size_t base = si * static_cast<size_t>(B);
                    for (int c = 0; c < B; ++c) z[base + static_cast<size_t>(c)] += wk_.z_loc[base + static_cast<size_t>(c)];
                    if ((*region_)[si] == 0) z[base + 3] += wk_.dp[si];
                    if constexpr (B == 5) {
                        if (has_amg_t_) z[base + 4] += wk_.dt[si];
                    }
                } catch (...) {
                    failed_up.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_up.load()) throw std::runtime_error("TwoStageCPR::apply sym combine failed");
            return;
        }

        // Isotropic Two-Stage CPR with Q-IMPES pressure AMG (+ thermal AMG for B==5),
        // direct partial-column defect update (zero full BSR SpMV!), and FastBlockILU0<B>.
        std::atomic<bool> failed_r{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_r.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                const size_t base = si * static_cast<size_t>(B);
                if ((*region_)[si] != 0) {
                    wk_.rp[si] = 0.0;
                } else {
                    wk_.rp[si] = use_aniso_diff_amg_
                        ? r[base + 3]
                        : (r[base + 3] + wu_[si] * r[base + 0] + wv_[si] * r[base + 1] + ww_[si] * r[base + 2]);
                }
                if constexpr (B == 5) {
                    wk_.rt[si] = r[base + 4];
                }
            } catch (...) {
                failed_r.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_r.load()) {
            throw std::runtime_error("TwoStageCPR::apply restriction failed in OpenMP region");
        }

        if (use_aniso_diff_amg_) {
            diff_amg_p_.apply_fp32_into(wk_.rp, wk_.dp, wk_.diff_amg_p);
        } else {
            amg_p_.apply_fp32_into(wk_.rp, wk_.dp, wk_.amg_p, 1);
        }
        if constexpr (B == 5) {
            if (has_amg_t_) {
                amg_t_.apply_fp32_into(wk_.rt, wk_.dt, wk_.amg_t, 1);
            }
        }

        // Zero solid pressure entries before column scatter.
        for (int i = 0; i < n_; ++i) {
            if ((*region_)[static_cast<size_t>(i)] != 0) wk_.dp[static_cast<size_t>(i)] = 0.0;
        }
        if constexpr (B == 5) {
            if (has_amg_t_) {
                bsr_sub_two_cols_into(*bsr_, r, wk_.dp, wk_.dt, wk_.r_corr);
            } else {
                bsr_sub_col_into(*bsr_, r, 3, wk_.dp, wk_.r_corr);
            }
        } else {
            bsr_sub_col_into(*bsr_, r, 3, wk_.dp, wk_.r_corr);
        }

        if (use_bilu0_smoother_) {
            bilu0_.apply(wk_.r_corr, wk_.z_loc);
        } else {
            bgs_.apply_sweeps(*bsr_, wk_.r_corr, wk_.z_loc, 1, 0.9);
        }

        std::atomic<bool> failed_u{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_u.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                const size_t base = si * static_cast<size_t>(B);
                for (int c = 0; c < B; ++c) {
                    z[base + static_cast<size_t>(c)] = wk_.z_loc[base + static_cast<size_t>(c)];
                }
                if ((*region_)[si] == 0) z[base + 3] += wk_.dp[si];
                if constexpr (B == 5) {
                    if (has_amg_t_) z[base + 4] += wk_.dt[si];
                }
            } catch (...) {
                failed_u.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_u.load()) {
            throw std::runtime_error("TwoStageCPR::apply combine failed in OpenMP region");
        }
    }
};

// El Ouafa et al. (2023) Block-Triangular Pressure Convection-Diffusion (PCD)
// Schur Preconditioner with direct fused BSR passes (zero CSR copies) and SGS-AMG.
template <int B>
class BlockTriangularPCD {
    struct Workspace {
        AMGWorkspace amg_ap, amg_fx, amg_fy, amg_fz, amg_ft;
        std::vector<double> rp_visc, rp_mass, rp_conv_only, rp_inert_rhs, dp_inert, dp;
        std::vector<double> rhs_t, ut, atp_dp;
        std::vector<double> rhs_x, rhs_y, rhs_z;
        std::vector<double> gpx, gpy, gpz;
        std::vector<double> ux, uy, uz;
        std::vector<double> rhs_y1, rhs_x1, rhs_z1;
        std::vector<double> c_yz, c_xy, c_xz, c_yx, c_zx, c_zy;
        // buoyantLSC workspace
        AMGWorkspace amg_sk;
        std::vector<double> lsc_r, lsc_z, lsc_vx, lsc_vy, lsc_vz;
        std::vector<double> lsc_qx, lsc_qy, lsc_qz, lsc_fx, lsc_fy, lsc_fz;
        std::vector<double> lsc_ct, lsc_t, lsc_jpp, lsc_dx, lsc_s;

        void ensure_size(int n, bool has_coriolis, bool use_lsc) {
            const size_t sn = static_cast<size_t>(n);
            auto fit = [sn](std::vector<double>& v) {
                if (v.size() != sn) v.resize(sn);
            };
            fit(rp_visc); fit(rp_mass); fit(rp_conv_only); fit(rp_inert_rhs); fit(dp_inert); fit(dp);
            if constexpr (B == 5) {
                fit(rhs_t); fit(ut); fit(atp_dp);
            }
            fit(rhs_x); fit(rhs_y); fit(rhs_z);
            fit(gpx); fit(gpy); fit(gpz);
            fit(ux); fit(uy); fit(uz);
            if (has_coriolis) {
                fit(rhs_y1); fit(rhs_x1); fit(rhs_z1);
                fit(c_yz); fit(c_xy); fit(c_xz); fit(c_yx); fit(c_zx); fit(c_zy);
            }
            if (use_lsc) {
                fit(lsc_r); fit(lsc_z); fit(lsc_vx); fit(lsc_vy); fit(lsc_vz);
                fit(lsc_qx); fit(lsc_qy); fit(lsc_qz); fit(lsc_fx); fit(lsc_fy); fit(lsc_fz);
                fit(lsc_ct); fit(lsc_t); fit(lsc_jpp); fit(lsc_dx); fit(lsc_s);
            }
        }
    };

    const BSR<B>* bsr_ = nullptr;
    const FvmMeshLayout* mesh_ = nullptr;
    const std::vector<int32_t>* region_ = nullptr;
    int n_ = 0;
    double rho_ = 1.0;
    double mu_ = 1e-3;
    std::vector<double> dtau_;
    PressureAnchorState pa_{};
    bool use_buoyant_lsc_ = false;
    Vec3 gravity_{};
    std::vector<double> k_iso_, k_sg_;

    CSR<double> f_buf_;
    AMG amg_ap_;
    AMG amg_sk_;
    AMG amg_fx_, amg_fy_, amg_fz_, amg_ft_;
    CSR<double> np_op_;
    bool has_coriolis_ = false;
    mutable Workspace wk_;

    static AMGOptions make_amg_opts(int n) noexcept {
        AMGOptions opts;
        opts.chebyshev_smoother = true;
        opts.sgs_smoother = (n <= 4096);
        opts.min_coarse = 48;
        return opts;
    }

    void apply_buoyant_mobility_vec(
        const std::vector<double>& gx,
        const std::vector<double>& gy,
        const std::vector<double>& gz,
        std::vector<double>& vx,
        std::vector<double>& vy,
        std::vector<double>& vz
    ) const {
        const Vec3 g = gravity_;
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                if ((*region_)[si] != 0) {
                    vx[si] = 0.0; vy[si] = 0.0; vz[si] = 0.0;
                    continue;
                }
                const double s = k_iso_[si] / std::max(mesh_->volume[si], 1e-30);
                const double gd = g.x * gx[si] + g.y * gy[si] + g.z * gz[si];
                const double c = k_sg_[si] * gd;
                vx[si] = s * (gx[si] + g.x * c);
                vy[si] = s * (gy[si] + g.y * c);
                vz[si] = s * (gz[si] + g.z * c);
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) throw std::runtime_error("BlockTriangularPCD mobility failed");
    }

public:
    BlockTriangularPCD() = default;

    BlockTriangularPCD(
        const BSR<B>& bsr,
        const FvmMeshLayout& mesh,
        const SparsityMap& sp,
        const std::vector<int32_t>& region,
        const std::vector<double>& face_mass,
        const std::vector<double>& dtau_cell,
        const PatchMap& pm,
        double rho,
        double mu,
        const PressureAnchorState& pa,
        const std::vector<Vec3>* grad_t = nullptr,
        double beta_thermal = 0.0,
        double cp = 0.0,
        Vec3 gravity = Vec3{}
    ) : bsr_(&bsr), mesh_(&mesh), region_(&region), n_(bsr.n), rho_(rho), mu_(mu),
        dtau_(dtau_cell), pa_(pa), gravity_(gravity) {
        const AMGOptions opts = make_amg_opts(n_);
        bsr_extract_scalar_into(bsr, 0, 0, f_buf_);
        amg_fx_ = AMG(f_buf_, opts);
        bsr_extract_scalar_into(bsr, 1, 1, f_buf_);
        amg_fy_ = AMG(f_buf_, opts);
        bsr_extract_scalar_into(bsr, 2, 2, f_buf_);
        amg_fz_ = AMG(f_buf_, opts);
        if constexpr (B == 5) {
            bsr_extract_scalar_into(bsr, 4, 4, f_buf_);
            amg_ft_ = AMG(f_buf_, opts);
        }
        has_coriolis_ = bsr_has_coriolis(bsr);

        if constexpr (B == 5) {
            if (std::abs(beta_thermal) > 0.0 && grad_t != nullptr &&
                static_cast<int>(grad_t->size()) == n_ && cp > 0.0) {
                use_buoyant_lsc_ = true;
            }
        }

        if (use_buoyant_lsc_) {
            const double g2 = dot(gravity_, gravity_);
            k_iso_.assign(static_cast<size_t>(n_), 0.0);
            k_sg_.assign(static_cast<size_t>(n_), 0.0);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                if (region[si] != 0) continue;
                const auto& dblk = bsr.val[static_cast<size_t>(bsr.diag_pos[si])];
                const double vol = std::max(mesh.volume[si], 1e-30);
                const double au = std::max((std::abs(dblk.m[0][0]) + std::abs(dblk.m[1][1]) + std::abs(dblk.m[2][2])) / 3.0, 1e-30);
                double aT = 1.0;
                if constexpr (B == 5) {
                    aT = std::max(std::abs(dblk.m[4][4]), 1e-30);
                }
                const double gT = dot(gravity_, (*grad_t)[si]);
                const double sigma = (rho_ * beta_thermal * vol) * (rho_ * cp * vol) / (au * aT);
                const double r_stab = std::max(0.0, -sigma * gT);
                k_iso_[si] = vol / au;
                k_sg_[si] = (g2 > 0.0) ? (-r_stab / ((1.0 + r_stab) * g2)) : 0.0;
            }

            CSR<double> sk_mat = sp.create_zero_matrix();
            double sum_fluid_sk = 0.0;
            int cnt_fluid_sk = 0;
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                    sk_mat.val[static_cast<size_t>(sp.diag_pos[si])] = 1.0;
                    continue;
                }
                double diag_sk = 0.0;
                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(i, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const int64_t f = mesh.cell_faces.faces[sk];
                    const size_t sf = static_cast<size_t>(f);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    const int64_t other = (pn == i) ? nb : pn;
                    const Vec3 s_f = mesh.farea(f);
                    const double sg = dot(s_f, gravity_);
                    const double s2 = dot(s_f, s_f);
                    const double alpha_over_s2 = mesh.faces.alpha[sf] / std::max(s2, 1e-30);
                    auto nKn = [&](size_t ci) -> double {
                        return k_iso_[ci] * (s2 + k_sg_[ci] * sg * sg);
                    };
                    if (other >= 0 && region[static_cast<size_t>(other)] == 0) {
                        const size_t so = static_cast<size_t>(other);
                        const double beta_pn = mesh.faces.beta[sf];
                        const double w_self = (pn == i) ? (1.0 - beta_pn) : beta_pn;
                        const double w_other = 1.0 - w_self;
                        const double cond = rho_ * (w_self * nKn(si) + w_other * nKn(so)) * alpha_over_s2;
                        diag_sk += cond;
                        sk_mat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])] -= cond;
                    } else if (other < 0) {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                            diag_sk += rho_ * nKn(si) * alpha_over_s2;
                        }
                    }
                }
                const double d_final = std::max(diag_sk, 1e-24);
                sk_mat.val[static_cast<size_t>(sp.diag_pos[si])] = d_final;
                sum_fluid_sk += d_final;
                ++cnt_fluid_sk;
            }
            const double pin_diag = (cnt_fluid_sk > 0) ? (sum_fluid_sk / cnt_fluid_sk) : 1.0;
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                    sk_mat.val[static_cast<size_t>(sp.diag_pos[si])] = pin_diag;
                }
            }
            if (pa.any_anchor) {
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    if (region[si] != 0 || pa.is_anchor[si] != 0) continue;
                    int64_t r0 = 0, r1 = 0;
                    mesh.cell_faces.row_bounds(i, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                        const size_t sf = static_cast<size_t>(f);
                        const int64_t other = (mesh.faces.owner[sf] == i) ? mesh.faces.neighbor[sf] : mesh.faces.owner[sf];
                        if (other >= 0 && pa.is_anchor[static_cast<size_t>(other)] != 0) {
                            sk_mat.val[static_cast<size_t>(sp.cell_face_csr_pos[static_cast<size_t>(k)])] = 0.0;
                        }
                    }
                }
            }
            amg_sk_ = AMG(sk_mat, opts);
        } else {
            CSR<double> ap_lap = sp.create_zero_matrix();
            np_op_ = sp.create_zero_matrix();
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                    ap_lap.val[static_cast<size_t>(sp.diag_pos[si])] = 1.0;
                    continue;
                }
                double diag_ap = 0.0;
                double diag_np = 0.0;
                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(i, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const int64_t f = mesh.cell_faces.faces[sk];
                    const size_t sf = static_cast<size_t>(f);
                    const double sign = static_cast<double>(mesh.cell_faces.signs[sk]);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    const int64_t other = (pn == i) ? nb : pn;
                    const double vdot = sign * face_mass[sf] / std::max(rho_, 1e-30);
                    if (other >= 0 && region[static_cast<size_t>(other)] == 0) {
                        const double cond = (mesh.faces.alpha[sf] / std::max(rho_, 1e-30));
                        diag_ap += cond;
                        const size_t opos = static_cast<size_t>(sp.cell_face_csr_pos[sk]);
                        if (!(pa.any_anchor && pa.is_anchor[static_cast<size_t>(other)] != 0)) {
                            ap_lap.val[opos] -= cond;
                        }
                        diag_np += std::max(vdot, 0.0);
                        np_op_.val[opos] += std::min(vdot, 0.0);
                    } else if (other < 0) {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                            diag_ap += (mesh.faces.alpha[sf] / std::max(rho_, 1e-30));
                        }
                        diag_np += std::max(vdot, 0.0);
                    }
                }
                ap_lap.val[static_cast<size_t>(sp.diag_pos[si])] = std::max(diag_ap, 1e-24);
                np_op_.val[static_cast<size_t>(sp.diag_pos[si])] = diag_np;
            }
            amg_ap_ = AMG(ap_lap, opts);
        }

        wk_.ensure_size(n_, has_coriolis_, use_buoyant_lsc_);
        if (use_buoyant_lsc_) amg_sk_.prepare_workspace(wk_.amg_sk);
        else amg_ap_.prepare_workspace(wk_.amg_ap);
        amg_fx_.prepare_workspace(wk_.amg_fx);
        amg_fy_.prepare_workspace(wk_.amg_fy);
        amg_fz_.prepare_workspace(wk_.amg_fz);
        if constexpr (B == 5) amg_ft_.prepare_workspace(wk_.amg_ft);
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const size_t sdof = static_cast<size_t>(n_) * static_cast<size_t>(B);
        if (z.size() != sdof) z.resize(sdof);
        wk_.ensure_size(n_, has_coriolis_, use_buoyant_lsc_);

        if (use_buoyant_lsc_) {
            // Stage 1: buoyantLSC Schur complement S^-1 = S_K^-1 [ J_pp - D K Fhat K G ] S_K^-1
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                const bool skip = ((*region_)[si] != 0) || (pa_.any_anchor && pa_.is_anchor[si] != 0);
                wk_.lsc_r[si] = skip ? 0.0 : r[si * static_cast<size_t>(B) + 3];
            }
            amg_sk_.apply_fp32_into(wk_.lsc_r, wk_.lsc_z, wk_.amg_sk, 1);
            if (pa_.any_anchor) {
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    if ((*region_)[si] != 0 || pa_.is_anchor[si] != 0) wk_.lsc_z[si] = 0.0;
                }
            }

            bsr_mul_col_3vec(*bsr_, 3, wk_.lsc_z, wk_.gpx, wk_.gpy, wk_.gpz);
            apply_buoyant_mobility_vec(wk_.gpx, wk_.gpy, wk_.gpz, wk_.lsc_vx, wk_.lsc_vy, wk_.lsc_vz);
            bsr_mul_mom_3x3(*bsr_, has_coriolis_, wk_.lsc_vx, wk_.lsc_vy, wk_.lsc_vz, wk_.lsc_fx, wk_.lsc_fy, wk_.lsc_fz);
            if constexpr (B == 5) {
                bsr_mul_row_3vec(*bsr_, 4, wk_.lsc_vx, wk_.lsc_vy, wk_.lsc_vz, wk_.lsc_ct);
                amg_ft_.apply_fp32_into(wk_.lsc_ct, wk_.lsc_t, wk_.amg_ft, 1);
                bsr_mul_col_3vec(*bsr_, 4, wk_.lsc_t, wk_.gpx, wk_.gpy, wk_.gpz);
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    wk_.lsc_fx[si] -= wk_.gpx[si];
                    wk_.lsc_fy[si] -= wk_.gpy[si];
                    wk_.lsc_fz[si] -= wk_.gpz[si];
                }
            }
            apply_buoyant_mobility_vec(wk_.lsc_fx, wk_.lsc_fy, wk_.lsc_fz, wk_.lsc_qx, wk_.lsc_qy, wk_.lsc_qz);
            bsr_mul_scalar(*bsr_, 3, 3, wk_.lsc_z, wk_.lsc_jpp);
            bsr_mul_row_3vec(*bsr_, 3, wk_.lsc_qx, wk_.lsc_qy, wk_.lsc_qz, wk_.lsc_dx);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                const bool skip = ((*region_)[si] != 0) || (pa_.any_anchor && pa_.is_anchor[si] != 0);
                wk_.lsc_s[si] = skip ? 0.0 : (wk_.lsc_jpp[si] - wk_.lsc_dx[si]);
            }
            amg_sk_.apply_fp32_into(wk_.lsc_s, wk_.dp, wk_.amg_sk, 1);
            if (pa_.any_anchor) {
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    if ((*region_)[si] != 0 || pa_.is_anchor[si] != 0) wk_.dp[si] = 0.0;
                }
            }

            if constexpr (B == 5) {
                bsr_mul_scalar(*bsr_, 4, 3, wk_.dp, wk_.atp_dp);
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    wk_.rhs_t[si] = r[si * static_cast<size_t>(B) + 4] - wk_.atp_dp[si];
                }
                amg_ft_.apply_fp32_into(wk_.rhs_t, wk_.ut, wk_.amg_ft, 1);
            }
        } else {
            const double inv_rho = 1.0 / std::max(rho_, 1e-30);
            std::atomic<bool> failed_1{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_1.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    if ((*region_)[si] != 0) {
                        wk_.rp_visc[si] = 0.0;
                        wk_.rp_mass[si] = 0.0;
                    } else {
                        const double vol = std::max(mesh_->volume[si], 1e-30);
                        const double zp_i = r[si * static_cast<size_t>(B) + 3] * inv_rho;
                        wk_.rp_visc[si] = (mu_ / vol) * zp_i;
                        wk_.rp_mass[si] = zp_i / vol;
                    }
                } catch (...) {
                    failed_1.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_1.load()) throw std::runtime_error("BlockTriangularPCD::apply pressure prep failed");

            np_op_.multiply_into(wk_.rp_mass, wk_.rp_conv_only);

            std::atomic<bool> failed_2{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_2.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    if ((*region_)[si] != 0) {
                        wk_.rp_inert_rhs[si] = 0.0;
                    } else {
                        const double zp_i = r[si * static_cast<size_t>(B) + 3] * inv_rho;
                        const double inv_dtau = (dtau_[si] < 1e20) ? (1.0 / std::max(dtau_[si], 1e-30)) : 0.0;
                        wk_.rp_inert_rhs[si] = wk_.rp_conv_only[si] + inv_dtau * zp_i;
                    }
                } catch (...) {
                    failed_2.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_2.load()) throw std::runtime_error("BlockTriangularPCD::apply pressure rhs failed");

            amg_ap_.apply_fp32_into(wk_.rp_inert_rhs, wk_.dp_inert, wk_.amg_ap, 1);

            std::atomic<bool> failed_3{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_3.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    const bool skip = ((*region_)[si] != 0) || (pa_.any_anchor && pa_.is_anchor[si] != 0);
                    wk_.dp[si] = skip ? 0.0 : (wk_.dp_inert[si] + wk_.rp_visc[si]);
                    if constexpr (B == 5) wk_.rhs_t[si] = r[si * static_cast<size_t>(B) + 4];
                } catch (...) {
                    failed_3.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_3.load()) throw std::runtime_error("BlockTriangularPCD::apply pressure update failed");

            if constexpr (B == 5) {
                amg_ft_.apply_fp32_into(wk_.rhs_t, wk_.ut, wk_.amg_ft, 1);
            }
        }

        // Single fused pass: rhs_u = r_u - A^{up} dp (- A^{uT} ut)
        bsr_sub_cols_pt_3vec(*bsr_, r, wk_.dp, (B == 5) ? &wk_.ut : nullptr, wk_.rhs_x, wk_.rhs_y, wk_.rhs_z);

        amg_fz_.apply_fp32_into(wk_.rhs_z, wk_.uz, wk_.amg_fz, 1);
        if (has_coriolis_) {
            bsr_mul_scalar(*bsr_, 1, 2, wk_.uz, wk_.c_yz);
            for (int i = 0; i < n_; ++i) wk_.rhs_y1[static_cast<size_t>(i)] = wk_.rhs_y[static_cast<size_t>(i)] - wk_.c_yz[static_cast<size_t>(i)];
            amg_fy_.apply_fp32_into(wk_.rhs_y1, wk_.uy, wk_.amg_fy, 1);

            bsr_mul_scalar(*bsr_, 0, 1, wk_.uy, wk_.c_xy);
            bsr_mul_scalar(*bsr_, 0, 2, wk_.uz, wk_.c_xz);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                wk_.rhs_x1[si] = wk_.rhs_x[si] - (wk_.c_xy[si] + wk_.c_xz[si]);
            }
            amg_fx_.apply_fp32_into(wk_.rhs_x1, wk_.ux, wk_.amg_fx, 1);

            bsr_mul_scalar(*bsr_, 1, 0, wk_.ux, wk_.c_yx);
            bsr_mul_scalar(*bsr_, 1, 2, wk_.uz, wk_.c_yz);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                wk_.rhs_y1[si] = wk_.rhs_y[si] - wk_.c_yx[si] - wk_.c_yz[si];
            }
            amg_fy_.apply_fp32_into(wk_.rhs_y1, wk_.uy, wk_.amg_fy, 1);

            bsr_mul_scalar(*bsr_, 2, 0, wk_.ux, wk_.c_zx);
            bsr_mul_scalar(*bsr_, 2, 1, wk_.uy, wk_.c_zy);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                wk_.rhs_z1[si] = wk_.rhs_z[si] - wk_.c_zx[si] - wk_.c_zy[si];
            }
            amg_fz_.apply_fp32_into(wk_.rhs_z1, wk_.uz, wk_.amg_fz, 1);
        } else {
            amg_fy_.apply_fp32_into(wk_.rhs_y, wk_.uy, wk_.amg_fy, 1);
            amg_fx_.apply_fp32_into(wk_.rhs_x, wk_.ux, wk_.amg_fx, 1);
        }

        if (use_buoyant_lsc_) {
            if constexpr (B == 5) {
                bsr_mul_row_3vec(*bsr_, 4, wk_.ux, wk_.uy, wk_.uz, wk_.lsc_ct);
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    wk_.lsc_ct[si] = wk_.rhs_t[si] - wk_.lsc_ct[si];
                }
                amg_ft_.apply_fp32_into(wk_.lsc_ct, wk_.ut, wk_.amg_ft, 1);
            }
        }

        std::atomic<bool> failed_out{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_out.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                const size_t base = si * static_cast<size_t>(B);
                z[base + 0] = wk_.ux[si];
                z[base + 1] = wk_.uy[si];
                z[base + 2] = wk_.uz[si];
                z[base + 3] = wk_.dp[si];
                if constexpr (B == 5) z[base + 4] = wk_.ut[si];
            } catch (...) {
                failed_out.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_out.load()) throw std::runtime_error("BlockTriangularPCD::apply scatter failed");
    }
};

// Reuses the segregated 2.5A momentum + Rhie-Chow pressure AMG solve as a right
// preconditioner P_SIMPLE^{-1} inside outer Matrix-Free JFNK FGMRES.
class SimpleRightPreconditioner {
    struct Workspace {
        AMGWorkspace amg_u, amg_p;
        std::vector<double> rx, ry, rz, rp;
        std::vector<double> ux, uy, uz;
        std::vector<double> div_u;
        std::vector<double> p_rhs, dp;
        std::vector<double> gpx, gpy, gpz;

        void ensure_size(int n) {
            const size_t sn = static_cast<size_t>(n);
            auto fit = [sn](std::vector<double>& v) {
                if (v.size() != sn) v.resize(sn);
            };
            fit(rx); fit(ry); fit(rz); fit(rp);
            fit(ux); fit(uy); fit(uz);
            fit(div_u);
            fit(p_rhs); fit(dp);
            fit(gpx); fit(gpy); fit(gpz);
        }
    };

    const BSR<4>* bsr_ = nullptr;
    const FvmMeshLayout* mesh_ = nullptr;
    const std::vector<int32_t>* region_ = nullptr;
    int n_ = 0;
    double rho_ = 1.0;
    PressureAnchorState pa_{};

    CSR<double> f_mat_;
    AMG amg_u_;
    AMG amg_p_;
    std::vector<double> a_diag_;
    mutable Workspace wk_;

public:
    SimpleRightPreconditioner() = default;

    SimpleRightPreconditioner(
        const BSR<4>& picard_bsr,
        const FvmMeshLayout& mesh,
        const SparsityMap& sp,
        const std::vector<int32_t>& region,
        const PatchMap& pm,
        double rho,
        const PressureAnchorState& pa
    ) : bsr_(&picard_bsr), mesh_(&mesh), region_(&region), n_(picard_bsr.n), rho_(rho), pa_(pa) {
        AMGOptions opts;
        opts.chebyshev_smoother = true;
        opts.sgs_smoother = (n_ <= 4096);
        opts.min_coarse = 48;

        bsr_extract_scalar_into(picard_bsr, 0, 0, f_mat_);
        amg_u_ = AMG(f_mat_, opts);
        a_diag_.assign(static_cast<size_t>(n_), 1.0);
        for (int i = 0; i < n_; ++i) {
            const double d = f_mat_.val[static_cast<size_t>(sp.diag_pos[static_cast<size_t>(i)])];
            a_diag_[static_cast<size_t>(i)] = (std::abs(d) > 1e-24) ? d : 1.0;
        }

        CSR<double> ap_mat = sp.create_zero_matrix();
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0 || (pa_.any_anchor && pa_.is_anchor[si] != 0)) {
                ap_mat.val[static_cast<size_t>(sp.diag_pos[si])] = 1.0;
                continue;
            }
            const double d_i = mesh.volume[si] / a_diag_[si];
            double diag_sum = 0.0;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;
                if (other >= 0 && region[static_cast<size_t>(other)] == 0) {
                    const double d_o = mesh.volume[static_cast<size_t>(other)] / a_diag_[static_cast<size_t>(other)];
                    const double beta = mesh.faces.beta[sf];
                    const double d_f = (pn == i) ? ((1.0 - beta) * d_i + beta * d_o) : ((1.0 - beta) * d_o + beta * d_i);
                    const double coeff = rho_ * d_f * mesh.faces.alpha[sf];
                    diag_sum += coeff;
                    if (!(pa_.any_anchor && pa_.is_anchor[static_cast<size_t>(other)] != 0)) {
                        ap_mat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])] -= coeff;
                    }
                } else if (other < 0) {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                        diag_sum += rho_ * d_i * mesh.faces.alpha[sf];
                    }
                }
            }
            ap_mat.val[static_cast<size_t>(sp.diag_pos[si])] = std::max(diag_sum, 1e-24);
        }
        amg_p_ = AMG(ap_mat, opts);

        wk_.ensure_size(n_);
        amg_u_.prepare_workspace(wk_.amg_u);
        amg_p_.prepare_workspace(wk_.amg_p);
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const size_t sdof = static_cast<size_t>(n_) * 4;
        if (z.size() != sdof) z.resize(sdof);
        wk_.ensure_size(n_);

        std::atomic<bool> failed_1{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_1.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                wk_.rx[si] = r[si * 4 + 0];
                wk_.ry[si] = r[si * 4 + 1];
                wk_.rz[si] = r[si * 4 + 2];
                wk_.rp[si] = r[si * 4 + 3];
            } catch (...) {
                failed_1.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_1.load()) throw std::runtime_error("SimpleRightPreconditioner::apply unpack failed");

        amg_u_.apply_fp32_into(wk_.rx, wk_.ux, wk_.amg_u, 1);
        amg_u_.apply_fp32_into(wk_.ry, wk_.uy, wk_.amg_u, 1);
        amg_u_.apply_fp32_into(wk_.rz, wk_.uz, wk_.amg_u, 1);

        bsr_mul_row_3vec(*bsr_, 3, wk_.ux, wk_.uy, wk_.uz, wk_.div_u);

        std::atomic<bool> failed_2{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_2.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                wk_.p_rhs[si] = ((*region_)[si] != 0 || (pa_.any_anchor && pa_.is_anchor[si] != 0))
                    ? 0.0
                    : (wk_.rp[si] - wk_.div_u[si]);
            } catch (...) {
                failed_2.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_2.load()) throw std::runtime_error("SimpleRightPreconditioner::apply p_rhs failed");

        amg_p_.apply_fp32_into(wk_.p_rhs, wk_.dp, wk_.amg_p, 1);
        bsr_mul_col_3vec(*bsr_, 3, wk_.dp, wk_.gpx, wk_.gpy, wk_.gpz);

        std::atomic<bool> failed_3{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_3.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                if ((*region_)[si] != 0) {
                    z[si * 4 + 0] = 0.0;
                    z[si * 4 + 1] = 0.0;
                    z[si * 4 + 2] = 0.0;
                    z[si * 4 + 3] = 0.0;
                } else {
                    const double inv_a = 1.0 / a_diag_[si];
                    z[si * 4 + 0] = wk_.ux[si] - inv_a * wk_.gpx[si];
                    z[si * 4 + 1] = wk_.uy[si] - inv_a * wk_.gpy[si];
                    z[si * 4 + 2] = wk_.uz[si] - inv_a * wk_.gpz[si];
                    z[si * 4 + 3] = wk_.dp[si];
                }
            } catch (...) {
                failed_3.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_3.load()) throw std::runtime_error("SimpleRightPreconditioner::apply scatter failed");
    }
};

} // namespace cfd_solver::linear
