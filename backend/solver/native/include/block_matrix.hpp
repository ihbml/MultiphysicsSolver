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

#if defined(__AVX2__)
#include <immintrin.h>
#define CFD_BM_AVX2 1
#else
#define CFD_BM_AVX2 0
#endif

namespace cfd_solver::linear {

// Keep BlockMat<4> 64-byte aligned (128B exact, 32B-aligned rows for AVX2 aligned loads).
// Avoid 56B/block padding on BlockMat<5> (200B exact instead of 256B, ~22% less bandwidth & no C4324).
template <int B>
struct alignas((B == 4) ? 64 : alignof(double)) BlockMat {
    double m[B][B]{};

    void set_zero() noexcept {
#if CFD_BM_AVX2
        if constexpr (B == 4) {
            const __m256d z = _mm256_setzero_pd();
            _mm256_store_pd(m[0], z);
            _mm256_store_pd(m[1], z);
            _mm256_store_pd(m[2], z);
            _mm256_store_pd(m[3], z);
        } else {
            for (int r = 0; r < B; ++r) {
                for (int c = 0; c < B; ++c) m[r][c] = 0.0;
            }
        }
#else
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) m[r][c] = 0.0;
        }
#endif
    }

    void set_identity(double scale = 1.0) noexcept {
        set_zero();
        for (int i = 0; i < B; ++i) m[i][i] = scale;
    }

    void add_scaled(const BlockMat<B>& other, double s) noexcept {
#if CFD_BM_AVX2
        if constexpr (B == 4) {
            const __m256d vs = _mm256_set1_pd(s);
            for (int r = 0; r < 4; ++r) {
                const __m256d dst = _mm256_load_pd(m[r]);
                const __m256d src = _mm256_load_pd(other.m[r]);
                _mm256_store_pd(m[r], _mm256_add_pd(dst, _mm256_mul_pd(vs, src)));
            }
        } else if constexpr (B == 5) {
            const __m256d vs = _mm256_set1_pd(s);
            for (int r = 0; r < 5; ++r) {
                const __m256d dst = _mm256_loadu_pd(m[r]);
                const __m256d src = _mm256_loadu_pd(other.m[r]);
                _mm256_storeu_pd(m[r], _mm256_add_pd(dst, _mm256_mul_pd(vs, src)));
                m[r][4] += s * other.m[r][4];
            }
        } else {
            for (int r = 0; r < B; ++r) {
                for (int c = 0; c < B; ++c) m[r][c] += s * other.m[r][c];
            }
        }
#else
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) m[r][c] += s * other.m[r][c];
        }
#endif
    }

    double frobenius_norm_sq() const noexcept {
#if CFD_BM_AVX2
        if constexpr (B == 4) {
            __m256d acc = _mm256_setzero_pd();
            for (int r = 0; r < 4; ++r) {
                const __m256d v = _mm256_load_pd(m[r]);
                acc = _mm256_add_pd(acc, _mm256_mul_pd(v, v));
            }
            const __m128d lo = _mm256_castpd256_pd128(acc);
            const __m128d hi = _mm256_extractf128_pd(acc, 1);
            const __m128d s = _mm_add_pd(lo, hi);
            return _mm_cvtsd_f64(_mm_add_sd(s, _mm_unpackhi_pd(s, s)));
        } else {
            double acc = 0.0;
            for (int r = 0; r < B; ++r) {
                for (int c = 0; c < B; ++c) acc += m[r][c] * m[r][c];
            }
            return acc;
        }
#else
        double acc = 0.0;
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) acc += m[r][c] * m[r][c];
        }
        return acc;
#endif
    }
};

namespace block_detail {

#if CFD_BM_AVX2
inline double hsum256(__m256d v) noexcept {
    const __m128d hi = _mm256_extractf128_pd(v, 1);
    const __m128d lo = _mm256_castpd256_pd128(v);
    const __m128d s = _mm_add_pd(lo, hi);
    return _mm_cvtsd_f64(_mm_add_sd(s, _mm_unpackhi_pd(s, s)));
}
#endif

// Register-resident accumulator for row-major B x B block matvec sums (zero hadd in inner k loop).
template <int B>
struct BlockAcc {
    double s[B]{};

    void zero() noexcept {
        for (int r = 0; r < B; ++r) s[r] = 0.0;
    }

    void accum_add(const BlockMat<B>& blk, const double* xj) noexcept {
        for (int r = 0; r < B; ++r) {
            double v = 0.0;
            for (int c = 0; c < B; ++c) v += blk.m[r][c] * xj[c];
            s[r] += v;
        }
    }

    void finalize(double out[B]) const noexcept {
        for (int r = 0; r < B; ++r) out[r] = s[r];
    }

    void finalize_sub(const double rhs[B], double out[B]) const noexcept {
        for (int r = 0; r < B; ++r) out[r] = rhs[r] - s[r];
    }
};

#if CFD_BM_AVX2
template <>
struct BlockAcc<4> {
    __m256d a0, a1, a2, a3;

    void zero() noexcept {
        const __m256d z = _mm256_setzero_pd();
        a0 = z; a1 = z; a2 = z; a3 = z;
    }

    void accum_add(const BlockMat<4>& blk, const double* xj) noexcept {
        const __m256d xv = _mm256_loadu_pd(xj);
        a0 = _mm256_add_pd(a0, _mm256_mul_pd(_mm256_load_pd(blk.m[0]), xv));
        a1 = _mm256_add_pd(a1, _mm256_mul_pd(_mm256_load_pd(blk.m[1]), xv));
        a2 = _mm256_add_pd(a2, _mm256_mul_pd(_mm256_load_pd(blk.m[2]), xv));
        a3 = _mm256_add_pd(a3, _mm256_mul_pd(_mm256_load_pd(blk.m[3]), xv));
    }

    __m256d finalize_vec() const noexcept {
        const __m256d s01 = _mm256_hadd_pd(a0, a1);
        const __m256d s23 = _mm256_hadd_pd(a2, a3);
        const __m256d lo = _mm256_permute2f128_pd(s01, s23, 0x20);
        const __m256d hi = _mm256_permute2f128_pd(s01, s23, 0x31);
        return _mm256_add_pd(lo, hi);
    }

    void finalize(double out[4]) const noexcept {
        _mm256_storeu_pd(out, finalize_vec());
    }

    void finalize_sub(const double rhs[4], double out[4]) const noexcept {
        _mm256_storeu_pd(out, _mm256_sub_pd(_mm256_loadu_pd(rhs), finalize_vec()));
    }
};

template <>
struct BlockAcc<5> {
    __m256d a0, a1, a2, a3, a4;
    double s0, s1, s2, s3, s4;

    void zero() noexcept {
        const __m256d z = _mm256_setzero_pd();
        a0 = z; a1 = z; a2 = z; a3 = z; a4 = z;
        s0 = 0.0; s1 = 0.0; s2 = 0.0; s3 = 0.0; s4 = 0.0;
    }

    void accum_add(const BlockMat<5>& blk, const double* xj) noexcept {
        const __m256d xv = _mm256_loadu_pd(xj);
        const double x4 = xj[4];
        a0 = _mm256_add_pd(a0, _mm256_mul_pd(_mm256_loadu_pd(blk.m[0]), xv)); s0 += blk.m[0][4] * x4;
        a1 = _mm256_add_pd(a1, _mm256_mul_pd(_mm256_loadu_pd(blk.m[1]), xv)); s1 += blk.m[1][4] * x4;
        a2 = _mm256_add_pd(a2, _mm256_mul_pd(_mm256_loadu_pd(blk.m[2]), xv)); s2 += blk.m[2][4] * x4;
        a3 = _mm256_add_pd(a3, _mm256_mul_pd(_mm256_loadu_pd(blk.m[3]), xv)); s3 += blk.m[3][4] * x4;
        a4 = _mm256_add_pd(a4, _mm256_mul_pd(_mm256_loadu_pd(blk.m[4]), xv)); s4 += blk.m[4][4] * x4;
    }

    void finalize(double out[5]) const noexcept {
        const __m256d s01 = _mm256_hadd_pd(a0, a1);
        const __m256d s23 = _mm256_hadd_pd(a2, a3);
        const __m256d lo = _mm256_permute2f128_pd(s01, s23, 0x20);
        const __m256d hi = _mm256_permute2f128_pd(s01, s23, 0x31);
        const __m256d v03 = _mm256_add_pd(_mm256_add_pd(lo, hi), _mm256_setr_pd(s0, s1, s2, s3));
        _mm256_storeu_pd(out, v03);
        out[4] = hsum256(a4) + s4;
    }

    void finalize_sub(const double rhs[5], double out[5]) const noexcept {
        const __m256d s01 = _mm256_hadd_pd(a0, a1);
        const __m256d s23 = _mm256_hadd_pd(a2, a3);
        const __m256d lo = _mm256_permute2f128_pd(s01, s23, 0x20);
        const __m256d hi = _mm256_permute2f128_pd(s01, s23, 0x31);
        const __m256d v03 = _mm256_add_pd(_mm256_add_pd(lo, hi), _mm256_setr_pd(s0, s1, s2, s3));
        _mm256_storeu_pd(out, _mm256_sub_pd(_mm256_loadu_pd(rhs), v03));
        out[4] = rhs[4] - (hsum256(a4) + s4);
    }
};
#endif

template <int B>
inline void matvec_set(const BlockMat<B>& mat, const double* x, double* y) noexcept {
#if CFD_BM_AVX2
    if constexpr (B == 4) {
        const __m256d xv = _mm256_loadu_pd(x);
        const __m256d p0 = _mm256_mul_pd(_mm256_load_pd(mat.m[0]), xv);
        const __m256d p1 = _mm256_mul_pd(_mm256_load_pd(mat.m[1]), xv);
        const __m256d p2 = _mm256_mul_pd(_mm256_load_pd(mat.m[2]), xv);
        const __m256d p3 = _mm256_mul_pd(_mm256_load_pd(mat.m[3]), xv);
        const __m256d s01 = _mm256_hadd_pd(p0, p1);
        const __m256d s23 = _mm256_hadd_pd(p2, p3);
        const __m256d lo = _mm256_permute2f128_pd(s01, s23, 0x20);
        const __m256d hi = _mm256_permute2f128_pd(s01, s23, 0x31);
        _mm256_storeu_pd(y, _mm256_add_pd(lo, hi));
    } else if constexpr (B == 5) {
        const __m256d xv = _mm256_loadu_pd(x);
        const double x4 = x[4];
        const __m256d p0 = _mm256_mul_pd(_mm256_loadu_pd(mat.m[0]), xv);
        const __m256d p1 = _mm256_mul_pd(_mm256_loadu_pd(mat.m[1]), xv);
        const __m256d p2 = _mm256_mul_pd(_mm256_loadu_pd(mat.m[2]), xv);
        const __m256d p3 = _mm256_mul_pd(_mm256_loadu_pd(mat.m[3]), xv);
        const __m256d p4 = _mm256_mul_pd(_mm256_loadu_pd(mat.m[4]), xv);
        const __m256d s01 = _mm256_hadd_pd(p0, p1);
        const __m256d s23 = _mm256_hadd_pd(p2, p3);
        const __m256d lo = _mm256_permute2f128_pd(s01, s23, 0x20);
        const __m256d hi = _mm256_permute2f128_pd(s01, s23, 0x31);
        const __m256d tail = _mm256_mul_pd(
            _mm256_setr_pd(mat.m[0][4], mat.m[1][4], mat.m[2][4], mat.m[3][4]),
            _mm256_set1_pd(x4)
        );
        _mm256_storeu_pd(y, _mm256_add_pd(_mm256_add_pd(lo, hi), tail));
        y[4] = hsum256(p4) + mat.m[4][4] * x4;
    } else {
        for (int r = 0; r < B; ++r) {
            double s = 0.0;
            for (int c = 0; c < B; ++c) s += mat.m[r][c] * x[c];
            y[r] = s;
        }
    }
#else
    for (int r = 0; r < B; ++r) {
        double s = 0.0;
        for (int c = 0; c < B; ++c) s += mat.m[r][c] * x[c];
        y[r] = s;
    }
#endif
}

template <int B>
inline void matvec_set_raw(const double* mat_rm, const double* x, double* y) noexcept {
#if CFD_BM_AVX2
    if constexpr (B == 4) {
        const __m256d xv = _mm256_loadu_pd(x);
        const __m256d p0 = _mm256_mul_pd(_mm256_loadu_pd(mat_rm + 0), xv);
        const __m256d p1 = _mm256_mul_pd(_mm256_loadu_pd(mat_rm + 4), xv);
        const __m256d p2 = _mm256_mul_pd(_mm256_loadu_pd(mat_rm + 8), xv);
        const __m256d p3 = _mm256_mul_pd(_mm256_loadu_pd(mat_rm + 12), xv);
        const __m256d s01 = _mm256_hadd_pd(p0, p1);
        const __m256d s23 = _mm256_hadd_pd(p2, p3);
        const __m256d lo = _mm256_permute2f128_pd(s01, s23, 0x20);
        const __m256d hi = _mm256_permute2f128_pd(s01, s23, 0x31);
        _mm256_storeu_pd(y, _mm256_add_pd(lo, hi));
    } else if constexpr (B == 5) {
        const __m256d xv = _mm256_loadu_pd(x);
        const double x4 = x[4];
        const __m256d p0 = _mm256_mul_pd(_mm256_loadu_pd(mat_rm + 0), xv);
        const __m256d p1 = _mm256_mul_pd(_mm256_loadu_pd(mat_rm + 5), xv);
        const __m256d p2 = _mm256_mul_pd(_mm256_loadu_pd(mat_rm + 10), xv);
        const __m256d p3 = _mm256_mul_pd(_mm256_loadu_pd(mat_rm + 15), xv);
        const __m256d p4 = _mm256_mul_pd(_mm256_loadu_pd(mat_rm + 20), xv);
        const __m256d s01 = _mm256_hadd_pd(p0, p1);
        const __m256d s23 = _mm256_hadd_pd(p2, p3);
        const __m256d lo = _mm256_permute2f128_pd(s01, s23, 0x20);
        const __m256d hi = _mm256_permute2f128_pd(s01, s23, 0x31);
        const __m256d tail = _mm256_mul_pd(
            _mm256_setr_pd(mat_rm[4], mat_rm[9], mat_rm[14], mat_rm[19]),
            _mm256_set1_pd(x4)
        );
        _mm256_storeu_pd(y, _mm256_add_pd(_mm256_add_pd(lo, hi), tail));
        y[4] = hsum256(p4) + mat_rm[24] * x4;
    } else {
        for (int r = 0; r < B; ++r) {
            double s = 0.0;
            for (int c = 0; c < B; ++c) s += mat_rm[r * B + c] * x[c];
            y[r] = s;
        }
    }
#else
    for (int r = 0; r < B; ++r) {
        double s = 0.0;
        for (int c = 0; c < B; ++c) s += mat_rm[r * B + c] * x[c];
        y[r] = s;
    }
#endif
}

template <int B>
inline void matvec_sub_raw(const double* mat_rm, const double* x, double* y) noexcept {
    double t[B]{};
    matvec_set_raw<B>(mat_rm, x, t);
    for (int r = 0; r < B; ++r) y[r] -= t[r];
}

template <int B>
inline void mat_mul_block(const BlockMat<B>& a, const BlockMat<B>& b, BlockMat<B>& out) noexcept {
#if CFD_BM_AVX2
    if constexpr (B == 4) {
        const __m256d b0 = _mm256_load_pd(b.m[0]);
        const __m256d b1 = _mm256_load_pd(b.m[1]);
        const __m256d b2 = _mm256_load_pd(b.m[2]);
        const __m256d b3 = _mm256_load_pd(b.m[3]);
        for (int r = 0; r < 4; ++r) {
            __m256d acc = _mm256_mul_pd(_mm256_set1_pd(a.m[r][0]), b0);
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a.m[r][1]), b1));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a.m[r][2]), b2));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a.m[r][3]), b3));
            _mm256_store_pd(out.m[r], acc);
        }
    } else if constexpr (B == 5) {
        const __m256d b0 = _mm256_loadu_pd(b.m[0]);
        const __m256d b1 = _mm256_loadu_pd(b.m[1]);
        const __m256d b2 = _mm256_loadu_pd(b.m[2]);
        const __m256d b3 = _mm256_loadu_pd(b.m[3]);
        const __m256d b4 = _mm256_loadu_pd(b.m[4]);
        const double b04 = b.m[0][4], b14 = b.m[1][4], b24 = b.m[2][4], b34 = b.m[3][4], b44 = b.m[4][4];
        for (int r = 0; r < 5; ++r) {
            const double a0 = a.m[r][0], a1 = a.m[r][1], a2 = a.m[r][2], a3 = a.m[r][3], a4 = a.m[r][4];
            __m256d acc = _mm256_mul_pd(_mm256_set1_pd(a0), b0);
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a1), b1));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a2), b2));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a3), b3));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a4), b4));
            _mm256_storeu_pd(out.m[r], acc);
            out.m[r][4] = a0 * b04 + a1 * b14 + a2 * b24 + a3 * b34 + a4 * b44;
        }
    } else {
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) {
                double s = 0.0;
                for (int k = 0; k < B; ++k) s += a.m[r][k] * b.m[k][c];
                out.m[r][c] = s;
            }
        }
    }
#else
    for (int r = 0; r < B; ++r) {
        for (int c = 0; c < B; ++c) {
            double s = 0.0;
            for (int k = 0; k < B; ++k) s += a.m[r][k] * b.m[k][c];
            out.m[r][c] = s;
        }
    }
#endif
}

template <int B>
inline void mat_mul_sub_block(const BlockMat<B>& a, const BlockMat<B>& b, BlockMat<B>& dst) noexcept {
#if CFD_BM_AVX2
    if constexpr (B == 4) {
        const __m256d b0 = _mm256_load_pd(b.m[0]);
        const __m256d b1 = _mm256_load_pd(b.m[1]);
        const __m256d b2 = _mm256_load_pd(b.m[2]);
        const __m256d b3 = _mm256_load_pd(b.m[3]);
        for (int r = 0; r < 4; ++r) {
            __m256d acc = _mm256_mul_pd(_mm256_set1_pd(a.m[r][0]), b0);
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a.m[r][1]), b1));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a.m[r][2]), b2));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a.m[r][3]), b3));
            _mm256_store_pd(dst.m[r], _mm256_sub_pd(_mm256_load_pd(dst.m[r]), acc));
        }
    } else if constexpr (B == 5) {
        const __m256d b0 = _mm256_loadu_pd(b.m[0]);
        const __m256d b1 = _mm256_loadu_pd(b.m[1]);
        const __m256d b2 = _mm256_loadu_pd(b.m[2]);
        const __m256d b3 = _mm256_loadu_pd(b.m[3]);
        const __m256d b4 = _mm256_loadu_pd(b.m[4]);
        const double b04 = b.m[0][4], b14 = b.m[1][4], b24 = b.m[2][4], b34 = b.m[3][4], b44 = b.m[4][4];
        for (int r = 0; r < 5; ++r) {
            const double a0 = a.m[r][0], a1 = a.m[r][1], a2 = a.m[r][2], a3 = a.m[r][3], a4 = a.m[r][4];
            __m256d acc = _mm256_mul_pd(_mm256_set1_pd(a0), b0);
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a1), b1));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a2), b2));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a3), b3));
            acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_set1_pd(a4), b4));
            _mm256_storeu_pd(dst.m[r], _mm256_sub_pd(_mm256_loadu_pd(dst.m[r]), acc));
            dst.m[r][4] -= (a0 * b04 + a1 * b14 + a2 * b24 + a3 * b34 + a4 * b44);
        }
    } else {
        for (int r = 0; r < B; ++r) {
            for (int c = 0; c < B; ++c) {
                double s = 0.0;
                for (int k = 0; k < B; ++k) s += a.m[r][k] * b.m[k][c];
                dst.m[r][c] -= s;
            }
        }
    }
#else
    for (int r = 0; r < B; ++r) {
        for (int c = 0; c < B; ++c) {
            double s = 0.0;
            for (int k = 0; k < B; ++k) s += a.m[r][k] * b.m[k][c];
            dst.m[r][c] -= s;
        }
    }
#endif
}

} // namespace block_detail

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
#if CFD_BM_AVX2
    if constexpr (B == 4) {
        for (int k = 0; k < 4; ++k) {
            int piv = k;
            double best = std::abs(aug.m[k][k]);
            for (int i = k + 1; i < 4; ++i) {
                const double v = std::abs(aug.m[i][k]);
                if (v > best) {
                    best = v;
                    piv = i;
                }
            }
            if (best < 1e-24) {
                aug.m[k][k] = (aug.m[k][k] >= 0.0) ? 1e-18 : -1e-18;
            } else if (piv != k) {
                const __m256d ta = _mm256_load_pd(aug.m[k]);
                _mm256_store_pd(aug.m[k], _mm256_load_pd(aug.m[piv]));
                _mm256_store_pd(aug.m[piv], ta);
                const __m256d ti = _mm256_load_pd(inv.m[k]);
                _mm256_store_pd(inv.m[k], _mm256_load_pd(inv.m[piv]));
                _mm256_store_pd(inv.m[piv], ti);
            }
            const __m256d inv_d = _mm256_set1_pd(1.0 / aug.m[k][k]);
            const __m256d ak = _mm256_mul_pd(_mm256_load_pd(aug.m[k]), inv_d);
            const __m256d ik = _mm256_mul_pd(_mm256_load_pd(inv.m[k]), inv_d);
            _mm256_store_pd(aug.m[k], ak);
            _mm256_store_pd(inv.m[k], ik);
            for (int i = 0; i < 4; ++i) {
                if (i == k) continue;
                const __m256d f = _mm256_set1_pd(aug.m[i][k]);
                _mm256_store_pd(aug.m[i], _mm256_sub_pd(_mm256_load_pd(aug.m[i]), _mm256_mul_pd(f, ak)));
                _mm256_store_pd(inv.m[i], _mm256_sub_pd(_mm256_load_pd(inv.m[i]), _mm256_mul_pd(f, ik)));
            }
        }
    } else if constexpr (B == 5) {
        for (int k = 0; k < 5; ++k) {
            int piv = k;
            double best = std::abs(aug.m[k][k]);
            for (int i = k + 1; i < 5; ++i) {
                const double v = std::abs(aug.m[i][k]);
                if (v > best) {
                    best = v;
                    piv = i;
                }
            }
            if (best < 1e-24) {
                aug.m[k][k] = (aug.m[k][k] >= 0.0) ? 1e-18 : -1e-18;
            } else if (piv != k) {
                const __m256d ta = _mm256_loadu_pd(aug.m[k]);
                _mm256_storeu_pd(aug.m[k], _mm256_loadu_pd(aug.m[piv]));
                _mm256_storeu_pd(aug.m[piv], ta);
                std::swap(aug.m[k][4], aug.m[piv][4]);
                const __m256d ti = _mm256_loadu_pd(inv.m[k]);
                _mm256_storeu_pd(inv.m[k], _mm256_loadu_pd(inv.m[piv]));
                _mm256_storeu_pd(inv.m[piv], ti);
                std::swap(inv.m[k][4], inv.m[piv][4]);
            }
            const double id = 1.0 / aug.m[k][k];
            const __m256d inv_d = _mm256_set1_pd(id);
            const __m256d ak = _mm256_mul_pd(_mm256_loadu_pd(aug.m[k]), inv_d);
            const double ak4 = aug.m[k][4] * id;
            const __m256d ik = _mm256_mul_pd(_mm256_loadu_pd(inv.m[k]), inv_d);
            const double ik4 = inv.m[k][4] * id;
            _mm256_storeu_pd(aug.m[k], ak); aug.m[k][4] = ak4;
            _mm256_storeu_pd(inv.m[k], ik); inv.m[k][4] = ik4;
            for (int i = 0; i < 5; ++i) {
                if (i == k) continue;
                const double fs = aug.m[i][k];
                const __m256d f = _mm256_set1_pd(fs);
                _mm256_storeu_pd(aug.m[i], _mm256_sub_pd(_mm256_loadu_pd(aug.m[i]), _mm256_mul_pd(f, ak)));
                aug.m[i][4] -= fs * ak4;
                _mm256_storeu_pd(inv.m[i], _mm256_sub_pd(_mm256_loadu_pd(inv.m[i]), _mm256_mul_pd(f, ik)));
                inv.m[i][4] -= fs * ik4;
            }
        }
    } else {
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
#else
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
#endif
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
        BlockMat<B>* val_p = val.data();
        std::atomic<bool> failed{false};
        #pragma omp parallel if (nnz > 4096)
        {
            try {
                #pragma omp for schedule(static)
                for (int64_t k = 0; k < nnz; ++k) {
                    val_p[static_cast<size_t>(k)].set_zero();
                }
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
        const int n_loc = n;
        const int* row_p = row.data();
        const int* col_p = col.data();
        const BlockMat<B>* val_p = val.data();
        const double* x_p = x.data();
        double* y_p = y.data();
        std::atomic<bool> failed{false};

        // Lower threshold to 512 cells: 4-8x speedup on 720-1024 cell coupled cases observed in profile.
        #pragma omp parallel if (n_loc >= 512)
        {
            try {
                #pragma omp for schedule(static)
                for (int i = 0; i < n_loc; ++i) {
                    block_detail::BlockAcc<B> acc;
                    acc.zero();
                    const int r0 = row_p[i];
                    const int r1 = row_p[i + 1];
                    for (int k = r0; k < r1; ++k) {
                        acc.accum_add(val_p[k], x_p + static_cast<size_t>(col_p[k]) * B);
                    }
                    acc.finalize(y_p + static_cast<size_t>(i) * B);
                }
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
        const BlockMat<B>* val_p = val.data();
        double* out_p = out.val.data();

        #pragma omp parallel if (nnz > 4096)
        {
            try {
                #pragma omp for schedule(static)
                for (int64_t k = 0; k < nnz; ++k) {
                    out_p[static_cast<size_t>(k)] = val_p[static_cast<size_t>(k)].m[comp_r][cc];
                }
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

        const int n_loc = n;
        const int* row_p = row.data();
        const int* dp_p = diag_pos.data();
        const BlockMat<B>* val_p = val.data();
        double* wu_p = w_u.data();
        double* wv_p = w_v.data();
        double* ww_p = w_w.data();
        double* app_p = app.val.data();

        std::atomic<bool> failed{false};
        #pragma omp parallel if (n_loc >= 512)
        {
            try {
                #pragma omp for schedule(static)
                for (int i = 0; i < n_loc; ++i) {
                    const int dpos = dp_p[i];
                    const BlockMat<B>& dblk = val_p[dpos];
                    const double d0 = dblk.m[0][0];
                    const double d1 = dblk.m[1][1];
                    const double d2 = dblk.m[2][2];
                    const double wu = (std::abs(d0) < 1e-20) ? 0.0 : (-dblk.m[3][0] / d0);
                    const double wv = (std::abs(d1) < 1e-20) ? 0.0 : (-dblk.m[3][1] / d1);
                    const double ww = (std::abs(d2) < 1e-20) ? 0.0 : (-dblk.m[3][2] / d2);
                    wu_p[i] = wu;
                    wv_p[i] = wv;
                    ww_p[i] = ww;

                    const int r0 = row_p[i];
                    const int r1 = row_p[i + 1];
                    for (int k = r0; k < r1; ++k) {
                        const BlockMat<B>& blk = val_p[k];
                        app_p[k] = blk.m[3][3] + wu * blk.m[0][3] + wv * blk.m[1][3] + ww * blk.m[2][3];
                    }
                    // Guard against near-zero diagonal on decoupled/solid cells
                    if (std::abs(app_p[dpos]) < 1e-18) {
                        app_p[dpos] = (app_p[dpos] >= 0.0) ? 1.0 : -1.0;
                    }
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
        const int n_loc = n_;
        const int* dp_p = a.diag_pos.data();
        const BlockMat<B>* val_p = a.val.data();
        BlockMat<B>* inv_p = inv_diag_.data();
        std::atomic<bool> failed{false};
        #pragma omp parallel if (n_loc >= 512)
        {
            try {
                #pragma omp for schedule(static)
                for (int i = 0; i < n_loc; ++i) {
                    invert_small_block<B>(val_p[dp_p[i]], inv_p[i]);
                }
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
        const int n_loc = n_;
        const BlockMat<B>* inv_p = inv_diag_.data();
        const double* r_p = r.data();
        double* z_p = z.data();
        std::atomic<bool> failed{false};
        #pragma omp parallel if (n_loc >= 512)
        {
            try {
                #pragma omp for schedule(static)
                for (int i = 0; i < n_loc; ++i) {
                    block_detail::matvec_set<B>(
                        inv_p[i],
                        r_p + static_cast<size_t>(i) * B,
                        z_p + static_cast<size_t>(i) * B
                    );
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
        const int n_loc = n_;
        const BlockMat<B>* inv_p = inv_diag_.data();
        const double* r_p = r.data();
        double* z_p = z.data();
        for (int sw = 1; sw < sweeps; ++sw) {
            a.multiply_into(z, ax_wk);
            const double* ax_p = ax_wk.data();
            std::atomic<bool> failed{false};
            #pragma omp parallel if (n_loc >= 512)
            {
                try {
                    #pragma omp for schedule(static)
                    for (int i = 0; i < n_loc; ++i) {
                        const size_t base = static_cast<size_t>(i) * B;
                        double def[B]{};
                        double dz[B]{};
                        for (int row = 0; row < B; ++row) def[row] = r_p[base + row] - ax_p[base + row];
                        block_detail::matvec_set<B>(inv_p[i], def, dz);
                        for (int row = 0; row < B; ++row) z_p[base + row] += omega * dz[row];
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

    // First forward sweep from implicit z = 0: only visits strictly lower entries [r0, dpos).
    void relax_row_fwd0(
        const int* row_p,
        const int* col_p,
        const BlockMat<B>* val_p,
        const int* dp_p,
        const double* r_p,
        double* z_p,
        int i,
        double omega
    ) const noexcept {
        const size_t base = static_cast<size_t>(i) * B;
        block_detail::BlockAcc<B> acc;
        acc.zero();
        const int r0 = row_p[i];
        const int dp = dp_p[i];
        for (int k = r0; k < dp; ++k) {
            acc.accum_add(val_p[k], z_p + static_cast<size_t>(col_p[k]) * B);
        }
        double rhs_eff[B]{};
        double gs_val[B]{};
        acc.finalize_sub(r_p + base, rhs_eff);
        block_detail::matvec_set<B>(inv_diag_[static_cast<size_t>(i)], rhs_eff, gs_val);
        double* zi = z_p + base;
        for (int row = 0; row < B; ++row) zi[row] = omega * gs_val[row];
    }

    // Branchless split-loop relaxation over [r0, dp) and (dp, r1).
    void relax_row_full(
        const int* row_p,
        const int* col_p,
        const BlockMat<B>* val_p,
        const int* dp_p,
        const double* r_p,
        double* z_p,
        int i,
        double omega,
        double one_m_w
    ) const noexcept {
        const size_t base = static_cast<size_t>(i) * B;
        block_detail::BlockAcc<B> acc;
        acc.zero();
        const int r0 = row_p[i];
        const int dp = dp_p[i];
        const int r1 = row_p[i + 1];
        for (int k = r0; k < dp; ++k) {
            acc.accum_add(val_p[k], z_p + static_cast<size_t>(col_p[k]) * B);
        }
        for (int k = dp + 1; k < r1; ++k) {
            acc.accum_add(val_p[k], z_p + static_cast<size_t>(col_p[k]) * B);
        }
        double rhs_eff[B]{};
        double gs_val[B]{};
        acc.finalize_sub(r_p + base, rhs_eff);
        block_detail::matvec_set<B>(inv_diag_[static_cast<size_t>(i)], rhs_eff, gs_val);
        double* zi = z_p + base;
        for (int row = 0; row < B; ++row) zi[row] = one_m_w * zi[row] + omega * gs_val[row];
    }

    void relax_row_generic(
        const BSR<B>& a,
        const std::vector<double>& r,
        std::vector<double>& z,
        int i,
        double omega
    ) const noexcept {
        const size_t si = static_cast<size_t>(i);
        const size_t base = si * static_cast<size_t>(B);
        block_detail::BlockAcc<B> acc;
        acc.zero();
        const int r0 = a.row[si];
        const int r1 = a.row[si + 1];
        for (int k = r0; k < r1; ++k) {
            const int j = a.col[static_cast<size_t>(k)];
            if (j == i) continue;
            acc.accum_add(a.val[static_cast<size_t>(k)], z.data() + static_cast<size_t>(j) * B);
        }
        double rhs_eff[B]{};
        double gs_val[B]{};
        acc.finalize_sub(r.data() + base, rhs_eff);
        block_detail::matvec_set<B>(inv_diag_[si], rhs_eff, gs_val);
        const double one_m_w = 1.0 - omega;
        double* zi = z.data() + base;
        for (int row = 0; row < B; ++row) zi[row] = one_m_w * zi[row] + omega * gs_val[row];
    }

    // Deterministic fixed-chunk hybrid symmetric Block-GS (intra-chunk lex SSOR,
    // inter-chunk Jacobi halo exchange). Uses fixed kChunks independent of OMP_NUM_THREADS.
    void relax_row_chunk_fwd0(
        const int* row_p,
        const int* col_p,
        const BlockMat<B>* val_p,
        const int* dp_p,
        const double* r_p,
        double* z_p,
        int i,
        int c_lo,
        double omega
    ) const noexcept {
        const size_t base = static_cast<size_t>(i) * B;
        block_detail::BlockAcc<B> acc;
        acc.zero();
        const int r0 = row_p[i];
        const int dp = dp_p[i];
        for (int k = r0; k < dp; ++k) {
            const int j = col_p[k];
            if (j >= c_lo) {
                acc.accum_add(val_p[k], z_p + static_cast<size_t>(j) * B);
            }
        }
        double rhs_eff[B]{};
        double gs_val[B]{};
        acc.finalize_sub(r_p + base, rhs_eff);
        block_detail::matvec_set<B>(inv_diag_[static_cast<size_t>(i)], rhs_eff, gs_val);
        double* zi = z_p + base;
        for (int row = 0; row < B; ++row) zi[row] = omega * gs_val[row];
    }

    void relax_row_chunk_bwd_snap(
        const int* row_p,
        const int* col_p,
        const BlockMat<B>* val_p,
        const int* dp_p,
        const double* r_p,
        const double* z_prev_p,
        double* z_p,
        int i,
        int c_lo,
        int c_hi,
        double omega,
        double one_m_w
    ) const noexcept {
        const size_t base = static_cast<size_t>(i) * B;
        block_detail::BlockAcc<B> acc;
        acc.zero();
        const int r0 = row_p[i];
        const int dp = dp_p[i];
        const int r1 = row_p[i + 1];
        for (int k = r0; k < dp; ++k) {
            const int j = col_p[k];
            const double* zsrc = (j >= c_lo) ? (z_p + static_cast<size_t>(j) * B) : (z_prev_p + static_cast<size_t>(j) * B);
            acc.accum_add(val_p[k], zsrc);
        }
        for (int k = dp + 1; k < r1; ++k) {
            const int j = col_p[k];
            const double* zsrc = (j < c_hi) ? (z_p + static_cast<size_t>(j) * B) : (z_prev_p + static_cast<size_t>(j) * B);
            acc.accum_add(val_p[k], zsrc);
        }
        double rhs_eff[B]{};
        double gs_val[B]{};
        acc.finalize_sub(r_p + base, rhs_eff);
        block_detail::matvec_set<B>(inv_diag_[static_cast<size_t>(i)], rhs_eff, gs_val);
        double* zi = z_p + base;
        for (int row = 0; row < B; ++row) zi[row] = one_m_w * zi[row] + omega * gs_val[row];
    }

    mutable std::vector<double> z_snap_;

public:
    BlockGaussSeidelSmoother() = default;

    explicit BlockGaussSeidelSmoother(const BSR<B>& a) : n_(a.n), inv_diag_(static_cast<size_t>(a.n)) {
        const int n_loc = n_;
        const int* dp_p = a.diag_pos.data();
        const BlockMat<B>* val_p = a.val.data();
        BlockMat<B>* inv_p = inv_diag_.data();
        std::atomic<bool> failed{false};
        #pragma omp parallel if (n_loc >= 512)
        {
            try {
                #pragma omp for schedule(static)
                for (int i = 0; i < n_loc; ++i) {
                    invert_small_block<B>(val_p[dp_p[i]], inv_p[i]);
                }
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("BlockGaussSeidelSmoother construction failed in OpenMP region");
        }
        if (n_loc >= 1024) {
            z_snap_.resize(static_cast<size_t>(n_loc) * B, 0.0);
        }
    }

    // Deterministic damped symmetric Block-GS sweeps (fixed 4-chunk hybrid lex-SSOR for n >= 512,
    // pure lex-SSOR below). Zero per-sweep heap allocations; bit-for-bit independent of thread count.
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
        if (sweeps <= 0 || n_ <= 0) {
            std::fill(z.begin(), z.end(), 0.0);
            return;
        }

        const bool sorted_diag = (a.diag_pos.size() == static_cast<size_t>(n_));
        if (!sorted_diag) {
            std::fill(z.begin(), z.end(), 0.0);
            for (int sw = 0; sw < sweeps; ++sw) {
                for (int i = 0; i < n_; ++i) relax_row_generic(a, r, z, i, omega);
                for (int i = n_ - 1; i >= 0; --i) relax_row_generic(a, r, z, i, omega);
            }
            return;
        }

        const int* row_p = a.row.data();
        const int* col_p = a.col.data();
        const BlockMat<B>* val_p = a.val.data();
        const int* dp_p = a.diag_pos.data();
        const double* r_p = r.data();
        double* z_p = z.data();
        const double one_m_w = 1.0 - omega;

        if (n_ >= 1024 && z_snap_.size() == dof) {
            constexpr int kChunks = 4;
            double* zs_p = z_snap_.data();
            std::atomic<bool> failed{false};
            #pragma omp parallel
            {
                try {
                    // Sweep 0 forward: disjoint chunks starting from implicit z = 0 (zero halo reads needed).
                    #pragma omp for schedule(static)
                    for (int ch = 0; ch < kChunks; ++ch) {
                        const int c_lo = (ch * n_) / kChunks;
                        const int c_hi = ((ch + 1) * n_) / kChunks;
                        for (int i = c_lo; i < c_hi; ++i) {
                            relax_row_chunk_fwd0(row_p, col_p, val_p, dp_p, r_p, z_p, i, c_lo, omega);
                        }
                    }
                    // Snapshot forward result for race-free deterministic inter-chunk reads in backward sweep.
                    #pragma omp for schedule(static)
                    for (int ch = 0; ch < kChunks; ++ch) {
                        const size_t lo = static_cast<size_t>((ch * n_) / kChunks) * B;
                        const size_t hi = static_cast<size_t>(((ch + 1) * n_) / kChunks) * B;
                        std::copy(z_p + lo, z_p + hi, zs_p + lo);
                    }
                    #pragma omp for schedule(static)
                    for (int ch = 0; ch < kChunks; ++ch) {
                        const int c_lo = (ch * n_) / kChunks;
                        const int c_hi = ((ch + 1) * n_) / kChunks;
                        for (int i = c_hi - 1; i >= c_lo; --i) {
                            relax_row_chunk_bwd_snap(row_p, col_p, val_p, dp_p, r_p, zs_p, z_p, i, c_lo, c_hi, omega, one_m_w);
                        }
                    }
                    for (int sw = 1; sw < sweeps; ++sw) {
                        #pragma omp for schedule(static)
                        for (int ch = 0; ch < kChunks; ++ch) {
                            const size_t lo = static_cast<size_t>((ch * n_) / kChunks) * B;
                            const size_t hi = static_cast<size_t>(((ch + 1) * n_) / kChunks) * B;
                            std::copy(z_p + lo, z_p + hi, zs_p + lo);
                        }
                        #pragma omp for schedule(static)
                        for (int ch = 0; ch < kChunks; ++ch) {
                            const int c_lo = (ch * n_) / kChunks;
                            const int c_hi = ((ch + 1) * n_) / kChunks;
                            for (int i = c_lo; i < c_hi; ++i) {
                                relax_row_chunk_bwd_snap(row_p, col_p, val_p, dp_p, r_p, zs_p, z_p, i, c_lo, c_hi, omega, one_m_w);
                            }
                        }
                        #pragma omp for schedule(static)
                        for (int ch = 0; ch < kChunks; ++ch) {
                            const size_t lo = static_cast<size_t>((ch * n_) / kChunks) * B;
                            const size_t hi = static_cast<size_t>(((ch + 1) * n_) / kChunks) * B;
                            std::copy(z_p + lo, z_p + hi, zs_p + lo);
                        }
                        #pragma omp for schedule(static)
                        for (int ch = 0; ch < kChunks; ++ch) {
                            const int c_lo = (ch * n_) / kChunks;
                            const int c_hi = ((ch + 1) * n_) / kChunks;
                            for (int i = c_hi - 1; i >= c_lo; --i) {
                                relax_row_chunk_bwd_snap(row_p, col_p, val_p, dp_p, r_p, zs_p, z_p, i, c_lo, c_hi, omega, one_m_w);
                            }
                        }
                    }
                } catch (...) {
                    failed.store(true, std::memory_order_relaxed);
                }
            }
            if (failed.load()) {
                throw std::runtime_error("BlockGaussSeidelSmoother::apply_sweeps failed in OpenMP region");
            }
            return;
        }

        // Sweep 0 forward skips std::fill and upper-triangle [dp+1, r1) since z starts implicitly zero.
        for (int i = 0; i < n_; ++i) {
            relax_row_fwd0(row_p, col_p, val_p, dp_p, r_p, z_p, i, omega);
        }
        for (int i = n_ - 1; i >= 0; --i) {
            relax_row_full(row_p, col_p, val_p, dp_p, r_p, z_p, i, omega, one_m_w);
        }
        for (int sw = 1; sw < sweeps; ++sw) {
            for (int i = 0; i < n_; ++i) {
                relax_row_full(row_p, col_p, val_p, dp_p, r_p, z_p, i, omega, one_m_w);
            }
            for (int i = n_ - 1; i >= 0; --i) {
                relax_row_full(row_p, col_p, val_p, dp_p, r_p, z_p, i, omega, one_m_w);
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
#if CFD_BM_AVX2
    if constexpr (B == 4) {
        alignas(32) double aug[4][4]{};
        alignas(32) double inv_r[4][4]{};
        for (int r = 0; r < 4; ++r) {
            const double s0 = std::max(std::abs(a.m[r][0]), std::abs(a.m[r][1]));
            const double s1 = std::max(std::abs(a.m[r][2]), std::abs(a.m[r][3]));
            const double s = std::max(s0, s1);
            if (!(s > 0.0) || !std::isfinite(s)) return false;
            const double inv_s = 1.0 / s;
            _mm256_store_pd(aug[r], _mm256_mul_pd(_mm256_load_pd(a.m[r]), _mm256_set1_pd(inv_s)));
            inv_r[r][r] = inv_s;
        }
        for (int p = 0; p < 4; ++p) {
            int q = p;
            double best = std::abs(aug[p][p]);
            for (int r = p + 1; r < 4; ++r) {
                const double v = std::abs(aug[r][p]);
                if (v > best) {
                    best = v;
                    q = r;
                }
            }
            if (!(best >= piv_tol) || !std::isfinite(best)) return false;
            if (q != p) {
                const __m256d ta = _mm256_load_pd(aug[p]);
                _mm256_store_pd(aug[p], _mm256_load_pd(aug[q]));
                _mm256_store_pd(aug[q], ta);
                const __m256d ti = _mm256_load_pd(inv_r[p]);
                _mm256_store_pd(inv_r[p], _mm256_load_pd(inv_r[q]));
                _mm256_store_pd(inv_r[q], ti);
            }
            const __m256d inv_d = _mm256_set1_pd(1.0 / aug[p][p]);
            const __m256d ap = _mm256_mul_pd(_mm256_load_pd(aug[p]), inv_d);
            const __m256d ip = _mm256_mul_pd(_mm256_load_pd(inv_r[p]), inv_d);
            _mm256_store_pd(aug[p], ap);
            _mm256_store_pd(inv_r[p], ip);
            for (int r = 0; r < 4; ++r) {
                if (r == p) continue;
                const __m256d f = _mm256_set1_pd(aug[r][p]);
                _mm256_store_pd(aug[r], _mm256_sub_pd(_mm256_load_pd(aug[r]), _mm256_mul_pd(f, ap)));
                _mm256_store_pd(inv_r[r], _mm256_sub_pd(_mm256_load_pd(inv_r[r]), _mm256_mul_pd(f, ip)));
            }
        }
        for (int r = 0; r < 4; ++r) {
            _mm256_store_pd(inv.m[r], _mm256_load_pd(inv_r[r]));
        }
        return true;
    } else if constexpr (B == 5) {
        alignas(32) double aug[5][8]{};
        alignas(32) double inv_r[5][8]{};
        for (int r = 0; r < 5; ++r) {
            double s = 0.0;
            for (int c = 0; c < 5; ++c) s = std::max(s, std::abs(a.m[r][c]));
            if (!(s > 0.0) || !std::isfinite(s)) return false;
            const double inv_s = 1.0 / s;
            const __m256d vs = _mm256_set1_pd(inv_s);
            _mm256_store_pd(aug[r], _mm256_mul_pd(_mm256_loadu_pd(a.m[r]), vs));
            aug[r][4] = a.m[r][4] * inv_s;
            inv_r[r][r] = inv_s;
        }
        for (int p = 0; p < 5; ++p) {
            int q = p;
            double best = std::abs(aug[p][p]);
            for (int r = p + 1; r < 5; ++r) {
                const double v = std::abs(aug[r][p]);
                if (v > best) {
                    best = v;
                    q = r;
                }
            }
            if (!(best >= piv_tol) || !std::isfinite(best)) return false;
            if (q != p) {
                const __m256d ta = _mm256_load_pd(aug[p]);
                _mm256_store_pd(aug[p], _mm256_load_pd(aug[q]));
                _mm256_store_pd(aug[q], ta);
                std::swap(aug[p][4], aug[q][4]);
                const __m256d ti = _mm256_load_pd(inv_r[p]);
                _mm256_store_pd(inv_r[p], _mm256_load_pd(inv_r[q]));
                _mm256_store_pd(inv_r[q], ti);
                std::swap(inv_r[p][4], inv_r[q][4]);
            }
            const double id = 1.0 / aug[p][p];
            const __m256d inv_d = _mm256_set1_pd(id);
            const __m256d ap = _mm256_mul_pd(_mm256_load_pd(aug[p]), inv_d);
            const double ap4 = aug[p][4] * id;
            const __m256d ip = _mm256_mul_pd(_mm256_load_pd(inv_r[p]), inv_d);
            const double ip4 = inv_r[p][4] * id;
            _mm256_store_pd(aug[p], ap);
            aug[p][4] = ap4;
            _mm256_store_pd(inv_r[p], ip);
            inv_r[p][4] = ip4;
            for (int r = 0; r < 5; ++r) {
                if (r == p) continue;
                const double fs = aug[r][p];
                const __m256d f = _mm256_set1_pd(fs);
                _mm256_store_pd(aug[r], _mm256_sub_pd(_mm256_load_pd(aug[r]), _mm256_mul_pd(f, ap)));
                aug[r][4] -= fs * ap4;
                _mm256_store_pd(inv_r[r], _mm256_sub_pd(_mm256_load_pd(inv_r[r]), _mm256_mul_pd(f, ip)));
                inv_r[r][4] -= fs * ip4;
            }
        }
        for (int r = 0; r < 5; ++r) {
            _mm256_storeu_pd(inv.m[r], _mm256_load_pd(inv_r[r]));
            inv.m[r][4] = inv_r[r][4];
        }
        return true;
    } else {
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
#else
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
#endif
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
        const BlockMat<B>* val_p = a.val.data();
        const int* di_p = di_.data();
        const int* lo_p = lo_.data();
        const int* up_p = up_.data();
        const int* lptr_p = lines_->line_ptr.data();
        const int* cell_p = lines_->cell.data();
        double* dinv_p = dinv_.data();
        double* w_p = w_.data();
        std::atomic<bool> failed{false};
        #pragma omp parallel if (nl > 64)
        {
            try {
                #pragma omp for schedule(static, 16)
                for (int l = 0; l < nl; ++l) {
                    BlockMat<B> W{}, D{}, Di{}, T{};
                    const int b = lptr_p[l];
                    const int e = lptr_p[l + 1];
                    for (int k = b; k < e; ++k) {
                        const int di_k = di_p[k];
                        const int lo_k = lo_p[k];
                        const int up_k = up_p[k];
                        D = val_p[di_k];
                        if (lo_k >= 0) {
                            block_detail::mat_mul_block<B>(val_p[lo_k], W, T);
                            D.add_scaled(T, -1.0);
                        }
                        if (!invert_small_block_safe<B>(D, Di, 1e-10)) {
                            row_sum_inv(a, cell_p[k], di_k, Di);
                        }
                        if (up_k >= 0) {
                            block_detail::mat_mul_block<B>(Di, val_p[up_k], W);
                        } else {
                            W.set_zero();
                        }
                        double* d_dst = dinv_p + static_cast<size_t>(k) * BB;
                        double* w_dst = w_p + static_cast<size_t>(k) * BB;
                        for (int r = 0; r < B; ++r) {
                            for (int c = 0; c < B; ++c) {
                                d_dst[r * B + c] = Di.m[r][c];
                                w_dst[r * B + c] = W.m[r][c];
                            }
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
        const int* row_p = a.row.data();
        const int* col_p = a.col.data();
        const BlockMat<B>* val_p = a.val.data();
        const int* di_p = di_.data();
        const int* lo_p = lo_.data();
        const int* up_p = up_.data();
        const int* lptr_p = L.line_ptr.data();
        const int* cell_p = L.cell.data();
        const int* cl_p = L.color_line.data();
        const double* dinv_p = dinv_.data();
        const double* w_p = w_.data();
        const double* r_p = r.data();
        double* x_p = x.data();
        double* z_p = z_.data();

        for (int q = 0; q < nc; ++q) {
            const int c = forward ? q : (nc - 1 - q);
            const int c0 = L.color_ptr[static_cast<size_t>(c)];
            const int c1 = L.color_ptr[static_cast<size_t>(c) + 1];
            std::atomic<bool> failed{false};
            #pragma omp parallel if ((c1 - c0) > 64)
            {
                try {
                    #pragma omp for schedule(static)
                    for (int t = c0; t < c1; ++t) {
                        const int l = cl_p[t];
                        const int b = lptr_p[l];
                        const int e = lptr_p[l + 1];
                        for (int k = b; k < e; ++k) {
                            const int i = cell_p[k];
                            const int di_k = di_p[k];
                            const int lo_k = lo_p[k];
                            const int up_k = up_p[k];
                            block_detail::BlockAcc<B> acc;
                            acc.zero();
                            const int rp0 = row_p[i];
                            const int rp1 = row_p[i + 1];
                            for (int p = rp0; p < rp1; ++p) {
                                if (p == di_k || p == lo_k || p == up_k) continue;
                                acc.accum_add(val_p[p], x_p + static_cast<size_t>(col_p[p]) * B);
                            }
                            if (lo_k >= 0) {
                                acc.accum_add(val_p[lo_k], z_p + static_cast<size_t>(k - 1) * B);
                            }
                            double y[B]{};
                            acc.finalize_sub(r_p + static_cast<size_t>(i) * B, y);
                            block_detail::matvec_set_raw<B>(
                                dinv_p + static_cast<size_t>(k) * BB,
                                y,
                                z_p + static_cast<size_t>(k) * B
                            );
                        }
                        for (int k = e - 2; k >= b; --k) {
                            block_detail::matvec_sub_raw<B>(
                                w_p + static_cast<size_t>(k) * BB,
                                z_p + static_cast<size_t>(k + 1) * B,
                                z_p + static_cast<size_t>(k) * B
                            );
                        }
                        for (int k = b; k < e; ++k) {
                            double* xi = x_p + static_cast<size_t>(cell_p[k]) * B;
                            const double* zk = z_p + static_cast<size_t>(k) * B;
                            for (int m = 0; m < B; ++m) xi[m] += omega * (zk[m] - xi[m]);
                        }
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

public:
    BlockILU0Smoother() = default;

    explicit BlockILU0Smoother(const BSR<B>& a)
        : n_(a.n), row_(a.row), col_(a.col), diag_pos_(a.diag_pos), lu_(a.val) {
        std::vector<int> pos(static_cast<size_t>(n_), -1);
        const int* row_p = row_.data();
        const int* col_p = col_.data();
        const int* dp_p = diag_pos_.data();
        BlockMat<B>* lu_p = lu_.data();
        const BlockMat<B>* aval_p = a.val.data();
        int* pos_p = pos.data();
        BlockMat<B> lik{}, inv_d{};

        for (int i = 0; i < n_; ++i) {
            const int r0 = row_p[i];
            const int r1 = row_p[i + 1];
            const int dp = dp_p[i];
            for (int p = r0; p < r1; ++p) pos_p[col_p[p]] = p;
            for (int p = r0; p < dp; ++p) {
                const int k = col_p[p];
                const int dpk = dp_p[k];
                const int rk1 = row_p[k + 1];
                block_detail::mat_mul_block<B>(lu_p[p], lu_p[dpk], lik);
                lu_p[p] = lik;
                for (int q = dpk + 1; q < rk1; ++q) {
                    const int t = pos_p[col_p[q]];
                    if (t >= 0) block_detail::mat_mul_sub_block<B>(lik, lu_p[q], lu_p[t]);
                }
            }
            if (!invert_small_block_safe<B>(lu_p[dp], inv_d, 1e-10)) {
                ++guarded_rows_;
                if (!invert_small_block_safe<B>(aval_p[dp], inv_d, 1e-14)) {
                    invert_small_block<B>(aval_p[dp], inv_d);
                }
            }
            lu_p[dp] = inv_d;
            for (int p = r0; p < r1; ++p) pos_p[col_p[p]] = -1;
        }
    }

    int guarded_rows() const noexcept { return guarded_rows_; }

    void apply(const std::vector<double>& r, std::vector<double>& z) const noexcept {
        const size_t dof = static_cast<size_t>(n_) * static_cast<size_t>(B);
        if (z.size() != dof) z.resize(dof);
        const int* row_p = row_.data();
        const int* col_p = col_.data();
        const int* dp_p = diag_pos_.data();
        const BlockMat<B>* lu_p = lu_.data();
        const double* r_p = r.data();
        double* z_p = z.data();

        // Forward substitution (eliminates redundant std::copy_n pass over z)
        for (int i = 0; i < n_; ++i) {
            const int r0 = row_p[i];
            const int dp = dp_p[i];
            const size_t base = static_cast<size_t>(i) * B;
            block_detail::BlockAcc<B> acc;
            acc.zero();
            for (int p = r0; p < dp; ++p) {
                acc.accum_add(lu_p[p], z_p + static_cast<size_t>(col_p[p]) * B);
            }
            acc.finalize_sub(r_p + base, z_p + base);
        }
        // Backward substitution
        for (int i = n_ - 1; i >= 0; --i) {
            const int dp = dp_p[i];
            const int r1 = row_p[i + 1];
            const size_t base = static_cast<size_t>(i) * B;
            block_detail::BlockAcc<B> acc;
            acc.zero();
            for (int p = dp + 1; p < r1; ++p) {
                acc.accum_add(lu_p[p], z_p + static_cast<size_t>(col_p[p]) * B);
            }
            double rhs[B]{};
            acc.finalize_sub(z_p + base, rhs);
            block_detail::matvec_set<B>(lu_p[dp], rhs, z_p + base);
        }
    }
};

} // namespace cfd_solver::linear
