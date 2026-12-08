#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <stdexcept>

#include "fvm_mesh_layout.hpp"

namespace cfd_solver::cluster_c::sph {

constexpr double kPiSph = 3.14159265358979323846;

struct Mat3 {
    double a[3][3]{};

    Vec3 apply(const Vec3& v) const noexcept {
        return {
            a[0][0] * v.x + a[0][1] * v.y + a[0][2] * v.z,
            a[1][0] * v.x + a[1][1] * v.y + a[1][2] * v.z,
            a[2][0] * v.x + a[2][1] * v.y + a[2][2] * v.z,
        };
    }

    Vec3 transposed(const Vec3& v) const noexcept {
        return {
            a[0][0] * v.x + a[1][0] * v.y + a[2][0] * v.z,
            a[0][1] * v.x + a[1][1] * v.y + a[2][1] * v.z,
            a[0][2] * v.x + a[1][2] * v.y + a[2][2] * v.z,
        };
    }

    void outer_add(const Vec3& v, const Vec3& w) noexcept {
        const double vv[3] = {v.x, v.y, v.z};
        const double ww[3] = {w.x, w.y, w.z};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                a[i][j] += vv[i] * ww[j];
            }
        }
    }

    bool inverse(Mat3& result, int dim = 3) const noexcept {
        if (dim != 2 && dim != 3) return false;
        double m[3][6]{};
        double scale = 0.0;
        result = Mat3{};
        for (int i = 0; i < dim; ++i) {
            for (int j = 0; j < dim; ++j) {
                m[i][j] = a[i][j];
                m[i][j + dim] = (i == j) ? 1.0 : 0.0;
                scale = std::max(scale, std::abs(a[i][j]));
            }
        }
        if (!(scale > 0.0)) return false;

        for (int k = 0; k < dim; ++k) {
            int p = k;
            for (int i = k + 1; i < dim; ++i) {
                if (std::abs(m[i][k]) > std::abs(m[p][k])) p = i;
            }
            if (!(std::abs(m[p][k]) > 1e-10 * scale)) return false;
            if (p != k) {
                for (int j = 0; j < 2 * dim; ++j) std::swap(m[k][j], m[p][j]);
            }
            const double diag = m[k][k];
            for (int j = 0; j < 2 * dim; ++j) m[k][j] /= diag;
            for (int i = 0; i < dim; ++i) {
                if (i == k) continue;
                const double s = m[i][k];
                for (int j = 0; j < 2 * dim; ++j) m[i][j] -= s * m[k][j];
            }
        }
        for (int i = 0; i < dim; ++i) {
            for (int j = 0; j < dim; ++j) {
                result.a[i][j] = m[i][j + dim];
            }
        }
        return true;
    }
};

// Wendland-C2 kernel gradient: grad_j W(x_i - x_j, h) pointing along (x_j - x_i)
inline Vec3 wendland_c2_gradient(Vec3 neighbor_offset, double support_h, int dim) noexcept {
    if (dim == 2) neighbor_offset.z = 0.0;
    const double r2 = norm2(neighbor_offset);
    const double h2 = support_h * support_h;
    if (!(r2 < h2) || !(support_h > 0.0)) return {0.0, 0.0, 0.0};
    const double q = std::sqrt(r2) / support_h;
    const double v = 1.0 - q;
    const double normalization = (dim == 3)
        ? (21.0 / (2.0 * kPiSph * h2 * support_h))
        : (7.0 / (kPiSph * h2));
    return neighbor_offset * (20.0 * normalization * v * v * v / h2);
}

struct MlsMoment {
    Mat3 b_inv{};
    Vec3 inner_sum{};
    Vec3 ghost_area{};
    bool full_rank = false;
};

inline MlsMoment compute_mls_moment(
    const Vec3& origin,
    int32_t n_src,
    const double* src_pos,
    const double* src_vol,
    double support_h,
    int dim
) noexcept {
    Mat3 m{};
    MlsMoment out{};
    const double h2 = support_h * support_h;
    for (int32_t j = 0; j < n_src; ++j) {
        const size_t sj = static_cast<size_t>(j);
        Vec3 d{
            src_pos[3 * sj + 0] - origin.x,
            src_pos[3 * sj + 1] - origin.y,
            (dim == 3) ? (src_pos[3 * sj + 2] - origin.z) : 0.0
        };
        if (!(norm2(d) < h2)) continue;
        const Vec3 g = wendland_c2_gradient(d, support_h, dim) * src_vol[sj];
        m.outer_add(d, g);
        out.inner_sum += g;
    }
    // Zeroth-order ghost-wall boundary completion: A_ghost = -sum_j V_j grad W_ij
    out.ghost_area = -out.inner_sum;
    out.full_rank = m.inverse(out.b_inv, dim);
    return out;
}

inline void eval_opmis_mls_transfer(
    int32_t n_src,
    const double* src_pos,
    const double* src_vol,
    const double* src_fields,
    int32_t n_fields,
    int32_t n_tgt,
    const double* tgt_pos,
    const int32_t* tgt_anchor_idx,
    double support_h,
    int dim,
    double* tgt_fields_out,
    double* ghost_area_out,
    int32_t* full_rank_out
) {
    if (n_src <= 0 || n_tgt <= 0 || n_fields <= 0 || !(support_h > 0.0) || (dim != 2 && dim != 3)) {
        throw std::invalid_argument("invalid OPMIS SPH-MLS extents or dimension");
    }
    for (int32_t j = 0; j < n_src; ++j) {
        if (!(src_vol[j] > 0.0) || !std::isfinite(src_vol[j])) {
            throw std::invalid_argument("non-positive or non-finite source particle volume");
        }
    }
    for (int32_t t = 0; t < n_tgt; ++t) {
        if (tgt_anchor_idx[t] < 0 || tgt_anchor_idx[t] >= n_src) {
            throw std::invalid_argument("tgt_anchor_idx out of [0, n_src) range");
        }
    }

    const double h2 = support_h * support_h;
    const size_t nf = static_cast<size_t>(n_fields);
    std::atomic<bool> failed{false};

    #pragma omp parallel for schedule(static) if (n_tgt > 128)
    for (int32_t t = 0; t < n_tgt; ++t) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t st = static_cast<size_t>(t);
            const size_t anc = static_cast<size_t>(tgt_anchor_idx[st]);
            const Vec3 origin{src_pos[3 * anc], src_pos[3 * anc + 1], src_pos[3 * anc + 2]};
            const Vec3 target{tgt_pos[3 * st], tgt_pos[3 * st + 1], tgt_pos[3 * st + 2]};

            const MlsMoment mom = compute_mls_moment(origin, n_src, src_pos, src_vol, support_h, dim);

            for (size_t k = 0; k < nf; ++k) {
                tgt_fields_out[st * nf + k] = src_fields[anc * nf + k];
            }

            if (mom.full_rank) {
                Vec3 d_tgt = target - origin;
                if (dim == 2) d_tgt.z = 0.0;
                for (int32_t j = 0; j < n_src; ++j) {
                    const size_t sj = static_cast<size_t>(j);
                    Vec3 d_j{
                        src_pos[3 * sj + 0] - origin.x,
                        src_pos[3 * sj + 1] - origin.y,
                        (dim == 3) ? (src_pos[3 * sj + 2] - origin.z) : 0.0
                    };
                    if (!(norm2(d_j) < h2)) continue;
                    // M^T maps an affine field's gradient to the raw SPH gradient, so B^T = (M^T)^-1 recovers it exactly.
                    const Vec3 g_renorm = mom.b_inv.transposed(wendland_c2_gradient(d_j, support_h, dim) * src_vol[sj]);
                    const double w_j = dot(d_tgt, g_renorm);
                    for (size_t k = 0; k < nf; ++k) {
                        tgt_fields_out[st * nf + k] += (src_fields[sj * nf + k] - src_fields[anc * nf + k]) * w_j;
                    }
                }
            }

            if (ghost_area_out) {
                ghost_area_out[3 * st + 0] = mom.ghost_area.x;
                ghost_area_out[3 * st + 1] = mom.ghost_area.y;
                ghost_area_out[3 * st + 2] = mom.ghost_area.z;
            }
            if (full_rank_out) {
                full_rank_out[st] = mom.full_rank ? 1 : 0;
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }

    if (failed.load()) {
        throw std::runtime_error("OPMIS SPH-MLS evaluation failed in OpenMP region");
    }
}

}  // namespace cfd_solver::cluster_c::sph
