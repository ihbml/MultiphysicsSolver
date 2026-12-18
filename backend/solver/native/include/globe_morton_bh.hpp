#pragma once

// GLOBE pre-mesh aerodynamic preview kernel (Karras 2012 radix-tree Barnes-Hut).
// Operates directly on raw (potentially non-watertight) surface triangles in SI metres.
// E(3)-equivariant Euclidean smoothlog + Pade-[2/2] Green kernel with Buckingham-Pi
// Reynolds scaling; zero heap allocations inside OpenMP parallel regions.

#include <algorithm>
#include <atomic>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace cfd_solver::globe {

inline constexpr double kPi = 3.14159265358979323846;
inline constexpr int32_t kBhStackCap = 96;

struct BhNode {
    double bmin[3]{}, bmax[3]{};
    double cx = 0.0, cy = 0.0, cz = 0.0, total_area = 0.0;
    double nx = 0.0, ny = 0.0, nz = 0.0;
    double monopole_q = 0.0;
    double dipole_m[3]{};
    double diag_len = 0.0;
    int32_t left = -1, right = -1, leaf_tri_idx = -1;
};

struct GlobeTelemetry {
    double tree_build_ms = 0.0, surf_eval_ms = 0.0, query_eval_ms = 0.0;
    double avg_tree_visits = 0.0;
    double cl_est = 0.0, cd_p_est = 0.0, cd_f_est = 0.0, reynolds_num = 0.0;
};

namespace detail {

struct ValidTri {
    int64_t orig_face = -1;
    double bmin[3]{}, bmax[3]{};
    double cx = 0.0, cy = 0.0, cz = 0.0, area = 0.0;
    double nx = 0.0, ny = 0.0, nz = 0.0;
    double monopole_q = 0.0;
    double dipole_m[3]{};
};

struct MortonEntry { uint32_t code = 0; int32_t tri_idx = 0; };
struct KernelParams { double inv_l_ref = 1.0, eps2 = 1e-4, c_mono = 0.0, c_dip = 0.0; };

inline double elapsed_ms(const std::chrono::steady_clock::time_point& t0) noexcept {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}
inline bool finite3(const double* v) noexcept {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}
inline double box_diag(const double bmin[3], const double bmax[3]) noexcept {
    const double dx = bmax[0] - bmin[0], dy = bmax[1] - bmin[1], dz = bmax[2] - bmin[2];
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}
inline bool point_in_aabb(double px, double py, double pz, const double lo[3], const double hi[3]) noexcept {
    return px >= lo[0] && px <= hi[0] && py >= lo[1] && py <= hi[1] && pz >= lo[2] && pz <= hi[2];
}
inline uint32_t expand_bits_10(uint32_t v) noexcept {
    v &= 0x3FFu;
    v = (v | (v << 16)) & 0x030000FFu;
    v = (v | (v <<  8)) & 0x0300F00Fu;
    v = (v | (v <<  4)) & 0x030C30C3u;
    return (v | (v << 2)) & 0x09249249u;
}
inline uint32_t morton3d_30(double ux, double uy, double uz) noexcept {
    const auto q = [](double u) noexcept { return static_cast<uint32_t>(std::clamp(u * 1024.0, 0.0, 1023.0)); };
    return (expand_bits_10(q(ux)) << 2) | (expand_bits_10(q(uy)) << 1) | expand_bits_10(q(uz));
}
inline int32_t karras_delta(const MortonEntry* sorted, int32_t m, int32_t i, int32_t j) noexcept {
    if (j < 0 || j >= m) return -1;
    if (sorted[i].code != sorted[j].code) return std::countl_zero(sorted[i].code ^ sorted[j].code);
    return 32 + std::countl_zero(static_cast<uint32_t>(i) ^ static_cast<uint32_t>(j));
}
inline void karras_determine_range(
    const MortonEntry* s, int32_t m, int32_t i, int32_t& first_out, int32_t& last_out) noexcept {
    const int32_t d = (karras_delta(s, m, i, i + 1) - karras_delta(s, m, i, i - 1) >= 0) ? 1 : -1;
    const int32_t dmin = karras_delta(s, m, i, i - d);
    int64_t l_max = 2;
    for (;;) {
        const int64_t p = int64_t{i} + l_max * d;
        if (p < 0 || p >= int64_t{m} || karras_delta(s, m, i, static_cast<int32_t>(p)) <= dmin) break;
        l_max <<= 1;
    }
    int64_t l = 0;
    for (int64_t t = l_max >> 1; t >= 1; t >>= 1) {
        const int64_t p = int64_t{i} + (l + t) * d;
        if (p >= 0 && p < int64_t{m} && karras_delta(s, m, i, static_cast<int32_t>(p)) > dmin) l += t;
    }
    const int32_t j = static_cast<int32_t>(int64_t{i} + l * d);
    first_out = std::min(i, j);
    last_out = std::max(i, j);
}
inline int32_t karras_find_split(const MortonEntry* s, int32_t m, int32_t first, int32_t last) noexcept {
    const int32_t common = karras_delta(s, m, first, last);
    int32_t split = first, step = last - first;
    do {
        step = (step + 1) >> 1;
        const int32_t next = split + step;
        if (next < last && karras_delta(s, m, first, next) > common) split = next;
    } while (step > 1);
    return split;
}

// E(3)-equivariant Pade-[2/2] Green kernel with smoothlog eta = ln(1 + r_eps / L_ref).
// monopole_q = A*|u_inf.n| and dipole_m = A*(u_inf.n)*n resist normal flips and reflections.
inline void accum_green_kernel(
    double px, double py, double pz, double sx, double sy, double sz,
    double q_mono, const double m_dip[3], const KernelParams& kp,
    double& ux, double& uy, double& uz) noexcept {
    const double dx = px - sx, dy = py - sy, dz = pz - sz;
    const double r2_eps = dx * dx + dy * dy + dz * dz + kp.eps2;
    const double r_eps = std::sqrt(r2_eps);
    const double inv_r2 = 1.0 / r2_eps, inv_r3 = inv_r2 / r_eps;
    const double eta = std::log(1.0 + r_eps * kp.inv_l_ref), eta2 = eta * eta;
    const double pade_m = (1.0 + 0.50 * eta + 0.12 * eta2) / (1.0 + 1.80 * eta + 1.25 * eta2);
    const double pade_d = (1.0 + 0.35 * eta + 0.08 * eta2) / (1.0 + 1.20 * eta + 0.70 * eta2);
    const double gm = kp.c_mono * pade_m * q_mono * inv_r3;
    const double ds = kp.c_dip * pade_d * inv_r3;
    const double qp = 3.0 * (m_dip[0] * dx + m_dip[1] * dy + m_dip[2] * dz) * inv_r2;
    ux += gm * dx - ds * (qp * dx - m_dip[0]);
    uy += gm * dy - ds * (qp * dy - m_dip[1]);
    uz += gm * dz - ds * (qp * dz - m_dip[2]);
}

inline void eval_point_velocity(
    double px, double py, double pz, int32_t self_tri_idx,
    const BhNode* nodes, int32_t n_nodes, const ValidTri* tris, int32_t n_tris,
    double theta_mac, const KernelParams& kp,
    double& uix, double& uiy, double& uiz, double& visits_out) noexcept {
    uix = uiy = uiz = visits_out = 0.0;
    if (n_tris <= 0) return;
    if (theta_mac <= 0.0 || n_nodes <= 0) {
        double visits = 0.0;
        for (int32_t t = 0; t < n_tris; ++t) {
            if (t == self_tri_idx) continue;
            const ValidTri& tr = tris[t];
            accum_green_kernel(px, py, pz, tr.cx, tr.cy, tr.cz, tr.monopole_q, tr.dipole_m, kp, uix, uiy, uiz);
            visits += 1.0;
        }
        visits_out = visits;
        return;
    }
    const double theta2 = theta_mac * theta_mac;
    int32_t stack[kBhStackCap];
    int32_t sp = 0;
    stack[sp++] = 0;
    double visits = 0.0;
    while (sp > 0) {
        const BhNode& nd = nodes[stack[--sp]];
        visits += 1.0;
        if (nd.leaf_tri_idx >= 0) {
            if (nd.leaf_tri_idx != self_tri_idx) {
                accum_green_kernel(px, py, pz, nd.cx, nd.cy, nd.cz, nd.monopole_q, nd.dipole_m, kp, uix, uiy, uiz);
            }
            continue;
        }
        const double dx = px - nd.cx, dy = py - nd.cy, dz = pz - nd.cz;
        const bool far_ok = (nd.diag_len * nd.diag_len < theta2 * (dx * dx + dy * dy + dz * dz)) &&
                            !point_in_aabb(px, py, pz, nd.bmin, nd.bmax);
        if (far_ok || sp + 2 > kBhStackCap) {
            accum_green_kernel(px, py, pz, nd.cx, nd.cy, nd.cz, nd.monopole_q, nd.dipole_m, kp, uix, uiy, uiz);
        } else {
            stack[sp++] = nd.right;
            stack[sp++] = nd.left;
        }
    }
    visits_out = visits;
}

inline double flat_plate_cf(double re) noexcept {
    const double re_s = std::max(re, 1.0);
    const double cf_lam = 1.328 / std::sqrt(re_s), cf_turb = 0.074 / std::pow(re_s, 0.2);
    const double w = 1.0 / (1.0 + std::exp(-std::clamp((std::log10(re_s) - 5.7) * 4.0, -40.0, 40.0)));
    return std::min((1.0 - w) * cf_lam + w * cf_turb, 2.0);
}

inline void build_radix_bh_tree(
    const std::vector<ValidTri>& tris, const double gmin[3], const double gmax[3], std::vector<BhNode>& nodes) {
    const int32_t m = static_cast<int32_t>(tris.size());
    if (m <= 0) { nodes.clear(); return; }
    const double sx = gmax[0] - gmin[0], sy = gmax[1] - gmin[1], sz = gmax[2] - gmin[2];
    std::vector<MortonEntry> sorted(static_cast<size_t>(m));
    for (int32_t i = 0; i < m; ++i) {
        const ValidTri& tr = tris[static_cast<size_t>(i)];
        sorted[static_cast<size_t>(i)] = {
            morton3d_30(sx > 0.0 ? (tr.cx - gmin[0]) / sx : 0.5,
                         sy > 0.0 ? (tr.cy - gmin[1]) / sy : 0.5,
                         sz > 0.0 ? (tr.cz - gmin[2]) / sz : 0.5), i};
    }
    std::sort(sorted.begin(), sorted.end(), [](const MortonEntry& a, const MortonEntry& b) {
        return (a.code != b.code) ? (a.code < b.code) : (a.tri_idx < b.tri_idx);
    });
    const int32_t n_nodes = (m == 1) ? 1 : (2 * m - 1);
    const int32_t leaf_off = (m == 1) ? 0 : (m - 1);
    nodes.assign(static_cast<size_t>(n_nodes), BhNode{});
    for (int32_t i = 0; i < m; ++i) {
        const int32_t ti = sorted[static_cast<size_t>(i)].tri_idx;
        const ValidTri& tr = tris[static_cast<size_t>(ti)];
        BhNode& lf = nodes[static_cast<size_t>(leaf_off + i)];
        for (int k = 0; k < 3; ++k) {
            lf.bmin[k] = tr.bmin[k]; lf.bmax[k] = tr.bmax[k]; lf.dipole_m[k] = tr.dipole_m[k];
        }
        lf.cx = tr.cx; lf.cy = tr.cy; lf.cz = tr.cz; lf.total_area = tr.area;
        lf.nx = tr.area * tr.nx; lf.ny = tr.area * tr.ny; lf.nz = tr.area * tr.nz;
        lf.monopole_q = tr.monopole_q; lf.diag_len = box_diag(lf.bmin, lf.bmax); lf.leaf_tri_idx = ti;
    }
    if (m == 1) return;

    std::atomic<bool> build_failed{false};
    #pragma omp parallel
    {
        #pragma omp for schedule(static)
        for (int32_t i = 0; i < m - 1; ++i) {
            try {
                int32_t first = 0, last = 0;
                karras_determine_range(sorted.data(), m, i, first, last);
                const int32_t split = karras_find_split(sorted.data(), m, first, last);
                BhNode& nd = nodes[static_cast<size_t>(i)];
                nd.left = (split == first) ? (leaf_off + split) : split;
                nd.right = (split + 1 == last) ? (leaf_off + split + 1) : (split + 1);
                nd.leaf_tri_idx = -1;
            } catch (...) {
                build_failed.store(true, std::memory_order_relaxed);
            }
        }
    }
    if (build_failed.load(std::memory_order_relaxed)) {
        throw std::runtime_error("GLOBE radix-tree build failed in OpenMP region");
    }

    // Iterative post-order traversal for stack-safe deterministic bottom-up aggregation.
    std::vector<int32_t> order, stack;
    order.reserve(static_cast<size_t>(n_nodes));
    stack.reserve(static_cast<size_t>(std::min<int32_t>(n_nodes, 128)));
    stack.push_back(0);
    while (!stack.empty()) {
        const int32_t idx = stack.back();
        stack.pop_back();
        order.push_back(idx);
        const BhNode& nd = nodes[static_cast<size_t>(idx)];
        if (nd.leaf_tri_idx < 0) { stack.push_back(nd.left); stack.push_back(nd.right); }
    }
    for (int64_t pos = static_cast<int64_t>(order.size()) - 1; pos >= 0; --pos) {
        BhNode& nd = nodes[static_cast<size_t>(order[static_cast<size_t>(pos)])];
        if (nd.leaf_tri_idx >= 0) continue;
        const BhNode& lc = nodes[static_cast<size_t>(nd.left)];
        const BhNode& rc = nodes[static_cast<size_t>(nd.right)];
        for (int k = 0; k < 3; ++k) {
            nd.bmin[k] = std::min(lc.bmin[k], rc.bmin[k]);
            nd.bmax[k] = std::max(lc.bmax[k], rc.bmax[k]);
            nd.dipole_m[k] = lc.dipole_m[k] + rc.dipole_m[k];
        }
        const double area_sum = lc.total_area + rc.total_area;
        const double inv_a = (area_sum > 0.0) ? (1.0 / area_sum) : 0.0;
        nd.total_area = area_sum;
        nd.cx = (lc.total_area * lc.cx + rc.total_area * rc.cx) * inv_a;
        nd.cy = (lc.total_area * lc.cy + rc.total_area * rc.cy) * inv_a;
        nd.cz = (lc.total_area * lc.cz + rc.total_area * rc.cz) * inv_a;
        nd.nx = lc.nx + rc.nx; nd.ny = lc.ny + rc.ny; nd.nz = lc.nz + rc.nz;
        nd.monopole_q = lc.monopole_q + rc.monopole_q;
        nd.diag_len = box_diag(nd.bmin, nd.bmax);
    }
}

}  // namespace detail

inline GlobeTelemetry evaluate_globe_preview(
    int64_t n_verts,
    const double* verts_xyz,
    int64_t n_faces,
    const int32_t* faces,
    const double u_inf[3],
    double rho,
    double nu,
    double p_inf,
    int64_t n_query,
    const double* query_xyz,     // nullable if n_query == 0
    double theta_mac,
    double* cp_surf_out,         // [n_faces] nullable
    double* tau_w_surf_out,      // [3*n_faces] nullable
    double* u_query_out,         // [3*n_query] nullable
    double* cp_query_out         // [n_query] nullable
) {
    if (n_verts < 0 || n_faces < 0 || n_query < 0)
        throw std::invalid_argument("evaluate_globe_preview: negative array length");
    if (!u_inf || !detail::finite3(u_inf))
        throw std::invalid_argument("evaluate_globe_preview: invalid u_inf");
    if (!std::isfinite(rho) || rho <= 0.0 || !std::isfinite(nu) || nu <= 0.0 ||
        !std::isfinite(p_inf) || !std::isfinite(theta_mac))
        throw std::invalid_argument("evaluate_globe_preview: invalid fluid or MAC parameter");
    (void)p_inf;
    if (n_faces > 0 && (!verts_xyz || !faces || n_verts <= 0))
        throw std::invalid_argument("evaluate_globe_preview: null surface buffers");
    if (n_query > 0 && !query_xyz)
        throw std::invalid_argument("evaluate_globe_preview: null query_xyz");
    if (n_verts > std::numeric_limits<int32_t>::max() || n_faces > std::numeric_limits<int32_t>::max())
        throw std::invalid_argument("evaluate_globe_preview: mesh exceeds int32 index range");

    const double ufx = u_inf[0], ufy = u_inf[1], ufz = u_inf[2];
    const double u_inf_sq = ufx * ufx + ufy * ufy + ufz * ufz, u_mag = std::sqrt(u_inf_sq);
    if (cp_surf_out) std::fill_n(cp_surf_out, n_faces, 0.0);
    if (tau_w_surf_out) std::fill_n(tau_w_surf_out, 3 * n_faces, 0.0);

    GlobeTelemetry tel{};
    const auto t_build0 = std::chrono::steady_clock::now();
    std::vector<detail::ValidTri> tris;
    tris.reserve(static_cast<size_t>(n_faces));
    const double inf = std::numeric_limits<double>::infinity();
    double gmin[3] = {inf, inf, inf}, gmax[3] = {-inf, -inf, -inf};
    double total_area = 0.0, area_cx = 0.0, area_cy = 0.0, area_cz = 0.0;

    for (int64_t f = 0; f < n_faces; ++f) {
        const int32_t i0 = faces[3 * f], i1 = faces[3 * f + 1], i2 = faces[3 * f + 2];
        if (i0 < 0 || i0 >= n_verts || i1 < 0 || i1 >= n_verts || i2 < 0 || i2 >= n_verts)
            throw std::invalid_argument("evaluate_globe_preview: face index out of bounds");
        const double* p0 = verts_xyz + 3 * int64_t{i0};
        const double* p1 = verts_xyz + 3 * int64_t{i1};
        const double* p2 = verts_xyz + 3 * int64_t{i2};
        if (!detail::finite3(p0) || !detail::finite3(p1) || !detail::finite3(p2))
            throw std::invalid_argument("evaluate_globe_preview: non-finite vertex coordinate");
        const double e1x = p1[0] - p0[0], e1y = p1[1] - p0[1], e1z = p1[2] - p0[2];
        const double e2x = p2[0] - p0[0], e2y = p2[1] - p0[1], e2z = p2[2] - p0[2];
        const double crx = e1y * e2z - e1z * e2y, cry = e1z * e2x - e1x * e2z, crz = e1x * e2y - e1y * e2x;
        const double twice_area = std::sqrt(crx * crx + cry * cry + crz * crz);
        const double e_scale = e1x * e1x + e1y * e1y + e1z * e1z + e2x * e2x + e2y * e2y + e2z * e2z;
        if (!(twice_area > 1.0e-30) || !(twice_area > 1.0e-14 * e_scale)) continue;
        const double area = 0.5 * twice_area, inv_2a = 1.0 / twice_area;
        const double nx = crx * inv_2a, ny = cry * inv_2a, nz = crz * inv_2a;
        const double un = ufx * nx + ufy * ny + ufz * nz;
        detail::ValidTri tr{};
        tr.orig_face = f;
        tr.cx = (p0[0] + p1[0] + p2[0]) / 3.0;
        tr.cy = (p0[1] + p1[1] + p2[1]) / 3.0;
        tr.cz = (p0[2] + p1[2] + p2[2]) / 3.0;
        tr.area = area; tr.nx = nx; tr.ny = ny; tr.nz = nz; tr.monopole_q = area * std::abs(un);
        tr.dipole_m[0] = area * un * nx; tr.dipole_m[1] = area * un * ny; tr.dipole_m[2] = area * un * nz;
        for (int k = 0; k < 3; ++k) {
            tr.bmin[k] = std::min({p0[k], p1[k], p2[k]}); tr.bmax[k] = std::max({p0[k], p1[k], p2[k]});
            gmin[k] = std::min(gmin[k], tr.bmin[k]); gmax[k] = std::max(gmax[k], tr.bmax[k]);
        }
        tris.push_back(tr);
        total_area += area; area_cx += area * tr.cx; area_cy += area * tr.cy; area_cz += area * tr.cz;
    }

    if (tris.empty() || u_mag <= 0.0) {
        tel.tree_build_ms = detail::elapsed_ms(t_build0);
        for (int64_t q = 0; q < n_query; ++q) {
            if (!detail::finite3(query_xyz + 3 * q))
                throw std::invalid_argument("evaluate_globe_preview: non-finite query coordinate");
            if (u_query_out) { u_query_out[3 * q] = ufx; u_query_out[3 * q + 1] = ufy; u_query_out[3 * q + 2] = ufz; }
            if (cp_query_out) cp_query_out[q] = 0.0;
        }
        return tel;
    }

    // Strictly E(3)-invariant characteristic length: max(2 * R_max about area centroid, sqrt(A)).
    const double cbar_x = area_cx / total_area, cbar_y = area_cy / total_area, cbar_z = area_cz / total_area;
    double r_max2 = 0.0;
    for (const auto& tr : tris) {
        for (int k = 0; k < 3; ++k) {
            const double* pk = verts_xyz + 3 * int64_t{faces[3 * tr.orig_face + k]};
            const double dx = pk[0] - cbar_x, dy = pk[1] - cbar_y, dz = pk[2] - cbar_z;
            r_max2 = std::max(r_max2, dx * dx + dy * dy + dz * dz);
        }
    }
    const double l_ref = std::max({2.0 * std::sqrt(r_max2), std::sqrt(total_area), 1.0e-12});
    const double a_ref = std::max(0.5 * total_area, 1.0e-18);
    const double reynolds = (u_mag * l_ref) / nu;
    const double pi_re = 1.0 / (1.0 + std::pow(std::max(reynolds, 1.0) / 1.0e5, 0.25));
    const double cf_base = detail::flat_plate_cf(reynolds);
    const double eps = 0.08 * l_ref, q_dyn = 0.5 * rho * u_inf_sq;
    const detail::KernelParams kp{1.0 / l_ref, eps * eps,
        (0.25 * (0.25 + 0.75 * pi_re)) / (4.0 * kPi), (2.20 * l_ref) / (4.0 * kPi)};

    std::vector<BhNode> nodes;
    if (theta_mac > 0.0) detail::build_radix_bh_tree(tris, gmin, gmax, nodes);
    tel.tree_build_ms = detail::elapsed_ms(t_build0);
    tel.reynolds_num = reynolds;

    const int32_t n_tris = static_cast<int32_t>(tris.size()), n_nodes = static_cast<int32_t>(nodes.size());
    const double ux_hat = ufx / u_mag, uy_hat = ufy / u_mag, uz_hat = ufz / u_mag;
    const auto t_surf0 = std::chrono::steady_clock::now();
    std::atomic<bool> omp_failed{false};
    double sum_pfx = 0.0, sum_pfy = 0.0, sum_pfz = 0.0;
    double sum_ffx = 0.0, sum_ffy = 0.0, sum_ffz = 0.0, sum_visits = 0.0;

    #pragma omp parallel
    {
        double l_pfx = 0.0, l_pfy = 0.0, l_pfz = 0.0, l_ffx = 0.0, l_ffy = 0.0, l_ffz = 0.0, l_visits = 0.0;
        #pragma omp for schedule(static)
        for (int32_t t = 0; t < n_tris; ++t) {
            try {
                const detail::ValidTri& tr = tris[static_cast<size_t>(t)];
                double uix = 0.0, uiy = 0.0, uiz = 0.0, visits = 0.0;
                detail::eval_point_velocity(tr.cx, tr.cy, tr.cz, t, nodes.data(), n_nodes,
                                            tris.data(), n_tris, theta_mac, kp, uix, uiy, uiz, visits);
                l_visits += visits;
                const double urx = ufx + uix, ury = ufy + uiy, urz = ufz + uiz;
                const double urn = urx * tr.nx + ury * tr.ny + urz * tr.nz;
                const double utx = urx - urn * tr.nx, uty = ury - urn * tr.ny, utz = urz - urn * tr.nz;
                const double ut_sq = utx * utx + uty * uty + utz * utz;
                const double cp = std::clamp(1.0 - ut_sq / u_inf_sq, -6.0, 1.0);
                double twx = 0.0, twy = 0.0, twz = 0.0;
                if (std::sqrt(ut_sq) > 1.0e-15 * u_mag) {
                    const double s = cf_base * 0.5 * rho * u_mag;
                    twx = s * utx; twy = s * uty; twz = s * utz;
                }
                const int64_t f = tr.orig_face;
                if (cp_surf_out) cp_surf_out[f] = cp;
                if (tau_w_surf_out) {
                    tau_w_surf_out[3 * f] = twx; tau_w_surf_out[3 * f + 1] = twy; tau_w_surf_out[3 * f + 2] = twz;
                }
                const double fp_c = -cp * q_dyn * tr.area;
                l_pfx += fp_c * tr.nx; l_pfy += fp_c * tr.ny; l_pfz += fp_c * tr.nz;
                l_ffx += twx * tr.area; l_ffy += twy * tr.area; l_ffz += twz * tr.area;
            } catch (...) { omp_failed.store(true, std::memory_order_relaxed); }
        }
        #pragma omp critical
        {
            sum_pfx += l_pfx; sum_pfy += l_pfy; sum_pfz += l_pfz;
            sum_ffx += l_ffx; sum_ffy += l_ffy; sum_ffz += l_ffz; sum_visits += l_visits;
        }
    }
    if (omp_failed.load(std::memory_order_relaxed))
        throw std::runtime_error("evaluate_globe_preview: surface OpenMP kernel failed");

    tel.surf_eval_ms = detail::elapsed_ms(t_surf0);
    tel.avg_tree_visits = sum_visits / static_cast<double>(n_tris);
    const double q_area = q_dyn * a_ref;
    const double fp_drag = sum_pfx * ux_hat + sum_pfy * uy_hat + sum_pfz * uz_hat;
    const double ff_drag = sum_ffx * ux_hat + sum_ffy * uy_hat + sum_ffz * uz_hat;
    const double ft_drag = fp_drag + ff_drag;
    const double fl_x = (sum_pfx + sum_ffx) - ft_drag * ux_hat;
    const double fl_y = (sum_pfy + sum_ffy) - ft_drag * uy_hat;
    const double fl_z = (sum_pfz + sum_ffz) - ft_drag * uz_hat;
    tel.cd_p_est = fp_drag / q_area;
    tel.cd_f_est = ff_drag / q_area;
    tel.cl_est = std::sqrt(fl_x * fl_x + fl_y * fl_y + fl_z * fl_z) / q_area;

    if (n_query > 0) {
        const auto t_q0 = std::chrono::steady_clock::now();
        std::atomic<bool> q_failed{false}, q_bad_input{false};
        #pragma omp parallel
        {
            #pragma omp for schedule(static)
            for (int64_t q = 0; q < n_query; ++q) {
                try {
                    const double* qp = query_xyz + 3 * q;
                    if (!detail::finite3(qp)) { q_bad_input.store(true, std::memory_order_relaxed); continue; }
                    double uix = 0.0, uiy = 0.0, uiz = 0.0, visits = 0.0;
                    detail::eval_point_velocity(qp[0], qp[1], qp[2], -1, nodes.data(), n_nodes,
                                                tris.data(), n_tris, theta_mac, kp, uix, uiy, uiz, visits);
                    const double ux = ufx + uix, uy = ufy + uiy, uz = ufz + uiz;
                    if (u_query_out) { u_query_out[3 * q] = ux; u_query_out[3 * q + 1] = uy; u_query_out[3 * q + 2] = uz; }
                    if (cp_query_out) cp_query_out[q] = std::clamp(1.0 - (ux * ux + uy * uy + uz * uz) / u_inf_sq, -6.0, 1.0);
                } catch (...) { q_failed.store(true, std::memory_order_relaxed); }
            }
        }
        if (q_bad_input.load(std::memory_order_relaxed))
            throw std::invalid_argument("evaluate_globe_preview: non-finite query coordinate");
        if (q_failed.load(std::memory_order_relaxed))
            throw std::runtime_error("evaluate_globe_preview: query OpenMP kernel failed");
        tel.query_eval_ms = detail::elapsed_ms(t_q0);
    }
    return tel;
}

}  // namespace cfd_solver::globe
