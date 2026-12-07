#pragma once

#include "radiation_common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace cfd_solver::rad {

struct S2STriangle {
    Vec3 v0, v1, v2;
    Vec3 normal;
    Vec3 centroid;
    double area = 0.0;
    int32_t surf_id = -1;
};

struct S2SBvhNode {
    Vec3 bmin{1e30, 1e30, 1e30};
    Vec3 bmax{-1e30, -1e30, -1e30};
    int32_t left = -1;
    int32_t right = -1;
    int32_t start = 0;
    int32_t count = 0;
};

inline bool ray_aabb_hit(const Vec3& orig, const Vec3& inv_d, double t_max, const Vec3& bmin, const Vec3& bmax) noexcept {
    double tmin = 0.0, tmax = t_max;
    const double o[3]{orig.x, orig.y, orig.z};
    const double id[3]{inv_d.x, inv_d.y, inv_d.z};
    const double mn[3]{bmin.x, bmin.y, bmin.z};
    const double mx[3]{bmax.x, bmax.y, bmax.z};
    for (int a = 0; a < 3; ++a) {
        double t1 = (mn[a] - o[a]) * id[a];
        double t2 = (mx[a] - o[a]) * id[a];
        if (t1 > t2) std::swap(t1, t2);
        tmin = (std::max)(tmin, t1);
        tmax = (std::min)(tmax, t2);
        if (tmin > tmax) return false;
    }
    return true;
}

inline bool ray_tri_hit(const Vec3& orig, const Vec3& dir, double t_max, const S2STriangle& tri) noexcept {
    const Vec3 e1 = tri.v1 - tri.v0;
    const Vec3 e2 = tri.v2 - tri.v0;
    const Vec3 pvec = cross_vec(dir, e2);
    const double det = dot(e1, pvec);
    if (std::abs(det) < 1e-18) return false;
    const double inv_det = 1.0 / det;
    const Vec3 tvec = orig - tri.v0;
    const double u = dot(tvec, pvec) * inv_det;
    if (u < -1e-7 || u > 1.0 + 1e-7) return false;
    const Vec3 qvec = cross_vec(tvec, e1);
    const double v = dot(dir, qvec) * inv_det;
    if (v < -1e-7 || u + v > 1.0 + 1e-7) return false;
    const double t = dot(e2, qvec) * inv_det;
    return (t > 1e-7 && t < t_max - 1e-7);
}

class S2SBvh {
public:
    void build(std::vector<S2STriangle> tris) {
        tris_ = std::move(tris);
        tri_idx_.resize(tris_.size());
        std::iota(tri_idx_.begin(), tri_idx_.end(), 0);
        nodes_.clear();
        if (!tris_.empty()) {
            nodes_.reserve(tris_.size() * 2);
            build_node(0, static_cast<int32_t>(tris_.size()));
        }
    }

    bool occluded(const Vec3& p0, const Vec3& p1, int32_t surf_i, int32_t surf_j) const noexcept {
        if (nodes_.empty()) return false;
        const Vec3 seg = p1 - p0;
        const double dist = norm(seg);
        if (dist <= 1e-12) return false;
        const Vec3 dir = seg / dist;
        const Vec3 inv_d{
            std::abs(dir.x) > 1e-18 ? 1.0 / dir.x : 1e18,
            std::abs(dir.y) > 1e-18 ? 1.0 / dir.y : 1e18,
            std::abs(dir.z) > 1e-18 ? 1.0 / dir.z : 1e18,
        };
        int32_t stack[64];
        int sp = 0;
        stack[sp++] = 0;
        while (sp > 0) {
            const auto& nd = nodes_[static_cast<size_t>(stack[--sp])];
            if (!ray_aabb_hit(p0, inv_d, dist, nd.bmin, nd.bmax)) continue;
            if (nd.count > 0) {
                for (int32_t k = 0; k < nd.count; ++k) {
                    const auto& tri = tris_[static_cast<size_t>(tri_idx_[static_cast<size_t>(nd.start + k)])];
                    if (tri.surf_id == surf_i || tri.surf_id == surf_j) continue;
                    if (ray_tri_hit(p0, dir, dist, tri)) return true;
                }
            } else {
                if (nd.left >= 0 && sp < 63) stack[sp++] = nd.left;
                if (nd.right >= 0 && sp < 63) stack[sp++] = nd.right;
            }
        }
        return false;
    }

private:
    std::vector<S2STriangle> tris_;
    std::vector<int32_t> tri_idx_;
    std::vector<S2SBvhNode> nodes_;

    int32_t build_node(int32_t start, int32_t count) {
        const int32_t nid = static_cast<int32_t>(nodes_.size());
        nodes_.emplace_back();
        Vec3 mn{1e30, 1e30, 1e30}, mx{-1e30, -1e30, -1e30};
        for (int32_t k = start; k < start + count; ++k) {
            const auto& t = tris_[static_cast<size_t>(tri_idx_[static_cast<size_t>(k)])];
            for (const Vec3& v : {t.v0, t.v1, t.v2}) {
                mn.x = (std::min)(mn.x, v.x); mn.y = (std::min)(mn.y, v.y); mn.z = (std::min)(mn.z, v.z);
                mx.x = (std::max)(mx.x, v.x); mx.y = (std::max)(mx.y, v.y); mx.z = (std::max)(mx.z, v.z);
            }
        }
        nodes_[static_cast<size_t>(nid)].bmin = mn;
        nodes_[static_cast<size_t>(nid)].bmax = mx;
        if (count <= 4) {
            nodes_[static_cast<size_t>(nid)].start = start;
            nodes_[static_cast<size_t>(nid)].count = count;
            return nid;
        }
        const Vec3 ext = mx - mn;
        const int ax = (ext.x >= ext.y && ext.x >= ext.z) ? 0 : ((ext.y >= ext.z) ? 1 : 2);
        auto coord = [ax](const Vec3& c) { return (ax == 0) ? c.x : ((ax == 1) ? c.y : c.z); };
        const int32_t mid = start + count / 2;
        std::nth_element(tri_idx_.begin() + start, tri_idx_.begin() + mid, tri_idx_.begin() + start + count,
                         [&](int32_t a, int32_t b) {
                             return coord(tris_[static_cast<size_t>(a)].centroid) < coord(tris_[static_cast<size_t>(b)].centroid);
                         });
        const int32_t lc = build_node(start, mid - start);
        const int32_t rc = build_node(mid, start + count - mid);
        nodes_[static_cast<size_t>(nid)].left = lc;
        nodes_[static_cast<size_t>(nid)].right = rc;
        return nid;
    }
};

struct TriQPt { Vec3 pos; double w; };

inline void generate_tri_quad_pts(const S2STriangle& tri, int subdiv, std::vector<TriQPt>& out) {
    out.clear();
    static constexpr double c1 = 1.0 / 3.0, w1 = 0.225;
    static constexpr double a2 = 0.059715871789770, b2 = 0.470142064105115, w2 = 0.132394152788506;
    static constexpr double a3 = 0.797426985353087, b3 = 0.101286507323456, w3 = 0.125939180544827;
    static constexpr double pts[7][3] = {
        {c1, c1, c1},
        {a2, b2, b2}, {b2, a2, b2}, {b2, b2, a2},
        {a3, b3, b3}, {b3, a3, b3}, {b3, b3, a3}
    };
    static constexpr double wts[7] = {w1, w2, w2, w2, w3, w3, w3};
    const double inv_s = 1.0 / subdiv;
    const double sub_a = tri.area / (subdiv * subdiv);
    auto ev = [&](double u, double v) { return tri.v0 * (1.0 - u - v) + tri.v1 * u + tri.v2 * v; };
    for (int i = 0; i < subdiv; ++i) {
        for (int j = 0; j < subdiv - i; ++j) {
            const double u0 = i * inv_s, v0 = j * inv_s, u1 = (i + 1) * inv_s, v1 = j * inv_s, u2 = i * inv_s, v2 = (j + 1) * inv_s;
            for (int q = 0; q < 7; ++q) {
                out.push_back({ev(pts[q][0] * u0 + pts[q][1] * u1 + pts[q][2] * u2, pts[q][0] * v0 + pts[q][1] * v1 + pts[q][2] * v2), sub_a * wts[q]});
            }
            if (i + j + 1 < subdiv) {
                const double d0u = (i + 1) * inv_s, d0v = j * inv_s, d1u = (i + 1) * inv_s, d1v = (j + 1) * inv_s, d2u = i * inv_s, d2v = (j + 1) * inv_s;
                for (int q = 0; q < 7; ++q) {
                    out.push_back({ev(pts[q][0] * d0u + pts[q][1] * d1u + pts[q][2] * d2u, pts[q][0] * d0v + pts[q][1] * d1v + pts[q][2] * d2v), sub_a * wts[q]});
                }
            }
        }
    }
}

inline int32_t compute_s2s_viewfactors_core(
    int32_t n_surfaces,
    const int32_t* vert_offsets,
    const double* verts_xyz,
    const double* inward_normals,
    const double* areas,
    const double* emissivities,
    const double* temperatures,
    int32_t enable_sinkhorn,
    double* vf_out,
    double* radiosity_out,
    double* q_net_out
) {
    if (n_surfaces <= 0 || !vert_offsets || !verts_xyz || !inward_normals || !areas || !vf_out) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    const int M = static_cast<int>(n_surfaces);
    std::vector<std::vector<Vec3>> loops(static_cast<size_t>(M));
    std::vector<Vec3> normals(static_cast<size_t>(M)), centroids(static_cast<size_t>(M));
    std::vector<std::pair<int32_t, int32_t>> tri_ranges(static_cast<size_t>(M));
    std::vector<S2STriangle> all_tris;

    for (int i = 0; i < M; ++i) {
        const size_t si = static_cast<size_t>(i);
        const int32_t v0 = vert_offsets[i], v1 = vert_offsets[i + 1];
        if (v1 - v0 < 3 || areas[i] <= 0.0) return CFD_SOLVER_INVALID_ARGUMENT;
        normals[si] = normalize_safe({inward_normals[3 * i], inward_normals[3 * i + 1], inward_normals[3 * i + 2]});
        loops[si].reserve(static_cast<size_t>(v1 - v0));
        Vec3 cen{};
        for (int32_t k = v0; k < v1; ++k) {
            const Vec3 p{verts_xyz[3 * k], verts_xyz[3 * k + 1], verts_xyz[3 * k + 2]};
            loops[si].push_back(p);
            cen += p;
        }
        centroids[si] = cen / static_cast<double>(v1 - v0);
        if (dot(cross_vec(loops[si][1] - loops[si][0], loops[si][2] - loops[si][0]), normals[si]) < 0.0) {
            std::reverse(loops[si].begin(), loops[si].end());
        }
        const int32_t t_start = static_cast<int32_t>(all_tris.size());
        for (size_t k = 1; k + 1 < loops[si].size(); ++k) {
            S2STriangle tr{loops[si][0], loops[si][k], loops[si][k + 1], normals[si], {}, 0.0, i};
            tr.centroid = (tr.v0 + tr.v1 + tr.v2) / 3.0;
            tr.area = 0.5 * norm(cross_vec(tr.v1 - tr.v0, tr.v2 - tr.v0));
            if (tr.area > 1e-24) all_tris.push_back(tr);
        }
        tri_ranges[si] = {t_start, static_cast<int32_t>(all_tris.size())};
    }

    S2SBvh bvh;
    bvh.build(all_tris);

    std::vector<double> xs, ws, xt, wt;
    gauss_legendre_nodes_weights(8, xs, ws);
    gauss_legendre_nodes_weights(9, xt, wt);
    for (double& v : xs) v = 0.5 * (v + 1.0);
    for (double& v : ws) v *= 0.5;
    for (double& v : xt) v = 0.5 * (v + 1.0);
    for (double& v : wt) v *= 0.5;

    std::vector<double> Gex(static_cast<size_t>(M * M), 0.0);
    std::vector<TriQPt> qi, qj;

    for (int i = 0; i < M; ++i) {
        const auto ri = tri_ranges[static_cast<size_t>(i)];
        for (int j = i + 1; j < M; ++j) {
            const auto rj = tri_ranges[static_cast<size_t>(j)];
            const double d2 = norm2(centroids[static_cast<size_t>(j)] - centroids[static_cast<size_t>(i)]);
            if (d2 < 1e-28) continue;

            bool j_front = false, i_front = false;
            for (const Vec3& p : loops[static_cast<size_t>(j)]) if (dot(p - centroids[static_cast<size_t>(i)], normals[static_cast<size_t>(i)]) > 1e-12) j_front = true;
            for (const Vec3& p : loops[static_cast<size_t>(i)]) if (dot(p - centroids[static_cast<size_t>(j)], normals[static_cast<size_t>(j)]) > 1e-12) i_front = true;
            if (!j_front || !i_front) continue;

            bool touching = false;
            for (const Vec3& va : loops[static_cast<size_t>(i)]) {
                for (const Vec3& vb : loops[static_cast<size_t>(j)]) {
                    if (norm2(va - vb) < 1e-18) { touching = true; break; }
                }
                if (touching) break;
            }

            // Porting fix #2: verify unoccluded visibility across multiple interior rays before Stokes shortcut
            bool stokes_clear = false;
            if (touching) {
                stokes_clear = !bvh.occluded(centroids[static_cast<size_t>(i)], centroids[static_cast<size_t>(j)], i, j);
                for (size_t k = 0; stokes_clear && k < loops[static_cast<size_t>(i)].size(); ++k) {
                    const Vec3 pi_in = centroids[static_cast<size_t>(i)] * 0.7 + loops[static_cast<size_t>(i)][k] * 0.3;
                    const Vec3 pj_in = centroids[static_cast<size_t>(j)] * 0.7 + loops[static_cast<size_t>(j)][k % loops[static_cast<size_t>(j)].size()] * 0.3;
                    if (bvh.occluded(pi_in, pj_in, i, j)) stokes_clear = false;
                }
            }

            double Gij = 0.0;
            if (stokes_clear) {
                const auto& li = loops[static_cast<size_t>(i)];
                const auto& lj = loops[static_cast<size_t>(j)];
                double contour = 0.0;
                for (size_t ei = 0; ei < li.size(); ++ei) {
                    const Vec3 a0 = li[ei], a1 = li[(ei + 1) % li.size()], e_i = a1 - a0;
                    for (size_t ej = 0; ej < lj.size(); ++ej) {
                        const Vec3 b0 = lj[ej], b1 = lj[(ej + 1) % lj.size()], e_j = b1 - b0;
                        const double e_dot = dot(e_i, e_j);
                        if (std::abs(e_dot) < 1e-24) continue;
                        if ((norm2(a0 - b0) < 1e-20 && norm2(a1 - b1) < 1e-20) ||
                            (norm2(a0 - b1) < 1e-20 && norm2(a1 - b0) < 1e-20)) {
                            contour += e_dot * (std::log(norm(e_i)) - 1.5);
                            continue;
                        }
                        double eint = 0.0;
                        for (int ks = 0; ks < 8; ++ks) {
                            const Vec3 ps = a0 + e_i * xs[static_cast<size_t>(ks)];
                            double inn = 0.0;
                            for (int kt = 0; kt < 9; ++kt) {
                                const Vec3 pt = b0 + e_j * xt[static_cast<size_t>(kt)];
                                inn += wt[static_cast<size_t>(kt)] * std::log((std::max)(norm(ps - pt), 1e-15));
                            }
                            eint += ws[static_cast<size_t>(ks)] * inn;
                        }
                        contour += e_dot * eint;
                    }
                }
                Gij = (std::max)(0.0, contour / (2.0 * kPi));
            } else {
                const double ratio = (std::max)(areas[i], areas[j]) / (std::max)(d2, 1e-16);
                const int subdiv = (touching || ratio > 0.3) ? 3 : ((ratio > 0.08) ? 2 : 1);
                for (int32_t ti = ri.first; ti < ri.second; ++ti) {
                    generate_tri_quad_pts(all_tris[static_cast<size_t>(ti)], subdiv, qi);
                    for (int32_t tj = rj.first; tj < rj.second; ++tj) {
                        generate_tri_quad_pts(all_tris[static_cast<size_t>(tj)], subdiv, qj);
                        for (const auto& pi : qi) {
                            for (const auto& pj : qj) {
                                const Vec3 r = pj.pos - pi.pos;
                                const double r2 = norm2(r);
                                if (r2 < 1e-24) continue;
                                const Vec3 rh = r / std::sqrt(r2);
                                const double ci = dot(all_tris[static_cast<size_t>(ti)].normal, rh);
                                const double cj = dot(all_tris[static_cast<size_t>(tj)].normal, -rh);
                                if (ci <= 1e-12 || cj <= 1e-12) continue;
                                if (!bvh.occluded(pi.pos, pj.pos, i, j)) {
                                    Gij += pi.w * pj.w * (ci * cj) / (kPi * r2);
                                }
                            }
                        }
                    }
                }
            }
            Gex[static_cast<size_t>(i * M + j)] = Gij;
            Gex[static_cast<size_t>(j * M + i)] = Gij;
        }
    }

    if (enable_sinkhorn != 0 && M > 0) {
        std::vector<double> rsum(static_cast<size_t>(M), 0.0), scale(static_cast<size_t>(M), 1.0);
        for (int it = 0; it < 120; ++it) {
            double max_e = 0.0;
            for (int i = 0; i < M; ++i) {
                double s = 0.0;
                for (int j = 0; j < M; ++j) s += Gex[static_cast<size_t>(i * M + j)];
                rsum[static_cast<size_t>(i)] = s;
                max_e = (std::max)(max_e, std::abs(s - areas[i]) / (std::max)(areas[i], 1e-30));
            }
            if (max_e < 1e-14) break;
            for (int i = 0; i < M; ++i) {
                scale[static_cast<size_t>(i)] = (rsum[static_cast<size_t>(i)] > 1e-30) ? std::sqrt(areas[i] / rsum[static_cast<size_t>(i)]) : 1.0;
            }
            for (int i = 0; i < M; ++i) {
                for (int j = 0; j < M; ++j) {
                    Gex[static_cast<size_t>(i * M + j)] *= scale[static_cast<size_t>(i)] * scale[static_cast<size_t>(j)];
                }
            }
        }
    }

    for (int i = 0; i < M; ++i) {
        const double inv_a = 1.0 / (std::max)(areas[i], 1e-30);
        for (int j = 0; j < M; ++j) vf_out[i * M + j] = Gex[static_cast<size_t>(i * M + j)] * inv_a;
    }

    if (emissivities && temperatures && (radiosity_out || q_net_out)) {
        std::vector<double> A(static_cast<size_t>(M * M), 0.0), rhs(static_cast<size_t>(M), 0.0);
        for (int i = 0; i < M; ++i) {
            const double eps = std::clamp(emissivities[i], 0.0, 1.0);
            const double eb = kSigmaSB * std::pow((std::max)(temperatures[i], 0.0), 4.0);
            const double refl = 1.0 - eps;
            for (int j = 0; j < M; ++j) A[static_cast<size_t>(i * M + j)] = ((i == j) ? 1.0 : 0.0) - refl * vf_out[i * M + j];
            rhs[static_cast<size_t>(i)] = eps * eb;
        }
        if (!solve_dense_lu_small(M, A, rhs)) {
            return CFD_SOLVER_INVARIANT_VIOLATED;
        }
        for (int i = 0; i < M; ++i) {
            if (radiosity_out) radiosity_out[i] = rhs[static_cast<size_t>(i)];
            if (q_net_out) {
                double h_i = 0.0;
                for (int j = 0; j < M; ++j) h_i += vf_out[i * M + j] * rhs[static_cast<size_t>(j)];
                q_net_out[i] = rhs[static_cast<size_t>(i)] - h_i;
            }
        }
    }
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver::rad
