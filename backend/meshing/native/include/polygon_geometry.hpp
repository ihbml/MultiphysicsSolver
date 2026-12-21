#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <utility>
#include <vector>

#include "difvm_mesh.hpp"

namespace cfd::hexcore {

struct QuantizedKey {
  int64_t x;
  int64_t y;
  int64_t z;

  bool operator==(const QuantizedKey& o) const noexcept {
    return x == o.x && y == o.y && z == o.z;
  }

  bool operator<(const QuantizedKey& o) const noexcept {
    if (x != o.x) return x < o.x;
    if (y != o.y) return y < o.y;
    return z < o.z;
  }
};

struct QuantizedKeyHash {
  std::size_t operator()(const QuantizedKey& k) const noexcept {
    std::size_t h1 = std::hash<int64_t>()(k.x);
    std::size_t h2 = std::hash<int64_t>()(k.y);
    std::size_t h3 = std::hash<int64_t>()(k.z);
    return h1 ^ (h2 << 1) ^ (h3 << 2);
  }
};

inline QuantizedKey quantize(const Vec3& p, double tol) noexcept {
  double inv = 1.0 / tol;
  return QuantizedKey{
      static_cast<int64_t>(std::llround(p.x * inv)),
      static_cast<int64_t>(std::llround(p.y * inv)),
      static_cast<int64_t>(std::llround(p.z * inv)),
  };
}

inline double computeTetAMIPS(const Vec3& v0, const Vec3& v1, const Vec3& v2, const Vec3& v3) noexcept {
  Vec3 e1 = v1 - v0;
  Vec3 e2 = v2 - v0;
  Vec3 e3 = v3 - v0;
  double det_j = dot(cross(e1, e2), e3);
  if (det_j <= 1e-18) {
    return 1e30;
  }

  double edge_sum_sq = (v0 - v1).norm2() + (v0 - v2).norm2() + (v0 - v3).norm2() +
                       (v1 - v2).norm2() + (v1 - v3).norm2() + (v2 - v3).norm2();

  double ratio = (27.0 / 16.0) * (edge_sum_sq * edge_sum_sq * edge_sum_sq) / (det_j * det_j);
  return std::cbrt(ratio);
}

inline std::pair<Vec3, Vec3> computePolygonNormalAndCentroid(
    const int64_t* face_nodes,
    size_t n,
    const std::vector<Vec3>& points
) {
  if (!face_nodes || n < 3) {
    return {Vec3(0, 0, 0), Vec3(0, 0, 0)};
  }

  Vec3 c_face(0, 0, 0);
  for (size_t i = 0; i < n; ++i) c_face += points[static_cast<size_t>(face_nodes[i])];
  c_face /= static_cast<double>(n);

  Vec3 normal_sum(0, 0, 0);
  Vec3 centroid_sum(0, 0, 0);
  double total_area = 0.0;

  for (size_t i = 0; i < n; ++i) {
    const Vec3& pi = points[static_cast<size_t>(face_nodes[i])];
    const Vec3& pj = points[static_cast<size_t>(face_nodes[(i + 1) % n])];
    Vec3 cross_p = cross(pi - c_face, pj - c_face);
    double area_tri = cross_p.norm() * 0.5;
    normal_sum += cross_p * 0.5;
    Vec3 tri_c = (c_face + pi + pj) / 3.0;
    centroid_sum += tri_c * area_tri;
    total_area += area_tri;
  }

  Vec3 centroid = (total_area > 1e-30) ? (centroid_sum / total_area) : c_face;
  return {normal_sum, centroid};
}

inline std::pair<Vec3, Vec3> computePolygonNormalAndCentroid(
    const std::vector<int64_t>& face_nodes,
    const std::vector<Vec3>& points
) {
  return computePolygonNormalAndCentroid(face_nodes.data(), face_nodes.size(), points);
}

inline std::pair<Vec3, Vec3> computePolygonNormalAndCentroidReplaced(
    const std::vector<int64_t>& face_nodes,
    const std::vector<Vec3>& points,
    int64_t replaced_node,
    const Vec3& replaced_pos
) {
  size_t n = face_nodes.size();
  if (n < 3) {
    return {Vec3(0, 0, 0), Vec3(0, 0, 0)};
  }

  auto get_pt = [&](size_t idx) -> Vec3 {
    int64_t nid = face_nodes[idx];
    return (nid == replaced_node) ? replaced_pos : points[static_cast<size_t>(nid)];
  };

  Vec3 c_face(0, 0, 0);
  for (size_t i = 0; i < n; ++i) c_face += get_pt(i);
  c_face /= static_cast<double>(n);

  Vec3 normal_sum(0, 0, 0);
  Vec3 centroid_sum(0, 0, 0);
  double total_area = 0.0;

  for (size_t i = 0; i < n; ++i) {
    Vec3 pi = get_pt(i);
    Vec3 pj = get_pt((i + 1) % n);
    Vec3 cross_p = cross(pi - c_face, pj - c_face);
    double area_tri = cross_p.norm() * 0.5;
    normal_sum += cross_p * 0.5;
    Vec3 tri_c = (c_face + pi + pj) / 3.0;
    centroid_sum += tri_c * area_tri;
    total_area += area_tri;
  }

  Vec3 centroid = (total_area > 1e-30) ? (centroid_sum / total_area) : c_face;
  return {normal_sum, centroid};
}

inline bool isFaceFolded(
    const int64_t* face_nodes,
    size_t n,
    const std::vector<Vec3>& points,
    const Vec3& normal_sum
) {
  if (!face_nodes || n < 3) return false;
  const double norm_mag = normal_sum.norm();
  if (norm_mag <= 1e-30) return false;
  const double tri_tol = std::max(1e-24, 1e-12 * norm_mag);

  Vec3 c_face(0, 0, 0);
  for (size_t i = 0; i < n; ++i) c_face += points[static_cast<size_t>(face_nodes[i])];
  c_face /= static_cast<double>(n);

  for (size_t i = 0; i < n; ++i) {
    const Vec3& pi = points[static_cast<size_t>(face_nodes[i])];
    const Vec3& pj = points[static_cast<size_t>(face_nodes[(i + 1) % n])];
    const Vec3 cross_p = cross(pi - c_face, pj - c_face);
    if (cross_p.norm() > tri_tol) {
      if (dot(cross_p, normal_sum) <= 0.0) return true;
    }
  }
  return false;
}

inline bool isFaceFolded(
    const std::vector<int64_t>& face_nodes,
    const std::vector<Vec3>& points,
    const Vec3& normal_sum
) {
  return isFaceFolded(face_nodes.data(), face_nodes.size(), points, normal_sum);
}

inline double triMeanRatioQuality(const Vec3& a, const Vec3& b, const Vec3& c) noexcept {
  const Vec3 e0 = b - a;
  const Vec3 e1 = c - b;
  const Vec3 e2 = a - c;
  const double denom = e0.norm2() + e1.norm2() + e2.norm2();
  if (denom <= 1e-30) return 0.0;
  const double twice_area = cross(e0, c - a).norm();
  return (1.7320508075688772 * twice_area) / denom;
}

struct QuadSplitChoice {
  bool split_13 = false;  // false => (0,1,2)+(0,2,3), true => (1,2,3)+(1,3,0)
  bool valid = false;
  double min_proj_area = 0.0;
  double min_shape_q = 0.0;
  double min_oq = -1.0;
};

inline QuadSplitChoice chooseBestQuadDiagonal(
    const Vec3& p0,
    const Vec3& p1,
    const Vec3& p2,
    const Vec3& p3,
    const Vec3& unit_n,
    bool has_owner,
    const Vec3& c_owner,
    bool has_nb,
    const Vec3& c_nb
) noexcept {
  auto eval_pair = [&](const Vec3& a0, const Vec3& b0, const Vec3& c0,
                       const Vec3& a1, const Vec3& b1, const Vec3& c1,
                       bool is_13) -> QuadSplitChoice {
    QuadSplitChoice res;
    res.split_13 = is_13;
    const Vec3 sf[2] = {
        cross(b0 - a0, c0 - a0) * 0.5,
        cross(b1 - a1, c1 - a1) * 0.5,
    };
    const Vec3 cf[2] = {
        (a0 + b0 + c0) / 3.0,
        (a1 + b1 + c1) / 3.0,
    };
    const double proj0 = dot(sf[0], unit_n);
    const double proj1 = dot(sf[1], unit_n);
    res.min_proj_area = std::min(proj0, proj1);
    res.valid = (proj0 > 0.0 && proj1 > 0.0);
    res.min_shape_q = std::min(triMeanRatioQuality(a0, b0, c0), triMeanRatioQuality(a1, b1, c1));

    double min_oq = 1.0;
    double max_skew = 0.0;
    for (int k = 0; k < 2; ++k) {
      const double ak = sf[k].norm();
      if (ak <= 1e-30) {
        min_oq = -1.0;
        break;
      }
      const Vec3 nk = sf[k] / ak;
      if (has_owner) {
        const Vec3 eo = cf[k] - c_owner;
        const double el = eo.norm();
        min_oq = std::min(min_oq, (el > 1e-30) ? (dot(nk, eo) / el) : -1.0);
      }
      if (has_nb) {
        const Vec3 en = cf[k] - c_nb;
        const double el = en.norm();
        min_oq = std::min(min_oq, (el > 1e-30) ? (dot(-nk, en) / el) : -1.0);
      }
      if (has_owner && has_nb) {
        const Vec3 d = c_nb - c_owner;
        const double dl = d.norm();
        if (dl > 1e-30) {
          const double d_dot_n = dot(d, nk);
          min_oq = std::min(min_oq, d_dot_n / dl);
          if (std::abs(d_dot_n) > 1e-30) {
            const double t = dot(cf[k] - c_owner, nk) / d_dot_n;
            const Vec3 x_int = c_owner + d * t;
            max_skew = std::max(max_skew, (cf[k] - x_int).norm() / dl);
          }
        }
      }
    }
    res.min_oq = min_oq - 0.05 * std::max(0.0, max_skew - 0.35);
    return res;
  };

  const QuadSplitChoice c02 = eval_pair(p0, p1, p2, p0, p2, p3, false);
  const QuadSplitChoice c13 = eval_pair(p1, p2, p3, p1, p3, p0, true);
  if (c02.valid != c13.valid) {
    return c13.valid ? c13 : c02;
  }
  if (!c02.valid) {
    return (c13.min_proj_area > c02.min_proj_area) ? c13 : c02;
  }
  if (has_owner || has_nb) {
    const double s02 = c02.min_oq + 0.10 * c02.min_shape_q;
    const double s13 = c13.min_oq + 0.10 * c13.min_shape_q;
    if (std::abs(s13 - s02) > 1e-8) {
      return (s13 > s02) ? c13 : c02;
    }
  }
  if (std::abs(c13.min_shape_q - c02.min_shape_q) > 1e-8) {
    return (c13.min_shape_q > c02.min_shape_q) ? c13 : c02;
  }
  return (c13.min_proj_area > c02.min_proj_area + 1e-8 * std::max(std::abs(c02.min_proj_area), std::abs(c13.min_proj_area))) ? c13 : c02;
}

inline double orient2dLocal(double ax, double ay, double bx, double by, double cx, double cy) noexcept {
  return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
}

inline bool earClipPolygonProjected(
    const int64_t* orig_nodes,
    size_t nv,
    const std::vector<Vec3>& points,
    const Vec3& unit_n,
    std::vector<std::array<int64_t, 3>>& out_tris
) {
  out_tris.clear();
  if (!orig_nodes || nv < 3) return false;
  if (nv == 3) {
    out_tris.push_back({orig_nodes[0], orig_nodes[1], orig_nodes[2]});
    return true;
  }

  const Vec3& p0 = points[static_cast<size_t>(orig_nodes[0])];
  Vec3 best_edge(0, 0, 0);
  double best_len2 = -1.0;
  for (size_t i = 0; i < nv; ++i) {
    const Vec3 e = points[static_cast<size_t>(orig_nodes[(i + 1) % nv])] -
                   points[static_cast<size_t>(orig_nodes[i])];
    const Vec3 ep = e - unit_n * dot(e, unit_n);
    const double l2 = ep.norm2();
    if (l2 > best_len2) {
      best_len2 = l2;
      best_edge = ep;
    }
  }
  Vec3 u_ax;
  if (best_len2 > 1e-30) {
    u_ax = best_edge / std::sqrt(best_len2);
  } else {
    const Vec3 cand = (std::abs(unit_n.x) < 0.9) ? Vec3(1, 0, 0) : Vec3(0, 1, 0);
    u_ax = cross(unit_n, cand).normalized();
  }
  const Vec3 v_ax = cross(unit_n, u_ax);

  std::vector<double> px(nv), py(nv);
  double max_r = 1e-30;
  for (size_t i = 0; i < nv; ++i) {
    const Vec3 d = points[static_cast<size_t>(orig_nodes[i])] - p0;
    px[i] = dot(d, u_ax);
    py[i] = dot(d, v_ax);
    max_r = std::max(max_r, std::sqrt(px[i] * px[i] + py[i] * py[i]));
  }
  const double inv_r = 1.0 / max_r;
  for (size_t i = 0; i < nv; ++i) {
    px[i] *= inv_r;
    py[i] *= inv_r;
  }

  double area2 = 0.0;
  for (size_t i = 0; i < nv; ++i) {
    const size_t j = (i + 1) % nv;
    area2 += px[i] * py[j] - px[j] * py[i];
  }
  const bool reversed = (area2 < 0.0);
  if (reversed) {
    std::reverse(px.begin(), px.end());
    std::reverse(py.begin(), py.end());
  }

  auto pt_in_tri = [&](size_t ik, size_t ia, size_t ib, size_t ic) noexcept {
    const double d0 = orient2dLocal(px[ia], py[ia], px[ib], py[ib], px[ik], py[ik]);
    const double d1 = orient2dLocal(px[ib], py[ib], px[ic], py[ic], px[ik], py[ik]);
    const double d2 = orient2dLocal(px[ic], py[ic], px[ia], py[ia], px[ik], py[ik]);
    return d0 >= -1e-12 && d1 >= -1e-12 && d2 >= -1e-12;
  };

  std::vector<size_t> rem(nv);
  for (size_t i = 0; i < nv; ++i) rem[i] = i;
  out_tris.reserve(nv - 2);

  size_t iters = 0;
  const size_t max_iters = nv * nv;
  while (rem.size() > 3 && iters < max_iters) {
    ++iters;
    const size_t cur_m = rem.size();
    size_t best_pos = cur_m;
    double best_score = -1.0;
    for (size_t i = 0; i < cur_m; ++i) {
      const size_t prev_i = rem[(i + cur_m - 1) % cur_m];
      const size_t curr_i = rem[i];
      const size_t next_i = rem[(i + 1) % cur_m];
      const double det = orient2dLocal(px[prev_i], py[prev_i], px[curr_i], py[curr_i], px[next_i], py[next_i]);
      if (det <= 1e-12) continue;
      bool is_ear = true;
      for (size_t j = 0; j < cur_m; ++j) {
        const size_t k = rem[j];
        if (k == prev_i || k == curr_i || k == next_i) continue;
        if (pt_in_tri(k, prev_i, curr_i, next_i)) {
          is_ear = false;
          break;
        }
      }
      if (!is_ear) continue;
      const size_t o0 = reversed ? (nv - 1 - prev_i) : prev_i;
      const size_t o1 = reversed ? (nv - 1 - next_i) : curr_i;
      const size_t o2 = reversed ? (nv - 1 - curr_i) : next_i;
      const double q = triMeanRatioQuality(
          points[static_cast<size_t>(orig_nodes[o0])],
          points[static_cast<size_t>(orig_nodes[o1])],
          points[static_cast<size_t>(orig_nodes[o2])]);
      if (q > best_score) {
        best_score = q;
        best_pos = i;
      }
    }
    if (best_pos == cur_m) return false;
    const size_t prev_i = rem[(best_pos + cur_m - 1) % cur_m];
    const size_t curr_i = rem[best_pos];
    const size_t next_i = rem[(best_pos + 1) % cur_m];
    const size_t o0 = reversed ? (nv - 1 - prev_i) : prev_i;
    const size_t o1 = reversed ? (nv - 1 - next_i) : curr_i;
    const size_t o2 = reversed ? (nv - 1 - curr_i) : next_i;
    out_tris.push_back({orig_nodes[o0], orig_nodes[o1], orig_nodes[o2]});
    rem.erase(rem.begin() + static_cast<ptrdiff_t>(best_pos));
  }
  if (rem.size() != 3) return false;
  const size_t o0 = reversed ? (nv - 1 - rem[0]) : rem[0];
  const size_t o1 = reversed ? (nv - 1 - rem[2]) : rem[1];
  const size_t o2 = reversed ? (nv - 1 - rem[1]) : rem[2];
  out_tris.push_back({orig_nodes[o0], orig_nodes[o1], orig_nodes[o2]});

  for (const auto& t : out_tris) {
    const Vec3& a = points[static_cast<size_t>(t[0])];
    const Vec3& b = points[static_cast<size_t>(t[1])];
    const Vec3& c = points[static_cast<size_t>(t[2])];
    if (dot(cross(b - a, c - a), unit_n) <= 0.0) {
      out_tris.clear();
      return false;
    }
  }
  return true;
}

struct CellEvalResult {
  bool valid = false;
  double vol = 0.0;
  Vec3 cent{0, 0, 0};
  double min_pyr_ratio = -1.0;
  double min_e_oq = -1.0;
  double min_pn_oq = 1.0;
  double max_skew = 0.0;
  int64_t worst_face_idx = -1;
  Vec3 worst_face_c{0, 0, 0};
  Vec3 worst_face_n{0, 0, 0};
  double min_oq() const noexcept { return std::min(min_e_oq, min_pn_oq); }
};

struct MeshTopoView {
  int64_t n_active_cells = 0;
  const double* cell_v_bg = nullptr;
  const int64_t* cell_face_offsets = nullptr;
  const int64_t* cell_face_ids = nullptr;
  const int64_t* face_node_offsets = nullptr;
  const int64_t* face_node_ids = nullptr;
  const int64_t* face_owner = nullptr;
  const int64_t* face_neighbour = nullptr;
};

inline Vec3 computePolygonNormalAndCentroidOverride(
    const int64_t* fnodes, size_t n, const std::vector<Vec3>& pts,
    int64_t ov_v, const Vec3& ov_p, Vec3& out_centroid
) noexcept {
  if (!fnodes || n < 3) { out_centroid = Vec3(0, 0, 0); return Vec3(0, 0, 0); }
  auto gp = [&](size_t i) noexcept -> const Vec3& {
    const int64_t id = fnodes[i];
    return (id == ov_v) ? ov_p : pts[static_cast<size_t>(id)];
  };
  Vec3 c_face(0, 0, 0);
  for (size_t i = 0; i < n; ++i) c_face += gp(i);
  c_face /= static_cast<double>(n);
  Vec3 n_sum(0, 0, 0), c_sum(0, 0, 0);
  double a_tot = 0.0;
  for (size_t i = 0; i < n; ++i) {
    const Vec3& pi = gp(i);
    const Vec3& pj = gp((i + 1) % n);
    const Vec3 cp = cross(pi - c_face, pj - c_face);
    const double at = cp.norm() * 0.5;
    n_sum += cp * 0.5;
    c_sum += ((c_face + pi + pj) / 3.0) * at;
    a_tot += at;
  }
  out_centroid = (a_tot > 1e-30) ? (c_sum / a_tot) : c_face;
  return n_sum;
}

inline bool isFaceFoldedOverride(
    const int64_t* fnodes, size_t n, const std::vector<Vec3>& pts,
    const Vec3& normal_sum, int64_t ov_v, const Vec3& ov_p
) noexcept {
  if (!fnodes || n < 3) return false;
  const double nm = normal_sum.norm();
  if (nm <= 1e-30) return false;
  const double tol = std::max(1e-24, 1e-12 * nm);
  auto gp = [&](size_t i) noexcept -> const Vec3& {
    const int64_t id = fnodes[i];
    return (id == ov_v) ? ov_p : pts[static_cast<size_t>(id)];
  };
  Vec3 c_face(0, 0, 0);
  for (size_t i = 0; i < n; ++i) c_face += gp(i);
  c_face /= static_cast<double>(n);
  for (size_t i = 0; i < n; ++i) {
    const Vec3 cp = cross(gp(i) - c_face, gp((i + 1) % n) - c_face);
    if (cp.norm() > tol && dot(cp, normal_sum) <= 0.0) return true;
  }
  return false;
}

inline Vec3 computeFastCellCentroid(
    const MeshTopoView& tv, int64_t cell_idx, const std::vector<Vec3>& coords,
    int64_t ov_v = -1, const Vec3& ov_p = Vec3(0, 0, 0)
) noexcept {
  const int64_t f_beg = tv.cell_face_offsets[cell_idx];
  const int64_t f_end = tv.cell_face_offsets[cell_idx + 1];
  if (f_end <= f_beg) return Vec3(0, 0, 0);
  const size_t nf = static_cast<size_t>(f_end - f_beg);
  std::array<Vec3, 24> s_sf{}, s_cf{};
  std::vector<Vec3> h_sf, h_cf;
  Vec3* f_sf = s_sf.data();
  Vec3* f_cf = s_cf.data();
  if (nf > 24) { h_sf.resize(nf); h_cf.resize(nf); f_sf = h_sf.data(); f_cf = h_cf.data(); }
  Vec3 c_approx(0, 0, 0);
  for (size_t k = 0; k < nf; ++k) {
    const int64_t f_id = tv.cell_face_ids[static_cast<size_t>(f_beg) + k];
    const int64_t* fn = tv.face_node_ids + tv.face_node_offsets[f_id];
    const size_t nv = static_cast<size_t>(tv.face_node_offsets[f_id + 1] - tv.face_node_offsets[f_id]);
    Vec3 cf;
    const Vec3 sf_o = (ov_v >= 0) ? computePolygonNormalAndCentroidOverride(fn, nv, coords, ov_v, ov_p, cf)
                                  : ([&]() { auto p = computePolygonNormalAndCentroid(fn, nv, coords); cf = p.second; return p.first; })();
    f_sf[k] = sf_o * ((tv.face_owner[f_id] == cell_idx) ? 1.0 : -1.0);
    f_cf[k] = cf;
    c_approx += cf;
  }
  c_approx /= static_cast<double>(nf);
  double v_sum = 0.0;
  Vec3 m_sum(0, 0, 0);
  for (size_t k = 0; k < nf; ++k) {
    const double pv = dot(f_cf[k] - c_approx, f_sf[k]) / 3.0;
    v_sum += pv;
    m_sum += (f_cf[k] * 0.75 + c_approx * 0.25) * pv;
  }
  return (std::abs(v_sum) > 1e-30) ? (m_sum / v_sum) : c_approx;
}

inline CellEvalResult evaluateCellPostSplit(
    const MeshTopoView& tv, int64_t cell_idx, const std::vector<Vec3>& coords,
    const std::vector<Vec3>& cell_cents_cache, bool full_metrics,
    int64_t ov_v = -1, const Vec3& ov_p = Vec3(0, 0, 0),
    const int64_t* ov_cells = nullptr, const Vec3* ov_cents = nullptr, size_t n_ov_cells = 0
) {
  auto get_cent = [&](int64_t c) noexcept -> const Vec3& {
    for (size_t i = 0; i < n_ov_cells; ++i) {
      if (ov_cells[i] == c) return ov_cents[i];
    }
    return cell_cents_cache[static_cast<size_t>(c)];
  };
  auto get_pt = [&](int64_t id) noexcept -> const Vec3& {
    return (id == ov_v) ? ov_p : coords[static_cast<size_t>(id)];
  };

  CellEvalResult res;
  const double v_bg = tv.cell_v_bg[cell_idx];
  const int64_t f_beg = tv.cell_face_offsets[cell_idx];
  const int64_t f_end = tv.cell_face_offsets[cell_idx + 1];
  if (f_end <= f_beg || v_bg <= 1e-30) return res;

  struct SubFace { Vec3 sf_out; Vec3 cf; int64_t other; int64_t orig_f; };
  const size_t nf = static_cast<size_t>(f_end - f_beg);
  std::array<SubFace, 48> stack_sub{};
  std::vector<SubFace> heap_sub;
  size_t n_sub = 0;
  auto push_sub = [&](const Vec3& sf_out, const Vec3& cf, int64_t other, int64_t orig_f) {
    if (heap_sub.empty() && n_sub < stack_sub.size()) {
      stack_sub[n_sub++] = SubFace{sf_out, cf, other, orig_f};
    } else {
      if (heap_sub.empty()) {
        heap_sub.assign(stack_sub.begin(), stack_sub.begin() + static_cast<ptrdiff_t>(n_sub));
        heap_sub.reserve(nf * 3);
      }
      heap_sub.push_back(SubFace{sf_out, cf, other, orig_f});
    }
  };

  bool any_folded = false;
  Vec3 c_approx(0, 0, 0);
  double c_cnt = 0.0;
  const Vec3& c_self_pre = get_cent(cell_idx);
  for (size_t k = 0; k < nf; ++k) {
    const int64_t f_id = tv.cell_face_ids[static_cast<size_t>(f_beg) + k];
    const int64_t* fn = tv.face_node_ids + tv.face_node_offsets[f_id];
    const size_t nv = static_cast<size_t>(tv.face_node_offsets[f_id + 1] - tv.face_node_offsets[f_id]);
    Vec3 cf;
    const Vec3 sf_o = (ov_v >= 0) ? computePolygonNormalAndCentroidOverride(fn, nv, coords, ov_v, ov_p, cf)
                                  : ([&]() { auto p = computePolygonNormalAndCentroid(fn, nv, coords); cf = p.second; return p.first; })();
    const bool folded = (ov_v >= 0) ? isFaceFoldedOverride(fn, nv, coords, sf_o, ov_v, ov_p)
                                    : isFaceFolded(fn, nv, coords, sf_o);
    const int64_t orig_o = tv.face_owner[f_id];
    const int64_t orig_nb = tv.face_neighbour[f_id];
    const double sgn = (orig_o == cell_idx) ? 1.0 : -1.0;
    const int64_t other = (orig_o == cell_idx) ? orig_nb : orig_o;
    const double area = sf_o.norm();
    if (folded && nv < 4) any_folded = true;
    bool warped = false;
    Vec3 unit_no(0, 0, 0);
    if (nv >= 4 && area > 1e-30) {
      unit_no = sf_o / area;
      double max_dev = 0.0;
      for (size_t i = 0; i < nv; ++i) max_dev = std::max(max_dev, std::abs(dot(get_pt(fn[i]) - cf, unit_no)));
      warped = folded || (max_dev > 1e-11 * std::sqrt(area));
    }
    if (nv == 4 && warped) {
      const Vec3& p0 = get_pt(fn[0]), & p1 = get_pt(fn[1]), & p2 = get_pt(fn[2]), & p3 = get_pt(fn[3]);
      const bool has_o = (orig_o >= 0 && orig_o < tv.n_active_cells);
      const bool has_nb = (orig_nb >= 0 && orig_nb < tv.n_active_cells);
      const Vec3& co = has_o ? ((orig_o == cell_idx) ? c_self_pre : get_cent(orig_o)) : c_self_pre;
      const Vec3& cnb = has_nb ? ((orig_nb == cell_idx) ? c_self_pre : get_cent(orig_nb)) : c_self_pre;
      const QuadSplitChoice ch = chooseBestQuadDiagonal(p0, p1, p2, p3, unit_no, has_o, co, has_nb, cnb);
      if (!ch.valid) any_folded = true;
      auto add_t = [&](const Vec3& a, const Vec3& b, const Vec3& c) {
        const Vec3 tc = (a + b + c) / 3.0;
        push_sub(cross(b - a, c - a) * (0.5 * sgn), tc, other, f_id);
        c_approx += tc;
        c_cnt += 1.0;
      };
      if (ch.split_13) { add_t(p1, p2, p3); add_t(p1, p3, p0); } else { add_t(p0, p1, p2); add_t(p0, p2, p3); }
    } else if (nv >= 5 && warped) {
      for (size_t i = 0; i < nv; ++i) {
        const Vec3& pa = get_pt(fn[i]), & pb = get_pt(fn[(i + 1) % nv]);
        const Vec3 tn_o = cross(pb - pa, cf - pa) * 0.5;
        if (dot(tn_o, unit_no) <= 1e-14 * area) any_folded = true;
        const Vec3 tc = (pa + pb + cf) / 3.0;
        push_sub(tn_o * sgn, tc, other, f_id);
        c_approx += tc;
        c_cnt += 1.0;
      }
    } else {
      if (folded) any_folded = true;
      push_sub(sf_o * sgn, cf, other, f_id);
      c_approx += cf;
      c_cnt += 1.0;
    }
  }
  if (any_folded || c_cnt <= 0.0) return res;
  c_approx /= c_cnt;

  const SubFace* subs = heap_sub.empty() ? stack_sub.data() : heap_sub.data();
  const size_t total_sub = heap_sub.empty() ? n_sub : heap_sub.size();
  double vol_sum = 0.0;
  Vec3 cent_sum(0, 0, 0);
  for (size_t k = 0; k < total_sub; ++k) {
    const double pv = dot(subs[k].cf - c_approx, subs[k].sf_out) / 3.0;
    vol_sum += pv;
    cent_sum += (subs[k].cf * 0.75 + c_approx * 0.25) * pv;
  }
  res.vol = vol_sum;
  if (vol_sum <= 0.02 * v_bg) { res.cent = c_approx; return res; }
  const Vec3 c_cent = cent_sum / vol_sum;
  res.cent = c_cent;

  double min_pyr = 1e30, min_e = 1.0, min_pn = 1.0, max_sk = 0.0, worst_m = 1e30;
  int64_t worst_f = -1;
  Vec3 worst_fc(0, 0, 0), worst_fn(0, 0, 0);
  const double pyr_floor = 1e-6 * v_bg;
  bool all_ok = true;
  for (size_t k = 0; k < total_sub; ++k) {
    const Vec3 ev = subs[k].cf - c_cent;
    const double pv = dot(ev, subs[k].sf_out) / 3.0;
    min_pyr = std::min(min_pyr, pv);
    if (pv <= pyr_floor) {
      all_ok = false;
      if (pv < worst_m) {
        worst_m = pv; worst_f = subs[k].orig_f; worst_fc = subs[k].cf;
        const double ak = subs[k].sf_out.norm();
        worst_fn = (ak > 1e-30) ? (subs[k].sf_out / ak) : Vec3(0, 0, 0);
      }
      if (!full_metrics) break;
    }
    if (!full_metrics) continue;
    const double ak = subs[k].sf_out.norm();
    if (ak <= 1e-30) continue;
    const Vec3 nf_o = subs[k].sf_out / ak;
    const double el = ev.norm();
    const double e_oq = (el > 1e-30) ? (dot(nf_o, ev) / el) : -1.0;
    min_e = std::min(min_e, e_oq);
    double loc_oq = e_oq;
    if (subs[k].other >= 0 && subs[k].other < tv.n_active_cells) {
      const Vec3 d = get_cent(subs[k].other) - c_cent;
      const double dl = d.norm();
      if (dl > 1e-30) {
        const double dn = dot(d, nf_o);
        const double pn_oq = dn / dl;
        min_pn = std::min(min_pn, pn_oq);
        loc_oq = std::min(loc_oq, pn_oq);
        if (std::abs(dn) > 1e-30) {
          const Vec3 xi = c_cent + d * (dot(subs[k].cf - c_cent, nf_o) / dn);
          max_sk = std::max(max_sk, (subs[k].cf - xi).norm() / dl);
        }
      }
    }
    if (all_ok && loc_oq < worst_m - 1e-8) { worst_m = loc_oq; worst_f = subs[k].orig_f; worst_fc = subs[k].cf; worst_fn = nf_o; }
  }
  res.valid = all_ok;
  res.min_pyr_ratio = min_pyr / v_bg;
  res.min_e_oq = min_e;
  res.min_pn_oq = min_pn;
  res.max_skew = max_sk;
  res.worst_face_idx = worst_f;
  res.worst_face_c = worst_fc;
  res.worst_face_n = worst_fn;
  return res;
}

}  // namespace cfd::hexcore
