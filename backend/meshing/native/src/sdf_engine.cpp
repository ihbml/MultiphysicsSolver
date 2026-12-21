#include "sdf_engine.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace cfd {

namespace {

constexpr double kInv4Pi = 1.0 / (4.0 * 3.14159265358979323846);
constexpr double kInv2Pi = 1.0 / (2.0 * 3.14159265358979323846);
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr int32_t kSahBins = 8;
constexpr int32_t kMaxBvhDepth = 60;

inline double clamp_val(double v, double lo, double hi) noexcept { return std::max(lo, std::min(hi, v)); }

inline double box_dist_sq(const Vec3& p, const Vec3& mn, const Vec3& mx) noexcept {
  const double dx = std::max(0.0, std::max(mn.x - p.x, p.x - mx.x));
  const double dy = std::max(0.0, std::max(mn.y - p.y, p.y - mx.y));
  const double dz = std::max(0.0, std::max(mn.z - p.z, p.z - mx.z));
  return dx * dx + dy * dy + dz * dz;
}

inline double box_half_area(const Vec3& mn, const Vec3& mx) noexcept {
  const double ex = std::max(0.0, mx.x - mn.x), ey = std::max(0.0, mx.y - mn.y), ez = std::max(0.0, mx.z - mn.z);
  return ex * (ey + ez) + ey * ez;
}

inline void expand_box(Vec3& mn, Vec3& mx, const Vec3& p) noexcept {
  mn.x = std::min(mn.x, p.x); mn.y = std::min(mn.y, p.y); mn.z = std::min(mn.z, p.z);
  mx.x = std::max(mx.x, p.x); mx.y = std::max(mx.y, p.y); mx.z = std::max(mx.z, p.z);
}

inline double axis_coord(const Vec3& v, int32_t axis) noexcept {
  return (axis == 0) ? v.x : ((axis == 1) ? v.y : v.z);
}

inline int32_t partition_sah_or_median(
    std::vector<int32_t>& indices, int32_t start, int32_t count,
    const Vec3& bmin, const Vec3& bmax, const Vec3& cmin, const Vec3& cmax,
    const std::vector<Vec3>& tri_bmin, const std::vector<Vec3>& tri_bmax,
    const std::vector<Vec3>& tri_centroids
) noexcept {
  int32_t best_axis = -1;
  double best_pos = 0.0, best_cost = kInf;
  if (count > 16 && box_half_area(bmin, bmax) > 1e-30) {
    for (int32_t axis = 0; axis < 3; ++axis) {
      const double lo = axis_coord(cmin, axis), span = axis_coord(cmax, axis) - lo;
      if (span <= 1e-18) continue;
      Vec3 b_mn[kSahBins], b_mx[kSahBins];
      int32_t b_cnt[kSahBins] = {};
      for (int b = 0; b < kSahBins; ++b) { b_mn[b] = Vec3(kInf, kInf, kInf); b_mx[b] = Vec3(-kInf, -kInf, -kInf); }
      const double scale = static_cast<double>(kSahBins) / span;
      for (int32_t i = 0; i < count; ++i) {
        const size_t tid = static_cast<size_t>(indices[static_cast<size_t>(start + i)]);
        const int b = std::clamp(static_cast<int>((axis_coord(tri_centroids[tid], axis) - lo) * scale), 0, kSahBins - 1);
        expand_box(b_mn[b], b_mx[b], tri_bmin[tid]);
        expand_box(b_mn[b], b_mx[b], tri_bmax[tid]);
        ++b_cnt[b];
      }
      Vec3 l_mn(kInf, kInf, kInf), l_mx(-kInf, -kInf, -kInf), r_mn(kInf, kInf, kInf), r_mx(-kInf, -kInf, -kInf);
      double l_area[kSahBins - 1], r_area[kSahBins - 1];
      int32_t l_cnt[kSahBins - 1], r_cnt[kSahBins - 1];
      for (int b = 0, acc = 0; b < kSahBins - 1; ++b) {
        if (b_cnt[b] > 0) { expand_box(l_mn, l_mx, b_mn[b]); expand_box(l_mn, l_mx, b_mx[b]); acc += b_cnt[b]; }
        l_cnt[b] = acc; l_area[b] = (acc > 0) ? box_half_area(l_mn, l_mx) : 0.0;
      }
      for (int b = kSahBins - 1, acc = 0; b > 0; --b) {
        if (b_cnt[b] > 0) { expand_box(r_mn, r_mx, b_mn[b]); expand_box(r_mn, r_mx, b_mx[b]); acc += b_cnt[b]; }
        r_cnt[b - 1] = acc; r_area[b - 1] = (acc > 0) ? box_half_area(r_mn, r_mx) : 0.0;
      }
      for (int b = 0; b < kSahBins - 1; ++b) {
        if (l_cnt[b] == 0 || r_cnt[b] == 0) continue;
        const double cost = l_cnt[b] * l_area[b] + r_cnt[b] * r_area[b];
        if (cost < best_cost) {
          best_cost = cost; best_axis = axis;
          best_pos = lo + span * (static_cast<double>(b + 1) / static_cast<double>(kSahBins));
        }
      }
    }
  }
  if (best_axis >= 0) {
    auto it = std::partition(indices.begin() + start, indices.begin() + start + count,
                             [&](int32_t tid) noexcept { return axis_coord(tri_centroids[static_cast<size_t>(tid)], best_axis) < best_pos; });
    const int32_t part = static_cast<int32_t>(it - indices.begin());
    if (part > start && part < start + count) return part;
  }
  const Vec3 ext = cmax - cmin;
  const int32_t axis = (ext.y > ext.x && ext.y >= ext.z) ? 1 : ((ext.z > ext.x && ext.z >= ext.y) ? 2 : 0);
  const int32_t mid = start + count / 2;
  std::nth_element(indices.begin() + start, indices.begin() + mid, indices.begin() + start + count,
                   [&](int32_t a, int32_t b) noexcept {
                     return axis_coord(tri_centroids[static_cast<size_t>(a)], axis) <
                            axis_coord(tri_centroids[static_cast<size_t>(b)], axis);
                   });
  return mid;
}

template <bool WriteOut>
inline double point_to_tri_sq_impl(
    const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c, Vec3* out_q, Vec3* out_bary
) noexcept {
  const Vec3 ab = b - a, ac = c - a, ap = p - a;
  const double d1 = dot(ab, ap), d2 = dot(ac, ap);
  if (d1 <= 0.0 && d2 <= 0.0) {
    if constexpr (WriteOut) { *out_q = a; *out_bary = Vec3(1.0, 0.0, 0.0); }
    return ap.norm2();
  }
  const Vec3 bp = p - b;
  const double d3 = dot(ab, bp), d4 = dot(ac, bp);
  if (d3 >= 0.0 && d4 <= d3) {
    if constexpr (WriteOut) { *out_q = b; *out_bary = Vec3(0.0, 1.0, 0.0); }
    return bp.norm2();
  }
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
    const double denom = d1 - d3, v = std::abs(denom) > 1e-30 ? d1 / denom : 0.0;
    const Vec3 q = a + ab * v;
    if constexpr (WriteOut) { *out_q = q; *out_bary = Vec3(1.0 - v, v, 0.0); }
    return (p - q).norm2();
  }
  const Vec3 cp = p - c;
  const double d5 = dot(ab, cp), d6 = dot(ac, cp);
  if (d6 >= 0.0 && d5 <= d6) {
    if constexpr (WriteOut) { *out_q = c; *out_bary = Vec3(0.0, 0.0, 1.0); }
    return cp.norm2();
  }
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
    const double denom = d2 - d6, w = std::abs(denom) > 1e-30 ? d2 / denom : 0.0;
    const Vec3 q = a + ac * w;
    if constexpr (WriteOut) { *out_q = q; *out_bary = Vec3(1.0 - w, 0.0, w); }
    return (p - q).norm2();
  }
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
    const double denom = (d4 - d3) + (d5 - d6), w = std::abs(denom) > 1e-30 ? (d4 - d3) / denom : 0.0;
    const Vec3 q = b + (c - b) * w;
    if constexpr (WriteOut) { *out_q = q; *out_bary = Vec3(0.0, 1.0 - w, w); }
    return (p - q).norm2();
  }
  const double denom_sum = va + vb + vc;
  const double inv_denom = std::abs(denom_sum) > 1e-30 ? 1.0 / denom_sum : 0.0;
  const double v = vb * inv_denom, w = vc * inv_denom;
  const Vec3 q = a + ab * v + ac * w;
  if constexpr (WriteOut) { *out_q = q; *out_bary = Vec3(1.0 - v - w, v, w); }
  return (p - q).norm2();
}

inline bool slab_intersects_segment(const Vec3& a, const Vec3& d, const Vec3& mn, const Vec3& mx) noexcept {
  double tmin = 0.0, tmax = 1.0;
  auto axis_ok = [&](double oa, double da, double lo, double hi) noexcept {
    if (std::abs(da) <= 1e-30) return !(oa < lo - 1e-12 || oa > hi + 1e-12);
    const double inv = 1.0 / da;
    double t0 = (lo - oa) * inv, t1 = (hi - oa) * inv;
    if (inv < 0.0) std::swap(t0, t1);
    tmin = std::max(tmin, t0); tmax = std::min(tmax, t1);
    return tmax >= tmin;
  };
  return axis_ok(a.x, d.x, mn.x, mx.x) && axis_ok(a.y, d.y, mn.y, mx.y) && axis_ok(a.z, d.z, mn.z, mx.z);
}

inline bool moller_trumbore_segment(const Vec3& a, const Vec3& d, const Vec3& v0, const Vec3& v1, const Vec3& v2) noexcept {
  const Vec3 e1 = v1 - v0, e2 = v2 - v0, pvec = cross(d, e2);
  const double det = dot(e1, pvec);
  const double scale2 = e1.norm2() * e2.norm2() * d.norm2();
  const double denom_tol = (scale2 > 0.0) ? std::max(1e-300, 1e-14 * std::sqrt(scale2)) : 1e-300;
  if (std::abs(det) <= denom_tol) return false;
  const double inv_det = 1.0 / det;
  const Vec3 tvec = a - v0;
  const double u = dot(tvec, pvec) * inv_det;
  if (u < -1e-11 || u > 1.0 + 1e-11) return false;
  const Vec3 qvec = cross(tvec, e1);
  const double v = dot(d, qvec) * inv_det;
  if (v < -1e-11 || u + v > 1.0 + 1e-11) return false;
  const double t = dot(e2, qvec) * inv_det;
  return (t > 1e-9 && t < 1.0 - 1e-9);
}

struct StackEntry { int32_t node_idx; double dist_sq; };
struct EdgeSortRec { uint64_t key; int32_t face_idx; int32_t slot; };
struct WindingAABBNode {
  Vec3 centroid, area_vec;
  double four_r2 = 0.0;
  int32_t left = -1, right = -1, tri_start = -1, tri_count = 0;
};

}  // namespace

class WindingAABBTree {
 public:
  WindingAABBTree(const std::vector<Vec3>& verts,
                  const std::vector<std::array<int32_t, 3>>& faces,
                  int32_t leaf_size = 8) {
    const int32_t n_tri = static_cast<int32_t>(faces.size());
    if (n_tri == 0) return;
    std::vector<int32_t> tri_idx(static_cast<size_t>(n_tri));
    std::vector<Vec3> tri_bmin(static_cast<size_t>(n_tri)), tri_bmax(static_cast<size_t>(n_tri));
    std::vector<Vec3> tri_cent(static_cast<size_t>(n_tri)), tri_area(static_cast<size_t>(n_tri));
    for (int32_t i = 0; i < n_tri; ++i) {
      const size_t si = static_cast<size_t>(i);
      tri_idx[si] = i;
      const auto& t = faces[si];
      const Vec3& v0 = verts[static_cast<size_t>(t[0])];
      const Vec3& v1 = verts[static_cast<size_t>(t[1])];
      const Vec3& v2 = verts[static_cast<size_t>(t[2])];
      tri_bmin[si] = Vec3(std::min({v0.x, v1.x, v2.x}), std::min({v0.y, v1.y, v2.y}), std::min({v0.z, v1.z, v2.z}));
      tri_bmax[si] = Vec3(std::max({v0.x, v1.x, v2.x}), std::max({v0.y, v1.y, v2.y}), std::max({v0.z, v1.z, v2.z}));
      tri_cent[si] = (v0 + v1 + v2) * (1.0 / 3.0);
      tri_area[si] = cross(v1 - v0, v2 - v0) * 0.5;
    }
    nodes_.reserve(static_cast<size_t>(n_tri) * 2);
    build_node(verts, faces, tri_idx, 0, n_tri, leaf_size, tri_bmin, tri_bmax, tri_cent, tri_area, 0);
    flat_tris_.resize(static_cast<size_t>(n_tri));
    for (int32_t p = 0; p < n_tri; ++p) {
      const auto& t = faces[static_cast<size_t>(tri_idx[static_cast<size_t>(p)])];
      flat_tris_[static_cast<size_t>(p)] = FlatTriangle{
          verts[static_cast<size_t>(t[0])], verts[static_cast<size_t>(t[1])], verts[static_cast<size_t>(t[2])]};
    }
  }

  size_t memory_bytes() const noexcept {
    return nodes_.capacity() * sizeof(WindingAABBNode) + flat_tris_.capacity() * sizeof(FlatTriangle);
  }

  double evaluate_winding_number(const Vec3& p) const noexcept {
    if (nodes_.empty()) return 0.0;
    int32_t stack[128];
    int32_t sp = 0;
    stack[sp++] = 0;
    double dipole_total = 0.0, exact_total = 0.0;
    while (sp > 0) {
      const WindingAABBNode& node = nodes_[static_cast<size_t>(stack[--sp])];
      const Vec3 diff = node.centroid - p;
      const double dist2 = diff.norm2();
      // Barill et al. 2018 dipole criterion applies to BOTH internal and leaf nodes
      if (dist2 > node.four_r2) {
        const double r3 = dist2 * std::sqrt(dist2);
        if (r3 > 1e-30) dipole_total += dot(node.area_vec, diff) / r3;
        continue;
      }
      if (node.tri_count > 0) {
        for (int32_t i = 0; i < node.tri_count; ++i) {
          const FlatTriangle& ft = flat_tris_[static_cast<size_t>(node.tri_start + i)];
          const Vec3 ra = ft.a - p, rb = ft.b - p, rc = ft.c - p;
          const double da = ra.norm(), db = rb.norm(), dc = rc.norm();
          const double num = dot(ra, cross(rb, rc));
          const double denom = da * db * dc + dot(ra, rb) * dc + dot(ra, rc) * db + dot(rb, rc) * da;
          exact_total += std::atan2(num, denom);
        }
        continue;
      }
      if (node.left >= 0 && sp < 126) stack[sp++] = node.left;
      if (node.right >= 0 && sp < 126) stack[sp++] = node.right;
    }
    return dipole_total * kInv4Pi + exact_total * kInv2Pi;
  }

 private:
  std::vector<WindingAABBNode> nodes_;
  std::vector<FlatTriangle> flat_tris_;

  int32_t build_node(
      const std::vector<Vec3>& verts, const std::vector<std::array<int32_t, 3>>& faces,
      std::vector<int32_t>& tri_idx, int32_t start, int32_t count, int32_t leaf_size,
      const std::vector<Vec3>& tri_bmin, const std::vector<Vec3>& tri_bmax,
      const std::vector<Vec3>& tri_cent, const std::vector<Vec3>& tri_area, int32_t depth
  ) {
    const int32_t node_idx = static_cast<int32_t>(nodes_.size());
    nodes_.emplace_back();
    Vec3 bmin(kInf, kInf, kInf), bmax(-kInf, -kInf, -kInf);
    Vec3 cmin(kInf, kInf, kInf), cmax(-kInf, -kInf, -kInf);
    Vec3 sum_av(0, 0, 0), w_cent(0, 0, 0);
    double sum_area = 0.0;
    for (int32_t i = 0; i < count; ++i) {
      const size_t tid = static_cast<size_t>(tri_idx[static_cast<size_t>(start + i)]);
      expand_box(bmin, bmax, tri_bmin[tid]);
      expand_box(bmin, bmax, tri_bmax[tid]);
      expand_box(cmin, cmax, tri_cent[tid]);
      const Vec3& av = tri_area[tid];
      sum_av += av;
      const double a = av.norm();
      sum_area += a;
      w_cent += tri_cent[tid] * a;
    }
    const Vec3 cent = (sum_area > 1e-15) ? (w_cent * (1.0 / sum_area)) : ((bmin + bmax) * 0.5);
    // Conservative bounding-sphere criterion matching exact Barill et al. 2018 box radius: 4*(0.5*|bmax-bmin|)^2
    nodes_[static_cast<size_t>(node_idx)].centroid = cent;
    nodes_[static_cast<size_t>(node_idx)].area_vec = sum_av;
    nodes_[static_cast<size_t>(node_idx)].four_r2 = (bmax - bmin).norm2();
    if (count <= leaf_size || depth >= kMaxBvhDepth) {
      nodes_[static_cast<size_t>(node_idx)].tri_start = start;
      nodes_[static_cast<size_t>(node_idx)].tri_count = count;
      return node_idx;
    }
    const int32_t mid = partition_sah_or_median(tri_idx, start, count, bmin, bmax, cmin, cmax, tri_bmin, tri_bmax, tri_cent);
    const int32_t left_c = build_node(verts, faces, tri_idx, start, mid - start, leaf_size, tri_bmin, tri_bmax, tri_cent, tri_area, depth + 1);
    const int32_t right_c = build_node(verts, faces, tri_idx, mid, start + count - mid, leaf_size, tri_bmin, tri_bmax, tri_cent, tri_area, depth + 1);
    nodes_[static_cast<size_t>(node_idx)].left = left_c;
    nodes_[static_cast<size_t>(node_idx)].right = right_c;
    return node_idx;
  }
};

TriangleAABBTree::TriangleAABBTree(const double* vertices, int64_t n_vertices,
                                   const int32_t* faces, int64_t n_faces, int32_t leaf_size) {
  vertices_.resize(static_cast<size_t>(n_vertices));
  for (int64_t i = 0; i < n_vertices; ++i) {
    vertices_[static_cast<size_t>(i)] = Vec3(vertices[3 * i], vertices[3 * i + 1], vertices[3 * i + 2]);
  }
  faces_.resize(static_cast<size_t>(n_faces));
  tri_indices_.resize(static_cast<size_t>(n_faces));
  std::vector<Vec3> tri_bmin(static_cast<size_t>(n_faces)), tri_bmax(static_cast<size_t>(n_faces));
  std::vector<Vec3> tri_centroids(static_cast<size_t>(n_faces));
  for (int64_t i = 0; i < n_faces; ++i) {
    const int32_t i0 = faces[3 * i], i1 = faces[3 * i + 1], i2 = faces[3 * i + 2];
    if (i0 < 0 || i1 < 0 || i2 < 0 || static_cast<int64_t>(i0) >= n_vertices ||
        static_cast<int64_t>(i1) >= n_vertices || static_cast<int64_t>(i2) >= n_vertices) {
      throw std::out_of_range("TriangleAABBTree: triangle vertex index out of bounds");
    }
    const size_t si = static_cast<size_t>(i);
    faces_[si] = {i0, i1, i2};
    tri_indices_[si] = static_cast<int32_t>(i);
    const Vec3& v0 = vertices_[static_cast<size_t>(i0)];
    const Vec3& v1 = vertices_[static_cast<size_t>(i1)];
    const Vec3& v2 = vertices_[static_cast<size_t>(i2)];
    tri_bmin[si] = Vec3(std::min({v0.x, v1.x, v2.x}), std::min({v0.y, v1.y, v2.y}), std::min({v0.z, v1.z, v2.z}));
    tri_bmax[si] = Vec3(std::max({v0.x, v1.x, v2.x}), std::max({v0.y, v1.y, v2.y}), std::max({v0.z, v1.z, v2.z}));
    tri_centroids[si] = (v0 + v1 + v2) * (1.0 / 3.0);
  }
  if (n_faces > 0) {
    nodes_.reserve(static_cast<size_t>(n_faces) * 2);
    build_recursive(0, static_cast<int32_t>(n_faces), leaf_size, tri_bmin, tri_bmax, tri_centroids, 0);
    flat_tris_.resize(static_cast<size_t>(n_faces));
    for (int64_t pos = 0; pos < n_faces; ++pos) {
      const auto& f = faces_[static_cast<size_t>(tri_indices_[static_cast<size_t>(pos)])];
      flat_tris_[static_cast<size_t>(pos)] = FlatTriangle{
          vertices_[static_cast<size_t>(f[0])], vertices_[static_cast<size_t>(f[1])], vertices_[static_cast<size_t>(f[2])]};
    }
  }
}

int32_t TriangleAABBTree::build_recursive(
    int32_t start, int32_t count, int32_t leaf_size,
    const std::vector<Vec3>& tri_bmin, const std::vector<Vec3>& tri_bmax,
    const std::vector<Vec3>& tri_centroids, int32_t depth
) {
  const int32_t node_idx = static_cast<int32_t>(nodes_.size());
  nodes_.emplace_back();
  Vec3 bmin(kInf, kInf, kInf), bmax(-kInf, -kInf, -kInf), cmin(kInf, kInf, kInf), cmax(-kInf, -kInf, -kInf);
  for (int32_t i = 0; i < count; ++i) {
    const size_t tid = static_cast<size_t>(tri_indices_[static_cast<size_t>(start + i)]);
    expand_box(bmin, bmax, tri_bmin[tid]);
    expand_box(bmin, bmax, tri_bmax[tid]);
    expand_box(cmin, cmax, tri_centroids[tid]);
  }
  nodes_[static_cast<size_t>(node_idx)].bmin = bmin;
  nodes_[static_cast<size_t>(node_idx)].bmax = bmax;
  if (count <= leaf_size || depth >= kMaxBvhDepth) {
    nodes_[static_cast<size_t>(node_idx)].tri_start = start;
    nodes_[static_cast<size_t>(node_idx)].tri_count = count;
    return node_idx;
  }
  const int32_t mid = partition_sah_or_median(tri_indices_, start, count, bmin, bmax, cmin, cmax, tri_bmin, tri_bmax, tri_centroids);
  const int32_t left_c = build_recursive(start, mid - start, leaf_size, tri_bmin, tri_bmax, tri_centroids, depth + 1);
  const int32_t right_c = build_recursive(mid, start + count - mid, leaf_size, tri_bmin, tri_bmax, tri_centroids, depth + 1);
  nodes_[static_cast<size_t>(node_idx)].left = left_c;
  nodes_[static_cast<size_t>(node_idx)].right = right_c;
  return node_idx;
}

void TriangleAABBTree::closest_point(const Vec3& p, int32_t prev_facet,
                                     Vec3& out_q, int32_t& out_facet, Vec3& out_bary, double& out_dist) const {
  if (nodes_.empty()) { out_dist = kInf; out_facet = -1; return; }
  double best_sq = kInf;
  Vec3 best_q(0, 0, 0), best_bary(0, 0, 0);
  int32_t best_facet = -1;
  if (prev_facet >= 0 && prev_facet < static_cast<int32_t>(faces_.size())) {
    const auto& f = faces_[static_cast<size_t>(prev_facet)];
    best_sq = point_to_tri_sq_impl<true>(p, vertices_[static_cast<size_t>(f[0])], vertices_[static_cast<size_t>(f[1])],
                                         vertices_[static_cast<size_t>(f[2])], &best_q, &best_bary);
    best_facet = prev_facet;
  }
  StackEntry stack[128];
  int32_t sp = 0;
  stack[sp++] = {0, box_dist_sq(p, nodes_[0].bmin, nodes_[0].bmax)};
  while (sp > 0) {
    const StackEntry cur = stack[--sp];
    if (cur.dist_sq > best_sq) continue;
    const AABBNode& node = nodes_[static_cast<size_t>(cur.node_idx)];
    if (node.tri_count > 0) {
      for (int32_t i = 0; i < node.tri_count; ++i) {
        const int32_t pos = node.tri_start + i;
        const FlatTriangle& ft = flat_tris_[static_cast<size_t>(pos)];
        Vec3 q, bary;
        const double d_sq = point_to_tri_sq_impl<true>(p, ft.a, ft.b, ft.c, &q, &bary);
        const int32_t tid = tri_indices_[static_cast<size_t>(pos)];
        if (d_sq < best_sq || (d_sq == best_sq && tid < best_facet)) {
          best_sq = d_sq; best_q = q; best_facet = tid; best_bary = bary;
        }
      }
    } else {
      const double dl = box_dist_sq(p, nodes_[static_cast<size_t>(node.left)].bmin, nodes_[static_cast<size_t>(node.left)].bmax);
      const double dr = box_dist_sq(p, nodes_[static_cast<size_t>(node.right)].bmin, nodes_[static_cast<size_t>(node.right)].bmax);
      if (dl < dr) {
        if (dr <= best_sq && sp < 126) stack[sp++] = {node.right, dr};
        if (dl <= best_sq && sp < 126) stack[sp++] = {node.left, dl};
      } else {
        if (dl <= best_sq && sp < 126) stack[sp++] = {node.left, dl};
        if (dr <= best_sq && sp < 126) stack[sp++] = {node.right, dr};
      }
    }
  }
  out_q = best_q; out_facet = best_facet; out_bary = best_bary;
  out_dist = (best_facet >= 0) ? std::sqrt(best_sq) : kInf;
}

double TriangleAABBTree::closest_dist_sq_capped(const Vec3& p, double max_dist_sq,
                                                int32_t prev_facet, int32_t& out_facet) const noexcept {
  out_facet = -1;
  if (nodes_.empty()) return kInf;
  double best_sq = max_dist_sq;
  if (prev_facet >= 0 && prev_facet < static_cast<int32_t>(faces_.size())) {
    const auto& f = faces_[static_cast<size_t>(prev_facet)];
    const double d_sq = point_to_tri_sq_impl<false>(p, vertices_[static_cast<size_t>(f[0])], vertices_[static_cast<size_t>(f[1])],
                                                    vertices_[static_cast<size_t>(f[2])], nullptr, nullptr);
    if (d_sq <= best_sq) { best_sq = d_sq; out_facet = prev_facet; }
  }
  const double root_sq = box_dist_sq(p, nodes_[0].bmin, nodes_[0].bmax);
  if (root_sq > best_sq) return kInf;
  StackEntry stack[128];
  int32_t sp = 0;
  stack[sp++] = {0, root_sq};
  while (sp > 0) {
    const StackEntry cur = stack[--sp];
    if (cur.dist_sq > best_sq) continue;
    const AABBNode& node = nodes_[static_cast<size_t>(cur.node_idx)];
    if (node.tri_count > 0) {
      for (int32_t i = 0; i < node.tri_count; ++i) {
        const int32_t pos = node.tri_start + i;
        const FlatTriangle& ft = flat_tris_[static_cast<size_t>(pos)];
        const double d_sq = point_to_tri_sq_impl<false>(p, ft.a, ft.b, ft.c, nullptr, nullptr);
        if (d_sq < best_sq || (d_sq == best_sq && out_facet < 0)) {
          best_sq = d_sq; out_facet = tri_indices_[static_cast<size_t>(pos)];
        }
      }
    } else {
      const double dl = box_dist_sq(p, nodes_[static_cast<size_t>(node.left)].bmin, nodes_[static_cast<size_t>(node.left)].bmax);
      const double dr = box_dist_sq(p, nodes_[static_cast<size_t>(node.right)].bmin, nodes_[static_cast<size_t>(node.right)].bmax);
      if (dl < dr) {
        if (dr <= best_sq && sp < 126) stack[sp++] = {node.right, dr};
        if (dl <= best_sq && sp < 126) stack[sp++] = {node.left, dl};
      } else {
        if (dl <= best_sq && sp < 126) stack[sp++] = {node.left, dl};
        if (dr <= best_sq && sp < 126) stack[sp++] = {node.right, dr};
      }
    }
  }
  return (out_facet >= 0) ? best_sq : kInf;
}

bool TriangleAABBTree::segment_intersects(const Vec3& a, const Vec3& b) const {
  if (nodes_.empty()) return false;
  const Vec3 d = b - a;
  if (d.norm2() <= 1e-30 || !slab_intersects_segment(a, d, nodes_[0].bmin, nodes_[0].bmax)) return false;
  int32_t stack[128];
  int32_t sp = 0;
  stack[sp++] = 0;
  while (sp > 0) {
    const AABBNode& node = nodes_[static_cast<size_t>(stack[--sp])];
    if (node.tri_count > 0) {
      for (int32_t i = 0; i < node.tri_count; ++i) {
        const FlatTriangle& ft = flat_tris_[static_cast<size_t>(node.tri_start + i)];
        const Vec3 tmin(std::min({ft.a.x, ft.b.x, ft.c.x}), std::min({ft.a.y, ft.b.y, ft.c.y}), std::min({ft.a.z, ft.b.z, ft.c.z}));
        const Vec3 tmax(std::max({ft.a.x, ft.b.x, ft.c.x}), std::max({ft.a.y, ft.b.y, ft.c.y}), std::max({ft.a.z, ft.b.z, ft.c.z}));
        if (slab_intersects_segment(a, d, tmin, tmax) && moller_trumbore_segment(a, d, ft.a, ft.b, ft.c)) return true;
      }
    } else {
      if (node.left >= 0 && sp < 126 && slab_intersects_segment(a, d, nodes_[static_cast<size_t>(node.left)].bmin, nodes_[static_cast<size_t>(node.left)].bmax)) stack[sp++] = node.left;
      if (node.right >= 0 && sp < 126 && slab_intersects_segment(a, d, nodes_[static_cast<size_t>(node.right)].bmin, nodes_[static_cast<size_t>(node.right)].bmax)) stack[sp++] = node.right;
    }
  }
  return false;
}

Pseudonormals::Pseudonormals(const std::vector<Vec3>& vertices,
                             const std::vector<std::array<int32_t, 3>>& faces)
    : faces_(faces) {
  const size_t n_faces = faces.size(), n_verts = vertices.size();
  face_normals_.resize(n_faces);
  vertex_pseudonormals_.assign(n_verts, Vec3(0, 0, 0));
  face_edge_map_.resize(n_faces);
  std::vector<EdgeSortRec> edge_recs(n_faces * 3);
  auto pack = [](int32_t a, int32_t b) noexcept -> uint64_t {
    return (static_cast<uint64_t>(static_cast<uint32_t>(std::min(a, b))) << 32) |
           static_cast<uint64_t>(static_cast<uint32_t>(std::max(a, b)));
  };
  for (size_t i = 0; i < n_faces; ++i) {
    const auto& f = faces[i];
    const Vec3 e01 = vertices[static_cast<size_t>(f[1])] - vertices[static_cast<size_t>(f[0])];
    const Vec3 e02 = vertices[static_cast<size_t>(f[2])] - vertices[static_cast<size_t>(f[0])];
    const Vec3 e12 = vertices[static_cast<size_t>(f[2])] - vertices[static_cast<size_t>(f[1])];
    const Vec3 cr = cross(e01, e02);
    const double n = cr.norm();
    const Vec3 fn = (n > 1e-20) ? (cr / n) : Vec3(0, 0, 1);
    face_normals_[i] = fn;
    const double d01 = e01.norm(), d02 = e02.norm(), d12 = e12.norm();
    vertex_pseudonormals_[static_cast<size_t>(f[0])] += fn * std::acos(clamp_val((d01 > 1e-20 && d02 > 1e-20) ? dot(e01, e02) / (d01 * d02) : 1.0, -1.0, 1.0));
    vertex_pseudonormals_[static_cast<size_t>(f[1])] += fn * std::acos(clamp_val((d12 > 1e-20 && d01 > 1e-20) ? dot(e12, -e01) / (d12 * d01) : 1.0, -1.0, 1.0));
    vertex_pseudonormals_[static_cast<size_t>(f[2])] += fn * std::acos(clamp_val((d02 > 1e-20 && d12 > 1e-20) ? dot(-e02, -e12) / (d02 * d12) : 1.0, -1.0, 1.0));
    const int32_t fi = static_cast<int32_t>(i);
    edge_recs[3 * i + 0] = {pack(f[0], f[1]), fi, 0};
    edge_recs[3 * i + 1] = {pack(f[1], f[2]), fi, 1};
    edge_recs[3 * i + 2] = {pack(f[2], f[0]), fi, 2};
  }
  for (size_t i = 0; i < n_verts; ++i) {
    const double n = vertex_pseudonormals_[i].norm();
    vertex_pseudonormals_[i] = (n > 1e-6) ? (vertex_pseudonormals_[i] / n) : Vec3(0, 0, 1);
  }
  std::sort(edge_recs.begin(), edge_recs.end(), [](const EdgeSortRec& a, const EdgeSortRec& b) noexcept {
    if (a.key != b.key) return a.key < b.key;
    return (a.face_idx != b.face_idx) ? (a.face_idx < b.face_idx) : (a.slot < b.slot);
  });
  edge_pseudonormals_.reserve(edge_recs.size() / 2 + 1);
  for (size_t i = 0; i < edge_recs.size();) {
    const uint64_t key = edge_recs[i].key;
    Vec3 acc(0, 0, 0);
    const int32_t eid = static_cast<int32_t>(edge_pseudonormals_.size());
    while (i < edge_recs.size() && edge_recs[i].key == key) {
      acc += face_normals_[static_cast<size_t>(edge_recs[i].face_idx)];
      face_edge_map_[static_cast<size_t>(edge_recs[i].face_idx)][static_cast<size_t>(edge_recs[i].slot)] = eid;
      ++i;
    }
    const double n = acc.norm();
    edge_pseudonormals_.push_back((n > 1e-6) ? (acc / n) : Vec3(0, 0, 1));
  }
}

Vec3 Pseudonormals::evaluate(int32_t face_idx, const Vec3& bary, double eps) const {
  const auto& fe = face_edge_map_[static_cast<size_t>(face_idx)];
  const auto& fn = faces_[static_cast<size_t>(face_idx)];
  if (bary.x > 1.0 - 2.0 * eps) return vertex_pseudonormals_[static_cast<size_t>(fn[0])];
  if (bary.y > 1.0 - 2.0 * eps) return vertex_pseudonormals_[static_cast<size_t>(fn[1])];
  if (bary.z > 1.0 - 2.0 * eps) return vertex_pseudonormals_[static_cast<size_t>(fn[2])];
  if (bary.x <= eps && bary.y > eps && bary.z > eps) return edge_pseudonormals_[static_cast<size_t>(fe[1])];
  if (bary.y <= eps && bary.x > eps && bary.z > eps) return edge_pseudonormals_[static_cast<size_t>(fe[2])];
  if (bary.z <= eps && bary.x > eps && bary.y > eps) return edge_pseudonormals_[static_cast<size_t>(fe[0])];
  return face_normals_[static_cast<size_t>(face_idx)];
}

MeshSDF::MeshSDF(const double* vertices, int64_t n_vertices,
                 const int32_t* faces, int64_t n_faces)
    : tree_(vertices, n_vertices, faces, n_faces),
      pseudonormals_(tree_.vertices(), tree_.faces()),
      root_bmin_(tree_.root_bmin()),
      root_bmax_(tree_.root_bmax()),
      root_bbox_tol_(1e-5 * (tree_.root_bmax() - tree_.root_bmin()).norm()) {}

MeshSDF::~MeshSDF() = default;

size_t MeshSDF::memory_bytes() const noexcept {
  return tree_.memory_bytes() + (wn_tree_ ? wn_tree_->memory_bytes() : 0);
}

void MeshSDF::evaluate_point_with_grad(const Vec3& p, int32_t& prev_facet, double& out_phi, Vec3& out_grad) const {
  if (std::max({std::abs(p.x), std::abs(p.y), std::abs(p.z)}) >= 1e30) {
    const double pn = p.norm(); out_phi = pn; out_grad = (pn > 1e-15) ? (p / pn) : Vec3(0, 0, 1); return;
  }
  Vec3 q, bary; int32_t facet = -1; double dist = 0.0;
  tree_.closest_point(p, prev_facet, q, facet, bary, dist);
  prev_facet = facet;
  if (facet < 0 || facet >= static_cast<int32_t>(tree_.faces().size())) {
    const double pn = p.norm(); out_phi = pn; out_grad = (pn > 1e-15) ? (p / pn) : Vec3(0, 0, 1); return;
  }
  const Vec3 np = pseudonormals_.evaluate(facet, bary), diff = p - q;
  const double dn = diff.norm();
  double sign = (dot(diff, np) >= 0.0) ? 1.0 : -1.0;
  if (sign < 0.0 && (p.x < root_bmin_.x - root_bbox_tol_ || p.x > root_bmax_.x + root_bbox_tol_ ||
                     p.y < root_bmin_.y - root_bbox_tol_ || p.y > root_bmax_.y + root_bbox_tol_ ||
                     p.z < root_bmin_.z - root_bbox_tol_ || p.z > root_bmax_.z + root_bbox_tol_)) sign = 1.0;
  out_phi = sign * dist;
  out_grad = ((dn > 1e-12) ? ((diff / dn) * sign) : np).normalized();
}

double MeshSDF::evaluate_point(const Vec3& p, int32_t& prev_facet) const {
  if (std::max({std::abs(p.x), std::abs(p.y), std::abs(p.z)}) >= 1e30) return p.norm();
  Vec3 q, bary; int32_t facet = -1; double dist = 0.0;
  tree_.closest_point(p, prev_facet, q, facet, bary, dist);
  prev_facet = facet;
  if (facet < 0 || facet >= static_cast<int32_t>(tree_.faces().size())) return p.norm();
  const Vec3 np = pseudonormals_.evaluate(facet, bary);
  double sign = (dot(p - q, np) >= 0.0) ? 1.0 : -1.0;
  if (sign < 0.0 && (p.x < root_bmin_.x - root_bbox_tol_ || p.x > root_bmax_.x + root_bbox_tol_ ||
                     p.y < root_bmin_.y - root_bbox_tol_ || p.y > root_bmax_.y + root_bbox_tol_ ||
                     p.z < root_bmin_.z - root_bbox_tol_ || p.z > root_bmax_.z + root_bbox_tol_)) sign = 1.0;
  return sign * dist;
}

double MeshSDF::evaluate_point_unsigned_capped(const Vec3& p, double max_dist, int32_t& prev_facet) const noexcept {
  if (std::max({std::abs(p.x), std::abs(p.y), std::abs(p.z)}) >= 1e30) return p.norm();
  int32_t facet = -1;
  const double d_sq = tree_.closest_dist_sq_capped(p, max_dist * max_dist * (1.0 + 1e-12) + 1e-30, prev_facet, facet);
  if (facet >= 0) { prev_facet = facet; return std::sqrt(d_sq); }
  return kInf;
}

int32_t MeshSDF::evaluate(const double* points, int64_t n_points, double* out_phi, double* out_grad) const {
  if (!points || !out_phi || n_points <= 0) return -1;
  std::atomic<bool> omp_failed{false};
#ifdef _OPENMP
#pragma omp parallel
  {
    try {
      int32_t prev_facet = -1;
#pragma omp for schedule(dynamic, 256)
      for (int64_t i = 0; i < n_points; ++i) {
        const Vec3 p(points[3 * i], points[3 * i + 1], points[3 * i + 2]);
        if (out_grad) {
          Vec3 grad;
          evaluate_point_with_grad(p, prev_facet, out_phi[i], grad);
          out_grad[3 * i] = grad.x; out_grad[3 * i + 1] = grad.y; out_grad[3 * i + 2] = grad.z;
        } else {
          out_phi[i] = evaluate_point(p, prev_facet);
        }
      }
    } catch (...) { omp_failed.store(true, std::memory_order_relaxed); }
  }
#else
  int32_t prev_facet = -1;
  for (int64_t i = 0; i < n_points; ++i) {
    const Vec3 p(points[3 * i], points[3 * i + 1], points[3 * i + 2]);
    if (out_grad) {
      Vec3 grad;
      evaluate_point_with_grad(p, prev_facet, out_phi[i], grad);
      out_grad[3 * i] = grad.x; out_grad[3 * i + 1] = grad.y; out_grad[3 * i + 2] = grad.z;
    } else {
      out_phi[i] = evaluate_point(p, prev_facet);
    }
  }
#endif
  return omp_failed.load(std::memory_order_relaxed) ? -2 : 0;
}

int32_t MeshSDF::winding_number(const double* points, int64_t n_points, double* out_wn) const {
  if (!points || !out_wn || n_points <= 0) return -1;
  if (tree_.faces().empty()) { std::fill(out_wn, out_wn + n_points, 0.0); return 0; }
  std::call_once(wn_once_, [&]() {
    wn_tree_ = std::make_unique<WindingAABBTree>(tree_.vertices(), tree_.faces(), 4);
  });
  const WindingAABBTree& wt = *wn_tree_;
  std::atomic<bool> omp_failed{false};
#ifdef _OPENMP
#pragma omp parallel
  {
    try {
#pragma omp for schedule(dynamic, 128)
      for (int64_t i = 0; i < n_points; ++i) {
        out_wn[i] = wt.evaluate_winding_number(Vec3(points[3 * i], points[3 * i + 1], points[3 * i + 2]));
      }
    } catch (...) { omp_failed.store(true, std::memory_order_relaxed); }
  }
#else
  for (int64_t i = 0; i < n_points; ++i) {
    out_wn[i] = wt.evaluate_winding_number(Vec3(points[3 * i], points[3 * i + 1], points[3 * i + 2]));
  }
#endif
  return omp_failed.load(std::memory_order_relaxed) ? -2 : 0;
}

int32_t MeshSDF::voromesh_loss(
    const double* points, int64_t n_points, const double* seeds, int64_t n_seeds,
    int32_t k, double* out_loss, double* out_dists, double* out_grads, const double* seed_signs
) {
  if (!points || !seeds || n_points <= 0 || n_seeds < 2 || k <= 0) return -1;
  const int32_t k_eff = static_cast<int32_t>(std::min<int64_t>(k, n_seeds - 1));
  std::vector<Vec3> s(static_cast<size_t>(n_seeds));
  for (int64_t i = 0; i < n_seeds; ++i) s[static_cast<size_t>(i)] = Vec3(seeds[3 * i], seeds[3 * i + 1], seeds[3 * i + 2]);
  std::vector<std::vector<int32_t>> nbrs_all(static_cast<size_t>(n_seeds));
  for (int64_t i = 0; i < n_seeds; ++i) {
    std::vector<std::pair<double, int32_t>> dists;
    dists.reserve(static_cast<size_t>(n_seeds - 1));
    for (int64_t j = 0; j < n_seeds; ++j) {
      if (i != j) dists.emplace_back((s[static_cast<size_t>(i)] - s[static_cast<size_t>(j)]).norm2(), static_cast<int32_t>(j));
    }
    std::partial_sort(dists.begin(), dists.begin() + k_eff, dists.end());
    auto& nb = nbrs_all[static_cast<size_t>(i)];
    nb.resize(static_cast<size_t>(k_eff));
    for (int32_t n = 0; n < k_eff; ++n) nb[static_cast<size_t>(n)] = dists[static_cast<size_t>(n)].second;
  }
  double loss_acc = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:loss_acc) schedule(dynamic, 64)
#endif
  for (int64_t p_idx = 0; p_idx < n_points; ++p_idx) {
    const Vec3 x(points[3 * p_idx], points[3 * p_idx + 1], points[3 * p_idx + 2]);
    int64_t nearest = 0;
    double best_sq = (x - s[0]).norm2();
    for (int64_t i = 1; i < n_seeds; ++i) {
      const double dsq = (x - s[static_cast<size_t>(i)]).norm2();
      if (dsq < best_sq) { best_sq = dsq; nearest = i; }
    }
    const auto& nbrs = nbrs_all[static_cast<size_t>(nearest)];
    const Vec3& qi = s[static_cast<size_t>(nearest)];
    auto scan = [&](bool opp, double& min_abs, double& best_h, Vec3& best_n) {
      for (int32_t j_idx : nbrs) {
        if (opp && seed_signs[nearest] * seed_signs[j_idx] >= 0.0) continue;
        const Vec3& qj = s[static_cast<size_t>(j_idx)];
        const Vec3 delta = qj - qi;
        const double dl = delta.norm();
        if (dl < 1e-15) continue;
        const Vec3 n = delta / dl;
        const double h = dot(x - (qi + qj) * 0.5, n), ah = std::abs(h);
        if (ah < min_abs) { min_abs = ah; best_h = h; best_n = n; }
      }
    };
    double min_h_abs = kInf, best_h = 0.0; Vec3 best_n(0, 0, 1);
    scan(seed_signs != nullptr, min_h_abs, best_h, best_n);
    if (seed_signs != nullptr && std::isinf(min_h_abs)) scan(false, min_h_abs, best_h, best_n);
    loss_acc += min_h_abs * min_h_abs;
    if (out_dists) out_dists[p_idx] = min_h_abs;
    if (out_grads) {
      const Vec3 g = best_n * ((best_h >= 0.0) ? 1.0 : -1.0);
      out_grads[3 * p_idx] = g.x; out_grads[3 * p_idx + 1] = g.y; out_grads[3 * p_idx + 2] = g.z;
    }
  }
  if (out_loss) *out_loss = loss_acc / static_cast<double>(n_points);
  return 0;
}

int32_t MeshSDF::segments_blocked(const double* pts_a, const double* pts_b, int64_t n_seg, uint8_t* out_blocked) const {
  if (n_seg < 0) return -1;
  if (n_seg == 0) return 0;
  if (!pts_a || !pts_b || !out_blocked) return -1;
  std::atomic<bool> omp_failed{false}, non_finite{false};
#ifdef _OPENMP
#pragma omp parallel
  {
    try {
#pragma omp for schedule(dynamic, 64)
      for (int64_t i = 0; i < n_seg; ++i) {
        if (omp_failed.load(std::memory_order_relaxed) || non_finite.load(std::memory_order_relaxed)) continue;
        const Vec3 a(pts_a[3 * i], pts_a[3 * i + 1], pts_a[3 * i + 2]);
        const Vec3 b(pts_b[3 * i], pts_b[3 * i + 1], pts_b[3 * i + 2]);
        if (!std::isfinite(a.x) || !std::isfinite(a.y) || !std::isfinite(a.z) ||
            !std::isfinite(b.x) || !std::isfinite(b.y) || !std::isfinite(b.z)) {
          non_finite.store(true, std::memory_order_relaxed); continue;
        }
        out_blocked[i] = tree_.segment_intersects(a, b) ? 1u : 0u;
      }
    } catch (...) { omp_failed.store(true, std::memory_order_relaxed); }
  }
#else
  for (int64_t i = 0; i < n_seg; ++i) {
    const Vec3 a(pts_a[3 * i], pts_a[3 * i + 1], pts_a[3 * i + 2]);
    const Vec3 b(pts_b[3 * i], pts_b[3 * i + 1], pts_b[3 * i + 2]);
    if (!std::isfinite(a.x) || !std::isfinite(a.y) || !std::isfinite(a.z) ||
        !std::isfinite(b.x) || !std::isfinite(b.y) || !std::isfinite(b.z)) return -1;
    out_blocked[i] = tree_.segment_intersects(a, b) ? 1u : 0u;
  }
#endif
  if (omp_failed.load(std::memory_order_relaxed)) return -2;
  if (non_finite.load(std::memory_order_relaxed)) return -1;
  return 0;
}

}  // namespace cfd
