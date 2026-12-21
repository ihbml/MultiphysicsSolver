#include "hexcore_state.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace cfd::hexcore {

namespace {

bool hasPositiveHex8CornerTets(
    const std::array<int64_t, 8>& hc, const std::vector<Vec3>& pts, double v_bg
) noexcept {
  static constexpr int kC[8][4] = {
      {0, 1, 3, 4}, {1, 2, 0, 5}, {2, 3, 1, 6}, {3, 0, 2, 7},
      {4, 7, 5, 0}, {5, 4, 6, 1}, {6, 5, 7, 2}, {7, 6, 4, 3},
  };
  const double min_det = 1e-12 * v_bg;
  for (int k = 0; k < 8; ++k) {
    const Vec3& p0 = pts[static_cast<size_t>(hc[static_cast<size_t>(kC[k][0])])];
    if (dot(cross(pts[static_cast<size_t>(hc[static_cast<size_t>(kC[k][1])])] - p0,
                  pts[static_cast<size_t>(hc[static_cast<size_t>(kC[k][2])])] - p0),
            pts[static_cast<size_t>(hc[static_cast<size_t>(kC[k][3])])] - p0) <= min_det) {
      return false;
    }
  }
  return true;
}

void flipWindingInconsistentSDF(
    const MeshSDF& sdf, const std::vector<double>& pts,
    std::vector<double>& phis, std::vector<double>& grads
) {
  const int64_t n = static_cast<int64_t>(phis.size());
  if (n <= 0) return;
  std::vector<double> wns(static_cast<size_t>(n), 0.0);
  sdf.winding_number(pts.data(), n, wns.data());
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int64_t i = 0; i < n; ++i) {
    const bool inside = (wns[static_cast<size_t>(i)] > 0.5);
    const double phi = phis[static_cast<size_t>(i)];
    if ((inside && phi > 0.0) || (!inside && phi < 0.0)) {
      phis[static_cast<size_t>(i)] = -phi;
      for (int d = 0; d < 3; ++d) grads[static_cast<size_t>(3 * i + d)] = -grads[static_cast<size_t>(3 * i + d)];
    }
  }
}

Vec3 solveQefJacobi3x3(const double A_in[3][3], const Vec3& b) noexcept {
  double D[3][3] = {
      {A_in[0][0], A_in[0][1], A_in[0][2]},
      {A_in[1][0], A_in[1][1], A_in[1][2]},
      {A_in[2][0], A_in[2][1], A_in[2][2]},
  };
  double V[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
  for (int sweep = 0; sweep < 15; ++sweep) {
    int p = 0, q = 1;
    double mo = std::abs(D[0][1]);
    if (std::abs(D[0][2]) > mo) { mo = std::abs(D[0][2]); p = 0; q = 2; }
    if (std::abs(D[1][2]) > mo) { mo = std::abs(D[1][2]); p = 1; q = 2; }
    if (mo <= 1e-14) break;
    const double apq = D[p][q], tau = (D[q][q] - D[p][p]) / (2.0 * apq);
    const double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                  : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
    const double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c;
    const double app = D[p][p], aqq = D[q][q];
    D[p][p] = app - t * apq; D[q][q] = aqq + t * apq; D[p][q] = D[q][p] = 0.0;
    const int r = 3 - p - q;
    const double arp = D[r][p], arq = D[r][q];
    D[r][p] = D[p][r] = c * arp - s * arq;
    D[r][q] = D[q][r] = s * arp + c * arq;
    for (int row = 0; row < 3; ++row) {
      const double vp = V[row][p], vq = V[row][q];
      V[row][p] = c * vp - s * vq; V[row][q] = s * vp + c * vq;
    }
  }
  const double lmax = std::max({D[0][0], D[1][1], D[2][2]});
  if (lmax <= 1e-12) return Vec3(0, 0, 0);
  const double thresh = 0.05 * lmax;
  Vec3 dq(0, 0, 0);
  for (int m = 0; m < 3; ++m) {
    if (D[m][m] > thresh) {
      const Vec3 vm(V[0][m], V[1][m], V[2][m]);
      dq += (dot(vm, b) / D[m][m]) * vm;
    }
  }
  return dq;
}

inline void sortUnique(std::vector<int64_t>& v) {
  if (v.empty()) return;
  std::sort(v.begin(), v.end());
  v.erase(std::unique(v.begin(), v.end()), v.end());
}

inline void sortUniqueI32(std::vector<int32_t>& v) {
  if (v.empty()) return;
  std::sort(v.begin(), v.end());
  v.erase(std::unique(v.begin(), v.end()), v.end());
}

}  // namespace

int32_t passSnapWallVertices(HexcoreState& st) {
  auto release_sdf = [&]() {
    st.sdf.reset();
    std::vector<double>().swap(st.shifted_surf_points);
  };
  if (!st.options.snap_cut_cells) { release_sdf(); return 0; }

  const int64_t n_faces = st.faces.size();
  const size_t n_pts = st.node_coords.size();
  std::vector<int64_t> wall_verts;
  std::vector<uint8_t> is_wall_vert(n_pts, 0), is_ff_vert(n_pts, 0);

  for (int64_t f = 0; f < n_faces; ++f) {
    const size_t fs = static_cast<size_t>(f);
    const bool is_ff = (st.faces.flags[fs] & kFlagFarfield) != 0;
    const int64_t* fn = st.faces.face_nodes(fs);
    const size_t nv = st.faces.face_nv(fs);
    if (st.faces.neighbour[fs] == -1 && !is_ff) {
      for (size_t k = 0; k < nv; ++k) {
        const size_t vs = static_cast<size_t>(fn[k]);
        if (!is_wall_vert[vs]) { is_wall_vert[vs] = 1; wall_verts.push_back(fn[k]); }
      }
    } else if (is_ff) {
      for (size_t k = 0; k < nv; ++k) is_ff_vert[static_cast<size_t>(fn[k])] = 1;
    }
  }
  if (wall_verts.empty()) { release_sdf(); return 0; }
  std::sort(wall_verts.begin(), wall_verts.end());
  const size_t n_wall = wall_verts.size();

  std::vector<int32_t> vert_to_wall(n_pts, -1);
  for (size_t i = 0; i < n_wall; ++i) vert_to_wall[static_cast<size_t>(wall_verts[i])] = static_cast<int32_t>(i);

  std::vector<int64_t> wall_cells;
  wall_cells.reserve(n_wall * 4);
  for (int64_t f = 0; f < n_faces; ++f) {
    const size_t fs = static_cast<size_t>(f);
    const int64_t* fn = st.faces.face_nodes(fs);
    const size_t nv = st.faces.face_nv(fs);
    bool hit = false;
    for (size_t k = 0; k < nv; ++k) { if (is_wall_vert[static_cast<size_t>(fn[k])]) { hit = true; break; } }
    if (!hit) continue;
    if (st.faces.owner[fs] >= 0) wall_cells.push_back(st.faces.owner[fs]);
    if (st.faces.neighbour[fs] >= 0) wall_cells.push_back(st.faces.neighbour[fs]);
  }
  sortUnique(wall_cells);

  const size_t n_wc = wall_cells.size();
  std::vector<std::vector<int32_t>> wc_wall_idx(n_wc), wv_to_wc(n_wall);
  std::vector<double> h_local(n_wall, 1e30), smooth_h;
  std::vector<int32_t> pt_to_smooth(n_pts, -1);
  std::vector<int64_t> smooth_verts;
  smooth_verts.reserve(n_wall * 2);
  smooth_h.reserve(n_wall * 2);

  for (size_t slot = 0; slot < n_wc; ++slot) {
    const int64_t c = wall_cells[slot];
    const double h_cell = st.cell_h_min[static_cast<size_t>(c)];
    auto& wl = wc_wall_idx[slot];
    const int64_t fb = st.cell_face_offsets[static_cast<size_t>(c)];
    const int64_t fe = st.cell_face_offsets[static_cast<size_t>(c) + 1];
    for (int64_t ci = fb; ci < fe; ++ci) {
      const size_t fs = static_cast<size_t>(st.cell_face_ids[static_cast<size_t>(ci)]);
      const int64_t* fn = st.faces.face_nodes(fs);
      const size_t nv = st.faces.face_nv(fs);
      for (size_t k = 0; k < nv; ++k) {
        const int64_t v = fn[k];
        const size_t vs = static_cast<size_t>(v);
        if (is_ff_vert[vs]) continue;
        int32_t sid = pt_to_smooth[vs];
        if (sid < 0) {
          sid = static_cast<int32_t>(smooth_verts.size());
          pt_to_smooth[vs] = sid;
          smooth_verts.push_back(v);
          smooth_h.push_back(h_cell);
        } else if (h_cell < smooth_h[static_cast<size_t>(sid)]) {
          smooth_h[static_cast<size_t>(sid)] = h_cell;
        }
        const int32_t wi = vert_to_wall[vs];
        if (wi >= 0) wl.push_back(wi);
      }
    }
    sortUniqueI32(wl);
    for (int32_t wi : wl) {
      wv_to_wc[static_cast<size_t>(wi)].push_back(static_cast<int32_t>(slot));
      h_local[static_cast<size_t>(wi)] = std::min(h_local[static_cast<size_t>(wi)], h_cell);
    }
  }
  const size_t n_smooth = smooth_verts.size();

  // 1-step exact SDF projection (piecewise-linear triangle SDF converges in 1 step on facets;
  // avoids BVH facet tie-flips on symmetric edges under 1e6 translation, AUD-031)
  std::vector<Vec3> orig_wall(n_wall);
  std::vector<double> wall_pts(n_wall * 3), phis(n_wall, 0.0), grads(n_wall * 3, 0.0);
  for (size_t i = 0; i < n_wall; ++i) {
    const Vec3& p = st.node_coords[static_cast<size_t>(wall_verts[i])];
    orig_wall[i] = p;
    wall_pts[3 * i + 0] = p.x; wall_pts[3 * i + 1] = p.y; wall_pts[3 * i + 2] = p.z;
  }
  st.sdf->evaluate(wall_pts.data(), static_cast<int64_t>(n_wall), phis.data(), grads.data());
  if (st.is_multi_shell_closed) flipWindingInconsistentSDF(*st.sdf, wall_pts, phis, grads);

  std::vector<Vec3> disp(n_wall, Vec3(0, 0, 0));
  std::vector<double> alpha(n_wall, 0.0);
  std::vector<uint8_t> eligible_qef(n_wall, 0), is_qef_feat(n_wall, 0);

  for (size_t i = 0; i < n_wall; ++i) {
    if (is_ff_vert[static_cast<size_t>(wall_verts[i])]) continue;
    const Vec3 g(grads[3 * i + 0], grads[3 * i + 1], grads[3 * i + 2]);
    const double g2 = g.norm2();
    if (g2 <= 1e-12) continue;
    eligible_qef[i] = 1;
    Vec3 d = -(phis[i] / g2) * g;
    const double dl = d.norm(), ms = 0.95 * h_local[i];
    if (dl > ms && dl > 1e-15) d *= (ms / dl);
    if (d.norm2() > 0.0) {
      disp[i] = d; alpha[i] = 1.0;
      st.node_coords[static_cast<size_t>(wall_verts[i])] = orig_wall[i] + d;
    }
  }

  // QEF Dual-Contouring Sharp-Feature Snap
  {
    const size_t n_probes = n_wall * 6;
    std::vector<double> probe_pts(n_probes * 3, 0.0), p_phis(n_probes, 0.0), p_grads(n_probes * 3, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(n_wall); ++ii) {
      const size_t i = static_cast<size_t>(ii);
      const Vec3 q = orig_wall[i] + disp[i];
      const double dt = 0.25 * h_local[i];
      const Vec3 offs[6] = {{dt, 0, 0}, {-dt, 0, 0}, {0, dt, 0}, {0, -dt, 0}, {0, 0, dt}, {0, 0, -dt}};
      for (int s = 0; s < 6; ++s) {
        const size_t pi = i * 6 + static_cast<size_t>(s);
        const Vec3 p = q + offs[s];
        probe_pts[3 * pi + 0] = p.x; probe_pts[3 * pi + 1] = p.y; probe_pts[3 * pi + 2] = p.z;
      }
    }
    st.sdf->evaluate(probe_pts.data(), static_cast<int64_t>(n_probes), p_phis.data(), p_grads.data());
    if (st.is_multi_shell_closed) flipWindingInconsistentSDF(*st.sdf, probe_pts, p_phis, p_grads);

    std::atomic<bool> qef_failed{false};
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(n_wall); ++ii) {
      if (qef_failed.load(std::memory_order_relaxed)) continue;
      try {
        const size_t i = static_cast<size_t>(ii);
        if (!eligible_qef[i]) continue;
        const Vec3 q = orig_wall[i] + disp[i];
        std::array<Vec3, 7> nrms{}, ppts{};
        int mp = 0;
        const Vec3 g0(grads[3 * i + 0], grads[3 * i + 1], grads[3 * i + 2]);
        const double g02 = g0.norm2();
        if (g02 <= 1e-12) continue;
        nrms[mp] = g0 / std::sqrt(g02); ppts[mp] = orig_wall[i] - (phis[i] / g02) * g0; ++mp;
        for (int s = 0; s < 6; ++s) {
          const size_t pi = i * 6 + static_cast<size_t>(s);
          const Vec3 gk(p_grads[3 * pi + 0], p_grads[3 * pi + 1], p_grads[3 * pi + 2]);
          const double gk2 = gk.norm2();
          if (gk2 > 1e-12) {
            const Vec3 pk(probe_pts[3 * pi + 0], probe_pts[3 * pi + 1], probe_pts[3 * pi + 2]);
            nrms[mp] = gk / std::sqrt(gk2); ppts[mp] = pk - (p_phis[pi] / gk2) * gk; ++mp;
          }
        }
        double min_dot = 1.0;
        for (int a = 0; a < mp; ++a)
          for (int b = a + 1; b < mp; ++b) min_dot = std::min(min_dot, dot(nrms[a], nrms[b]));
        if (min_dot < 0.819152) {
          double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
          Vec3 rhs(0, 0, 0);
          for (int k = 0; k < mp; ++k) {
            const Vec3& n = nrms[k];
            const double dp = dot(n, ppts[k] - q);
            A[0][0] += n.x * n.x; A[0][1] += n.x * n.y; A[0][2] += n.x * n.z;
            A[1][1] += n.y * n.y; A[1][2] += n.y * n.z; A[2][2] += n.z * n.z;
            rhs += n * dp;
          }
          A[1][0] = A[0][1]; A[2][0] = A[0][2]; A[2][1] = A[1][2];
          Vec3 dq = solveQefJacobi3x3(A, rhs);
          const double dql = dq.norm(), mq = 0.45 * h_local[i];
          if (dql > mq && dql > 1e-15) dq *= (mq / dql);
          Vec3 dn_v = disp[i] + dq;
          const double dnl = dn_v.norm(), ms = 0.95 * h_local[i];
          if (dnl > ms && dnl > 1e-15) dn_v *= (ms / dnl);
          if (dn_v.norm2() > 0.0) {
            disp[i] = dn_v; alpha[i] = 1.0; is_qef_feat[i] = 1;
            st.node_coords[static_cast<size_t>(wall_verts[i])] = orig_wall[i] + dn_v;
          }
        }
      } catch (...) { qef_failed.store(true, std::memory_order_relaxed); }
    }
    if (qef_failed.load(std::memory_order_relaxed)) { release_sdf(); return -12; }
  }

  const MeshTopoView tv{
      st.n_active_cells, st.cell_v_bg.data(), st.cell_face_offsets.data(),
      st.cell_face_ids.data(), st.faces.node_offsets.data(), st.faces.node_ids.data(),
      st.faces.owner.data(), st.faces.neighbour.data(),
  };

  std::vector<int64_t> eval_cells = wall_cells;
  for (int64_t f = 0; f < n_faces; ++f) {
    const size_t fs = static_cast<size_t>(f);
    const int64_t* fn = st.faces.face_nodes(fs);
    const size_t nv = st.faces.face_nv(fs);
    bool hit = false;
    for (size_t k = 0; k < nv; ++k) { if (pt_to_smooth[static_cast<size_t>(fn[k])] >= 0) { hit = true; break; } }
    if (!hit) continue;
    if (st.faces.owner[fs] >= 0) eval_cells.push_back(st.faces.owner[fs]);
    if (st.faces.neighbour[fs] >= 0) eval_cells.push_back(st.faces.neighbour[fs]);
  }
  sortUnique(eval_cells);

  std::vector<int32_t> cell_to_ec(static_cast<size_t>(st.n_active_cells), -1);
  for (size_t i = 0; i < eval_cells.size(); ++i) cell_to_ec[static_cast<size_t>(eval_cells[i])] = static_cast<int32_t>(i);
  std::vector<int32_t> ec_to_wc(eval_cells.size(), -1);
  for (size_t s = 0; s < n_wc; ++s) ec_to_wc[static_cast<size_t>(cell_to_ec[static_cast<size_t>(wall_cells[s])])] = static_cast<int32_t>(s);

  std::vector<Vec3> cents = st.cell_approx_center;
  std::vector<int64_t> cent_cells = eval_cells;
  for (int64_t c : eval_cells) {
    const int64_t fb = st.cell_face_offsets[static_cast<size_t>(c)];
    const int64_t fe = st.cell_face_offsets[static_cast<size_t>(c) + 1];
    for (int64_t ci = fb; ci < fe; ++ci) {
      const size_t fs = static_cast<size_t>(st.cell_face_ids[static_cast<size_t>(ci)]);
      if (st.faces.owner[fs] >= 0) cent_cells.push_back(st.faces.owner[fs]);
      if (st.faces.neighbour[fs] >= 0) cent_cells.push_back(st.faces.neighbour[fs]);
    }
  }
  sortUnique(cent_cells);
  std::atomic<bool> cent_failed{false};
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int64_t i = 0; i < static_cast<int64_t>(cent_cells.size()); ++i) {
    if (cent_failed.load(std::memory_order_relaxed)) continue;
    try {
      const int64_t c = cent_cells[static_cast<size_t>(i)];
      cents[static_cast<size_t>(c)] = computeFastCellCentroid(tv, c, st.node_coords);
    } catch (...) {
      cent_failed.store(true, std::memory_order_relaxed);
    }
  }
  if (cent_failed.load(std::memory_order_relaxed)) return -14;
  std::vector<int64_t>().swap(cent_cells);

  bool adj_built = false;
  std::vector<std::vector<int64_t>> sv_cells, sv_nbrs, sv_wall_nbrs;
  auto ensure_adj = [&]() {
    if (adj_built) return;
    adj_built = true;
    sv_cells.resize(n_smooth); sv_nbrs.resize(n_smooth); sv_wall_nbrs.resize(n_smooth);
    for (int64_t c : eval_cells) {
      const int64_t fb = st.cell_face_offsets[static_cast<size_t>(c)];
      const int64_t fe = st.cell_face_offsets[static_cast<size_t>(c) + 1];
      for (int64_t ci = fb; ci < fe; ++ci) {
        const size_t fs = static_cast<size_t>(st.cell_face_ids[static_cast<size_t>(ci)]);
        const int64_t* fn = st.faces.face_nodes(fs);
        const size_t nv = st.faces.face_nv(fs);
        const bool is_wf = (st.faces.neighbour[fs] == -1 && (st.faces.flags[fs] & kFlagFarfield) == 0);
        for (size_t k = 0; k < nv; ++k) {
          const int32_t sid = pt_to_smooth[static_cast<size_t>(fn[k])];
          if (sid < 0) continue;
          const size_t ss = static_cast<size_t>(sid);
          sv_cells[ss].push_back(c);
          const int64_t vn = fn[(k + 1) % nv], vp = fn[(k + nv - 1) % nv];
          sv_nbrs[ss].push_back(vn); sv_nbrs[ss].push_back(vp);
          if (is_wf && is_wall_vert[static_cast<size_t>(fn[k])]) {
            if (is_wall_vert[static_cast<size_t>(vn)]) sv_wall_nbrs[ss].push_back(vn);
            if (is_wall_vert[static_cast<size_t>(vp)]) sv_wall_nbrs[ss].push_back(vp);
          }
        }
      }
    }
    for (size_t s = 0; s < n_smooth; ++s) { sortUnique(sv_cells[s]); sortUnique(sv_nbrs[s]); sortUnique(sv_wall_nbrs[s]); }
  };

  auto eval_sid_at = [&](size_t ss, int64_t v, const Vec3& cand_pos, bool& ok,
                         double& min_e, double& min_pn, double& max_sk, double& min_pyr,
                         Vec3* out_pdir = nullptr) {
    const auto& inc = sv_cells[ss];
    std::array<Vec3, 24> ov_s{};
    std::vector<Vec3> ov_h;
    Vec3* ov_c = (inc.size() <= 24) ? ov_s.data() : (ov_h.resize(inc.size()), ov_h.data());
    for (size_t k = 0; k < inc.size(); ++k) ov_c[k] = computeFastCellCentroid(tv, inc[k], st.node_coords, v, cand_pos);
    ok = true; min_e = 1.0; min_pn = 1.0; max_sk = 0.0; min_pyr = 1e30;
    double wsc = 1e30;
    if (out_pdir) *out_pdir = Vec3(0, 0, 0);
    for (int64_t c : inc) {
      const CellEvalResult ev = evaluateCellPostSplit(tv, c, st.node_coords, cents, true, v, cand_pos, inc.data(), ov_c, inc.size());
      if (!ev.valid) ok = false;
      min_e = std::min(min_e, ev.min_e_oq); min_pn = std::min(min_pn, ev.min_pn_oq);
      max_sk = std::max(max_sk, ev.max_skew); min_pyr = std::min(min_pyr, ev.min_pyr_ratio);
      if (out_pdir) {
        const double sc = ev.valid ? ev.min_oq() : (-10.0 + ev.min_pyr_ratio);
        if (sc < wsc - 1e-8 && ev.worst_face_n.norm2() > 0.5) { wsc = sc; *out_pdir = ev.worst_face_n; }
      }
    }
  };

  // Persistent per-eval-cell status flags (avoids redundant full wall_cells sweeps!)
  std::vector<uint8_t> ec_bad(eval_cells.size(), 0), ec_invalid(eval_cells.size(), 0), ec_severe(eval_cells.size(), 0);
  std::vector<int64_t> ec_wf(eval_cells.size(), -1);
  auto run_optimizer = [&](int max_sweeps, double oq_tgt, double pn_tgt, double sk_tgt,
                           bool allow_tan, bool allow_damp, bool initial_severe_only = false) -> bool {
    std::vector<int64_t> dirty;
    if (initial_severe_only) {
      for (size_t i = 0; i < eval_cells.size(); ++i) {
        if (ec_severe[i] || ec_invalid[i]) dirty.push_back(eval_cells[i]);
      }
    } else {
      dirty = wall_cells;
    }
    std::vector<uint8_t> next_dirty(eval_cells.size(), 0);
    std::vector<int32_t> stamp(eval_cells.size(), 0);
    int32_t cur_stamp = 1;
    for (int sweep = 0; sweep < max_sweeps && !dirty.empty(); ++sweep) {
      const int64_t nd = static_cast<int64_t>(dirty.size());
      std::atomic<bool> failed{false}, any_bad{false};
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 32)
#endif
      for (int64_t i = 0; i < nd; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
          const int64_t c = dirty[static_cast<size_t>(i)];
          const size_t ecs = static_cast<size_t>(cell_to_ec[static_cast<size_t>(c)]);
          const CellEvalResult ev = evaluateCellPostSplit(tv, c, st.node_coords, cents, true);
          const bool bad = !ev.valid || ev.min_e_oq < oq_tgt || ev.min_pn_oq < pn_tgt || ev.max_skew > sk_tgt;
          ec_bad[ecs] = bad ? 1 : 0;
          ec_invalid[ecs] = ev.valid ? 0 : 1;
          ec_severe[ecs] = (!ev.valid || ev.min_e_oq < 0.25 || ev.min_pn_oq < 0.43 || ev.max_skew > 0.70) ? 1 : 0;
          ec_wf[ecs] = ev.worst_face_idx;
          if (bad) any_bad.store(true, std::memory_order_relaxed);
        } catch (...) { failed.store(true, std::memory_order_relaxed); }
      }
      if (failed.load(std::memory_order_relaxed)) return false;
      if (!any_bad.load(std::memory_order_relaxed)) break;
      ensure_adj();

      std::vector<int32_t> active_sids;
      for (int64_t c : dirty) {
        if (!ec_bad[static_cast<size_t>(cell_to_ec[static_cast<size_t>(c)])]) continue;
        const int64_t fb = st.cell_face_offsets[static_cast<size_t>(c)];
        const int64_t fe = st.cell_face_offsets[static_cast<size_t>(c) + 1];
        for (int64_t ci = fb; ci < fe; ++ci) {
          const size_t fs = static_cast<size_t>(st.cell_face_ids[static_cast<size_t>(ci)]);
          const int64_t* fn = st.faces.face_nodes(fs);
          const size_t nv = st.faces.face_nv(fs);
          for (size_t k = 0; k < nv; ++k) {
            const int32_t sid = pt_to_smooth[static_cast<size_t>(fn[k])];
            if (sid < 0) continue;
            const int32_t wi = vert_to_wall[static_cast<size_t>(fn[k])];
            if (!allow_tan && !allow_damp && wi >= 0) continue;
            if (wi >= 0 && is_qef_feat[static_cast<size_t>(wi)] && !allow_damp) continue;
            active_sids.push_back(sid);
          }
        }
      }
      if (active_sids.empty()) break;
      sortUniqueI32(active_sids);

      std::vector<int32_t> tan_sids, sid_to_tan(n_smooth, -1);
      std::vector<double> tan_pts;
      if (allow_tan) {
        for (int32_t sid : active_sids) {
          const size_t ss = static_cast<size_t>(sid);
          const int64_t v = smooth_verts[ss];
          const int32_t wi = vert_to_wall[static_cast<size_t>(v)];
          if (wi < 0 || sv_wall_nbrs[ss].empty() || is_qef_feat[static_cast<size_t>(wi)]) continue;
          Vec3 avg(0, 0, 0);
          for (int64_t nb : sv_wall_nbrs[ss]) avg += st.node_coords[static_cast<size_t>(nb)];
          avg /= static_cast<double>(sv_wall_nbrs[ss].size());
          Vec3 ns(grads[3 * static_cast<size_t>(wi) + 0], grads[3 * static_cast<size_t>(wi) + 1], grads[3 * static_cast<size_t>(wi) + 2]);
          const double nl = ns.norm();
          if (nl <= 1e-12) continue;
          ns /= nl;
          Vec3 t = avg - st.node_coords[static_cast<size_t>(v)];
          t -= ns * dot(t, ns);
          const double tl = t.norm(), max_t = 0.35 * h_local[static_cast<size_t>(wi)];
          if (tl <= 1e-8 * h_local[static_cast<size_t>(wi)]) continue;
          if (tl > max_t) t *= (max_t / tl);
          const Vec3 q = st.node_coords[static_cast<size_t>(v)] + t;
          sid_to_tan[ss] = static_cast<int32_t>(tan_sids.size());
          tan_sids.push_back(sid);
          tan_pts.push_back(q.x); tan_pts.push_back(q.y); tan_pts.push_back(q.z);
        }
      }
      std::vector<Vec3> tan_proj(tan_sids.size());
      std::vector<uint8_t> tan_ok(tan_sids.size(), 0);
      if (!tan_sids.empty()) {
        std::vector<double> tphi(tan_sids.size(), 0.0), tgrad(tan_sids.size() * 3, 0.0);
        st.sdf->evaluate(tan_pts.data(), static_cast<int64_t>(tan_sids.size()), tphi.data(), tgrad.data());
        if (st.is_multi_shell_closed) flipWindingInconsistentSDF(*st.sdf, tan_pts, tphi, tgrad);
        for (size_t j = 0; j < tan_sids.size(); ++j) {
          const int32_t wi = vert_to_wall[static_cast<size_t>(smooth_verts[static_cast<size_t>(tan_sids[j])])];
          const Vec3 g(tgrad[3 * j + 0], tgrad[3 * j + 1], tgrad[3 * j + 2]);
          const double g2 = g.norm2();
          if (g2 <= 1e-12) continue;
          const Vec3 pp = Vec3(tan_pts[3 * j + 0], tan_pts[3 * j + 1], tan_pts[3 * j + 2]) - (tphi[j] / g2) * g;
          if ((pp - orig_wall[static_cast<size_t>(wi)]).norm() <= 0.95 * h_local[static_cast<size_t>(wi)]) {
            tan_proj[j] = pp; tan_ok[j] = 1;
          }
        }
      }

      bool any_moved = false;
      std::vector<int32_t> rem = active_sids, batch, next_rem;
      std::vector<Vec3> prop_pos;
      std::vector<uint8_t> prop_moved;
      while (!rem.empty()) {
        batch.clear(); next_rem.clear();
        if (++cur_stamp <= 0) { std::fill(stamp.begin(), stamp.end(), 0); cur_stamp = 1; }
        for (int32_t sid : rem) {
          bool conflict = false;
          for (int64_t c : sv_cells[static_cast<size_t>(sid)]) {
            if (stamp[static_cast<size_t>(cell_to_ec[static_cast<size_t>(c)])] == cur_stamp) { conflict = true; break; }
          }
          if (conflict) {
            next_rem.push_back(sid);
          } else {
            for (int64_t c : sv_cells[static_cast<size_t>(sid)]) stamp[static_cast<size_t>(cell_to_ec[static_cast<size_t>(c)])] = cur_stamp;
            batch.push_back(sid);
          }
        }
        rem.swap(next_rem);
        const int64_t nb_sz = static_cast<int64_t>(batch.size());
        prop_pos.resize(static_cast<size_t>(nb_sz));
        prop_moved.assign(static_cast<size_t>(nb_sz), 0);
        std::atomic<bool> col_failed{false};

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int64_t bi = 0; bi < nb_sz; ++bi) {
          if (col_failed.load(std::memory_order_relaxed)) continue;
          try {
            const size_t ss = static_cast<size_t>(batch[static_cast<size_t>(bi)]);
            const int64_t v = smooth_verts[ss];
            const Vec3 p_cur = st.node_coords[static_cast<size_t>(v)];
            bool b_ok = false;
            double b_e = -1.0, b_pn = 1.0, b_sk = 10.0, b_pyr = -1.0;
            Vec3 pdir(0, 0, 0);
            eval_sid_at(ss, v, p_cur, b_ok, b_e, b_pn, b_sk, b_pyr, &pdir);
            if (b_ok && b_e >= oq_tgt && b_pn >= pn_tgt && b_sk <= sk_tgt) continue;
            double b_oq = std::min(b_e, b_pn);
            Vec3 b_pos = p_cur;
            bool imp = false;
            auto try_c = [&](const Vec3& cand) {
              bool cv = false;
              double ce = -1.0, cpn = 1.0, csk = 10.0, cpy = -1.0;
              eval_sid_at(ss, v, cand, cv, ce, cpn, csk, cpy);
              const double coq = std::min(ce, cpn);
              const bool better = (!b_ok && cv) ||
                                  (cv == b_ok && !cv && cpy > b_pyr + 1e-7) ||
                                  (cv && b_ok && (coq > b_oq + 1e-4 ||
                                                  (coq >= b_oq - 1e-5 && (cpn > b_pn + 1e-3 || csk < b_sk - 1e-3))));
              if (better) { b_ok = cv; b_e = ce; b_pn = cpn; b_oq = coq; b_sk = csk; b_pyr = cpy; b_pos = cand; imp = true; }
            };
            const int32_t wi = vert_to_wall[static_cast<size_t>(v)];
            if (wi >= 0) {
              if (allow_tan && (!b_ok || b_e < 0.25 || b_pn < 0.43 || b_sk > 0.65)) {
                const int32_t ts = sid_to_tan[ss];
                if (ts >= 0 && tan_ok[static_cast<size_t>(ts)]) {
                  try_c(tan_proj[static_cast<size_t>(ts)]);
                }
              }
              if (allow_damp && alpha[static_cast<size_t>(wi)] > 0.0 && (!b_ok || b_e < 0.25 || b_pn < 0.45)) {
                const size_t wis = static_cast<size_t>(wi);
                for (double f : {0.8, 0.6, 0.35, 0.0}) {
                  try_c(orig_wall[wis] + (alpha[wis] * f) * disp[wis]);
                }
              }
            } else {
              if (!sv_nbrs[ss].empty()) {
                Vec3 lap(0, 0, 0);
                for (int64_t nb : sv_nbrs[ss]) lap += st.node_coords[static_cast<size_t>(nb)];
                lap /= static_cast<double>(sv_nbrs[ss].size());
                try_c(p_cur + 0.45 * (lap - p_cur));
                try_c(lap);
              }
              if (!sv_cells[ss].empty()) {
                Vec3 ca(0, 0, 0);
                for (int64_t c : sv_cells[ss]) ca += cents[static_cast<size_t>(c)];
                ca /= static_cast<double>(sv_cells[ss].size());
                try_c(p_cur + 0.55 * (ca - p_cur));
              }
              const double h = smooth_h[ss];
              if (h < 1e20 && pdir.norm2() > 0.5 &&
                  !(b_ok && b_e >= oq_tgt && b_pn >= pn_tgt && b_sk <= sk_tgt)) {
                try_c(p_cur + (0.14 * h) * pdir); try_c(p_cur - (0.14 * h) * pdir);
                if (b_e < 0.25 || b_pn < 0.58) { try_c(p_cur + (0.28 * h) * pdir); try_c(p_cur - (0.28 * h) * pdir); }
              }
            }
            if (imp) { prop_pos[static_cast<size_t>(bi)] = b_pos; prop_moved[static_cast<size_t>(bi)] = 1; }
          } catch (...) { col_failed.store(true, std::memory_order_relaxed); }
        }
        if (col_failed.load(std::memory_order_relaxed)) return false;

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int64_t bi = 0; bi < nb_sz; ++bi) {
          if (!prop_moved[static_cast<size_t>(bi)]) continue;
          const size_t ss = static_cast<size_t>(batch[static_cast<size_t>(bi)]);
          const int64_t v = smooth_verts[ss];
          st.node_coords[static_cast<size_t>(v)] = prop_pos[static_cast<size_t>(bi)];
          const int32_t wi = vert_to_wall[static_cast<size_t>(v)];
          if (wi >= 0) {
            const size_t wis = static_cast<size_t>(wi);
            const Vec3 nd_v = prop_pos[static_cast<size_t>(bi)] - orig_wall[wis];
            disp[wis] = nd_v;
            alpha[wis] = (nd_v.norm2() > 1e-24) ? 1.0 : 0.0;
          }
          for (int64_t c : sv_cells[ss]) cents[static_cast<size_t>(c)] = computeFastCellCentroid(tv, c, st.node_coords);
        }
        for (int64_t bi = 0; bi < nb_sz; ++bi) {
          if (!prop_moved[static_cast<size_t>(bi)]) continue;
          any_moved = true;
          for (int64_t c : sv_cells[static_cast<size_t>(batch[static_cast<size_t>(bi)])]) {
            next_dirty[static_cast<size_t>(cell_to_ec[static_cast<size_t>(c)])] = 1;
          }
        }
      }
      if (!any_moved) break;
      dirty.clear();
      for (size_t i = 0; i < eval_cells.size(); ++i) {
        if (next_dirty[i]) { next_dirty[i] = 0; dirty.push_back(eval_cells[i]); }
      }
    }
    return true;
  };

  // Stage A: Parallel colored interior smoothing (keeps wall vertices exact for AUD-031 & sharp CAD)
  if (!run_optimizer(4, 0.255, 0.50, 0.65, false, false, false)) { release_sdf(); return -12; }

  // Stage B: Targeted synchronized damping ONLY on cells Stage A actually left invalid
  std::vector<int32_t> dirty_wc;
  for (size_t i = 0; i < eval_cells.size(); ++i) {
    if (ec_invalid[i] && ec_to_wc[i] >= 0) dirty_wc.push_back(ec_to_wc[i]);
  }
  std::vector<uint8_t> cell_failed(n_wc, 0), vert_needs_damp(n_wall, 0), wc_queued(n_wc, 0);
  std::vector<int64_t> cell_wf(n_wc, -1);
  bool any_damped_b = false;
  for (int iter = 0; iter < 16 && !dirty_wc.empty(); ++iter) {
    if (iter > 0) {
      const int64_t nd = static_cast<int64_t>(dirty_wc.size());
      std::atomic<bool> failed{false};
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 32)
#endif
      for (int64_t di = 0; di < nd; ++di) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
          const int32_t slot = dirty_wc[static_cast<size_t>(di)];
          const CellEvalResult ev = evaluateCellPostSplit(tv, wall_cells[static_cast<size_t>(slot)], st.node_coords, cents, false);
          cell_failed[static_cast<size_t>(slot)] = ev.valid ? 0 : 1;
          cell_wf[static_cast<size_t>(slot)] = ev.worst_face_idx;
        } catch (...) { failed.store(true, std::memory_order_relaxed); }
      }
      if (failed.load(std::memory_order_relaxed)) { release_sdf(); return -12; }
    } else {
      for (int32_t slot : dirty_wc) {
        cell_failed[static_cast<size_t>(slot)] = 1;
        cell_wf[static_cast<size_t>(slot)] = ec_wf[static_cast<size_t>(cell_to_ec[static_cast<size_t>(wall_cells[static_cast<size_t>(slot)])])];
      }
    }
    std::vector<int32_t> damped_verts;
    for (int32_t slot : dirty_wc) {
      if (!cell_failed[static_cast<size_t>(slot)]) continue;
      cell_failed[static_cast<size_t>(slot)] = 0;
      bool targeted = false;
      const int64_t wf = cell_wf[static_cast<size_t>(slot)];
      if (wf >= 0 && iter < 8) {
        const size_t wfs = static_cast<size_t>(wf);
        const int64_t* fn = st.faces.face_nodes(wfs);
        const size_t nv = st.faces.face_nv(wfs);
        for (size_t k = 0; k < nv; ++k) {
          const int32_t wi = vert_to_wall[static_cast<size_t>(fn[k])];
          if (wi >= 0 && alpha[static_cast<size_t>(wi)] > 0.0) {
            targeted = true;
            if (!vert_needs_damp[static_cast<size_t>(wi)]) { vert_needs_damp[static_cast<size_t>(wi)] = 1; damped_verts.push_back(wi); }
          }
        }
      }
      if (!targeted) {
        for (int32_t wi : wc_wall_idx[static_cast<size_t>(slot)]) {
          if (alpha[static_cast<size_t>(wi)] > 0.0 && !vert_needs_damp[static_cast<size_t>(wi)]) {
            vert_needs_damp[static_cast<size_t>(wi)] = 1; damped_verts.push_back(wi);
          }
        }
      }
    }
    if (damped_verts.empty()) break;
    any_damped_b = true;
    std::vector<int32_t> next_dirty;
    for (int32_t wi : damped_verts) {
      vert_needs_damp[static_cast<size_t>(wi)] = 0;
      double next_a = alpha[static_cast<size_t>(wi)] * 0.6;
      if (iter + 1 == 16 || next_a < 0.05) next_a = 0.0;
      if (next_a != alpha[static_cast<size_t>(wi)]) {
        alpha[static_cast<size_t>(wi)] = next_a;
        st.node_coords[static_cast<size_t>(wall_verts[static_cast<size_t>(wi)])] = orig_wall[static_cast<size_t>(wi)] + next_a * disp[static_cast<size_t>(wi)];
        for (int32_t nb_slot : wv_to_wc[static_cast<size_t>(wi)]) {
          if (!wc_queued[static_cast<size_t>(nb_slot)]) { wc_queued[static_cast<size_t>(nb_slot)] = 1; next_dirty.push_back(nb_slot); }
        }
      }
    }
    for (int32_t slot : next_dirty) {
      wc_queued[static_cast<size_t>(slot)] = 0;
      const int64_t wc = wall_cells[static_cast<size_t>(slot)];
      ec_severe[static_cast<size_t>(cell_to_ec[static_cast<size_t>(wc)])] = 1;
      cents[static_cast<size_t>(wc)] = computeFastCellCentroid(tv, wc, st.node_coords);
    }
    dirty_wc.swap(next_dirty);
  }

  // Stage C1: On-surface tangential polish (zero off-surface drift!) on any remaining severe cell
  bool any_severe = any_damped_b;
  if (!any_severe) {
    for (uint8_t fl : ec_severe) { if (fl) { any_severe = true; break; } }
  }
  if (any_severe) {
    if (!run_optimizer(3, 0.255, 0.45, 0.68, true, false, true)) { release_sdf(); return -12; }
    // Stage C2: Fallback wall-vertex damping ONLY if any cell still fails OQ<0.25 / NonO>64.5° / Skew>0.70
    bool still_severe = false;
    for (uint8_t fl : ec_severe) { if (fl) { still_severe = true; break; } }
    if (still_severe) {
      if (!run_optimizer(3, 0.255, 0.45, 0.68, true, true, true)) { release_sdf(); return -12; }
    }
  }

  for (int64_t c : eval_cells) {
    if (st.cell_types[static_cast<size_t>(c)] != CellType::HEXAHEDRON) continue;
    const auto& hc = st.hex_corners[static_cast<size_t>(c)];
    if (!hasPositiveHex8CornerTets(hc, st.node_coords, st.cell_v_bg[static_cast<size_t>(c)])) {
      st.cell_types[static_cast<size_t>(c)] = CellType::POLYHEDRON;
      continue;
    }
    std::vector<int64_t> hnodes(hc.begin(), hc.end());
    if (computeCellJENS(st.node_coords, hnodes, CellType::HEXAHEDRON) <= 1e-6) {
      st.cell_types[static_cast<size_t>(c)] = CellType::POLYHEDRON;
    }
  }

  release_sdf();
  return 0;
}

}  // namespace cfd::hexcore
