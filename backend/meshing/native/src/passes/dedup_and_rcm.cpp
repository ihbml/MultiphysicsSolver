#include "hexcore_state.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <tuple>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace cfd::hexcore {

namespace {

struct NbFace {
  int32_t neighbour;
  int32_t face;
};

struct IntSortEntry {
  int64_t owner;
  int64_t neighbour;
  int64_t face;
};

// Alphabetical rank matching patchIdToName():
// "bottom" (0) < "inlet" (1) < "internal" (2) < "outlet" (3) < "sides" (4) < "top" (5) < "wall" (6)
inline int patchAlphaRank(PatchId id) noexcept {
  switch (id) {
    case PatchId::BOTTOM:   return 0;
    case PatchId::INLET:    return 1;
    case PatchId::INTERNAL: return 2;
    case PatchId::OUTLET:   return 3;
    case PatchId::SIDES:    return 4;
    case PatchId::TOP:      return 5;
    case PatchId::WALL:     return 6;
  }
  return 6;
}

inline void sortInternalFacesByPair(
    std::vector<int64_t>& idx_vec,
    int64_t n_cells,
    int64_t n_src_faces,
    const std::vector<int64_t>& owners,
    const std::vector<int64_t>& neighbours
) {
  const size_t n = idx_vec.size();
  if (n <= 1) return;

  // Fast O(F) deterministic owner-bucket sort (avg ~3 faces/bucket) + parallel per-bucket sort
  if (n >= 4096 && n_cells > 0 &&
      n_cells <= static_cast<int64_t>(std::numeric_limits<int32_t>::max()) &&
      n_src_faces <= static_cast<int64_t>(std::numeric_limits<int32_t>::max())) {
    std::vector<int32_t> offsets(static_cast<size_t>(n_cells) + 1, 0);
    for (size_t i = 0; i < n; ++i) {
      ++offsets[static_cast<size_t>(owners[static_cast<size_t>(idx_vec[i])]) + 1];
    }
    for (int64_t c = 0; c < n_cells; ++c) {
      offsets[static_cast<size_t>(c + 1)] += offsets[static_cast<size_t>(c)];
    }
    std::vector<NbFace> items(n);
    std::vector<int32_t> cursor(offsets.begin(), offsets.begin() + static_cast<size_t>(n_cells));
    for (size_t i = 0; i < n; ++i) {
      const int64_t f = idx_vec[i];
      const size_t fs = static_cast<size_t>(f);
      const int32_t pos = cursor[static_cast<size_t>(owners[fs])]++;
      items[static_cast<size_t>(pos)] = NbFace{static_cast<int32_t>(neighbours[fs]), static_cast<int32_t>(f)};
    }
    std::vector<int32_t>().swap(cursor);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int64_t c = 0; c < n_cells; ++c) {
      const int32_t beg = offsets[static_cast<size_t>(c)];
      const int32_t end = offsets[static_cast<size_t>(c + 1)];
      if (end - beg > 1) {
        std::sort(items.begin() + beg, items.begin() + end, [](const NbFace& a, const NbFace& b) noexcept {
          return (a.neighbour != b.neighbour) ? (a.neighbour < b.neighbour) : (a.face < b.face);
        });
      }
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int64_t i = 0; i < static_cast<int64_t>(n); ++i) {
      idx_vec[static_cast<size_t>(i)] = static_cast<int64_t>(items[static_cast<size_t>(i)].face);
    }
    return;
  }

  std::vector<IntSortEntry> entries(n);
  for (size_t i = 0; i < n; ++i) {
    const int64_t f = idx_vec[i];
    entries[i] = IntSortEntry{owners[static_cast<size_t>(f)], neighbours[static_cast<size_t>(f)], f};
  }
  std::sort(entries.begin(), entries.end(), [](const IntSortEntry& a, const IntSortEntry& b) noexcept {
    if (a.owner != b.owner) return a.owner < b.owner;
    if (a.neighbour != b.neighbour) return a.neighbour < b.neighbour;
    return a.face < b.face;
  });
  for (size_t i = 0; i < n; ++i) idx_vec[i] = entries[i].face;
}

struct DirEdge {
  int64_t u;
  int64_t v;
};

}  // namespace

std::vector<int64_t> computeFastRCM(
    int64_t n_cells,
    const std::vector<int64_t>& internal_face_indices,
    const std::vector<int64_t>& face_owners,
    const std::vector<int64_t>& face_neighbours
) {
  std::vector<int64_t> perm(static_cast<size_t>(n_cells));
  for (int64_t i = 0; i < n_cells; ++i) perm[static_cast<size_t>(i)] = i;
  if (n_cells <= 1 || internal_face_indices.empty()) return perm;

  std::vector<int64_t> deg(static_cast<size_t>(n_cells), 0);
  for (int64_t f : internal_face_indices) {
    const int64_t o = face_owners[static_cast<size_t>(f)];
    const int64_t nb = face_neighbours[static_cast<size_t>(f)];
    if (o >= 0 && nb >= 0 && o != nb) {
      ++deg[static_cast<size_t>(o)];
      ++deg[static_cast<size_t>(nb)];
    }
  }

  std::vector<int64_t> offsets(static_cast<size_t>(n_cells) + 1, 0);
  for (int64_t c = 0; c < n_cells; ++c) {
    offsets[static_cast<size_t>(c + 1)] = offsets[static_cast<size_t>(c)] + deg[static_cast<size_t>(c)];
  }
  std::vector<int64_t> adj(static_cast<size_t>(offsets[static_cast<size_t>(n_cells)]));
  std::vector<int64_t> cursor(offsets.begin(), offsets.begin() + static_cast<size_t>(n_cells));
  for (int64_t f : internal_face_indices) {
    const int64_t o = face_owners[static_cast<size_t>(f)];
    const int64_t nb = face_neighbours[static_cast<size_t>(f)];
    if (o >= 0 && nb >= 0 && o != nb) {
      adj[static_cast<size_t>(cursor[static_cast<size_t>(o)]++)] = nb;
      adj[static_cast<size_t>(cursor[static_cast<size_t>(nb)]++)] = o;
    }
  }
  std::vector<int64_t>().swap(cursor);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n_cells >= 8192)
#endif
  for (int64_t c = 0; c < n_cells; ++c) {
    auto beg = adj.begin() + offsets[static_cast<size_t>(c)];
    auto end = adj.begin() + offsets[static_cast<size_t>(c + 1)];
    std::sort(beg, end);
    auto u_end = std::unique(beg, end);
    deg[static_cast<size_t>(c)] = static_cast<int64_t>(u_end - beg);
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n_cells >= 8192)
#endif
  for (int64_t c = 0; c < n_cells; ++c) {
    auto beg = adj.begin() + offsets[static_cast<size_t>(c)];
    auto end = beg + deg[static_cast<size_t>(c)];
    std::sort(beg, end, [&](int64_t a, int64_t b) noexcept {
      if (deg[static_cast<size_t>(a)] != deg[static_cast<size_t>(b)]) {
        return deg[static_cast<size_t>(a)] < deg[static_cast<size_t>(b)];
      }
      return a < b;
    });
  }

  // Use cm_order directly as the BFS queue (zero std::deque heap allocations)
  std::vector<uint8_t> visited(static_cast<size_t>(n_cells), 0);
  std::vector<int64_t> cm_order;
  cm_order.reserve(static_cast<size_t>(n_cells));
  int64_t scan_start = 0;
  size_t q_head = 0;

  while (static_cast<int64_t>(cm_order.size()) < n_cells) {
    while (scan_start < n_cells && visited[static_cast<size_t>(scan_start)]) ++scan_start;
    int64_t start_node = -1;
    int64_t min_deg = (std::numeric_limits<int64_t>::max)();
    for (int64_t c = scan_start; c < n_cells; ++c) {
      if (!visited[static_cast<size_t>(c)] && deg[static_cast<size_t>(c)] < min_deg) {
        min_deg = deg[static_cast<size_t>(c)];
        start_node = c;
        if (min_deg == 0) break;
      }
    }
    if (start_node < 0) break;

    visited[static_cast<size_t>(start_node)] = 1;
    cm_order.push_back(start_node);
    while (q_head < cm_order.size()) {
      const int64_t u = cm_order[q_head++];
      const int64_t beg = offsets[static_cast<size_t>(u)];
      const int64_t end = beg + deg[static_cast<size_t>(u)];
      for (int64_t idx = beg; idx < end; ++idx) {
        const int64_t v = adj[static_cast<size_t>(idx)];
        if (!visited[static_cast<size_t>(v)]) {
          visited[static_cast<size_t>(v)] = 1;
          cm_order.push_back(v);
        }
      }
    }
  }

  for (int64_t i = 0; i < n_cells; ++i) {
    perm[static_cast<size_t>(i)] = cm_order[static_cast<size_t>(n_cells - 1 - i)];
  }
  return perm;
}

int32_t passDeduplicateAndRcm(HexcoreState& st) {
  const int64_t n_src_faces = st.faces.size();
  std::vector<int64_t> raw_int_idx;
  std::vector<int64_t> bnd_idx;
  raw_int_idx.reserve(static_cast<size_t>(n_src_faces));
  bnd_idx.reserve(static_cast<size_t>(n_src_faces) / 4 + 64);

  for (int64_t f = 0; f < n_src_faces; ++f) {
    const size_t fs = static_cast<size_t>(f);
    const int64_t old_o = st.faces.owner[fs];
    const int64_t old_nb = st.faces.neighbour[fs];
    if (old_o < 0 && old_nb < 0) continue;

    int64_t new_o = (old_o >= 0) ? st.old_to_new_cell[static_cast<size_t>(old_o)] : -1;
    int64_t new_nb = (old_nb >= 0) ? st.old_to_new_cell[static_cast<size_t>(old_nb)] : -1;

    if (new_o >= 0 && new_nb >= 0) {
      if (new_o == new_nb) {
        st.faces.owner[fs] = -1;
        st.faces.neighbour[fs] = -1;
        continue;
      }
      if (new_o > new_nb) {
        std::swap(new_o, new_nb);
        st.faces.normal_owner[fs] = -st.faces.normal_owner[fs];
        int64_t* fn = st.faces.face_nodes_mut(fs);
        std::reverse(fn, fn + st.faces.face_nv(fs));
      }
      st.faces.owner[fs] = new_o;
      st.faces.neighbour[fs] = new_nb;
      raw_int_idx.push_back(f);
    } else if (new_o >= 0 && new_nb < 0) {
      st.faces.owner[fs] = new_o;
      st.faces.neighbour[fs] = -1;
      bnd_idx.push_back(f);
    } else if (new_nb >= 0 && new_o < 0) {
      st.faces.owner[fs] = new_nb;
      st.faces.neighbour[fs] = -1;
      st.faces.normal_owner[fs] = -st.faces.normal_owner[fs];
      int64_t* fn = st.faces.face_nodes_mut(fs);
      std::reverse(fn, fn + st.faces.face_nv(fs));
      bnd_idx.push_back(f);
    } else {
      st.faces.owner[fs] = -1;
      st.faces.neighbour[fs] = -1;
    }
  }
  std::vector<int64_t>().swap(st.old_to_new_cell);

  sortInternalFacesByPair(raw_int_idx, st.final_n_cells, n_src_faces, st.faces.owner, st.faces.neighbour);
  const size_t n_raw_int = raw_int_idx.size();
  std::vector<int64_t> final_int_idx;
  final_int_idx.reserve(n_raw_int);

  // Reusable flat scratch buffers for coplanar multi-face merging (zero per-run map allocations)
  std::vector<DirEdge> edges;
  std::vector<DirEdge> perimeter;
  std::vector<int64_t> cycle;

  for (size_t idx = 0; idx < n_raw_int;) {
    const size_t first_f = static_cast<size_t>(raw_int_idx[idx]);
    const int64_t run_o = st.faces.owner[first_f];
    const int64_t run_nb = st.faces.neighbour[first_f];
    size_t run_end = idx + 1;
    while (run_end < n_raw_int) {
      const size_t rf = static_cast<size_t>(raw_int_idx[run_end]);
      if (st.faces.owner[rf] != run_o || st.faces.neighbour[rf] != run_nb) break;
      ++run_end;
    }

    if (run_end - idx == 1) {
      final_int_idx.push_back(static_cast<int64_t>(first_f));
      idx = run_end;
      continue;
    }

    bool all_coplanar = true;
    const Vec3 n0 = st.faces.normal_owner[first_f];
    const Vec3 c0 = st.faces.centre[first_f];
    const double a0 = n0.norm();
    if (a0 <= 1e-24) {
      all_coplanar = false;
    } else {
      const Vec3 u0 = n0 / a0;
      const double plane_tol = 1e-11 * std::sqrt(a0 * static_cast<double>(run_end - idx));
      for (size_t g = idx; g < run_end && all_coplanar; ++g) {
        const size_t gf = static_cast<size_t>(raw_int_idx[g]);
        const Vec3 nk = st.faces.normal_owner[gf];
        const double ak = nk.norm();
        if (ak <= 1e-24 || dot(nk / ak, u0) < 1.0 - 1e-10) {
          all_coplanar = false;
          break;
        }
        const int64_t* fn = st.faces.face_nodes(gf);
        const size_t nv = st.faces.face_nv(gf);
        for (size_t k = 0; k < nv; ++k) {
          if (std::abs(dot(st.node_coords[static_cast<size_t>(fn[k])] - c0, u0)) > plane_tol) {
            all_coplanar = false;
            break;
          }
        }
      }
    }

    bool merged_ok = false;
    if (all_coplanar) {
      Vec3 sum_normal(0, 0, 0);
      bool any_folded = false;
      edges.clear();
      for (size_t g = idx; g < run_end; ++g) {
        const size_t gf = static_cast<size_t>(raw_int_idx[g]);
        sum_normal += st.faces.normal_owner[gf];
        if ((st.faces.flags[gf] & kFlagFolded) != 0) any_folded = true;
        const int64_t* fnodes = st.faces.face_nodes(gf);
        const size_t nv = st.faces.face_nv(gf);
        for (size_t i = 0; i < nv; ++i) edges.push_back(DirEdge{fnodes[i], fnodes[(i + 1) % nv]});
      }

      // Cancel opposing directed edge pairs (u->v cancels v->u)
      auto edge_less = [](const DirEdge& a, const DirEdge& b) noexcept {
        return (a.u != b.u) ? (a.u < b.u) : (a.v < b.v);
      };
      std::sort(edges.begin(), edges.end(), edge_less);
      perimeter.clear();
      for (size_t i = 0; i < edges.size();) {
        size_t j = i + 1;
        while (j < edges.size() && edges[j].u == edges[i].u && edges[j].v == edges[i].v) ++j;
        const int64_t cnt = static_cast<int64_t>(j - i);
        const DirEdge rev{edges[i].v, edges[i].u};
        const auto rbeg = std::lower_bound(edges.begin(), edges.end(), rev, edge_less);
        auto rend = rbeg;
        while (rend != edges.end() && rend->u == rev.u && rend->v == rev.v) ++rend;
        const int64_t rev_cnt = static_cast<int64_t>(rend - rbeg);
        for (int64_t k = 0; k < cnt - rev_cnt; ++k) perimeter.push_back(edges[i]);
        i = j;
      }

      // Strict single-cycle perimeter validation (AUD-028) using flat sorted vectors
      bool valid_cycle = (perimeter.size() >= 3);
      if (valid_cycle) {
        for (size_t i = 1; i < perimeter.size(); ++i) {
          if (perimeter[i].u == perimeter[i - 1].u) { valid_cycle = false; break; }
        }
      }
      cycle.clear();
      if (valid_cycle) {
        const size_t np = perimeter.size();
        const int64_t start = perimeter[0].u;
        int64_t curr = start;
        cycle.reserve(np);
        for (size_t step = 0; step < np; ++step) {
          const auto it = std::lower_bound(perimeter.begin(), perimeter.end(), DirEdge{curr, (std::numeric_limits<int64_t>::min)()}, edge_less);
          if (it == perimeter.end() || it->u != curr) { valid_cycle = false; break; }
          cycle.push_back(curr);
          curr = it->v;
        }
        if (valid_cycle && (cycle.size() != np || curr != start)) valid_cycle = false;
        if (valid_cycle) {
          // Ensure every vertex appears exactly once (no figure-8 / duplicate vertices)
          edges.clear();
          for (size_t i = 0; i < np; ++i) edges.push_back(DirEdge{cycle[i], 0});
          std::sort(edges.begin(), edges.end(), edge_less);
          for (size_t i = 1; i < np; ++i) {
            if (edges[i].u == edges[i - 1].u) { valid_cycle = false; break; }
          }
        }
      }

      if (valid_cycle) {
        auto [merged_normal, merged_centre] = computePolygonNormalAndCentroid(cycle.data(), cycle.size(), st.node_coords);
        if (dot(merged_normal, sum_normal) < 0.0) {
          std::reverse(cycle.begin(), cycle.end());
          std::tie(merged_normal, merged_centre) = computePolygonNormalAndCentroid(cycle.data(), cycle.size(), st.node_coords);
        }
        const bool merged_folded = any_folded || isFaceFolded(cycle.data(), cycle.size(), st.node_coords, merged_normal);
        if (!merged_folded && merged_normal.norm() > 1e-24) {
          const int64_t new_f = st.faces.append_face(
              cycle.data(), cycle.size(), run_o, run_nb, PatchId::INTERNAL, 0, merged_normal, merged_centre);
          final_int_idx.push_back(new_f);
          merged_ok = true;
        }
      }
    }

    if (!merged_ok) {
      for (size_t g = idx; g < run_end; ++g) final_int_idx.push_back(raw_int_idx[g]);
    }
    idx = run_end;
  }
  std::vector<DirEdge>().swap(edges);
  std::vector<DirEdge>().swap(perimeter);
  std::vector<int64_t>().swap(cycle);
  std::vector<int64_t>().swap(raw_int_idx);

  if (st.options.enable_rcm && st.final_n_cells > 1) {
    std::vector<int64_t> perm = computeFastRCM(st.final_n_cells, final_int_idx, st.faces.owner, st.faces.neighbour);
    std::vector<int64_t> inv_perm(static_cast<size_t>(st.final_n_cells));
    std::vector<int64_t> rcm_to_old_active(static_cast<size_t>(st.final_n_cells));
    for (int64_t new_c = 0; new_c < st.final_n_cells; ++new_c) {
      const int64_t old_final_c = perm[static_cast<size_t>(new_c)];
      inv_perm[static_cast<size_t>(old_final_c)] = new_c;
      rcm_to_old_active[static_cast<size_t>(new_c)] = st.new_to_old_active[static_cast<size_t>(old_final_c)];
    }
    std::vector<int64_t>().swap(perm);
    st.new_to_old_active.swap(rcm_to_old_active);

    const int64_t n_fint = static_cast<int64_t>(final_int_idx.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n_fint >= 16384)
#endif
    for (int64_t i = 0; i < n_fint; ++i) {
      const size_t fs = static_cast<size_t>(final_int_idx[static_cast<size_t>(i)]);
      int64_t o = inv_perm[static_cast<size_t>(st.faces.owner[fs])];
      int64_t nb = inv_perm[static_cast<size_t>(st.faces.neighbour[fs])];
      if (o > nb) {
        std::swap(o, nb);
        st.faces.normal_owner[fs] = -st.faces.normal_owner[fs];
        int64_t* fn = st.faces.face_nodes_mut(fs);
        std::reverse(fn, fn + st.faces.face_nv(fs));
      }
      st.faces.owner[fs] = o;
      st.faces.neighbour[fs] = nb;
    }

    sortInternalFacesByPair(final_int_idx, st.final_n_cells, st.faces.size(), st.faces.owner, st.faces.neighbour);

    const int64_t n_bnd = static_cast<int64_t>(bnd_idx.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n_bnd >= 16384)
#endif
    for (int64_t i = 0; i < n_bnd; ++i) {
      const size_t fs = static_cast<size_t>(bnd_idx[static_cast<size_t>(i)]);
      st.faces.owner[fs] = inv_perm[static_cast<size_t>(st.faces.owner[fs])];
    }
  }

  // O(N) stable 7-bucket counting sort matching alphabetical patchIdToName() order
  std::array<size_t, 7> bkt_counts{};
  for (int64_t f : bnd_idx) {
    const size_t fs = static_cast<size_t>(f);
    if (st.faces.patch_id[fs] == PatchId::INTERNAL) st.faces.patch_id[fs] = PatchId::WALL;
    ++bkt_counts[static_cast<size_t>(patchAlphaRank(st.faces.patch_id[fs]))];
  }
  std::array<size_t, 7> bkt_cursor{};
  for (size_t r = 1; r < 7; ++r) bkt_cursor[r] = bkt_cursor[r - 1] + bkt_counts[r - 1];
  std::vector<int64_t> bnd_sorted(bnd_idx.size());
  for (int64_t f : bnd_idx) {
    const int r = patchAlphaRank(st.faces.patch_id[static_cast<size_t>(f)]);
    bnd_sorted[bkt_cursor[static_cast<size_t>(r)]++] = f;
  }
  bnd_idx.swap(bnd_sorted);
  std::vector<int64_t>().swap(bnd_sorted);

  // Release flags before allocating final_faces (assemble.cpp never reads flags)
  std::vector<uint8_t>().swap(st.faces.flags);

  const size_t n_int = final_int_idx.size();
  const size_t n_bnd = bnd_idx.size();
  const size_t n_final_total = n_int + n_bnd;

  // Copy final_faces ONE field at a time, immediately swap-clearing each source array to cut peak RAM spike
  FaceStore final_faces;
  final_faces.flags.clear();
  auto copy_field = [&](auto& dst_vec, auto& src_vec) {
    dst_vec.resize(n_final_total);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n_final_total >= 16384)
#endif
    for (int64_t i = 0; i < static_cast<int64_t>(n_final_total); ++i) {
      const size_t dst = static_cast<size_t>(i);
      const size_t fs = static_cast<size_t>((dst < n_int) ? final_int_idx[dst] : bnd_idx[dst - n_int]);
      dst_vec[dst] = src_vec[fs];
    }
    std::remove_reference_t<decltype(src_vec)>().swap(src_vec);
  };
  copy_field(final_faces.owner, st.faces.owner);
  copy_field(final_faces.neighbour, st.faces.neighbour);
  copy_field(final_faces.normal_owner, st.faces.normal_owner);
  copy_field(final_faces.centre, st.faces.centre);
  copy_field(final_faces.patch_id, st.faces.patch_id);

  final_faces.node_offsets.resize(n_final_total + 1, 0);
  for (size_t i = 0; i < n_int; ++i) {
    final_faces.node_offsets[i + 1] = final_faces.node_offsets[i] + static_cast<int64_t>(st.faces.face_nv(static_cast<size_t>(final_int_idx[i])));
  }
  for (size_t i = 0; i < n_bnd; ++i) {
    final_faces.node_offsets[n_int + i + 1] = final_faces.node_offsets[n_int + i] + static_cast<int64_t>(st.faces.face_nv(static_cast<size_t>(bnd_idx[i])));
  }
  final_faces.node_ids.resize(static_cast<size_t>(final_faces.node_offsets[n_final_total]));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n_final_total >= 16384)
#endif
  for (int64_t i = 0; i < static_cast<int64_t>(n_final_total); ++i) {
    const size_t dst = static_cast<size_t>(i);
    const size_t fs = static_cast<size_t>((dst < n_int) ? final_int_idx[dst] : bnd_idx[dst - n_int]);
    const int64_t* src_nodes = st.faces.face_nodes(fs);
    const size_t nv = st.faces.face_nv(fs);
    int64_t* dst_nodes = final_faces.node_ids.data() + final_faces.node_offsets[dst];
    for (size_t k = 0; k < nv; ++k) dst_nodes[k] = src_nodes[k];
  }

  st.n_internal = static_cast<int64_t>(n_int);
  st.total_faces = static_cast<int64_t>(n_final_total);

  std::vector<int64_t>().swap(final_int_idx);
  std::vector<int64_t>().swap(bnd_idx);
  st.faces.clear_and_shrink();
  st.faces = std::move(final_faces);
  return 0;
}

}  // namespace cfd::hexcore
