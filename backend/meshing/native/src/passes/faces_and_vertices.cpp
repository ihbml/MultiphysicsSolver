#include "hexcore_state.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace cfd::hexcore {

namespace {

struct KeyCoord {
  QuantizedKey key;
  Vec3 pt;
};

struct CompactFaceRef {
  int32_t cell_c;
  int32_t other_c;
  uint8_t dir_sq_fl;  // dir[0..2] | sq[3..5] (0..3 subquad, 4=full) | flipped[6] | farfield[7]
  uint8_t patch_cut;  // patch_id[0..3] | cut_face[4]
};
static_assert(sizeof(CompactFaceRef) == 12, "CompactFaceRef must stay compact (12 bytes)");

// Canonical face-corner indices into HexcoreState::hex_corners[c] matching dir 0..5 winding
constexpr uint8_t kHexFaceCorners[6][4] = {
    {0, 4, 7, 3},  // dir 0: -x
    {1, 2, 6, 5},  // dir 1: +x
    {0, 1, 5, 4},  // dir 2: -y
    {3, 7, 6, 2},  // dir 3: +y
    {0, 3, 2, 1},  // dir 4: -z
    {4, 5, 6, 7},  // dir 5: +z
};

inline bool keyCoordLess(const KeyCoord& a, const KeyCoord& b) noexcept {
  if (a.key < b.key) return true;
  if (b.key < a.key) return false;
  if (a.pt.x != b.pt.x) return a.pt.x < b.pt.x;
  if (a.pt.y != b.pt.y) return a.pt.y < b.pt.y;
  return a.pt.z < b.pt.z;
}

inline void compactKeyCoords(std::vector<KeyCoord>& v) {
  if (v.empty()) return;
  std::sort(v.begin(), v.end(), keyCoordLess);
  auto it = std::unique(v.begin(), v.end(), [](const KeyCoord& a, const KeyCoord& b) noexcept {
    return a.key == b.key;
  });
  v.erase(it, v.end());
}

inline uint64_t hashQuantizedKey(const QuantizedKey& k) noexcept {
  uint64_t h = static_cast<uint64_t>(k.x) * 0x9e3779b97f4a7c15ULL;
  h ^= static_cast<uint64_t>(k.y) * 0xbf58476d1ce4e5b9ULL + (h >> 27) + (h << 31);
  h ^= static_cast<uint64_t>(k.z) * 0x94d049bb133111ebULL + (h >> 30) + (h << 29);
  h ^= h >> 30;
  h *= 0xbf58476d1ce4e5b9ULL;
  h ^= h >> 27;
  h *= 0x94d049bb133111ebULL;
  h ^= h >> 31;
  return h;
}

struct KeyHashIndex {
  const std::vector<QuantizedKey>* keys = nullptr;
  std::vector<uint32_t> slots;
  size_t mask = 0;

  void build(const std::vector<QuantizedKey>& unique_keys) {
    keys = &unique_keys;
    const size_t n = unique_keys.size();
    if (n == 0 || n >= static_cast<size_t>(std::numeric_limits<uint32_t>::max() / 2)) {
      slots.clear();
      mask = 0;
      return;
    }
    size_t cap = 16;
    while (cap < n * 2) cap <<= 1;
    slots.assign(cap, std::numeric_limits<uint32_t>::max());
    mask = cap - 1;
    for (size_t i = 0; i < n; ++i) {
      size_t idx = static_cast<size_t>(hashQuantizedKey(unique_keys[i])) & mask;
      while (slots[idx] != std::numeric_limits<uint32_t>::max()) idx = (idx + 1) & mask;
      slots[idx] = static_cast<uint32_t>(i);
    }
  }

  inline int64_t find(const Vec3& pt, double quant_tol) const noexcept {
    const QuantizedKey k = quantize(pt, quant_tol);
    if (!slots.empty()) {
      size_t idx = static_cast<size_t>(hashQuantizedKey(k)) & mask;
      while (true) {
        const uint32_t v = slots[idx];
        if (v == std::numeric_limits<uint32_t>::max()) return -1;
        if ((*keys)[v] == k) return static_cast<int64_t>(v);
        idx = (idx + 1) & mask;
      }
    }
    auto it = std::lower_bound(keys->begin(), keys->end(), k);
    return (it != keys->end() && *it == k) ? static_cast<int64_t>(it - keys->begin()) : -1;
  }
};

inline CompactFaceRef packFaceRef(
    int64_t cell_c, int64_t other_c, uint8_t dir, uint8_t sq,
    bool flipped, PatchId pid, bool is_ff, bool is_cut
) noexcept {
  return CompactFaceRef{
      static_cast<int32_t>(cell_c),
      static_cast<int32_t>(other_c),
      static_cast<uint8_t>((dir & 7u) | ((sq & 7u) << 3) | (flipped ? 64u : 0u) | (is_ff ? 128u : 0u)),
      static_cast<uint8_t>((static_cast<uint8_t>(pid) & 0x0Fu) | (is_cut ? 0x10u : 0u)),
  };
}

}  // namespace

int32_t passExtractFacesAndVertices(HexcoreState& st) {
  const int64_t n_active_cells = st.n_active_cells;
  if (n_active_cells > static_cast<int64_t>(std::numeric_limits<int32_t>::max())) {
    return -12;
  }
  st.cell_types.assign(static_cast<size_t>(n_active_cells), CellType::HEXAHEDRON);

  const size_t nt = static_cast<size_t>(std::max(1, st.max_threads));
  std::vector<std::vector<CompactFaceRef>> thread_faces(nt);
  std::vector<std::vector<KeyCoord>> thread_verts(nt);
  std::atomic<bool> omp_failed{false};

#ifdef _OPENMP
#pragma omp parallel num_threads(static_cast<int>(nt))
  {
    try {
      const int tid = omp_get_thread_num();
      const int n_threads = omp_get_num_threads();
      const int64_t chunk = (n_active_cells + n_threads - 1) / n_threads;
      const int64_t c_beg = tid * chunk;
      const int64_t c_end = std::min(n_active_cells, c_beg + chunk);
      auto& local_faces = thread_faces[static_cast<size_t>(tid)];
      auto& local_verts = thread_verts[static_cast<size_t>(tid)];
      if (c_end > c_beg) {
        const size_t span = static_cast<size_t>(c_end - c_beg);
        local_faces.reserve(span * 4);
        local_verts.reserve(std::min<size_t>(span * 8, 32768));
      }
#else
  {
    const int64_t c_beg = 0;
    const int64_t c_end = n_active_cells;
    auto& local_faces = thread_faces[0];
    auto& local_verts = thread_verts[0];
    local_faces.reserve(static_cast<size_t>(n_active_cells) * 4);
    local_verts.reserve(std::min<size_t>(static_cast<size_t>(n_active_cells) * 8, 32768));
#endif
      auto push_pt = [&](const Vec3& p) {
        local_verts.push_back(KeyCoord{quantize(p, st.quant_tol), p});
      };
      size_t next_compact_threshold = 32768;

      for (int64_t c = c_beg; c < c_end; ++c) {
        const int64_t node_idx = st.active_leaves[static_cast<size_t>(c)];
        const OctreeNode& cell_a = st.nodes[static_cast<size_t>(node_idx)];
        const Vec3& mn = cell_a.bmin;
        const Vec3& mx = cell_a.bmax;
        const Vec3 corners[8] = {
            Vec3(mn.x, mn.y, mn.z), Vec3(mx.x, mn.y, mn.z),
            Vec3(mx.x, mx.y, mn.z), Vec3(mn.x, mx.y, mn.z),
            Vec3(mn.x, mn.y, mx.z), Vec3(mx.x, mn.y, mx.z),
            Vec3(mx.x, mx.y, mx.z), Vec3(mn.x, mx.y, mx.z),
        };
        for (int k = 0; k < 8; ++k) push_pt(corners[k]);

        for (int dir = 0; dir < 6; ++dir) {
          Vec3 n_dir;
          double plane_val = 0.0;
          bool is_farfield = false;
          PatchId farfield_patch = PatchId::WALL;
          if (dir == 0) {
            n_dir = Vec3(-1, 0, 0); plane_val = mn.x;
            if (st.options.domain_mode == 0 && std::abs(plane_val - st.dom_min.x) < st.dom_tol) { is_farfield = true; farfield_patch = PatchId::INLET; }
          } else if (dir == 1) {
            n_dir = Vec3(1, 0, 0); plane_val = mx.x;
            if (st.options.domain_mode == 0 && std::abs(plane_val - st.dom_max.x) < st.dom_tol) { is_farfield = true; farfield_patch = PatchId::OUTLET; }
          } else if (dir == 2) {
            n_dir = Vec3(0, -1, 0); plane_val = mn.y;
            if (st.options.domain_mode == 0 && std::abs(plane_val - st.dom_min.y) < st.dom_tol) { is_farfield = true; farfield_patch = PatchId::SIDES; }
          } else if (dir == 3) {
            n_dir = Vec3(0, 1, 0); plane_val = mx.y;
            if (st.options.domain_mode == 0 && std::abs(plane_val - st.dom_max.y) < st.dom_tol) { is_farfield = true; farfield_patch = PatchId::SIDES; }
          } else if (dir == 4) {
            n_dir = Vec3(0, 0, -1); plane_val = mn.z;
            if (st.options.domain_mode == 0 && std::abs(plane_val - st.dom_min.z) < st.dom_tol) { is_farfield = true; farfield_patch = PatchId::BOTTOM; }
          } else {
            n_dir = Vec3(0, 0, 1); plane_val = mx.z;
            if (st.options.domain_mode == 0 && std::abs(plane_val - st.dom_max.z) < st.dom_tol) { is_farfield = true; farfield_patch = PatchId::TOP; }
          }

          const Vec3& q0 = corners[kHexFaceCorners[dir][0]];
          const Vec3& q1 = corners[kHexFaceCorners[dir][1]];
          const Vec3& q2 = corners[kHexFaceCorners[dir][2]];
          const Vec3& q3 = corners[kHexFaceCorners[dir][3]];
          const Vec3 fc = (q0 + q1 + q2 + q3) * 0.25;
          const int64_t nb_leaf = st.findLeafAtPoint(fc + n_dir * st.eps_probe);

          if (nb_leaf < 0) {
            const PatchId patch = is_farfield ? farfield_patch : PatchId::WALL;
            local_faces.push_back(packFaceRef(c, -1, static_cast<uint8_t>(dir), 4, false, patch, is_farfield, !is_farfield));
          } else if (st.nodes[static_cast<size_t>(nb_leaf)].level > cell_a.level) {
            st.cell_types[static_cast<size_t>(c)] = CellType::POLYHEDRON;
            const Vec3 m01 = (q0 + q1) * 0.5;
            const Vec3 m12 = (q1 + q2) * 0.5;
            const Vec3 m23 = (q2 + q3) * 0.5;
            const Vec3 m30 = (q3 + q0) * 0.5;
            // Only the 5 new transition vertices need pushing; q0..q3 were pushed as cell corners
            push_pt(m01); push_pt(m12); push_pt(m23); push_pt(m30); push_pt(fc);

            const std::array<Vec3, 4> sub_c = {{
                (q0 + m01 + fc + m30) * 0.25,
                (m01 + q1 + m12 + fc) * 0.25,
                (fc + m12 + q2 + m23) * 0.25,
                (m30 + fc + m23 + q3) * 0.25,
            }};
            for (int sq = 0; sq < 4; ++sq) {
              const int64_t fine_leaf = st.findLeafAtPoint(sub_c[static_cast<size_t>(sq)] + n_dir * st.eps_probe);
              if (fine_leaf >= 0 && st.nodes[static_cast<size_t>(fine_leaf)].is_active) {
                const int64_t fine_c = st.nodes[static_cast<size_t>(fine_leaf)].cell_index;
                const bool flipped = (fine_c < c);
                local_faces.push_back(packFaceRef(c, fine_c, static_cast<uint8_t>(dir), static_cast<uint8_t>(sq), flipped, PatchId::INTERNAL, false, false));
              } else {
                const PatchId patch = is_farfield ? farfield_patch : PatchId::WALL;
                local_faces.push_back(packFaceRef(c, -1, static_cast<uint8_t>(dir), static_cast<uint8_t>(sq), false, patch, is_farfield, !is_farfield));
              }
            }
          } else if (!st.nodes[static_cast<size_t>(nb_leaf)].is_active) {
            const PatchId patch = is_farfield ? farfield_patch : PatchId::WALL;
            local_faces.push_back(packFaceRef(c, -1, static_cast<uint8_t>(dir), 4, false, patch, is_farfield, !is_farfield));
          } else if (st.nodes[static_cast<size_t>(nb_leaf)].level == cell_a.level) {
            const int64_t nb_c = st.nodes[static_cast<size_t>(nb_leaf)].cell_index;
            if (c < nb_c) {
              local_faces.push_back(packFaceRef(c, nb_c, static_cast<uint8_t>(dir), 4, false, PatchId::INTERNAL, false, false));
            }
          }
        }

        if (local_verts.size() >= next_compact_threshold) {
          compactKeyCoords(local_verts);
          next_compact_threshold = std::max<size_t>(32768, local_verts.size() * 2);
        }
      }
      compactKeyCoords(local_verts);
#ifdef _OPENMP
    } catch (...) {
      omp_failed.store(true, std::memory_order_relaxed);
    }
#endif
  }
  if (omp_failed.load(std::memory_order_relaxed)) {
    return -12;
  }

  // Pairwise parallel merge+dedup of already-sorted per-thread vertex arrays (O(N), releases odd buffers each round)
  std::vector<std::vector<KeyCoord>> active_tv;
  active_tv.reserve(thread_verts.size());
  for (auto& tv : thread_verts) {
    if (!tv.empty()) active_tv.push_back(std::move(tv));
  }
  std::vector<std::vector<KeyCoord>>().swap(thread_verts);

  auto merge_unique_pair = [](const std::vector<KeyCoord>& a, const std::vector<KeyCoord>& b) {
    std::vector<KeyCoord> out;
    out.reserve(a.size() + b.size());
    size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
      const KeyCoord& cand = keyCoordLess(a[i], b[j]) ? a[i++] : b[j++];
      if (out.empty() || !(out.back().key == cand.key)) out.push_back(cand);
    }
    while (i < a.size()) {
      const KeyCoord& cand = a[i++];
      if (out.empty() || !(out.back().key == cand.key)) out.push_back(cand);
    }
    while (j < b.size()) {
      const KeyCoord& cand = b[j++];
      if (out.empty() || !(out.back().key == cand.key)) out.push_back(cand);
    }
    return out;
  };

  while (active_tv.size() > 1) {
    const size_t n_pairs = active_tv.size() / 2;
    std::vector<std::vector<KeyCoord>> next_tv(n_pairs + (active_tv.size() & 1));
    std::atomic<bool> merge_failed{false};
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n_pairs >= 2)
#endif
    for (int64_t p = 0; p < static_cast<int64_t>(n_pairs); ++p) {
      if (merge_failed.load(std::memory_order_relaxed)) continue;
      try {
        const size_t sp = static_cast<size_t>(p);
        next_tv[sp] = merge_unique_pair(active_tv[2 * sp], active_tv[2 * sp + 1]);
        std::vector<KeyCoord>().swap(active_tv[2 * sp]);
        std::vector<KeyCoord>().swap(active_tv[2 * sp + 1]);
      } catch (...) {
        merge_failed.store(true, std::memory_order_relaxed);
      }
    }
    if (merge_failed.load(std::memory_order_relaxed)) return -12;
    if (active_tv.size() & 1) next_tv[n_pairs] = std::move(active_tv.back());
    active_tv.swap(next_tv);
  }
  std::vector<KeyCoord> all_verts;
  if (!active_tv.empty()) all_verts = std::move(active_tv[0]);
  std::vector<std::vector<KeyCoord>>().swap(active_tv);
  const size_t n_verts = all_verts.size();
  std::vector<QuantizedKey> unique_keys(n_verts);
  st.node_coords.resize(n_verts);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int64_t i = 0; i < static_cast<int64_t>(n_verts); ++i) {
    unique_keys[static_cast<size_t>(i)] = all_verts[static_cast<size_t>(i)].key;
    st.node_coords[static_cast<size_t>(i)] = all_verts[static_cast<size_t>(i)].pt;
  }
  std::vector<KeyCoord>().swap(all_verts);

  KeyHashIndex key_index;
  key_index.build(unique_keys);

  st.hex_corners.resize(static_cast<size_t>(n_active_cells));
  st.cell_v_bg.resize(static_cast<size_t>(n_active_cells));
  st.cell_h_min.resize(static_cast<size_t>(n_active_cells));
  st.cell_region.resize(static_cast<size_t>(n_active_cells));
  st.cell_approx_center.resize(static_cast<size_t>(n_active_cells));

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int64_t c = 0; c < n_active_cells; ++c) {
    const OctreeNode& onode = st.nodes[static_cast<size_t>(st.active_leaves[static_cast<size_t>(c)])];
    const Vec3& mn = onode.bmin;
    const Vec3& mx = onode.bmax;
    const Vec3 sz = onode.size();
    st.cell_v_bg[static_cast<size_t>(c)] = onode.v_bg();
    st.cell_h_min[static_cast<size_t>(c)] = std::min({sz.x, sz.y, sz.z});
    st.cell_region[static_cast<size_t>(c)] = onode.region;
    st.cell_approx_center[static_cast<size_t>(c)] = onode.center();
    st.hex_corners[static_cast<size_t>(c)] = {
        key_index.find(Vec3(mn.x, mn.y, mn.z), st.quant_tol),
        key_index.find(Vec3(mx.x, mn.y, mn.z), st.quant_tol),
        key_index.find(Vec3(mx.x, mx.y, mn.z), st.quant_tol),
        key_index.find(Vec3(mn.x, mx.y, mn.z), st.quant_tol),
        key_index.find(Vec3(mn.x, mn.y, mx.z), st.quant_tol),
        key_index.find(Vec3(mx.x, mn.y, mx.z), st.quant_tol),
        key_index.find(Vec3(mx.x, mx.y, mx.z), st.quant_tol),
        key_index.find(Vec3(mn.x, mx.y, mx.z), st.quant_tol),
    };
  }

  // Release octree nodes and leaf indices BEFORE allocating FaceStore
  st.nodes.clear();
  std::vector<int64_t>().swap(st.all_leaves);
  std::vector<int64_t>().swap(st.active_leaves);

  std::vector<size_t> face_offsets(thread_faces.size() + 1, 0);
  for (size_t t = 0; t < thread_faces.size(); ++t) {
    face_offsets[t + 1] = face_offsets[t] + thread_faces[t].size();
  }
  const size_t total_raw_faces = face_offsets.back();

  st.faces.clear_and_shrink();
  st.faces.node_offsets.resize(total_raw_faces + 1);
  st.faces.node_ids.resize(total_raw_faces * 4);
  st.faces.owner.resize(total_raw_faces);
  st.faces.neighbour.resize(total_raw_faces);
  st.faces.normal_owner.resize(total_raw_faces, Vec3(0, 0, 0));
  st.faces.centre.resize(total_raw_faces, Vec3(0, 0, 0));
  st.faces.patch_id.resize(total_raw_faces);
  st.faces.flags.resize(total_raw_faces);

  for (size_t t = 0; t < thread_faces.size(); ++t) {
    const auto& tf = thread_faces[t];
    const size_t base_f = face_offsets[t];
    const int64_t tf_sz = static_cast<int64_t>(tf.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int64_t q = 0; q < tf_sz; ++q) {
      const CompactFaceRef& rf = tf[static_cast<size_t>(q)];
      const size_t f = base_f + static_cast<size_t>(q);
      const uint8_t dir = rf.dir_sq_fl & 7u;
      const uint8_t sq = (rf.dir_sq_fl >> 3) & 7u;
      const bool flipped = (rf.dir_sq_fl & 64u) != 0;
      const auto& hc = st.hex_corners[static_cast<size_t>(rf.cell_c)];
      const int64_t v0 = hc[kHexFaceCorners[dir][0]];
      const int64_t v1 = hc[kHexFaceCorners[dir][1]];
      const int64_t v2 = hc[kHexFaceCorners[dir][2]];
      const int64_t v3 = hc[kHexFaceCorners[dir][3]];

      int64_t n0, n1, n2, n3;
      if (sq == 4) {
        n0 = v0; n1 = v1; n2 = v2; n3 = v3;
      } else {
        const Vec3& q0 = st.node_coords[static_cast<size_t>(v0)];
        const Vec3& q1 = st.node_coords[static_cast<size_t>(v1)];
        const Vec3& q2 = st.node_coords[static_cast<size_t>(v2)];
        const Vec3& q3 = st.node_coords[static_cast<size_t>(v3)];
        const int64_t mc = key_index.find((q0 + q1 + q2 + q3) * 0.25, st.quant_tol);
        if (sq == 0) {
          n0 = v0;
          n1 = key_index.find((q0 + q1) * 0.5, st.quant_tol);
          n2 = mc;
          n3 = key_index.find((q3 + q0) * 0.5, st.quant_tol);
        } else if (sq == 1) {
          n0 = key_index.find((q0 + q1) * 0.5, st.quant_tol);
          n1 = v1;
          n2 = key_index.find((q1 + q2) * 0.5, st.quant_tol);
          n3 = mc;
        } else if (sq == 2) {
          n0 = mc;
          n1 = key_index.find((q1 + q2) * 0.5, st.quant_tol);
          n2 = v2;
          n3 = key_index.find((q2 + q3) * 0.5, st.quant_tol);
        } else {
          n0 = key_index.find((q3 + q0) * 0.5, st.quant_tol);
          n1 = mc;
          n2 = key_index.find((q2 + q3) * 0.5, st.quant_tol);
          n3 = v3;
        }
      }
      st.faces.node_offsets[f] = static_cast<int64_t>(f * 4);
      if (flipped) {
        st.faces.node_ids[f * 4 + 0] = n0;
        st.faces.node_ids[f * 4 + 1] = n3;
        st.faces.node_ids[f * 4 + 2] = n2;
        st.faces.node_ids[f * 4 + 3] = n1;
        st.faces.owner[f] = rf.other_c;
        st.faces.neighbour[f] = rf.cell_c;
      } else {
        st.faces.node_ids[f * 4 + 0] = n0;
        st.faces.node_ids[f * 4 + 1] = n1;
        st.faces.node_ids[f * 4 + 2] = n2;
        st.faces.node_ids[f * 4 + 3] = n3;
        st.faces.owner[f] = rf.cell_c;
        st.faces.neighbour[f] = rf.other_c;
      }
      st.faces.patch_id[f] = static_cast<PatchId>(rf.patch_cut & 0x0Fu);
      uint8_t fl = 0;
      if (rf.dir_sq_fl & 128u) fl |= kFlagFarfield;
      if (rf.patch_cut & 0x10u) fl |= kFlagCutFace;
      st.faces.flags[f] = fl;
    }
    std::vector<CompactFaceRef>().swap(thread_faces[t]);
  }
  st.faces.node_offsets[total_raw_faces] = static_cast<int64_t>(total_raw_faces * 4);
  std::vector<std::vector<CompactFaceRef>>().swap(thread_faces);

  // Parallel conformal midpoint insertion (up to 8 passes; AUD-040).
  // After pass 0, only faces that gained a midpoint can possibly gain another.
  bool converged = false;
  const int64_t nf = st.faces.size();
  std::vector<int64_t> active_faces;
  std::vector<uint8_t> face_changed(static_cast<size_t>(nf), 0);
  std::vector<int64_t> new_counts(static_cast<size_t>(nf), 0);

  for (int split_pass = 0; split_pass < 8; ++split_pass) {
    const bool full_scan = (split_pass == 0);
    const int64_t n_check = full_scan ? nf : static_cast<int64_t>(active_faces.size());
    std::atomic<bool> any_inserted{false};
    std::atomic<bool> pass_omp_failed{false};

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int64_t ci = 0; ci < n_check; ++ci) {
      if (pass_omp_failed.load(std::memory_order_relaxed)) continue;
      try {
        const int64_t f = full_scan ? ci : active_faces[static_cast<size_t>(ci)];
        const size_t nv = st.faces.face_nv(static_cast<size_t>(f));
        const int64_t* fnodes = st.faces.face_nodes(static_cast<size_t>(f));
        int64_t out_nv = static_cast<int64_t>(nv);
        bool changed = false;
        for (size_t i = 0; i < nv; ++i) {
          const int64_t u = fnodes[i];
          const int64_t w = fnodes[(i + 1) % nv];
          const Vec3 mid_pt = (st.node_coords[static_cast<size_t>(u)] + st.node_coords[static_cast<size_t>(w)]) * 0.5;
          const int64_t mid_id = key_index.find(mid_pt, st.quant_tol);
          if (mid_id >= 0 && mid_id != u && mid_id != w) {
            ++out_nv;
            changed = true;
          }
        }
        new_counts[static_cast<size_t>(f)] = out_nv;
        face_changed[static_cast<size_t>(f)] = changed ? 1 : 0;
        if (changed) any_inserted.store(true, std::memory_order_relaxed);
      } catch (...) {
        pass_omp_failed.store(true, std::memory_order_relaxed);
      }
    }
    if (pass_omp_failed.load(std::memory_order_relaxed)) return -12;
    if (!any_inserted.load(std::memory_order_relaxed)) {
      converged = true;
      break;
    }

    std::vector<int64_t> next_offsets(static_cast<size_t>(nf) + 1, 0);
    for (int64_t f = 0; f < nf; ++f) {
      next_offsets[static_cast<size_t>(f + 1)] = next_offsets[static_cast<size_t>(f)] + new_counts[static_cast<size_t>(f)];
    }
    std::vector<int64_t> next_node_ids(static_cast<size_t>(next_offsets[static_cast<size_t>(nf)]));

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int64_t f = 0; f < nf; ++f) {
      if (pass_omp_failed.load(std::memory_order_relaxed)) continue;
      try {
        const size_t nv = st.faces.face_nv(static_cast<size_t>(f));
        const int64_t* fnodes = st.faces.face_nodes(static_cast<size_t>(f));
        int64_t* dst = next_node_ids.data() + next_offsets[static_cast<size_t>(f)];
        if (!face_changed[static_cast<size_t>(f)]) {
          for (size_t i = 0; i < nv; ++i) dst[i] = fnodes[i];
        } else {
          size_t pos = 0;
          for (size_t i = 0; i < nv; ++i) {
            const int64_t u = fnodes[i];
            const int64_t w = fnodes[(i + 1) % nv];
            dst[pos++] = u;
            const Vec3 mid_pt = (st.node_coords[static_cast<size_t>(u)] + st.node_coords[static_cast<size_t>(w)]) * 0.5;
            const int64_t mid_id = key_index.find(mid_pt, st.quant_tol);
            if (mid_id >= 0 && mid_id != u && mid_id != w) dst[pos++] = mid_id;
          }
        }
      } catch (...) {
        pass_omp_failed.store(true, std::memory_order_relaxed);
      }
    }
    if (pass_omp_failed.load(std::memory_order_relaxed)) return -12;

    st.faces.node_offsets.swap(next_offsets);
    st.faces.node_ids.swap(next_node_ids);
    std::vector<int64_t> next_active;
    for (int64_t f = 0; f < nf; ++f) {
      if (face_changed[static_cast<size_t>(f)]) {
        face_changed[static_cast<size_t>(f)] = 0;
        next_active.push_back(f);
        const int64_t o = st.faces.owner[static_cast<size_t>(f)];
        const int64_t nb = st.faces.neighbour[static_cast<size_t>(f)];
        if (o >= 0) st.cell_types[static_cast<size_t>(o)] = CellType::POLYHEDRON;
        if (nb >= 0) st.cell_types[static_cast<size_t>(nb)] = CellType::POLYHEDRON;
      }
    }
    active_faces.swap(next_active);
  }
  if (!converged) return -14;

  std::vector<uint8_t>().swap(face_changed);
  std::vector<int64_t>().swap(new_counts);
  std::vector<int64_t>().swap(active_faces);
  std::vector<uint32_t>().swap(key_index.slots);
  std::vector<QuantizedKey>().swap(unique_keys);

  rebuildCellToFacesCSR(st);
  return 0;
}

}  // namespace cfd::hexcore
