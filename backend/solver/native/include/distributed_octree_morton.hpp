#pragma once

// Bit-exact 16-byte Morton leaf, splitter, ghost record, and lattice geometry
// primitives for the Distributed Multi-Node Linear Morton Octree.
// Mirrors `backend/meshing/native/include/linear_octree.hpp`.

#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace cfd_solver::mpi_hpc {

inline constexpr uint8_t kDistLeafActive = 1u << 0;
inline constexpr uint8_t kDistLeafCut    = 1u << 1;
inline constexpr uint8_t kDistMaxLevel   = 19;
inline constexpr int64_t kDistLattice    = int64_t{1} << kDistMaxLevel;  // 524288
inline constexpr uint32_t kDistMask      = static_cast<uint32_t>(kDistLattice - 1);

// Exact 16-byte mirror of `cfd::octree::Leaf` in `linear_octree.hpp`.
struct DistLeaf {
    uint64_t key;    // [63..5] 57-bit 3D Morton code (19 bits/axis), [4..0] level (0..19)
    uint32_t root;   // root cell index in SFC order
    uint16_t zone;   // zone id
    uint8_t  flags;  // Bit0 active, Bit1 cut/refined-focus
    uint8_t  owned;  // 8-bit corner ownership bitmask
};
static_assert(sizeof(DistLeaf) == 16, "DistLeaf must match cfd::octree::Leaf (16 bytes)");

struct MortonSplitter {
    uint32_t root = 0;
    uint32_t pad = 0;
    uint64_t key = 0;
};
static_assert(sizeof(MortonSplitter) == 16, "MortonSplitter must be 16-byte POD");

struct GhostLeafRecord {
    DistLeaf leaf{};
    int64_t global_cell_id = -1;
    int32_t owner_rank = -1;
    int32_t pad = 0;
};
static_assert(sizeof(GhostLeafRecord) == 32, "GhostLeafRecord must be 32-byte POD");

struct DistOctreeGrid {
    int32_t rx = 4;
    int32_t ry = 4;
    int32_t rz = 4;
    int32_t max_level = 3;
    std::array<double, 6> bbox{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    std::array<double, 3> focus_center{0.35, 0.42, 0.55};
    double focus_radius = 0.28;

    int32_t n_roots() const noexcept { return rx * ry * rz; }
    double root_dx() const noexcept { return (bbox[3] - bbox[0]) / static_cast<double>(rx); }
    double root_dy() const noexcept { return (bbox[4] - bbox[1]) / static_cast<double>(ry); }
    double root_dz() const noexcept { return (bbox[5] - bbox[2]) / static_cast<double>(rz); }
    uint32_t root_id(int32_t ix, int32_t iy, int32_t iz) const noexcept {
        return static_cast<uint32_t>((iz * ry + iy) * rx + ix);
    }
    void decode_root(uint32_t r, int32_t& ix, int32_t& iy, int32_t& iz) const noexcept {
        const int32_t ri = static_cast<int32_t>(r);
        ix = ri % rx;
        iy = (ri / rx) % ry;
        iz = ri / (rx * ry);
    }
};

inline uint64_t dist_split_by_3(uint32_t a) noexcept {
    uint64_t x = static_cast<uint64_t>(a & kDistMask);
    x = (x | (x << 32)) & 0x1f00000000ffffULL;
    x = (x | (x << 16)) & 0x1f0000ff0000ffULL;
    x = (x | (x << 8))  & 0x100f00f00f00f00fULL;
    x = (x | (x << 4))  & 0x10c30c30c30c30c3ULL;
    x = (x | (x << 2))  & 0x1249249249249249ULL;
    return x;
}

inline uint32_t dist_compact_by_3(uint64_t x) noexcept {
    x &= 0x1249249249249249ULL;
    x = (x | (x >> 2))  & 0x10c30c30c30c30c3ULL;
    x = (x | (x >> 4))  & 0x100f00f00f00f00fULL;
    x = (x | (x >> 8))  & 0x1f0000ff0000ffULL;
    x = (x | (x >> 16)) & 0x1f00000000ffffULL;
    x = (x | (x >> 32)) & 0x7FFFFULL;
    return static_cast<uint32_t>(x);
}

inline uint64_t dist_morton3_encode(uint32_t ix, uint32_t iy, uint32_t iz) noexcept {
    return dist_split_by_3(ix) | (dist_split_by_3(iy) << 1) | (dist_split_by_3(iz) << 2);
}

inline void dist_morton3_decode(uint64_t code, uint32_t& ix, uint32_t& iy, uint32_t& iz) noexcept {
    ix = dist_compact_by_3(code);
    iy = dist_compact_by_3(code >> 1);
    iz = dist_compact_by_3(code >> 2);
}

inline uint64_t dist_make_key(uint64_t morton, uint8_t level) noexcept {
    return (morton << 5) | static_cast<uint64_t>(level & 31u);
}

inline uint64_t dist_leaf_morton(uint64_t key) noexcept { return key >> 5; }
inline uint8_t dist_leaf_level(uint64_t key) noexcept { return static_cast<uint8_t>(key & 31u); }

inline bool dist_key_less(uint32_t ra, uint64_t ka, uint32_t rb, uint64_t kb) noexcept {
    return (ra != rb) ? (ra < rb) : (ka < kb);
}

inline bool dist_leaf_less(const DistLeaf& a, const DistLeaf& b) noexcept {
    return dist_key_less(a.root, a.key, b.root, b.key);
}

inline bool dist_leaf_eq(const DistLeaf& a, const DistLeaf& b) noexcept {
    return a.root == b.root && a.key == b.key;
}

inline int64_t dist_leaf_weight(const DistLeaf& lf) noexcept {
    return (lf.flags & kDistLeafCut) ? 4 : 1;
}

inline void dist_leaf_lattice_origin(
    const DistOctreeGrid& g, const DistLeaf& lf,
    int64_t& ox, int64_t& oy, int64_t& oz, int64_t& sz) noexcept {
    int32_t rx_i = 0, ry_i = 0, rz_i = 0;
    g.decode_root(lf.root, rx_i, ry_i, rz_i);
    uint32_t lx = 0, ly = 0, lz = 0;
    dist_morton3_decode(dist_leaf_morton(lf.key), lx, ly, lz);
    const uint8_t lv = dist_leaf_level(lf.key);
    sz = int64_t{1} << (kDistMaxLevel - lv);
    ox = static_cast<int64_t>(rx_i) * kDistLattice + static_cast<int64_t>(lx);
    oy = static_cast<int64_t>(ry_i) * kDistLattice + static_cast<int64_t>(ly);
    oz = static_cast<int64_t>(rz_i) * kDistLattice + static_cast<int64_t>(lz);
}

inline Vec3 dist_leaf_center(const DistOctreeGrid& g, const DistLeaf& lf) noexcept {
    int64_t ox = 0, oy = 0, oz = 0, sz = 1;
    dist_leaf_lattice_origin(g, lf, ox, oy, oz, sz);
    const double inv_lat = 1.0 / static_cast<double>(kDistLattice);
    return {
        g.bbox[0] + (static_cast<double>(ox) + 0.5 * static_cast<double>(sz)) * inv_lat * g.root_dx(),
        g.bbox[1] + (static_cast<double>(oy) + 0.5 * static_cast<double>(sz)) * inv_lat * g.root_dy(),
        g.bbox[2] + (static_cast<double>(oz) + 0.5 * static_cast<double>(sz)) * inv_lat * g.root_dz(),
    };
}

inline Vec3 dist_leaf_size(const DistOctreeGrid& g, const DistLeaf& lf) noexcept {
    const double scale = 1.0 / static_cast<double>(int64_t{1} << dist_leaf_level(lf.key));
    return {g.root_dx() * scale, g.root_dy() * scale, g.root_dz() * scale};
}

inline bool voxel_to_root_key(
    const DistOctreeGrid& g, int64_t vx, int64_t vy, int64_t vz,
    uint32_t& out_root, uint64_t& out_morton) noexcept {
    const int64_t max_vx = static_cast<int64_t>(g.rx) * kDistLattice;
    const int64_t max_vy = static_cast<int64_t>(g.ry) * kDistLattice;
    const int64_t max_vz = static_cast<int64_t>(g.rz) * kDistLattice;
    if (vx < 0 || vx >= max_vx || vy < 0 || vy >= max_vy || vz < 0 || vz >= max_vz) {
        return false;
    }
    const int32_t rix = static_cast<int32_t>(vx / kDistLattice);
    const int32_t riy = static_cast<int32_t>(vy / kDistLattice);
    const int32_t riz = static_cast<int32_t>(vz / kDistLattice);
    out_root = g.root_id(rix, riy, riz);
    const uint32_t lx = static_cast<uint32_t>(vx % kDistLattice);
    const uint32_t ly = static_cast<uint32_t>(vy % kDistLattice);
    const uint32_t lz = static_cast<uint32_t>(vz % kDistLattice);
    out_morton = dist_morton3_encode(lx, ly, lz);
    return true;
}

inline int64_t find_leaf_containing_voxel(
    const std::vector<DistLeaf>& sorted_leaves, uint32_t root, uint64_t morton) noexcept {
    if (sorted_leaves.empty()) return -1;
    const uint64_t probe_key = dist_make_key(morton, 31);
    auto it = std::upper_bound(
        sorted_leaves.begin(), sorted_leaves.end(), probe_key,
        [root](uint64_t pk, const DistLeaf& lf) noexcept {
            return dist_key_less(root, pk, lf.root, lf.key);
        });
    if (it == sorted_leaves.begin()) return -1;
    --it;
    if (it->root != root) return -1;
    const uint8_t lv = dist_leaf_level(it->key);
    const uint32_t shift = static_cast<uint32_t>(3 * (kDistMaxLevel - lv));
    const uint64_t lf_morton = dist_leaf_morton(it->key);
    if ((shift >= 64) ? true : ((morton >> shift) == (lf_morton >> shift))) {
        return static_cast<int64_t>(std::distance(sorted_leaves.begin(), it));
    }
    return -1;
}

inline int32_t owner_rank_from_splitters(
    const std::vector<MortonSplitter>& splitters, uint32_t root, uint64_t key) noexcept {
    const int32_t n_ranks = static_cast<int32_t>(splitters.size()) - 1;
    if (n_ranks <= 1) return 0;
    int32_t lo = 0, hi = n_ranks - 1;
    while (lo < hi) {
        const int32_t mid = lo + (hi - lo + 1) / 2;
        const auto& sp = splitters[static_cast<size_t>(mid)];
        if (dist_key_less(root, key, sp.root, sp.key)) {
            hi = mid - 1;
        } else {
            lo = mid;
        }
    }
    return lo;
}

inline void subdivide_leaf_children(const DistLeaf& lf, std::vector<DistLeaf>& out) {
    const uint8_t nl = static_cast<uint8_t>(dist_leaf_level(lf.key) + 1);
    uint32_t lx = 0, ly = 0, lz = 0;
    dist_morton3_decode(dist_leaf_morton(lf.key), lx, ly, lz);
    const uint32_t h = uint32_t{1} << (kDistMaxLevel - nl);
    for (uint32_t oct = 0; oct < 8; ++oct) {
        const uint32_t cx = lx + ((oct & 1u) ? h : 0u);
        const uint32_t cy = ly + ((oct & 2u) ? h : 0u);
        const uint32_t cz = lz + ((oct & 4u) ? h : 0u);
        DistLeaf ch = lf;
        ch.key = dist_make_key(dist_morton3_encode(cx, cy, cz), nl);
        out.push_back(ch);
    }
}

inline uint64_t fnv1a_morton_hash(const std::vector<DistLeaf>& sorted_leaves) noexcept {
    uint64_t h = 14695981039346656037ULL;
    for (const auto& lf : sorted_leaves) {
        const uint64_t v = (static_cast<uint64_t>(lf.root) << 32) ^ lf.key;
        h ^= v;
        h *= 1099511628211ULL;
    }
    return h;
}

}  // namespace cfd_solver::mpi_hpc
