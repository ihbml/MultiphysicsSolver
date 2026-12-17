#pragma once

// Distributed Multi-Node Linear Morton Octree (p4est-style SFC Partitioning,
// MPI_Alltoallv Leaf Migration, 1-Layer Ghost Exchange, Iterative Distributed
// 2:1 Balance, MPI_Exscan Global Cell/Face Numbering, and FvmMeshLayout Seg0-3
// Halo Interface Extraction).
//
// Works identically on BOTH `LocalRankComm` (in-process multi-rank fabric) and
// `MpiRealComm` (`#ifdef CFD_ENABLE_MPI`, real multi-process OpenMPI/MS-MPI).

#include "distributed_octree_morton.hpp"
#include "fvm_mesh_layout.hpp"
#include "mpi_comm_backend.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace cfd_solver::mpi_hpc {

// Generate initial adaptive (unbalanced) leaves for a subset of roots [r_begin, r_end).
inline std::vector<DistLeaf> generate_initial_leaves_for_roots(
    const DistOctreeGrid& g, int32_t r_begin, int32_t r_end) {
    std::vector<DistLeaf> leaves;
    for (int32_t r = r_begin; r < r_end; ++r) {
        leaves.push_back(DistLeaf{dist_make_key(0, 0), static_cast<uint32_t>(r), 0, kDistLeafActive, 0});
    }
    for (int32_t lv = 0; lv < g.max_level; ++lv) {
        std::vector<DistLeaf> next;
        next.reserve(leaves.size() * 2);
        const double band = g.focus_radius * std::pow(0.72, static_cast<double>(lv));
        for (const auto& lf : leaves) {
            const Vec3 c = dist_leaf_center(g, lf);
            const double dx = c.x - g.focus_center[0];
            const double dy = c.y - g.focus_center[1];
            const double dz = c.z - g.focus_center[2];
            const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double shell = std::abs(dist - g.focus_radius);
            if (dist_leaf_level(lf.key) == static_cast<uint8_t>(lv) &&
                (shell < band || (lv == 0 && dist < g.focus_radius * 1.4))) {
                DistLeaf marked = lf;
                if (shell < 0.5 * band) marked.flags |= kDistLeafCut;
                subdivide_leaf_children(marked, next);
            } else {
                next.push_back(lf);
            }
        }
        leaves = std::move(next);
    }
    std::sort(leaves.begin(), leaves.end(), dist_leaf_less);
    return leaves;
}

// Compute P+1 exact Morton splitters from a globally sorted leaf array (or gathered samples).
inline std::vector<MortonSplitter> compute_weighted_splitters(
    const std::vector<DistLeaf>& all_sorted, int32_t n_ranks) {
    std::vector<MortonSplitter> sp(static_cast<size_t>(n_ranks) + 1);
    sp[0] = MortonSplitter{0, 0, 0};
    sp[static_cast<size_t>(n_ranks)] = MortonSplitter{
        std::numeric_limits<uint32_t>::max(), 0, std::numeric_limits<uint64_t>::max()};
    if (n_ranks <= 1 || all_sorted.empty()) return sp;

    int64_t total_w = 0;
    for (const auto& lf : all_sorted) total_w += dist_leaf_weight(lf);
    int64_t acc = 0;
    size_t idx = 0;
    for (int32_t r = 1; r < n_ranks; ++r) {
        const int64_t target = (total_w * static_cast<int64_t>(r)) / static_cast<int64_t>(n_ranks);
        while (idx + 1 < all_sorted.size() && acc < target) {
            acc += dist_leaf_weight(all_sorted[idx]);
            ++idx;
        }
        sp[static_cast<size_t>(r)] = MortonSplitter{all_sorted[idx].root, 0, all_sorted[idx].key};
    }
    return sp;
}

// Collect 1-layer ghost leaves that rank `my_rank` must send to peer ranks based on splitters.
inline std::vector<std::vector<DistLeaf>> build_ghost_send_buckets(
    const DistOctreeGrid& g,
    int32_t my_rank,
    int32_t n_ranks,
    const std::vector<DistLeaf>& local_leaves,
    const std::vector<MortonSplitter>& splitters) {
    std::vector<std::vector<DistLeaf>> send_buckets(static_cast<size_t>(n_ranks));
    if (n_ranks <= 1) return send_buckets;

    static constexpr int64_t kDir[6][3] = {
        {-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}
    };
    const int64_t fine_step = int64_t{1} << (kDistMaxLevel - std::min<int32_t>(g.max_level, kDistMaxLevel));
    for (const auto& lf : local_leaves) {
        int64_t ox = 0, oy = 0, oz = 0, sz = 1;
        dist_leaf_lattice_origin(g, lf, ox, oy, oz, sz);
        std::array<bool, 64> sent_small{};
        std::vector<int32_t> sent_peers;
        auto mark_peer = [&](int64_t vx, int64_t vy, int64_t vz) {
            uint32_t nr = 0;
            uint64_t nm = 0;
            if (!voxel_to_root_key(g, vx, vy, vz, nr, nm)) return;
            const int32_t peer = owner_rank_from_splitters(splitters, nr, dist_make_key(nm, 31));
            if (peer == my_rank) return;
            if (peer < 64) {
                if (sent_small[static_cast<size_t>(peer)]) return;
                sent_small[static_cast<size_t>(peer)] = true;
            } else {
                if (std::find(sent_peers.begin(), sent_peers.end(), peer) != sent_peers.end()) return;
                sent_peers.push_back(peer);
            }
            send_buckets[static_cast<size_t>(peer)].push_back(lf);
        };

        for (int d = 0; d < 6; ++d) {
            // Probe both face-center and 4 face-corner voxels so any finer/coarser neighbor rank is reached.
            const int64_t base_x = (kDir[d][0] < 0) ? (ox - 1) : (kDir[d][0] > 0 ? (ox + sz) : ox);
            const int64_t base_y = (kDir[d][1] < 0) ? (oy - 1) : (kDir[d][1] > 0 ? (oy + sz) : oy);
            const int64_t base_z = (kDir[d][2] < 0) ? (oz - 1) : (kDir[d][2] > 0 ? (oz + sz) : oz);
            const int64_t lo_off = 0;
            const int64_t hi_off = std::max<int64_t>(0, sz - fine_step);
            for (int a = 0; a < 2; ++a) {
                for (int b = 0; b < 2; ++b) {
                    const int64_t oa = (a == 0) ? lo_off : hi_off;
                    const int64_t ob = (b == 0) ? lo_off : hi_off;
                    if (kDir[d][0] != 0) mark_peer(base_x, base_y + oa, base_z + ob);
                    else if (kDir[d][1] != 0) mark_peer(base_x + oa, base_y, base_z + ob);
                    else mark_peer(base_x + oa, base_y + ob, base_z);
                }
            }
        }
    }
    return send_buckets;
}

// One local 2:1 balance sweep using unified `(local_leaves, ghost_leaves)` lookup.
// Returns number of local leaves subdivided in this pass.
inline int64_t balance_local_step(
    const DistOctreeGrid& g,
    std::vector<DistLeaf>& local_leaves,
    const std::vector<DistLeaf>& ghost_leaves) {
    auto lookup_level = [&](int64_t vx, int64_t vy, int64_t vz) -> int32_t {
        uint32_t nr = 0;
        uint64_t nm = 0;
        if (!voxel_to_root_key(g, vx, vy, vz, nr, nm)) return -1;
        const int64_t li = find_leaf_containing_voxel(local_leaves, nr, nm);
        if (li >= 0) return static_cast<int32_t>(dist_leaf_level(local_leaves[static_cast<size_t>(li)].key));
        const int64_t gi = find_leaf_containing_voxel(ghost_leaves, nr, nm);
        if (gi >= 0) return static_cast<int32_t>(dist_leaf_level(ghost_leaves[static_cast<size_t>(gi)].key));
        return -1;
    };

    static constexpr int64_t kDir[6][3] = {
        {-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}
    };

    std::vector<DistLeaf> next;
    next.reserve(local_leaves.size() + 64);
    int64_t splits = 0;
    for (const auto& lf : local_leaves) {
        int64_t ox = 0, oy = 0, oz = 0, sz = 1;
        dist_leaf_lattice_origin(g, lf, ox, oy, oz, sz);
        const int32_t my_lv = static_cast<int32_t>(dist_leaf_level(lf.key));
        bool need_split = false;
        const int64_t step = std::max<int64_t>(1, sz / 4);
        for (int d = 0; d < 6 && !need_split; ++d) {
            const int64_t bx = (kDir[d][0] < 0) ? (ox - 1) : (kDir[d][0] > 0 ? (ox + sz) : ox);
            const int64_t by = (kDir[d][1] < 0) ? (oy - 1) : (kDir[d][1] > 0 ? (oy + sz) : oy);
            const int64_t bz = (kDir[d][2] < 0) ? (oz - 1) : (kDir[d][2] > 0 ? (oz + sz) : oz);
            for (int a = 0; a < 4 && !need_split; ++a) {
                for (int b = 0; b < 4 && !need_split; ++b) {
                    const int64_t oa = a * step + step / 2;
                    const int64_t ob = b * step + step / 2;
                    int32_t nlv = -1;
                    if (kDir[d][0] != 0) nlv = lookup_level(bx, by + oa, bz + ob);
                    else if (kDir[d][1] != 0) nlv = lookup_level(bx + oa, by, bz + ob);
                    else nlv = lookup_level(bx + oa, by + ob, bz);
                    if (nlv > my_lv + 1) need_split = true;
                }
            }
        }
        if (need_split) {
            subdivide_leaf_children(lf, next);
            ++splits;
        } else {
            next.push_back(lf);
        }
    }
    if (splits > 0) {
        std::sort(next.begin(), next.end(), dist_leaf_less);
        local_leaves = std::move(next);
    }
    return splits;
}

struct RankOctreePartition {
    int32_t rank = 0;
    int32_t n_ranks = 1;
    std::vector<DistLeaf> local_leaves;
    std::vector<GhostLeafRecord> ghost_records;
    int64_t global_cell_offset = 0;
    int64_t global_face_offset = 0;
    int64_t n_owned_cells = 0;
    int64_t n_owned_faces = 0;
    int64_t n_seg0_faces = 0;
    int64_t n_seg1_faces = 0;
    int64_t n_seg2_faces = 0;
    int64_t n_seg3_faces = 0;
    FvmMeshLayout mesh;
};

// Extract local FvmMeshLayout (`Seg0` regular, `Seg1` 2:1 transition, `Seg2` regular halo,
// `Seg3` 2:1 halo) and canonical owned face count from balanced local + ghost leaves.
inline void extract_rank_fvm_layout(
    const DistOctreeGrid& g, RankOctreePartition& part) {
    const int64_t n_owned = static_cast<int64_t>(part.local_leaves.size());
    const int64_t n_ghost = static_cast<int64_t>(part.ghost_records.size());
    const int64_t n_tot = n_owned + n_ghost;
    part.n_owned_cells = n_owned;

    std::vector<DistLeaf> ghost_leaves(static_cast<size_t>(n_ghost));
    for (int64_t i = 0; i < n_ghost; ++i) ghost_leaves[static_cast<size_t>(i)] = part.ghost_records[static_cast<size_t>(i)].leaf;

    auto find_any = [&](int64_t vx, int64_t vy, int64_t vz, int64_t& out_local_idx, bool& out_is_ghost, int32_t& out_peer_rank) -> bool {
        uint32_t nr = 0;
        uint64_t nm = 0;
        if (!voxel_to_root_key(g, vx, vy, vz, nr, nm)) return false;
        const int64_t li = find_leaf_containing_voxel(part.local_leaves, nr, nm);
        if (li >= 0) {
            out_local_idx = li;
            out_is_ghost = false;
            out_peer_rank = part.rank;
            return true;
        }
        const int64_t gi = find_leaf_containing_voxel(ghost_leaves, nr, nm);
        if (gi >= 0) {
            out_local_idx = n_owned + gi;
            out_is_ghost = true;
            out_peer_rank = part.ghost_records[static_cast<size_t>(gi)].owner_rank;
            return true;
        }
        return false;
    };

    struct RawFace {
        int64_t own;
        int64_t nei;
        Vec3 fc;
        Vec3 area;
        int32_t seg;  // 0, 1, 2, 3
        bool canon_owned;
    };
    std::vector<RawFace> faces;
    faces.reserve(static_cast<size_t>(n_owned) * 6);

    static constexpr int64_t kDir[6][3] = {
        {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}
    };

    for (int64_t i = 0; i < n_owned; ++i) {
        const auto& lf = part.local_leaves[static_cast<size_t>(i)];
        int64_t ox = 0, oy = 0, oz = 0, sz = 1;
        dist_leaf_lattice_origin(g, lf, ox, oy, oz, sz);
        const uint8_t my_lv = dist_leaf_level(lf.key);
        const Vec3 c_p = dist_leaf_center(g, lf);
        const Vec3 h_p = dist_leaf_size(g, lf);

        for (int d = 0; d < 6; ++d) {
            const int64_t px = (kDir[d][0] > 0) ? (ox + sz) : (kDir[d][0] < 0 ? (ox - 1) : (ox + sz / 2));
            const int64_t py = (kDir[d][1] > 0) ? (oy + sz) : (kDir[d][1] < 0 ? (oy - 1) : (oy + sz / 2));
            const int64_t pz = (kDir[d][2] > 0) ? (oz + sz) : (kDir[d][2] < 0 ? (oz - 1) : (oz + sz / 2));
            int64_t nb_idx = -1;
            bool nb_ghost = false;
            int32_t nb_rank = part.rank;
            if (!find_any(px, py, pz, nb_idx, nb_ghost, nb_rank)) continue;

            const DistLeaf& nb_lf = nb_ghost
                ? ghost_leaves[static_cast<size_t>(nb_idx - n_owned)]
                : part.local_leaves[static_cast<size_t>(nb_idx)];
            const uint8_t nb_lv = dist_leaf_level(nb_lf.key);

            // Emit face from finer cell (if nb_lv < my_lv) or positive direction (if same level).
            const bool same_lv = (nb_lv == my_lv);
            if (same_lv) {
                if (!nb_ghost && (d % 2 != 0)) continue;  // local same-level: emit once on +dir
                Vec3 fc = c_p;
                Vec3 area{0.0, 0.0, 0.0};
                if (kDir[d][0] != 0) { fc.x += 0.5 * kDir[d][0] * h_p.x; area.x = kDir[d][0] * h_p.y * h_p.z; }
                else if (kDir[d][1] != 0) { fc.y += 0.5 * kDir[d][1] * h_p.y; area.y = kDir[d][1] * h_p.x * h_p.z; }
                else { fc.z += 0.5 * kDir[d][2] * h_p.z; area.z = kDir[d][2] * h_p.x * h_p.y; }
                const int32_t seg = nb_ghost ? 2 : 0;
                const bool canon = !nb_ghost || (part.rank < nb_rank);
                faces.push_back(RawFace{i, nb_idx, fc, area, seg, canon});
            } else if (my_lv > nb_lv) {
                // Fine cell owns the 2:1 hanging sub-face!
                Vec3 fc = c_p;
                Vec3 area{0.0, 0.0, 0.0};
                if (kDir[d][0] != 0) { fc.x += 0.5 * kDir[d][0] * h_p.x; area.x = kDir[d][0] * h_p.y * h_p.z; }
                else if (kDir[d][1] != 0) { fc.y += 0.5 * kDir[d][1] * h_p.y; area.y = kDir[d][1] * h_p.x * h_p.z; }
                else { fc.z += 0.5 * kDir[d][2] * h_p.z; area.z = kDir[d][2] * h_p.x * h_p.y; }
                const int32_t seg = nb_ghost ? 3 : 1;
                const bool canon = !nb_ghost || (part.rank < nb_rank);
                faces.push_back(RawFace{i, nb_idx, fc, area, seg, canon});
            } else if (my_lv < nb_lv) {
                // Coarse local cell touching 4 finer sub-faces (may straddle a rank boundary!):
                // emit every finer GHOST sub-face for exact local flux conservation!
                const int64_t half_sz = sz / 2;
                for (int a = 0; a < 2; ++a) {
                    for (int b = 0; b < 2; ++b) {
                        const int64_t qx = (kDir[d][0] > 0) ? (ox + sz) : (kDir[d][0] < 0 ? (ox - 1) : (ox + a * half_sz + half_sz / 2));
                        const int64_t qy = (kDir[d][1] > 0) ? (oy + sz) : (kDir[d][1] < 0 ? (oy - 1) : (kDir[d][0] != 0 ? (oy + a * half_sz + half_sz / 2) : (oy + b * half_sz + half_sz / 2)));
                        const int64_t qz = (kDir[d][2] > 0) ? (oz + sz) : (kDir[d][2] < 0 ? (oz - 1) : (oz + b * half_sz + half_sz / 2));
                        int64_t sub_idx = -1;
                        bool sub_ghost = false;
                        int32_t sub_rank = part.rank;
                        if (!find_any(qx, qy, qz, sub_idx, sub_ghost, sub_rank) || !sub_ghost) continue;
                        const DistLeaf& sub_lf = ghost_leaves[static_cast<size_t>(sub_idx - n_owned)];
                        const Vec3 c_sub = dist_leaf_center(g, sub_lf);
                        const Vec3 h_sub = dist_leaf_size(g, sub_lf);
                        Vec3 fc = c_sub;
                        Vec3 area{0.0, 0.0, 0.0};
                        if (kDir[d][0] != 0) { fc.x -= 0.5 * kDir[d][0] * h_sub.x; area.x = kDir[d][0] * h_sub.y * h_sub.z; }
                        else if (kDir[d][1] != 0) { fc.y -= 0.5 * kDir[d][1] * h_sub.y; area.y = kDir[d][1] * h_sub.x * h_sub.z; }
                        else { fc.z -= 0.5 * kDir[d][2] * h_sub.z; area.z = kDir[d][2] * h_sub.x * h_sub.y; }
                        const bool canon = (part.rank < sub_rank);
                        faces.push_back(RawFace{i, sub_idx, fc, area, 3, canon});
                    }
                }
            }
        }
    }

    std::stable_sort(faces.begin(), faces.end(), [](const RawFace& a, const RawFace& b) {
        return a.seg < b.seg;
    });

    std::array<int64_t, 4> seg_cnt{0, 0, 0, 0};
    int64_t owned_f = 0;
    for (const auto& f : faces) {
        seg_cnt[static_cast<size_t>(f.seg)]++;
        if (f.canon_owned) ++owned_f;
    }
    part.n_seg0_faces = seg_cnt[0];
    part.n_seg1_faces = seg_cnt[1];
    part.n_seg2_faces = seg_cnt[2];
    part.n_seg3_faces = seg_cnt[3];
    part.n_owned_faces = owned_f;

    FvmMeshLayout& m = part.mesh;
    m = FvmMeshLayout{};
    m.n_cells = n_tot;
    m.n_faces = static_cast<int64_t>(faces.size());
    m.split = {
        0,
        seg_cnt[0],
        seg_cnt[0] + seg_cnt[1],
        seg_cnt[0] + seg_cnt[1] + seg_cnt[2],
        m.n_faces
    };
    m.seg0_regular_end = seg_cnt[0];
    m.cx.resize(static_cast<size_t>(n_tot));
    m.cy.resize(static_cast<size_t>(n_tot));
    m.cz.resize(static_cast<size_t>(n_tot));
    m.volume.resize(static_cast<size_t>(n_tot));
    for (int64_t i = 0; i < n_tot; ++i) {
        const DistLeaf& lf = (i < n_owned) ? part.local_leaves[static_cast<size_t>(i)] : ghost_leaves[static_cast<size_t>(i - n_owned)];
        const Vec3 c = dist_leaf_center(g, lf);
        const Vec3 h = dist_leaf_size(g, lf);
        m.cx[static_cast<size_t>(i)] = c.x;
        m.cy[static_cast<size_t>(i)] = c.y;
        m.cz[static_cast<size_t>(i)] = c.z;
        m.volume[static_cast<size_t>(i)] = h.x * h.y * h.z;
    }

    const size_t nf = faces.size();
    m.faces.owner.resize(nf);
    m.faces.neighbor.resize(nf);
    m.faces.fx.resize(nf); m.faces.fy.resize(nf); m.faces.fz.resize(nf);
    m.faces.sx.resize(nf); m.faces.sy.resize(nf); m.faces.sz.resize(nf);
    m.faces.dx.resize(nf); m.faces.dy.resize(nf); m.faces.dz.resize(nf);
    m.faces.alpha.resize(nf); m.faces.beta.resize(nf); m.faces.area_mag.resize(nf);
    for (size_t f = 0; f < nf; ++f) {
        const auto& rf = faces[f];
        m.faces.owner[f] = rf.own;
        m.faces.neighbor[f] = rf.nei;
        m.faces.fx[f] = rf.fc.x; m.faces.fy[f] = rf.fc.y; m.faces.fz[f] = rf.fc.z;
        m.faces.sx[f] = rf.area.x; m.faces.sy[f] = rf.area.y; m.faces.sz[f] = rf.area.z;
        const Vec3 xp = m.cell(rf.own);
        const Vec3 xn = m.cell(rf.nei);
        const Vec3 d = xn - xp;
        m.faces.dx[f] = d.x; m.faces.dy[f] = d.y; m.faces.dz[f] = d.z;
        const double d_dot_s = std::abs(dot(d, rf.area));
        const double d2 = std::max(dot(d, d), 1e-30);
        m.faces.area_mag[f] = norm(rf.area);
        m.faces.alpha[f] = d_dot_s / d2;
        m.faces.beta[f] = 0.5;
    }
}

inline double eval_analytical_phi(const Vec3& x) noexcept {
    return std::sin(2.1 * x.x) + 0.5 * std::cos(1.7 * x.y) + 0.3 * x.z * x.z;
}

inline std::vector<double> compute_partition_flux_div(const RankOctreePartition& part) {
    const auto& m = part.mesh;
    std::vector<double> phi(static_cast<size_t>(m.n_cells), 0.0);
    for (int64_t i = 0; i < m.n_cells; ++i) phi[static_cast<size_t>(i)] = eval_analytical_phi(m.cell(i));
    std::vector<double> div_owned(static_cast<size_t>(part.n_owned_cells), 0.0);
    for (int64_t f = 0; f < m.n_faces; ++f) {
        const int64_t p = m.faces.owner[static_cast<size_t>(f)];
        const int64_t n = m.faces.neighbor[static_cast<size_t>(f)];
        const double flux = m.faces.alpha[static_cast<size_t>(f)] *
                            (phi[static_cast<size_t>(n)] - phi[static_cast<size_t>(p)]);
        if (p < part.n_owned_cells) div_owned[static_cast<size_t>(p)] += flux;
        if (n < part.n_owned_cells) div_owned[static_cast<size_t>(n)] -= flux;
    }
    return div_owned;
}

struct DistributedOctreeReport {
    int32_t n_ranks = 1;
    int64_t global_leaves_1r = 0;
    int64_t global_leaves_nr = 0;
    int64_t morton_key_mismatches = 0;
    int64_t balance_violations = 0;
    int32_t balance_rounds = 0;
    int64_t global_faces_1r = 0;
    int64_t global_faces_nr = 0;
    int64_t seg2_halo_faces = 0;
    int64_t seg3_halo_faces = 0;
    double imbalance_before = 1.0;
    double imbalance_after = 1.0;
    double max_flux_diff_vs_1rank = 0.0;
    bool exscan_id_contiguous = false;
    uint64_t collective_bytes = 0;
    double elapsed_ms = 0.0;
};

// In-process multi-rank distributed Morton octree runner (`LocalRankComm`).
inline std::vector<RankOctreePartition> run_distributed_octree_local(
    const DistOctreeGrid& g,
    int32_t n_ranks,
    LocalRankComm& comm,
    double& out_imbalance_before,
    double& out_imbalance_after,
    int32_t& out_balance_rounds) {
    const int32_t n_roots = g.n_roots();
    std::vector<std::vector<DistLeaf>> rank_leaves(static_cast<size_t>(n_ranks));
    std::vector<int64_t> w_before(static_cast<size_t>(n_ranks), 0);
    for (int32_t r = 0; r < n_ranks; ++r) {
        const int32_t rb = (n_roots * r) / n_ranks;
        const int32_t re = (n_roots * (r + 1)) / n_ranks;
        rank_leaves[static_cast<size_t>(r)] = generate_initial_leaves_for_roots(g, rb, re);
        for (const auto& lf : rank_leaves[static_cast<size_t>(r)]) w_before[static_cast<size_t>(r)] += dist_leaf_weight(lf);
    }
    auto calc_imbalance = [](const std::vector<int64_t>& ws) -> double {
        double sum = 0.0, mx = 0.0;
        for (int64_t w : ws) { sum += static_cast<double>(w); mx = std::max(mx, static_cast<double>(w)); }
        const double avg = sum / std::max(1.0, static_cast<double>(ws.size()));
        return (avg > 0.0) ? (mx / avg) : 1.0;
    };
    out_imbalance_before = calc_imbalance(w_before);

    // Stage 1: Global weighted Morton splitters + Alltoallv migration
    std::vector<DistLeaf> gathered;
    for (const auto& rl : rank_leaves) gathered.insert(gathered.end(), rl.begin(), rl.end());
    std::sort(gathered.begin(), gathered.end(), dist_leaf_less);
    const auto splitters = compute_weighted_splitters(gathered, n_ranks);

    std::vector<std::vector<std::vector<DistLeaf>>> mig_send(
        static_cast<size_t>(n_ranks), std::vector<std::vector<DistLeaf>>(static_cast<size_t>(n_ranks)));
    for (int32_t r = 0; r < n_ranks; ++r) {
        for (const auto& lf : rank_leaves[static_cast<size_t>(r)]) {
            const int32_t dst = owner_rank_from_splitters(splitters, lf.root, lf.key);
            mig_send[static_cast<size_t>(r)][static_cast<size_t>(dst)].push_back(lf);
        }
    }
    rank_leaves = comm.alltoallv_buckets(mig_send);
    std::vector<int64_t> w_after(static_cast<size_t>(n_ranks), 0);
    for (int32_t r = 0; r < n_ranks; ++r) {
        std::sort(rank_leaves[static_cast<size_t>(r)].begin(), rank_leaves[static_cast<size_t>(r)].end(), dist_leaf_less);
        for (const auto& lf : rank_leaves[static_cast<size_t>(r)]) w_after[static_cast<size_t>(r)] += dist_leaf_weight(lf);
    }
    out_imbalance_after = calc_imbalance(w_after);

    // Stage 2: Distributed 1-layer ghost exchange + iterative 2:1 balance
    out_balance_rounds = 0;
    for (int iter = 0; iter <= g.max_level + 2; ++iter) {
        std::vector<std::vector<std::vector<DistLeaf>>> gsend(static_cast<size_t>(n_ranks));
        for (int32_t r = 0; r < n_ranks; ++r) {
            gsend[static_cast<size_t>(r)] = build_ghost_send_buckets(g, r, n_ranks, rank_leaves[static_cast<size_t>(r)], splitters);
        }
        auto grecv = comm.alltoallv_buckets(gsend);
        std::vector<int64_t> local_splits(static_cast<size_t>(n_ranks), 0);
        for (int32_t r = 0; r < n_ranks; ++r) {
            auto& gl = grecv[static_cast<size_t>(r)];
            std::sort(gl.begin(), gl.end(), dist_leaf_less);
            gl.erase(std::unique(gl.begin(), gl.end(), dist_leaf_eq), gl.end());
            local_splits[static_cast<size_t>(r)] = balance_local_step(g, rank_leaves[static_cast<size_t>(r)], gl);
        }
        ++out_balance_rounds;
        if (comm.allreduce_sum_i64(local_splits) == 0) break;
    }

    // Stage 3: Global Cell IDs via MPI_Exscan + tagged ghost exchange + FvmMeshLayout extraction
    std::vector<int64_t> local_counts(static_cast<size_t>(n_ranks), 0);
    for (int32_t r = 0; r < n_ranks; ++r) local_counts[static_cast<size_t>(r)] = static_cast<int64_t>(rank_leaves[static_cast<size_t>(r)].size());
    const auto cell_offsets = comm.exscan_sum_i64(local_counts);

    std::vector<std::vector<std::vector<GhostLeafRecord>>> rec_send(
        static_cast<size_t>(n_ranks), std::vector<std::vector<GhostLeafRecord>>(static_cast<size_t>(n_ranks)));
    for (int32_t r = 0; r < n_ranks; ++r) {
        const auto buckets = build_ghost_send_buckets(g, r, n_ranks, rank_leaves[static_cast<size_t>(r)], splitters);
        for (int32_t peer = 0; peer < n_ranks; ++peer) {
            for (const auto& lf : buckets[static_cast<size_t>(peer)]) {
                const auto it = std::lower_bound(rank_leaves[static_cast<size_t>(r)].begin(), rank_leaves[static_cast<size_t>(r)].end(), lf, dist_leaf_less);
                const int64_t lidx = static_cast<int64_t>(std::distance(rank_leaves[static_cast<size_t>(r)].begin(), it));
                rec_send[static_cast<size_t>(r)][static_cast<size_t>(peer)].push_back(
                    GhostLeafRecord{lf, cell_offsets[static_cast<size_t>(r)] + lidx, r, 0});
            }
        }
    }
    auto rec_recv = comm.alltoallv_buckets(rec_send);

    std::vector<RankOctreePartition> parts(static_cast<size_t>(n_ranks));
    std::vector<int64_t> owned_face_counts(static_cast<size_t>(n_ranks), 0);
    for (int32_t r = 0; r < n_ranks; ++r) {
        auto& p = parts[static_cast<size_t>(r)];
        p.rank = r;
        p.n_ranks = n_ranks;
        p.local_leaves = std::move(rank_leaves[static_cast<size_t>(r)]);
        p.global_cell_offset = cell_offsets[static_cast<size_t>(r)];
        auto& gr = rec_recv[static_cast<size_t>(r)];
        std::sort(gr.begin(), gr.end(), [](const GhostLeafRecord& a, const GhostLeafRecord& b) {
            return dist_leaf_less(a.leaf, b.leaf);
        });
        gr.erase(std::unique(gr.begin(), gr.end(), [](const GhostLeafRecord& a, const GhostLeafRecord& b) {
            return dist_leaf_eq(a.leaf, b.leaf);
        }), gr.end());
        p.ghost_records = std::move(gr);
        extract_rank_fvm_layout(g, p);
        owned_face_counts[static_cast<size_t>(r)] = p.n_owned_faces;
    }
    const auto face_offsets = comm.exscan_sum_i64(owned_face_counts);
    for (int32_t r = 0; r < n_ranks; ++r) {
        parts[static_cast<size_t>(r)].global_face_offset = face_offsets[static_cast<size_t>(r)];
    }
    return parts;
}

inline DistributedOctreeReport verify_distributed_octree_parity(
    int32_t rx, int32_t ry, int32_t rz, int32_t max_level, int32_t n_ranks) {
    DistOctreeGrid g;
    g.rx = rx; g.ry = ry; g.rz = rz; g.max_level = max_level;

    double imb_b1 = 1.0, imb_a1 = 1.0;
    int32_t rounds1 = 0;
    LocalRankComm comm1(1);
    const auto parts1 = run_distributed_octree_local(g, 1, comm1, imb_b1, imb_a1, rounds1);

    double imb_bn = 1.0, imb_an = 1.0;
    int32_t roundsn = 0;
    LocalRankComm commn(n_ranks);
    const auto partsn = run_distributed_octree_local(g, n_ranks, commn, imb_bn, imb_an, roundsn);

    DistributedOctreeReport rep{};
    rep.n_ranks = n_ranks;
    rep.global_leaves_1r = parts1[0].n_owned_cells;
    rep.global_faces_1r = parts1[0].n_owned_faces;
    rep.imbalance_before = imb_bn;
    rep.imbalance_after = imb_an;
    rep.balance_rounds = roundsn;
    rep.collective_bytes = commn.collective_bytes();

    std::vector<DistLeaf> all_nr;
    int64_t expected_offset = 0;
    bool exscan_ok = true;
    for (int32_t r = 0; r < n_ranks; ++r) {
        const auto& p = partsn[static_cast<size_t>(r)];
        if (p.global_cell_offset != expected_offset) exscan_ok = false;
        expected_offset += p.n_owned_cells;
        rep.global_leaves_nr += p.n_owned_cells;
        rep.global_faces_nr += p.n_owned_faces;
        rep.seg2_halo_faces += p.n_seg2_faces;
        rep.seg3_halo_faces += p.n_seg3_faces;
        all_nr.insert(all_nr.end(), p.local_leaves.begin(), p.local_leaves.end());
    }
    rep.exscan_id_contiguous = exscan_ok && (expected_offset == rep.global_leaves_nr);

    const auto& all_1r = parts1[0].local_leaves;
    if (all_nr.size() == all_1r.size()) {
        for (size_t i = 0; i < all_1r.size(); ++i) {
            if (!dist_leaf_eq(all_1r[i], all_nr[i])) ++rep.morton_key_mismatches;
        }
    } else {
        rep.morton_key_mismatches = std::abs(static_cast<int64_t>(all_nr.size()) - static_cast<int64_t>(all_1r.size()));
    }

    // Verify 0 global 2:1 balance violations on gathered multi-rank leaves.
    std::vector<DistLeaf> check_copy = all_nr;
    const std::vector<DistLeaf> empty_ghost;
    rep.balance_violations = balance_local_step(g, check_copy, empty_ghost);

    // Verify exact FVM scalar diffusion flux parity vs 1-rank reference.
    const auto div_1r = compute_partition_flux_div(parts1[0]);
    double max_diff = 0.0;
    for (int32_t r = 0; r < n_ranks; ++r) {
        const auto& p = partsn[static_cast<size_t>(r)];
        const auto div_r = compute_partition_flux_div(p);
        for (int64_t i = 0; i < p.n_owned_cells; ++i) {
            const int64_t gid = p.global_cell_offset + i;
            if (gid >= 0 && static_cast<size_t>(gid) < div_1r.size()) {
                max_diff = std::max(max_diff, std::abs(div_r[static_cast<size_t>(i)] - div_1r[static_cast<size_t>(gid)]));
            }
        }
    }
    rep.max_flux_diff_vs_1rank = max_diff;
    return rep;
}

#ifdef CFD_ENABLE_MPI
struct RealMpiOctreeSummary {
    int32_t n_ranks = 1;
    int64_t global_leaves = 0;
    int64_t global_faces = 0;
    int64_t seg2_halo_faces = 0;
    int64_t seg3_halo_faces = 0;
    int64_t balance_violations = 0;
    int32_t balance_rounds = 0;
    uint64_t morton_hash = 0;
    double flux_l2_norm = 0.0;
    bool exscan_contiguous = false;
};

// Real multi-process MPI runner using genuine MPI_Exscan, MPI_Alltoallv, MPI_Allgatherv, MPI_Allreduce.
inline RealMpiOctreeSummary run_distributed_octree_real_mpi(
    const MpiRealComm& comm, int32_t rx, int32_t ry, int32_t rz, int32_t max_level) {
    DistOctreeGrid g;
    g.rx = rx; g.ry = ry; g.rz = rz; g.max_level = max_level;
    const int32_t rank = comm.rank();
    const int32_t n_ranks = comm.size();
    const int32_t n_roots = g.n_roots();

    const int32_t rb = (n_roots * rank) / n_ranks;
    const int32_t re = (n_roots * (rank + 1)) / n_ranks;
    auto local_leaves = generate_initial_leaves_for_roots(g, rb, re);

    // Stage 1: Global Morton splitters + real MPI_Alltoallv migration
    auto all_init = comm.allgather_pod_vec(local_leaves);
    std::sort(all_init.begin(), all_init.end(), dist_leaf_less);
    const auto splitters = compute_weighted_splitters(all_init, n_ranks);

    std::vector<std::vector<DistLeaf>> mig_buckets(static_cast<size_t>(n_ranks));
    for (const auto& lf : local_leaves) {
        mig_buckets[static_cast<size_t>(owner_rank_from_splitters(splitters, lf.root, lf.key))].push_back(lf);
    }
    local_leaves = comm.alltoallv_pod_buckets(mig_buckets);
    std::sort(local_leaves.begin(), local_leaves.end(), dist_leaf_less);

    // Stage 2: Real MPI_Alltoallv 1-layer ghost exchange + distributed 2:1 balance
    int32_t rounds = 0;
    for (int iter = 0; iter <= g.max_level + 2; ++iter) {
        const auto gsend = build_ghost_send_buckets(g, rank, n_ranks, local_leaves, splitters);
        auto gl = comm.alltoallv_pod_buckets(gsend);
        std::sort(gl.begin(), gl.end(), dist_leaf_less);
        gl.erase(std::unique(gl.begin(), gl.end(), dist_leaf_eq), gl.end());
        const int64_t lsplits = balance_local_step(g, local_leaves, gl);
        ++rounds;
        if (comm.allreduce_sum_i64(lsplits) == 0) break;
    }

    // Stage 3: Real MPI_Exscan global cell IDs + tagged ghost exchange + FvmMeshLayout extraction
    const int64_t n_owned = static_cast<int64_t>(local_leaves.size());
    const int64_t global_cell_offset = comm.exscan_sum_i64(n_owned);
    const auto final_gb = build_ghost_send_buckets(g, rank, n_ranks, local_leaves, splitters);
    std::vector<std::vector<GhostLeafRecord>> rsend(static_cast<size_t>(n_ranks));
    for (int32_t peer = 0; peer < n_ranks; ++peer) {
        for (const auto& lf : final_gb[static_cast<size_t>(peer)]) {
            const auto it = std::lower_bound(local_leaves.begin(), local_leaves.end(), lf, dist_leaf_less);
            const int64_t lidx = static_cast<int64_t>(std::distance(local_leaves.begin(), it));
            rsend[static_cast<size_t>(peer)].push_back(GhostLeafRecord{lf, global_cell_offset + lidx, rank, 0});
        }
    }
    auto rrecv = comm.alltoallv_pod_buckets(rsend);
    std::sort(rrecv.begin(), rrecv.end(), [](const GhostLeafRecord& a, const GhostLeafRecord& b) {
        return dist_leaf_less(a.leaf, b.leaf);
    });
    rrecv.erase(std::unique(rrecv.begin(), rrecv.end(), [](const GhostLeafRecord& a, const GhostLeafRecord& b) {
        return dist_leaf_eq(a.leaf, b.leaf);
    }), rrecv.end());

    RankOctreePartition part;
    part.rank = rank;
    part.n_ranks = n_ranks;
    part.local_leaves = local_leaves;
    part.ghost_records = std::move(rrecv);
    part.global_cell_offset = global_cell_offset;
    extract_rank_fvm_layout(g, part);
    part.global_face_offset = comm.exscan_sum_i64(part.n_owned_faces);

    // Stage 4: Global summary reductions & deterministic FVM flux norm
    const auto div_local = compute_partition_flux_div(part);
    double local_sq = 0.0;
    for (double v : div_local) local_sq += v * v;
    const double global_sq = comm.deterministic_allreduce_sum(local_sq);

    auto all_final = comm.allgather_pod_vec(part.local_leaves);
    std::vector<DistLeaf> check_copy = all_final;
    const std::vector<DistLeaf> empty_g;

    RealMpiOctreeSummary sum{};
    sum.n_ranks = n_ranks;
    sum.global_leaves = comm.allreduce_sum_i64(n_owned);
    sum.global_faces = comm.allreduce_sum_i64(part.n_owned_faces);
    sum.seg2_halo_faces = comm.allreduce_sum_i64(part.n_seg2_faces);
    sum.seg3_halo_faces = comm.allreduce_sum_i64(part.n_seg3_faces);
    sum.balance_rounds = rounds;
    sum.balance_violations = balance_local_step(g, check_copy, empty_g);
    sum.morton_hash = fnv1a_morton_hash(all_final);
    sum.flux_l2_norm = std::sqrt(std::max(global_sq, 0.0));
    const int64_t expected_end = comm.allreduce_sum_i64(
        (rank == n_ranks - 1) ? (global_cell_offset + n_owned) : 0);
    sum.exscan_contiguous = (expected_end == sum.global_leaves);
    return sum;
}
#endif

}  // namespace cfd_solver::mpi_hpc
