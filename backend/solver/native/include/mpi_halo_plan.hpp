#pragma once

// Stufe 1: 2-Stage Persistent Partitioned Halo Plan & 4-Quadrant FVM Parity.
// Matches `FvmMeshLayout::split[5]`, `seg1_corr_offset`, `seg3_corr_offset`,
// `CellFaceCSR`, and `deterministic_tree_reduce` in `fvm_mesh_layout.hpp`.

#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "mpi_comm_backend.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace cfd_solver::mpi_hpc {

inline constexpr int32_t kTagStage1Phi = 101;
inline constexpr int32_t kTagStage2Grad = 102;
inline constexpr int32_t kDefaultPartitions = 2;

struct GlobalHybridMesh {
    int32_t nx = 0, ny = 0, nz = 0;
    int64_t n_cells = 0, n_faces = 0;
    std::vector<double> cell_centres, cell_volumes, face_centres, face_areas;
    std::vector<int64_t> owner, neighbour;
};

inline double eval_test_phi(const Vec3& p) noexcept {
    constexpr double kPi = 3.14159265358979323846;
    return std::sin(kPi * p.x) * std::cos(kPi * p.y) + 0.5 * p.z * p.z + 0.3 * p.x * p.y + 1.0;
}

inline Vec3 hybrid_vertex(int32_t i, int32_t j, int32_t k, int32_t nx, int32_t ny, int32_t nz) noexcept {
    const double u = static_cast<double>(i) / static_cast<double>(nx);
    const double v = static_cast<double>(j) / static_cast<double>(ny);
    const double w = static_cast<double>(k) / static_cast<double>(nz);
    const double y_mid = static_cast<double>(ny / 2) / static_cast<double>(ny);
    return {u + ((v > y_mid) ? (0.18 * (v - y_mid)) : 0.0), v, w};
}

inline Vec3 cross3(const Vec3& a, const Vec3& b) noexcept {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

// 3D hex mesh: j < ny/2 strictly orthogonal (Seg 0/2), j >= ny/2 sheared (Seg 1/3).
inline GlobalHybridMesh build_hybrid_3d_mesh(int32_t nx, int32_t ny, int32_t nz) {
    if (nx < 2 || ny < 2 || nz < 2) {
        throw std::invalid_argument("build_hybrid_3d_mesh requires nx, ny, nz >= 2");
    }
    GlobalHybridMesh g;
    g.nx = nx; g.ny = ny; g.nz = nz;
    g.n_cells = static_cast<int64_t>(nx) * ny * nz;
    g.cell_centres.assign(static_cast<size_t>(g.n_cells) * 3, 0.0);
    g.cell_volumes.assign(static_cast<size_t>(g.n_cells), 1.0 / static_cast<double>(g.n_cells));

    auto cid = [&](int32_t i, int32_t j, int32_t k) -> int64_t {
        return (static_cast<int64_t>(k) * ny + j) * nx + i;
    };
    auto vx = [&](int32_t i, int32_t j, int32_t k) { return hybrid_vertex(i, j, k, nx, ny, nz); };
    auto gc_pos = [&](int64_t c) -> Vec3 {
        const size_t s = static_cast<size_t>(c) * 3;
        return {g.cell_centres[s], g.cell_centres[s + 1], g.cell_centres[s + 2]};
    };

    for (int32_t k = 0; k < nz; ++k)
        for (int32_t j = 0; j < ny; ++j)
            for (int32_t i = 0; i < nx; ++i) {
                Vec3 ctr{};
                for (int dk = 0; dk <= 1; ++dk)
                    for (int dj = 0; dj <= 1; ++dj)
                        for (int di = 0; di <= 1; ++di) ctr += vx(i + di, j + dj, k + dk);
                ctr = ctr * 0.125;
                const size_t s = static_cast<size_t>(cid(i, j, k)) * 3;
                g.cell_centres[s] = ctr.x; g.cell_centres[s + 1] = ctr.y; g.cell_centres[s + 2] = ctr.z;
            }
    auto push_quad = [&](int64_t p, int64_t n, const Vec3& v0, const Vec3& v1, const Vec3& v2, const Vec3& v3) {
        const Vec3 xf = (v0 + v1 + v2 + v3) * 0.25;
        Vec3 sf = cross3(v2 - v0, v3 - v1) * 0.5;
        if (dot(((n >= 0) ? gc_pos(n) : xf) - gc_pos(p), sf) < 0.0) sf = -sf;
        g.owner.push_back(p); g.neighbour.push_back(n);
        g.face_centres.insert(g.face_centres.end(), {xf.x, xf.y, xf.z});
        g.face_areas.insert(g.face_areas.end(), {sf.x, sf.y, sf.z});
    };
    for (int32_t k = 0; k < nz; ++k)
        for (int32_t j = 0; j < ny; ++j)
            for (int32_t i = 0; i < nx; ++i) {
                const int64_t p = cid(i, j, k);
                if (i == 0) push_quad(p, -1, vx(0, j, k), vx(0, j + 1, k), vx(0, j + 1, k + 1), vx(0, j, k + 1));
                push_quad(p, (i + 1 < nx) ? cid(i + 1, j, k) : -1, vx(i + 1, j, k), vx(i + 1, j + 1, k), vx(i + 1, j + 1, k + 1), vx(i + 1, j, k + 1));
                if (j == 0) push_quad(p, -1, vx(i, 0, k), vx(i + 1, 0, k), vx(i + 1, 0, k + 1), vx(i, 0, k + 1));
                push_quad(p, (j + 1 < ny) ? cid(i, j + 1, k) : -1, vx(i, j + 1, k), vx(i + 1, j + 1, k), vx(i + 1, j + 1, k + 1), vx(i, j + 1, k + 1));
                if (k == 0) push_quad(p, -1, vx(i, j, 0), vx(i + 1, j, 0), vx(i + 1, j + 1, 0), vx(i, j + 1, 0));
                push_quad(p, (k + 1 < nz) ? cid(i, j, k + 1) : -1, vx(i, j, k + 1), vx(i + 1, j, k + 1), vx(i + 1, j + 1, k + 1), vx(i, j + 1, k + 1));
            }
    g.n_faces = static_cast<int64_t>(g.owner.size());
    return g;
}

inline std::array<int32_t, 3> factor_ranks_3d(int32_t n_ranks, int32_t nx, int32_t ny, int32_t nz) {
    int32_t px = 1, py = 1, pz = 1, rem = n_ranks;
    while (rem > 1) {
        int32_t f = 2;
        while (f * f <= rem && (rem % f) != 0) ++f;
        if (rem % f != 0) f = rem;
        const double sx = static_cast<double>(nx) / px, sy = static_cast<double>(ny) / py, sz = static_cast<double>(nz) / pz;
        if (sx >= sy && sx >= sz && px * f <= nx) px *= f;
        else if (sy >= sz && py * f <= ny) py *= f;
        else if (pz * f <= nz) pz *= f;
        else px *= f;
        rem /= f;
    }
    return {px, py, pz};
}

inline std::vector<int32_t> assign_cartesian_ranks(int32_t nx, int32_t ny, int32_t nz, int32_t n_ranks) {
    const auto p = factor_ranks_3d(n_ranks, nx, ny, nz);
    std::vector<int32_t> owner_rank(static_cast<size_t>(nx) * ny * nz, 0);
    for (int32_t k = 0; k < nz; ++k)
        for (int32_t j = 0; j < ny; ++j)
            for (int32_t i = 0; i < nx; ++i)
                owner_rank[static_cast<size_t>((static_cast<int64_t>(k) * ny + j) * nx + i)] =
                    (std::min(p[2] - 1, (k * p[2]) / nz) * p[1] + std::min(p[1] - 1, (j * p[1]) / ny)) * p[0] +
                    std::min(p[0] - 1, (i * p[0]) / nx);
    return owner_rank;
}

struct NeighborHaloChannel {
    int32_t peer_rank = -1;
    std::vector<int64_t> send_local_phi, recv_ghost_phi;
    std::vector<double> send_buf_phi, recv_buf_phi;
    LocalChannelHandle send_ch_phi, recv_ch_phi;
    // Stage 2: ONLY Seg 3 (halo_corrected) cells!
    std::vector<int64_t> send_local_grad, recv_ghost_grad;
    std::vector<double> send_buf_grad, recv_buf_grad;
    LocalChannelHandle send_ch_grad, recv_ch_grad;
};

struct RankHaloDomain {
    int32_t rank = 0;
    int64_t n_owned = 0, n_halo = 0;
    std::vector<int64_t> local_to_global;
    FvmMeshLayout layout;  // split[5], seg1/seg3_corr_offset, CellFaceCSR (owned_cells)
    std::vector<uint8_t> cell_touches_halo;
    std::vector<int64_t> seg1_interior_faces, seg1_boundary_faces;
    std::vector<NeighborHaloChannel> neighbors;
};

struct Halo2StageTelemetry {
    double max_flux_diff_vs_1rank = 0.0;
    double max_grad_diff_vs_1rank = 0.0;
    double deterministic_reduce_diff = 0.0;
    int64_t seg2_faces = 0, seg3_faces = 0;
    uint64_t halo_bytes_stage1 = 0, halo_bytes_stage2 = 0;
};

inline std::vector<RankHaloDomain> build_partitioned_halo_domains(
    const GlobalHybridMesh& g, const std::vector<int32_t>& cell_rank, LocalRankComm& comm) {
    const int32_t n_ranks = comm.size();
    std::vector<RankHaloDomain> domains(static_cast<size_t>(n_ranks));
    std::vector<int64_t> g2l_owned(static_cast<size_t>(g.n_cells), -1);
    for (int32_t r = 0; r < n_ranks; ++r) domains[static_cast<size_t>(r)].rank = r;
    for (int64_t c = 0; c < g.n_cells; ++c) {
        auto& dom = domains[static_cast<size_t>(cell_rank[static_cast<size_t>(c)])];
        g2l_owned[static_cast<size_t>(c)] = dom.n_owned++;
        dom.local_to_global.push_back(c);
    }

    struct RawRankFace {
        int64_t p_local = 0, n_local = -1, remote_global = -1;
        int32_t peer_rank = -1;
        Vec3 xf{}, sf{};
        RawFaceGeo geo{};
        uint8_t seg = 0;
    };
    std::vector<std::vector<RawRankFace>> rfaces_all(static_cast<size_t>(n_ranks));
    std::vector<std::unordered_map<int64_t, int64_t>> ghost_map(static_cast<size_t>(n_ranks));

    auto get_ghost = [&](int32_t r, int64_t remote_g) -> int64_t {
        auto& gm = ghost_map[static_cast<size_t>(r)];
        auto it = gm.find(remote_g);
        if (it != gm.end()) return it->second;
        auto& dom = domains[static_cast<size_t>(r)];
        const int64_t lid = dom.n_owned + dom.n_halo++;
        dom.local_to_global.push_back(remote_g);
        gm.emplace(remote_g, lid);
        return lid;
    };
    auto gcell = [&](int64_t c) -> Vec3 {
        const size_t s = static_cast<size_t>(c) * 3;
        return {g.cell_centres[s], g.cell_centres[s + 1], g.cell_centres[s + 2]};
    };

    auto push_rf = [&](int32_t r, int64_t pl, int64_t nl, int64_t rg, int32_t pr,
                       const Vec3& xf, const Vec3& sf, const RawFaceGeo& geo, uint8_t s_fast, uint8_t s_corr) {
        rfaces_all[static_cast<size_t>(r)].push_back(
            {pl, nl, rg, pr, xf, sf, geo, (geo.kind == FaceClass::fast) ? s_fast : s_corr});
    };
    for (int64_t f = 0; f < g.n_faces; ++f) {
        const int64_t p_g = g.owner[static_cast<size_t>(f)], n_g = g.neighbour[static_cast<size_t>(f)];
        const size_t f3 = static_cast<size_t>(f) * 3;
        const Vec3 xf{g.face_centres[f3], g.face_centres[f3 + 1], g.face_centres[f3 + 2]};
        const Vec3 sf{g.face_areas[f3], g.face_areas[f3 + 1], g.face_areas[f3 + 2]};
        const int32_t rp = cell_rank[static_cast<size_t>(p_g)];
        const double hp = std::cbrt(g.cell_volumes[static_cast<size_t>(p_g)]);
        if (n_g < 0) {
            push_rf(rp, g2l_owned[static_cast<size_t>(p_g)], -1, -1, -1, xf, sf,
                    evaluate_face_geometry(gcell(p_g), xf, false, xf, sf, hp), 2, 3);
            continue;
        }
        const int32_t rn = cell_rank[static_cast<size_t>(n_g)];
        const double href = 0.5 * (hp + std::cbrt(g.cell_volumes[static_cast<size_t>(n_g)]));
        if (rp == rn) {
            push_rf(rp, g2l_owned[static_cast<size_t>(p_g)], g2l_owned[static_cast<size_t>(n_g)], -1, -1, xf, sf,
                    evaluate_face_geometry(gcell(p_g), gcell(n_g), true, xf, sf, href), 0, 1);
        } else {
            push_rf(rp, g2l_owned[static_cast<size_t>(p_g)], get_ghost(rp, n_g), n_g, rn, xf, sf,
                    evaluate_face_geometry(gcell(p_g), gcell(n_g), true, xf, sf, href), 2, 3);
            push_rf(rn, g2l_owned[static_cast<size_t>(n_g)], get_ghost(rn, p_g), p_g, rp, xf, -sf,
                    evaluate_face_geometry(gcell(n_g), gcell(p_g), true, xf, -sf, href), 2, 3);
        }
    }

    struct PairLists { std::vector<int64_t> global_phi, global_grad; };
    std::unordered_map<ChannelKey, PairLists, ChannelKeyHash> pair_lists;

    for (int32_t r = 0; r < n_ranks; ++r) {
        auto& dom = domains[static_cast<size_t>(r)];
        auto& rfv = rfaces_all[static_cast<size_t>(r)];
        const int64_t tc = dom.n_owned + dom.n_halo;
        const int64_t nf = static_cast<int64_t>(rfv.size());
        dom.layout.n_cells = tc; dom.layout.n_faces = nf;
        dom.layout.cx.resize(static_cast<size_t>(tc)); dom.layout.cy.resize(static_cast<size_t>(tc));
        dom.layout.cz.resize(static_cast<size_t>(tc)); dom.layout.volume.resize(static_cast<size_t>(tc));
        for (int64_t lc = 0; lc < tc; ++lc) {
            const int64_t gc = dom.local_to_global[static_cast<size_t>(lc)];
            const Vec3 p = gcell(gc);
            dom.layout.cx[static_cast<size_t>(lc)] = p.x; dom.layout.cy[static_cast<size_t>(lc)] = p.y;
            dom.layout.cz[static_cast<size_t>(lc)] = p.z; dom.layout.volume[static_cast<size_t>(lc)] = g.cell_volumes[static_cast<size_t>(gc)];
        }
        std::array<int64_t, 4> cnt{0, 0, 0, 0};
        for (const auto& rf : rfv) ++cnt[rf.seg];
        dom.layout.split = {0, cnt[0], cnt[0] + cnt[1], cnt[0] + cnt[1] + cnt[2], nf};
        dom.layout.seg1_corr_offset = dom.layout.split[1]; dom.layout.seg3_corr_offset = dom.layout.split[3] - cnt[1];
        const size_t snf = static_cast<size_t>(nf), nc = static_cast<size_t>(cnt[1] + cnt[3]);
        auto& fl = dom.layout.faces; auto& cl = dom.layout.corr;
        fl.fx.resize(snf); fl.fy.resize(snf); fl.fz.resize(snf); fl.sx.resize(snf); fl.sy.resize(snf); fl.sz.resize(snf);
        fl.dx.resize(snf); fl.dy.resize(snf); fl.dz.resize(snf); fl.beta.resize(snf); fl.alpha.resize(snf); fl.area_mag.resize(snf);
        fl.owner.resize(snf); fl.neighbor.resize(snf); fl.patch_idx.assign(snf, -1);
        cl.skew_x.resize(nc); cl.skew_y.resize(nc); cl.skew_z.resize(nc);
        cl.kx.resize(nc); cl.ky.resize(nc); cl.kz.resize(nc); cl.omega.assign(nc, 1.0);

        dom.cell_touches_halo.assign(static_cast<size_t>(dom.n_owned), 0);
        std::array<int64_t, 4> cur{dom.layout.split[0], dom.layout.split[1],
                                   dom.layout.split[2], dom.layout.split[3]};
        for (const auto& rf : rfv) {
            const int64_t fn = cur[rf.seg]++;
            const size_t d = static_cast<size_t>(fn);
            fl.fx[d] = rf.xf.x; fl.fy[d] = rf.xf.y; fl.fz[d] = rf.xf.z;
            fl.sx[d] = rf.sf.x; fl.sy[d] = rf.sf.y; fl.sz[d] = rf.sf.z;
            fl.dx[d] = rf.geo.d.x; fl.dy[d] = rf.geo.d.y; fl.dz[d] = rf.geo.d.z;
            fl.beta[d] = rf.geo.beta; fl.alpha[d] = rf.geo.alpha; fl.area_mag[d] = rf.geo.area_mag;
            fl.owner[d] = rf.p_local; fl.neighbor[d] = rf.n_local;
            if (rf.seg == 1 || rf.seg == 3) {
                const size_t ci = static_cast<size_t>(dom.layout.correction_index(fn));
                cl.skew_x[ci] = rf.geo.skew.x; cl.skew_y[ci] = rf.geo.skew.y; cl.skew_z[ci] = rf.geo.skew.z;
                cl.kx[ci] = rf.geo.k_corr.x; cl.ky[ci] = rf.geo.k_corr.y; cl.kz[ci] = rf.geo.k_corr.z;
            }
            if (rf.peer_rank >= 0) {
                dom.cell_touches_halo[static_cast<size_t>(rf.p_local)] = 1;
                auto& pl = pair_lists[ChannelKey{rf.peer_rank, r, 0}];
                pl.global_phi.push_back(rf.remote_global);
                if (rf.seg == 3) pl.global_grad.push_back(rf.remote_global);
            }
        }
        for (int64_t f = dom.layout.split[1]; f < dom.layout.split[2]; ++f) {
            const int64_t p = fl.owner[static_cast<size_t>(f)], n = fl.neighbor[static_cast<size_t>(f)];
            if (!dom.cell_touches_halo[static_cast<size_t>(p)] && !dom.cell_touches_halo[static_cast<size_t>(n)])
                dom.seg1_interior_faces.push_back(f);
            else dom.seg1_boundary_faces.push_back(f);
        }

        // Atomic-free CellFaceCSR over owned_cells ONLY.
        std::vector<int64_t> deg(static_cast<size_t>(dom.n_owned), 0);
        for (int64_t f = 0; f < nf; ++f) {
            ++deg[static_cast<size_t>(fl.owner[static_cast<size_t>(f)])];
            const int64_t nb = fl.neighbor[static_cast<size_t>(f)];
            if (nb >= 0 && nb < dom.n_owned) ++deg[static_cast<size_t>(nb)];
        }
        auto& csr = dom.layout.cell_faces;
        csr.offsets.assign(static_cast<size_t>(dom.n_owned) + 1, 0);
        for (int64_t c = 0; c < dom.n_owned; ++c)
            csr.offsets[static_cast<size_t>(c) + 1] = csr.offsets[static_cast<size_t>(c)] + deg[static_cast<size_t>(c)];
        const size_t nnz = static_cast<size_t>(csr.offsets[static_cast<size_t>(dom.n_owned)]);
        csr.faces.resize(nnz); csr.signs.resize(nnz);
        std::vector<int64_t> ccur = csr.offsets;
        for (int64_t f = 0; f < nf; ++f) {
            const int64_t p = fl.owner[static_cast<size_t>(f)], n = fl.neighbor[static_cast<size_t>(f)];
            const size_t pp = static_cast<size_t>(ccur[static_cast<size_t>(p)]++);
            csr.faces[pp] = f; csr.signs[pp] = 1;
            if (n >= 0 && n < dom.n_owned) {
                const size_t pn = static_cast<size_t>(ccur[static_cast<size_t>(n)]++);
                csr.faces[pn] = f; csr.signs[pn] = -1;
            }
        }
    }

    auto dedup = [](std::vector<int64_t>& v) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    };
    for (auto& kv : pair_lists) { dedup(kv.second.global_phi); dedup(kv.second.global_grad); }

    for (int32_t r = 0; r < n_ranks; ++r) {
        auto& dom = domains[static_cast<size_t>(r)];
        for (int32_t peer = 0; peer < n_ranks; ++peer) {
            if (peer == r) continue;
            auto it_r = pair_lists.find(ChannelKey{peer, r, 0}), it_s = pair_lists.find(ChannelKey{r, peer, 0});
            if (it_r == pair_lists.end() && it_s == pair_lists.end()) continue;
            NeighborHaloChannel nb; nb.peer_rank = peer;
            if (it_s != pair_lists.end()) {
                for (int64_t gc : it_s->second.global_phi) nb.send_local_phi.push_back(g2l_owned[static_cast<size_t>(gc)]);
                for (int64_t gc : it_s->second.global_grad) nb.send_local_grad.push_back(g2l_owned[static_cast<size_t>(gc)]);
            }
            if (it_r != pair_lists.end()) {
                for (int64_t gc : it_r->second.global_phi) nb.recv_ghost_phi.push_back(ghost_map[static_cast<size_t>(r)].at(gc));
                for (int64_t gc : it_r->second.global_grad) nb.recv_ghost_grad.push_back(ghost_map[static_cast<size_t>(r)].at(gc));
            }
            nb.send_buf_phi.assign(nb.send_local_phi.size(), 0.0); nb.recv_buf_phi.assign(nb.recv_ghost_phi.size(), 0.0);
            nb.send_buf_grad.assign(nb.send_local_grad.size() * 3, 0.0); nb.recv_buf_grad.assign(nb.recv_ghost_grad.size() * 3, 0.0);
            dom.neighbors.push_back(std::move(nb));
        }
    }
    for (int32_t r = 0; r < n_ranks; ++r) {
        for (auto& nb : domains[static_cast<size_t>(r)].neighbors) {
            nb.send_ch_phi = comm.init_psend(r, nb.peer_rank, kTagStage1Phi, kDefaultPartitions, static_cast<int64_t>(nb.send_buf_phi.size()), nb.send_buf_phi.data());
            nb.recv_ch_phi = comm.init_precv(r, nb.peer_rank, kTagStage1Phi, kDefaultPartitions, static_cast<int64_t>(nb.recv_buf_phi.size()), nb.recv_buf_phi.data());
            nb.send_ch_grad = comm.init_psend(r, nb.peer_rank, kTagStage2Grad, kDefaultPartitions, static_cast<int64_t>(nb.send_buf_grad.size()), nb.send_buf_grad.data());
            nb.recv_ch_grad = comm.init_precv(r, nb.peer_rank, kTagStage2Grad, kDefaultPartitions, static_cast<int64_t>(nb.recv_buf_grad.size()), nb.recv_buf_grad.data());
        }
    }
    return domains;
}

inline Vec3 compute_cell_wls_grad(const RankHaloDomain& dom, int64_t i, const std::vector<double>& phi) noexcept {
    const auto& mesh = dom.layout;
    const Vec3 xi = mesh.cell(i);
    const double phi_i = phi[static_cast<size_t>(i)];
    double a[3][3]{}, b[3]{};
    int64_t r0 = 0, r1 = 0;
    mesh.cell_faces.row_bounds(i, r0, r1);
    for (int64_t k = r0; k < r1; ++k) {
        const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
        const int64_t p = mesh.faces.owner[static_cast<size_t>(f)], n = mesh.faces.neighbor[static_cast<size_t>(f)];
        const int64_t other = (p == i) ? n : p;
        const Vec3 delta = (other >= 0) ? (mesh.cell(other) - xi) : (mesh.fcenter(f) - xi);
        const double dv = ((other >= 0) ? phi[static_cast<size_t>(other)] : eval_test_phi(mesh.fcenter(f))) - phi_i;
        const double d2 = norm2(delta);
        if (d2 <= 1e-30) continue;
        const double w = 1.0 / d2, d[3]{delta.x, delta.y, delta.z};
        for (int r = 0; r < 3; ++r) { b[r] += w * d[r] * dv; for (int c = 0; c < 3; ++c) a[r][c] += w * d[r] * d[c]; }
    }
    return ops::solve_3x3_regularized(a, b);
}

inline double eval_single_face_flux(
    const FvmMeshLayout& mesh, int64_t f, const std::vector<double>& phi,
    const std::vector<Vec3>& grad, const Vec3& u_conv, double gamma_diff, bool include_corr) noexcept {
    const size_t sf = static_cast<size_t>(f);
    const int64_t p = mesh.faces.owner[sf], n = mesh.faces.neighbor[sf];
    const double alpha_f = mesh.faces.alpha[sf], beta_f = mesh.faces.beta[sf];
    const double phi_n = (n >= 0) ? phi[static_cast<size_t>(n)] : eval_test_phi(mesh.fcenter(f));
    ops::Vec3T<double> grad_f{0.0, 0.0, 0.0};
    Vec3 skew{}, k_corr{};
    if (include_corr) {
        const size_t ci = static_cast<size_t>(mesh.correction_index(f));
        skew = {mesh.corr.skew_x[ci], mesh.corr.skew_y[ci], mesh.corr.skew_z[ci]};
        k_corr = {mesh.corr.kx[ci], mesh.corr.ky[ci], mesh.corr.kz[ci]};
        const Vec3 gp = grad[static_cast<size_t>(p)], gn = (n >= 0) ? grad[static_cast<size_t>(n)] : gp;
        const Vec3 gf = gp * (1.0 - beta_f) + gn * beta_f;
        grad_f = {gf.x, gf.y, gf.z};
    }
    return ops::convection_diffusion_face_flux<double>(
        dot(u_conv, mesh.farea(f)), gamma_diff, alpha_f, beta_f, phi[static_cast<size_t>(p)], phi_n, grad_f, skew, k_corr, include_corr);
}

inline void execute_fvm_2stage_halo(
    std::vector<RankHaloDomain>& domains, LocalRankComm& comm, const Vec3& u_conv, double gamma_diff,
    std::vector<double>& global_flux_out, std::vector<Vec3>& global_grad_out,
    double& global_reduce_out, int64_t& total_seg2_out, int64_t& total_seg3_out) {
    const int32_t nr = comm.size();
    std::vector<std::vector<double>> phi_r(static_cast<size_t>(nr)), fflux_r(static_cast<size_t>(nr)), res_r(static_cast<size_t>(nr));
    std::vector<std::vector<Vec3>> grad_r(static_cast<size_t>(nr));
    comm.reset_byte_counters();

    // Stage 1: partitioned halo_phi send overlapped with interior grads + Seg 0 + interior Seg 1.
    for (int32_t r = 0; r < nr; ++r) {
        const size_t sr = static_cast<size_t>(r);
        auto& dom = domains[sr];
        phi_r[sr].assign(static_cast<size_t>(dom.layout.n_cells), 0.0);
        grad_r[sr].assign(static_cast<size_t>(dom.layout.n_cells), Vec3{});
        fflux_r[sr].assign(static_cast<size_t>(dom.layout.n_faces), 0.0);
        res_r[sr].assign(static_cast<size_t>(dom.n_owned), 0.0);
        for (int64_t c = 0; c < dom.n_owned; ++c) phi_r[sr][static_cast<size_t>(c)] = eval_test_phi(dom.layout.cell(c));
        for (auto& nb : dom.neighbors) {
            comm.start_send(nb.send_ch_phi);
            const int64_t cnt = static_cast<int64_t>(nb.send_local_phi.size());
            const int32_t np = nb.send_ch_phi.num_partitions;
            for (int32_t pt = 0; pt < np; ++pt) {
                for (int64_t i = (cnt * pt) / np; i < (cnt * (pt + 1)) / np; ++i)
                    nb.send_buf_phi[static_cast<size_t>(i)] = phi_r[sr][static_cast<size_t>(nb.send_local_phi[static_cast<size_t>(i)])];
                comm.pready(nb.send_ch_phi, pt);
            }
        }
        std::atomic<bool> failed{false};
        const int64_t n_own = dom.n_owned, s0_end = dom.layout.split[1];
        #pragma omp parallel for schedule(static) if (n_own > 2048)
        for (int64_t c = 0; c < n_own; ++c) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try { if (!dom.cell_touches_halo[static_cast<size_t>(c)]) grad_r[sr][static_cast<size_t>(c)] = compute_cell_wls_grad(dom, c, phi_r[sr]); }
            catch (...) { failed.store(true, std::memory_order_relaxed); }
        }
        if (failed.load()) throw std::runtime_error("Stage-1 interior grad OpenMP error");
        #pragma omp parallel for schedule(static) if (s0_end > 2048)
        for (int64_t f = 0; f < s0_end; ++f) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try { fflux_r[sr][static_cast<size_t>(f)] = eval_single_face_flux(dom.layout, f, phi_r[sr], grad_r[sr], u_conv, gamma_diff, false); }
            catch (...) { failed.store(true, std::memory_order_relaxed); }
        }
        if (failed.load()) throw std::runtime_error("Stage-1 Seg0 flux OpenMP error");
        for (int64_t f : dom.seg1_interior_faces) fflux_r[sr][static_cast<size_t>(f)] = eval_single_face_flux(dom.layout, f, phi_r[sr], grad_r[sr], u_conv, gamma_diff, true);
    }

    // wait_phi -> boundary-cell grads -> Stage 2 halo_grad (Seg 3 ONLY) overlapped with Seg 2.
    for (int32_t r = 0; r < nr; ++r) {
        const size_t sr = static_cast<size_t>(r);
        auto& dom = domains[sr];
        for (auto& nb : dom.neighbors) {
            comm.wait_recv(nb.recv_ch_phi);
            for (size_t i = 0; i < nb.recv_ghost_phi.size(); ++i) phi_r[sr][static_cast<size_t>(nb.recv_ghost_phi[i])] = nb.recv_buf_phi[i];
        }
        for (int64_t c = 0; c < dom.n_owned; ++c)
            if (dom.cell_touches_halo[static_cast<size_t>(c)]) grad_r[sr][static_cast<size_t>(c)] = compute_cell_wls_grad(dom, c, phi_r[sr]);
        for (auto& nb : dom.neighbors) {
            comm.start_send(nb.send_ch_grad);
            const int64_t cnt = static_cast<int64_t>(nb.send_local_grad.size());
            const int32_t np = nb.send_ch_grad.num_partitions;
            for (int32_t pt = 0; pt < np; ++pt) {
                for (int64_t i = (cnt * pt) / np; i < (cnt * (pt + 1)) / np; ++i) {
                    const Vec3 gc = grad_r[sr][static_cast<size_t>(nb.send_local_grad[static_cast<size_t>(i)])];
                    nb.send_buf_grad[static_cast<size_t>(i) * 3] = gc.x;
                    nb.send_buf_grad[static_cast<size_t>(i) * 3 + 1] = gc.y;
                    nb.send_buf_grad[static_cast<size_t>(i) * 3 + 2] = gc.z;
                }
                comm.pready(nb.send_ch_grad, pt);
            }
        }
        for (int64_t f : dom.seg1_boundary_faces) fflux_r[sr][static_cast<size_t>(f)] = eval_single_face_flux(dom.layout, f, phi_r[sr], grad_r[sr], u_conv, gamma_diff, true);
        for (int64_t f = dom.layout.split[2]; f < dom.layout.split[3]; ++f) fflux_r[sr][static_cast<size_t>(f)] = eval_single_face_flux(dom.layout, f, phi_r[sr], grad_r[sr], u_conv, gamma_diff, false);
    }

    // wait_grad -> Seg 3 fluxes -> Atomic-Free CellFaceCSR gather over owned_cells.
    std::vector<double> rank_partials(static_cast<size_t>(nr), 0.0);
    total_seg2_out = 0; total_seg3_out = 0;
    for (int32_t r = 0; r < nr; ++r) {
        const size_t sr = static_cast<size_t>(r);
        auto& dom = domains[sr];
        for (auto& nb : dom.neighbors) {
            comm.wait_recv(nb.recv_ch_grad);
            for (size_t i = 0; i < nb.recv_ghost_grad.size(); ++i)
                grad_r[sr][static_cast<size_t>(nb.recv_ghost_grad[i])] = {nb.recv_buf_grad[i * 3], nb.recv_buf_grad[i * 3 + 1], nb.recv_buf_grad[i * 3 + 2]};
        }
        for (int64_t f = dom.layout.split[3]; f < dom.layout.split[4]; ++f)
            fflux_r[sr][static_cast<size_t>(f)] = eval_single_face_flux(dom.layout, f, phi_r[sr], grad_r[sr], u_conv, gamma_diff, true);

        std::atomic<bool> failed{false};
        const int64_t n_own = dom.n_owned;
        #pragma omp parallel for schedule(static) if (n_own > 2048)
        for (int64_t c = 0; c < n_own; ++c) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                int64_t r0 = 0, r1 = 0;
                dom.layout.cell_faces.row_bounds(c, r0, r1);
                double acc = 0.0;
                for (int64_t k = r0; k < r1; ++k)
                    acc += static_cast<double>(dom.layout.cell_faces.signs[static_cast<size_t>(k)]) *
                           fflux_r[sr][static_cast<size_t>(dom.layout.cell_faces.faces[static_cast<size_t>(k)])];
                res_r[sr][static_cast<size_t>(c)] = acc;
            } catch (...) { failed.store(true, std::memory_order_relaxed); }
        }
        if (failed.load()) throw std::runtime_error("CellFaceCSR gather OpenMP error");
        rank_partials[sr] = deterministic_tree_reduce(n_own, [&](int64_t c) -> double {
            const double v = res_r[sr][static_cast<size_t>(c)]; return v * v;
        });
        for (int64_t c = 0; c < n_own; ++c) {
            const size_t gc = static_cast<size_t>(dom.local_to_global[static_cast<size_t>(c)]);
            global_flux_out[gc] = res_r[sr][static_cast<size_t>(c)];
            global_grad_out[gc] = grad_r[sr][static_cast<size_t>(c)];
        }
        total_seg2_out += dom.layout.n_seg2();
        total_seg3_out += dom.layout.n_seg3();
    }
    global_reduce_out = comm.allreduce_sum(rank_partials);
}

inline Halo2StageTelemetry verify_halo_2stage_parity(int32_t nx, int32_t ny, int32_t nz, int32_t n_ranks) {
    const GlobalHybridMesh g = build_hybrid_3d_mesh(nx, ny, nz);
    const Vec3 u_conv{1.2, -0.7, 0.4};
    constexpr double kGamma = 0.05;

    LocalRankComm comm1(1), comm_n(n_ranks);
    auto dom1 = build_partitioned_halo_domains(g, std::vector<int32_t>(static_cast<size_t>(g.n_cells), 0), comm1);
    auto dom_n = build_partitioned_halo_domains(g, assign_cartesian_ranks(nx, ny, nz, n_ranks), comm_n);

    std::vector<double> flux1(static_cast<size_t>(g.n_cells)), flux_n(static_cast<size_t>(g.n_cells));
    std::vector<Vec3> grad1(static_cast<size_t>(g.n_cells)), grad_n(static_cast<size_t>(g.n_cells));
    double red1 = 0.0, red_n = 0.0;
    int64_t s2_1 = 0, s3_1 = 0, s2_n = 0, s3_n = 0;
    execute_fvm_2stage_halo(dom1, comm1, u_conv, kGamma, flux1, grad1, red1, s2_1, s3_1);
    execute_fvm_2stage_halo(dom_n, comm_n, u_conv, kGamma, flux_n, grad_n, red_n, s2_n, s3_n);

    Halo2StageTelemetry tel;
    for (int64_t c = 0; c < g.n_cells; ++c) {
        const size_t i = static_cast<size_t>(c);
        tel.max_flux_diff_vs_1rank = std::max(tel.max_flux_diff_vs_1rank, std::abs(flux_n[i] - flux1[i]));
        const Vec3 dg = grad_n[i] - grad1[i];
        tel.max_grad_diff_vs_1rank = std::max(tel.max_grad_diff_vs_1rank, std::max({std::abs(dg.x), std::abs(dg.y), std::abs(dg.z)}));
    }
    tel.deterministic_reduce_diff = std::abs(red_n - red1) / std::max(1.0, std::abs(red1));
    tel.seg2_faces = s2_n; tel.seg3_faces = s3_n;
    tel.halo_bytes_stage1 = comm_n.total_bytes_by_tag(kTagStage1Phi);
    tel.halo_bytes_stage2 = comm_n.total_bytes_by_tag(kTagStage2Grad);
    return tel;
}

}  // namespace cfd_solver::mpi_hpc
