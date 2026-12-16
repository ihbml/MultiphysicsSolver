#pragma once

// Stufe 2: 3-Stream Triple-Overlap Krylov (`Pipe-PCG`, `Pipe-BiCGStab`)
// + Low-Sync Forward Gauss-Seidel (FGS) AMG + Coarse-Grid Rank-Agglomeration.
// References: Ekmekcibasi et al. (arXiv:2610.25058), Thomas & D'Ambra (arXiv:2512.09642).

#include "fvm_mesh_layout.hpp"
#include "mpi_comm_backend.hpp"
#include "mpi_halo_plan.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace cfd_solver::mpi_hpc {

inline constexpr int32_t kTagKrylovHalo = 201;
inline constexpr int64_t kCoarseAgglomThreshold = 10000;
inline constexpr int32_t kCoarseFgsSweeps = 24;

struct RankSplitCsr {
    int32_t rank = 0;
    int64_t n_owned = 0, n_halo = 0;
    std::vector<int64_t> local_to_global;
    std::vector<int64_t> in_ptr, in_col, hl_ptr, hl_col;
    std::vector<double> in_val, hl_val, diag, diag_inv;
    struct VecPeer {
        int32_t peer_rank = -1;
        std::vector<int64_t> send_local, recv_ghost;
        std::vector<double> send_buf, recv_buf;
        LocalChannelHandle send_ch, recv_ch;
    };
    std::vector<VecPeer> peers;
};

struct SerialCsr {
    int64_t n_rows = 0;
    std::vector<int64_t> ptr, col;
    std::vector<double> val, diag_inv;
};

struct KrylovAmgTelemetry {
    double final_rel_res = 1.0, max_sol_diff_vs_1rank = 0.0;
    int32_t iters = 0, overlap_lanes = 3;
    int64_t fgs_sweeps = 0;
    bool coarse_agglom_triggered = false;
};

inline void build_distributed_3d_system(
    int32_t nx, int32_t ny, int32_t nz, int32_t n_ranks, bool conv_diff,
    LocalRankComm& comm, std::vector<RankSplitCsr>& mats, std::vector<std::vector<double>>& rhs) {
    const int64_t ng = static_cast<int64_t>(nx) * ny * nz;
    const std::vector<int32_t> owner_rank = assign_cartesian_ranks(nx, ny, nz, n_ranks);
    mats.assign(static_cast<size_t>(n_ranks), RankSplitCsr{});
    rhs.assign(static_cast<size_t>(n_ranks), {});
    std::vector<int64_t> g2l(static_cast<size_t>(ng), -1);
    for (int32_t r = 0; r < n_ranks; ++r) mats[static_cast<size_t>(r)].rank = r;
    for (int64_t gc = 0; gc < ng; ++gc) {
        auto& m = mats[static_cast<size_t>(owner_rank[static_cast<size_t>(gc)])];
        g2l[static_cast<size_t>(gc)] = m.n_owned++;
        m.local_to_global.push_back(gc);
    }

    const double hx = 1.0 / nx, hy = 1.0 / ny, hz = 1.0 / nz, vol = hx * hy * hz;
    const double gamma = conv_diff ? 0.08 : 1.0;
    const double ux = conv_diff ? 1.2 : 0.0, uy = conv_diff ? -0.7 : 0.0, uz = conv_diff ? 0.4 : 0.0;
    auto gid = [&](int32_t i, int32_t j, int32_t k) -> int64_t {
        return (static_cast<int64_t>(k) * ny + j) * nx + i;
    };

    std::vector<std::unordered_map<int64_t, int64_t>> gmap(static_cast<size_t>(n_ranks));
    std::unordered_map<ChannelKey, std::vector<int64_t>, ChannelKeyHash> pair_globals;
    auto get_ghost = [&](int32_t r, int64_t rg, int32_t peer) -> int64_t {
        auto& gm = gmap[static_cast<size_t>(r)];
        auto it = gm.find(rg);
        if (it != gm.end()) return it->second;
        auto& m = mats[static_cast<size_t>(r)];
        const int64_t lid = m.n_owned + m.n_halo++;
        m.local_to_global.push_back(rg);
        gm.emplace(rg, lid);
        pair_globals[ChannelKey{peer, r, 0}].push_back(rg);
        return lid;
    };

    constexpr double kPi = 3.14159265358979323846;
    const int di[6]{-1, 1, 0, 0, 0, 0}, dj[6]{0, 0, -1, 1, 0, 0}, dk[6]{0, 0, 0, 0, -1, 1};
    const double af[6]{hy * hz, hy * hz, hx * hz, hx * hz, hx * hy, hx * hy};
    const double df[6]{hx, hx, hy, hy, hz, hz};
    const double un[6]{-ux, ux, -uy, uy, -uz, uz};

    for (int32_t r = 0; r < n_ranks; ++r) {
        auto& m = mats[static_cast<size_t>(r)];
        m.in_ptr.assign(static_cast<size_t>(m.n_owned) + 1, 0); m.hl_ptr.assign(static_cast<size_t>(m.n_owned) + 1, 0);
        m.diag.assign(static_cast<size_t>(m.n_owned), 0.0); m.diag_inv.assign(static_cast<size_t>(m.n_owned), 1.0);
        rhs[static_cast<size_t>(r)].assign(static_cast<size_t>(m.n_owned), 0.0);
        for (int64_t lc = 0; lc < m.n_owned; ++lc) {
            const int64_t gc = m.local_to_global[static_cast<size_t>(lc)];
            const int32_t i = static_cast<int32_t>(gc % nx), j = static_cast<int32_t>((gc / nx) % ny);
            const int32_t k = static_cast<int32_t>(gc / (static_cast<int64_t>(nx) * ny));
            const double xc = (i + 0.5) * hx, yc = (j + 0.5) * hy, zc = (k + 0.5) * hz;
            rhs[static_cast<size_t>(r)][static_cast<size_t>(lc)] =
                vol * (std::sin(kPi * xc) * std::sin(kPi * yc) * std::sin(kPi * zc) + 0.5 * xc * (1.0 - xc) * yc * (1.0 - yc) + 0.25);
            double dval = 0.0;
            std::vector<std::pair<int64_t, double>> in_e, hl_e;
            for (int d = 0; d < 6; ++d) {
                const int32_t ni = i + di[d], nj = j + dj[d], nk = k + dk[d];
                const double mdot = un[d] * af[d];
                if (ni < 0 || ni >= nx || nj < 0 || nj >= ny || nk < 0 || nk >= nz) {
                    dval += gamma * af[d] / (0.5 * df[d]) + std::max(mdot, 0.0);
                } else {
                    const double dc = gamma * af[d] / df[d], off = -(dc + std::max(-mdot, 0.0));
                    dval += dc + std::max(mdot, 0.0);
                    const int64_t n_g = gid(ni, nj, nk);
                    const int32_t nr = owner_rank[static_cast<size_t>(n_g)];
                    if (nr == r) in_e.emplace_back(g2l[static_cast<size_t>(n_g)], off);
                    else hl_e.emplace_back(get_ghost(r, n_g, nr), off);
                }
            }
            in_e.emplace_back(lc, dval);
            std::sort(in_e.begin(), in_e.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            std::sort(hl_e.begin(), hl_e.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            m.diag[static_cast<size_t>(lc)] = dval; m.diag_inv[static_cast<size_t>(lc)] = 1.0 / dval;
            for (const auto& kv : in_e) { m.in_col.push_back(kv.first); m.in_val.push_back(kv.second); }
            for (const auto& kv : hl_e) { m.hl_col.push_back(kv.first); m.hl_val.push_back(kv.second); }
            m.in_ptr[static_cast<size_t>(lc) + 1] = static_cast<int64_t>(m.in_col.size());
            m.hl_ptr[static_cast<size_t>(lc) + 1] = static_cast<int64_t>(m.hl_col.size());
        }
    }
    for (auto& kv : pair_globals) { std::sort(kv.second.begin(), kv.second.end()); kv.second.erase(std::unique(kv.second.begin(), kv.second.end()), kv.second.end()); }
    for (int32_t r = 0; r < n_ranks; ++r) {
        auto& m = mats[static_cast<size_t>(r)];
        for (int32_t peer = 0; peer < n_ranks; ++peer) {
            if (peer == r) continue;
            auto it_s = pair_globals.find(ChannelKey{r, peer, 0}), it_r = pair_globals.find(ChannelKey{peer, r, 0});
            if (it_s == pair_globals.end() && it_r == pair_globals.end()) continue;
            RankSplitCsr::VecPeer vp; vp.peer_rank = peer;
            if (it_s != pair_globals.end()) for (int64_t gc : it_s->second) vp.send_local.push_back(g2l[static_cast<size_t>(gc)]);
            if (it_r != pair_globals.end()) for (int64_t gc : it_r->second) vp.recv_ghost.push_back(gmap[static_cast<size_t>(r)].at(gc));
            vp.send_buf.assign(vp.send_local.size(), 0.0); vp.recv_buf.assign(vp.recv_ghost.size(), 0.0);
            m.peers.push_back(std::move(vp));
        }
    }
    for (int32_t r = 0; r < n_ranks; ++r)
        for (auto& vp : mats[static_cast<size_t>(r)].peers) {
            vp.send_ch = comm.init_psend(r, vp.peer_rank, kTagKrylovHalo, kDefaultPartitions, static_cast<int64_t>(vp.send_buf.size()), vp.send_buf.data());
            vp.recv_ch = comm.init_precv(r, vp.peer_rank, kTagKrylovHalo, kDefaultPartitions, static_cast<int64_t>(vp.recv_buf.size()), vp.recv_buf.data());
        }
}

// Lane B (halo SpMV + exchange) overlapped with Lane C (interior SpMV).
inline void spmv_split_lanes(
    std::vector<RankSplitCsr>& mats, LocalRankComm& comm,
    std::vector<std::vector<double>>& x_r, std::vector<std::vector<double>>& y_r) {
    const int32_t nr = comm.size();
    for (int32_t r = 0; r < nr; ++r) {
        auto& m = mats[static_cast<size_t>(r)];
        auto& x = x_r[static_cast<size_t>(r)];
        auto& y = y_r[static_cast<size_t>(r)];
        for (auto& vp : m.peers) {
            comm.start_send(vp.send_ch);
            const int64_t cnt = static_cast<int64_t>(vp.send_local.size());
            const int32_t np = vp.send_ch.num_partitions;
            for (int32_t pt = 0; pt < np; ++pt) {
                for (int64_t i = (cnt * pt) / np; i < (cnt * (pt + 1)) / np; ++i)
                    vp.send_buf[static_cast<size_t>(i)] = x[static_cast<size_t>(vp.send_local[static_cast<size_t>(i)])];
                comm.pready(vp.send_ch, pt);
            }
        }
        std::atomic<bool> failed{false};
        const int64_t n_own = m.n_owned;
        #pragma omp parallel for schedule(static) if (n_own > 2048)
        for (int64_t i = 0; i < n_own; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                double sum = 0.0;
                for (int64_t k = m.in_ptr[static_cast<size_t>(i)]; k < m.in_ptr[static_cast<size_t>(i) + 1]; ++k)
                    sum += m.in_val[static_cast<size_t>(k)] * x[static_cast<size_t>(m.in_col[static_cast<size_t>(k)])];
                y[static_cast<size_t>(i)] = sum;
            } catch (...) { failed.store(true, std::memory_order_relaxed); }
        }
        if (failed.load()) throw std::runtime_error("Lane C interior SpMV OpenMP error");
    }
    for (int32_t r = 0; r < nr; ++r) {
        auto& m = mats[static_cast<size_t>(r)];
        auto& x = x_r[static_cast<size_t>(r)];
        auto& y = y_r[static_cast<size_t>(r)];
        for (auto& vp : m.peers) {
            comm.wait_recv(vp.recv_ch);
            for (size_t i = 0; i < vp.recv_ghost.size(); ++i) x[static_cast<size_t>(vp.recv_ghost[i])] = vp.recv_buf[i];
        }
        for (int64_t i = 0; i < m.n_owned; ++i) {
            double sum = 0.0;
            for (int64_t k = m.hl_ptr[static_cast<size_t>(i)]; k < m.hl_ptr[static_cast<size_t>(i) + 1]; ++k)
                sum += m.hl_val[static_cast<size_t>(k)] * x[static_cast<size_t>(m.hl_col[static_cast<size_t>(k)])];
            y[static_cast<size_t>(i)] += sum;
        }
    }
}

// Low-Sync AMG: zero-sync local FGS/BGS smoothers + Coarse-Grid Rank-Agglomeration.
// Guarantees strictly SPD V-cycle M^{-1} when `symmetric_mode == true` across all rank counts.
class LowSyncAmgPrecond {
public:
    bool symmetric_mode = true, coarse_agglom_triggered = false;
    int64_t global_nc = 0, fgs_sweeps_executed = 0;

    void setup(const std::vector<RankSplitCsr>& mats, int32_t nx, int32_t ny, int32_t nz, bool sym) {
        symmetric_mode = sym;
        const int32_t nr = static_cast<int32_t>(mats.size());
        rank_agg_.assign(static_cast<size_t>(nr), {});
        rank_nc_.assign(static_cast<size_t>(nr), 0);
        rank_c_offset_.assign(static_cast<size_t>(nr) + 1, 0);
        std::vector<int64_t> gf2c(static_cast<size_t>(nx) * ny * nz, -1);

        int64_t cursor = 0;
        for (int32_t r = 0; r < nr; ++r) {
            const auto& m = mats[static_cast<size_t>(r)];
            rank_c_offset_[static_cast<size_t>(r)] = cursor;
            rank_agg_[static_cast<size_t>(r)].assign(static_cast<size_t>(m.n_owned), 0);
            std::unordered_map<int64_t, int64_t> kmap;
            for (int64_t lc = 0; lc < m.n_owned; ++lc) {
                const int64_t gc = m.local_to_global[static_cast<size_t>(lc)];
                const int32_t i = static_cast<int32_t>(gc % nx);
                const int32_t j = static_cast<int32_t>((gc / nx) % ny);
                const int32_t k = static_cast<int32_t>(gc / (static_cast<int64_t>(nx) * ny));
                const int64_t ck = (static_cast<int64_t>(k / 2) * ((ny + 1) / 2) + (j / 2)) * ((nx + 1) / 2) + (i / 2);
                auto it = kmap.find(ck);
                const int64_t la = (it == kmap.end()) ? (kmap[ck] = rank_nc_[static_cast<size_t>(r)]++) : it->second;
                rank_agg_[static_cast<size_t>(r)][static_cast<size_t>(lc)] = la;
                gf2c[static_cast<size_t>(gc)] = cursor + la;
            }
            cursor += rank_nc_[static_cast<size_t>(r)];
        }
        rank_c_offset_[static_cast<size_t>(nr)] = cursor;
        global_nc = cursor;
        agglomerate_coarse_level(mats, gf2c);
    }

    void agglomerate_coarse_level(const std::vector<RankSplitCsr>& mats, const std::vector<int64_t>& gf2c) {
        coarse_agglom_triggered = (global_nc > 0 && global_nc < kCoarseAgglomThreshold);
        std::vector<std::unordered_map<int64_t, double>> rows(static_cast<size_t>(global_nc));
        for (const auto& m : mats) {
            for (int64_t i = 0; i < m.n_owned; ++i) {
                const int64_t ci = gf2c[static_cast<size_t>(m.local_to_global[static_cast<size_t>(i)])];
                auto& rmap = rows[static_cast<size_t>(ci)];
                for (int64_t k = m.in_ptr[static_cast<size_t>(i)]; k < m.in_ptr[static_cast<size_t>(i) + 1]; ++k)
                    rmap[gf2c[static_cast<size_t>(m.local_to_global[static_cast<size_t>(m.in_col[static_cast<size_t>(k)])])]] +=
                        m.in_val[static_cast<size_t>(k)];
                for (int64_t k = m.hl_ptr[static_cast<size_t>(i)]; k < m.hl_ptr[static_cast<size_t>(i) + 1]; ++k)
                    rmap[gf2c[static_cast<size_t>(m.local_to_global[static_cast<size_t>(m.hl_col[static_cast<size_t>(k)])])]] +=
                        m.hl_val[static_cast<size_t>(k)];
            }
        }
        ac_.n_rows = global_nc;
        ac_.ptr.assign(static_cast<size_t>(global_nc) + 1, 0);
        ac_.col.clear(); ac_.val.clear();
        ac_.diag_inv.assign(static_cast<size_t>(global_nc), 1.0);
        for (int64_t ci = 0; ci < global_nc; ++ci) {
            std::vector<std::pair<int64_t, double>> ents(rows[static_cast<size_t>(ci)].begin(), rows[static_cast<size_t>(ci)].end());
            std::sort(ents.begin(), ents.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            for (const auto& kv : ents) {
                ac_.col.push_back(kv.first); ac_.val.push_back(kv.second);
                if (kv.first == ci && std::abs(kv.second) > 1e-30) ac_.diag_inv[static_cast<size_t>(ci)] = 1.0 / kv.second;
            }
            ac_.ptr[static_cast<size_t>(ci) + 1] = static_cast<int64_t>(ac_.col.size());
        }
    }

    void apply(std::vector<RankSplitCsr>& mats, LocalRankComm& comm,
               const std::vector<std::vector<double>>& rhs_r, std::vector<std::vector<double>>& out_r) {
        const int32_t nr = comm.size();
        std::vector<std::vector<double>> ax_r(static_cast<size_t>(nr)), res_r(static_cast<size_t>(nr));
        for (int32_t r = 0; r < nr; ++r) {
            const auto& m = mats[static_cast<size_t>(r)];
            out_r[static_cast<size_t>(r)].assign(static_cast<size_t>(m.n_owned + m.n_halo), 0.0);
            ax_r[static_cast<size_t>(r)].assign(static_cast<size_t>(m.n_owned), 0.0);
            res_r[static_cast<size_t>(r)].assign(static_cast<size_t>(m.n_owned), 0.0);
        }

        // 1. Pre-smooth: x_1 = M_1 * b where M_1 = (D + L_in)^{-1} (zero global syncs!).
        for (int32_t r = 0; r < nr; ++r)
            tri_sweep_local(mats[static_cast<size_t>(r)], rhs_r[static_cast<size_t>(r)], out_r[static_cast<size_t>(r)], false);
        ++fgs_sweeps_executed;
        // 2. Residual -> restrict -> agglomerated rank-0 Low-Sync FGS/SGS solve -> prolongate.
        spmv_split_lanes(mats, comm, out_r, ax_r);
        std::vector<double> rc_g(static_cast<size_t>(global_nc), 0.0), ec_g(static_cast<size_t>(global_nc), 0.0);
        for (int32_t r = 0; r < nr; ++r) {
            const int64_t off = rank_c_offset_[static_cast<size_t>(r)];
            const auto& agg = rank_agg_[static_cast<size_t>(r)];
            for (int64_t i = 0; i < mats[static_cast<size_t>(r)].n_owned; ++i)
                rc_g[static_cast<size_t>(off + agg[static_cast<size_t>(i)])] += rhs_r[static_cast<size_t>(r)][static_cast<size_t>(i)] - ax_r[static_cast<size_t>(r)][static_cast<size_t>(i)];
        }
        if (symmetric_mode) {
            for (int32_t s = 0; s < kCoarseFgsSweeps / 2; ++s) { gs_sweep_serial(ac_, rc_g, ec_g, false); gs_sweep_serial(ac_, rc_g, ec_g, true); }
        } else {
            for (int32_t s = 0; s < kCoarseFgsSweeps; ++s) gs_sweep_serial(ac_, rc_g, ec_g, false);
        }
        fgs_sweeps_executed += kCoarseFgsSweeps;
        for (int32_t r = 0; r < nr; ++r) {
            const int64_t off = rank_c_offset_[static_cast<size_t>(r)];
            const auto& agg = rank_agg_[static_cast<size_t>(r)];
            for (int64_t i = 0; i < mats[static_cast<size_t>(r)].n_owned; ++i)
                out_r[static_cast<size_t>(r)][static_cast<size_t>(i)] += ec_g[static_cast<size_t>(off + agg[static_cast<size_t>(i)])];
        }
        // 3. Symmetric Post-smooth: x_3 = x_2 + M_2 (b - A x_2), M_2 = (D + U_in)^{-1} = M_1^T!
        spmv_split_lanes(mats, comm, out_r, ax_r);
        for (int32_t r = 0; r < nr; ++r) {
            const size_t sr = static_cast<size_t>(r);
            const auto& m = mats[sr];
            for (int64_t i = 0; i < m.n_owned; ++i) res_r[sr][static_cast<size_t>(i)] = rhs_r[sr][static_cast<size_t>(i)] - ax_r[sr][static_cast<size_t>(i)];
            std::vector<double> dx(static_cast<size_t>(m.n_owned), 0.0);
            tri_sweep_local(m, res_r[sr], dx, symmetric_mode);
            for (int64_t i = 0; i < m.n_owned; ++i) out_r[sr][static_cast<size_t>(i)] += dx[static_cast<size_t>(i)];
        }
        ++fgs_sweeps_executed;
    }

private:
    // Exact local lower/upper triangular solve (D + L_in) x = b or (D + U_in) x = b.
    static void tri_sweep_local(const RankSplitCsr& m, const std::vector<double>& b, std::vector<double>& x, bool upper) {
        const int64_t n = m.n_owned;
        for (int64_t idx = 0; idx < n; ++idx) {
            const int64_t i = upper ? (n - 1 - idx) : idx;
            double sum = b[static_cast<size_t>(i)];
            for (int64_t k = m.in_ptr[static_cast<size_t>(i)]; k < m.in_ptr[static_cast<size_t>(i) + 1]; ++k) {
                const int64_t j = m.in_col[static_cast<size_t>(k)];
                if ((!upper && j < i) || (upper && j > i)) sum -= m.in_val[static_cast<size_t>(k)] * x[static_cast<size_t>(j)];
            }
            x[static_cast<size_t>(i)] = sum * m.diag_inv[static_cast<size_t>(i)];
        }
    }

    static void gs_sweep_serial(const SerialCsr& a, const std::vector<double>& b, std::vector<double>& x, bool backward) {
        const int64_t n = a.n_rows;
        for (int64_t idx = 0; idx < n; ++idx) {
            const int64_t i = backward ? (n - 1 - idx) : idx;
            double sum = b[static_cast<size_t>(i)];
            for (int64_t k = a.ptr[static_cast<size_t>(i)]; k < a.ptr[static_cast<size_t>(i) + 1]; ++k) {
                const int64_t j = a.col[static_cast<size_t>(k)];
                if (j != i) sum -= a.val[static_cast<size_t>(k)] * x[static_cast<size_t>(j)];
            }
            x[static_cast<size_t>(i)] = sum * a.diag_inv[static_cast<size_t>(i)];
        }
    }

    std::vector<std::vector<int64_t>> rank_agg_;
    std::vector<int64_t> rank_nc_, rank_c_offset_;
    SerialCsr ac_;
};

inline double local_tree_dot(const std::vector<double>& a, const std::vector<double>& b, int64_t n_own) {
    return deterministic_tree_reduce(n_own, [&](int64_t i) -> double {
        return a[static_cast<size_t>(i)] * b[static_cast<size_t>(i)];
    });
}

inline std::vector<std::vector<double>> alloc_rank_vecs(const std::vector<RankSplitCsr>& mats, bool halo) {
    std::vector<std::vector<double>> v(mats.size());
    for (size_t r = 0; r < mats.size(); ++r)
        v[r].assign(static_cast<size_t>(halo ? (mats[r].n_owned + mats[r].n_halo) : mats[r].n_owned), 0.0);
    return v;
}

inline double compute_true_rel_res(
    std::vector<RankSplitCsr>& mats, LocalRankComm& comm,
    const std::vector<std::vector<double>>& rhs_r, std::vector<std::vector<double>>& x_r, double b_norm) {
    const int32_t nr = comm.size();
    auto ax = alloc_rank_vecs(mats, false);
    spmv_split_lanes(mats, comm, x_r, ax);
    LocalIallreduceRequest iall;
    iall.begin(nr, 1);
    for (int32_t r = 0; r < nr; ++r) {
        const size_t sr = static_cast<size_t>(r);
        double rn2 = deterministic_tree_reduce(mats[sr].n_owned, [&](int64_t i) -> double {
            const double d = rhs_r[sr][static_cast<size_t>(i)] - ax[sr][static_cast<size_t>(i)];
            return d * d;
        });
        iall.contribute(r, &rn2);
    }
    iall.complete();
    return std::sqrt(std::max(0.0, iall.result(0))) / b_norm;
}

// Helper: begins Lane A multi-slot non-blocking iallreduce over deterministic local dot products.
inline void begin_dots_2(
    LocalIallreduceRequest& iall, const std::vector<RankSplitCsr>& mats,
    const std::vector<std::vector<double>>& a0, const std::vector<std::vector<double>>& b0,
    const std::vector<std::vector<double>>& a1, const std::vector<std::vector<double>>& b1) {
    const int32_t nr = static_cast<int32_t>(mats.size());
    iall.begin(nr, 2);
    for (int32_t r = 0; r < nr; ++r) {
        const size_t sr = static_cast<size_t>(r);
        const double v[2]{local_tree_dot(a0[sr], b0[sr], mats[sr].n_owned), local_tree_dot(a1[sr], b1[sr], mats[sr].n_owned)};
        iall.contribute(r, v);
    }
}

inline void begin_dots_3(
    LocalIallreduceRequest& iall, const std::vector<RankSplitCsr>& mats,
    const std::vector<std::vector<double>>& a0, const std::vector<std::vector<double>>& b0,
    const std::vector<std::vector<double>>& a1, const std::vector<std::vector<double>>& b1,
    const std::vector<std::vector<double>>& a2, const std::vector<std::vector<double>>& b2) {
    const int32_t nr = static_cast<int32_t>(mats.size());
    iall.begin(nr, 3);
    for (int32_t r = 0; r < nr; ++r) {
        const size_t sr = static_cast<size_t>(r);
        const int64_t no = mats[sr].n_owned;
        const double v[3]{local_tree_dot(a0[sr], b0[sr], no), local_tree_dot(a1[sr], b1[sr], no), local_tree_dot(a2[sr], b2[sr], no)};
        iall.contribute(r, v);
    }
}

// 3-Stream Triple-Overlap Pipe-PCG (Lane A iallreduce, Lane B halo SpMV, Lane C inner SpMV + AMG).
inline KrylovAmgTelemetry solve_pipe_pcg_3lane(
    std::vector<RankSplitCsr>& mats, LocalRankComm& comm, LowSyncAmgPrecond& amg,
    const std::vector<std::vector<double>>& rhs_r, std::vector<std::vector<double>>& x_r,
    double tol = 1e-12, int32_t max_iters = 300) {
    const int32_t nr = comm.size();
    x_r = alloc_rank_vecs(mats, true);
    auto r_v = rhs_r, u_v = alloc_rank_vecs(mats, true), w_v = alloc_rank_vecs(mats, false);
    auto m_v = alloc_rank_vecs(mats, true), n_v = alloc_rank_vecs(mats, false);
    auto p_v = alloc_rank_vecs(mats, false), s_v = alloc_rank_vecs(mats, false);
    auto q_v = alloc_rank_vecs(mats, false), z_v = alloc_rank_vecs(mats, false);

    LocalIallreduceRequest iall;
    begin_dots_2(iall, mats, rhs_r, rhs_r, rhs_r, rhs_r);
    iall.complete();
    const double b_norm = std::max(std::sqrt(std::max(0.0, iall.result(0))), 1e-30);
    amg.apply(mats, comm, r_v, u_v);
    spmv_split_lanes(mats, comm, u_v, w_v);

    double gamma_prev = 1.0, alpha_prev = 1.0;
    KrylovAmgTelemetry tel;
    tel.coarse_agglom_triggered = amg.coarse_agglom_triggered;
    for (int32_t it = 0; it < max_iters; ++it) {
        // Lane A: non-blocking 3-slot iallreduce overlapped with Lane C (AMG) + Lane B/C (SpMV).
        begin_dots_3(iall, mats, r_v, u_v, w_v, u_v, r_v, r_v);
        amg.apply(mats, comm, w_v, m_v);
        spmv_split_lanes(mats, comm, m_v, n_v);
        iall.complete();
        const double gamma = iall.result(0), delta = iall.result(1);
        tel.iters = it;
        if (std::sqrt(std::max(0.0, iall.result(2))) / b_norm <= tol) break;
        const double beta = (it == 0) ? 0.0 : (gamma / gamma_prev);
        const double denom = (it == 0) ? delta : (delta - beta * gamma / alpha_prev);
        if (std::abs(denom) <= 1e-30) break;
        const double alpha = gamma / denom;
        for (int32_t r = 0; r < nr; ++r) {
            const size_t sr = static_cast<size_t>(r);
            for (int64_t i = 0; i < mats[sr].n_owned; ++i) {
                const size_t si = static_cast<size_t>(i);
                z_v[sr][si] = (it == 0) ? n_v[sr][si] : (n_v[sr][si] + beta * z_v[sr][si]);
                q_v[sr][si] = (it == 0) ? m_v[sr][si] : (m_v[sr][si] + beta * q_v[sr][si]);
                s_v[sr][si] = (it == 0) ? w_v[sr][si] : (w_v[sr][si] + beta * s_v[sr][si]);
                p_v[sr][si] = (it == 0) ? u_v[sr][si] : (u_v[sr][si] + beta * p_v[sr][si]);
                x_r[sr][si] += alpha * p_v[sr][si]; r_v[sr][si] -= alpha * s_v[sr][si];
                u_v[sr][si] -= alpha * q_v[sr][si]; w_v[sr][si] -= alpha * z_v[sr][si];
            }
        }
        gamma_prev = gamma; alpha_prev = alpha;
    }
    tel.final_rel_res = compute_true_rel_res(mats, comm, rhs_r, x_r, b_norm);
    tel.fgs_sweeps = amg.fgs_sweeps_executed;
    return tel;
}

// 3-Stream Triple-Overlap Right-Preconditioned Pipe-BiCGStab.
inline KrylovAmgTelemetry solve_pipe_bicgstab_3lane(
    std::vector<RankSplitCsr>& mats, LocalRankComm& comm, LowSyncAmgPrecond& amg,
    const std::vector<std::vector<double>>& rhs_r, std::vector<std::vector<double>>& x_r,
    double tol = 1e-12, int32_t max_iters = 300) {
    const int32_t nr = comm.size();
    auto y_sol = alloc_rank_vecs(mats, false), r_v = rhs_r, p_v = rhs_r;
    const auto rhat = rhs_r;
    auto tmp_m = alloc_rank_vecs(mats, true), w_v = alloc_rank_vecs(mats, false);
    auto t_v = alloc_rank_vecs(mats, false), q_v = alloc_rank_vecs(mats, false);
    auto y_tmp = alloc_rank_vecs(mats, false), v_v = alloc_rank_vecs(mats, false);
    auto apply_op = [&](const std::vector<std::vector<double>>& in, std::vector<std::vector<double>>& out) {
        amg.apply(mats, comm, in, tmp_m); spmv_split_lanes(mats, comm, tmp_m, out);
    };

    LocalIallreduceRequest iall;
    apply_op(r_v, w_v); apply_op(w_v, t_v);
    auto s_v = w_v, z_v = t_v;
    begin_dots_2(iall, mats, rhat, r_v, rhat, w_v);
    iall.complete();
    double rho = iall.result(0), delta = iall.result(1);
    const double b_norm = std::max(std::sqrt(std::max(0.0, rho)), 1e-30);
    double alpha = (std::abs(delta) > 1e-30) ? (rho / delta) : 1.0;

    KrylovAmgTelemetry tel;
    tel.coarse_agglom_triggered = amg.coarse_agglom_triggered;
    for (int32_t it = 0; it < max_iters; ++it) {
        tel.iters = it + 1;
        for (int32_t r = 0; r < nr; ++r) {
            const size_t sr = static_cast<size_t>(r);
            for (int64_t i = 0; i < mats[sr].n_owned; ++i) {
                const size_t si = static_cast<size_t>(i);
                q_v[sr][si] = r_v[sr][si] - alpha * s_v[sr][si];
                y_tmp[sr][si] = w_v[sr][si] - alpha * z_v[sr][si];
            }
        }
        begin_dots_3(iall, mats, q_v, y_tmp, y_tmp, y_tmp, q_v, q_v);
        apply_op(y_tmp, v_v);
        iall.complete();
        if (std::sqrt(std::max(0.0, iall.result(2))) / b_norm <= tol) {
            for (int32_t r = 0; r < nr; ++r)
                for (int64_t i = 0; i < mats[static_cast<size_t>(r)].n_owned; ++i)
                    y_sol[static_cast<size_t>(r)][static_cast<size_t>(i)] += alpha * p_v[static_cast<size_t>(r)][static_cast<size_t>(i)];
            break;
        }
        if (std::abs(iall.result(1)) <= 1e-30) break;
        const double omega = iall.result(0) / iall.result(1);
        for (int32_t r = 0; r < nr; ++r) {
            const size_t sr = static_cast<size_t>(r);
            for (int64_t i = 0; i < mats[sr].n_owned; ++i) {
                const size_t si = static_cast<size_t>(i);
                y_sol[sr][si] += alpha * p_v[sr][si] + omega * q_v[sr][si];
                r_v[sr][si] = q_v[sr][si] - omega * y_tmp[sr][si];
                w_v[sr][si] = y_tmp[sr][si] - omega * v_v[sr][si];
            }
        }
        auto t_prev = t_v;
        iall.begin(nr, 4);
        for (int32_t r = 0; r < nr; ++r) {
            const size_t sr = static_cast<size_t>(r);
            const int64_t no = mats[sr].n_owned;
            const double vals[4]{local_tree_dot(rhat[sr], r_v[sr], no), local_tree_dot(rhat[sr], w_v[sr], no),
                                 local_tree_dot(rhat[sr], z_v[sr], no), local_tree_dot(r_v[sr], r_v[sr], no)};
            iall.contribute(r, vals);
        }
        apply_op(w_v, t_v);
        iall.complete();
        if (std::sqrt(std::max(0.0, iall.result(3))) / b_norm <= tol) break;
        const double rho_n = iall.result(0);
        if (std::abs(rho_n) <= 1e-30 || std::abs(omega) <= 1e-30 || std::abs(alpha) <= 1e-30) break;
        const double beta = (alpha / omega) * (rho_n / rho);
        const double delta_n = iall.result(1) + beta * (delta - omega * iall.result(2));
        if (std::abs(delta_n) <= 1e-30) break;
        const double alpha_n = rho_n / delta_n, w_a = omega / alpha;
        for (int32_t r = 0; r < nr; ++r) {
            const size_t sr = static_cast<size_t>(r);
            for (int64_t i = 0; i < mats[sr].n_owned; ++i) {
                const size_t si = static_cast<size_t>(i);
                p_v[sr][si] = r_v[sr][si] + beta * (p_v[sr][si] - omega * s_v[sr][si]);
                s_v[sr][si] = w_v[sr][si] + beta * (s_v[sr][si] - omega * z_v[sr][si]);
                z_v[sr][si] = t_v[sr][si] + beta * (z_v[sr][si] - w_a * (t_prev[sr][si] - v_v[sr][si]));
            }
        }
        rho = rho_n; delta = delta_n; alpha = alpha_n;
    }
    x_r = alloc_rank_vecs(mats, true);
    amg.apply(mats, comm, y_sol, x_r);
    tel.final_rel_res = compute_true_rel_res(mats, comm, rhs_r, x_r, b_norm);
    tel.fgs_sweeps = amg.fgs_sweeps_executed;
    return tel;
}

inline KrylovAmgTelemetry verify_krylov_amg_parity(
    int32_t nx, int32_t ny, int32_t nz, int32_t n_ranks, bool use_bicgstab) {
    const int64_t ng = static_cast<int64_t>(nx) * ny * nz;
    auto run_for = [&](int32_t nr, std::vector<double>& gsol) -> KrylovAmgTelemetry {
        LocalRankComm comm(nr);
        std::vector<RankSplitCsr> mats;
        std::vector<std::vector<double>> rhs, x_r;
        build_distributed_3d_system(nx, ny, nz, nr, use_bicgstab, comm, mats, rhs);
        LowSyncAmgPrecond amg;
        amg.setup(mats, nx, ny, nz, !use_bicgstab);
        KrylovAmgTelemetry tel = use_bicgstab
            ? solve_pipe_bicgstab_3lane(mats, comm, amg, rhs, x_r, 1e-12, 300)
            : solve_pipe_pcg_3lane(mats, comm, amg, rhs, x_r, 1e-12, 300);
        gsol.assign(static_cast<size_t>(ng), 0.0);
        for (int32_t r = 0; r < nr; ++r) {
            const auto& m = mats[static_cast<size_t>(r)];
            for (int64_t lc = 0; lc < m.n_owned; ++lc)
                gsol[static_cast<size_t>(m.local_to_global[static_cast<size_t>(lc)])] = x_r[static_cast<size_t>(r)][static_cast<size_t>(lc)];
        }
        return tel;
    };

    std::vector<double> sol1, sol_n;
    (void)run_for(1, sol1);
    KrylovAmgTelemetry tel = run_for(n_ranks, sol_n);
    for (int64_t i = 0; i < ng; ++i)
        tel.max_sol_diff_vs_1rank = std::max(tel.max_sol_diff_vs_1rank, std::abs(sol_n[static_cast<size_t>(i)] - sol1[static_cast<size_t>(i)]));
    return tel;
}

}  // namespace cfd_solver::mpi_hpc
