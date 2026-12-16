#pragma once

// Stufe 3 & 4: CPU->GPU Matrix Repartitioning (`MatrixRepartitionMap`),
// Dynamic Topology-Aware Load Rebalancer (`CruxTopologyRebalancer`),
// and GPU-Initiated Communication Doorbell Contract (`GiccDoorbellContract`).
// Refs: Olenik et al. (2510.08536), Liska & Crozier (2608.30080), Shan et al. (2604.22126).

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace cfd_solver::mpi_hpc {

// --- Stufe 4: GICC Doorbell Contract (GPU-Initiated DWQ) ---

enum class GiccTransport : int32_t { None = 0, NvshmemIbgda = 1, RocshmemGda = 2, SlingshotDwq = 3 };
enum class GiccSlotState : uint32_t { Idle = 0, Armed = 1, Rung = 2, Retired = 3 };

struct alignas(64) GiccDoorbellSlot {
    uint64_t dst_addr = 0, src_addr = 0, signal_addr = 0, signal_val = 0;
    uint32_t bytes = 0, peer_rank = 0, epoch = 0;
    uint32_t state = static_cast<uint32_t>(GiccSlotState::Idle);
    uint32_t reserved[4]{0, 0, 0, 0};
};
static_assert(sizeof(GiccDoorbellSlot) == 64, "GiccDoorbellSlot must fit one 64B cache line");

struct GiccDoubleBufferedDwq {
    static constexpr size_t kBankDepth = 32;
    std::array<std::array<GiccDoorbellSlot, kBankDepth>, 2> banks{};
    uint32_t active_bank = 0, current_epoch = 0;

    void arm_slot(size_t idx, uint32_t peer, uint64_t src, uint64_t dst, uint32_t n_bytes) {
        if (idx >= kBankDepth) throw std::out_of_range("DWQ slot index out of bounds");
        auto& s = banks[active_bank][idx];
        s.peer_rank = peer; s.src_addr = src; s.dst_addr = dst; s.bytes = n_bytes;
        s.epoch = current_epoch; s.state = static_cast<uint32_t>(GiccSlotState::Armed);
    }

    void advance_stage_ahead() noexcept {
        for (auto& s : banks[active_bank])
            if (s.state == static_cast<uint32_t>(GiccSlotState::Rung))
                s.state = static_cast<uint32_t>(GiccSlotState::Retired);
        active_bank ^= 1U;
        ++current_epoch;
        for (auto& s : banks[active_bank]) {
            s.epoch = current_epoch;
            s.state = static_cast<uint32_t>(GiccSlotState::Idle);
        }
    }
};

struct GiccCapability {
    bool supported = false;
    bool double_buffered_dwq = true;
    GiccTransport transport = GiccTransport::None;
    int32_t max_dwq_depth = static_cast<int32_t>(GiccDoubleBufferedDwq::kBankDepth);
    const char* status_note = "single-node fallback (NVSHMEM/IBGDA disabled)";
};

class GiccDoorbellContract {
public:
    static GiccCapability probe(int32_t n_nodes = 1) noexcept {
        GiccCapability cap;
#if defined(CFD_ENABLE_NVSHMEM) && defined(CFD_ENABLE_IBGDA)
        if (n_nodes > 1) {
            cap.supported = true;
            cap.transport = GiccTransport::NvshmemIbgda;
            cap.status_note = "NVSHMEM IBGDA GPU-initiated doorbell active";
            return cap;
        }
#else
        (void)n_nodes;
#endif
        return cap;
    }
};

// --- Stufe 3A: CPU -> GPU Matrix Repartitioning (UpdateMap U + Permutation P) ---

struct SparseRankSlice {
    int32_t rank_id = 0;
    int64_t row_begin = 0, row_end = 0;
    std::vector<int64_t> row_ptr, col_global;
    std::vector<double> values;
};

class MatrixRepartitionMap {
public:
    int32_t n_cpu_ranks = 1, n_gpu_ranks = 1;
    int64_t n_global_rows = 0;
    std::vector<int32_t> gpu_of_cpu;
    std::vector<int64_t> perm_old_to_new, perm_new_to_old, gpu_row_offsets;
    std::vector<std::vector<int64_t>> update_map_u;

    std::vector<SparseRankSlice> build(const std::vector<SparseRankSlice>& cpu_mats, int32_t target_gpu_ranks) {
        n_cpu_ranks = static_cast<int32_t>(cpu_mats.size());
        n_gpu_ranks = target_gpu_ranks;
        if (n_cpu_ranks <= 0 || n_gpu_ranks <= 0 || n_gpu_ranks > n_cpu_ranks)
            throw std::invalid_argument("MatrixRepartitionMap requires 1 <= n_gpu_ranks <= n_cpu_ranks");

        n_global_rows = 0;
        for (const auto& cm : cpu_mats) n_global_rows += (cm.row_end - cm.row_begin);
        gpu_of_cpu.resize(static_cast<size_t>(n_cpu_ranks), 0);
        for (int32_t c = 0; c < n_cpu_ranks; ++c) gpu_of_cpu[static_cast<size_t>(c)] = (c * n_gpu_ranks) / n_cpu_ranks;

        perm_old_to_new.assign(static_cast<size_t>(n_global_rows), -1);
        perm_new_to_old.assign(static_cast<size_t>(n_global_rows), -1);
        gpu_row_offsets.assign(static_cast<size_t>(n_gpu_ranks) + 1, 0);

        int64_t cursor = 0;
        for (int32_t g = 0; g < n_gpu_ranks; ++g) {
            gpu_row_offsets[static_cast<size_t>(g)] = cursor;
            for (int32_t c = 0; c < n_cpu_ranks; ++c) {
                if (gpu_of_cpu[static_cast<size_t>(c)] != g) continue;
                for (int64_t r = cpu_mats[static_cast<size_t>(c)].row_begin; r < cpu_mats[static_cast<size_t>(c)].row_end; ++r) {
                    perm_old_to_new[static_cast<size_t>(r)] = cursor;
                    perm_new_to_old[static_cast<size_t>(cursor)] = r;
                    ++cursor;
                }
            }
        }
        gpu_row_offsets[static_cast<size_t>(n_gpu_ranks)] = cursor;

        std::vector<SparseRankSlice> gpu_mats(static_cast<size_t>(n_gpu_ranks));
        update_map_u.assign(static_cast<size_t>(n_cpu_ranks), {});
        for (int32_t g = 0; g < n_gpu_ranks; ++g) {
            auto& gm = gpu_mats[static_cast<size_t>(g)];
            gm.rank_id = g;
            gm.row_begin = gpu_row_offsets[static_cast<size_t>(g)];
            gm.row_end = gpu_row_offsets[static_cast<size_t>(g) + 1];
            gm.row_ptr.assign(static_cast<size_t>(gm.row_end - gm.row_begin) + 1, 0);
            int64_t lrow = 0;
            for (int32_t c = 0; c < n_cpu_ranks; ++c) {
                if (gpu_of_cpu[static_cast<size_t>(c)] != g) continue;
                const auto& cm = cpu_mats[static_cast<size_t>(c)];
                update_map_u[static_cast<size_t>(c)].assign(cm.values.size(), -1);
                for (int64_t lr = 0; lr < cm.row_end - cm.row_begin; ++lr) {
                    const int64_t k0 = cm.row_ptr[static_cast<size_t>(lr)], k1 = cm.row_ptr[static_cast<size_t>(lr) + 1];
                    std::vector<std::pair<int64_t, int64_t>> cs;
                    cs.reserve(static_cast<size_t>(k1 - k0));
                    for (int64_t k = k0; k < k1; ++k)
                        cs.emplace_back(perm_old_to_new[static_cast<size_t>(cm.col_global[static_cast<size_t>(k)])], k);
                    std::sort(cs.begin(), cs.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                    for (const auto& kv : cs) {
                        update_map_u[static_cast<size_t>(c)][static_cast<size_t>(kv.second)] = static_cast<int64_t>(gm.col_global.size());
                        gm.col_global.push_back(kv.first);
                        gm.values.push_back(0.0);
                    }
                    gm.row_ptr[static_cast<size_t>(++lrow)] = static_cast<int64_t>(gm.col_global.size());
                }
            }
        }
        return gpu_mats;
    }

    void stream_coefficients(const std::vector<SparseRankSlice>& cpu_mats, std::vector<SparseRankSlice>& gpu_mats) const {
        for (int32_t c = 0; c < n_cpu_ranks; ++c) {
            const auto& cm = cpu_mats[static_cast<size_t>(c)];
            const auto& umap = update_map_u[static_cast<size_t>(c)];
            auto& gvals = gpu_mats[static_cast<size_t>(gpu_of_cpu[static_cast<size_t>(c)])].values;
            for (size_t k = 0; k < cm.values.size(); ++k) gvals[static_cast<size_t>(umap[k])] = cm.values[k];
        }
    }

    std::vector<double> permute_vec(const std::vector<double>& x_old) const {
        std::vector<double> x_new(x_old.size(), 0.0);
        for (int64_t r = 0; r < n_global_rows; ++r) x_new[static_cast<size_t>(perm_old_to_new[static_cast<size_t>(r)])] = x_old[static_cast<size_t>(r)];
        return x_new;
    }

    std::vector<double> unpermute_vec(const std::vector<double>& y_new) const {
        std::vector<double> y_old(y_new.size(), 0.0);
        for (int64_t r = 0; r < n_global_rows; ++r) y_old[static_cast<size_t>(perm_new_to_old[static_cast<size_t>(r)])] = y_new[static_cast<size_t>(r)];
        return y_old;
    }

    static std::vector<double> distributed_spmv(const std::vector<SparseRankSlice>& slices, const std::vector<double>& x) {
        int64_t nt = 0;
        for (const auto& s : slices) nt = std::max(nt, s.row_end);
        std::vector<double> y(static_cast<size_t>(nt), 0.0);
        for (const auto& s : slices) {
            const int64_t n_loc = s.row_end - s.row_begin;
            std::atomic<bool> failed{false};
            #pragma omp parallel for schedule(static) if (n_loc > 2048)
            for (int64_t lr = 0; lr < n_loc; ++lr) {
                if (failed.load(std::memory_order_relaxed)) continue;
                try {
                    double acc = 0.0;
                    for (int64_t k = s.row_ptr[static_cast<size_t>(lr)]; k < s.row_ptr[static_cast<size_t>(lr) + 1]; ++k)
                        acc += s.values[static_cast<size_t>(k)] * x[static_cast<size_t>(s.col_global[static_cast<size_t>(k)])];
                    y[static_cast<size_t>(s.row_begin + lr)] = acc;
                } catch (...) { failed.store(true, std::memory_order_relaxed); }
            }
            if (failed.load()) throw std::runtime_error("distributed_spmv OpenMP error");
        }
        return y;
    }
};

// --- Stufe 3B: Dynamic Topology-Aware Load Rebalancer (`CruxTopologyRebalancer`) ---

struct CruxResult {
    double imbalance_before = 1.0, imbalance_after = 1.0;
    double edge_cut_before = 0.0, edge_cut_after = 0.0;
    std::vector<int32_t> new_rank_of_cell;
};

class CruxTopologyRebalancer {
public:
    static uint32_t expand_bits_10(uint32_t v) noexcept {
        v = (v * 0x00010001U) & 0xFF0000FFU;
        v = (v * 0x00000101U) & 0x0F00F00FU;
        v = (v * 0x00000011U) & 0xC30C30C3U;
        return (v * 0x00000005U) & 0x49249249U;
    }

    static uint32_t morton3d(uint32_t x, uint32_t y, uint32_t z) noexcept {
        return (expand_bits_10(x & 1023U) << 2U) | (expand_bits_10(y & 1023U) << 1U) | expand_bits_10(z & 1023U);
    }

    static double hop_penalty(int32_t r1, int32_t r2, int32_t rpn) noexcept {
        if (r1 == r2) return 0.0;
        return ((r1 / rpn) == (r2 / rpn)) ? 1.0 : 4.0;
    }

    static double compute_imbalance(const std::vector<int32_t>& part, const std::vector<double>& w, int32_t nr) {
        std::vector<double> load(static_cast<size_t>(nr), 0.0);
        double total = 0.0;
        for (size_t i = 0; i < part.size(); ++i) { load[static_cast<size_t>(part[i])] += w[i]; total += w[i]; }
        const double mean = total / static_cast<double>(std::max<int32_t>(1, nr));
        if (mean <= 1e-30) return 1.0;
        double mx = 0.0;
        for (double l : load) mx = std::max(mx, l);
        return mx / mean;
    }

    static double compute_topology_edge_cut(
        const std::vector<int32_t>& part, const std::vector<int64_t>& aptr, const std::vector<int64_t>& acol, int32_t rpn) {
        double cut = 0.0;
        for (int64_t u = 0; u < static_cast<int64_t>(part.size()); ++u) {
            const int32_t ru = part[static_cast<size_t>(u)];
            for (int64_t k = aptr[static_cast<size_t>(u)]; k < aptr[static_cast<size_t>(u) + 1]; ++k) {
                const int64_t v = acol[static_cast<size_t>(k)];
                if (u < v && ru != part[static_cast<size_t>(v)]) cut += hop_penalty(ru, part[static_cast<size_t>(v)], rpn);
            }
        }
        return cut;
    }

    static CruxResult rebalance(
        int32_t n_cells, int32_t n_ranks, const std::vector<std::array<int32_t, 3>>& coords,
        const std::vector<int64_t>& aptr, const std::vector<int64_t>& acol,
        const std::vector<double>& weights, const std::vector<int32_t>& init_part) {
        if (n_cells <= 0 || n_ranks <= 0) throw std::invalid_argument("invalid CRUX dims");
        const int32_t rpn = std::max<int32_t>(1, (n_ranks >= 4) ? (n_ranks / 2) : n_ranks);
        CruxResult res;
        res.imbalance_before = compute_imbalance(init_part, weights, n_ranks);
        res.edge_cut_before = compute_topology_edge_cut(init_part, aptr, acol, rpn);
        if (n_ranks == 1) {
            res.new_rank_of_cell = init_part;
            res.imbalance_after = res.imbalance_before;
            res.edge_cut_after = res.edge_cut_before;
            return res;
        }

        // Pass 1: 3D Morton-SFC weighted prefix cuts.
        std::vector<std::pair<uint32_t, int32_t>> order(static_cast<size_t>(n_cells));
        double total_w = 0.0;
        for (int32_t c = 0; c < n_cells; ++c) {
            const auto& p = coords[static_cast<size_t>(c)];
            order[static_cast<size_t>(c)] = {morton3d(static_cast<uint32_t>(p[0]), static_cast<uint32_t>(p[1]), static_cast<uint32_t>(p[2])), c};
            total_w += weights[static_cast<size_t>(c)];
        }
        std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.first < b.first; });

        const double target = total_w / static_cast<double>(n_ranks);
        std::vector<int32_t> part(static_cast<size_t>(n_cells), 0);
        std::vector<double> load(static_cast<size_t>(n_ranks), 0.0);
        double cum = 0.0; int32_t cr = 0;
        for (const auto& kv : order) {
            const double wc = weights[static_cast<size_t>(kv.second)];
            if (cr + 1 < n_ranks && (cum + 0.5 * wc) >= target * static_cast<double>(cr + 1)) ++cr;
            part[static_cast<size_t>(kv.second)] = cr;
            load[static_cast<size_t>(cr)] += wc;
            cum += wc;
        }

        // Pass 2: Topology-aware boundary refinement (minimizes hop-weighted edge-cut + load spread).
        const double max_load = target * 1.05;
        for (int pass = 0; pass < 8; ++pass) {
            bool moved = false;
            for (int32_t u = 0; u < n_cells; ++u) {
                const int32_t ru = part[static_cast<size_t>(u)];
                const double wu = weights[static_cast<size_t>(u)];
                const int64_t k0 = aptr[static_cast<size_t>(u)], k1 = aptr[static_cast<size_t>(u) + 1];
                double cur_cut = 0.0;
                std::array<int32_t, 8> cands{}; int32_t nc = 0;
                for (int64_t k = k0; k < k1; ++k) {
                    const int32_t rv = part[static_cast<size_t>(acol[static_cast<size_t>(k)])];
                    if (rv != ru) {
                        cur_cut += hop_penalty(ru, rv, rpn);
                        if (std::find(cands.begin(), cands.begin() + nc, rv) == cands.begin() + nc && nc < 8)
                            cands[static_cast<size_t>(nc++)] = rv;
                    }
                }
                if (nc == 0) continue;
                int32_t best_r = ru; double best_sc = 0.0;
                for (int32_t ci = 0; ci < nc; ++ci) {
                    const int32_t cand = cands[static_cast<size_t>(ci)];
                    const double lc = load[static_cast<size_t>(cand)] + wu, lu = load[static_cast<size_t>(ru)] - wu;
                    const bool helps = (load[static_cast<size_t>(ru)] > max_load && lc < load[static_cast<size_t>(ru)]);
                    if ((!helps && lc > max_load) || lu <= 0.0) continue;
                    double ncut = 0.0;
                    for (int64_t k = k0; k < k1; ++k) {
                        const int32_t rv = part[static_cast<size_t>(acol[static_cast<size_t>(k)])];
                        if (rv != cand) ncut += hop_penalty(cand, rv, rpn);
                    }
                    const double vb = (load[static_cast<size_t>(ru)] - target) * (load[static_cast<size_t>(ru)] - target) +
                                      (load[static_cast<size_t>(cand)] - target) * (load[static_cast<size_t>(cand)] - target);
                    const double va = (lu - target) * (lu - target) + (lc - target) * (lc - target);
                    const double sc = (cur_cut - ncut) + 3.0 * (vb - va) / std::max(1.0, target * target);
                    if (sc > best_sc + 1e-9) { best_sc = sc; best_r = cand; }
                }
                if (best_r != ru) {
                    part[static_cast<size_t>(u)] = best_r;
                    load[static_cast<size_t>(ru)] -= wu; load[static_cast<size_t>(best_r)] += wu;
                    moved = true;
                }
            }
            if (!moved) break;
        }

        // Pass 3: Topology rank-to-node remapping for intra-node NVLink affinity.
        if (n_ranks >= 4) {
            std::vector<int32_t> rmap(static_cast<size_t>(n_ranks));
            std::iota(rmap.begin(), rmap.end(), 0);
            std::vector<double> pw(static_cast<size_t>(n_ranks) * n_ranks, 0.0);
            for (int32_t u = 0; u < n_cells; ++u) {
                const int32_t ru = part[static_cast<size_t>(u)];
                for (int64_t k = aptr[static_cast<size_t>(u)]; k < aptr[static_cast<size_t>(u) + 1]; ++k) {
                    const int64_t v = acol[static_cast<size_t>(k)];
                    if (u < v && ru != part[static_cast<size_t>(v)]) {
                        const int32_t rv = part[static_cast<size_t>(v)];
                        pw[static_cast<size_t>(ru) * n_ranks + rv] += 1.0;
                        pw[static_cast<size_t>(rv) * n_ranks + ru] += 1.0;
                    }
                }
            }
            auto eval_m = [&](const std::vector<int32_t>& mp) {
                double c = 0.0;
                for (int32_t a = 0; a < n_ranks; ++a)
                    for (int32_t b = a + 1; b < n_ranks; ++b)
                        c += pw[static_cast<size_t>(a) * n_ranks + b] * hop_penalty(mp[static_cast<size_t>(a)], mp[static_cast<size_t>(b)], rpn);
                return c;
            };
            double cc = eval_m(rmap);
            for (int32_t a = 0; a < n_ranks; ++a) {
                for (int32_t b = a + 1; b < n_ranks; ++b) {
                    std::swap(rmap[static_cast<size_t>(a)], rmap[static_cast<size_t>(b)]);
                    const double nc = eval_m(rmap);
                    if (nc < cc - 1e-9) cc = nc;
                    else std::swap(rmap[static_cast<size_t>(a)], rmap[static_cast<size_t>(b)]);
                }
            }
            for (int32_t u = 0; u < n_cells; ++u) part[static_cast<size_t>(u)] = rmap[static_cast<size_t>(part[static_cast<size_t>(u)])];
        }

        res.new_rank_of_cell = std::move(part);
        res.imbalance_after = compute_imbalance(res.new_rank_of_cell, weights, n_ranks);
        res.edge_cut_after = compute_topology_edge_cut(res.new_rank_of_cell, aptr, acol, rpn);
        return res;
    }
};

struct RepartitionCruxTelemetry {
    double repartition_spmv_rel_err = 0.0;
    double imbalance_before = 1.0, imbalance_after = 1.0;
    double edge_cut_before = 0.0, edge_cut_after = 0.0;
    bool gicc_supported = false;
    int64_t mapped_rows = 0;
};

inline RepartitionCruxTelemetry verify_repartition_crux_and_gicc(
    int32_t n_cells, int32_t n_cpu_ranks, int32_t n_gpu_ranks) {
    if (n_cells < 16 || n_cpu_ranks <= 0 || n_gpu_ranks <= 0 || n_gpu_ranks > n_cpu_ranks)
        throw std::invalid_argument("invalid parameters for verify_repartition_crux_and_gicc");

    const int32_t nx = std::max<int32_t>(2, static_cast<int32_t>(std::ceil(std::cbrt(static_cast<double>(n_cells)))));
    const int32_t ny = nx;
    std::vector<std::array<int32_t, 3>> coords(static_cast<size_t>(n_cells));
    for (int32_t c = 0; c < n_cells; ++c) coords[static_cast<size_t>(c)] = {c % nx, (c / nx) % ny, c / (nx * ny)};
    const int32_t nz = coords.back()[2] + 1;

    std::vector<int64_t> aptr(static_cast<size_t>(n_cells) + 1, 0), acol;
    acol.reserve(static_cast<size_t>(n_cells) * 6);
    const int d6[6][3]{{-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}};
    for (int32_t c = 0; c < n_cells; ++c) {
        const auto [i, j, k] = coords[static_cast<size_t>(c)];
        for (int d = 0; d < 6; ++d) {
            const int32_t ni = i + d6[d][0], nj = j + d6[d][1], nk = k + d6[d][2];
            if (ni >= 0 && ni < nx && nj >= 0 && nj < ny && nk >= 0 && nk < nz) {
                const int32_t nb = (nk * ny + nj) * nx + ni;
                if (nb < n_cells) acol.push_back(nb);
            }
        }
        aptr[static_cast<size_t>(c) + 1] = static_cast<int64_t>(acol.size());
    }

    std::vector<SparseRankSlice> cpu_mats(static_cast<size_t>(n_cpu_ranks));
    for (int32_t c = 0; c < n_cpu_ranks; ++c) {
        auto& s = cpu_mats[static_cast<size_t>(c)];
        s.rank_id = c;
        s.row_begin = (static_cast<int64_t>(n_cells) * c) / n_cpu_ranks;
        s.row_end = (static_cast<int64_t>(n_cells) * (c + 1)) / n_cpu_ranks;
        s.row_ptr.assign(static_cast<size_t>(s.row_end - s.row_begin) + 1, 0);
        for (int64_t lr = 0; lr < s.row_end - s.row_begin; ++lr) {
            const int64_t row = s.row_begin + lr;
            double diag = 1.5;
            for (int64_t k = aptr[static_cast<size_t>(row)]; k < aptr[static_cast<size_t>(row) + 1]; ++k) {
                const int64_t nb = acol[static_cast<size_t>(k)];
                const double off = -0.25 * (1.0 + 0.05 * static_cast<double>((row + nb) % 7));
                s.col_global.push_back(nb); s.values.push_back(off); diag -= off;
            }
            s.col_global.push_back(row); s.values.push_back(diag);
            s.row_ptr[static_cast<size_t>(lr) + 1] = static_cast<int64_t>(s.col_global.size());
        }
    }

    MatrixRepartitionMap rmap;
    auto gpu_mats = rmap.build(cpu_mats, n_gpu_ranks);
    rmap.stream_coefficients(cpu_mats, gpu_mats);

    std::vector<double> x_cpu(static_cast<size_t>(n_cells), 0.0);
    for (int32_t i = 0; i < n_cells; ++i) x_cpu[static_cast<size_t>(i)] = std::sin(0.13 * (i + 1)) + 0.3 * std::cos(0.07 * i);
    const auto y_cpu = MatrixRepartitionMap::distributed_spmv(cpu_mats, x_cpu);
    const auto y_gpu = rmap.unpermute_vec(MatrixRepartitionMap::distributed_spmv(gpu_mats, rmap.permute_vec(x_cpu)));

    double err2 = 0.0, ref2 = 0.0;
    for (int32_t i = 0; i < n_cells; ++i) {
        const double d = y_gpu[static_cast<size_t>(i)] - y_cpu[static_cast<size_t>(i)];
        err2 += d * d; ref2 += y_cpu[static_cast<size_t>(i)] * y_cpu[static_cast<size_t>(i)];
    }

    const int32_t crux_ranks = std::max<int32_t>(2, n_cpu_ranks);
    std::vector<double> weights(static_cast<size_t>(n_cells), 1.0);
    std::vector<int32_t> init_part(static_cast<size_t>(n_cells), 0);
    for (int32_t c = 0; c < n_cells; ++c) {
        init_part[static_cast<size_t>(c)] = std::min<int32_t>(crux_ranks - 1, static_cast<int32_t>((static_cast<int64_t>(c) * crux_ranks) / n_cells));
        const double fx = static_cast<double>(coords[static_cast<size_t>(c)][0]) / nx;
        const double fy = static_cast<double>(coords[static_cast<size_t>(c)][1]) / ny;
        const double fz = static_cast<double>(coords[static_cast<size_t>(c)][2]) / std::max(1, nz);
        if (fx < 0.45 && fy < 0.50 && fz < 0.55) weights[static_cast<size_t>(c)] = 10.0 + 4.0 * std::exp(-3.0 * (fx * fx + fy * fy + fz * fz));
    }
    const CruxResult crux = CruxTopologyRebalancer::rebalance(n_cells, crux_ranks, coords, aptr, acol, weights, init_part);
    const GiccCapability gicc = GiccDoorbellContract::probe(1);
    GiccDoubleBufferedDwq dwq;
    dwq.arm_slot(0, 0, 0x1000, 0x2000, 4096);
    dwq.advance_stage_ahead();

    return {std::sqrt(err2) / std::max(1.0, std::sqrt(ref2)), crux.imbalance_before, crux.imbalance_after,
            crux.edge_cut_before, crux.edge_cut_after, gicc.supported, rmap.n_global_rows};
}

}  // namespace cfd_solver::mpi_hpc
