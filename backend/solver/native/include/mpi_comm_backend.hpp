#pragma once

// Compile-Time Dual Communicator Backend for MPI-4.0 / MPI-3.1 & In-Process Multi-Rank.
// References:
//   - Collom et al. (2025), MPI-4.0 Persistent Partitioned Point-to-Point (arXiv:2508.13370)
//   - Deterministic 2-stage tree reduction matching `fvm_mesh_layout.hpp`.

#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef CFD_ENABLE_MPI
#include <mpi.h>
#endif

namespace cfd_solver::mpi_hpc {

#ifdef CFD_ENABLE_MPI
inline constexpr bool kMpiCompiled = true;
#if defined(MPI_VERSION) && (MPI_VERSION >= 4)
inline constexpr bool kMpi4PartitionedCompiled = true;
#else
inline constexpr bool kMpi4PartitionedCompiled = false;
#endif
#else
inline constexpr bool kMpiCompiled = false;
inline constexpr bool kMpi4PartitionedCompiled = false;
#endif

// Deterministic pairwise binary tree reduction across rank-local partial sums.
// Preserves fixed rank-order associativity matching `deterministic_tree_reduce`.
inline double deterministic_rank_tree_sum(const std::vector<double>& rank_partials) {
    if (rank_partials.empty()) return 0.0;
    std::vector<double> work = rank_partials;
    size_t len = work.size();
    while (len > 1) {
        const size_t next_len = (len + 1) / 2;
        for (size_t i = 0; i < next_len; ++i) {
            const size_t i0 = 2 * i;
            const size_t i1 = i0 + 1;
            work[i] = (i1 < len) ? (work[i0] + work[i1]) : work[i0];
        }
        len = next_len;
    }
    return work[0];
}

// Channel key uniquely identifying a directed persistent exchange (src -> dst, tag).
struct ChannelKey {
    int32_t src_rank = 0;
    int32_t dst_rank = 0;
    int32_t tag = 0;

    bool operator==(const ChannelKey& o) const noexcept {
        return src_rank == o.src_rank && dst_rank == o.dst_rank && tag == o.tag;
    }
};

struct ChannelKeyHash {
    size_t operator()(const ChannelKey& k) const noexcept {
        const uint64_t h1 = static_cast<uint64_t>(static_cast<uint32_t>(k.src_rank));
        const uint64_t h2 = static_cast<uint64_t>(static_cast<uint32_t>(k.dst_rank));
        const uint64_t h3 = static_cast<uint64_t>(static_cast<uint32_t>(k.tag));
        return static_cast<size_t>((h1 * 0x9E3779B97F4A7C15ULL) ^ (h2 * 0xBF58476D1CE4E5B9ULL) ^ h3);
    }
};

// Persistent partitioned channel descriptor for in-process multi-rank fabric.
struct LocalMailbox {
    int32_t num_partitions = 1;
    int64_t total_count = 0;
    std::vector<int64_t> part_offsets;  // [num_partitions + 1]
    std::vector<double> staging_buf;
    std::atomic<int32_t> ready_partitions{0};
    std::atomic<uint64_t> epoch{0};
    std::atomic<uint64_t> bytes_transferred{0};

    LocalMailbox() = default;
    LocalMailbox(const LocalMailbox&) = delete;
    LocalMailbox& operator=(const LocalMailbox&) = delete;

    void configure(int32_t n_parts, int64_t count) {
        num_partitions = std::max<int32_t>(1, n_parts);
        total_count = std::max<int64_t>(0, count);
        part_offsets.resize(static_cast<size_t>(num_partitions) + 1, 0);
        for (int32_t p = 0; p < num_partitions; ++p) {
            const int64_t begin = (total_count * p) / num_partitions;
            part_offsets[static_cast<size_t>(p)] = begin;
        }
        part_offsets[static_cast<size_t>(num_partitions)] = total_count;
        staging_buf.assign(static_cast<size_t>(total_count), 0.0);
        ready_partitions.store(0, std::memory_order_relaxed);
    }
};

struct LocalChannelHandle {
    int32_t owner_rank = 0;
    int32_t peer_rank = 0;
    int32_t tag = 0;
    bool is_send = false;
    int32_t num_partitions = 1;
    int64_t total_count = 0;
    double* user_buf = nullptr;
    LocalMailbox* mailbox = nullptr;
};

// Non-blocking multi-slot Allreduce request for Lane A overlap in Stufe 2.
struct LocalIallreduceRequest {
    static constexpr int32_t kMaxSlots = 4;
    int32_t n_slots = 0;
    int32_t n_ranks = 1;
    bool active = false;
    std::array<std::vector<double>, kMaxSlots> per_rank_partials;
    std::array<double, kMaxSlots> reduced{};

    void begin(int32_t ranks, int32_t slots) {
        if (slots <= 0 || slots > kMaxSlots || ranks <= 0) {
            throw std::invalid_argument("invalid LocalIallreduceRequest dimensions");
        }
        n_ranks = ranks;
        n_slots = slots;
        active = true;
        for (int32_t s = 0; s < n_slots; ++s) {
            per_rank_partials[static_cast<size_t>(s)].assign(static_cast<size_t>(n_ranks), 0.0);
            reduced[static_cast<size_t>(s)] = 0.0;
        }
    }

    void contribute(int32_t rank, const double* local_vals) {
        for (int32_t s = 0; s < n_slots; ++s) {
            per_rank_partials[static_cast<size_t>(s)][static_cast<size_t>(rank)] = local_vals[s];
        }
    }

    void complete() {
        if (!active) return;
        for (int32_t s = 0; s < n_slots; ++s) {
            reduced[static_cast<size_t>(s)] =
                deterministic_rank_tree_sum(per_rank_partials[static_cast<size_t>(s)]);
        }
        active = false;
    }

    double result(int32_t slot) const noexcept {
        return reduced[static_cast<size_t>(slot)];
    }
};

// Deterministic In-Process Multi-Rank Communicator (`LocalRankComm`).
// Models real distributed-memory multi-rank execution with isolated per-rank
// send/recv buffers, MPI-4.0 partitioned readiness counters, and deterministic
// 2-stage tree-reduction Allreduce.
class LocalRankComm {
public:
    explicit LocalRankComm(int32_t n_ranks) : n_ranks_(n_ranks) {
        if (n_ranks_ <= 0) {
            throw std::invalid_argument("LocalRankComm requires n_ranks >= 1");
        }
    }

    int32_t size() const noexcept { return n_ranks_; }

    LocalChannelHandle init_psend(
        int32_t src_rank,
        int32_t dst_rank,
        int32_t tag,
        int32_t num_partitions,
        int64_t total_count,
        double* send_buf) {
        LocalMailbox* mb = get_or_create_mailbox(src_rank, dst_rank, tag, num_partitions, total_count);
        LocalChannelHandle h;
        h.owner_rank = src_rank;
        h.peer_rank = dst_rank;
        h.tag = tag;
        h.is_send = true;
        h.num_partitions = mb->num_partitions;
        h.total_count = total_count;
        h.user_buf = send_buf;
        h.mailbox = mb;
        return h;
    }

    LocalChannelHandle init_precv(
        int32_t dst_rank,
        int32_t src_rank,
        int32_t tag,
        int32_t num_partitions,
        int64_t total_count,
        double* recv_buf) {
        LocalMailbox* mb = get_or_create_mailbox(src_rank, dst_rank, tag, num_partitions, total_count);
        LocalChannelHandle h;
        h.owner_rank = dst_rank;
        h.peer_rank = src_rank;
        h.tag = tag;
        h.is_send = false;
        h.num_partitions = mb->num_partitions;
        h.total_count = total_count;
        h.user_buf = recv_buf;
        h.mailbox = mb;
        return h;
    }

    void start_send(const LocalChannelHandle& h) const {
        if (!h.is_send || !h.mailbox) {
            throw std::invalid_argument("start_send called on invalid channel");
        }
        h.mailbox->ready_partitions.store(0, std::memory_order_release);
        h.mailbox->epoch.fetch_add(1, std::memory_order_acq_rel);
    }

    // Mirrors MPI_Pready: publishes partition `part_id` immediately into staging fabric.
    void pready(const LocalChannelHandle& h, int32_t part_id) const {
        if (!h.is_send || !h.mailbox) {
            throw std::invalid_argument("pready called on non-send channel");
        }
        if (part_id < 0 || part_id >= h.mailbox->num_partitions) {
            throw std::out_of_range("pready partition index out of range");
        }
        const int64_t begin = h.mailbox->part_offsets[static_cast<size_t>(part_id)];
        const int64_t end = h.mailbox->part_offsets[static_cast<size_t>(part_id) + 1];
        const int64_t cnt = end - begin;
        if (cnt > 0 && h.user_buf) {
            std::memcpy(
                h.mailbox->staging_buf.data() + begin,
                h.user_buf + begin,
                static_cast<size_t>(cnt) * sizeof(double));
            h.mailbox->bytes_transferred.fetch_add(
                static_cast<uint64_t>(cnt) * sizeof(double),
                std::memory_order_relaxed);
        }
        h.mailbox->ready_partitions.fetch_add(1, std::memory_order_release);
    }

    bool parrived(const LocalChannelHandle& h) const noexcept {
        if (h.is_send || !h.mailbox) return false;
        return h.mailbox->ready_partitions.load(std::memory_order_acquire) >= h.mailbox->num_partitions;
    }

    // Mirrors MPI_Wait on receiver: validates all partitions arrived and unpacks into recv_buf.
    void wait_recv(const LocalChannelHandle& h) const {
        if (h.is_send || !h.mailbox) {
            throw std::invalid_argument("wait_recv called on non-recv channel");
        }
        const int32_t arrived = h.mailbox->ready_partitions.load(std::memory_order_acquire);
        if (arrived < h.mailbox->num_partitions) {
            throw std::runtime_error("wait_recv: incomplete partitioned send detected");
        }
        if (h.total_count > 0 && h.user_buf) {
            std::memcpy(
                h.user_buf,
                h.mailbox->staging_buf.data(),
                static_cast<size_t>(h.total_count) * sizeof(double));
        }
    }

    // Deterministic 2-stage tree reduction matching `deterministic_tree_reduce`.
    // Stage 1: caller passes rank-local partial sums computed via `deterministic_tree_reduce`.
    // Stage 2: fixed binary tree reduction across rank order [0..n_ranks-1].
    double allreduce_sum(const std::vector<double>& rank_partials) const {
        if (static_cast<int32_t>(rank_partials.size()) != n_ranks_) {
            throw std::invalid_argument("allreduce_sum size mismatch with n_ranks");
        }
        return deterministic_rank_tree_sum(rank_partials);
    }

    // Exclusive prefix sum across ranks (exact MPI_Exscan semantics: rank 0 receives 0).
    std::vector<int64_t> exscan_sum_i64(const std::vector<int64_t>& local_vals) const {
        if (static_cast<int32_t>(local_vals.size()) != n_ranks_) {
            throw std::invalid_argument("exscan_sum_i64 size mismatch with n_ranks");
        }
        std::vector<int64_t> out(static_cast<size_t>(n_ranks_), 0);
        int64_t acc = 0;
        for (int32_t r = 0; r < n_ranks_; ++r) {
            out[static_cast<size_t>(r)] = acc;
            acc += local_vals[static_cast<size_t>(r)];
        }
        collective_bytes_.fetch_add(
            static_cast<uint64_t>(n_ranks_) * sizeof(int64_t), std::memory_order_relaxed);
        return out;
    }

    int64_t allreduce_sum_i64(const std::vector<int64_t>& local_vals) const {
        if (static_cast<int32_t>(local_vals.size()) != n_ranks_) {
            throw std::invalid_argument("allreduce_sum_i64 size mismatch with n_ranks");
        }
        int64_t acc = 0;
        for (int64_t v : local_vals) acc += v;
        collective_bytes_.fetch_add(
            static_cast<uint64_t>(n_ranks_) * sizeof(int64_t), std::memory_order_relaxed);
        return acc;
    }

    // Variable-count Alltoallv across ranks: send_by_src_dst[src][dst] -> recv_by_dst[dst].
    template <typename T>
    std::vector<std::vector<T>> alltoallv_buckets(
        const std::vector<std::vector<std::vector<T>>>& send_by_src_dst) const {
        if (static_cast<int32_t>(send_by_src_dst.size()) != n_ranks_) {
            throw std::invalid_argument("alltoallv_buckets src size mismatch");
        }
        std::vector<std::vector<T>> recv_by_dst(static_cast<size_t>(n_ranks_));
        uint64_t bytes = 0;
        for (int32_t src = 0; src < n_ranks_; ++src) {
            if (static_cast<int32_t>(send_by_src_dst[static_cast<size_t>(src)].size()) != n_ranks_) {
                throw std::invalid_argument("alltoallv_buckets dst size mismatch");
            }
            for (int32_t dst = 0; dst < n_ranks_; ++dst) {
                const auto& bucket = send_by_src_dst[static_cast<size_t>(src)][static_cast<size_t>(dst)];
                if (!bucket.empty()) {
                    auto& out = recv_by_dst[static_cast<size_t>(dst)];
                    out.insert(out.end(), bucket.begin(), bucket.end());
                    if (src != dst) {
                        bytes += static_cast<uint64_t>(bucket.size()) * sizeof(T);
                    }
                }
            }
        }
        collective_bytes_.fetch_add(bytes, std::memory_order_relaxed);
        return recv_by_dst;
    }

    uint64_t collective_bytes() const noexcept {
        return collective_bytes_.load(std::memory_order_relaxed);
    }

    uint64_t total_bytes_by_tag(int32_t tag) const noexcept {
        uint64_t total = 0;
        for (const auto& kv : mailboxes_) {
            if (kv.first.tag == tag) {
                total += kv.second->bytes_transferred.load(std::memory_order_relaxed);
            }
        }
        return total;
    }

    void reset_byte_counters() noexcept {
        for (auto& kv : mailboxes_) {
            kv.second->bytes_transferred.store(0, std::memory_order_relaxed);
        }
        collective_bytes_.store(0, std::memory_order_relaxed);
    }

private:
    LocalMailbox* get_or_create_mailbox(
        int32_t src_rank,
        int32_t dst_rank,
        int32_t tag,
        int32_t num_partitions,
        int64_t total_count) {
        const ChannelKey key{src_rank, dst_rank, tag};
        auto it = mailboxes_.find(key);
        if (it == mailboxes_.end()) {
            auto mb = std::make_unique<LocalMailbox>();
            mb->configure(num_partitions, total_count);
            LocalMailbox* raw = mb.get();
            mailboxes_.emplace(key, std::move(mb));
            return raw;
        }
        if (it->second->total_count != total_count) {
            it->second->configure(num_partitions, total_count);
        }
        return it->second.get();
    }

    int32_t n_ranks_ = 1;
    std::unordered_map<ChannelKey, std::unique_ptr<LocalMailbox>, ChannelKeyHash> mailboxes_;
    mutable std::atomic<uint64_t> collective_bytes_{0};
};

#ifdef CFD_ENABLE_MPI
// Real MPI-4.0 Persistent Partitioned Communicator with automatic MPI-3.1 fallback.
class MpiRealComm {
public:
    struct PersistentChannel {
        MPI_Request req = MPI_REQUEST_NULL;
        int32_t peer_rank = -1;
        int32_t tag = 0;
        int32_t num_partitions = 1;
        int64_t part_count = 0;
        bool is_send = false;
        std::atomic<int32_t> local_ready{0};

        PersistentChannel() = default;
        PersistentChannel(const PersistentChannel&) = delete;
        PersistentChannel& operator=(const PersistentChannel&) = delete;
        PersistentChannel(PersistentChannel&& o) noexcept
            : req(o.req),
              peer_rank(o.peer_rank),
              tag(o.tag),
              num_partitions(o.num_partitions),
              part_count(o.part_count),
              is_send(o.is_send),
              local_ready(o.local_ready.load()) {
            o.req = MPI_REQUEST_NULL;
        }
        ~PersistentChannel() {
            if (req != MPI_REQUEST_NULL) {
                MPI_Request_free(&req);
            }
        }
    };

    explicit MpiRealComm(MPI_Comm comm = MPI_COMM_WORLD) : comm_(comm) {
        MPI_Comm_rank(comm_, &rank_);
        MPI_Comm_size(comm_, &size_);
    }

    int32_t rank() const noexcept { return rank_; }
    int32_t size() const noexcept { return size_; }

    PersistentChannel init_psend(
        int32_t dst_rank, int32_t tag, int32_t num_partitions, int64_t total_count, double* buf) const {
        PersistentChannel ch;
        ch.peer_rank = dst_rank;
        ch.tag = tag;
        ch.num_partitions = std::max<int32_t>(1, num_partitions);
        ch.is_send = true;
#if defined(MPI_VERSION) && (MPI_VERSION >= 4)
        const int64_t per_part = (total_count + ch.num_partitions - 1) / ch.num_partitions;
        ch.part_count = per_part;
        MPI_Psend_init(
            buf, ch.num_partitions, static_cast<MPI_Count>(per_part),
            MPI_DOUBLE, dst_rank, tag, comm_, MPI_INFO_NULL, &ch.req);
#else
        ch.part_count = total_count;
        MPI_Send_init(
            buf, static_cast<int>(total_count), MPI_DOUBLE,
            dst_rank, tag, comm_, &ch.req);
#endif
        return ch;
    }

    PersistentChannel init_precv(
        int32_t src_rank, int32_t tag, int32_t num_partitions, int64_t total_count, double* buf) const {
        PersistentChannel ch;
        ch.peer_rank = src_rank;
        ch.tag = tag;
        ch.num_partitions = std::max<int32_t>(1, num_partitions);
        ch.is_send = false;
#if defined(MPI_VERSION) && (MPI_VERSION >= 4)
        const int64_t per_part = (total_count + ch.num_partitions - 1) / ch.num_partitions;
        ch.part_count = per_part;
        MPI_Precv_init(
            buf, ch.num_partitions, static_cast<MPI_Count>(per_part),
            MPI_DOUBLE, src_rank, tag, comm_, MPI_INFO_NULL, &ch.req);
#else
        ch.part_count = total_count;
        MPI_Recv_init(
            buf, static_cast<int>(total_count), MPI_DOUBLE,
            src_rank, tag, comm_, &ch.req);
#endif
        return ch;
    }

    void start(PersistentChannel& ch) const {
        ch.local_ready.store(0, std::memory_order_relaxed);
#if defined(MPI_VERSION) && (MPI_VERSION >= 4)
        MPI_Start(&ch.req);
#else
        if (!ch.is_send) {
            MPI_Start(&ch.req);
        }
#endif
    }

    void pready(PersistentChannel& ch, int32_t part_id) const {
#if defined(MPI_VERSION) && (MPI_VERSION >= 4)
        MPI_Pready(part_id, ch.req);
#else
        (void)part_id;
        if (ch.local_ready.fetch_add(1, std::memory_order_acq_rel) + 1 >= ch.num_partitions) {
            MPI_Start(&ch.req);
        }
#endif
    }

    void wait(PersistentChannel& ch) const {
        MPI_Wait(&ch.req, MPI_STATUS_IGNORE);
    }

    void iallreduce_sum(const double* send_buf, double* recv_buf, int32_t count, MPI_Request* req) const {
        MPI_Iallreduce(send_buf, recv_buf, count, MPI_DOUBLE, MPI_SUM, comm_, req);
    }

    double deterministic_allreduce_sum(double local_partial) const {
        std::vector<double> all_partials(static_cast<size_t>(size_), 0.0);
        MPI_Allgather(&local_partial, 1, MPI_DOUBLE, all_partials.data(), 1, MPI_DOUBLE, comm_);
        return deterministic_rank_tree_sum(all_partials);
    }

    int64_t exscan_sum_i64(int64_t local_val) const {
        int64_t out = 0;
        MPI_Exscan(&local_val, &out, 1, MPI_INT64_T, MPI_SUM, comm_);
        if (rank_ == 0) out = 0;
        return out;
    }

    int64_t allreduce_sum_i64(int64_t local_val) const {
        int64_t out = 0;
        MPI_Allreduce(&local_val, &out, 1, MPI_INT64_T, MPI_SUM, comm_);
        return out;
    }

    template <typename T>
    std::vector<T> allgather_pod_vec(const std::vector<T>& local_buf) const {
        static_assert(std::is_trivially_copyable_v<T>, "POD type required");
        const int send_bytes = static_cast<int>(local_buf.size() * sizeof(T));
        std::vector<int> recv_bytes(static_cast<size_t>(size_), 0);
        MPI_Allgather(&send_bytes, 1, MPI_INT, recv_bytes.data(), 1, MPI_INT, comm_);
        std::vector<int> displs(static_cast<size_t>(size_), 0);
        int total_bytes = 0;
        for (int32_t r = 0; r < size_; ++r) {
            displs[static_cast<size_t>(r)] = total_bytes;
            total_bytes += recv_bytes[static_cast<size_t>(r)];
        }
        std::vector<T> out(static_cast<size_t>(total_bytes) / sizeof(T));
        const void* sptr = local_buf.empty() ? nullptr : static_cast<const void*>(local_buf.data());
        void* rptr = out.empty() ? nullptr : static_cast<void*>(out.data());
        MPI_Allgatherv(sptr, send_bytes, MPI_BYTE, rptr, recv_bytes.data(), displs.data(), MPI_BYTE, comm_);
        return out;
    }

    template <typename T>
    std::vector<T> alltoallv_pod_buckets(const std::vector<std::vector<T>>& send_buckets) const {
        static_assert(std::is_trivially_copyable_v<T>, "POD type required");
        if (static_cast<int32_t>(send_buckets.size()) != size_) {
            throw std::invalid_argument("alltoallv_pod_buckets size mismatch");
        }
        std::vector<int> send_bytes(static_cast<size_t>(size_), 0);
        std::vector<int> sdispls(static_cast<size_t>(size_), 0);
        int total_send = 0;
        for (int32_t r = 0; r < size_; ++r) {
            send_bytes[static_cast<size_t>(r)] = static_cast<int>(send_buckets[static_cast<size_t>(r)].size() * sizeof(T));
            sdispls[static_cast<size_t>(r)] = total_send;
            total_send += send_bytes[static_cast<size_t>(r)];
        }
        std::vector<T> flat_send;
        flat_send.reserve(static_cast<size_t>(total_send) / sizeof(T));
        for (int32_t r = 0; r < size_; ++r) {
            const auto& b = send_buckets[static_cast<size_t>(r)];
            flat_send.insert(flat_send.end(), b.begin(), b.end());
        }
        std::vector<int> recv_bytes(static_cast<size_t>(size_), 0);
        MPI_Alltoall(send_bytes.data(), 1, MPI_INT, recv_bytes.data(), 1, MPI_INT, comm_);
        std::vector<int> rdispls(static_cast<size_t>(size_), 0);
        int total_recv = 0;
        for (int32_t r = 0; r < size_; ++r) {
            rdispls[static_cast<size_t>(r)] = total_recv;
            total_recv += recv_bytes[static_cast<size_t>(r)];
        }
        std::vector<T> flat_recv(static_cast<size_t>(total_recv) / sizeof(T));
        const void* sptr = flat_send.empty() ? nullptr : static_cast<const void*>(flat_send.data());
        void* rptr = flat_recv.empty() ? nullptr : static_cast<void*>(flat_recv.data());
        MPI_Alltoallv(
            sptr, send_bytes.data(), sdispls.data(), MPI_BYTE,
            rptr, recv_bytes.data(), rdispls.data(), MPI_BYTE, comm_);
        return flat_recv;
    }

private:
    MPI_Comm comm_ = MPI_COMM_WORLD;
    int32_t rank_ = 0;
    int32_t size_ = 1;
};
#endif

}  // namespace cfd_solver::mpi_hpc
