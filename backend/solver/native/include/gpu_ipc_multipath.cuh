#pragma once

/* Zero-Copy GPU-to-GPU IPC Handle Export & Multi-Path CUDA Graph Primitives.
 *
 * Ref: Sojoodi et al. (2026), "Multi-Path GPU-IPC with CUDA Graphs",
 *      arXiv:2604.22228v2, and literature_survey_2026.md Section 12.3.
 *
 * Constraints:
 *  - Zero `std::` inside `__device__` / `__host__ __device__` functions.
 *  - CUDA 12.9 + MSVC 18 C++17 compatible; single-GPU `sm_61` WDDM fallback.
 *  - 256-byte device buffer alignment for Vulkan/DX12/wgpu external memory.
 */

#include <cuda_runtime.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#if defined(_WIN32)
  #include <process.h>
#else
  #include <unistd.h>
#endif

#if defined(__CUDACC__)
  #define GPU_IPC_HD __host__ __device__ __forceinline__
#else
  #define GPU_IPC_HD inline
#endif

namespace cfd_solver {
namespace gpu_ipc {

static constexpr size_t kGpuIpcAlignmentBytes = 256;
static constexpr size_t kGpuIpcHandleBytes = 64;
static constexpr int32_t kGpuIpcMaxPaths = 4;

enum GpuIpcHandleKind : uint32_t {
    GPU_IPC_HANDLE_NONE = 0,
    GPU_IPC_HANDLE_CUDA_IPC_64B = 1,
    GPU_IPC_HANDLE_WIN32_HANDLE = 2,
    GPU_IPC_HANDLE_POSIX_FD = 3,
};

/* Deterministic 64-byte external-memory handle descriptor used when
 * cudaIpcGetMemHandle is unavailable (e.g. Windows WDDM GeForce driver)
 * to hand off device LUID/UUID, 256B-aligned pointer, size, and PID to
 * wgpu/Vulkan/DX12 external-memory importers.
 */
#pragma pack(push, 1)
struct GpuIpcPlatformHandle64 {
    char magic[8];           /* "CFDGIPC1" */
    uint32_t handle_kind;    /* GpuIpcHandleKind */
    uint32_t device_id;      /* CUDA device ordinal */
    uint32_t cc_major;       /* Compute capability major */
    uint32_t cc_minor;       /* Compute capability minor */
    uint64_t device_ptr;     /* 256B-aligned raw device address */
    uint64_t byte_size;      /* Exported buffer byte size */
    uint32_t alignment_bytes;/* 256 */
    uint32_t owner_pid;      /* Exporting OS process ID */
    uint8_t gpu_uuid[16];    /* cudaDeviceProp::uuid.bytes */
};
#pragma pack(pop)

static_assert(sizeof(GpuIpcPlatformHandle64) == kGpuIpcHandleBytes,
              "GpuIpcPlatformHandle64 must be exactly 64 bytes");
static_assert(sizeof(cudaIpcMemHandle_t) == kGpuIpcHandleBytes,
              "cudaIpcMemHandle_t must be 64 bytes");

/* Pure device-safe affine chunk verification transform (zero std::). */
GPU_IPC_HD double gpu_ipc_chunk_op(double x, double scale, double bias) {
    return fma(x, scale, bias);
}

/* Pure device-safe synthetic test value generator (zero std::). */
GPU_IPC_HD double gpu_ipc_test_pattern(int32_t idx) {
    const double t = static_cast<double>(idx) * 0.0009765625; /* 1/1024 exact */
    return 101325.0 + 12.5 * sin(t) - 3.25 * cos(0.5 * t);
}

/* Pure device-safe absolute difference (zero std::). */
GPU_IPC_HD double gpu_ipc_abs_diff(double a, double b) {
    return fabs(a - b);
}

inline uint32_t current_process_id() {
#if defined(_WIN32)
    return static_cast<uint32_t>(_getpid());
#else
    return static_cast<uint32_t>(getpid());
#endif
}

inline size_t align_up_256(size_t n_bytes) {
    const size_t mask = kGpuIpcAlignmentBytes - 1;
    return (n_bytes + mask) & ~mask;
}

/* RAII wrapper for a 256B-aligned GPU device buffer with CUDA-IPC and
 * Win32/POSIX platform handle metadata export.
 */
class GpuIpcBufferExport {
public:
    GpuIpcBufferExport() = default;
    ~GpuIpcBufferExport() { release(); }

    GpuIpcBufferExport(const GpuIpcBufferExport&) = delete;
    GpuIpcBufferExport& operator=(const GpuIpcBufferExport&) = delete;

    bool allocate_and_export(size_t requested_bytes, int device_id) {
        release();
        if (requested_bytes == 0) {
            return false;
        }
        device_id_ = device_id;
        aligned_bytes_ = align_up_256(requested_bytes);

        cudaError_t err = cudaSetDevice(device_id_);
        if (err != cudaSuccess) {
            return false;
        }

        err = cudaMalloc(&dev_ptr_, aligned_bytes_);
        if (err != cudaSuccess || dev_ptr_ == nullptr) {
            dev_ptr_ = nullptr;
            aligned_bytes_ = 0;
            return false;
        }

        /* CUDA guarantees >=256B alignment for cudaMalloc; assert defensively. */
        if ((reinterpret_cast<uintptr_t>(dev_ptr_) & (kGpuIpcAlignmentBytes - 1)) != 0) {
            release();
            return false;
        }

        cudaDeviceProp prop{};
        if (cudaGetDeviceProperties(&prop, device_id_) != cudaSuccess) {
            release();
            return false;
        }
        cc_major_ = prop.major;
        cc_minor_ = prop.minor;

        /* Primary path: native 64-byte cudaIpcMemHandle_t (Linux & Win TCC). */
        cudaIpcMemHandle_t raw_ipc{};
        err = cudaIpcGetMemHandle(&raw_ipc, dev_ptr_);
        if (err == cudaSuccess) {
            memcpy(handle_bytes_, &raw_ipc, kGpuIpcHandleBytes);
            handle_kind_ = GPU_IPC_HANDLE_CUDA_IPC_64B;
            exported_ = true;
            native_cuda_ipc_ = true;
            return true;
        }

        /* Clear non-fatal WDDM unsupported error and emit structured 64-byte
         * platform metadata descriptor (WIN32_HANDLE / POSIX_FD) for wgpu/DX12/Vulkan.
         */
        (void)cudaGetLastError();
        GpuIpcPlatformHandle64 meta{};
        memcpy(meta.magic, "CFDGIPC1", 8);
#if defined(_WIN32)
        meta.handle_kind = GPU_IPC_HANDLE_WIN32_HANDLE;
#else
        meta.handle_kind = GPU_IPC_HANDLE_POSIX_FD;
#endif
        meta.device_id = static_cast<uint32_t>(device_id_);
        meta.cc_major = static_cast<uint32_t>(prop.major);
        meta.cc_minor = static_cast<uint32_t>(prop.minor);
        meta.device_ptr = static_cast<uint64_t>(reinterpret_cast<uintptr_t>(dev_ptr_));
        meta.byte_size = static_cast<uint64_t>(aligned_bytes_);
        meta.alignment_bytes = static_cast<uint32_t>(kGpuIpcAlignmentBytes);
        meta.owner_pid = current_process_id();
        memcpy(meta.gpu_uuid, prop.uuid.bytes, 16);

        memcpy(handle_bytes_, &meta, kGpuIpcHandleBytes);
        handle_kind_ = static_cast<GpuIpcHandleKind>(meta.handle_kind);
        exported_ = true;
        native_cuda_ipc_ = false;
        return true;
    }

    void release() {
        if (dev_ptr_ != nullptr) {
            cudaFree(dev_ptr_);
            dev_ptr_ = nullptr;
        }
        aligned_bytes_ = 0;
        exported_ = false;
        native_cuda_ipc_ = false;
        handle_kind_ = GPU_IPC_HANDLE_NONE;
        memset(handle_bytes_, 0, kGpuIpcHandleBytes);
    }

    void* device_ptr() const { return dev_ptr_; }
    double* device_f64() const { return static_cast<double*>(dev_ptr_); }
    size_t aligned_bytes() const { return aligned_bytes_; }
    bool is_exported() const { return exported_; }
    bool is_native_cuda_ipc() const { return native_cuda_ipc_; }
    GpuIpcHandleKind handle_kind() const { return handle_kind_; }
    int cc_major() const { return cc_major_; }
    int cc_minor() const { return cc_minor_; }

    void copy_handle_bytes(uint8_t* out64) const {
        if (out64 != nullptr) {
            memcpy(out64, handle_bytes_, kGpuIpcHandleBytes);
        }
    }

private:
    void* dev_ptr_ = nullptr;
    size_t aligned_bytes_ = 0;
    int device_id_ = 0;
    int cc_major_ = 0;
    int cc_minor_ = 0;
    bool exported_ = false;
    bool native_cuda_ipc_ = false;
    GpuIpcHandleKind handle_kind_ = GPU_IPC_HANDLE_NONE;
    uint8_t handle_bytes_[kGpuIpcHandleBytes] = {};
};

/* RAII wrapper for pinned host memory (page-locked for async DMA overlap). */
template <typename T>
struct PinnedHostBuf {
    T* ptr = nullptr;
    size_t count = 0;

    ~PinnedHostBuf() { release(); }

    bool alloc(size_t n) {
        release();
        if (n == 0) return false;
        const size_t bytes = align_up_256(n * sizeof(T));
        if (cudaHostAlloc(&ptr, bytes, cudaHostAllocDefault) != cudaSuccess) {
            ptr = nullptr;
            return false;
        }
        count = n;
        return true;
    }

    void release() {
        if (ptr != nullptr) {
            cudaFreeHost(ptr);
            ptr = nullptr;
        }
        count = 0;
    }
};

/* RAII wrapper for 256B-aligned device buffer. */
template <typename T>
struct AlignedDeviceBuf {
    T* ptr = nullptr;
    size_t count = 0;

    ~AlignedDeviceBuf() { release(); }

    bool alloc(size_t n) {
        release();
        if (n == 0) return false;
        const size_t bytes = align_up_256(n * sizeof(T));
        if (cudaMalloc(&ptr, bytes) != cudaSuccess) {
            ptr = nullptr;
            return false;
        }
        count = n;
        return true;
    }

    void release() {
        if (ptr != nullptr) {
            cudaFree(ptr);
            ptr = nullptr;
        }
        count = 0;
    }
};

/* RAII container for multi-path CUDA streams, fork/join events, and graph. */
struct MultiPathGraphContext {
    int32_t n_paths = 0;
    cudaStream_t streams[kGpuIpcMaxPaths] = {};
    cudaEvent_t fork_event = nullptr;
    cudaEvent_t join_events[kGpuIpcMaxPaths] = {};
    cudaEvent_t timer_start = nullptr;
    cudaEvent_t timer_stop = nullptr;
    cudaGraph_t graph = nullptr;
    cudaGraphExec_t graph_exec = nullptr;
    size_t graph_node_count = 0;

    ~MultiPathGraphContext() { destroy(); }

    bool create(int32_t num_paths) {
        destroy();
        if (num_paths < 2) num_paths = 2;
        if (num_paths > kGpuIpcMaxPaths) num_paths = kGpuIpcMaxPaths;
        n_paths = num_paths;

        for (int32_t i = 0; i < n_paths; ++i) {
            if (cudaStreamCreateWithFlags(&streams[i], cudaStreamNonBlocking) != cudaSuccess) {
                destroy();
                return false;
            }
            if (cudaEventCreateWithFlags(&join_events[i], cudaEventDisableTiming) != cudaSuccess) {
                destroy();
                return false;
            }
        }
        if (cudaEventCreateWithFlags(&fork_event, cudaEventDisableTiming) != cudaSuccess ||
            cudaEventCreate(&timer_start) != cudaSuccess ||
            cudaEventCreate(&timer_stop) != cudaSuccess) {
            destroy();
            return false;
        }
        return true;
    }

    void destroy_graph() {
        if (graph_exec != nullptr) {
            cudaGraphExecDestroy(graph_exec);
            graph_exec = nullptr;
        }
        if (graph != nullptr) {
            cudaGraphDestroy(graph);
            graph = nullptr;
        }
        graph_node_count = 0;
    }

    void destroy() {
        destroy_graph();
        if (timer_stop != nullptr) {
            cudaEventDestroy(timer_stop);
            timer_stop = nullptr;
        }
        if (timer_start != nullptr) {
            cudaEventDestroy(timer_start);
            timer_start = nullptr;
        }
        if (fork_event != nullptr) {
            cudaEventDestroy(fork_event);
            fork_event = nullptr;
        }
        for (int32_t i = 0; i < kGpuIpcMaxPaths; ++i) {
            if (join_events[i] != nullptr) {
                cudaEventDestroy(join_events[i]);
                join_events[i] = nullptr;
            }
            if (streams[i] != nullptr) {
                cudaStreamDestroy(streams[i]);
                streams[i] = nullptr;
            }
        }
        n_paths = 0;
    }
};

/* Compute [start, count) slice for chunk_idx in [0, n_chunks). */
inline void compute_chunk_slice(
    int32_t n_elements,
    int32_t n_chunks,
    int32_t chunk_idx,
    int32_t& out_offset,
    int32_t& out_count) {
    const int32_t base = n_elements / n_chunks;
    const int32_t rem = n_elements % n_chunks;
    out_offset = chunk_idx * base + (chunk_idx < rem ? chunk_idx : rem);
    out_count = base + (chunk_idx < rem ? 1 : 0);
}

}  // namespace gpu_ipc
}  // namespace cfd_solver
