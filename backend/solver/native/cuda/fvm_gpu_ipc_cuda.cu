#include "cfd_solver_abi.h"
#include "gpu_ipc_multipath.cuh"

#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

namespace cfd_solver {
namespace gpu_ipc {
namespace {

constexpr int32_t kThreadsPerBlock = 256;
constexpr int32_t kWarmupIters = 2;
constexpr int32_t kBenchIters = 10;

/* Pure device kernel (zero std::) verifying chunk data integrity in-flight. */
__global__ void k_ipc_chunk_transform(
    const double* __restrict__ src,
    double* __restrict__ dst,
    int32_t count,
    double scale,
    double bias) {
    const int32_t i = static_cast<int32_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < count) {
        dst[i] = gpu_ipc_chunk_op(src[i], scale, bias);
    }
}

/* Enqueue one chunk across either Path A (direct GPU-IPC D2D) or
 * Path B (pinned Host-PCIe staging), followed by kernel + async D2H egress.
 */
cudaError_t enqueue_chunk_path(
    int32_t chunk_idx,
    int32_t offset,
    int32_t count,
    const double* h_src,
    const double* d_in,
    double* d_ipc_export,
    double* d_out,
    double* h_dst,
    cudaStream_t stream) {
    if (count <= 0) {
        return cudaSuccess;
    }
    const size_t chunk_bytes = static_cast<size_t>(count) * sizeof(double);
    cudaError_t err = cudaSuccess;

    if ((chunk_idx & 1) == 0) {
        /* Path A: direct device-to-device IPC buffer transfer */
        err = cudaMemcpyAsync(
            d_ipc_export + offset,
            d_in + offset,
            chunk_bytes,
            cudaMemcpyDeviceToDevice,
            stream);
    } else {
        /* Path B: pinned host-to-device PCIe staging transfer */
        err = cudaMemcpyAsync(
            d_ipc_export + offset,
            h_src + offset,
            chunk_bytes,
            cudaMemcpyHostToDevice,
            stream);
    }
    if (err != cudaSuccess) {
        return err;
    }

    const int32_t blocks = (count + kThreadsPerBlock - 1) / kThreadsPerBlock;
    k_ipc_chunk_transform<<<blocks, kThreadsPerBlock, 0, stream>>>(
        d_ipc_export + offset,
        d_out + offset,
        count,
        1.0,
        0.0);
    err = cudaGetLastError();
    if (err != cudaSuccess) {
        return err;
    }

    err = cudaMemcpyAsync(
        h_dst + offset,
        d_out + offset,
        chunk_bytes,
        cudaMemcpyDeviceToHost,
        stream);
    return err;
}

/* Sequential single-stream baseline executing identical chunk transfers. */
bool run_single_stream_baseline(
    int32_t n_elements,
    int32_t eff_chunks,
    const double* h_src,
    const double* d_in,
    double* d_ipc_export,
    double* d_out,
    double* h_dst,
    MultiPathGraphContext& ctx,
    double& out_avg_ms) {
    cudaStream_t st = ctx.streams[0];

    auto run_once = [&]() -> bool {
        for (int32_t c = 0; c < eff_chunks; ++c) {
            int32_t off = 0;
            int32_t cnt = 0;
            compute_chunk_slice(n_elements, eff_chunks, c, off, cnt);
            if (enqueue_chunk_path(
                    c, off, cnt, h_src, d_in, d_ipc_export, d_out, h_dst, st) != cudaSuccess) {
                return false;
            }
        }
        return true;
    };

    for (int32_t w = 0; w < kWarmupIters; ++w) {
        if (!run_once()) return false;
    }
    if (cudaStreamSynchronize(st) != cudaSuccess) {
        return false;
    }

    if (cudaEventRecord(ctx.timer_start, st) != cudaSuccess) {
        return false;
    }
    for (int32_t it = 0; it < kBenchIters; ++it) {
        if (!run_once()) return false;
    }
    if (cudaEventRecord(ctx.timer_stop, st) != cudaSuccess) {
        return false;
    }
    if (cudaEventSynchronize(ctx.timer_stop) != cudaSuccess) {
        return false;
    }

    float total_ms = 0.0f;
    if (cudaEventElapsedTime(&total_ms, ctx.timer_start, ctx.timer_stop) != cudaSuccess) {
        return false;
    }
    out_avg_ms = static_cast<double>(total_ms) / static_cast<double>(kBenchIters);
    return true;
}

/* Capture multi-stream fork/join Multi-Path CUDA Graph and benchmark it. */
bool capture_and_run_multipath_graph(
    int32_t n_elements,
    int32_t eff_chunks,
    const double* h_src,
    const double* d_in,
    double* d_ipc_export,
    double* d_out,
    double* h_dst,
    MultiPathGraphContext& ctx,
    double& out_avg_ms) {
    ctx.destroy_graph();
    cudaStream_t root = ctx.streams[0];

    if (cudaStreamBeginCapture(root, cudaStreamCaptureModeThreadLocal) != cudaSuccess) {
        return false;
    }

    bool ok = (cudaEventRecord(ctx.fork_event, root) == cudaSuccess);
    for (int32_t s = 1; ok && s < ctx.n_paths; ++s) {
        ok = (cudaStreamWaitEvent(ctx.streams[s], ctx.fork_event, 0) == cudaSuccess);
    }

    for (int32_t c = 0; ok && c < eff_chunks; ++c) {
        int32_t off = 0;
        int32_t cnt = 0;
        compute_chunk_slice(n_elements, eff_chunks, c, off, cnt);
        cudaStream_t st = ctx.streams[c % ctx.n_paths];
        ok = (enqueue_chunk_path(
                  c, off, cnt, h_src, d_in, d_ipc_export, d_out, h_dst, st) == cudaSuccess);
    }

    for (int32_t s = 1; ok && s < ctx.n_paths; ++s) {
        ok = (cudaEventRecord(ctx.join_events[s], ctx.streams[s]) == cudaSuccess) &&
             (cudaStreamWaitEvent(root, ctx.join_events[s], 0) == cudaSuccess);
    }

    cudaError_t end_err = cudaStreamEndCapture(root, &ctx.graph);
    if (!ok || end_err != cudaSuccess || ctx.graph == nullptr) {
        (void)cudaGetLastError();
        ctx.destroy_graph();
        return false;
    }

    size_t node_count = 0;
    if (cudaGraphGetNodes(ctx.graph, nullptr, &node_count) != cudaSuccess) {
        ctx.destroy_graph();
        return false;
    }
    ctx.graph_node_count = node_count;

#if CUDART_VERSION >= 12000
    cudaError_t inst_err = cudaGraphInstantiate(&ctx.graph_exec, ctx.graph, 0);
#else
    cudaError_t inst_err = cudaGraphInstantiate(&ctx.graph_exec, ctx.graph, nullptr, nullptr, 0);
#endif
    if (inst_err != cudaSuccess || ctx.graph_exec == nullptr) {
        ctx.destroy_graph();
        return false;
    }

    for (int32_t w = 0; w < kWarmupIters; ++w) {
        if (cudaGraphLaunch(ctx.graph_exec, root) != cudaSuccess) {
            return false;
        }
    }
    if (cudaStreamSynchronize(root) != cudaSuccess) {
        return false;
    }

    if (cudaEventRecord(ctx.timer_start, root) != cudaSuccess) {
        return false;
    }
    for (int32_t it = 0; it < kBenchIters; ++it) {
        if (cudaGraphLaunch(ctx.graph_exec, root) != cudaSuccess) {
            return false;
        }
    }
    if (cudaEventRecord(ctx.timer_stop, root) != cudaSuccess) {
        return false;
    }
    if (cudaEventSynchronize(ctx.timer_stop) != cudaSuccess) {
        return false;
    }

    float total_ms = 0.0f;
    if (cudaEventElapsedTime(&total_ms, ctx.timer_start, ctx.timer_stop) != cudaSuccess) {
        return false;
    }
    out_avg_ms = static_cast<double>(total_ms) / static_cast<double>(kBenchIters);
    return true;
}

int32_t run_gpu_ipc_verify_impl(
    int32_t n_elements,
    int32_t n_chunks,
    uint8_t* handle_bytes_out,
    double* telemetry_out) {
    if (n_elements <= 0 || n_chunks <= 0) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    if (handle_bytes_out != nullptr) {
        std::memset(handle_bytes_out, 0, kGpuIpcHandleBytes);
    }
    if (telemetry_out != nullptr) {
        for (int i = 0; i < 8; ++i) {
            telemetry_out[i] = 0.0;
        }
    }

    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count <= 0) {
        (void)cudaGetLastError();
        return CFD_SOLVER_INVARIANT_VIOLATED;
    }

    const int32_t device_id = 0;
    if (cudaSetDevice(device_id) != cudaSuccess) {
        return CFD_SOLVER_INVARIANT_VIOLATED;
    }

    const size_t elem_count = static_cast<size_t>(n_elements);
    const size_t payload_bytes = elem_count * sizeof(double);

    GpuIpcBufferExport ipc_buf;
    if (!ipc_buf.allocate_and_export(payload_bytes, device_id)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
    ipc_buf.copy_handle_bytes(handle_bytes_out);

    PinnedHostBuf<double> h_src;
    PinnedHostBuf<double> h_dst;
    PinnedHostBuf<double> h_ipc_check;
    AlignedDeviceBuf<double> d_in;
    AlignedDeviceBuf<double> d_out;

    if (!h_src.alloc(elem_count) ||
        !h_dst.alloc(elem_count) ||
        !h_ipc_check.alloc(elem_count) ||
        !d_in.alloc(elem_count) ||
        !d_out.alloc(elem_count)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }

    for (int32_t i = 0; i < n_elements; ++i) {
        h_src.ptr[i] = gpu_ipc_test_pattern(i);
        h_dst.ptr[i] = -999.0;
        h_ipc_check.ptr[i] = -999.0;
    }

    if (cudaMemcpy(d_in.ptr, h_src.ptr, payload_bytes, cudaMemcpyHostToDevice) != cudaSuccess) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }

    /* Direct device-to-device IPC buffer roundtrip integrity verification. */
    if (cudaMemcpy(ipc_buf.device_f64(), d_in.ptr, payload_bytes, cudaMemcpyDeviceToDevice) != cudaSuccess ||
        cudaMemcpy(h_ipc_check.ptr, ipc_buf.device_f64(), payload_bytes, cudaMemcpyDeviceToHost) != cudaSuccess) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }

    double max_err = 0.0;
    for (int32_t i = 0; i < n_elements; ++i) {
        const double err = std::fabs(h_ipc_check.ptr[i] - h_src.ptr[i]);
        if (err > max_err) {
            max_err = err;
        }
    }

    const int32_t eff_chunks =
        (n_elements >= 2)
            ? std::max(2, std::min(n_chunks, std::min(n_elements, 64)))
            : 1;
    const int32_t num_paths = std::max(2, std::min(eff_chunks, kGpuIpcMaxPaths));

    MultiPathGraphContext ctx;
    if (!ctx.create(num_paths)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }

    double single_ms = 0.0;
    if (!run_single_stream_baseline(
            n_elements, eff_chunks,
            h_src.ptr, d_in.ptr, ipc_buf.device_f64(), d_out.ptr, h_dst.ptr,
            ctx, single_ms)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }

    /* Reset host destination before CUDA Graph execution to prove full write. */
    for (int32_t i = 0; i < n_elements; ++i) {
        h_dst.ptr[i] = -777.0;
    }

    double graph_ms = 0.0;
    if (!capture_and_run_multipath_graph(
            n_elements, eff_chunks,
            h_src.ptr, d_in.ptr, ipc_buf.device_f64(), d_out.ptr, h_dst.ptr,
            ctx, graph_ms)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }

    for (int32_t i = 0; i < n_elements; ++i) {
        const double expected = gpu_ipc_chunk_op(h_src.ptr[i], 1.0, 0.0);
        const double err = std::fabs(h_dst.ptr[i] - expected);
        if (err > max_err) {
            max_err = err;
        }
    }

    if (telemetry_out != nullptr) {
        const double speedup = (graph_ms > 1e-9) ? (single_ms / graph_ms) : 1.0;
        const double bytes_transferred = static_cast<double>(payload_bytes) * 2.0;
        const double compute_cap =
            static_cast<double>(ipc_buf.cc_major()) +
            0.1 * static_cast<double>(ipc_buf.cc_minor());

        telemetry_out[0] = ipc_buf.is_exported() ? 1.0 : 0.0;
        telemetry_out[1] = max_err;
        telemetry_out[2] = single_ms;
        telemetry_out[3] = graph_ms;
        telemetry_out[4] = speedup;
        telemetry_out[5] = bytes_transferred;
        telemetry_out[6] = compute_cap;
        telemetry_out[7] = static_cast<double>(ctx.graph_node_count);
    }

    return CFD_SOLVER_OK;
}

}  // namespace
}  // namespace gpu_ipc
}  // namespace cfd_solver

extern "C" CFD_SOLVER_API int32_t cfd_solver_gpu_ipc_verify(
    int32_t n_elements,
    int32_t n_chunks,
    uint8_t* handle_bytes_out,
    double* telemetry_out) {
    try {
        return cfd_solver::gpu_ipc::run_gpu_ipc_verify_impl(
            n_elements, n_chunks, handle_bytes_out, telemetry_out);
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}
