#include "cfd_solver_abi.h"
#include "solver_backend.hpp"
#include "fvm_mesh_layout.hpp"

#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace cfd_solver {
namespace {

inline bool check_cuda(cudaError_t err, const char* what, std::string& err_msg) {
    if (err == cudaSuccess) return true;
    err_msg = std::string(what) + ": " + cudaGetErrorString(err);
    return false;
}

__device__ __forceinline__ double warp_reduce_sum_f64(double val) {
    for (int offset = 16; offset > 0; offset >>= 1) {
        val += __shfl_down_sync(0xFFFFFFFFu, val, offset);
    }
    return val;
}

__device__ __forceinline__ float warp_reduce_sum_f32(float val) {
    for (int offset = 16; offset > 0; offset >>= 1) {
        val += __shfl_down_sync(0xFFFFFFFFu, val, offset);
    }
    return val;
}

// Branchless 4-Quadrant face flux evaluation (Class 0 & Class 1): ZERO atomicAdd(double*)!
__global__ void k_face_flux_f64(
    int64_t n_int_faces,
    const int64_t* owner,
    const int64_t* neighbor,
    const double* alpha,
    const double* x,
    double* face_flux
) {
    const int64_t f = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (f >= n_int_faces) return;
    face_flux[f] = alpha[f] * (x[owner[f]] - x[neighbor[f]]);
}

__global__ void k_face_flux_f32(
    int64_t n_int_faces,
    const int64_t* owner,
    const int64_t* neighbor,
    const float* alpha,
    const float* x,
    float* face_flux
) {
    const int64_t f = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (f >= n_int_faces) return;
    face_flux[f] = alpha[f] * (x[owner[f]] - x[neighbor[f]]);
}

// Atomic-free CellFaceCSR gather: each cell thread reads its own incident faces.
__global__ void k_cell_gather_f64(
    int64_t n_cells,
    const int64_t* csr_offsets,
    const int64_t* csr_faces,
    const int8_t* csr_signs,
    const double* diag,
    const double* x,
    const double* face_flux,
    double* y
) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n_cells) return;
    double sum = diag[i] * x[i];
    const int64_t r0 = csr_offsets[i];
    const int64_t r1 = csr_offsets[i + 1];
    for (int64_t k = r0; k < r1; ++k) {
        sum += static_cast<double>(csr_signs[k]) * face_flux[csr_faces[k]];
    }
    y[i] = sum;
}

__global__ void k_cell_gather_f32(
    int64_t n_cells,
    const int64_t* csr_offsets,
    const int64_t* csr_faces,
    const int8_t* csr_signs,
    const float* diag,
    const float* x,
    const float* face_flux,
    float* y
) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n_cells) return;
    float sum = diag[i] * x[i];
    const int64_t r0 = csr_offsets[i];
    const int64_t r1 = csr_offsets[i + 1];
    for (int64_t k = r0; k < r1; ++k) {
        sum += static_cast<float>(csr_signs[k]) * face_flux[csr_faces[k]];
    }
    y[i] = sum;
}

__global__ void k_init_ir_step(
    int64_t n_cells,
    const double* b64,
    const double* ax64,
    const float* diag32,
    double* r64,
    float* r32,
    float* z32,
    float* p32,
    float* e32
) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n_cells) return;
    const double rv = b64[i] - ax64[i];
    r64[i] = rv;
    const float rf = static_cast<float>(rv);
    const float zf = rf / diag32[i];
    r32[i] = rf;
    z32[i] = zf;
    p32[i] = zf;
    e32[i] = 0.0f;
}

__global__ void k_pcg_update_xr_f32(
    int64_t n_cells,
    float alpha_cg,
    const float* diag32,
    const float* p32,
    const float* ap32,
    float* e32,
    float* r32,
    float* z32
) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n_cells) return;
    e32[i] += alpha_cg * p32[i];
    const float r_new = r32[i] - alpha_cg * ap32[i];
    r32[i] = r_new;
    z32[i] = r_new / diag32[i];
}

__global__ void k_pcg_update_p_f32(int64_t n_cells, float beta_cg, const float* z32, float* p32) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n_cells) return;
    p32[i] = z32[i] + beta_cg * p32[i];
}

__global__ void k_add_correction_f32_to_f64(int64_t n_cells, const float* e32, double* x64) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n_cells) return;
    x64[i] += static_cast<double>(e32[i]);
}

// Warp-shuffle + Shared Memory dot reductions (ZERO atomicAdd(double*) — Pascal sm_61 safe!)
__global__ void k_norm2_partial_f64(int64_t n, const double* v, double* block_out) {
    __shared__ double sdata[32];
    const int tid = threadIdx.x;
    const int64_t gid = static_cast<int64_t>(blockIdx.x) * blockDim.x + tid;
    double val = (gid < n) ? (v[gid] * v[gid]) : 0.0;
    val = warp_reduce_sum_f64(val);
    const int lane = tid & 31;
    const int warp = tid >> 5;
    if (lane == 0) sdata[warp] = val;
    __syncthreads();
    if (warp == 0) {
        const int num_warps = (blockDim.x + 31) >> 5;
        double wv = (lane < num_warps) ? sdata[lane] : 0.0;
        wv = warp_reduce_sum_f64(wv);
        if (lane == 0) block_out[blockIdx.x] = wv;
    }
}

__global__ void k_dot_partial_f32(int64_t n, const float* a, const float* b, float* block_out) {
    __shared__ float sdata[32];
    const int tid = threadIdx.x;
    const int64_t gid = static_cast<int64_t>(blockIdx.x) * blockDim.x + tid;
    float val = (gid < n) ? (a[gid] * b[gid]) : 0.0f;
    val = warp_reduce_sum_f32(val);
    const int lane = tid & 31;
    const int warp = tid >> 5;
    if (lane == 0) sdata[warp] = val;
    __syncthreads();
    if (warp == 0) {
        const int num_warps = (blockDim.x + 31) >> 5;
        float wv = (lane < num_warps) ? sdata[lane] : 0.0f;
        wv = warp_reduce_sum_f32(wv);
        if (lane == 0) block_out[blockIdx.x] = wv;
    }
}

struct DeviceBufs {
    int64_t* owner = nullptr;
    int64_t* neighbor = nullptr;
    int64_t* csr_off = nullptr;
    int64_t* csr_faces = nullptr;
    int8_t* csr_signs = nullptr;
    double* alpha64 = nullptr;
    double* diag64 = nullptr;
    double* b64 = nullptr;
    double* x64 = nullptr;
    double* ax64 = nullptr;
    double* r64 = nullptr;
    double* flux64 = nullptr;
    double* partial64 = nullptr;
    float* alpha32 = nullptr;
    float* diag32 = nullptr;
    float* r32 = nullptr;
    float* z32 = nullptr;
    float* p32 = nullptr;
    float* e32 = nullptr;
    float* ap32 = nullptr;
    float* flux32 = nullptr;
    float* partial32 = nullptr;

    ~DeviceBufs() {
        cudaFree(owner); cudaFree(neighbor);
        cudaFree(csr_off); cudaFree(csr_faces); cudaFree(csr_signs);
        cudaFree(alpha64); cudaFree(diag64); cudaFree(b64); cudaFree(x64);
        cudaFree(ax64); cudaFree(r64); cudaFree(flux64); cudaFree(partial64);
        cudaFree(alpha32); cudaFree(diag32); cudaFree(r32); cudaFree(z32);
        cudaFree(p32); cudaFree(e32); cudaFree(ap32); cudaFree(flux32);
        cudaFree(partial32);
    }
};

double host_dot_f32(int64_t n, int grid_c, int blk, const float* da, const float* db, float* d_part, std::vector<float>& h_part) {
    k_dot_partial_f32<<<grid_c, blk>>>(n, da, db, d_part);
    cudaMemcpy(h_part.data(), d_part, grid_c * sizeof(float), cudaMemcpyDeviceToHost);
    double acc = 0.0;
    for (float pv : h_part) acc += static_cast<double>(pv);
    return acc;
}

} // namespace

const char* cuda_info_json_impl() {
    static std::string cached_json;
    int count = 0;
    cudaError_t err = cudaGetDeviceCount(&count);
    std::ostringstream ss;
    if (err != cudaSuccess || count <= 0) {
        ss << "{\"compiled\":true,\"available\":false,\"device_count\":0,\"devices\":[]}";
        cached_json = ss.str();
        return cached_json.c_str();
    }
    ss << "{\"compiled\":true,\"available\":true,\"device_count\":" << count << ",\"devices\":[";
    for (int d = 0; d < count; ++d) {
        cudaDeviceProp prop{};
        if (cudaGetDeviceProperties(&prop, d) != cudaSuccess) continue;
        if (d > 0) ss << ",";
        const bool fp64_throttled = (prop.major == 6 && prop.minor >= 1) || (prop.major == 7 && prop.minor == 5) || (prop.major >= 8 && prop.minor >= 6);
        const bool fp64_atomic = (prop.major > 6) || (prop.major == 6 && prop.minor == 0);
        ss << "{\"id\":" << d
           << ",\"name\":\"" << prop.name << "\""
           << ",\"compute_capability\":\"" << prop.major << "." << prop.minor << "\""
           << ",\"sm_count\":" << prop.multiProcessorCount
           << ",\"vram_bytes\":" << static_cast<uint64_t>(prop.totalGlobalMem)
           << ",\"fp64_throttled\":" << (fp64_throttled ? "true" : "false")
           << ",\"has_native_fp64_atomic\":" << (fp64_atomic ? "true" : "false")
           << "}";
    }
    ss << "]}";
    cached_json = ss.str();
    return cached_json.c_str();
}

int32_t cuda_verify_parity_impl(
    int32_t n_cells_req,
    double* max_err_out,
    double* cpu_ms_out,
    double* gpu_ms_out
) {
    if (!max_err_out) return CFD_SOLVER_INVALID_ARGUMENT;
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count <= 0) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }

    const int n_side = (n_cells_req >= 64)
        ? std::max(4, static_cast<int>(std::round(std::cbrt(static_cast<double>(n_cells_req)))))
        : 12;
    const int64_t nx = n_side, ny = n_side, nz = n_side;
    const int64_t nc = nx * ny * nz;
    auto cid = [&](int64_t i, int64_t j, int64_t k) { return (k * ny + j) * nx + i; };

    std::vector<int64_t> owner;
    std::vector<int64_t> neighbor;
    std::vector<double> alpha64;
    std::vector<double> diag64(static_cast<size_t>(nc), 0.0);
    std::vector<double> b64(static_cast<size_t>(nc), 0.0);

    for (int64_t k = 0; k < nz; ++k) {
        for (int64_t j = 0; j < ny; ++j) {
            for (int64_t i = 0; i < nx; ++i) {
                const int64_t p = cid(i, j, k);
                b64[static_cast<size_t>(p)] = 1.0 + 0.05 * static_cast<double>(i - j);
                if (i + 1 < nx) {
                    const int64_t n = cid(i + 1, j, k);
                    owner.push_back(p); neighbor.push_back(n); alpha64.push_back(1.0);
                    diag64[static_cast<size_t>(p)] += 1.0; diag64[static_cast<size_t>(n)] += 1.0;
                } else {
                    diag64[static_cast<size_t>(p)] += 2.0;
                }
                if (i == 0) diag64[static_cast<size_t>(p)] += 2.0;
                if (j + 1 < ny) {
                    const int64_t n = cid(i, j + 1, k);
                    owner.push_back(p); neighbor.push_back(n); alpha64.push_back(1.0);
                    diag64[static_cast<size_t>(p)] += 1.0; diag64[static_cast<size_t>(n)] += 1.0;
                } else {
                    diag64[static_cast<size_t>(p)] += 2.0;
                }
                if (j == 0) diag64[static_cast<size_t>(p)] += 2.0;
                if (k + 1 < nz) {
                    const int64_t n = cid(i, j, k + 1);
                    owner.push_back(p); neighbor.push_back(n); alpha64.push_back(1.0);
                    diag64[static_cast<size_t>(p)] += 1.0; diag64[static_cast<size_t>(n)] += 1.0;
                } else {
                    diag64[static_cast<size_t>(p)] += 2.0;
                }
                if (k == 0) diag64[static_cast<size_t>(p)] += 2.0;
            }
        }
    }
    const int64_t nf = static_cast<int64_t>(owner.size());

    std::vector<int64_t> counts(static_cast<size_t>(nc), 0);
    for (int64_t f = 0; f < nf; ++f) {
        counts[static_cast<size_t>(owner[f])]++;
        counts[static_cast<size_t>(neighbor[f])]++;
    }
    std::vector<int64_t> csr_off(static_cast<size_t>(nc + 1), 0);
    for (int64_t i = 0; i < nc; ++i) csr_off[i + 1] = csr_off[i] + counts[i];
    std::vector<int64_t> csr_faces(static_cast<size_t>(csr_off.back()), 0);
    std::vector<int8_t> csr_signs(static_cast<size_t>(csr_off.back()), 0);
    std::vector<int64_t> cursor = csr_off;
    for (int64_t f = 0; f < nf; ++f) {
        const int64_t p = owner[f], n = neighbor[f];
        const int64_t kp = cursor[p]++; csr_faces[kp] = f; csr_signs[kp] = +1;
        const int64_t kn = cursor[n]++; csr_faces[kn] = f; csr_signs[kn] = -1;
    }

    // CPU Reference PCG
    auto t0 = std::chrono::steady_clock::now();
    std::vector<double> x_cpu(static_cast<size_t>(nc), 0.0);
    std::vector<double> r = b64;
    std::vector<double> z(static_cast<size_t>(nc), 0.0);
    std::vector<double> p(static_cast<size_t>(nc), 0.0);
    std::vector<double> ap(static_cast<size_t>(nc), 0.0);
    for (int64_t i = 0; i < nc; ++i) { z[i] = r[i] / diag64[i]; p[i] = z[i]; }
    double rz = 0.0;
    for (int64_t i = 0; i < nc; ++i) rz += r[i] * z[i];
    std::vector<double> fflux(static_cast<size_t>(nf), 0.0);
    for (int it = 0; it < 200; ++it) {
        for (int64_t f = 0; f < nf; ++f) fflux[f] = alpha64[f] * (p[owner[f]] - p[neighbor[f]]);
        for (int64_t i = 0; i < nc; ++i) {
            double s = diag64[i] * p[i];
            for (int64_t k = csr_off[i]; k < csr_off[i + 1]; ++k) {
                s += static_cast<double>(csr_signs[k]) * fflux[csr_faces[k]];
            }
            ap[i] = s;
        }
        double pap = 0.0;
        for (int64_t i = 0; i < nc; ++i) pap += p[i] * ap[i];
        if (pap <= 1e-30) break;
        const double step = rz / pap;
        double r2 = 0.0;
        for (int64_t i = 0; i < nc; ++i) {
            x_cpu[i] += step * p[i];
            r[i] -= step * ap[i];
            r2 += r[i] * r[i];
        }
        if (std::sqrt(r2) < 1e-13) break;
        double rz_new = 0.0;
        for (int64_t i = 0; i < nc; ++i) { z[i] = r[i] / diag64[i]; rz_new += r[i] * z[i]; }
        const double beta = rz_new / rz;
        rz = rz_new;
        for (int64_t i = 0; i < nc; ++i) p[i] = z[i] + beta * p[i];
    }
    auto t1 = std::chrono::steady_clock::now();
    const double cpu_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    // GPU Mixed-Precision FP32 Inner PCG + FP64 Outer Defect Iterative Refinement
    auto g0 = std::chrono::steady_clock::now();
    DeviceBufs db;
    constexpr int kBlk = 256;
    const int grid_c = static_cast<int>((nc + kBlk - 1) / kBlk);
    const int grid_f = static_cast<int>((nf + kBlk - 1) / kBlk);
    const size_t n_nnz = csr_faces.size();

    std::vector<float> alpha32(static_cast<size_t>(nf));
    std::vector<float> diag32(static_cast<size_t>(nc));
    for (int64_t f = 0; f < nf; ++f) alpha32[f] = static_cast<float>(alpha64[f]);
    for (int64_t i = 0; i < nc; ++i) diag32[i] = static_cast<float>(diag64[i]);

    std::string cerr;
    if (!check_cuda(cudaMalloc(&db.owner, nf * sizeof(int64_t)), "malloc owner", cerr) ||
        !check_cuda(cudaMalloc(&db.neighbor, nf * sizeof(int64_t)), "malloc neighbor", cerr) ||
        !check_cuda(cudaMalloc(&db.csr_off, (nc + 1) * sizeof(int64_t)), "malloc csr_off", cerr) ||
        !check_cuda(cudaMalloc(&db.csr_faces, n_nnz * sizeof(int64_t)), "malloc csr_faces", cerr) ||
        !check_cuda(cudaMalloc(&db.csr_signs, n_nnz * sizeof(int8_t)), "malloc csr_signs", cerr) ||
        !check_cuda(cudaMalloc(&db.alpha64, nf * sizeof(double)), "malloc alpha64", cerr) ||
        !check_cuda(cudaMalloc(&db.diag64, nc * sizeof(double)), "malloc diag64", cerr) ||
        !check_cuda(cudaMalloc(&db.b64, nc * sizeof(double)), "malloc b64", cerr) ||
        !check_cuda(cudaMalloc(&db.x64, nc * sizeof(double)), "malloc x64", cerr) ||
        !check_cuda(cudaMalloc(&db.ax64, nc * sizeof(double)), "malloc ax64", cerr) ||
        !check_cuda(cudaMalloc(&db.r64, nc * sizeof(double)), "malloc r64", cerr) ||
        !check_cuda(cudaMalloc(&db.flux64, nf * sizeof(double)), "malloc flux64", cerr) ||
        !check_cuda(cudaMalloc(&db.partial64, grid_c * sizeof(double)), "malloc partial64", cerr) ||
        !check_cuda(cudaMalloc(&db.alpha32, nf * sizeof(float)), "malloc alpha32", cerr) ||
        !check_cuda(cudaMalloc(&db.diag32, nc * sizeof(float)), "malloc diag32", cerr) ||
        !check_cuda(cudaMalloc(&db.r32, nc * sizeof(float)), "malloc r32", cerr) ||
        !check_cuda(cudaMalloc(&db.z32, nc * sizeof(float)), "malloc z32", cerr) ||
        !check_cuda(cudaMalloc(&db.p32, nc * sizeof(float)), "malloc p32", cerr) ||
        !check_cuda(cudaMalloc(&db.e32, nc * sizeof(float)), "malloc e32", cerr) ||
        !check_cuda(cudaMalloc(&db.ap32, nc * sizeof(float)), "malloc ap32", cerr) ||
        !check_cuda(cudaMalloc(&db.flux32, nf * sizeof(float)), "malloc flux32", cerr) ||
        !check_cuda(cudaMalloc(&db.partial32, grid_c * sizeof(float)), "malloc partial32", cerr)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }

    cudaMemcpy(db.owner, owner.data(), nf * sizeof(int64_t), cudaMemcpyHostToDevice);
    cudaMemcpy(db.neighbor, neighbor.data(), nf * sizeof(int64_t), cudaMemcpyHostToDevice);
    cudaMemcpy(db.csr_off, csr_off.data(), (nc + 1) * sizeof(int64_t), cudaMemcpyHostToDevice);
    cudaMemcpy(db.csr_faces, csr_faces.data(), n_nnz * sizeof(int64_t), cudaMemcpyHostToDevice);
    cudaMemcpy(db.csr_signs, csr_signs.data(), n_nnz * sizeof(int8_t), cudaMemcpyHostToDevice);
    cudaMemcpy(db.alpha64, alpha64.data(), nf * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(db.diag64, diag64.data(), nc * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(db.b64, b64.data(), nc * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemset(db.x64, 0, nc * sizeof(double));
    cudaMemcpy(db.alpha32, alpha32.data(), nf * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(db.diag32, diag32.data(), nc * sizeof(float), cudaMemcpyHostToDevice);

    std::vector<double> partials64(static_cast<size_t>(grid_c), 0.0);
    std::vector<float> partials32(static_cast<size_t>(grid_c), 0.0f);

    for (int outer = 0; outer < 10; ++outer) {
        k_face_flux_f64<<<grid_f, kBlk>>>(nf, db.owner, db.neighbor, db.alpha64, db.x64, db.flux64);
        k_cell_gather_f64<<<grid_c, kBlk>>>(nc, db.csr_off, db.csr_faces, db.csr_signs, db.diag64, db.x64, db.flux64, db.ax64);
        k_init_ir_step<<<grid_c, kBlk>>>(nc, db.b64, db.ax64, db.diag32, db.r64, db.r32, db.z32, db.p32, db.e32);

        k_norm2_partial_f64<<<grid_c, kBlk>>>(nc, db.r64, db.partial64);
        cudaMemcpy(partials64.data(), db.partial64, grid_c * sizeof(double), cudaMemcpyDeviceToHost);
        double r2 = 0.0;
        for (double pv : partials64) r2 += pv;
        if (std::sqrt(r2) < 1e-13) break;

        double rz32 = host_dot_f32(nc, grid_c, kBlk, db.r32, db.z32, db.partial32, partials32);
        for (int inner = 0; inner < 40; ++inner) {
            if (rz32 <= 1e-30) break;
            k_face_flux_f32<<<grid_f, kBlk>>>(nf, db.owner, db.neighbor, db.alpha32, db.p32, db.flux32);
            k_cell_gather_f32<<<grid_c, kBlk>>>(nc, db.csr_off, db.csr_faces, db.csr_signs, db.diag32, db.p32, db.flux32, db.ap32);
            const double pap32 = host_dot_f32(nc, grid_c, kBlk, db.p32, db.ap32, db.partial32, partials32);
            if (pap32 <= 1e-30) break;
            const float alpha_cg = static_cast<float>(rz32 / pap32);
            k_pcg_update_xr_f32<<<grid_c, kBlk>>>(nc, alpha_cg, db.diag32, db.p32, db.ap32, db.e32, db.r32, db.z32);
            const double rz32_new = host_dot_f32(nc, grid_c, kBlk, db.r32, db.z32, db.partial32, partials32);
            if (rz32_new < 1e-13 * rz32) break;
            const float beta_cg = static_cast<float>(rz32_new / rz32);
            rz32 = rz32_new;
            k_pcg_update_p_f32<<<grid_c, kBlk>>>(nc, beta_cg, db.z32, db.p32);
        }
        k_add_correction_f32_to_f64<<<grid_c, kBlk>>>(nc, db.e32, db.x64);
    }
    cudaDeviceSynchronize();

    std::vector<double> x_gpu(static_cast<size_t>(nc), 0.0);
    cudaMemcpy(x_gpu.data(), db.x64, nc * sizeof(double), cudaMemcpyDeviceToHost);
    auto g1 = std::chrono::steady_clock::now();
    const double gpu_ms = std::chrono::duration<double, std::milli>(g1 - g0).count();

    double max_err = 0.0;
    for (int64_t i = 0; i < nc; ++i) {
        max_err = std::max(max_err, std::abs(x_gpu[i] - x_cpu[i]));
    }
    *max_err_out = max_err;
    if (cpu_ms_out) *cpu_ms_out = cpu_ms;
    if (gpu_ms_out) *gpu_ms_out = gpu_ms;
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver
