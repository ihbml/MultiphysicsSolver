#include "gpu_linear_solver.hpp"
#include "device_mesh.cuh"

#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <mutex>
#include <string>
#include <type_traits>
#include <vector>

namespace cfd_solver {
namespace {

constexpr int kFgmresM = 32;
constexpr int kBlockSize = 256;

template <typename T>
struct DevMatView {
    int64_t nc;
    const int64_t *owner, *neighbor, *csr_off, *csr_faces;
    const int8_t* csr_signs;
    const T *diag, *a_on, *a_no;
};

template <typename T>
DevMatView<T> make_mat_view(const DeviceMeshLayout& dm, int64_t nc, const T* diag, const T* a_on, const T* a_no) {
    return {nc, dm.owner, dm.neighbor, dm.csr_off, dm.csr_faces, dm.csr_signs, diag, a_on, a_no};
}

__device__ __forceinline__ double warp_sum_f64(double val) {
    for (int offset = 16; offset > 0; offset >>= 1) val += __shfl_down_sync(0xFFFFFFFFu, val, offset);
    return val;
}

__device__ __forceinline__ double block_sum_f64(double val) {
    __shared__ double sdata[32];
    const int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    val = warp_sum_f64(val);
    if (lane == 0) sdata[warp] = val;
    __syncthreads();
    return (warp == 0) ? warp_sum_f64((lane < ((blockDim.x + 31) >> 5)) ? sdata[lane] : 0.0) : 0.0;
}

__global__ void k_dot_partial_f64(int64_t n, const double* a, const double* b, double* block_out) {
    const int64_t gid = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const double sum = block_sum_f64((gid < n) ? (a[gid] * b[gid]) : 0.0);
    if (threadIdx.x == 0) block_out[blockIdx.x] = sum;
}

__global__ void k_final_reduce_f64(int num_partials, const double* block_out, double* out_scalar, int take_sqrt) {
    double val = 0.0;
    for (int i = threadIdx.x; i < num_partials; i += blockDim.x) val += block_out[i];
    const double sum = block_sum_f64(val);
    if (threadIdx.x == 0) *out_scalar = take_sqrt ? sqrt(fmax(0.0, sum)) : sum;
}

__device__ __forceinline__ float warp_sum_f32(float val) {
    for (int offset = 16; offset > 0; offset >>= 1) val += __shfl_down_sync(0xFFFFFFFFu, val, offset);
    return val;
}

__device__ __forceinline__ float block_sum_f32(float val) {
    __shared__ float sdata[32];
    const int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    val = warp_sum_f32(val);
    if (lane == 0) sdata[warp] = val;
    __syncthreads();
    return (warp == 0) ? warp_sum_f32((lane < ((blockDim.x + 31) >> 5)) ? sdata[lane] : 0.0f) : 0.0f;
}

__global__ void k_dot_partial_f32(int64_t n, const float* a, const float* b, float* block_out) {
    const int64_t gid = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const float sum = block_sum_f32((gid < n) ? (a[gid] * b[gid]) : 0.0f);
    if (threadIdx.x == 0) block_out[blockIdx.x] = sum;
}

__global__ void k_final_reduce_f32_dual(int num_partials, const float* block_out, float* out_f32, double* out_f64, int take_sqrt) {
    float val = 0.0f;
    for (int i = threadIdx.x; i < num_partials; i += blockDim.x) val += block_out[i];
    const float sum = block_sum_f32(val);
    if (threadIdx.x == 0) {
        const float res = take_sqrt ? sqrtf(fmaxf(0.0f, sum)) : sum;
        *out_f32 = res;
        *out_f64 = static_cast<double>(res);
    }
}

__global__ void k_axpy_neg_dev_f32(int64_t nc, const float* alpha_dev, const float* v, float* w) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nc) w[i] -= (*alpha_dev) * v[i];
}

__global__ void k_scale_inv_dev_f32(int64_t nc, const float* w, const float* norm_dev, float* v_out) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nc) { const float d = *norm_dev; v_out[i] = (d > 1e-30f) ? (w[i] / d) : 0.0f; }
}

__global__ void k_cast_scale_f64_to_f32(int64_t nc, const double* r64, const double* norm64, float* v32_out) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nc) { const double d = *norm64; v32_out[i] = (d > 1e-30) ? static_cast<float>(r64[i] / d) : 0.0f; }
}

__global__ void k_gmres_ir_update_x64(int64_t nc, const float* Z32, const double* y64, const int* used_iters, double* x64) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= nc) return;
    const int k_eff = *used_iters;
    double acc = x64[i];
    for (int j = 0; j < k_eff; ++j) acc += y64[j] * static_cast<double>(Z32[static_cast<int64_t>(j) * nc + i]);
    x64[i] = acc;
}

template <typename SrcT, typename DstT>
__global__ void k_cast_vec(int64_t n, const SrcT* src, DstT* dst) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n) dst[i] = static_cast<DstT>(src[i]);
}

template <typename T>
__global__ void k_spmv_t(DevMatView<T> m, const T* x, T* y) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= m.nc) return;
    T sum = m.diag[i] * x[i];
    for (int64_t k = m.csr_off[i], r1 = m.csr_off[i + 1]; k < r1; ++k) {
        const int64_t f = m.csr_faces[k]; const int8_t sgn = m.csr_signs[k];
        const int64_t other = (sgn > 0) ? m.neighbor[f] : m.owner[f];
        if (other >= 0) sum += ((sgn > 0) ? m.a_on[f] : m.a_no[f]) * x[other];
    }
    y[i] = sum;
}

__global__ void k_residual_f64(int64_t nc, const double* rhs, const double* ax, double* r) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nc) r[i] = rhs[i] - ax[i];
}

__global__ void k_axpy_neg_dev_f64(int64_t nc, const double* alpha_dev, const double* v, double* w) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nc) w[i] -= (*alpha_dev) * v[i];
}

__global__ void k_scale_inv_dev_f64(int64_t nc, const double* w, const double* norm_dev, double* v_out) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nc) { const double d = *norm_dev; v_out[i] = (d > 1e-30) ? (w[i] / d) : 0.0; }
}

__global__ void k_fgmres_init_cycle(int m, const double* res_norm, double* g, int* conv_step) {
    g[0] = *res_norm;
    for (int k = 1; k <= m; ++k) g[k] = 0.0;
    *conv_step = -1;
}

__global__ void k_fgmres_givens_step(int j, int m, double* H, double* cs, double* sn, double* g, double tol_abs, int* conv_step) {
    if (*conv_step >= 0) return;
    for (int i = 0; i < j; ++i) {
        const double h0 = H[i * m + j], h1 = H[(i + 1) * m + j];
        H[i * m + j] = cs[i] * h0 + sn[i] * h1;
        H[(i + 1) * m + j] = -sn[i] * h0 + cs[i] * h1;
    }
    const double hjj = H[j * m + j], hj1j = H[(j + 1) * m + j], denom = hypot(hjj, hj1j);
    if (denom <= 1e-30) { cs[j] = 1.0; sn[j] = 0.0; *conv_step = j; return; }
    const double c = hjj / denom, s = hj1j / denom, gj = g[j];
    cs[j] = c; sn[j] = s;
    H[j * m + j] = c * hjj + s * hj1j; H[(j + 1) * m + j] = 0.0;
    g[j] = c * gj; g[j + 1] = -s * gj;
    if (fabs(g[j + 1]) <= tol_abs) *conv_step = j + 1;
}

__global__ void k_fgmres_backsolve(int m_cycle, int m, const double* H, const double* g, double* y, const int* conv_step, int* used_iters_out) {
    const int k_eff = (*conv_step >= 0) ? *conv_step : m_cycle;
    for (int i = 0; i < m; ++i) y[i] = 0.0;
    for (int i = k_eff - 1; i >= 0; --i) {
        double s = g[i];
        for (int col = i + 1; col < k_eff; ++col) s -= H[i * m + col] * y[col];
        const double hii = H[i * m + i];
        y[i] = (fabs(hii) > 1e-30) ? (s / hii) : 0.0;
    }
    *used_iters_out = k_eff;
}

__global__ void k_fgmres_update_x(int64_t nc, const double* Z, const double* y, const int* used_iters, double* x) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= nc) return;
    const int k_eff = *used_iters;
    double acc = x[i];
    for (int j = 0; j < k_eff; ++j) acc += y[j] * Z[static_cast<int64_t>(j) * nc + i];
    x[i] = acc;
}

template <typename T>
__global__ void k_precond_jacobi(int64_t nc, const T* diag, const T* v, T* z) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nc) { const T d = diag[i]; z[i] = (fabs(static_cast<double>(d)) > 1e-30) ? (v[i] / d) : v[i]; }
}

template <typename T>
__global__ void k_q6_init(int64_t nc, T inv_theta0, const T* diag, const T* v, T* r0, T* z) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nc) { const T d = diag[i], ri = (fabs(static_cast<double>(d)) > 1e-30) ? (v[i] / d) : v[i]; r0[i] = ri; z[i] = inv_theta0 * ri; }
}

template <typename T>
__global__ void k_q6_step(int64_t nc, T inv_theta_m, const T* diag, const T* r0, const T* az, T* z) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nc) { const T d = diag[i], bz = (fabs(static_cast<double>(d)) > 1e-30) ? (az[i] / d) : az[i]; z[i] += inv_theta_m * (r0[i] - bz); }
}

template <typename T>
__device__ T dev_lookup_a(const DevMatView<T>& m, int64_t row, int64_t col) {
    for (int64_t k = m.csr_off[row], r1 = m.csr_off[row + 1]; k < r1; ++k) {
        const int64_t f = m.csr_faces[k]; const int8_t sgn = m.csr_signs[k];
        if (((sgn > 0) ? m.neighbor[f] : m.owner[f]) == col) return (sgn > 0) ? m.a_on[f] : m.a_no[f];
    }
    return T(0);
}

__device__ inline void dev_sort_pairs(int64_t* c, int64_t* idx, int n) {
    for (int a = 1; a < n; ++a) {
        int64_t vc = c[a], vk = idx[a]; int b = a - 1;
        while (b >= 0 && c[b] > vc) { c[b + 1] = c[b]; idx[b + 1] = idx[b]; --b; }
        c[b + 1] = vc; idx[b + 1] = vk;
    }
}

template <typename T>
__global__ void k_isai0_setup(DevMatView<T> m, T* g_lu) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= m.nc) return;
    const int64_t r0 = m.csr_off[i], r1 = m.csr_off[i + 1];
    int64_t col_L[24], k_L[24], col_U[24], k_U[24];
    int sL = 0, sU = 0;
    for (int64_t k = r0; k < r1; ++k) {
        const int64_t f = m.csr_faces[k]; const int8_t sgn = m.csr_signs[k];
        const int64_t other = (sgn > 0) ? m.neighbor[f] : m.owner[f];
        if (other < 0) continue;
        if (other < i) {
            if (sL >= 23) { for (int64_t q = r0; q < r1; ++q) g_lu[q] = T(0); return; }
            col_L[sL] = other; k_L[sL++] = k;
        } else if (other > i) {
            if (sU >= 23) { for (int64_t q = r0; q < r1; ++q) g_lu[q] = T(0); return; }
            col_U[sU] = other; k_U[sU++] = k;
        }
    }
    dev_sort_pairs(col_L, k_L, sL); dev_sort_pairs(col_U, k_U, sU);
    col_L[sL] = i;
    T tL[24], tU[24];
    tL[sL] = T(1);
    for (int p = sL - 1; p >= 0; --p) {
        const int64_t cp = col_L[p]; const T dp = m.diag[cp]; T sum = T(0);
        if (fabs(static_cast<double>(dp)) > 1e-30) {
            for (int q = p + 1; q <= sL; ++q) sum += tL[q] * (dev_lookup_a(m, col_L[q], cp) / dp);
        }
        tL[p] = -sum; g_lu[k_L[p]] = tL[p];
    }
    tU[0] = T(1);
    for (int p = 0; p < sU; ++p) {
        const int64_t cp = col_U[p]; T sum = T(0); const T di = m.diag[i];
        if (fabs(static_cast<double>(di)) > 1e-30) sum += tU[0] * (dev_lookup_a(m, i, cp) / di);
        for (int q = 0; q < p; ++q) {
            const T dq = m.diag[col_U[q]];
            if (fabs(static_cast<double>(dq)) > 1e-30) sum += tU[q + 1] * (dev_lookup_a(m, col_U[q], cp) / dq);
        }
        tU[p + 1] = -sum; g_lu[k_U[p]] = tU[p + 1];
    }
}

template <typename T, bool IsUpper>
__global__ void k_isai0_apply(DevMatView<T> m, const T* g_lu, const T* x, T* y) {
    const int64_t i = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= m.nc) return;
    T sum = x[i];
    for (int64_t k = m.csr_off[i], r1 = m.csr_off[i + 1]; k < r1; ++k) {
        const int64_t f = m.csr_faces[k]; const int8_t sgn = m.csr_signs[k];
        const int64_t other = (sgn > 0) ? m.neighbor[f] : m.owner[f];
        if (other >= 0 && (IsUpper ? (other > i) : (other < i))) sum += g_lu[k] * x[other];
    }
    if constexpr (!IsUpper) { const T d = m.diag[i]; y[i] = (fabs(static_cast<double>(d)) > 1e-30) ? (sum / d) : sum; }
    else { y[i] = sum; }
}

template <typename T>
__global__ void k_xmcgs_color_sweep(
    int64_t color_offset, int64_t color_count, const int64_t* color_cells, const uint8_t* xmcgs_eligible,
    DevMatView<T> m, const T* v, T* z
) {
    const int64_t idx = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= color_count) return;
    const int64_t i = color_cells[color_offset + idx], r0 = m.csr_off[i];
    T sum = v[i];
    if (xmcgs_eligible[i]) {
        #pragma unroll
        for (int d = 0; d < 6; ++d) {
            const int64_t k = r0 + d, f = m.csr_faces[k]; const int8_t sgn = m.csr_signs[k];
            sum -= ((sgn > 0) ? m.a_on[f] : m.a_no[f]) * z[(sgn > 0) ? m.neighbor[f] : m.owner[f]];
        }
    } else {
        for (int64_t k = r0, r1 = m.csr_off[i + 1]; k < r1; ++k) {
            const int64_t f = m.csr_faces[k]; const int8_t sgn = m.csr_signs[k];
            const int64_t other = (sgn > 0) ? m.neighbor[f] : m.owner[f];
            if (other >= 0) sum -= ((sgn > 0) ? m.a_on[f] : m.a_no[f]) * z[other];
        }
    }
    const T d = m.diag[i];
    z[i] = (fabs(static_cast<double>(d)) > 1e-30) ? (sum / d) : sum;
}

template <typename T>
__global__ void k_thomas_line_sweep(int64_t n_lines, const int64_t* line_off, const int64_t* line_cells, DevMatView<T> m, const T* v, const T* az, T* z) {
    const int64_t lid = static_cast<int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (lid >= n_lines) return;
    const int64_t l0 = line_off[lid]; const int len = static_cast<int>(line_off[lid + 1] - l0);
    if (len < 2 || len > 32) return;
    T sub[32], d[32], sup[32], r[32], sol[32];
    for (int k = 0; k < len; ++k) {
        const int64_t c = line_cells[l0 + k];
        d[k] = m.diag[c]; r[k] = v[c] - az[c];
        sub[k] = (k > 0) ? dev_lookup_a(m, c, line_cells[l0 + k - 1]) : T(0);
        sup[k] = (k + 1 < len) ? dev_lookup_a(m, c, line_cells[l0 + k + 1]) : T(0);
    }
    for (int k = 1; k < len; ++k) {
        if (fabs(static_cast<double>(d[k - 1])) <= 1e-30) return;
        const T w = sub[k] / d[k - 1]; d[k] -= w * sup[k - 1]; r[k] -= w * r[k - 1];
    }
    if (fabs(static_cast<double>(d[len - 1])) <= 1e-30) return;
    sol[len - 1] = r[len - 1] / d[len - 1];
    for (int k = len - 2; k >= 0; --k) {
        if (fabs(static_cast<double>(d[k])) <= 1e-30) return;
        sol[k] = (r[k] - sup[k] * sol[k + 1]) / d[k];
    }
    for (int k = 0; k < len; ++k) z[line_cells[l0 + k]] += T(0.8) * sol[k];
}

struct SolverTempBufs {
    double *diag64 = nullptr, *a_on64 = nullptr, *a_no64 = nullptr, *rhs64 = nullptr, *x64 = nullptr;
    double *d_V = nullptr, *d_Z = nullptr, *d_H = nullptr, *d_cs = nullptr, *d_sn = nullptr;
    double *d_g = nullptr, *d_y = nullptr, *d_part = nullptr, *d_res_norm = nullptr, *g_lu64 = nullptr;
    float *diag32 = nullptr, *a_on32 = nullptr, *a_no32 = nullptr, *g_lu32 = nullptr;
    float *d_V32 = nullptr, *d_Z32 = nullptr, *d_part32 = nullptr, *d_h32 = nullptr;
    int *d_conv_step = nullptr, *d_used_iters = nullptr;
    int64_t *line_off = nullptr, *line_cells = nullptr;
    ~SolverTempBufs() {
        cudaDeviceSynchronize();
        void* ptrs[] = {diag64, a_on64, a_no64, rhs64, x64, d_V, d_Z, d_H, d_cs, d_sn, d_g, d_y,
                        d_part, d_res_norm, g_lu64, diag32, a_on32, a_no32, g_lu32,
                        d_V32, d_Z32, d_part32, d_h32, d_conv_step, d_used_iters, line_off, line_cells};
        for (void* p : ptrs) if (p) cudaFree(p);
    }
};

template <typename T>
void launch_precond(
    int32_t precond_mode, const DeviceMeshLayout& dm, DevMatView<T> mat, int grid_c, const T* g_lu,
    T* w0, T* w1, T* w2, int64_t n_lines, const int64_t* line_off, const int64_t* line_cells,
    bool enable_thomas_lines, const T* v, T* z
) {
    if (precond_mode == GPU_PRECOND_Q6_NEWTON) {
        static constexpr double kTheta[7] = {
            1.0, 1.9261831233389386, 0.0738168766610614, 1.7427714998241150, 0.2572285001758850, 1.4121740821240343, 0.5878259178759657
        };
        k_q6_init<T><<<grid_c, kBlockSize>>>(mat.nc, static_cast<T>(1.0 / kTheta[0]), mat.diag, v, w0, z);
        for (int s = 1; s < 7; ++s) {
            k_spmv_t<T><<<grid_c, kBlockSize>>>(mat, z, w1);
            k_q6_step<T><<<grid_c, kBlockSize>>>(mat.nc, static_cast<T>(1.0 / kTheta[s]), mat.diag, w0, w1, z);
        }
    } else if (precond_mode == GPU_PRECOND_ISAI0 && g_lu) {
        k_isai0_apply<T, false><<<grid_c, kBlockSize>>>(mat, g_lu, v, w0);
        k_isai0_apply<T, true><<<grid_c, kBlockSize>>>(mat, g_lu, w0, z);
    } else if (precond_mode == GPU_PRECOND_X_MCGS) {
        cudaMemsetAsync(z, 0, static_cast<size_t>(mat.nc) * sizeof(T));
        for (int32_t step = 0; step < 2 * dm.num_colors; ++step) {
            const int32_t c = (step < dm.num_colors) ? step : (2 * dm.num_colors - 1 - step);
            const int64_t c0 = dm.color_offsets[c], cnt = dm.color_offsets[c + 1] - c0;
            if (cnt > 0) k_xmcgs_color_sweep<T><<<static_cast<int>((cnt + kBlockSize - 1) / kBlockSize), kBlockSize>>>(
                c0, cnt, dm.color_cells, dm.xmcgs_eligible, mat, v, z);
        }
    } else {
        k_precond_jacobi<T><<<grid_c, kBlockSize>>>(mat.nc, mat.diag, v, z);
    }
    if (enable_thomas_lines && n_lines > 0 && line_off && line_cells) {
        k_spmv_t<T><<<grid_c, kBlockSize>>>(mat, z, w2);
        k_thomas_line_sweep<T><<<static_cast<int>((n_lines + kBlockSize - 1) / kBlockSize), kBlockSize>>>(
            n_lines, line_off, line_cells, mat, v, w2, z);
    }
}

void build_thomas_lines_host(const FvmMeshLayout& mesh, const double* a_on, const double* a_no, std::vector<int64_t>& lo, std::vector<int64_t>& lc) {
    const int64_t nc = mesh.n_cells;
    std::vector<int64_t> best_nbr(static_cast<size_t>(nc), -1);
    for (int64_t i = 0; i < nc; ++i) {
        double mw = 0.0; int64_t best = -1, r0 = 0, r1 = 0; mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const int64_t f = mesh.cell_faces.faces[k]; const int8_t sgn = mesh.cell_faces.signs[k];
            const int64_t other = (sgn > 0) ? mesh.faces.neighbor[f] : mesh.faces.owner[f];
            if (other >= 0) { const double w = std::abs((sgn > 0) ? a_on[f] : a_no[f]); if (w > mw) { mw = w; best = other; } }
        }
        best_nbr[i] = best;
    }
    std::vector<uint8_t> used(static_cast<size_t>(nc), 0);
    lo.assign(1, 0); lc.clear();
    for (int64_t i = 0; i < nc; ++i) {
        if (used[i]) continue;
        int64_t cur = i; std::vector<int64_t> ch;
        while (cur >= 0 && !used[cur] && ch.size() < 32) { used[cur] = 1; ch.push_back(cur); cur = best_nbr[cur]; }
        if (ch.size() >= 2) { lc.insert(lc.end(), ch.begin(), ch.end()); lo.push_back(static_cast<int64_t>(lc.size())); }
    }
}

bool pick_use_fp32_inner(int32_t backend_mode) {
    if (backend_mode == BACKEND_CUDA_FP32_AMG) return true;
    if (backend_mode == BACKEND_CUDA_FP64) return false;
    int dev = 0; cudaDeviceProp prop{};
    if (cudaGetDevice(&dev) != cudaSuccess || cudaGetDeviceProperties(&prop, dev) != cudaSuccess) return false;
    return (prop.major == 6 && prop.minor >= 1) || (prop.major == 7 && prop.minor == 5) || (prop.major >= 8 && prop.minor >= 6);
}

} // namespace

int32_t solve_scalar_linear_gpu_impl(
    const FvmMeshLayout& mesh, const double* diag64, const double* a_on64, const double* a_no64,
    const double* rhs64, double* x64_io, int32_t precond_mode, int32_t backend_mode,
    bool enable_thomas_lines, double tol_rel, int32_t max_iters,
    int32_t* iters_out, double* final_res_out, double* gpu_ms_out
) {
    if (!diag64 || !a_on64 || !rhs64 || !x64_io || mesh.n_cells <= 0 || mesh.n_faces <= 0) return CFD_SOLVER_INVALID_ARGUMENT;
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count <= 0) return CFD_SOLVER_EXCEPTION_OR_OOM;

    auto t_start = std::chrono::steady_clock::now();
    std::lock_guard<std::mutex> lock(device_mesh_mutex());
    DeviceMeshLayout& dm = device_mesh_singleton();
    std::string err_msg;
    if (!dm.upload(mesh, &err_msg)) return CFD_SOLVER_EXCEPTION_OR_OOM;

    const int64_t nc = mesh.n_cells, nf = mesh.n_faces;
    const int grid_c = static_cast<int>((nc + kBlockSize - 1) / kBlockSize), grid_f = static_cast<int>((nf + kBlockSize - 1) / kBlockSize);
    const double* h_ano = a_no64 ? a_no64 : a_on64;
    const bool use_fp32 = pick_use_fp32_inner(backend_mode);

    SolverTempBufs tb;
    auto m_alloc = [&](auto** ptr, size_t cnt, const char* tag) -> bool {
        return cnt == 0 || cuda_check_err(cudaMalloc(ptr, cnt * sizeof(**ptr)), tag, &err_msg);
    };
    const size_t unc = static_cast<size_t>(nc), unf = static_cast<size_t>(nf);
    bool ok =
        m_alloc(&tb.diag64, unc, "d64") && m_alloc(&tb.a_on64, unf, "ao64") && m_alloc(&tb.a_no64, unf, "an64") &&
        m_alloc(&tb.rhs64, unc, "b64") && m_alloc(&tb.x64, unc, "x64") &&
        m_alloc(&tb.d_H, static_cast<size_t>((kFgmresM + 1) * kFgmresM), "H") && m_alloc(&tb.d_cs, kFgmresM, "cs") &&
        m_alloc(&tb.d_sn, kFgmresM, "sn") && m_alloc(&tb.d_g, kFgmresM + 1, "g") && m_alloc(&tb.d_y, kFgmresM, "y") &&
        m_alloc(&tb.d_part, static_cast<size_t>(grid_c), "part") && m_alloc(&tb.d_res_norm, 1, "rn") &&
        m_alloc(&tb.d_conv_step, 1, "cs_i") && m_alloc(&tb.d_used_iters, 1, "ui");
    if (ok && use_fp32) {
        ok = m_alloc(&tb.diag32, unc, "d32") && m_alloc(&tb.a_on32, unf, "ao32") && m_alloc(&tb.a_no32, unf, "an32") &&
             m_alloc(&tb.d_V32, static_cast<size_t>(kFgmresM + 1) * unc, "V32") &&
             m_alloc(&tb.d_Z32, static_cast<size_t>(kFgmresM) * unc, "Z32") &&
             m_alloc(&tb.d_part32, static_cast<size_t>(grid_c), "p32") && m_alloc(&tb.d_h32, 1, "h32");
    } else if (ok) {
        ok = m_alloc(&tb.d_V, static_cast<size_t>(kFgmresM + 1) * unc, "V") &&
             m_alloc(&tb.d_Z, static_cast<size_t>(kFgmresM) * unc, "Z");
    }
    if (ok && precond_mode == GPU_PRECOND_ISAI0) {
        ok = use_fp32 ? m_alloc(&tb.g_lu32, static_cast<size_t>(dm.nnz_inc), "g32") : m_alloc(&tb.g_lu64, static_cast<size_t>(dm.nnz_inc), "g64");
    }
    int64_t n_lines = 0;
    if (ok && enable_thomas_lines) {
        std::vector<int64_t> l_off, l_cells;
        build_thomas_lines_host(mesh, a_on64, h_ano, l_off, l_cells);
        n_lines = static_cast<int64_t>(l_off.size()) - 1;
        if (n_lines > 0) {
            ok = m_alloc(&tb.line_off, l_off.size(), "lo") && m_alloc(&tb.line_cells, l_cells.size(), "lc") &&
                 cuda_check_err(cudaMemcpy(tb.line_off, l_off.data(), l_off.size() * sizeof(int64_t), cudaMemcpyHostToDevice), "cp lo", &err_msg) &&
                 cuda_check_err(cudaMemcpy(tb.line_cells, l_cells.data(), l_cells.size() * sizeof(int64_t), cudaMemcpyHostToDevice), "cp lc", &err_msg);
        }
    }
    if (!ok) return CFD_SOLVER_EXCEPTION_OR_OOM;

    if (!cuda_check_err(cudaMemcpy(tb.diag64, diag64, unc * sizeof(double), cudaMemcpyHostToDevice), "cp diag64", &err_msg) ||
        !cuda_check_err(cudaMemcpy(tb.a_on64, a_on64, unf * sizeof(double), cudaMemcpyHostToDevice), "cp a_on64", &err_msg) ||
        !cuda_check_err(cudaMemcpy(tb.a_no64, h_ano, unf * sizeof(double), cudaMemcpyHostToDevice), "cp a_no64", &err_msg) ||
        !cuda_check_err(cudaMemcpy(tb.rhs64, rhs64, unc * sizeof(double), cudaMemcpyHostToDevice), "cp rhs64", &err_msg) ||
        !cuda_check_err(cudaMemcpy(tb.x64, x64_io, unc * sizeof(double), cudaMemcpyHostToDevice), "cp x64", &err_msg)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }

    const auto mat64 = make_mat_view<double>(dm, nc, tb.diag64, tb.a_on64, tb.a_no64);
    if (use_fp32) {
        k_cast_vec<double, float><<<grid_c, kBlockSize>>>(nc, tb.diag64, tb.diag32);
        k_cast_vec<double, float><<<grid_f, kBlockSize>>>(nf, tb.a_on64, tb.a_on32);
        k_cast_vec<double, float><<<grid_f, kBlockSize>>>(nf, tb.a_no64, tb.a_no32);
    }
    const auto mat32 = make_mat_view<float>(dm, nc, tb.diag32, tb.a_on32, tb.a_no32);
    if (precond_mode == GPU_PRECOND_ISAI0) {
        if (use_fp32) k_isai0_setup<float><<<grid_c, kBlockSize>>>(mat32, tb.g_lu32);
        else k_isai0_setup<double><<<grid_c, kBlockSize>>>(mat64, tb.g_lu64);
    }

    double *d_ax = dm.work_f64[0], *d_r = dm.work_f64[1], *d_w = dm.work_f64[2];
    k_spmv_t<double><<<grid_c, kBlockSize>>>(mat64, tb.x64, d_ax);
    k_residual_f64<<<grid_c, kBlockSize>>>(nc, tb.rhs64, d_ax, d_r);
    k_dot_partial_f64<<<grid_c, kBlockSize>>>(nc, d_r, d_r, tb.d_part);
    k_final_reduce_f64<<<1, kBlockSize>>>(grid_c, tb.d_part, tb.d_res_norm, 1);

    double res_norm = 0.0;
    if (!cuda_check_err(cudaMemcpy(&res_norm, tb.d_res_norm, sizeof(double), cudaMemcpyDeviceToHost), "norm0", &err_msg)) return CFD_SOLVER_EXCEPTION_OR_OOM;
    const double tol_abs = (std::max)(1e-15, tol_rel * res_norm);
    int32_t total_iters = 0;

    while (total_iters < max_iters && res_norm > tol_abs) {
        const int m_cycle = static_cast<int>((std::min)(static_cast<int32_t>(kFgmresM), max_iters - total_iters));
        k_fgmres_init_cycle<<<1, 1>>>(kFgmresM, tb.d_res_norm, tb.d_g, tb.d_conv_step);

        if (use_fp32) {
            // GMRES-IR: inner Arnoldi + SpMV + Precond run 100% in FP32; outer residual & x-update in FP64
            const double inner_tol = (std::max)(1e-4 * res_norm, tol_abs);
            k_cast_scale_f64_to_f32<<<grid_c, kBlockSize>>>(nc, d_r, tb.d_res_norm, tb.d_V32);
            float* d_w32 = dm.work_f32[0];
            for (int j = 0; j < m_cycle; ++j) {
                float *V_j = tb.d_V32 + static_cast<int64_t>(j) * nc, *Z_j = tb.d_Z32 + static_cast<int64_t>(j) * nc;
                launch_precond<float>(precond_mode, dm, mat32, grid_c, tb.g_lu32, dm.work_f32[1], dm.work_f32[2],
                    dm.work_f32[3], n_lines, tb.line_off, tb.line_cells, enable_thomas_lines, V_j, Z_j);
                k_spmv_t<float><<<grid_c, kBlockSize>>>(mat32, Z_j, d_w32);
                for (int i = 0; i <= j; ++i) {
                    const float* V_i = tb.d_V32 + static_cast<int64_t>(i) * nc;
                    double* h_ij = tb.d_H + i * kFgmresM + j;
                    k_dot_partial_f32<<<grid_c, kBlockSize>>>(nc, d_w32, V_i, tb.d_part32);
                    k_final_reduce_f32_dual<<<1, kBlockSize>>>(grid_c, tb.d_part32, tb.d_h32, h_ij, 0);
                    k_axpy_neg_dev_f32<<<grid_c, kBlockSize>>>(nc, tb.d_h32, V_i, d_w32);
                }
                double* h_next = tb.d_H + (j + 1) * kFgmresM + j;
                k_dot_partial_f32<<<grid_c, kBlockSize>>>(nc, d_w32, d_w32, tb.d_part32);
                k_final_reduce_f32_dual<<<1, kBlockSize>>>(grid_c, tb.d_part32, tb.d_h32, h_next, 1);
                k_scale_inv_dev_f32<<<grid_c, kBlockSize>>>(nc, d_w32, tb.d_h32, tb.d_V32 + static_cast<int64_t>(j + 1) * nc);
                k_fgmres_givens_step<<<1, 1>>>(j, kFgmresM, tb.d_H, tb.d_cs, tb.d_sn, tb.d_g, inner_tol, tb.d_conv_step);
            }
            k_fgmres_backsolve<<<1, 1>>>(m_cycle, kFgmresM, tb.d_H, tb.d_g, tb.d_y, tb.d_conv_step, tb.d_used_iters);
            k_gmres_ir_update_x64<<<grid_c, kBlockSize>>>(nc, tb.d_Z32, tb.d_y, tb.d_used_iters, tb.x64);
        } else {
            k_scale_inv_dev_f64<<<grid_c, kBlockSize>>>(nc, d_r, tb.d_res_norm, tb.d_V);
            for (int j = 0; j < m_cycle; ++j) {
                double *V_j = tb.d_V + static_cast<int64_t>(j) * nc, *Z_j = tb.d_Z + static_cast<int64_t>(j) * nc;
                launch_precond<double>(precond_mode, dm, mat64, grid_c, tb.g_lu64, dm.work_f64[3], dm.work_f64[4],
                    dm.work_f64[5], n_lines, tb.line_off, tb.line_cells, enable_thomas_lines, V_j, Z_j);
                k_spmv_t<double><<<grid_c, kBlockSize>>>(mat64, Z_j, d_w);
                for (int i = 0; i <= j; ++i) {
                    const double* V_i = tb.d_V + static_cast<int64_t>(i) * nc; double* h_ij = tb.d_H + i * kFgmresM + j;
                    k_dot_partial_f64<<<grid_c, kBlockSize>>>(nc, d_w, V_i, tb.d_part);
                    k_final_reduce_f64<<<1, kBlockSize>>>(grid_c, tb.d_part, h_ij, 0);
                    k_axpy_neg_dev_f64<<<grid_c, kBlockSize>>>(nc, h_ij, V_i, d_w);
                }
                double* h_next = tb.d_H + (j + 1) * kFgmresM + j;
                k_dot_partial_f64<<<grid_c, kBlockSize>>>(nc, d_w, d_w, tb.d_part);
                k_final_reduce_f64<<<1, kBlockSize>>>(grid_c, tb.d_part, h_next, 1);
                k_scale_inv_dev_f64<<<grid_c, kBlockSize>>>(nc, d_w, h_next, tb.d_V + static_cast<int64_t>(j + 1) * nc);
                k_fgmres_givens_step<<<1, 1>>>(j, kFgmresM, tb.d_H, tb.d_cs, tb.d_sn, tb.d_g, tol_abs, tb.d_conv_step);
            }
            k_fgmres_backsolve<<<1, 1>>>(m_cycle, kFgmresM, tb.d_H, tb.d_g, tb.d_y, tb.d_conv_step, tb.d_used_iters);
            k_fgmres_update_x<<<grid_c, kBlockSize>>>(nc, tb.d_Z, tb.d_y, tb.d_used_iters, tb.x64);
        }
        k_spmv_t<double><<<grid_c, kBlockSize>>>(mat64, tb.x64, d_ax);
        k_residual_f64<<<grid_c, kBlockSize>>>(nc, tb.rhs64, d_ax, d_r);
        k_dot_partial_f64<<<grid_c, kBlockSize>>>(nc, d_r, d_r, tb.d_part);
        k_final_reduce_f64<<<1, kBlockSize>>>(grid_c, tb.d_part, tb.d_res_norm, 1);

        int used_iters = 0;
        if (!cuda_check_err(cudaMemcpy(&res_norm, tb.d_res_norm, sizeof(double), cudaMemcpyDeviceToHost), "res", &err_msg) ||
            !cuda_check_err(cudaMemcpy(&used_iters, tb.d_used_iters, sizeof(int), cudaMemcpyDeviceToHost), "it", &err_msg)) return CFD_SOLVER_EXCEPTION_OR_OOM;
        total_iters += used_iters;
        if (used_iters <= 0) break;
    }

    if (!cuda_check_last("fgmres kernels", &err_msg) ||
        !cuda_check_err(cudaMemcpy(x64_io, tb.x64, unc * sizeof(double), cudaMemcpyDeviceToHost), "copy x", &err_msg)) return CFD_SOLVER_EXCEPTION_OR_OOM;
    auto t_end = std::chrono::steady_clock::now();
    if (iters_out) *iters_out = total_iters;
    if (final_res_out) *final_res_out = res_norm;
    if (gpu_ms_out) *gpu_ms_out = std::chrono::duration<double, std::milli>(t_end - t_start).count();
    return CFD_SOLVER_OK;
}

int32_t verify_gpu_precond_parity_impl(
    int32_t n_cells, int32_t precond_mode, int32_t backend_mode,
    double* max_err_out, int32_t* iters_out, double* gpu_ms_out
) {
    if (!max_err_out) return CFD_SOLVER_INVALID_ARGUMENT;
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count <= 0) return CFD_SOLVER_EXCEPTION_OR_OOM;

    const int n = (n_cells >= 64) ? (std::max)(4, static_cast<int>(std::round(std::cbrt(static_cast<double>(n_cells))))) : 12;
    const int64_t nx = n, ny = n, nz = n, nc = nx * ny * nz;
    auto cid = [&](int64_t i, int64_t j, int64_t k) { return (k * ny + j) * nx + i; };
    const double dx = 1.0 / nx, dy = 0.2 / ny, r_z = 1.04;
    std::vector<double> zn(static_cast<size_t>(nz + 1), 0.0);
    double z_sum = 0.0;
    for (int64_t k = 0; k < nz; ++k) z_sum += std::pow(r_z, static_cast<double>(k));
    for (int64_t k = 0; k < nz; ++k) zn[k + 1] = zn[k] + (0.5 / z_sum) * std::pow(r_z, static_cast<double>(k));

    std::vector<double> cc(3 * nc), cv(nc), fc, fa;
    std::vector<int64_t> owner, neighbor;
    std::vector<int32_t> pidx;
    auto add_f = [&](int64_t p, int64_t nb, double fx, double fy, double fz, double sx, double sy, double sz, int32_t pid) {
        owner.push_back(p); neighbor.push_back(nb);
        fc.insert(fc.end(), {fx, fy, fz}); fa.insert(fa.end(), {sx, sy, sz}); pidx.push_back(pid);
    };
    for (int64_t k = 0; k < nz; ++k) {
        const double zc = 0.5 * (zn[k] + zn[k + 1]), dzk = zn[k + 1] - zn[k];
        for (int64_t j = 0; j < ny; ++j) {
            const double yc = (j + 0.5) * dy;
            for (int64_t i = 0; i < nx; ++i) {
                const int64_t p = cid(i, j, k); const double xc = (i + 0.5) * dx;
                cc[3 * p] = xc; cc[3 * p + 1] = yc; cc[3 * p + 2] = zc; cv[p] = dx * dy * dzk;
                if (i + 1 < nx) add_f(p, cid(i + 1, j, k), (i + 1) * dx, yc, zc, dy * dzk, 0, 0, -1); else add_f(p, -1, 1.0, yc, zc, dy * dzk, 0, 0, 1);
                if (i == 0) add_f(p, -1, 0.0, yc, zc, -dy * dzk, 0, 0, 0);
                if (j + 1 < ny) add_f(p, cid(i, j + 1, k), xc, (j + 1) * dy, zc, 0, dx * dzk, 0, -1); else add_f(p, -1, xc, 0.2, zc, 0, dx * dzk, 0, 2);
                if (j == 0) add_f(p, -1, xc, 0.0, zc, 0, -dx * dzk, 0, 2);
                if (k + 1 < nz) add_f(p, cid(i, j, k + 1), xc, yc, zn[k + 1], 0, 0, dx * dy, -1); else add_f(p, -1, xc, yc, zn[nz], 0, 0, dx * dy, 2);
                if (k == 0) add_f(p, -1, xc, yc, 0.0, 0, 0, -dx * dy, 2);
            }
        }
    }

    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        nc, static_cast<int64_t>(owner.size()), owner.data(), neighbor.data(),
        cc.data(), cv.data(), fc.data(), fa.data(), pidx.data());
    const int64_t nf = mesh.n_faces;
    std::vector<double> diag(nc, 0.0), rhs(nc, 0.0), a_on(nf, 0.0), a_no(nf, 0.0);
    for (int64_t i = 0; i < nc; ++i) rhs[i] = mesh.volume[i] * (1.0 + 0.5 * std::sin(3.0 * mesh.cx[i]) * std::cos(2.0 * mesh.cy[i]));
    for (int64_t f = 0; f < nf; ++f) {
        const int64_t p = mesh.faces.owner[f], nb = mesh.faces.neighbor[f]; const double af = mesh.faces.alpha[f];
        if (nb >= 0) { a_on[f] = -af; a_no[f] = -af; diag[p] += af; diag[nb] += af; }
        else if (mesh.faces.patch_idx[f] == 0 || mesh.faces.patch_idx[f] == 1) {
            diag[p] += af; rhs[p] += af * ((mesh.faces.patch_idx[f] == 1) ? 1.0 : 0.0);
        }
    }

    std::vector<double> x_cpu(nc, 0.0), r = rhs, z(nc), p(nc), ap(nc);
    for (int64_t i = 0; i < nc; ++i) { z[i] = r[i] / diag[i]; p[i] = z[i]; }
    double rz = tree_dot(r, z); const double r0_norm = tree_norm(r);
    for (int it = 0; it < 4000; ++it) {
        for (int64_t i = 0; i < nc; ++i) {
            double s = diag[i] * p[i]; int64_t r0 = 0, r1 = 0; mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[k]; const int8_t sgn = mesh.cell_faces.signs[k];
                const int64_t other = (sgn > 0) ? mesh.faces.neighbor[f] : mesh.faces.owner[f];
                if (other >= 0) s += ((sgn > 0) ? a_on[f] : a_no[f]) * p[other];
            }
            ap[i] = s;
        }
        const double pap = tree_dot(p, ap); if (pap <= 1e-30) break;
        const double step = rz / pap;
        for (int64_t i = 0; i < nc; ++i) { x_cpu[i] += step * p[i]; r[i] -= step * ap[i]; }
        if (tree_norm(r) <= (std::max)(1e-15, 1e-13 * r0_norm)) break;
        for (int64_t i = 0; i < nc; ++i) z[i] = r[i] / diag[i];
        const double rz_new = tree_dot(r, z), beta = rz_new / rz; rz = rz_new;
        for (int64_t i = 0; i < nc; ++i) p[i] = z[i] + beta * p[i];
    }

    std::vector<double> x_gpu(nc, 0.0);
    const int32_t st = solve_scalar_linear_gpu_impl(
        mesh, diag.data(), a_on.data(), a_no.data(), rhs.data(), x_gpu.data(),
        precond_mode, backend_mode, false, 1e-11, 4000, iters_out, nullptr, gpu_ms_out);
    if (st != CFD_SOLVER_OK) return st;

    double max_err = 0.0;
    for (int64_t i = 0; i < nc; ++i) max_err = (std::max)(max_err, std::abs(x_gpu[i] - x_cpu[i]));
    *max_err_out = max_err;
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver
