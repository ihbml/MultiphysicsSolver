#include "cfd_solver_abi.h"
#include "phase5d_cuda_kernels.cuh"

#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <vector>

namespace cfd_solver::phase5d {

namespace {

__global__ void k_icing_gather(
    int32_t n,
    const double* area, const double* h_c, const double* beta,
    const double* q_anti, const double* b_ice,
    const int32_t* up_row_ptr, const int32_t* up_col_idx, const double* up_frac,
    const double* m_rb_prev, const double* t_rb_prev,
    double t_inf, double t_sub, double p_inf, double v_inf,
    double lwc, double rh_inf, double h_sub, double k_ice, double l_f,
    double* t_surf_out, double* f_freeze_out, double* m_ice_out, double* m_rb_out) {
    const int32_t f = blockIdx.x * blockDim.x + threadIdx.x;
    if (f < n) {
        gpu::kernel_messinger_icing_body(
            f, area, h_c, beta, q_anti, b_ice,
            up_row_ptr, up_col_idx, up_frac, m_rb_prev, t_rb_prev,
            t_inf, t_sub, p_inf, v_inf, lwc, rh_inf, h_sub, k_ice, l_f,
            t_surf_out, f_freeze_out, m_ice_out, m_rb_out);
    }
}

__global__ void k_vdugks_gather(
    int32_t n, int32_t n_dvs,
    const int32_t* face_owner, const int32_t* face_neigh, const int32_t* cell_to_dvs,
    const double* cell_u, const double* cell_dudy, const double* g_plus_sparse,
    const double* vy_dvs, const double* wy_dvs,
    double tau, double dt_half, double a_x,
    double* flux_u_out, double* flux_q_out) {
    const int32_t f = blockIdx.x * blockDim.x + threadIdx.x;
    if (f < n) {
        gpu::kernel_vdugks_face_flux_body(
            f, n_dvs, face_owner, face_neigh, cell_to_dvs,
            cell_u, cell_dudy, g_plus_sparse, vy_dvs, wy_dvs,
            tau, dt_half, a_x, flux_u_out, flux_q_out);
    }
}

__global__ void k_biot_ltne_gather(
    int32_t n,
    const int32_t* cell_row_ptr, const int32_t* cell_nbr_idx,
    const double* face_t_mech, const double* face_t_darcy, const double* face_t_therm,
    const double* state6, const double* state6_old,
    double vol_c, double dt, double alpha_biot, double inv_m_biot, double h_fs,
    double* res6_out) {
    const int32_t c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c < n) {
        gpu::kernel_biot_ltne_residual_body(
            c, cell_row_ptr, cell_nbr_idx, face_t_mech, face_t_darcy, face_t_therm,
            state6, state6_old, vol_c, dt, alpha_biot, inv_m_biot, h_fs, res6_out);
    }
}

__global__ void k_vibro_spmv(
    int32_t n,
    const int32_t* row_ptr, const int32_t* col_idx,
    const double* val_re, const double* val_im,
    const double* x_re, const double* x_im,
    double* y_re, double* y_im) {
    const int32_t row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row < n) {
        gpu::kernel_vibroacoustic_spmv_body(
            row, row_ptr, col_idx, val_re, val_im, x_re, x_im, y_re, y_im);
    }
}

template <typename T>
struct DevBuf {
    T* ptr = nullptr;
    size_t count = 0;
    bool alloc(size_t n) {
        count = n;
        return cudaMalloc(&ptr, n * sizeof(T)) == cudaSuccess;
    }
    bool upload(const std::vector<T>& h) {
        if (!alloc(h.size())) return false;
        return cudaMemcpy(ptr, h.data(), h.size() * sizeof(T), cudaMemcpyHostToDevice) == cudaSuccess;
    }
    bool download(std::vector<T>& h) const {
        h.resize(count);
        return cudaMemcpy(h.data(), ptr, count * sizeof(T), cudaMemcpyDeviceToHost) == cudaSuccess;
    }
    ~DevBuf() { if (ptr) cudaFree(ptr); }
};

}  // namespace

int32_t verify_phase5d_cuda_parity_gpu(
    int32_t n_items,
    double* max_err_out,
    double* cpu_ms_out,
    double* gpu_ms_out,
    int32_t* gpu_used_out) {
    if (n_items < 16 || !max_err_out || !cpu_ms_out || !gpu_ms_out) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count <= 0) {
        if (gpu_used_out) *gpu_used_out = 0;
        return CFD_SOLVER_INVARIANT_VIOLATED;
    }
    if (gpu_used_out) *gpu_used_out = 1;

    const int32_t n = n_items;
    const int threads = 128;
    const int blocks = (n + threads - 1) / threads;
    cudaEvent_t ev0, ev1;
    cudaEventCreate(&ev0);
    cudaEventCreate(&ev1);

    // ---- Kernel 0: Messinger Icing ----
    {
        std::vector<double> area(n, 0.01), h_c(n), beta(n), q_anti(n, 0.0), b_ice(n, 1e-4);
        std::vector<double> m_rb_prev(n, 2e-3), t_rb_prev(n, 273.15);
        std::vector<int32_t> up_row(n + 1, 0), up_col;
        std::vector<double> up_frac;
        for (int32_t i = 0; i < n; ++i) {
            h_c[i] = 180.0 + 40.0 * std::sin(0.1 * i);
            beta[i] = 0.25 + 0.5 * (static_cast<double>(i % 8) / 8.0);
            up_row[i] = static_cast<int32_t>(up_col.size());
            if (i > 0) { up_col.push_back(i - 1); up_frac.push_back(0.8); }
        }
        up_row[n] = static_cast<int32_t>(up_col.size());
        if (up_col.empty()) { up_col.push_back(0); up_frac.push_back(0.0); }

        std::vector<double> tc(n), fc(n), mc(n), rc(n);
        const auto t0 = std::chrono::steady_clock::now();
        for (int32_t i = 0; i < n; ++i) {
            gpu::kernel_messinger_icing_body(
                i, area.data(), h_c.data(), beta.data(), q_anti.data(), b_ice.data(),
                up_row.data(), up_col.data(), up_frac.data(), m_rb_prev.data(), t_rb_prev.data(),
                268.15, 268.15, 101325.0, 80.0, 5e-4, 0.9, 50.0, 2.2, 333500.0,
                tc.data(), fc.data(), mc.data(), rc.data());
        }
        cpu_ms_out[0] = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0).count();

        DevBuf<double> d_area, d_hc, d_beta, d_qa, d_b, d_uf, d_mrb, d_trb, d_t, d_f, d_m, d_r;
        DevBuf<int32_t> d_ur, d_uc;
        d_area.upload(area); d_hc.upload(h_c); d_beta.upload(beta); d_qa.upload(q_anti);
        d_b.upload(b_ice); d_ur.upload(up_row); d_uc.upload(up_col); d_uf.upload(up_frac);
        d_mrb.upload(m_rb_prev); d_trb.upload(t_rb_prev);
        d_t.alloc(n); d_f.alloc(n); d_m.alloc(n); d_r.alloc(n);

        cudaEventRecord(ev0);
        k_icing_gather<<<blocks, threads>>>(
            n, d_area.ptr, d_hc.ptr, d_beta.ptr, d_qa.ptr, d_b.ptr,
            d_ur.ptr, d_uc.ptr, d_uf.ptr, d_mrb.ptr, d_trb.ptr,
            268.15, 268.15, 101325.0, 80.0, 5e-4, 0.9, 50.0, 2.2, 333500.0,
            d_t.ptr, d_f.ptr, d_m.ptr, d_r.ptr);
        cudaEventRecord(ev1);
        cudaEventSynchronize(ev1);
        float ms = 0.0f; cudaEventElapsedTime(&ms, ev0, ev1);
        gpu_ms_out[0] = static_cast<double>(ms);

        std::vector<double> tg, fg, mg, rg;
        d_t.download(tg); d_f.download(fg); d_m.download(mg); d_r.download(rg);
        double merr = 0.0;
        for (int32_t i = 0; i < n; ++i) {
            merr = std::max(merr, std::abs(tc[i] - tg[i]) / std::max(std::abs(tc[i]), 1.0));
            merr = std::max(merr, std::abs(fc[i] - fg[i]));
            merr = std::max(merr, std::abs(mc[i] - mg[i]));
            merr = std::max(merr, std::abs(rc[i] - rg[i]));
        }
        max_err_out[0] = merr;
    }

    // ---- Kernel 1: Hybrid V-DUGKS Face Flux ----
    {
        const int32_t nd = 16;
        std::vector<int32_t> own(n), nei(n), c2d(n);
        std::vector<double> cu(n), cdudy(n), vy(nd), wy(nd);
        int32_t n_sparse = 0;
        for (int32_t i = 0; i < n; ++i) {
            own[i] = i;
            nei[i] = (i + 1) % n;
            c2d[i] = (i % 2 == 0) ? (n_sparse++) : -1;
            cu[i] = 0.5 + 0.3 * std::sin(0.05 * i);
            cdudy[i] = 0.2 * std::cos(0.05 * i);
        }
        for (int32_t k = 0; k < nd; ++k) {
            vy[k] = -2.5 + 5.0 * (static_cast<double>(k) + 0.5) / nd;
            wy[k] = std::exp(-vy[k] * vy[k]) / nd;
        }
        std::vector<double> gp(static_cast<size_t>(n_sparse) * nd, 0.0);
        for (size_t i = 0; i < gp.size(); ++i) gp[i] = 0.4 + 0.1 * std::sin(0.03 * i);

        std::vector<double> fuc(n), fqc(n);
        const auto t0 = std::chrono::steady_clock::now();
        for (int32_t i = 0; i < n; ++i) {
            gpu::kernel_vdugks_face_flux_body(
                i, nd, own.data(), nei.data(), c2d.data(), cu.data(), cdudy.data(),
                gp.data(), vy.data(), wy.data(), 0.25, 0.01, 1.0, fuc.data(), fqc.data());
        }
        cpu_ms_out[1] = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0).count();

        DevBuf<int32_t> d_own, d_nei, d_c2d;
        DevBuf<double> d_cu, d_cd, d_gp, d_vy, d_wy, d_fu, d_fq;
        d_own.upload(own); d_nei.upload(nei); d_c2d.upload(c2d);
        d_cu.upload(cu); d_cd.upload(cdudy); d_gp.upload(gp); d_vy.upload(vy); d_wy.upload(wy);
        d_fu.alloc(n); d_fq.alloc(n);

        cudaEventRecord(ev0);
        k_vdugks_gather<<<blocks, threads>>>(
            n, nd, d_own.ptr, d_nei.ptr, d_c2d.ptr, d_cu.ptr, d_cd.ptr,
            d_gp.ptr, d_vy.ptr, d_wy.ptr, 0.25, 0.01, 1.0, d_fu.ptr, d_fq.ptr);
        cudaEventRecord(ev1);
        cudaEventSynchronize(ev1);
        float ms = 0.0f; cudaEventElapsedTime(&ms, ev0, ev1);
        gpu_ms_out[1] = static_cast<double>(ms);

        std::vector<double> fug, fqg;
        d_fu.download(fug); d_fq.download(fqg);
        double merr = 0.0;
        for (int32_t i = 0; i < n; ++i) {
            merr = std::max(merr, std::abs(fuc[i] - fug[i]));
            merr = std::max(merr, std::abs(fqc[i] - fqg[i]));
        }
        max_err_out[1] = merr;
    }

    // ---- Kernel 2: 6-DOF 3D Biot + LTNE Cell Residual ----
    {
        std::vector<int32_t> rptr(n + 1, 0), nbr;
        std::vector<double> tm, td, tt;
        for (int32_t i = 0; i < n; ++i) {
            rptr[i] = static_cast<int32_t>(nbr.size());
            if (i > 0) { nbr.push_back(i - 1); tm.push_back(1e6); td.push_back(1e-7); tt.push_back(20.0); }
            if (i + 1 < n) { nbr.push_back(i + 1); tm.push_back(1e6); td.push_back(1e-7); tt.push_back(20.0); }
        }
        rptr[n] = static_cast<int32_t>(nbr.size());
        std::vector<double> s6(6 * n), s6o(6 * n);
        for (int32_t i = 0; i < 6 * n; ++i) {
            s6[i] = 1.0 + 0.1 * std::sin(0.07 * i);
            s6o[i] = 0.95 + 0.1 * std::cos(0.07 * i);
        }

        std::vector<double> rc(6 * n, 0.0);
        const auto t0 = std::chrono::steady_clock::now();
        for (int32_t i = 0; i < n; ++i) {
            gpu::kernel_biot_ltne_residual_body(
                i, rptr.data(), nbr.data(), tm.data(), td.data(), tt.data(),
                s6.data(), s6o.data(), 1e-3, 0.05, 0.9, 1e-9, 5000.0, rc.data());
        }
        cpu_ms_out[2] = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0).count();

        DevBuf<int32_t> d_rp, d_nb;
        DevBuf<double> d_tm, d_td, d_tt, d_s, d_so, d_res;
        d_rp.upload(rptr); d_nb.upload(nbr); d_tm.upload(tm); d_td.upload(td); d_tt.upload(tt);
        d_s.upload(s6); d_so.upload(s6o); d_res.alloc(6 * n);

        cudaEventRecord(ev0);
        k_biot_ltne_gather<<<blocks, threads>>>(
            n, d_rp.ptr, d_nb.ptr, d_tm.ptr, d_td.ptr, d_tt.ptr,
            d_s.ptr, d_so.ptr, 1e-3, 0.05, 0.9, 1e-9, 5000.0, d_res.ptr);
        cudaEventRecord(ev1);
        cudaEventSynchronize(ev1);
        float ms = 0.0f; cudaEventElapsedTime(&ms, ev0, ev1);
        gpu_ms_out[2] = static_cast<double>(ms);

        std::vector<double> rg;
        d_res.download(rg);
        double merr = 0.0;
        for (int32_t i = 0; i < 6 * n; ++i) {
            merr = std::max(merr, std::abs(rc[i] - rg[i]) / std::max(std::abs(rc[i]), 1.0));
        }
        max_err_out[2] = merr;
    }

    // ---- Kernel 3: Complex C64 Vibroacoustic SpMV ----
    {
        std::vector<int32_t> rptr(n + 1, 0), col;
        std::vector<double> vre, vim;
        for (int32_t i = 0; i < n; ++i) {
            rptr[i] = static_cast<int32_t>(col.size());
            if (i > 0) { col.push_back(i - 1); vre.push_back(-1.0); vim.push_back(-0.05); }
            col.push_back(i); vre.push_back(2.0 - 0.1); vim.push_back(0.15);
            if (i + 1 < n) { col.push_back(i + 1); vre.push_back(-1.0); vim.push_back(-0.05); }
        }
        rptr[n] = static_cast<int32_t>(col.size());
        std::vector<double> xre(n), xim(n);
        for (int32_t i = 0; i < n; ++i) {
            xre[i] = std::cos(0.11 * i);
            xim[i] = std::sin(0.11 * i);
        }

        std::vector<double> yrc(n), yic(n);
        const auto t0 = std::chrono::steady_clock::now();
        for (int32_t i = 0; i < n; ++i) {
            gpu::kernel_vibroacoustic_spmv_body(
                i, rptr.data(), col.data(), vre.data(), vim.data(),
                xre.data(), xim.data(), yrc.data(), yic.data());
        }
        cpu_ms_out[3] = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0).count();

        DevBuf<int32_t> d_rp, d_col;
        DevBuf<double> d_vr, d_vi, d_xr, d_xi, d_yr, d_yi;
        d_rp.upload(rptr); d_col.upload(col); d_vr.upload(vre); d_vi.upload(vim);
        d_xr.upload(xre); d_xi.upload(xim); d_yr.alloc(n); d_yi.alloc(n);

        cudaEventRecord(ev0);
        k_vibro_spmv<<<blocks, threads>>>(
            n, d_rp.ptr, d_col.ptr, d_vr.ptr, d_vi.ptr, d_xr.ptr, d_xi.ptr, d_yr.ptr, d_yi.ptr);
        cudaEventRecord(ev1);
        cudaEventSynchronize(ev1);
        float ms = 0.0f; cudaEventElapsedTime(&ms, ev0, ev1);
        gpu_ms_out[3] = static_cast<double>(ms);

        std::vector<double> yrg, yig;
        d_yr.download(yrg); d_yi.download(yig);
        double merr = 0.0;
        for (int32_t i = 0; i < n; ++i) {
            merr = std::max(merr, std::abs(yrc[i] - yrg[i]));
            merr = std::max(merr, std::abs(yic[i] - yig[i]));
        }
        max_err_out[3] = merr;
    }

    cudaEventDestroy(ev0);
    cudaEventDestroy(ev1);
    return CFD_SOLVER_OK;
}

}  // namespace cfd_solver::phase5d
