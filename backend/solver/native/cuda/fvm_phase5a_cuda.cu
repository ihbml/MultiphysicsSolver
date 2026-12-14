#include "phase5a_cuda_kernels.cuh"
#include "phase5a_battery_koopman.hpp"

#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <vector>

namespace cfd_solver::phase5a_gpu {
namespace {

constexpr int kBlock = 256;

template <typename T>
struct DevArray {
    T* ptr = nullptr;
    ~DevArray() { if (ptr) cudaFree(ptr); }
    bool alloc(size_t n, const T* host_src = nullptr) {
        if (n == 0) return true;
        if (cudaMalloc(&ptr, n * sizeof(T)) != cudaSuccess) return false;
        if (host_src) {
            return cudaMemcpy(ptr, host_src, n * sizeof(T), cudaMemcpyHostToDevice) == cudaSuccess;
        }
        return cudaMemset(ptr, 0, n * sizeof(T)) == cudaSuccess;
    }
    bool copy_to_host(T* dst, size_t n) const {
        if (n == 0) return true;
        return cudaMemcpy(dst, ptr, n * sizeof(T), cudaMemcpyDeviceToHost) == cudaSuccess;
    }
};

double MaxRelDiff(const std::vector<double>& a, const std::vector<double>& b) {
    double err = 0.0;
    for (size_t i = 0; i < a.size(); ++i) {
        const double d = std::fabs(a[i] - b[i]);
        const double s = std::max(std::fabs(a[i]), 1.0);
        err = std::max(err, d / s);
    }
    return err;
}

}  // namespace

int run_phase5a_cuda_parity_gpu(
    int n_cells, double max_err_out[4], double cpu_ms_out[4], double gpu_ms_out[4]
) {
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count <= 0) return 0;

    const int nc = std::max(8, n_cells);
    const int grid = (nc + kBlock - 1) / kBlock;

    // 1. Kernel (a): Lorentz + Joule + Hodge
    {
        std::vector<int> rp(nc + 1), nb, fi;
        std::vector<double> sg, oc, wx, wy, wz, vol(nc, 1e-3), sig(nc, 1e5);
        std::vector<double> phi(nc), psi(nc), ux(nc), uy(nc), uz(nc), bx(nc), by(nc), bz(nc);
        std::vector<double> pbc(nc + 1, 0.0), pbf(nc + 1, 0.01);
        for (int c = 0; c < nc; ++c) {
            phi[c] = 0.05 * std::sin(0.1 * c); psi[c] = 0.01 * std::cos(0.1 * c);
            ux[c] = 1.0 + 0.1 * std::sin(0.2 * c); uy[c] = 0.2; uz[c] = -0.1;
            bx[c] = 0.3; by[c] = 1.2; bz[c] = 0.05 * c / nc;
            rp[c] = static_cast<int>(nb.size());
            if (c > 0) { nb.push_back(c - 1); fi.push_back(c); sg.push_back(-1.0); oc.push_back(1.0); wx.push_back(-0.5); wy.push_back(0.0); wz.push_back(0.0); }
            if (c + 1 < nc) { nb.push_back(c + 1); fi.push_back(c + 1); sg.push_back(+1.0); oc.push_back(1.0); wx.push_back(+0.5); wy.push_back(0.0); wz.push_back(0.0); }
        }
        rp[nc] = static_cast<int>(nb.size());
        std::vector<double> jx(nc), jy(nc), jz(nc), fx(nc), fy(nc), fz(nc), qj(nc), box(nc), boy(nc), boz(nc), db(nc);
        const auto t0 = std::chrono::steady_clock::now();
        for (int c = 0; c < nc; ++c) {
            kernel_lorentz_joule_hodge_body(
                c, rp.data(), nb.data(), fi.data(), sg.data(), oc.data(), wx.data(), wy.data(), wz.data(),
                vol.data(), sig.data(), phi.data(), pbc.data(), 0.0, 0.0, -0.5,
                ux.data(), uy.data(), uz.data(), bx.data(), by.data(), bz.data(), pbf.data(), psi.data(),
                jx.data(), jy.data(), jz.data(), fx.data(), fy.data(), fz.data(), qj.data(),
                box.data(), boy.data(), boz.data(), db.data());
        }
        cpu_ms_out[0] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

        DevArray<int> d_rp, d_nb, d_fi;
        DevArray<double> d_sg, d_oc, d_wx, d_wy, d_wz, d_vol, d_sig, d_phi, d_pbc, d_ux, d_uy, d_uz, d_bx, d_by, d_bz, d_pbf, d_psi;
        DevArray<double> d_jx, d_jy, d_jz, d_fx, d_fy, d_fz, d_qj, d_box, d_boy, d_boz, d_db;
        if (!d_rp.alloc(rp.size(), rp.data()) || !d_nb.alloc(nb.size(), nb.data()) || !d_fi.alloc(fi.size(), fi.data()) ||
            !d_sg.alloc(sg.size(), sg.data()) || !d_oc.alloc(oc.size(), oc.data()) ||
            !d_wx.alloc(wx.size(), wx.data()) || !d_wy.alloc(wy.size(), wy.data()) || !d_wz.alloc(wz.size(), wz.data()) ||
            !d_vol.alloc(nc, vol.data()) || !d_sig.alloc(nc, sig.data()) || !d_phi.alloc(nc, phi.data()) ||
            !d_pbc.alloc(pbc.size(), pbc.data()) || !d_ux.alloc(nc, ux.data()) || !d_uy.alloc(nc, uy.data()) ||
            !d_uz.alloc(nc, uz.data()) || !d_bx.alloc(nc, bx.data()) || !d_by.alloc(nc, by.data()) ||
            !d_bz.alloc(nc, bz.data()) || !d_pbf.alloc(pbf.size(), pbf.data()) || !d_psi.alloc(nc, psi.data()) ||
            !d_jx.alloc(nc) || !d_jy.alloc(nc) || !d_jz.alloc(nc) || !d_fx.alloc(nc) || !d_fy.alloc(nc) ||
            !d_fz.alloc(nc) || !d_qj.alloc(nc) || !d_box.alloc(nc) || !d_boy.alloc(nc) || !d_boz.alloc(nc) || !d_db.alloc(nc)) {
            return 0;
        }
        const auto g0 = std::chrono::steady_clock::now();
        cuda_lorentz_joule_hodge_kernel<<<grid, kBlock>>>(
            nc, d_rp.ptr, d_nb.ptr, d_fi.ptr, d_sg.ptr, d_oc.ptr, d_wx.ptr, d_wy.ptr, d_wz.ptr,
            d_vol.ptr, d_sig.ptr, d_phi.ptr, d_pbc.ptr, 0.0, 0.0, -0.5,
            d_ux.ptr, d_uy.ptr, d_uz.ptr, d_bx.ptr, d_by.ptr, d_bz.ptr, d_pbf.ptr, d_psi.ptr,
            d_jx.ptr, d_jy.ptr, d_jz.ptr, d_fx.ptr, d_fy.ptr, d_fz.ptr, d_qj.ptr,
            d_box.ptr, d_boy.ptr, d_boz.ptr, d_db.ptr);
        if (cudaDeviceSynchronize() != cudaSuccess) return 0;
        gpu_ms_out[0] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - g0).count();
        std::vector<double> g_qj(nc), g_fx(nc);
        d_qj.copy_to_host(g_qj.data(), nc);
        d_fx.copy_to_host(g_fx.data(), nc);
        max_err_out[0] = std::max(MaxRelDiff(qj, g_qj), MaxRelDiff(fx, g_fx));
    }

    // 2. Kernel (b): IMEX-MHD SpMV
    {
        std::vector<int> rp(nc + 1), ci;
        std::vector<double> vp, vm, xp(nc), xmx(nc), xmy(nc), xmz(nc), yp(nc), ymx(nc), ymy(nc), ymz(nc);
        for (int c = 0; c < nc; ++c) {
            xp[c] = std::sin(0.13 * c); xmx[c] = std::cos(0.11 * c); xmy[c] = 0.5; xmz[c] = -0.3;
            rp[c] = static_cast<int>(ci.size());
            if (c > 0) { ci.push_back(c - 1); vp.push_back(-0.5); vm.push_back(-0.2); }
            ci.push_back(c); vp.push_back(2.0); vm.push_back(1.5);
            if (c + 1 < nc) { ci.push_back(c + 1); vp.push_back(-0.5); vm.push_back(-0.2); }
        }
        rp[nc] = static_cast<int>(ci.size());
        const auto t0 = std::chrono::steady_clock::now();
        for (int c = 0; c < nc; ++c) {
            kernel_imex_mhd_spmv_body(c, rp.data(), ci.data(), vp.data(), vm.data(),
                                      xp.data(), xmx.data(), xmy.data(), xmz.data(),
                                      yp.data(), ymx.data(), ymy.data(), ymz.data());
        }
        cpu_ms_out[1] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

        DevArray<int> d_rp, d_ci;
        DevArray<double> d_vp, d_vm, d_xp, d_xmx, d_xmy, d_xmz, d_yp, d_ymx, d_ymy, d_ymz;
        if (!d_rp.alloc(rp.size(), rp.data()) || !d_ci.alloc(ci.size(), ci.data()) ||
            !d_vp.alloc(vp.size(), vp.data()) || !d_vm.alloc(vm.size(), vm.data()) ||
            !d_xp.alloc(nc, xp.data()) || !d_xmx.alloc(nc, xmx.data()) || !d_xmy.alloc(nc, xmy.data()) ||
            !d_xmz.alloc(nc, xmz.data()) || !d_yp.alloc(nc) || !d_ymx.alloc(nc) || !d_ymy.alloc(nc) || !d_ymz.alloc(nc)) {
            return 0;
        }
        const auto g0 = std::chrono::steady_clock::now();
        cuda_imex_mhd_spmv_kernel<<<grid, kBlock>>>(
            nc, d_rp.ptr, d_ci.ptr, d_vp.ptr, d_vm.ptr, d_xp.ptr, d_xmx.ptr, d_xmy.ptr, d_xmz.ptr,
            d_yp.ptr, d_ymx.ptr, d_ymy.ptr, d_ymz.ptr);
        if (cudaDeviceSynchronize() != cudaSuccess) return 0;
        gpu_ms_out[1] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - g0).count();
        std::vector<double> g_yp(nc), g_ymx(nc);
        d_yp.copy_to_host(g_yp.data(), nc);
        d_ymx.copy_to_host(g_ymx.data(), nc);
        max_err_out[1] = std::max(MaxRelDiff(yp, g_yp), MaxRelDiff(ymx, g_ymx));
    }

    // 3. Kernel (c): Koopman + BV + ROS2
    {
        cfd_solver::phase5a::KoopmanBasis kb(10);
        cfd_solver::phase5a::HatchardSpotnitzParams hs;
        cfd_solver::phase5a::TdfnParams tp;
        KoopmanRunawayPOD pod{};
        pod.M = kb.M;
        for (int m = 0; m < kb.M; ++m) pod.beta2[m] = kb.beta2[m];
        pod.r_tail = kb.r_tail; pod.R_p = tp.R_p_n; pod.D_s_0 = tp.D_s_n_0; pod.Ea_Ds = tp.Ea_Ds_n;
        pod.c_s_max = tp.c_s_max_n; pod.k_0 = tp.k_n_0; pod.Ea_k = tp.Ea_k_n; pod.R_film = tp.R_film_n;
        pod.a_s = tp.a_s_n(); pod.is_anode = 1; pod.rho_cp = hs.rho_cp;
        pod.A_sei = hs.A_sei; pod.Ea_sei = hs.Ea_sei; pod.H_sei = hs.H_sei; pod.W_c = hs.W_c;
        pod.A_ne = hs.A_ne; pod.Ea_ne = hs.Ea_ne; pod.H_ne = hs.H_ne; pod.t_sei_0 = hs.t_sei_0;
        pod.A_pe = hs.A_pe; pod.Ea_pe = hs.Ea_pe; pod.H_pe = hs.H_pe; pod.W_p = hs.W_p;
        pod.A_el = hs.A_el; pod.Ea_el = hs.Ea_el; pod.H_el = hs.H_el; pod.W_e = hs.W_e;

        std::vector<double> dphi(nc, 0.14), ce(nc, 1000.0), cavg(nc, 0.8 * tp.c_s_max_n);
        std::vector<double> modes(static_cast<size_t>(pod.M) * nc, 0.0), modes_o(modes.size(), 0.0);
        std::vector<double> csei(nc, 0.15), cne(nc, 0.75), ap(nc, 0.04), cel(nc, 1.0), tsei(nc, 0.033), T(nc, 340.0);
        std::vector<double> cavg_o(nc), csurf_o(nc), j_o(nc), q_o(nc), csei_o(nc), cne_o(nc), ap_o(nc), cel_o(nc), tsei_o(nc), T_o(nc);
        const auto t0 = std::chrono::steady_clock::now();
        for (int c = 0; c < nc; ++c) {
            kernel_koopman_bv_runaway_body(
                c, nc, 0.5, pod, dphi.data(), ce.data(), cavg.data(), modes.data(),
                csei.data(), cne.data(), ap.data(), cel.data(), tsei.data(), T.data(),
                cavg_o.data(), modes_o.data(), csurf_o.data(), j_o.data(), q_o.data(),
                csei_o.data(), cne_o.data(), ap_o.data(), cel_o.data(), tsei_o.data(), T_o.data());
        }
        cpu_ms_out[2] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

        DevArray<double> d_dphi, d_ce, d_cavg, d_modes, d_csei, d_cne, d_ap, d_cel, d_tsei, d_T;
        DevArray<double> o_cavg, o_modes, o_csurf, o_j, o_q, o_csei, o_cne, o_ap, o_cel, o_tsei, o_T;
        if (!d_dphi.alloc(nc, dphi.data()) || !d_ce.alloc(nc, ce.data()) || !d_cavg.alloc(nc, cavg.data()) ||
            !d_modes.alloc(modes.size(), modes.data()) || !d_csei.alloc(nc, csei.data()) || !d_cne.alloc(nc, cne.data()) ||
            !d_ap.alloc(nc, ap.data()) || !d_cel.alloc(nc, cel.data()) || !d_tsei.alloc(nc, tsei.data()) || !d_T.alloc(nc, T.data()) ||
            !o_cavg.alloc(nc) || !o_modes.alloc(modes.size()) || !o_csurf.alloc(nc) || !o_j.alloc(nc) || !o_q.alloc(nc) ||
            !o_csei.alloc(nc) || !o_cne.alloc(nc) || !o_ap.alloc(nc) || !o_cel.alloc(nc) || !o_tsei.alloc(nc) || !o_T.alloc(nc)) {
            return 0;
        }
        const auto g0 = std::chrono::steady_clock::now();
        cuda_koopman_bv_runaway_kernel<<<grid, kBlock>>>(
            nc, 0.5, pod, d_dphi.ptr, d_ce.ptr, d_cavg.ptr, d_modes.ptr,
            d_csei.ptr, d_cne.ptr, d_ap.ptr, d_cel.ptr, d_tsei.ptr, d_T.ptr,
            o_cavg.ptr, o_modes.ptr, o_csurf.ptr, o_j.ptr, o_q.ptr,
            o_csei.ptr, o_cne.ptr, o_ap.ptr, o_cel.ptr, o_tsei.ptr, o_T.ptr);
        if (cudaDeviceSynchronize() != cudaSuccess) return 0;
        gpu_ms_out[2] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - g0).count();
        std::vector<double> g_T(nc), g_cs(nc);
        o_T.copy_to_host(g_T.data(), nc);
        o_csurf.copy_to_host(g_cs.data(), nc);
        max_err_out[2] = std::max(MaxRelDiff(T_o, g_T), MaxRelDiff(csurf_o, g_cs));
    }

    // 4. Kernel (d): Electrolyzer Bubble/Leverett-J
    {
        ElectrolyzerPOD pod{};
        pod.is_fuel_cell = 0; pod.enable_bubbles = 1; pod.counter_current = 1;
        pod.T = 353.15; pod.p_H2 = 1.0; pod.p_O2 = 1.0; pod.a_H2O = 1.0; pod.A_0 = 1.0;
        pod.j0_a = 0.15; pod.j0_c = 500.0; pod.alpha_a = 0.85; pod.alpha_c = 0.75;
        pod.L_mem = 1.27e-4; pod.lambda_mem = 20.0; pod.L_cl_a = 8e-6; pod.L_cl_c = 6e-6;
        pod.kappa_cl_0 = 9.0; pod.R_contact = 1.5e-6;
        pod.j_bub_a = 15000.0; pod.j_bub_c = 22000.0; pod.beta_bub = 1.35;
        pod.c_sat_a = 0.35; pod.c_sat_c = 0.25; pod.theta_max = 0.90; pod.j_lim_fc = 25000.0;
        pod.porosity = 0.45; pod.K_abs = 2e-12; pod.theta_deg = 65.0;
        pod.sigma_lv = 0.0626; pod.mu_l = 3.55e-4; pod.mu_g = 2.2e-5;

        std::vector<double> jin(nc), sla(nc, 0.78), slc(nc, 0.85);
        for (int c = 0; c < nc; ++c) jin[c] = 1000.0 + 10000.0 * (static_cast<double>(c) / nc);
        std::vector<double> vc(nc), et(nc), ta(nc), tc(nc), aec(nc), nh2(nc), no2(nc), nh2o(nc), pc(nc), dc(nc);
        const auto t0 = std::chrono::steady_clock::now();
        for (int c = 0; c < nc; ++c) {
            kernel_electrolyzer_bubble_source_body(
                c, pod, jin.data(), sla.data(), slc.data(), vc.data(), et.data(), ta.data(), tc.data(),
                aec.data(), nh2.data(), no2.data(), nh2o.data(), pc.data(), dc.data());
        }
        cpu_ms_out[3] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

        DevArray<double> d_j, d_sla, d_slc, o_vc, o_et, o_ta, o_tc, o_aec, o_h2, o_o2, o_w, o_pc, o_dc;
        if (!d_j.alloc(nc, jin.data()) || !d_sla.alloc(nc, sla.data()) || !d_slc.alloc(nc, slc.data()) ||
            !o_vc.alloc(nc) || !o_et.alloc(nc) || !o_ta.alloc(nc) || !o_tc.alloc(nc) || !o_aec.alloc(nc) ||
            !o_h2.alloc(nc) || !o_o2.alloc(nc) || !o_w.alloc(nc) || !o_pc.alloc(nc) || !o_dc.alloc(nc)) {
            return 0;
        }
        const auto g0 = std::chrono::steady_clock::now();
        cuda_electrolyzer_bubble_source_kernel<<<grid, kBlock>>>(
            nc, pod, d_j.ptr, d_sla.ptr, d_slc.ptr, o_vc.ptr, o_et.ptr, o_ta.ptr, o_tc.ptr,
            o_aec.ptr, o_h2.ptr, o_o2.ptr, o_w.ptr, o_pc.ptr, o_dc.ptr);
        if (cudaDeviceSynchronize() != cudaSuccess) return 0;
        gpu_ms_out[3] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - g0).count();
        std::vector<double> g_vc(nc), g_dc(nc);
        o_vc.copy_to_host(g_vc.data(), nc);
        o_dc.copy_to_host(g_dc.data(), nc);
        max_err_out[3] = std::max(MaxRelDiff(vc, g_vc), MaxRelDiff(dc, g_dc));
    }

    return 1;
}

}  // namespace cfd_solver::phase5a_gpu
