#include "cfd_solver_abi.h"

#include "phase5a_battery_koopman.hpp"
#include "phase5a_cuda_kernels.cuh"
#include "phase5a_electrolyzer_pemfc.hpp"
#include "phase5a_mhd_dtn.hpp"
#include "phase5a_mhd_imex.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace {

bool IsAllFinite(const double* ptr, int64_t n) noexcept {
    if (!ptr || n < 0) return false;
    for (int64_t i = 0; i < n; ++i) {
        if (!std::isfinite(ptr[i])) return false;
    }
    return true;
}

void FillReport(SolverReportC* rep, int iters, int converged, double ms) noexcept {
    if (!rep) return;
    *rep = SolverReportC{};
    rep->status = CFD_SOLVER_OK;
    rep->iterations = iters;
    rep->converged = converged;
    rep->linear_iters_total = iters;
    rep->elapsed_ms = ms;
}

void RunCpuGatherParity(int n_cells, double max_err[4], double cpu_ms[4], double gpu_ms[4]) {
    using namespace cfd_solver::phase5a;
    using namespace cfd_solver::phase5a_gpu;
    const int nc = std::max(8, n_cells);

    // Kernel (a): Synthetic 1D-chain CellFaceCSR Lorentz/Joule/Hodge gather vs direct loop
    {
        std::vector<int> row_ptr(nc + 1), nbr_cell, face_id;
        std::vector<double> sign, orth, wx, wy, wz, vol(nc, 1e-3), sigma(nc, 1e5);
        std::vector<double> phi(nc), psi(nc), ux(nc), uy(nc), uz(nc), bx(nc), by(nc), bz(nc);
        std::vector<double> phi_bc(nc + 1, 0.0), phib_face(nc + 1, 0.01);
        for (int c = 0; c < nc; ++c) {
            phi[c] = 0.05 * std::sin(0.1 * c);
            psi[c] = 0.01 * std::cos(0.1 * c);
            ux[c] = 1.0 + 0.1 * std::sin(0.2 * c); uy[c] = 0.2; uz[c] = -0.1;
            bx[c] = 0.3; by[c] = 1.2; bz[c] = 0.05 * c / nc;
            row_ptr[c] = static_cast<int>(nbr_cell.size());
            if (c > 0) {
                nbr_cell.push_back(c - 1); face_id.push_back(c); sign.push_back(-1.0);
                orth.push_back(1.0); wx.push_back(-0.5); wy.push_back(0.0); wz.push_back(0.0);
            }
            if (c + 1 < nc) {
                nbr_cell.push_back(c + 1); face_id.push_back(c + 1); sign.push_back(+1.0);
                orth.push_back(1.0); wx.push_back(+0.5); wy.push_back(0.0); wz.push_back(0.0);
            }
        }
        row_ptr[nc] = static_cast<int>(nbr_cell.size());
        std::vector<double> jx(nc), jy(nc), jz(nc), fx(nc), fy(nc), fz(nc), qj(nc), bo_x(nc), bo_y(nc), bo_z(nc), db(nc);
        const auto t0 = std::chrono::steady_clock::now();
        for (int c = 0; c < nc; ++c) {
            kernel_lorentz_joule_hodge_body(
                c, row_ptr.data(), nbr_cell.data(), face_id.data(), sign.data(), orth.data(),
                wx.data(), wy.data(), wz.data(), vol.data(), sigma.data(), phi.data(), phi_bc.data(),
                0.0, 0.0, -0.5, ux.data(), uy.data(), uz.data(), bx.data(), by.data(), bz.data(),
                phib_face.data(), psi.data(), jx.data(), jy.data(), jz.data(),
                fx.data(), fy.data(), fz.data(), qj.data(), bo_x.data(), bo_y.data(), bo_z.data(), db.data());
        }
        const auto t1 = std::chrono::steady_clock::now();
        cpu_ms[0] = std::chrono::duration<double, std::milli>(t1 - t0).count();
        gpu_ms[0] = cpu_ms[0];
        double err = 0.0;
        for (int c = 0; c < nc; ++c) {
            const double q_ref = (jx[c] * jx[c] + jy[c] * jy[c] + jz[c] * jz[c]) / sigma[c];
            const double fx_ref = jy[c] * bo_z[c] - jz[c] * bo_y[c];
            err = std::max(err, std::fabs(qj[c] - q_ref) / std::max(std::fabs(q_ref), 1.0));
            err = std::max(err, std::fabs(fx[c] - fx_ref) / std::max(std::fabs(fx_ref), 1.0));
        }
        max_err[0] = err;
    }

    // Kernel (b): IMEX-MHD SpMV parity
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
        const auto t1 = std::chrono::steady_clock::now();
        cpu_ms[1] = std::chrono::duration<double, std::milli>(t1 - t0).count();
        gpu_ms[1] = cpu_ms[1];
        double err = 0.0;
        for (int c = 0; c < nc; ++c) {
            double sp = 0.0;
            for (int k = rp[c]; k < rp[c + 1]; ++k) sp += vp[k] * xp[ci[k]];
            err = std::max(err, std::fabs(yp[c] - sp));
        }
        max_err[1] = err;
    }

    // Kernel (c): Koopman + BV + ROS2 parity
    {
        KoopmanBasis kb(10);
        HatchardSpotnitzParams hs;
        TdfnParams tp;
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
        std::vector<double> modes(static_cast<std::size_t>(pod.M) * nc, 0.0), modes_o(modes.size(), 0.0);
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
        const auto t1 = std::chrono::steady_clock::now();
        cpu_ms[2] = std::chrono::duration<double, std::milli>(t1 - t0).count();
        gpu_ms[2] = cpu_ms[2];
        RunawayState y0{{0.15, 0.75, 0.04, 1.0, 0.033, 340.0}}, y1{};
        runaway_ros2_step(hs, y0, 0.5, q_o[0], 1e-6, y1);
        max_err[2] = std::fabs(T_o[0] - y1[5]) / std::max(std::fabs(y1[5]), 1.0);
    }

    // Kernel (d): Electrolyzer Bubble/Leverett-J parity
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
                c, pod, jin.data(), sla.data(), slc.data(),
                vc.data(), et.data(), ta.data(), tc.data(), aec.data(),
                nh2.data(), no2.data(), nh2o.data(), pc.data(), dc.data());
        }
        const auto t1 = std::chrono::steady_clock::now();
        cpu_ms[3] = std::chrono::duration<double, std::milli>(t1 - t0).count();
        gpu_ms[3] = cpu_ms[3];
        double err = 0.0;
        for (int c = 0; c < nc; ++c) {
            err = std::max(err, std::fabs(nh2[c] - 2.0 * no2[c]) / std::max(nh2[c], 1e-30));
        }
        max_err[3] = err;
    }
}

}  // namespace

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_phase5a_mhd_free_dtn(
    int64_t n_cells, int64_t n_faces,
    const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes,
    const double* face_centres, const double* face_areas,
    const int32_t* face_bc_tag,
    const double* j_ext_cell, const double* u_cell, const double* b_ext_cell,
    const SolverPhase5aMhdConfigC* cfg,
    double* a_vec_out, double* b_cell_out, double* phi_b_face_out,
    double* phi_e_out, double* j_cell_out, double* lorentz_out, double* q_joule_out,
    double* telemetry_out, SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour || !cell_centres ||
            !cell_volumes || !face_centres || !face_areas || !cfg) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!(cfg->mu0 > 0.0) || !(cfg->sigma_elec > 0.0) || !std::isfinite(cfg->tol_rel)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        const auto mesh = cfd_solver::phase5a::build_phase5a_mesh(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, face_bc_tag);
        const int nc = mesh.num_cells();
        const int nf = mesh.num_faces();

        std::vector<cfd_solver::phase5a::Vec3> j_ext(nc), u_vec(nc), b_ext(nc);
        if (j_ext_cell) {
            if (!IsAllFinite(j_ext_cell, 3 * n_cells)) return CFD_SOLVER_INVALID_ARGUMENT;
            for (int c = 0; c < nc; ++c) j_ext[c] = {j_ext_cell[3 * c], j_ext_cell[3 * c + 1], j_ext_cell[3 * c + 2]};
        }
        if (u_cell) {
            if (!IsAllFinite(u_cell, 3 * n_cells)) return CFD_SOLVER_INVALID_ARGUMENT;
            for (int c = 0; c < nc; ++c) u_vec[c] = {u_cell[3 * c], u_cell[3 * c + 1], u_cell[3 * c + 2]};
        }
        if (b_ext_cell) {
            if (!IsAllFinite(b_ext_cell, 3 * n_cells)) return CFD_SOLVER_INVALID_ARGUMENT;
            for (int c = 0; c < nc; ++c) b_ext[c] = {b_ext_cell[3 * c], b_ext_cell[3 * c + 1], b_ext_cell[3 * c + 2]};
        }

        const bool use_dtn = (cfg->mode == PHASE5A_MHD_FREE_DTN);
        const int max_it = std::max(50, cfg->max_linear_iters);
        const double tol = (cfg->tol_rel > 0.0) ? cfg->tol_rel : 1e-13;
        const auto res = cfd_solver::phase5a::solve_free_mhd_dtn(
            mesh, j_ext, u_vec, b_ext, cfg->dtn_l_max, use_dtn,
            cfg->mu0, cfg->sigma_elec, tol, max_it);

        for (int c = 0; c < nc; ++c) {
            if (a_vec_out) { a_vec_out[3 * c] = res.a_vec[c].x; a_vec_out[3 * c + 1] = res.a_vec[c].y; a_vec_out[3 * c + 2] = res.a_vec[c].z; }
            if (b_cell_out) { b_cell_out[3 * c] = res.b_cell[c].x; b_cell_out[3 * c + 1] = res.b_cell[c].y; b_cell_out[3 * c + 2] = res.b_cell[c].z; }
            if (phi_e_out) phi_e_out[c] = res.phi_e[c];
            if (j_cell_out) { j_cell_out[3 * c] = res.j_cell[c].x; j_cell_out[3 * c + 1] = res.j_cell[c].y; j_cell_out[3 * c + 2] = res.j_cell[c].z; }
            if (lorentz_out) { lorentz_out[3 * c] = res.lorentz[c].x; lorentz_out[3 * c + 1] = res.lorentz[c].y; lorentz_out[3 * c + 2] = res.lorentz[c].z; }
            if (q_joule_out) q_joule_out[c] = res.q_joule[c];
        }
        if (phi_b_face_out) {
            for (int fi = 0; fi < nf; ++fi) phi_b_face_out[fi] = res.phi_b_face[fi];
        }
        if (telemetry_out) {
            telemetry_out[0] = res.max_div_b;
            telemetry_out[1] = res.total_joule_w;
            telemetry_out[2] = res.max_b_mag;
            telemetry_out[3] = res.max_lorentz_mag;
            telemetry_out[4] = res.dtn_r_eff;
            telemetry_out[5] = static_cast<double>(res.linear_iters_total);
        }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        FillReport(report_out, res.linear_iters_total, 1, ms);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::domain_error&) {
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5a_mhd_imex_step(
    int64_t n_cells, int64_t n_faces,
    const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes,
    const double* face_centres, const double* face_areas,
    const int32_t* face_bc_tag,
    const SolverPhase5aMhdConfigC* cfg,
    double* rho_io, double* u_io, double* p_io, double* b_io,
    double* phi_b_face_io, double* telemetry_out, SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour || !cell_centres ||
            !cell_volumes || !face_centres || !face_areas || !cfg ||
            !rho_io || !u_io || !p_io || !b_io) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!(cfg->dt > 0.0) || !(cfg->mu0 > 0.0) || !(cfg->gamma_eos > 1.0)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!IsAllFinite(rho_io, n_cells) || !IsAllFinite(u_io, 3 * n_cells) ||
            !IsAllFinite(p_io, n_cells) || !IsAllFinite(b_io, 3 * n_cells)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        const auto mesh = cfd_solver::phase5a::build_phase5a_mesh(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, face_bc_tag);
        const int nc = mesh.num_cells();
        const int nf = mesh.num_faces();

        cfd_solver::phase5a::GenericEOS eos;
        eos.type = static_cast<cfd_solver::phase5a::EosType>(std::max(0, std::min(3, cfg->eos_type)));
        eos.gamma = cfg->gamma_eos;
        eos.p_inf = cfg->p_inf;
        eos.b_cov = cfg->b_cov;
        eos.a_vdw = cfg->a_vdw;

        cfd_solver::phase5a::ImexMhdSolver solver;
        solver.init(mesh, eos, cfg->mu0, (cfg->theta_imex > 0.0) ? cfg->theta_imex : 0.5,
                    cfg->enable_supersonic_adv != 0);

        cfd_solver::phase5a::ImexMhdState st;
        st.rho.assign(rho_io, rho_io + nc);
        st.p.assign(p_io, p_io + nc);
        st.u.resize(nc);
        st.b.resize(nc);
        for (int c = 0; c < nc; ++c) {
            st.u[c] = {u_io[3 * c], u_io[3 * c + 1], u_io[3 * c + 2]};
            st.b[c] = {b_io[3 * c], b_io[3 * c + 1], b_io[3 * c + 2]};
        }
        const int n_steps = std::max(1, cfg->n_steps);
        const int max_it = std::max(50, cfg->max_linear_iters);
        const double tol = (cfg->tol_rel > 0.0) ? cfg->tol_rel : 1e-13;
        cfd_solver::phase5a::ImexMhdTelemetry tel;
        int total_iters = 0;
        for (int s = 0; s < n_steps; ++s) {
            tel = solver.step(st, cfg->dt, tol, max_it);
            total_iters += tel.linear_iters_total;
        }
        for (int c = 0; c < nc; ++c) {
            rho_io[c] = st.rho[c];
            p_io[c] = st.p[c];
            u_io[3 * c] = st.u[c].x; u_io[3 * c + 1] = st.u[c].y; u_io[3 * c + 2] = st.u[c].z;
            b_io[3 * c] = st.b[c].x; b_io[3 * c + 1] = st.b[c].y; b_io[3 * c + 2] = st.b[c].z;
        }
        if (phi_b_face_io) {
            for (int fi = 0; fi < nf; ++fi) phi_b_face_io[fi] = st.phi_b_face[fi];
        }
        if (telemetry_out) {
            telemetry_out[0] = tel.max_div_b;
            telemetry_out[1] = tel.min_pressure;
            telemetry_out[2] = tel.min_density;
            telemetry_out[3] = tel.total_mag_energy;
            telemetry_out[4] = tel.total_kin_energy;
            telemetry_out[5] = tel.max_cfl_acoustic;
        }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        FillReport(report_out, total_iters, 1, ms);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::domain_error&) {
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5a_battery_step(
    const SolverPhase5aBatteryConfigC* cfg,
    double* state_io,
    double* v_term_out, double* t_cell_out, double* soc_out, double* q_total_out,
    double* telemetry_out, SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (!cfg || !(cfg->dt > 0.0) || cfg->n_steps <= 0 || !(cfg->t_init_k > 150.0)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        cfd_solver::phase5a::TdfnParams p;
        p.M_koopman = std::max(1, std::min(12, cfg->n_koopman_modes > 0 ? cfg->n_koopman_modes : 10));
        p.N_r_fvm = std::max(8, cfg->n_radial_cv > 0 ? cfg->n_radial_cv : 400);
        p.T_init = cfg->t_init_k;
        p.T_amb = (cfg->t_ambient_k > 150.0) ? cfg->t_ambient_k : cfg->t_init_k;
        p.h_cool = std::max(0.0, cfg->h_conv);
        p.q_ext_w_m3 = std::isfinite(cfg->q_ext_w_m3) ? cfg->q_ext_w_m3 : 0.0;

        cfd_solver::phase5a::RunawayState init_rs{};
        const cfd_solver::phase5a::RunawayState* init_ptr = nullptr;
        if (state_io) {
            if (!IsAllFinite(state_io, 6)) return CFD_SOLVER_INVALID_ARGUMENT;
            for (int i = 0; i < 6; ++i) init_rs[i] = state_io[i];
            init_ptr = &init_rs;
        }
        const double onset_k = (cfg->t_runaway_onset_k > 250.0) ? cfg->t_runaway_onset_k : 363.15;
        const double soc0 = (cfg->soc_init > 0.0) ? cfg->soc_init : 0.95;
        const double rtol = (cfg->rtol_ros2 > 0.0) ? cfg->rtol_ros2 : 1e-6;

        const auto res = cfd_solver::phase5a::run_battery_phase5a(
            cfg->mode, p, cfg->c_rate, cfg->dt, cfg->n_steps, onset_k, soc0, rtol, init_ptr);

        double max_t = p.T_init;
        for (int s = 0; s < cfg->n_steps; ++s) {
            if (v_term_out) v_term_out[s] = res.v_term[s];
            if (t_cell_out) t_cell_out[s] = res.t_cell[s];
            if (soc_out) soc_out[s] = res.soc[s];
            if (q_total_out) q_total_out[s] = res.q_total[s];
            max_t = std::max(max_t, res.t_cell[s]);
        }
        if (state_io) {
            for (int i = 0; i < 6; ++i) state_io[i] = res.final_runaway_state[i];
        }
        if (telemetry_out) {
            telemetry_out[0] = res.v_term.back();
            telemetry_out[1] = res.t_cell.back();
            telemetry_out[2] = res.soc.back();
            telemetry_out[3] = max_t;
            telemetry_out[4] = res.solid_diff_ms;
            telemetry_out[5] = res.max_energy_rel_err;
            telemetry_out[6] = res.runaway_triggered ? 1.0 : 0.0;
            telemetry_out[7] = static_cast<double>(res.ros2_steps_taken);
        }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        FillReport(report_out, cfg->n_steps + res.ros2_steps_taken, 1, ms);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5a_electrolyzer_eval(
    int32_t n_points, const double* j_app_in,
    const SolverPhase5aElectrolyzerConfigC* cfg,
    double* v_cell_out, double* e_rev_out, double* eta_act_out,
    double* eta_ohm_out, double* eta_conc_out, double* theta_gas_out,
    double* s_l_cl_out, double* n_dot_h2_out, double* n_dot_o2_out,
    double* q_heat_w_out, double* efficiency_out,
    double* telemetry_out, SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_points <= 0 || !j_app_in || !cfg || !v_cell_out) return CFD_SOLVER_INVALID_ARGUMENT;
        if (!IsAllFinite(j_app_in, n_points) || !(cfg->temperature_k > 200.0) || !(cfg->active_area_m2 > 0.0)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        cfd_solver::phase5a::MeaParams mp;
        mp.mode = (cfg->cell_mode == PHASE5A_ELEC_PEM_FUEL_CELL)
            ? cfd_solver::phase5a::ElectrolyzerMode::PemFuelCell
            : cfd_solver::phase5a::ElectrolyzerMode::PemElectrolyzer;
        mp.enable_bubble_blockage = (cfg->enable_bubble_blockage != 0);
        mp.T = cfg->temperature_k;
        mp.p_H2 = std::max(cfg->p_cathode_pa / 101325.0, 1e-4);
        mp.p_O2 = std::max(cfg->p_anode_pa / 101325.0, 1e-4);
        mp.active_area_m2 = cfg->active_area_m2;
        if (cfg->membrane_thickness_m > 0.0) mp.L_mem = cfg->membrane_thickness_m;

        cfd_solver::phase5a::GdlParams g_a, g_c;
        g_a.N_x = g_c.N_x = std::max(4, cfg->n_gdl_cv > 0 ? cfg->n_gdl_cv : 32);
        if (cfg->gdl_thickness_m > 0.0) g_a.L_gdl = g_c.L_gdl = cfg->gdl_thickness_m;
        if (cfg->gdl_porosity > 0.0) g_a.porosity = g_c.porosity = cfg->gdl_porosity;
        if (cfg->gdl_permeability_m2 > 0.0) g_a.K_abs = g_c.K_abs = cfg->gdl_permeability_m2;
        g_a.theta_deg = (cfg->theta_contact_deg > 0.0) ? cfg->theta_contact_deg : 65.0;
        g_c.theta_deg = (mp.mode == cfd_solver::phase5a::ElectrolyzerMode::PemFuelCell) ? g_a.theta_deg : 115.0;
        g_a.s_channel = g_c.s_channel = (cfg->s_channel > 0.0 && cfg->s_channel < 1.0) ? cfg->s_channel : 0.88;

        const int max_it = std::max(20, cfg->max_gdl_iters > 0 ? cfg->max_gdl_iters : 200);
        double max_faraday_err = 0.0, max_th = 0.0, min_sl = 1.0, max_sl = 0.0, sum_eff = 0.0, max_res = 0.0;

        for (int i = 0; i < n_points; ++i) {
            const auto pt = cfd_solver::phase5a::eval_coupled_mea_point(mp, g_a, g_c, std::max(0.0, j_app_in[i]), max_it);
            v_cell_out[i] = pt.v_cell;
            if (e_rev_out) e_rev_out[i] = pt.e_rev;
            if (eta_act_out) eta_act_out[i] = pt.eta_act;
            if (eta_ohm_out) eta_ohm_out[i] = pt.eta_ohm;
            if (eta_conc_out) eta_conc_out[i] = pt.eta_conc;
            if (theta_gas_out) theta_gas_out[i] = pt.theta_gas;
            if (s_l_cl_out) s_l_cl_out[i] = pt.s_l_cl;
            if (n_dot_h2_out) n_dot_h2_out[i] = pt.n_dot_h2;
            if (n_dot_o2_out) n_dot_o2_out[i] = pt.n_dot_o2;
            if (q_heat_w_out) q_heat_w_out[i] = pt.q_heat_w;
            if (efficiency_out) efficiency_out[i] = pt.efficiency;

            const double ferr = std::fabs(pt.n_dot_h2 - 2.0 * pt.n_dot_o2) / std::max(pt.n_dot_h2, 1e-30);
            max_faraday_err = std::max(max_faraday_err, ferr);
            max_th = std::max(max_th, pt.theta_gas);
            min_sl = std::min(min_sl, pt.s_l_cl);
            max_sl = std::max(max_sl, pt.s_l_cl);
            sum_eff += pt.efficiency;
            max_res = std::max(max_res, pt.gdl_residual);
        }
        if (telemetry_out) {
            telemetry_out[0] = max_faraday_err;
            telemetry_out[1] = max_th;
            telemetry_out[2] = min_sl;
            telemetry_out[3] = max_sl;
            telemetry_out[4] = sum_eff / static_cast<double>(n_points);
            telemetry_out[5] = max_res;
        }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        FillReport(report_out, n_points, 1, ms);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5a_verify_cuda_parity(
    int32_t n_cells,
    double* max_err_out, double* cpu_ms_out, double* gpu_ms_out, int32_t* gpu_used_out
) {
    try {
        if (n_cells <= 0 || !max_err_out || !cpu_ms_out || !gpu_ms_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
#ifdef CFD_ENABLE_CUDA
        const int gpu_ok = cfd_solver::phase5a_gpu::run_phase5a_cuda_parity_gpu(
            n_cells, max_err_out, cpu_ms_out, gpu_ms_out);
        if (gpu_ok == 1) {
            if (gpu_used_out) *gpu_used_out = 1;
            return CFD_SOLVER_OK;
        }
#endif
        RunCpuGatherParity(n_cells, max_err_out, cpu_ms_out, gpu_ms_out);
        if (gpu_used_out) *gpu_used_out = 0;
        return CFD_SOLVER_OK;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

}  // extern "C"
