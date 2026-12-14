#pragma once

// Dual-target (CPU C++20/OpenMP + CUDA NVCC) zero-atomic Gather-Only FP64
// kernels for Phase 5A (strictly zero `std::` calls inside EM_HD).

#include <math.h>
#include <cstddef>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef __CUDACC__
  #define P5A_HD __host__ __device__
  #define P5A_GLOBAL __global__
  #define P5A_INLINE __forceinline__
#else
  #define P5A_HD
  #define P5A_GLOBAL
  #define P5A_INLINE inline
#endif

namespace cfd_solver::phase5a_gpu {

static constexpr double kF_cu = 96485.3321233100184;
static constexpr double kR_cu = 8.31446261815324;
static constexpr double kPi_cu = 3.141592653589793238462643383279502884;
static constexpr double kTref_cu = 298.15;
static constexpr int kMaxKoopmanModes = 12;

P5A_HD P5A_INLINE double p5a_min(double a, double b) { return (a < b) ? a : b; }
P5A_HD P5A_INLINE double p5a_max(double a, double b) { return (a > b) ? a : b; }
P5A_HD P5A_INLINE double p5a_clamp(double v, double lo, double hi) {
    return (v < lo) ? lo : ((v > hi) ? hi : v);
}

// Kernel (a): CellFaceCSR Lorentz force + Joule heating + Hodge div(B)
P5A_HD P5A_INLINE void kernel_lorentz_joule_hodge_body(
    int c,
    const int* row_ptr, const int* nbr_cell, const int* face_id,
    const double* sign, const double* orth_coeff,
    const double* wls_wx, const double* wls_wy, const double* wls_wz,
    const double* vol, const double* sigma, const double* phi, const double* phi_bc_face,
    double E_ext_x, double E_ext_y, double E_ext_z,
    const double* ux, const double* uy, const double* uz,
    const double* Bx_star, const double* By_star, const double* Bz_star,
    const double* phiB_star_face, const double* psi,
    double* Jx_out, double* Jy_out, double* Jz_out,
    double* Fx_out, double* Fy_out, double* Fz_out,
    double* Q_joule_out,
    double* Bx_out, double* By_out, double* Bz_out,
    double* divB_out
) {
    const double phi_c = phi[c];
    const double psi_c = psi[c];
    double gphi_x = 0.0, gphi_y = 0.0, gphi_z = 0.0;
    double gpsi_x = 0.0, gpsi_y = 0.0, gpsi_z = 0.0;
    double flux_sum = 0.0;

    for (int k = row_ptr[c]; k < row_ptr[c + 1]; ++k) {
        const int nbr = nbr_cell[k];
        const int fi = face_id[k];
        const double dphi = ((nbr >= 0) ? phi[nbr] : phi_bc_face[fi]) - phi_c;
        const double wx = wls_wx[k], wy = wls_wy[k], wz = wls_wz[k];
        gphi_x += wx * dphi; gphi_y += wy * dphi; gphi_z += wz * dphi;

        const double dpsi = (nbr >= 0) ? (psi[nbr] - psi_c) : 0.0;
        gpsi_x += wx * dpsi; gpsi_y += wy * dpsi; gpsi_z += wz * dpsi;
        flux_sum += sign[k] * phiB_star_face[fi] - ((nbr >= 0) ? (orth_coeff[k] * dpsi) : 0.0);
    }

    const double bx = Bx_star[c] - gpsi_x;
    const double by = By_star[c] - gpsi_y;
    const double bz = Bz_star[c] - gpsi_z;
    Bx_out[c] = bx; By_out[c] = by; Bz_out[c] = bz;
    divB_out[c] = flux_sum / vol[c];

    const double uxc = ux[c], uyc = uy[c], uzc = uz[c];
    const double sig = sigma[c];
    const double jx = sig * (-gphi_x + E_ext_x + (uyc * bz - uzc * by));
    const double jy = sig * (-gphi_y + E_ext_y + (uzc * bx - uxc * bz));
    const double jz = sig * (-gphi_z + E_ext_z + (uxc * by - uyc * bx));
    Jx_out[c] = jx; Jy_out[c] = jy; Jz_out[c] = jz;
    Fx_out[c] = jy * bz - jz * by;
    Fy_out[c] = jz * bx - jx * bz;
    Fz_out[c] = jx * by - jy * bx;
    Q_joule_out[c] = (sig > 1e-30) ? ((jx * jx + jy * jy + jz * jz) / sig) : 0.0;
}

// Kernel (b): IMEX-MHD Elliptic Pressure Helmholtz & Magnetic CSR SpMV
P5A_HD P5A_INLINE void kernel_imex_mhd_spmv_body(
    int c,
    const int* row_ptr, const int* col_idx,
    const double* val_p, const double* val_m,
    const double* x_p, const double* x_mx, const double* x_my, const double* x_mz,
    double* y_p, double* y_mx, double* y_my, double* y_mz
) {
    double sp = 0.0, smx = 0.0, smy = 0.0, smz = 0.0;
    for (int k = row_ptr[c]; k < row_ptr[c + 1]; ++k) {
        const int j = col_idx[k];
        const double ap = val_p[k], am = val_m[k];
        sp += ap * x_p[j];
        smx += am * x_mx[j];
        smy += am * x_my[j];
        smz += am * x_mz[j];
    }
    y_p[c] = sp; y_mx[c] = smx; y_my[c] = smy; y_mz[c] = smz;
}

// Kernel (c): Warp-Uniform Koopman Diffusion + Butler-Volmer + ROS2 Runaway
struct KoopmanRunawayPOD {
    int M;
    double beta2[kMaxKoopmanModes];
    double r_tail, R_p, D_s_0, Ea_Ds, c_s_max, k_0, Ea_k, R_film, a_s;
    int is_anode;
    double rho_cp;
    double A_sei, Ea_sei, H_sei, W_c;
    double A_ne, Ea_ne, H_ne, t_sei_0;
    double A_pe, Ea_pe, H_pe, W_p;
    double A_el, Ea_el, H_el, W_e;
};

P5A_HD P5A_INLINE double ocp_anode_cu(double x) {
    const double s = p5a_clamp(x, 1e-4, 0.9999);
    return 0.7222 + 0.1387 * s + 0.029 * ::sqrt(s) - 0.0172 / s
         + 0.0019 / ::pow(s, 1.5) + 0.2808 * ::exp(0.9 - 15.0 * s)
         - 0.7984 * ::exp(0.4465 * s - 0.4108);
}

P5A_HD P5A_INLINE double ocp_cathode_cu(double y) {
    const double s = p5a_clamp(y, 1e-4, 0.9999);
    return -0.8090 * s + 4.4875 - 0.0428 * ::tanh(18.5138 * (s - 0.5542))
         - 17.7326 * ::tanh(15.7890 * (s - 0.3117))
         + 17.5842 * ::tanh(15.9308 * (s - 0.3120));
}

P5A_HD P5A_INLINE double dUdT_anode_cu(double x) {
    const double s = p5a_clamp(x, 0.01, 0.99);
    return 1e-4 * (-1.1 + 1.8 * ::tanh(6.0 * (s - 0.35)) - 0.6 * s);
}

P5A_HD P5A_INLINE double dUdT_cathode_cu(double y) {
    const double s = p5a_clamp(y, 0.01, 0.99);
    const double d = (s - 0.55) / 0.18;
    return 1e-4 * (-0.9 + 1.2 * ::exp(-d * d) - 0.8 * s);
}

P5A_HD P5A_INLINE void runaway_eval_cu(
    const KoopmanRunawayPOD& p, const double y[6], double q_ext,
    double f[6], double J[6][6], bool need_jac
) {
    const double c_sei = y[0], c_ne = y[1], a_p = y[2], c_el = y[3], t_sei = y[4];
    const double T = p5a_max(y[5], 200.0);
    const double inv_RT = 1.0 / (kR_cu * T), inv_RT2 = inv_RT / T, inv_rcp = 1.0 / p.rho_cp;
    const double q1 = (p.H_sei * p.W_c) * inv_rcp, q2 = (p.H_ne * p.W_c) * inv_rcp;
    const double q3 = (p.H_pe * p.W_p) * inv_rcp, q4 = (p.H_el * p.W_e) * inv_rcp;
    const bool act1 = (c_sei > 0.0), act2 = (c_ne > 0.0), act3 = (a_p > 0.0 && a_p < 1.0), act4 = (c_el > 0.0);
    const double k1 = act1 ? p.A_sei * ::exp(-p.Ea_sei * inv_RT) : 0.0;
    const double k2 = act2 ? p.A_ne * ::exp(-p5a_max(t_sei, 0.0) / p.t_sei_0) * ::exp(-p.Ea_ne * inv_RT) : 0.0;
    const double k3 = act3 ? p.A_pe * ::exp(-p.Ea_pe * inv_RT) : 0.0;
    const double k4 = act4 ? p.A_el * ::exp(-p.Ea_el * inv_RT) : 0.0;
    const double R1 = act1 ? k1 * c_sei : 0.0, R2 = act2 ? k2 * c_ne : 0.0;
    const double R3 = act3 ? k3 * a_p * (1.0 - a_p) : 0.0, R4 = act4 ? k4 * c_el : 0.0;
    f[0] = -R1; f[1] = -R2; f[2] = +R3; f[3] = -R4; f[4] = +R2;
    f[5] = q1 * R1 + q2 * R2 + q3 * R3 + q4 * R4 + q_ext * inv_rcp;
    if (!need_jac) return;
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) J[i][j] = 0.0;
    const double d1c = act1 ? k1 : 0.0, d1T = R1 * p.Ea_sei * inv_RT2;
    const double d2c = act2 ? k2 : 0.0, d2t = (act2 && t_sei > 0.0) ? (-R2 / p.t_sei_0) : 0.0, d2T = R2 * p.Ea_ne * inv_RT2;
    const double d3a = act3 ? k3 * (1.0 - 2.0 * a_p) : 0.0, d3T = R3 * p.Ea_pe * inv_RT2;
    const double d4c = act4 ? k4 : 0.0, d4T = R4 * p.Ea_el * inv_RT2;
    J[0][0] = -d1c; J[0][5] = -d1T;
    J[1][1] = -d2c; J[1][4] = -d2t; J[1][5] = -d2T;
    J[2][2] = +d3a; J[2][5] = +d3T;
    J[3][3] = -d4c; J[3][5] = -d4T;
    J[4][1] = +d2c; J[4][4] = +d2t; J[4][5] = +d2T;
    J[5][0] = q1 * d1c; J[5][1] = q2 * d2c; J[5][2] = q3 * d3a;
    J[5][3] = q4 * d4c; J[5][4] = q2 * d2t;
    J[5][5] = q1 * d1T + q2 * d2T + q3 * d3T + q4 * d4T;
}

P5A_HD P5A_INLINE void solve_6x6_cu(const double M_in[6][6], const double b_in[6], double x[6]) {
    double A[6][7];
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) A[i][j] = M_in[i][j];
        A[i][6] = b_in[i];
    }
    for (int col = 0; col < 6; ++col) {
        int piv = col;
        double mx = ::fabs(A[col][col]);
        for (int r = col + 1; r < 6; ++r) {
            const double v = ::fabs(A[r][col]);
            if (v > mx) { mx = v; piv = r; }
        }
        if (piv != col) {
            for (int j = col; j < 7; ++j) { const double t = A[col][j]; A[col][j] = A[piv][j]; A[piv][j] = t; }
        }
        const double inv_p = 1.0 / A[col][col];
        for (int r = col + 1; r < 6; ++r) {
            const double fac = A[r][col] * inv_p;
            for (int j = col; j < 7; ++j) A[r][j] -= fac * A[col][j];
        }
    }
    for (int i = 5; i >= 0; --i) {
        double s = A[i][6];
        for (int j = i + 1; j < 6; ++j) s -= A[i][j] * x[j];
        x[i] = s / A[i][i];
    }
}

P5A_HD P5A_INLINE void kernel_koopman_bv_runaway_body(
    int c, int n_cells, double dt, const KoopmanRunawayPOD& p,
    const double* dphi_in, const double* ce_in, const double* c_avg_in, const double* modes_soa_in,
    const double* c_sei_in, const double* c_ne_in, const double* alpha_p_in,
    const double* c_el_in, const double* t_sei_in, const double* T_in,
    double* c_avg_out, double* modes_soa_out, double* c_surf_out, double* j_bv_out, double* q_echem_out,
    double* c_sei_out, double* c_ne_out, double* alpha_p_out,
    double* c_el_out, double* t_sei_out, double* T_out
) {
    const double T0 = T_in[c];
    const double inv_T_diff = (1.0 / kTref_cu) - (1.0 / T0);
    const double Ds = p.D_s_0 * ::exp((p.Ea_Ds / kR_cu) * inv_T_diff);
    const double kT = p.k_0 * ::exp((p.Ea_k / kR_cu) * inv_T_diff);
    const double inv_Rp = 1.0 / p.R_p, d_over_r2 = Ds * inv_Rp * inv_Rp;

    double decay[kMaxKoopmanModes], gain[kMaxKoopmanModes], m_old[kMaxKoopmanModes];
    const double cavg0 = c_avg_in[c];
    double c_free = cavg0, sum_g = 0.0;
    for (int m = 0; m < p.M; ++m) {
        const double lam = d_over_r2 * p.beta2[m], z = lam * dt;
        const double em = ::exp(-z), gm = (z > 1e-12) ? (2.0 * inv_Rp * (-::expm1(-z)) / lam) : (2.0 * inv_Rp * dt * (1.0 - 0.5 * z));
        const double am = modes_soa_in[m * n_cells + c];
        decay[m] = em; gain[m] = gm; m_old[m] = am;
        c_free += em * am; sum_g += gm;
    }
    const double avg_gain = 3.0 * dt * inv_Rp, tail_gain = p.r_tail * (p.R_p / Ds);
    const double gamma_s = avg_gain + sum_g + tail_gain;

    const double dphi = dphi_in[c], ce = p5a_max(ce_in[c], 1e-3), cmax = p.c_s_max;
    const double c_lo = 1e-3 * cmax, c_hi = 0.999 * cmax;
    const double j_max = (c_free - c_lo) / gamma_s, j_min = (c_free - c_hi) / gamma_s;
    const double f_half = 0.5 * kF_cu / (kR_cu * T0);

    double j = 0.0;
    for (int it = 0; it < 12; ++it) {
        const double cs_raw = c_free - gamma_s * j;
        const double cs = p5a_clamp(cs_raw, c_lo, c_hi), sto = cs / cmax;
        const double dUdT = p.is_anode ? dUdT_anode_cu(sto) : dUdT_cathode_cu(sto);
        const double U = (p.is_anode ? ocp_anode_cu(sto) : ocp_cathode_cu(sto)) + (T0 - kTref_cu) * dUdT;
        const double eps = 1e-6, sc = p5a_clamp(sto, 2e-4, 0.9998);
        const double dU_dsto = p.is_anode
            ? (ocp_anode_cu(sc + eps) - ocp_anode_cu(sc - eps)) / (2.0 * eps)
            : (ocp_cathode_cu(sc + eps) - ocp_cathode_cu(sc - eps)) / (2.0 * eps);
        const double arg = p5a_clamp(f_half * (dphi - U - p.R_film * kF_cu * j), -30.0, 30.0);
        const double sh = ::sinh(arg), ch = ::cosh(arg);
        const double prod = p5a_max(ce * cs * (cmax - cs), 1e-20), sp = ::sqrt(prod), i0 = 2.0 * kT * sp;
        const double dcs_dj = (cs_raw > c_lo && cs_raw < c_hi) ? (-gamma_s) : 0.0;
        const double dF_dj = 1.0 - (((kT * ce * (cmax - 2.0 * cs) / sp) * dcs_dj) * sh
                           + i0 * ch * f_half * (-(dU_dsto / cmax) * dcs_dj - p.R_film * kF_cu));
        double j_next = j - (j - i0 * sh) / dF_dj;
        if (j_next > j_max) j_next = 0.5 * (j + j_max);
        if (j_next < j_min) j_next = 0.5 * (j + j_min);
        j = j_next;
    }

    const double cavg_new = cavg0 - avg_gain * j;
    double s_mod = 0.0;
    for (int m = 0; m < p.M; ++m) {
        const double mn = decay[m] * m_old[m] - gain[m] * j;
        modes_soa_out[m * n_cells + c] = mn;
        s_mod += mn;
    }
    const double cs_final = cavg_new + s_mod - tail_gain * j;
    c_avg_out[c] = cavg_new; c_surf_out[c] = cs_final; j_bv_out[c] = j;

    const double sto_f = p5a_clamp(cs_final / cmax, 1e-4, 0.9999);
    const double dUdT_f = p.is_anode ? dUdT_anode_cu(sto_f) : dUdT_cathode_cu(sto_f);
    const double U_f = (p.is_anode ? ocp_anode_cu(sto_f) : ocp_cathode_cu(sto_f)) + (T0 - kTref_cu) * dUdT_f;
    const double q_echem = (p.a_s * kF_cu * j) * ((dphi - U_f) + T0 * dUdT_f);
    q_echem_out[c] = q_echem;

    const double gamma = 0.29289321881345247560;
    double y[6] = {c_sei_in[c], c_ne_in[c], alpha_p_in[c], c_el_in[c], t_sei_in[c], T0};
    double f0[6], f1[6], k1[6], k2[6], y_mid[6], rhs2[6], J[6][6], Mmat[6][6];
    runaway_eval_cu(p, y, q_echem, f0, J, true);
    for (int r = 0; r < 6; ++r)
        for (int col = 0; col < 6; ++col)
            Mmat[r][col] = ((r == col) ? 1.0 : 0.0) - gamma * dt * J[r][col];
    solve_6x6_cu(Mmat, f0, k1);
    for (int r = 0; r < 6; ++r) y_mid[r] = y[r] + dt * k1[r];
    runaway_eval_cu(p, y_mid, q_echem, f1, J, false);
    for (int r = 0; r < 6; ++r) rhs2[r] = f1[r] - 2.0 * k1[r];
    solve_6x6_cu(Mmat, rhs2, k2);
    c_sei_out[c] = y[0] + 1.5 * dt * k1[0] + 0.5 * dt * k2[0];
    c_ne_out[c] = y[1] + 1.5 * dt * k1[1] + 0.5 * dt * k2[1];
    alpha_p_out[c] = y[2] + 1.5 * dt * k1[2] + 0.5 * dt * k2[2];
    c_el_out[c] = y[3] + 1.5 * dt * k1[3] + 0.5 * dt * k2[3];
    t_sei_out[c] = y[4] + 1.5 * dt * k1[4] + 0.5 * dt * k2[4];
    T_out[c] = y[5] + 1.5 * dt * k1[5] + 0.5 * dt * k2[5];
}

// Kernel (d): Electrolyzer / PEMFC Faradaic Bubble-Blockage & Leverett-J Source
struct ElectrolyzerPOD {
    int is_fuel_cell, enable_bubbles, counter_current;
    double T, p_H2, p_O2, a_H2O, A_0, j0_a, j0_c, alpha_a, alpha_c;
    double L_mem, lambda_mem, L_cl_a, L_cl_c, kappa_cl_0, R_contact;
    double j_bub_a, j_bub_c, beta_bub, c_sat_a, c_sat_c, theta_max, j_lim_fc;
    double porosity, K_abs, theta_deg, sigma_lv, mu_l, mu_g;
};

P5A_HD P5A_INLINE double bubble_cov_cu(
    double j, double s_g, double j_bub, double beta, double c_sat, double theta_max, int enabled
) {
    if (!enabled || j <= 0.0) return 0.0;
    const double r = ::pow(j / j_bub, beta);
    const double num = r * (1.0 + c_sat * p5a_clamp(s_g, 0.0, 1.0));
    return p5a_clamp((num / (1.0 + num)) * 0.96, 0.0, theta_max);
}

P5A_HD P5A_INLINE void kernel_electrolyzer_bubble_source_body(
    int c, const ElectrolyzerPOD& p,
    const double* j_in, const double* s_l_a_in, const double* s_l_c_in,
    double* V_cell_out, double* eta_tot_out, double* theta_a_out, double* theta_c_out,
    double* A_ec_a_out, double* n_dot_H2_out, double* n_dot_O2_out, double* n_dot_H2O_out,
    double* p_c_out, double* D_c_out
) {
    const double j = j_in[c], sla = s_l_a_in[c], slc = s_l_c_in[c];
    const double E_rev = (1.229 - 0.9e-3 * (p.T - 298.15))
                       + (kR_cu * p.T / (2.0 * kF_cu)) * ::log((p.p_H2 * ::sqrt(p.p_O2)) / p.a_H2O);
    const double th_a = bubble_cov_cu(j, 1.0 - sla, p.j_bub_a, p.beta_bub, p.c_sat_a, p.theta_max, p.enable_bubbles);
    const double th_c = bubble_cov_cu(j, 1.0 - slc, p.j_bub_c, p.beta_bub, p.c_sat_c, p.theta_max, p.enable_bubbles);
    const double aec_a = p.A_0 * (1.0 - th_a), aec_c = p.A_0 * (1.0 - th_c);
    const double rt_f = (kR_cu * p.T) / kF_cu;
    const double eta_a = (j > 0.0) ? (rt_f / p.alpha_a) * ::asinh((j / p5a_max(aec_a, 1e-6)) / (2.0 * p.j0_a)) : 0.0;
    const double eta_c = (j > 0.0) ? (rt_f / p.alpha_c) * ::asinh((j / p5a_max(aec_c, 1e-6)) / (2.0 * p.j0_c)) : 0.0;
    const double sig_mem = (0.5139 * p.lambda_mem - 0.326) * ::exp(1268.0 * (1.0 / 303.0 - 1.0 / p.T));
    const double fa = p5a_max(1.0 - th_a, 0.05), fc = p5a_max(1.0 - th_c, 0.05);
    const double eta_ohm = j * ((p.L_mem / sig_mem) + (p.L_cl_a / (p.kappa_cl_0 * fa * ::sqrt(fa)))
                         + (p.L_cl_c / (p.kappa_cl_0 * fc * ::sqrt(fc))) + p.R_contact);

    double eta_conc = 0.0, eta_tot = 0.0, Vc = 0.0;
    if (!p.is_fuel_cell) {
        eta_conc = (j > 0.0) ? (0.5 * rt_f) * (::log(1.0 / fa) + ::log(1.0 / fc)) : 0.0;
        eta_tot = eta_a + eta_c + eta_ohm + eta_conc;
        Vc = E_rev + eta_tot;
    } else {
        const double rat = p5a_min(0.995, j / (p.j_lim_fc * p5a_max(1.0 - th_c, 0.1)));
        eta_conc = (j > 0.0) ? (-rt_f * ::log(1.0 - rat)) : 0.0;
        eta_tot = eta_a + eta_c + eta_ohm + eta_conc;
        Vc = E_rev - eta_tot;
    }

    const double theta_rad = p.theta_deg * (kPi_cu / 180.0);
    const bool hydro = (p.theta_deg > 90.0);
    const double cos_t = ::cos(theta_rad), sqrt_ek = ::sqrt(p.porosity / p.K_abs);
    const double sc0 = p5a_clamp(sla, 0.0, 1.0), u0 = hydro ? sc0 : (1.0 - sc0);
    const double pc = p.sigma_lv * cos_t * sqrt_ek * (1.417 * u0 - 2.120 * u0 * u0 + 1.263 * u0 * u0 * u0);
    const double sd = p5a_clamp(sla, 0.01, 0.99), ud = hydro ? sd : (1.0 - sd);
    const double dJ_abs = ::fabs(1.417 - 4.240 * ud + 3.789 * ud * ud);
    const double krl = sd * sd * sd, krg = (1.0 - sd) * (1.0 - sd) * (1.0 - sd);
    const double mob = p.counter_current
        ? (p.K_abs * ((krl / p.mu_l) * (krg / p.mu_g)) / ((krl / p.mu_l) + (krg / p.mu_g)))
        : (p.K_abs * krl / p.mu_l);

    V_cell_out[c] = Vc; eta_tot_out[c] = eta_tot; theta_a_out[c] = th_a; theta_c_out[c] = th_c;
    A_ec_a_out[c] = aec_a; n_dot_H2_out[c] = j / (2.0 * kF_cu); n_dot_O2_out[c] = j / (4.0 * kF_cu);
    n_dot_H2O_out[c] = (0.5 + 2.5 * p.lambda_mem / 22.0) * (j / kF_cu);
    p_c_out[c] = pc; D_c_out[c] = mob * p.sigma_lv * ::fabs(cos_t) * sqrt_ek * dJ_abs;
}

#ifdef __CUDACC__
P5A_GLOBAL void cuda_lorentz_joule_hodge_kernel(
    int n_cells, const int* row_ptr, const int* nbr_cell, const int* face_id,
    const double* sign, const double* orth_coeff,
    const double* wls_wx, const double* wls_wy, const double* wls_wz,
    const double* vol, const double* sigma, const double* phi, const double* phi_bc_face,
    double E_ext_x, double E_ext_y, double E_ext_z,
    const double* ux, const double* uy, const double* uz,
    const double* Bx_star, const double* By_star, const double* Bz_star,
    const double* phiB_star_face, const double* psi,
    double* Jx_out, double* Jy_out, double* Jz_out,
    double* Fx_out, double* Fy_out, double* Fz_out, double* Q_joule_out,
    double* Bx_out, double* By_out, double* Bz_out, double* divB_out
) {
    const int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c < n_cells) {
        kernel_lorentz_joule_hodge_body(
            c, row_ptr, nbr_cell, face_id, sign, orth_coeff, wls_wx, wls_wy, wls_wz,
            vol, sigma, phi, phi_bc_face, E_ext_x, E_ext_y, E_ext_z,
            ux, uy, uz, Bx_star, By_star, Bz_star, phiB_star_face, psi,
            Jx_out, Jy_out, Jz_out, Fx_out, Fy_out, Fz_out, Q_joule_out,
            Bx_out, By_out, Bz_out, divB_out);
    }
}

P5A_GLOBAL void cuda_imex_mhd_spmv_kernel(
    int n_cells, const int* row_ptr, const int* col_idx,
    const double* val_p, const double* val_m,
    const double* x_p, const double* x_mx, const double* x_my, const double* x_mz,
    double* y_p, double* y_mx, double* y_my, double* y_mz
) {
    const int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c < n_cells) {
        kernel_imex_mhd_spmv_body(c, row_ptr, col_idx, val_p, val_m,
                                  x_p, x_mx, x_my, x_mz, y_p, y_mx, y_my, y_mz);
    }
}

P5A_GLOBAL void cuda_koopman_bv_runaway_kernel(
    int n_cells, double dt, KoopmanRunawayPOD p,
    const double* dphi_in, const double* ce_in, const double* c_avg_in, const double* modes_soa_in,
    const double* c_sei_in, const double* c_ne_in, const double* alpha_p_in,
    const double* c_el_in, const double* t_sei_in, const double* T_in,
    double* c_avg_out, double* modes_soa_out, double* c_surf_out, double* j_bv_out, double* q_echem_out,
    double* c_sei_out, double* c_ne_out, double* alpha_p_out,
    double* c_el_out, double* t_sei_out, double* T_out
) {
    const int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c < n_cells) {
        kernel_koopman_bv_runaway_body(
            c, n_cells, dt, p, dphi_in, ce_in, c_avg_in, modes_soa_in,
            c_sei_in, c_ne_in, alpha_p_in, c_el_in, t_sei_in, T_in,
            c_avg_out, modes_soa_out, c_surf_out, j_bv_out, q_echem_out,
            c_sei_out, c_ne_out, alpha_p_out, c_el_out, t_sei_out, T_out);
    }
}

P5A_GLOBAL void cuda_electrolyzer_bubble_source_kernel(
    int n_cells, ElectrolyzerPOD p,
    const double* j_in, const double* s_l_a_in, const double* s_l_c_in,
    double* V_cell_out, double* eta_tot_out, double* theta_a_out, double* theta_c_out,
    double* A_ec_a_out, double* n_dot_H2_out, double* n_dot_O2_out, double* n_dot_H2O_out,
    double* p_c_out, double* D_c_out
) {
    const int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c < n_cells) {
        kernel_electrolyzer_bubble_source_body(
            c, p, j_in, s_l_a_in, s_l_c_in, V_cell_out, eta_tot_out, theta_a_out, theta_c_out,
            A_ec_a_out, n_dot_H2_out, n_dot_O2_out, n_dot_H2O_out, p_c_out, D_c_out);
    }
}
#endif

// Declaration for optional GPU parity runner implemented in cuda/fvm_phase5a_cuda.cu
int run_phase5a_cuda_parity_gpu(
    int n_cells, double max_err_out[4], double cpu_ms_out[4], double gpu_ms_out[4]
);

}  // namespace cfd_solver::phase5a_gpu
