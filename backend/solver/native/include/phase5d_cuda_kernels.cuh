#pragma once

#include <math.h>
#include <stdint.h>

#if defined(__CUDACC__)
  #define PHASE5D_HD __host__ __device__ __forceinline__
#else
  #define PHASE5D_HD inline
#endif

namespace cfd_solver::phase5d::gpu {

struct C64 {
    double re;
    double im;
    PHASE5D_HD C64() : re(0.0), im(0.0) {}
    PHASE5D_HD C64(double r, double i) : re(r), im(i) {}
};

PHASE5D_HD C64 c64_add(C64 a, C64 b) { return C64(a.re + b.re, a.im + b.im); }
PHASE5D_HD C64 c64_sub(C64 a, C64 b) { return C64(a.re - b.re, a.im - b.im); }
PHASE5D_HD C64 c64_mul(C64 a, C64 b) {
    return C64(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}

// ============================================================================
// Kernel (a): Gather-Only Messinger/Myers Icing + Upstream Runback CSR
// ============================================================================
PHASE5D_HD double psat_water_hd(double t_k) {
    double tc = t_k - 273.15;
    if (tc < -80.0) tc = -80.0;
    if (tc > 120.0) tc = 120.0;
    return 611.21 * exp((18.678 - tc / 234.5) * (tc / (257.14 + tc)));
}

PHASE5D_HD void kernel_messinger_icing_body(
    int32_t f,
    const double* area,
    const double* h_c,
    const double* beta,
    const double* q_anti,
    const double* b_ice,
    const int32_t* up_row_ptr,
    const int32_t* up_col_idx,
    const double* up_frac,
    const double* m_rb_prev,
    const double* t_rb_prev,
    double t_inf, double t_sub, double p_inf, double v_inf,
    double lwc, double rh_inf, double h_sub, double k_ice, double l_f,
    double* t_surf_out,
    double* f_freeze_out,
    double* m_ice_out,
    double* m_rb_out) {
    const double af = fmax(area[f], 1e-18);
    double m_rb_in = 0.0;
    double num_t = 0.0;
    const int32_t r0 = up_row_ptr[f];
    const int32_t r1 = up_row_ptr[f + 1];
    for (int32_t p = r0; p < r1; ++p) {
        const int32_t u = up_col_idx[p];
        const double flux = up_frac[p] * m_rb_prev[u] * area[u] / af;
        m_rb_in += flux;
        num_t += flux * t_rb_prev[u];
    }
    const double t_rb_in = (m_rb_in > 1e-15) ? (num_t / m_rb_in) : 273.15;
    const double rho_a = fmax(p_inf, 1000.0) / (287.058 * fmax(t_inf, 150.0));
    const double h_m = fmax(h_c[f], 1e-6) / (rho_a * 1004.5 * 0.8973215861);
    const double t_rec = t_inf + 0.89 * v_inf * v_inf / (2.0 * 1004.5);
    const double u_sub = (h_sub > 0.0)
        ? 1.0 / (1.0 / h_sub + fmax(b_ice[f], 0.0) / fmax(k_ice, 1e-6))
        : 0.0;
    const double rho_v_inf = rh_inf * psat_water_hd(t_inf) / (461.52 * fmax(t_inf, 150.0));
    const double rho_v_0 = psat_water_hd(273.15) / (461.52 * 273.15);

    const double m_imp = fmax(beta[f], 0.0) * fmax(lwc, 0.0) * fmax(v_inf, 0.0);
    const double m_in = m_imp + m_rb_in;
    if (m_in <= 1e-15) {
        t_surf_out[f] = (q_anti[f] + h_c[f] * t_rec + u_sub * t_sub) / fmax(h_c[f] + u_sub, 1e-12);
        f_freeze_out[f] = 0.0;
        m_ice_out[f] = 0.0;
        m_rb_out[f] = 0.0;
        return;
    }

    const double q_w = m_imp * (4217.6 * (t_inf - 273.15) + 0.5 * v_inf * v_inf) +
                       m_rb_in * 4217.6 * (t_rb_in - 273.15);
    const double m_ev0 = fmin(m_in, fmax(0.0, h_m * (rho_v_0 - rho_v_inf)));
    const double m_avail = fmax(0.0, m_in - m_ev0);
    const double q_f0 = q_anti[f] + q_w + h_c[f] * (t_rec - 273.15) -
                        u_sub * (273.15 - t_sub) - m_ev0 * 2.5008e6;
    const double q_f1 = q_f0 + m_avail * l_f;

    if (q_f1 <= 0.0) {
        // Rime: closed-form linearized shifted-dT around 273.15 K
        const double dT = q_f1 / fmax(h_c[f] + u_sub + m_avail * 2050.0, 1e-12);
        t_surf_out[f] = 273.15 + fmax(fmin(dT, 0.0), -100.0);
        f_freeze_out[f] = 1.0;
        m_ice_out[f] = m_avail;
        m_rb_out[f] = 0.0;
    } else if (q_f0 >= 0.0) {
        const double dT = q_f0 / fmax(h_c[f] + u_sub + m_avail * 4217.6, 1e-12);
        t_surf_out[f] = 273.15 + fmax(fmin(dT, 100.0), 0.0);
        f_freeze_out[f] = 0.0;
        m_ice_out[f] = 0.0;
        m_rb_out[f] = m_avail;
    } else {
        const double frac = fmax(0.0, fmin(1.0, -q_f0 / fmax(m_avail * l_f, 1e-30)));
        t_surf_out[f] = 273.15;
        f_freeze_out[f] = frac;
        m_ice_out[f] = frac * m_avail;
        m_rb_out[f] = (1.0 - frac) * m_avail;
    }
}

// ============================================================================
// Kernel (b): Gather-Only Hybrid V-DUGKS Face Flux + CE On-The-Fly
// ============================================================================
PHASE5D_HD void kernel_vdugks_face_flux_body(
    int32_t f,
    int32_t n_dvs,
    const int32_t* face_owner,
    const int32_t* face_neigh,
    const int32_t* cell_to_dvs,
    const double* cell_u,
    const double* cell_dudy,
    const double* g_plus_sparse,
    const double* vy_dvs,
    const double* wy_dvs,
    double tau,
    double dt_half,
    double a_x,
    double* flux_u_out,
    double* flux_q_out) {
    const int32_t cl = face_owner[f];
    const int32_t cr = face_neigh[f];
    const int32_t sl = cell_to_dvs[cl];
    const int32_t sr = cell_to_dvs[cr];
    const double c_g = (2.0 * tau) / (2.0 * tau + dt_half);
    const double c_eq = dt_half / (2.0 * tau + dt_half);

    double u_face = 0.0;
    double flux_u = 0.0;
    double flux_q = 0.0;

    // Pass 1: interface macro velocity u_face from upwind g_plus or CE on-the-fly.
    for (int32_t k = 0; k < n_dvs; ++k) {
        const double v = vy_dvs[k];
        double gb = 0.0;
        if (v >= 0.0) {
            gb = (sl >= 0)
                ? g_plus_sparse[sl * n_dvs + k]
                : (cell_u[cl] - tau * v * cell_dudy[cl] + tau * a_x);
        } else {
            gb = (sr >= 0)
                ? g_plus_sparse[sr * n_dvs + k]
                : (cell_u[cr] - tau * v * cell_dudy[cr] + tau * a_x);
        }
        u_face += wy_dvs[k] * gb;
    }
    const double eq_f = u_face + (dt_half + tau) * a_x;

    // Pass 2: assemble macro momentum & heat-flux moments without atomics.
    for (int32_t k = 0; k < n_dvs; ++k) {
        const double v = vy_dvs[k];
        double gb = 0.0;
        if (v >= 0.0) {
            gb = (sl >= 0)
                ? g_plus_sparse[sl * n_dvs + k]
                : (cell_u[cl] - tau * v * cell_dudy[cl] + tau * a_x);
        } else {
            gb = (sr >= 0)
                ? g_plus_sparse[sr * n_dvs + k]
                : (cell_u[cr] - tau * v * cell_dudy[cr] + tau * a_x);
        }
        const double gf = c_g * gb + c_eq * eq_f;
        const double vf = wy_dvs[k] * v * gf;
        flux_u += vf;
        flux_q += vf * (0.5 * v * v - 0.25);
    }
    flux_u_out[f] = flux_u;
    flux_q_out[f] = flux_q;
}

// ============================================================================
// Kernel (c): Gather-Only 6-DOF 3D Biot + LTNE Cell Residual
//   State per cell: [ux, uy, uz, p, Tf, Ts]
// ============================================================================
PHASE5D_HD void kernel_biot_ltne_residual_body(
    int32_t c,
    const int32_t* cell_row_ptr,
    const int32_t* cell_nbr_idx,
    const double* face_t_mech,
    const double* face_t_darcy,
    const double* face_t_therm,
    const double* state6,
    const double* state6_old,
    double vol_c,
    double dt,
    double alpha_biot,
    double inv_m_biot,
    double h_fs,
    double* res6_out) {
    const double* sc = state6 + 6 * c;
    const double* so = state6_old + 6 * c;
    double ru0 = 0.0, ru1 = 0.0, ru2 = 0.0;
    double rp = vol_c * inv_m_biot * (sc[3] - so[3]) / dt;
    double rtf = vol_c * h_fs * (sc[4] - sc[5]);
    double rts = vol_c * h_fs * (sc[5] - sc[4]);

    const int32_t r0 = cell_row_ptr[c];
    const int32_t r1 = cell_row_ptr[c + 1];
    for (int32_t p = r0; p < r1; ++p) {
        const int32_t nb = cell_nbr_idx[p];
        const double* sn = state6 + 6 * nb;
        const double tm = face_t_mech[p];
        const double td = face_t_darcy[p];
        const double tt = face_t_therm[p];
        ru0 += tm * (sc[0] - sn[0]) - alpha_biot * 0.5 * (sc[3] + sn[3]) * tm * 1e-4;
        ru1 += tm * (sc[1] - sn[1]);
        ru2 += tm * (sc[2] - sn[2]);
        rp += td * (sc[3] - sn[3]) + alpha_biot * (sn[0] - sc[0]) * td * 1e-2;
        rtf += tt * (sc[4] - sn[4]);
        rts += 4.0 * tt * (sc[5] - sn[5]);
    }
    double* out = res6_out + 6 * c;
    out[0] = ru0;
    out[1] = ru1;
    out[2] = ru2;
    out[3] = rp;
    out[4] = rtf;
    out[5] = rts;
}

// ============================================================================
// Kernel (d): Gather-Only Complex C64 Monolithic Vibroacoustic SpMV
// ============================================================================
PHASE5D_HD void kernel_vibroacoustic_spmv_body(
    int32_t row,
    const int32_t* row_ptr,
    const int32_t* col_idx,
    const double* val_re,
    const double* val_im,
    const double* x_re,
    const double* x_im,
    double* y_re,
    double* y_im) {
    C64 acc(0.0, 0.0);
    const int32_t r0 = row_ptr[row];
    const int32_t r1 = row_ptr[row + 1];
    for (int32_t p = r0; p < r1; ++p) {
        const int32_t col = col_idx[p];
        acc = c64_add(acc, c64_mul(C64(val_re[p], val_im[p]), C64(x_re[col], x_im[col])));
    }
    y_re[row] = acc.re;
    y_im[row] = acc.im;
}

}  // namespace cfd_solver::phase5d::gpu
