#pragma once

#include "phase5a_battery_ros2.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace cfd_solver::phase5a {

inline constexpr double kFaraday = 96485.3321233100184;
inline constexpr double kGasR = 8.31446261815324;
inline constexpr double kBattPi = 3.141592653589793238462643383279502884;
inline constexpr double kBattTref = 298.15;

// ----------------------------------------------------------------------------
// 1. Training-Free Analytical Koopman Spectral Basis (M <= 12 + Rayleigh Tail)
// ----------------------------------------------------------------------------
struct KoopmanBasis {
    static constexpr int kMaxModes = 12;
    int M = 10;
    std::array<double, kMaxModes> beta{};
    std::array<double, kMaxModes> beta2{};
    double r_tail = 0.0;

    explicit KoopmanBasis(int n_modes = 10) { init(n_modes); }

    void init(int n_modes) {
        M = std::max(1, std::min(kMaxModes, n_modes));
        double sum_inv_b2 = 0.0;
        for (int m = 1; m <= M; ++m) {
            const double p = (static_cast<double>(m) + 0.5) * kBattPi;
            double b = p - 1.0 / p;
            for (int it = 0; it < 16; ++it) {
                const double sb = std::sin(b);
                const double cb = std::cos(b);
                const double db = (sb - b * cb) / (b * sb);
                b -= db;
                if (std::fabs(db) < 1e-15 * b) break;
            }
            beta[m - 1] = b;
            beta2[m - 1] = b * b;
            sum_inv_b2 += 1.0 / (b * b);
        }
        r_tail = 0.2 - 2.0 * sum_inv_b2;
    }

    struct StepCoeffs {
        std::array<double, kMaxModes> decay{};
        std::array<double, kMaxModes> gain{};
        double gamma_s = 0.0;
        double avg_gain = 0.0;
        double tail_gain = 0.0;
    };

    StepCoeffs make_step_coeffs(double d_s, double r_p, double dt) const noexcept {
        StepCoeffs sc;
        const double inv_rp = 1.0 / r_p;
        const double d_over_r2 = d_s * inv_rp * inv_rp;
        sc.avg_gain = 3.0 * dt * inv_rp;
        sc.tail_gain = r_tail * (r_p / d_s);
        double sum_g = 0.0;
        for (int m = 0; m < M; ++m) {
            const double lam = d_over_r2 * beta2[m];
            const double z = lam * dt;
            const double em = std::exp(-z);
            const double one_m_em = -std::expm1(-z);
            const double gm = (z > 1e-12) ? (2.0 * inv_rp * one_m_em / lam)
                                          : (2.0 * inv_rp * dt * (1.0 - 0.5 * z));
            sc.decay[m] = em;
            sc.gain[m] = gm;
            sum_g += gm;
        }
        sc.gamma_s = sc.avg_gain + sum_g + sc.tail_gain;
        return sc;
    }
};

// ----------------------------------------------------------------------------
// 2. Implicit 400-CV Spherical-Shell Radial FVM Reference (Delta-Form SDIRK2)
// ----------------------------------------------------------------------------
struct SphericalFvmGrid {
    int nr = 400;
    double r_p = 5e-6;
    double dr = 0.0;
    std::vector<double> vol, area_f, a, b, c, d1, d2, cp;
    double total_vol = 0.0;
    double surf_area = 0.0;

    void init(int nr_in, double rp_in) {
        nr = std::max(8, nr_in);
        r_p = rp_in;
        dr = rp_in / static_cast<double>(nr);
        vol.resize(nr);
        area_f.resize(nr);
        total_vol = (4.0 / 3.0) * kBattPi * rp_in * rp_in * rp_in;
        surf_area = 4.0 * kBattPi * rp_in * rp_in;
        for (int i = 0; i < nr; ++i) {
            const double r0 = static_cast<double>(i) * dr;
            const double r1 = static_cast<double>(i + 1) * dr;
            vol[i] = (4.0 / 3.0) * kBattPi * (r1 * r1 * r1 - r0 * r0 * r0);
            area_f[i] = 4.0 * kBattPi * r1 * r1;
        }
        a.resize(nr); b.resize(nr); c.resize(nr);
        d1.resize(nr); d2.resize(nr); cp.resize(nr);
    }

    void prepare_step(
        double d_s, double dt, const double* c_old,
        double* c_free_out, double* c_imp_out,
        double& c_free_surf, double& gamma_s
    ) {
        constexpr double gam = 0.29289321881345247560;
        const double inv_hg = 1.0 / (gam * dt);
        const double alpha = (1.0 - gam) / gam;
        const int n = nr;
        const double k_diff = d_s / dr;

        for (int i = 0; i < n; ++i) {
            const double fl = (i > 0) ? (k_diff * area_f[i - 1]) : 0.0;
            const double fr = (i < n - 1) ? (k_diff * area_f[i]) : 0.0;
            const double diag = vol[i] * inv_hg + fl + fr;
            a[i] = -fl;
            const double inv_p = (i == 0) ? (1.0 / diag) : (1.0 / (diag - a[i] * cp[i - 1]));
            b[i] = inv_p;
            cp[i] = (i < n - 1) ? (-fr * inv_p) : 0.0;
            double lc = 0.0;
            if (i > 0) lc += fl * (c_old[i - 1] - c_old[i]);
            if (i < n - 1) lc += fr * (c_old[i + 1] - c_old[i]);
            d1[i] = lc;
            c[i] = lc;
            d2[i] = (i == n - 1) ? surf_area : 0.0;
        }

        d1[0] *= b[0]; d2[0] *= b[0];
        for (int i = 1; i < n; ++i) {
            d1[i] = (d1[i] - a[i] * d1[i - 1]) * b[i];
            d2[i] = (d2[i] - a[i] * d2[i - 1]) * b[i];
        }
        c_free_out[n - 1] = d1[n - 1];
        c_imp_out[n - 1] = d2[n - 1];
        for (int i = n - 2; i >= 0; --i) {
            c_free_out[i] = d1[i] - cp[i] * c_free_out[i + 1];
            c_imp_out[i] = d2[i] - cp[i] * c_imp_out[i + 1];
        }

        for (int i = 0; i < n; ++i) {
            const double m_i = vol[i] * inv_hg;
            d1[i] = c[i] + m_i * alpha * c_free_out[i];
            d2[i] = m_i * alpha * c_imp_out[i] + ((i == n - 1) ? surf_area : 0.0);
        }
        d1[0] *= b[0]; d2[0] *= b[0];
        for (int i = 1; i < n; ++i) {
            d1[i] = (d1[i] - a[i] * d1[i - 1]) * b[i];
            d2[i] = (d2[i] - a[i] * d2[i - 1]) * b[i];
        }
        c_free_out[n - 1] = d1[n - 1];
        c_imp_out[n - 1] = d2[n - 1];
        for (int i = n - 2; i >= 0; --i) {
            c_free_out[i] = d1[i] - cp[i] * c_free_out[i + 1];
            c_imp_out[i] = d2[i] - cp[i] * c_imp_out[i + 1];
        }
        for (int i = 0; i < n; ++i) c_free_out[i] += c_old[i];

        c_free_surf = c_free_out[n - 1];
        gamma_s = c_imp_out[n - 1] + 0.5 * dr / d_s;
    }

    double volume_average(const double* cs) const noexcept {
        double s = 0.0;
        for (int i = 0; i < nr; ++i) s += vol[i] * cs[i];
        return s / total_vol;
    }
};

// ----------------------------------------------------------------------------
// 3. P2D-TDFN Constitutive Laws & Coupled Block-Tridiagonal Solver
// ----------------------------------------------------------------------------
struct TdfnParams {
    double L_n = 85.2e-6, L_sep = 12.0e-6, L_p = 75.6e-6;
    int N_n = 10, N_sep = 4, N_p = 10;
    int N_r_fvm = 400;
    int M_koopman = 10;
    double eps_s_n = 0.72, eps_e_n = 0.25, eps_e_sep = 0.47, eps_s_p = 0.665, eps_e_p = 0.335;
    double brugg_n = 1.5, brugg_sep = 1.5, brugg_p = 1.5;
    double R_p_n = 5.86e-6, R_p_p = 5.22e-6;
    double c_s_max_n = 33133.0, c_s_max_p = 63104.0;
    double sto_n_0 = 0.88, sto_p_0 = 0.27;
    double D_s_n_0 = 3.3e-14, D_s_p_0 = 2.2e-14;
    double Ea_Ds_n = 30000.0, Ea_Ds_p = 25000.0;
    double sigma_s_n = 215.0, sigma_s_p = 10.0;
    double k_n_0 = 6.716e-11, k_p_0 = 3.545e-11;
    double Ea_k_n = 35000.0, Ea_k_p = 30000.0;
    double R_film_n = 1.0e-3, R_film_p = 0.5e-3;
    double c_e_0 = 1000.0, t_plus = 0.38;
    double D_e_0 = 2.8e-10, Ea_De = 17000.0;
    double kappa_0 = 1.15, Ea_kappa = 15000.0;
    double rho_cp = 2.15e6;
    double T_init = 298.15, T_amb = 298.15, h_cool = 2.5;
    double q_ext_w_m3 = 0.0;
    double V_cutoff = 2.75, I_1C = 44.0;

    double a_s_n() const noexcept { return 3.0 * eps_s_n / R_p_n; }
    double a_s_p() const noexcept { return 3.0 * eps_s_p / R_p_p; }
    double L_tot() const noexcept { return L_n + L_sep + L_p; }
};

inline double batt_arrhenius(double v0, double ea, double t) noexcept {
    return v0 * std::exp((ea / kGasR) * (1.0 / kBattTref - 1.0 / t));
}

inline double dUdT_anode(double x) noexcept {
    const double s = std::max(0.01, std::min(0.99, x));
    return 1e-4 * (-1.1 + 1.8 * std::tanh(6.0 * (s - 0.35)) - 0.6 * s);
}

inline double dUdT_cathode(double y) noexcept {
    const double s = std::max(0.01, std::min(0.99, y));
    const double d = (s - 0.55) / 0.18;
    return 1e-4 * (-0.9 + 1.2 * std::exp(-d * d) - 0.8 * s);
}

inline void ocp_anode_T_and_deriv(double x, double t, double& u, double& du) noexcept {
    const double s = std::max(1e-4, std::min(0.9999, x));
    const double sq = std::sqrt(s);
    const double inv_s = 1.0 / s;
    const double inv_sq = 1.0 / sq;
    const double e1 = std::exp(0.9 - 15.0 * s);
    const double e2 = std::exp(0.4465 * s - 0.4108);
    const double sc = std::max(0.01, std::min(0.99, x));
    const double th = std::tanh(6.0 * (sc - 0.35));
    const double dudt = 1e-4 * (-1.1 + 1.8 * th - 0.6 * sc);
    const double d_dudt = (x > 0.01 && x < 0.99) ? (1e-4 * (10.8 * (1.0 - th * th) - 0.6)) : 0.0;
    u = 0.7222 + 0.1387 * s + 0.029 * sq - 0.0172 * inv_s
      + 0.0019 * inv_s * inv_sq + 0.2808 * e1 - 0.7984 * e2 + (t - kBattTref) * dudt;
    du = 0.1387 + 0.0145 * inv_sq + 0.0172 * inv_s * inv_s
       - 0.00285 * inv_s * inv_s * inv_sq - 4.212 * e1 - 0.3564856 * e2
       + (t - kBattTref) * d_dudt;
}

inline void ocp_cathode_T_and_deriv(double y, double t, double& u, double& du) noexcept {
    const double s = std::max(1e-4, std::min(0.9999, y));
    const double t1 = std::tanh(18.5138 * (s - 0.5542));
    const double t2 = std::tanh(15.7890 * (s - 0.3117));
    const double t3 = std::tanh(15.9308 * (s - 0.3120));
    const double sc = std::max(0.01, std::min(0.99, y));
    const double dd = (sc - 0.55) / 0.18;
    const double ed = std::exp(-dd * dd);
    const double dudt = 1e-4 * (-0.9 + 1.2 * ed - 0.8 * sc);
    const double d_dudt = (y > 0.01 && y < 0.99) ? (1e-4 * (-2.4 * dd * ed / 0.18 - 0.8)) : 0.0;
    u = -0.8090 * s + 4.4875 - 0.0428 * t1 - 17.7326 * t2 + 17.5842 * t3 + (t - kBattTref) * dudt;
    du = -0.8090 - 0.0428 * 18.5138 * (1.0 - t1 * t1)
       - 17.7326 * 15.7890 * (1.0 - t2 * t2) + 17.5842 * 15.9308 * (1.0 - t3 * t3)
       + (t - kBattTref) * d_dudt;
}

inline double solve_local_bv(
    double dphi, double c_e, double c_free, double gamma_s,
    double c_max, double k_t, double r_film, double t,
    bool is_anode, double j_init, double& dj_ddphi_out
) noexcept {
    const double f_half = 0.5 * kFaraday / (kGasR * t);
    const double ce_pos = std::max(c_e, 1e-3);
    const double c_lo = 1e-3 * c_max;
    const double c_hi = 0.999 * c_max;
    const double j_max = (gamma_s > 0.0) ? (c_free - c_lo) / gamma_s : 1e6;
    const double j_min = (gamma_s > 0.0) ? (c_free - c_hi) / gamma_s : -1e6;

    double j = std::max(j_min, std::min(j_max, j_init));
    double df_dj = 1.0, df_ddphi = 0.0;
    for (int it = 0; it < 12; ++it) {
        const double cs = std::max(c_lo, std::min(c_hi, c_free - gamma_s * j));
        const double sto = cs / c_max;
        double u = 0.0, du = 0.0;
        if (is_anode) ocp_anode_T_and_deriv(sto, t, u, du);
        else ocp_cathode_T_and_deriv(sto, t, u, du);
        const double eta = dphi - u - r_film * kFaraday * j;
        const double arg = std::max(-30.0, std::min(30.0, f_half * eta));
        const double ea = std::exp(arg);
        const double em = 1.0 / ea;
        const double sh = 0.5 * (ea - em);
        const double ch = 0.5 * (ea + em);
        const double prod = std::max(ce_pos * cs * (c_max - cs), 1e-20);
        const double sp = std::sqrt(prod);
        const double i0 = 2.0 * k_t * sp;
        const double f_res = j - i0 * sh;

        const double dcs_dj = (c_free - gamma_s * j > c_lo && c_free - gamma_s * j < c_hi) ? (-gamma_s) : 0.0;
        const double di0_dcs = k_t * ce_pos * (c_max - 2.0 * cs) / sp;
        const double deta_dj = -(du / c_max) * dcs_dj - r_film * kFaraday;
        df_dj = 1.0 - ((di0_dcs * dcs_dj) * sh + i0 * ch * f_half * deta_dj);
        df_ddphi = -i0 * ch * f_half;
        const double step = f_res / df_dj;
        double j_next = j - step;
        if (j_next > j_max) j_next = 0.5 * (j + j_max);
        if (j_next < j_min) j_next = 0.5 * (j + j_min);
        j = j_next;
        if (std::fabs(step) <= 1e-12 * (1e-12 + std::fabs(j))) break;
    }
    dj_ddphi_out = (std::fabs(df_dj) > 1e-30) ? (-df_ddphi / df_dj) : 0.0;
    return j;
}

inline void solve_block_tridiag_2x2(
    int n,
    const std::vector<std::array<double, 4>>& a_sub,
    const std::vector<std::array<double, 4>>& b_diag,
    const std::vector<std::array<double, 4>>& c_sup,
    const std::vector<std::array<double, 2>>& rhs,
    std::vector<std::array<double, 2>>& x,
    std::vector<std::array<double, 4>>& cp,
    std::vector<std::array<double, 2>>& dp
) noexcept {
    auto inv2 = [](const std::array<double, 4>& m) noexcept -> std::array<double, 4> {
        const double id = 1.0 / (m[0] * m[3] - m[1] * m[2]);
        return {{m[3] * id, -m[1] * id, -m[2] * id, m[0] * id}};
    };
    auto mm = [](const std::array<double, 4>& a, const std::array<double, 4>& b) noexcept -> std::array<double, 4> {
        return {{a[0]*b[0] + a[1]*b[2], a[0]*b[1] + a[1]*b[3],
                 a[2]*b[0] + a[3]*b[2], a[2]*b[1] + a[3]*b[3]}};
    };
    auto mv = [](const std::array<double, 4>& a, const std::array<double, 2>& v) noexcept -> std::array<double, 2> {
        return {{a[0]*v[0] + a[1]*v[1], a[2]*v[0] + a[3]*v[1]}};
    };
    auto bi = inv2(b_diag[0]);
    cp[0] = mm(bi, c_sup[0]);
    dp[0] = mv(bi, rhs[0]);
    for (int i = 1; i < n; ++i) {
        const auto ac = mm(a_sub[i], cp[i - 1]);
        bi = inv2({{b_diag[i][0] - ac[0], b_diag[i][1] - ac[1],
                    b_diag[i][2] - ac[2], b_diag[i][3] - ac[3]}});
        if (i < n - 1) cp[i] = mm(bi, c_sup[i]);
        const auto ad = mv(a_sub[i], dp[i - 1]);
        dp[i] = mv(bi, {{rhs[i][0] - ad[0], rhs[i][1] - ad[1]}});
    }
    x[n - 1] = dp[n - 1];
    for (int i = n - 2; i >= 0; --i) {
        const auto cx = mv(cp[i], x[i + 1]);
        x[i] = {{dp[i][0] - cx[0], dp[i][1] - cx[1]}};
    }
}

inline void solve_tridiag_scalar(
    int n, const std::vector<double>& a, const std::vector<double>& b,
    const std::vector<double>& c, const std::vector<double>& d,
    std::vector<double>& x, std::vector<double>& cp, std::vector<double>& dp
) noexcept {
    const double inv_b = 1.0 / b[0];
    cp[0] = c[0] * inv_b;
    dp[0] = d[0] * inv_b;
    for (int i = 1; i < n; ++i) {
        const double m = 1.0 / (b[i] - a[i] * cp[i - 1]);
        cp[i] = (i < n - 1) ? (c[i] * m) : 0.0;
        dp[i] = (d[i] - a[i] * dp[i - 1]) * m;
    }
    x[n - 1] = dp[n - 1];
    for (int i = n - 2; i >= 0; --i) x[i] = dp[i] - cp[i] * x[i + 1];
}

struct BatterySimResult {
    std::vector<double> v_term;
    std::vector<double> t_cell;
    std::vector<double> soc;
    std::vector<double> q_total;
    RunawayState final_runaway_state{{0.15, 0.75, 0.04, 1.0, 0.033, 298.15}};
    double solid_diff_ms = 0.0;
    double max_energy_rel_err = 0.0;
    bool runaway_triggered = false;
    int ros2_steps_taken = 0;
};

inline BatterySimResult run_battery_phase5a(
    int mode,
    const TdfnParams& p,
    double c_rate,
    double dt,
    int n_steps,
    double t_runaway_onset_k,
    double soc_init,
    double rtol_ros2,
    const RunawayState* initial_runaway_state
) {
    BatterySimResult out;
    out.v_term.resize(n_steps, 0.0);
    out.t_cell.resize(n_steps, p.T_init);
    out.soc.resize(n_steps, soc_init);
    out.q_total.resize(n_steps, 0.0);

    HatchardSpotnitzParams hs;
    RunawayState rstate = initial_runaway_state
        ? *initial_runaway_state
        : RunawayState{{0.15, 0.75, 0.04, 1.0, 0.033, p.T_init}};

    // Mode 2: Standalone adaptive L-stable ROS2 Thermal Runaway
    if (mode == 2) {
        out.runaway_triggered = true;
        const double e0 = runaway_total_energy(hs, rstate);
        for (int s = 0; s < n_steps; ++s) {
            out.ros2_steps_taken += advance_ros2_window(hs, rstate, dt, p.q_ext_w_m3, rtol_ros2, out.max_energy_rel_err);
            if (p.q_ext_w_m3 == 0.0 && e0 > 0.0) {
                out.max_energy_rel_err = std::max(out.max_energy_rel_err,
                                                  std::fabs(runaway_total_energy(hs, rstate) - e0) / e0);
            }
            out.t_cell[s] = rstate[5];
            out.v_term[s] = 0.0;
            out.soc[s] = soc_init;
            RunawayState f;
            runaway_rhs_and_jac(hs, rstate, p.q_ext_w_m3, f, nullptr);
            out.q_total[s] = f[5] * hs.rho_cp;
        }
        out.final_runaway_state = rstate;
        return out;
    }

    // Modes 0 (Koopman TDFN), 1 (400-CV SDIRK2 TDFN), 3 (Coupled TDFN -> ROS2 Handoff)
    const bool use_koopman = (mode != 1);
    const int Nn = p.N_n, Ns = p.N_sep, Np = p.N_p, Nt = Nn + Ns + Np, Ne = Nn + Np;
    const double dx_n = p.L_n / Nn, dx_s = p.L_sep / Ns, dx_p = p.L_p / Np;
    const double I_app = c_rate * p.I_1C;

    std::vector<double> dx(Nt), eps_e(Nt), eps_e_brugg(Nt), eps_s(Nt, 0.0), a_s(Nt, 0.0), sig_eff(Nt, 0.0);
    std::vector<int> region(Nt, 1);
    for (int i = 0; i < Nt; ++i) {
        if (i < Nn) {
            region[i] = 0; dx[i] = dx_n; eps_e[i] = p.eps_e_n;
            eps_e_brugg[i] = std::pow(p.eps_e_n, p.brugg_n);
            eps_s[i] = p.eps_s_n; a_s[i] = p.a_s_n();
            sig_eff[i] = p.sigma_s_n * std::pow(p.eps_s_n, p.brugg_n);
        } else if (i < Nn + Ns) {
            region[i] = 1; dx[i] = dx_s; eps_e[i] = p.eps_e_sep;
            eps_e_brugg[i] = std::pow(p.eps_e_sep, p.brugg_sep);
        } else {
            region[i] = 2; dx[i] = dx_p; eps_e[i] = p.eps_e_p;
            eps_e_brugg[i] = std::pow(p.eps_e_p, p.brugg_p);
            eps_s[i] = p.eps_s_p; a_s[i] = p.a_s_p();
            sig_eff[i] = p.sigma_s_p * std::pow(p.eps_s_p, p.brugg_p);
        }
    }

    const double soc0 = std::max(0.05, std::min(0.99, soc_init));
    const double sto_n0 = 0.08 + soc0 * (p.sto_n_0 - 0.08);
    const double sto_p0 = 0.90 - soc0 * (0.90 - p.sto_p_0);
    const double cs0_n = sto_n0 * p.c_s_max_n;
    const double cs0_p = sto_p0 * p.c_s_max_p;

    KoopmanBasis kb(p.M_koopman);
    std::vector<double> c_avg_k(Ne, 0.0);
    std::vector<double> modes_k(static_cast<std::size_t>(Ne) * KoopmanBasis::kMaxModes, 0.0);
    SphericalFvmGrid fvm_n, fvm_p;
    std::vector<double> cs_fvm, cfree_fvm, cimp_fvm;
    if (!use_koopman) {
        fvm_n.init(p.N_r_fvm, p.R_p_n);
        fvm_p.init(p.N_r_fvm, p.R_p_p);
        cs_fvm.resize(static_cast<std::size_t>(Ne) * p.N_r_fvm);
        cfree_fvm.resize(static_cast<std::size_t>(Ne) * p.N_r_fvm);
        cimp_fvm.resize(static_cast<std::size_t>(Ne) * p.N_r_fvm);
        for (int e = 0; e < Ne; ++e) {
            std::fill_n(&cs_fvm[static_cast<std::size_t>(e) * p.N_r_fvm], p.N_r_fvm, (e < Nn) ? cs0_n : cs0_p);
        }
    } else {
        for (int e = 0; e < Ne; ++e) c_avg_k[e] = (e < Nn) ? cs0_n : cs0_p;
    }

    double T = p.T_init;
    std::vector<double> c_e(Nt, p.c_e_0), phi_e(Nt, 0.0), phi_s(Nt, 0.0), j_bv(Nt, 0.0);
    double u0_n = 0.0, u0_p = 0.0, dummy = 0.0;
    ocp_anode_T_and_deriv(sto_n0, T, u0_n, dummy);
    ocp_cathode_T_and_deriv(sto_p0, T, u0_p, dummy);
    for (int i = 0; i < Nn; ++i) { phi_s[i] = u0_n; j_bv[i] = I_app / (p.a_s_n() * kFaraday * p.L_n); }
    for (int i = Nn + Ns; i < Nt; ++i) { phi_s[i] = u0_p; j_bv[i] = -I_app / (p.a_s_p() * kFaraday * p.L_p); }

    std::vector<double> c_free_s(Ne), gamma_s(Ne), cs_surf(Ne), dj_ddphi(Nt, 0.0);
    std::vector<double> kap_eff(Nt), de_eff(Nt), kap_face(Nt - 1), de_face(Nt - 1), sig_face(Nt - 1, 0.0);
    for (int i = 0; i < Nt - 1; ++i) {
        if ((i < Nn - 1) || (i >= Nn + Ns)) {
            sig_face[i] = 1.0 / (0.5 * dx[i] / sig_eff[i] + 0.5 * dx[i + 1] / sig_eff[i + 1]);
        }
    }
    std::vector<std::array<double, 4>> a_sub(Nt), b_diag(Nt), c_sup(Nt), b_cp(Nt);
    std::vector<std::array<double, 2>> b_rhs(Nt), d_sol(Nt), b_dp(Nt);
    std::vector<double> ta(Nt), tb(Nt), tc(Nt), td(Nt), tcp(Nt), tdp(Nt), ce_old(Nt), ce_prev(Nt), ln_ce(Nt);

    auto elec_idx = [Nn, Ns](int i) noexcept { return (i < Nn) ? i : (i - Ns); };
    double solid_ns = 0.0;
    double cur_soc = soc0;
    bool in_runaway = false;

    for (int step = 0; step < n_steps; ++step) {
        if (mode == 3 && (in_runaway || T >= t_runaway_onset_k)) {
            if (!in_runaway) {
                in_runaway = true;
                out.runaway_triggered = true;
                rstate[5] = T;
            }
            out.ros2_steps_taken += advance_ros2_window(hs, rstate, dt, p.q_ext_w_m3, rtol_ros2, out.max_energy_rel_err);
            T = rstate[5];
            RunawayState f;
            runaway_rhs_and_jac(hs, rstate, p.q_ext_w_m3, f, nullptr);
            out.v_term[step] = 0.0;
            out.t_cell[step] = T;
            out.soc[step] = cur_soc;
            out.q_total[step] = f[5] * hs.rho_cp;
            continue;
        }

        const double ds_n = batt_arrhenius(p.D_s_n_0, p.Ea_Ds_n, T);
        const double ds_p = batt_arrhenius(p.D_s_p_0, p.Ea_Ds_p, T);
        const double k_n = batt_arrhenius(p.k_n_0, p.Ea_k_n, T);
        const double k_p = batt_arrhenius(p.k_p_0, p.Ea_k_p, T);

        const auto ts0 = std::chrono::steady_clock::now();
        KoopmanBasis::StepCoeffs sc_n, sc_p;
        if (use_koopman) {
            sc_n = kb.make_step_coeffs(ds_n, p.R_p_n, dt);
            sc_p = kb.make_step_coeffs(ds_p, p.R_p_p, dt);
            for (int e = 0; e < Ne; ++e) {
                const auto& sc = (e < Nn) ? sc_n : sc_p;
                const double* mk = &modes_k[static_cast<std::size_t>(e) * KoopmanBasis::kMaxModes];
                double cf = c_avg_k[e];
                for (int m = 0; m < kb.M; ++m) cf += sc.decay[m] * mk[m];
                c_free_s[e] = cf;
                gamma_s[e] = sc.gamma_s;
            }
        } else {
            for (int e = 0; e < Ne; ++e) {
                SphericalFvmGrid& g = (e < Nn) ? fvm_n : fvm_p;
                const std::size_t off = static_cast<std::size_t>(e) * p.N_r_fvm;
                g.prepare_step((e < Nn) ? ds_n : ds_p, dt, &cs_fvm[off], &cfree_fvm[off], &cimp_fvm[off],
                               c_free_s[e], gamma_s[e]);
            }
        }
        solid_ns += static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - ts0).count());

        ce_old = c_e;
        const double kd_factor = (2.0 * kGasR * T / kFaraday) * (p.t_plus - 1.0);
        for (int outer = 0; outer < 3; ++outer) {
            for (int i = 0; i < Nt; ++i) {
                const double c_mol = std::max(c_e[i], 10.0) * 1e-3;
                const double fk = std::max(c_mol * std::exp(1.0 - c_mol), 0.02);
                kap_eff[i] = batt_arrhenius(p.kappa_0, p.Ea_kappa, T) * fk * eps_e_brugg[i];
                de_eff[i] = batt_arrhenius(p.D_e_0, p.Ea_De, T) * std::exp(-0.25 * (c_mol - 1.0)) * eps_e_brugg[i];
                ln_ce[i] = std::log(std::max(c_e[i], 1e-6));
            }
            for (int i = 0; i < Nt - 1; ++i) {
                kap_face[i] = 1.0 / (0.5 * dx[i] / kap_eff[i] + 0.5 * dx[i + 1] / kap_eff[i + 1]);
                de_face[i] = 1.0 / (0.5 * dx[i] / de_eff[i] + 0.5 * dx[i + 1] / de_eff[i + 1]);
            }
            for (int nit = 0; nit < 12; ++nit) {
                double max_res = 0.0;
                for (int i = 0; i < Nt; ++i) {
                    a_sub[i] = {{0, 0, 0, 0}}; b_diag[i] = {{0, 0, 0, 0}}; c_sup[i] = {{0, 0, 0, 0}};
                    double r_s = 0.0, r_e = 0.0;
                    if (region[i] == 1) {
                        b_diag[i][0] = 1.0; r_s = phi_s[i]; j_bv[i] = 0.0; dj_ddphi[i] = 0.0;
                    } else {
                        const bool is_an = (region[i] == 0);
                        const int e = elec_idx(i);
                        j_bv[i] = solve_local_bv(
                            phi_s[i] - phi_e[i], c_e[i], c_free_s[e], gamma_s[e],
                            is_an ? p.c_s_max_n : p.c_s_max_p, is_an ? k_n : k_p,
                            is_an ? p.R_film_n : p.R_film_p, T, is_an, j_bv[i], dj_ddphi[i]
                        );
                        const double sl = (i > 0) ? sig_face[i - 1] : 0.0;
                        const double sr = (i < Nt - 1) ? sig_face[i] : 0.0;
                        const double afdx = a_s[i] * kFaraday * dx[i];
                        const double jj = afdx * dj_ddphi[i];
                        r_s = afdx * j_bv[i];
                        if (sl > 0.0) { r_s += sl * (phi_s[i] - phi_s[i - 1]); a_sub[i][0] -= sl; b_diag[i][0] += sl; }
                        if (sr > 0.0) { r_s += sr * (phi_s[i] - phi_s[i + 1]); c_sup[i][0] -= sr; b_diag[i][0] += sr; }
                        if (i == 0) r_s -= I_app;
                        if (i == Nt - 1) r_s += I_app;
                        b_diag[i][0] += jj; b_diag[i][1] -= jj;
                        r_e -= afdx * j_bv[i];
                        b_diag[i][2] -= jj; b_diag[i][3] += jj;
                    }
                    if (i == 0) {
                        a_sub[i][2] = a_sub[i][3] = 0.0; b_diag[i][2] = 0.0; b_diag[i][3] = 1.0;
                        c_sup[i][2] = c_sup[i][3] = 0.0; r_e = phi_e[0];
                    } else {
                        const double kl = kap_face[i - 1];
                        r_e += kl * (phi_e[i] - phi_e[i - 1]) + kl * kd_factor * (ln_ce[i] - ln_ce[i - 1]);
                        a_sub[i][3] -= kl; b_diag[i][3] += kl;
                        if (i < Nt - 1) {
                            const double kr = kap_face[i];
                            r_e += kr * (phi_e[i] - phi_e[i + 1]) + kr * kd_factor * (ln_ce[i] - ln_ce[i + 1]);
                            c_sup[i][3] -= kr; b_diag[i][3] += kr;
                        }
                    }
                    b_rhs[i] = {{-r_s, -r_e}};
                    max_res = std::max(max_res, std::max(std::fabs(r_s), std::fabs(r_e)));
                }
                if (max_res < 1e-12 * (1.0 + std::fabs(I_app))) break;
                solve_block_tridiag_2x2(Nt, a_sub, b_diag, c_sup, b_rhs, d_sol, b_cp, b_dp);
                double max_dp = 0.0;
                for (int i = 0; i < Nt; ++i) {
                    const double ds = std::max(-0.25, std::min(0.25, d_sol[i][0]));
                    const double de = std::max(-0.25, std::min(0.25, d_sol[i][1]));
                    phi_s[i] += ds; phi_e[i] += de;
                    max_dp = std::max(max_dp, std::max(std::fabs(ds), std::fabs(de)));
                }
                if (max_dp < 1e-11) break;
            }
            for (int i = 0; i < Nt; ++i) {
                const double m_i = eps_e[i] * dx[i] / dt;
                const double dl = (i > 0) ? de_face[i - 1] : 0.0;
                const double dr_f = (i < Nt - 1) ? de_face[i] : 0.0;
                ta[i] = -dl; tb[i] = m_i + dl + dr_f; tc[i] = -dr_f;
                double lce = 0.0;
                if (i > 0) lce += dl * (ce_old[i - 1] - ce_old[i]);
                if (i < Nt - 1) lce += dr_f * (ce_old[i + 1] - ce_old[i]);
                td[i] = lce + a_s[i] * (1.0 - p.t_plus) * j_bv[i] * dx[i];
            }
            ce_prev = c_e;
            solve_tridiag_scalar(Nt, ta, tb, tc, td, c_e, tcp, tdp);
            double max_dce = 0.0;
            for (int i = 0; i < Nt; ++i) { c_e[i] += ce_old[i]; max_dce = std::max(max_dce, std::fabs(c_e[i] - ce_prev[i])); }
            if (max_dce < 1e-6) break;
        }

        const auto ts1 = std::chrono::steady_clock::now();
        if (use_koopman) {
            for (int i = 0; i < Nt; ++i) {
                if (region[i] == 1) continue;
                const int e = elec_idx(i);
                const auto& sc = (e < Nn) ? sc_n : sc_p;
                double* mk = &modes_k[static_cast<std::size_t>(e) * KoopmanBasis::kMaxModes];
                c_avg_k[e] -= sc.avg_gain * j_bv[i];
                double sm = 0.0;
                for (int m = 0; m < kb.M; ++m) { mk[m] = sc.decay[m] * mk[m] - sc.gain[m] * j_bv[i]; sm += mk[m]; }
                cs_surf[e] = c_avg_k[e] + sm - sc.tail_gain * j_bv[i];
            }
        } else {
            for (int i = 0; i < Nt; ++i) {
                if (region[i] == 1) continue;
                const int e = elec_idx(i);
                const std::size_t off = static_cast<std::size_t>(e) * p.N_r_fvm;
                for (int r = 0; r < p.N_r_fvm; ++r) cs_fvm[off + r] = cfree_fvm[off + r] - j_bv[i] * cimp_fvm[off + r];
                cs_surf[e] = c_free_s[e] - gamma_s[e] * j_bv[i];
            }
        }
        solid_ns += static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - ts1).count());

        double q_rev = 0.0, q_irr = 0.0, q_ohm = 0.0;
        for (int i = 0; i < Nt; ++i) {
            if (region[i] != 1) {
                const bool is_an = (region[i] == 0);
                const int e = elec_idx(i);
                const double sto = std::max(1e-4, std::min(0.9999, cs_surf[e] / (is_an ? p.c_s_max_n : p.c_s_max_p)));
                double u = 0.0, du = 0.0;
                if (is_an) ocp_anode_T_and_deriv(sto, T, u, du); else ocp_cathode_T_and_deriv(sto, T, u, du);
                const double dudt = is_an ? dUdT_anode(sto) : dUdT_cathode(sto);
                const double afj = a_s[i] * kFaraday * j_bv[i];
                q_irr += afj * (phi_s[i] - phi_e[i] - u) * dx[i];
                q_rev += afj * T * dudt * dx[i];
            }
        }
        for (int i = 0; i < Nt - 1; ++i) {
            if (sig_face[i] > 0.0) { const double d = phi_s[i + 1] - phi_s[i]; q_ohm += sig_face[i] * d * d; }
            const double dpe = phi_e[i + 1] - phi_e[i];
            const double dln = std::log(std::max(c_e[i + 1], 1e-6) / std::max(c_e[i], 1e-6));
            q_ohm += kap_face[i] * dpe * (dpe + kd_factor * dln);
        }
        const double ltot = p.L_tot();
        const double q_vol = (q_rev + q_irr + q_ohm) / ltot + p.q_ext_w_m3;
        const double q_cool = (p.h_cool / ltot) * (T - p.T_amb);
        T += dt * (q_vol - q_cool) / p.rho_cp;
        cur_soc = std::max(0.0, std::min(1.0, cur_soc - c_rate * (dt / 3600.0)));

        out.v_term[step] = phi_s[Nt - 1] - phi_s[0];
        out.t_cell[step] = T;
        out.soc[step] = cur_soc;
        out.q_total[step] = q_vol;
    }

    out.solid_diff_ms = 1e-6 * solid_ns;
    out.final_runaway_state = rstate;
    out.final_runaway_state[5] = T;
    return out;
}

}  // namespace cfd_solver::phase5a
