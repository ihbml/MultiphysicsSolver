#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace cfd_solver::phase5a {

inline constexpr double kElecF = 96485.3321233100184;
inline constexpr double kElecR = 8.31446261815324;
inline constexpr double kElecPi = 3.141592653589793238462643383279502884;
inline constexpr double kMwH2o = 0.01801528;
inline constexpr double kVThermoneutralH2 = 1.481;  // HHV thermoneutral voltage [V]

enum class ElectrolyzerMode : int {
    PemElectrolyzer = 0,
    PemFuelCell = 1
};

struct GdlParams {
    double L_gdl = 2.5e-4;
    int N_x = 32;
    double porosity = 0.45;
    double K_abs = 2.0e-12;
    double theta_deg = 65.0;
    double sigma_lv = 0.0626;
    double mu_l = 3.55e-4;
    double mu_g = 2.2e-5;
    double rho_l = 971.8;
    double s_channel = 0.88;
    bool counter_current = true;
};

inline double leverett_j(double s_l, bool hydrophobic) noexcept {
    const double s = std::max(0.0, std::min(1.0, s_l));
    const double u = hydrophobic ? s : (1.0 - s);
    return 1.417 * u - 2.120 * u * u + 1.263 * u * u * u;
}

inline double leverett_dj_ds(double s_l, bool hydrophobic) noexcept {
    const double s = std::max(0.0, std::min(1.0, s_l));
    const double u = hydrophobic ? s : (1.0 - s);
    const double dj_du = 1.417 - 4.240 * u + 3.789 * u * u;
    return hydrophobic ? (+dj_du) : (-dj_du);
}

inline double capillary_pressure(const GdlParams& g, double s_l) noexcept {
    const double theta = g.theta_deg * (kElecPi / 180.0);
    const bool hydro = (g.theta_deg > 90.0);
    return g.sigma_lv * std::cos(theta) * std::sqrt(g.porosity / g.K_abs) * leverett_j(s_l, hydro);
}

inline double capillary_diffusivity(const GdlParams& g, double s_l) noexcept {
    const double s = std::max(0.01, std::min(0.99, s_l));
    const double theta = g.theta_deg * (kElecPi / 180.0);
    const bool hydro = (g.theta_deg > 90.0);
    const double dpc_abs = g.sigma_lv * std::fabs(std::cos(theta))
                         * std::sqrt(g.porosity / g.K_abs)
                         * std::fabs(leverett_dj_ds(s, hydro));
    const double krl = s * s * s;
    const double krg = (1.0 - s) * (1.0 - s) * (1.0 - s);
    double mob = 0.0;
    if (g.counter_current) {
        const double lam_l = krl / g.mu_l;
        const double lam_g = krg / g.mu_g;
        mob = g.K_abs * (lam_l * lam_g) / (lam_l + lam_g);
    } else {
        mob = g.K_abs * krl / g.mu_l;
    }
    return mob * dpc_abs;
}

struct GdlSaturationProfile {
    std::vector<double> s_l;
    double s_l_cl = 0.0;
    double residual = 0.0;
    int iters = 0;
};

inline GdlSaturationProfile solve_gdl_leverett(const GdlParams& g, double m_dot_l_in, int max_iter = 200) {
    const int n = std::max(4, g.N_x);
    const double dx = g.L_gdl / static_cast<double>(n);
    GdlSaturationProfile prof;
    prof.s_l.assign(n, g.s_channel);
    const double q_vol = m_dot_l_in / g.rho_l;
    std::vector<double> a(n), b(n), c(n), d(n), cp(n), dp(n), s_new(n), dc(n);

    for (int it = 1; it <= max_iter; ++it) {
        for (int i = 0; i < n; ++i) dc[i] = capillary_diffusivity(g, prof.s_l[i]);
        const double dc_ch = capillary_diffusivity(g, g.s_channel);
        for (int i = 0; i < n; ++i) {
            const double fl = (i > 0) ? (2.0 * dc[i - 1] * dc[i] / (dc[i - 1] + dc[i])) / dx : 0.0;
            const double fr = (i < n - 1)
                ? (2.0 * dc[i] * dc[i + 1] / (dc[i] + dc[i + 1])) / dx
                : (2.0 * dc[i] * dc_ch / (dc[i] + dc_ch)) / (0.5 * dx);
            a[i] = -fl; b[i] = fl + fr; c[i] = (i < n - 1) ? -fr : 0.0;
            d[i] = (i == 0 ? q_vol : 0.0) + (i == n - 1 ? fr * g.s_channel : 0.0);
        }
        const double inv_b = 1.0 / b[0];
        cp[0] = c[0] * inv_b; dp[0] = d[0] * inv_b;
        for (int i = 1; i < n; ++i) {
            const double m = 1.0 / (b[i] - a[i] * cp[i - 1]);
            cp[i] = (i < n - 1) ? (c[i] * m) : 0.0;
            dp[i] = (d[i] - a[i] * dp[i - 1]) * m;
        }
        s_new[n - 1] = dp[n - 1];
        for (int i = n - 2; i >= 0; --i) s_new[i] = dp[i] - cp[i] * s_new[i + 1];

        double max_diff = 0.0;
        for (int i = 0; i < n; ++i) {
            const double sc = std::max(0.02, std::min(0.98, s_new[i]));
            const double upd = 0.4 * prof.s_l[i] + 0.6 * sc;
            max_diff = std::max(max_diff, std::fabs(upd - prof.s_l[i]));
            prof.s_l[i] = upd;
        }
        prof.iters = it;
        prof.residual = max_diff;
        if (max_diff < 1e-13) break;
    }
    const double dc0 = std::max(capillary_diffusivity(g, prof.s_l[0]), 1e-30);
    prof.s_l_cl = std::max(0.02, std::min(0.98, prof.s_l[0] + (0.5 * dx * q_vol) / dc0));
    return prof;
}

struct MeaParams {
    ElectrolyzerMode mode = ElectrolyzerMode::PemElectrolyzer;
    double T = 353.15;
    double p_H2 = 1.0;
    double p_O2 = 1.0;
    double a_H2O = 1.0;
    double A_0 = 1.0;
    double active_area_m2 = 1e-2;
    double j0_a = 0.15;
    double j0_c = 5.0e2;
    double alpha_a = 0.85;
    double alpha_c = 0.75;
    double L_mem = 1.27e-4;
    double lambda_mem = 20.0;
    double L_cl_a = 8.0e-6;
    double L_cl_c = 6.0e-6;
    double kappa_cl_0 = 9.0;
    double R_contact = 1.5e-6;
    double j_bub_a = 15000.0;
    double j_bub_c = 22000.0;
    double beta_bub = 1.35;
    double c_sat_a = 0.35;
    double c_sat_c = 0.25;
    double theta_max = 0.90;
    double j_lim_fc = 25000.0;
    bool enable_bubble_blockage = true;
};

struct MeaPointResult {
    double v_cell = 0.0;
    double e_rev = 0.0;
    double eta_act = 0.0;
    double eta_ohm = 0.0;
    double eta_conc = 0.0;
    double theta_gas = 0.0;
    double s_l_cl = 0.0;
    double n_dot_h2 = 0.0;   // [mol/s] across active_area_m2
    double n_dot_o2 = 0.0;   // [mol/s] across active_area_m2
    double q_heat_w = 0.0;   // [W] waste heat rate
    double efficiency = 0.0; // [-] HHV efficiency
    double gdl_residual = 0.0;
};

inline double compute_bubble_coverage(
    double j, double s_g, double j_bub, double beta, double c_sat, double theta_max, bool enabled
) noexcept {
    if (!enabled || j <= 0.0) return 0.0;
    const double sgc = std::max(0.0, std::min(1.0, s_g));
    const double r = std::pow(j / j_bub, beta);
    const double num = r * (1.0 + c_sat * sgc);
    return std::min(theta_max, std::max(0.0, (num / (1.0 + num)) * 0.96));
}

inline MeaPointResult eval_coupled_mea_point(
    const MeaParams& p, const GdlParams& g_a, const GdlParams& g_c, double j, int max_gdl_iters
) {
    const double n_drag = 2.5 * p.lambda_mem / 22.0;
    const double m_dot_a = (p.mode == ElectrolyzerMode::PemElectrolyzer)
        ? (-kMwH2o * (0.5 + n_drag) * (j / kElecF))
        : (-kMwH2o * n_drag * (j / kElecF));
    const double m_dot_c = (p.mode == ElectrolyzerMode::PemElectrolyzer)
        ? (+kMwH2o * n_drag * (j / kElecF))
        : (+kMwH2o * (0.5 + n_drag) * (j / kElecF));

    const auto pa = solve_gdl_leverett(g_a, m_dot_a, max_gdl_iters);
    const auto pc = solve_gdl_leverett(g_c, m_dot_c, max_gdl_iters);

    MeaPointResult out;
    const double e0 = 1.229 - 0.9e-3 * (p.T - 298.15);
    out.e_rev = e0 + (kElecR * p.T / (2.0 * kElecF)) * std::log((p.p_H2 * std::sqrt(p.p_O2)) / p.a_H2O);

    const double th_a = compute_bubble_coverage(j, 1.0 - pa.s_l_cl, p.j_bub_a, p.beta_bub, p.c_sat_a, p.theta_max, p.enable_bubble_blockage);
    const double th_c = compute_bubble_coverage(j, 1.0 - pc.s_l_cl, p.j_bub_c, p.beta_bub, p.c_sat_c, p.theta_max, p.enable_bubble_blockage);
    out.theta_gas = (p.mode == ElectrolyzerMode::PemElectrolyzer) ? th_a : th_c;
    out.s_l_cl = (p.mode == ElectrolyzerMode::PemElectrolyzer) ? pa.s_l_cl : pc.s_l_cl;
    out.gdl_residual = std::max(pa.residual, pc.residual);

    const double rt_f = (kElecR * p.T) / kElecF;
    const double aec_a = std::max(p.A_0 * (1.0 - th_a), 1e-6);
    const double aec_c = std::max(p.A_0 * (1.0 - th_c), 1e-6);
    const double eta_a = (j > 0.0) ? (rt_f / p.alpha_a) * std::asinh((j / aec_a) / (2.0 * p.j0_a)) : 0.0;
    const double eta_c = (j > 0.0) ? (rt_f / p.alpha_c) * std::asinh((j / aec_c) / (2.0 * p.j0_c)) : 0.0;
    out.eta_act = eta_a + eta_c;

    const double sig_mem = (0.5139 * p.lambda_mem - 0.326) * std::exp(1268.0 * (1.0 / 303.0 - 1.0 / p.T));
    const double fa = std::max(1.0 - th_a, 0.05);
    const double fc = std::max(1.0 - th_c, 0.05);
    const double kap_a = p.kappa_cl_0 * fa * std::sqrt(fa);
    const double kap_c = p.kappa_cl_0 * fc * std::sqrt(fc);
    out.eta_ohm = j * ((p.L_mem / sig_mem) + (p.L_cl_a / kap_a) + (p.L_cl_c / kap_c) + p.R_contact);

    if (p.mode == ElectrolyzerMode::PemElectrolyzer) {
        out.eta_conc = (j > 0.0) ? (0.5 * rt_f) * (std::log(1.0 / fa) + std::log(1.0 / fc)) : 0.0;
        const double eta_tot = out.eta_act + out.eta_ohm + out.eta_conc;
        out.v_cell = out.e_rev + eta_tot;
        out.efficiency = (out.v_cell > 1e-12) ? std::min(1.0, kVThermoneutralH2 / out.v_cell) : 0.0;
        out.q_heat_w = std::max(0.0, out.v_cell - kVThermoneutralH2) * j * p.active_area_m2;
    } else {
        const double j_lim = p.j_lim_fc * std::max(1.0 - th_c, 0.1);
        const double ratio = std::min(0.995, j / j_lim);
        out.eta_conc = (j > 0.0) ? (-rt_f * std::log(1.0 - ratio)) : 0.0;
        const double eta_tot = out.eta_act + out.eta_ohm + out.eta_conc;
        out.v_cell = std::max(0.0, out.e_rev - eta_tot);
        out.efficiency = out.v_cell / kVThermoneutralH2;
        out.q_heat_w = std::max(0.0, kVThermoneutralH2 - out.v_cell) * j * p.active_area_m2;
    }

    // Exact Faraday stoichiometry: 2 H2O <-> 2 H2 + O2 => n_dot_h2 == 2 * n_dot_o2
    const double i_total = j * p.active_area_m2;
    out.n_dot_h2 = i_total / (2.0 * kElecF);
    out.n_dot_o2 = i_total / (4.0 * kElecF);
    return out;
}

}  // namespace cfd_solver::phase5a
