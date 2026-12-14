#pragma once

#include "cfd_solver_phase5d_abi.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <vector>

namespace cfd_solver::phase5d {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTFreeze = 273.15;
constexpr double kCpAir = 1004.5;
constexpr double kCpWater = 4217.6;
constexpr double kCpIce = 2050.0;
constexpr double kLvWater = 2.5008e6;
constexpr double kRVapor = 461.52;
constexpr double kRAir = 287.058;
constexpr double kLewis = 0.85;
constexpr double kRhoWater = 1000.0;
constexpr double kMuAirRef = 1.716e-5;

// Buck (1981) saturation vapor pressure over liquid water [Pa].
inline double p_sat_water_pa(double t_k) noexcept {
    const double tc = std::clamp(t_k - kTFreeze, -80.0, 120.0);
    return 611.21 * std::exp((18.678 - tc / 234.5) * (tc / (257.14 + tc)));
}

// Buck (1981) saturation vapor pressure over ice [Pa].
inline double p_sat_ice_pa(double t_k) noexcept {
    const double tc = std::clamp(t_k - kTFreeze, -100.0, 0.0);
    return 611.15 * std::exp((23.036 - tc / 333.7) * (tc / (279.82 + tc)));
}

inline double rho_v_sat_water(double t_k) noexcept {
    return p_sat_water_pa(t_k) / (kRVapor * std::max(t_k, 150.0));
}

inline double rho_v_sat_ice(double t_k) noexcept {
    return p_sat_ice_pa(t_k) / (kRVapor * std::max(t_k, 150.0));
}

struct LangmuirBlodgettResult {
    double k_inertia = 0.0;
    double beta_stag = 0.0;
};

// Langmuir-Blodgett (1946) droplet inertia K and stagnation collection efficiency.
inline LangmuirBlodgettResult eval_langmuir_blodgett(
    double v_inf, double mvd_um, double chord_m, double rho_a) noexcept {
    const double d_p = std::max(mvd_um, 1.0) * 1e-6;
    const double d_le = std::max(0.08 * std::max(chord_m, 0.05), 1e-3);
    const double k_in = (kRhoWater * d_p * d_p * std::max(v_inf, 1e-3)) /
                        (18.0 * kMuAirRef * d_le);
    const double re_d = rho_a * std::max(v_inf, 1e-3) * d_p / kMuAirRef;
    const double k0 = 0.125 + (k_in - 0.125) /
                      (1.0 + 0.0967 * std::pow(std::max(re_d, 1e-6), 0.6367));
    double beta0 = 0.0;
    if (k0 > 0.125) {
        const double h_lb = 1.15;
        beta0 = (k0 - 0.125) / (k0 - 0.125 + h_lb);
    }
    return {k_in, std::clamp(beta0, 0.0, 1.0)};
}

struct MessingerFaceResult {
    double t_surf = kTFreeze;
    double f_freeze = 0.0;
    double m_ice = 0.0;
    double m_evap = 0.0;
    double m_rb = 0.0;
    double mass_rel_err = 0.0;
    double enthalpy_rel_err = 0.0;
    int32_t regime = PHASE5D_ICING_DRY;
};

// Safeguarded bisection-secant root finder on [a, b] with f(a) * f(b) <= 0.
template <typename Func>
inline double solve_bracketed_root(Func&& fn, double a, double b,
                                   double tol = 1e-15, int max_iter = 100) noexcept {
    double fa = fn(a);
    double fb = fn(b);
    if (std::abs(fa) <= tol) return a;
    if (std::abs(fb) <= tol) return b;
    if (fa * fb > 0.0) {
        return (std::abs(fa) < std::abs(fb)) ? a : b;
    }
    double lo = a, hi = b, flo = fa, fhi = fb;
    double x = 0.5 * (lo + hi);
    for (int it = 0; it < max_iter; ++it) {
        double fx = fn(x);
        if (std::abs(fx) <= tol || (hi - lo) <= 1e-15 * (1.0 + std::abs(x))) {
            return x;
        }
        if ((flo > 0.0 && fx > 0.0) || (flo < 0.0 && fx < 0.0)) {
            lo = x;
            flo = fx;
        } else {
            hi = x;
            fhi = fx;
        }
        // Try secant step inside bracket, else bisect.
        double x_next = 0.5 * (lo + hi);
        const double denom = fhi - flo;
        if (std::abs(denom) > 1e-30) {
            const double x_sec = lo - flo * (hi - lo) / denom;
            if (x_sec > lo + 0.05 * (hi - lo) && x_sec < hi - 0.05 * (hi - lo)) {
                x_next = x_sec;
            }
        }
        x = x_next;
    }
    return 0.5 * (lo + hi);
}

// 4-Regime Messinger/Myers local mass & enthalpy balance in shifted dT = T_s - T_freeze.
inline MessingerFaceResult solve_messinger_myers_face(
    double h_c,
    double beta,
    double q_anti,
    double m_rb_in,
    double t_rb_in,
    double b_ice,
    const SolverPhase5dIcingConfigC& cfg) noexcept {
    MessingerFaceResult out{};
    const double rho_a = std::max(cfg.p_inf_pa, 1000.0) /
                         (kRAir * std::max(cfg.t_inf_k, 150.0));
    const double le_pow = std::pow(kLewis, 2.0 / 3.0);
    const double h_m = std::max(h_c, 1e-6) / (rho_a * kCpAir * le_pow);
    const double t_rec = cfg.t_inf_k +
                         cfg.r_rec * cfg.v_inf_m_s * cfg.v_inf_m_s / (2.0 * kCpAir);
    const double u_sub = (cfg.h_sub > 0.0)
        ? 1.0 / (1.0 / cfg.h_sub + std::max(b_ice, 0.0) / std::max(cfg.k_ice, 1e-6))
        : 0.0;
    const double rho_v_inf = std::clamp(cfg.rh_inf, 0.0, 1.0) *
                             rho_v_sat_water(cfg.t_inf_k);

    const double m_imp = std::max(beta, 0.0) * std::max(cfg.lwc_kg_m3, 0.0) *
                         std::max(cfg.v_inf_m_s, 0.0);
    const double m_in = m_imp + std::max(m_rb_in, 0.0);

    // Regime 0: Dry surface (no impinging or runback water).
    if (m_in <= 1e-15) {
        const double denom = std::max(h_c + u_sub, 1e-12);
        const double dT = (q_anti + h_c * (t_rec - kTFreeze) +
                           u_sub * (cfg.t_sub_k - kTFreeze)) / denom;
        out.regime = PHASE5D_ICING_DRY;
        out.t_surf = kTFreeze + dT;
        out.f_freeze = 0.0;
        out.m_ice = 0.0;
        out.m_evap = 0.0;
        out.m_rb = 0.0;
        const double q_in = q_anti + h_c * (t_rec - out.t_surf);
        const double q_out = u_sub * (out.t_surf - cfg.t_sub_k);
        out.mass_rel_err = 0.0;
        out.enthalpy_rel_err = std::abs(q_in - q_out) /
                               std::max(std::abs(q_in) + std::abs(q_out), 1.0);
        return out;
    }

    const double q_water_in =
        m_imp * (kCpWater * (cfg.t_inf_k - kTFreeze) +
                 0.5 * cfg.v_inf_m_s * cfg.v_inf_m_s) +
        std::max(m_rb_in, 0.0) * kCpWater * (t_rb_in - kTFreeze);

    const double m_ev0 = std::min(
        m_in, std::max(0.0, h_m * (rho_v_sat_water(kTFreeze) - rho_v_inf)));
    const double m_avail0 = std::max(0.0, m_in - m_ev0);
    const double q_base0 = q_anti + q_water_in + h_c * (t_rec - kTFreeze) -
                           u_sub * (kTFreeze - cfg.t_sub_k) - m_ev0 * kLvWater;

    const double q_f0 = q_base0;
    const double q_f1 = q_base0 + m_avail0 * cfg.l_f;

    if (q_f1 <= 0.0) {
        // Regime 1: Rime (f = 1, dT <= 0, m_rb = 0).
        auto rime_res = [&](double dT) noexcept -> double {
            const double t_s = kTFreeze + dT;
            const double m_ev = std::min(
                m_in, std::max(0.0, h_m * (rho_v_sat_ice(t_s) - rho_v_inf)));
            const double m_ic = std::max(0.0, m_in - m_ev);
            const double q_in = q_anti + q_water_in + h_c * (t_rec - t_s) +
                                m_ic * cfg.l_f;
            const double q_out = m_ev * (kLvWater + kCpWater * dT) +
                                 m_ic * kCpIce * dT + u_sub * (t_s - cfg.t_sub_k);
            return q_in - q_out;
        };
        const double dT = solve_bracketed_root(rime_res, -120.0, 0.0);
        const double t_s = kTFreeze + dT;
        const double m_ev = std::min(
            m_in, std::max(0.0, h_m * (rho_v_sat_ice(t_s) - rho_v_inf)));
        const double m_ic = std::max(0.0, m_in - m_ev);
        const double q_in = q_anti + q_water_in + h_c * (t_rec - t_s) +
                            m_ic * cfg.l_f;
        const double q_out = m_ev * (kLvWater + kCpWater * dT) +
                             m_ic * kCpIce * dT + u_sub * (t_s - cfg.t_sub_k);

        out.regime = PHASE5D_ICING_RIME;
        out.t_surf = t_s;
        out.f_freeze = 1.0;
        out.m_ice = m_ic;
        out.m_evap = m_ev;
        out.m_rb = 0.0;
        out.mass_rel_err = std::abs(m_in - (m_ic + m_ev)) / std::max(m_in, 1e-12);
        out.enthalpy_rel_err = std::abs(q_in - q_out) /
                               std::max(std::abs(q_in) + std::abs(q_out), 1.0);
        return out;
    }

    if (q_f0 >= 0.0) {
        // Regime 3: Running Wet (f = 0, dT >= 0, m_ice = 0).
        auto wet_res = [&](double dT) noexcept -> double {
            const double t_s = kTFreeze + dT;
            const double m_ev = std::min(
                m_in, std::max(0.0, h_m * (rho_v_sat_water(t_s) - rho_v_inf)));
            const double m_rb = std::max(0.0, m_in - m_ev);
            const double q_in = q_anti + q_water_in + h_c * (t_rec - t_s);
            const double q_out = m_ev * (kLvWater + kCpWater * dT) +
                                 m_rb * kCpWater * dT + u_sub * (t_s - cfg.t_sub_k);
            return q_in - q_out;
        };
        const double dT = solve_bracketed_root(wet_res, 0.0, 120.0);
        const double t_s = kTFreeze + dT;
        const double m_ev = std::min(
            m_in, std::max(0.0, h_m * (rho_v_sat_water(t_s) - rho_v_inf)));
        const double m_rb = std::max(0.0, m_in - m_ev);
        const double q_in = q_anti + q_water_in + h_c * (t_rec - t_s);
        const double q_out = m_ev * (kLvWater + kCpWater * dT) +
                             m_rb * kCpWater * dT + u_sub * (t_s - cfg.t_sub_k);

        out.regime = PHASE5D_ICING_RUNNING_WET;
        out.t_surf = t_s;
        out.f_freeze = 0.0;
        out.m_ice = 0.0;
        out.m_evap = m_ev;
        out.m_rb = m_rb;
        out.mass_rel_err = std::abs(m_in - (m_rb + m_ev)) / std::max(m_in, 1e-12);
        out.enthalpy_rel_err = std::abs(q_in - q_out) /
                               std::max(std::abs(q_in) + std::abs(q_out), 1.0);
        return out;
    }

    // Regime 2: Glaze (dT = 0, T_s = T_freeze, 0 < f < 1).
    const double f = std::clamp(-q_f0 / std::max(m_avail0 * cfg.l_f, 1e-30), 0.0, 1.0);
    const double m_ic = f * m_avail0;
    const double m_rb = (1.0 - f) * m_avail0;
    const double q_in = q_anti + q_water_in + h_c * (t_rec - kTFreeze) +
                        m_ic * cfg.l_f;
    const double q_out = m_ev0 * kLvWater + u_sub * (kTFreeze - cfg.t_sub_k);

    out.regime = PHASE5D_ICING_GLAZE;
    out.t_surf = kTFreeze;
    out.f_freeze = f;
    out.m_ice = m_ic;
    out.m_evap = m_ev0;
    out.m_rb = m_rb;
    out.mass_rel_err = std::abs(m_in - (m_ic + m_ev0 + m_rb)) /
                       std::max(m_in, 1e-12);
    out.enthalpy_rel_err = std::abs(q_in - q_out) /
                           std::max(std::abs(q_in) + std::abs(q_out), 1.0);
    return out;
}

// Gather-only multi-sweep faMesh icing + runback solver (zero atomics).
inline int32_t run_icing_famesh(
    int32_t n_faces,
    const double* area_in,
    const double* h_c_in,
    const double* beta_in,
    const double* q_anti_in,
    const int32_t* up_row_ptr,
    const int32_t* up_col_idx,
    const double* up_frac,
    const SolverPhase5dIcingConfigC& cfg,
    double* b_ice_io,
    double* t_surf_out,
    double* f_freeze_out,
    double* m_ice_out,
    double* m_evap_out,
    double* m_rb_out,
    int32_t* regime_out,
    double* telemetry_out) {
    if (n_faces <= 0 || !area_in || !h_c_in || !beta_in || !b_ice_io ||
        !t_surf_out || !f_freeze_out || !m_ice_out || !m_evap_out ||
        !m_rb_out || !regime_out) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }

    const int32_t n_sub = std::max<int32_t>(cfg.n_substeps, 1);
    const int32_t n_sw = std::max<int32_t>(cfg.n_sweeps, 1);
    const double dt_sub = std::max(cfg.dt_accretion, 0.0) / static_cast<double>(n_sub);
    const bool has_csr = (cfg.enable_runback != 0) &&
                         (up_row_ptr != nullptr) &&
                         (up_col_idx != nullptr) &&
                         (up_frac != nullptr);

    std::vector<double> m_rb_prev(static_cast<size_t>(n_faces), 0.0);
    std::vector<double> t_rb_prev(static_cast<size_t>(n_faces), kTFreeze);
    std::vector<double> m_err_arr(static_cast<size_t>(n_faces), 0.0);
    std::vector<double> e_err_arr(static_cast<size_t>(n_faces), 0.0);

    double max_mass_err = 0.0;
    double max_enth_err = 0.0;

    for (int32_t sub = 0; sub < n_sub; ++sub) {
        for (int32_t sw = 0; sw < n_sw; ++sw) {
            std::atomic<bool> omp_failed{false};
            #pragma omp parallel for schedule(static)
            for (int32_t f = 0; f < n_faces; ++f) {
                try {
                    double m_rb_in = 0.0;
                    double num_t = 0.0;
                    if (has_csr) {
                        const double af = std::max(area_in[f], 1e-18);
                        const int32_t r0 = up_row_ptr[f];
                        const int32_t r1 = up_row_ptr[f + 1];
                        for (int32_t p = r0; p < r1; ++p) {
                            const int32_t u = up_col_idx[p];
                            if (u >= 0 && u < n_faces) {
                                const double flux_in =
                                    up_frac[p] * m_rb_prev[u] * area_in[u] / af;
                                m_rb_in += flux_in;
                                num_t += flux_in * t_rb_prev[u];
                            }
                        }
                    }
                    const double t_rb_in = (m_rb_in > 1e-15) ? (num_t / m_rb_in) : kTFreeze;
                    const double q_anti = q_anti_in ? q_anti_in[f] : 0.0;
                    const MessingerFaceResult res = solve_messinger_myers_face(
                        h_c_in[f], beta_in[f], q_anti, m_rb_in, t_rb_in,
                        b_ice_io[f], cfg);
                    t_surf_out[f] = res.t_surf;
                    f_freeze_out[f] = res.f_freeze;
                    m_ice_out[f] = res.m_ice;
                    m_evap_out[f] = res.m_evap;
                    m_rb_out[f] = res.m_rb;
                    regime_out[f] = res.regime;
                    m_err_arr[f] = res.mass_rel_err;
                    e_err_arr[f] = res.enthalpy_rel_err;
                } catch (...) {
                    omp_failed.store(true, std::memory_order_relaxed);
                }
            }
            if (omp_failed.load(std::memory_order_relaxed)) {
                return CFD_SOLVER_EXCEPTION_OR_OOM;
            }
            for (int32_t f = 0; f < n_faces; ++f) {
                m_rb_prev[f] = m_rb_out[f];
                t_rb_prev[f] = t_surf_out[f];
            }
        }
        // Advance ice thickness b_ice over substep.
        const double inv_rho_ice = 1.0 / std::max(cfg.rho_ice, 100.0);
        for (int32_t f = 0; f < n_faces; ++f) {
            b_ice_io[f] += dt_sub * m_ice_out[f] * inv_rho_ice;
            max_mass_err = std::max(max_mass_err, m_err_arr[f]);
            max_enth_err = std::max(max_enth_err, e_err_arr[f]);
        }
    }

    if (telemetry_out) {
        double total_ice_kg = 0.0;
        double total_rb_out = 0.0;
        double max_b = 0.0;
        int32_t n_glaze = 0;
        for (int32_t f = 0; f < n_faces; ++f) {
            total_ice_kg += b_ice_io[f] * area_in[f] * cfg.rho_ice;
            total_rb_out += m_rb_out[f] * area_in[f];
            max_b = std::max(max_b, b_ice_io[f]);
            if (regime_out[f] == PHASE5D_ICING_GLAZE) ++n_glaze;
        }
        const double rho_a = std::max(cfg.p_inf_pa, 1000.0) /
                             (kRAir * std::max(cfg.t_inf_k, 150.0));
        const auto lb = eval_langmuir_blodgett(
            cfg.v_inf_m_s, cfg.mvd_um, cfg.chord_m, rho_a);
        telemetry_out[0] = max_mass_err;
        telemetry_out[1] = max_enth_err;
        telemetry_out[2] = total_ice_kg;
        telemetry_out[3] = total_rb_out;
        telemetry_out[4] = max_b;
        telemetry_out[5] = lb.k_inertia;
        telemetry_out[6] = lb.beta_stag;
        telemetry_out[7] = static_cast<double>(n_glaze);
    }
    return CFD_SOLVER_OK;
}

}  // namespace cfd_solver::phase5d
