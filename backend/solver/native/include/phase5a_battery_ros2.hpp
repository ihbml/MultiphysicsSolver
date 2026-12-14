#pragma once

#include <algorithm>
#include <array>
#include <cmath>

namespace cfd_solver::phase5a {

inline constexpr double kRos2GasR = 8.31446261815324;

// ----------------------------------------------------------------------------
// 4-Stage Hatchard-Spotnitz Thermal Runaway (Exact 6x6 Jacobian L-Stable ROS2)
// ----------------------------------------------------------------------------
struct HatchardSpotnitzParams {
    double rho_cp = 2285.0 * 830.0;
    double A_sei = 1.667e15, Ea_sei = 1.3508e5, H_sei = 2.57e5, W_c = 610.4;
    double A_ne = 2.5e13, Ea_ne = 1.3508e5, H_ne = 1.714e6, t_sei_0 = 0.033;
    double A_pe = 6.667e13, Ea_pe = 1.396e5, H_pe = 3.14e5, W_p = 1221.0;
    double A_el = 5.133e25, Ea_el = 2.74e5, H_el = 1.55e5, W_e = 406.9;
};

using RunawayState = std::array<double, 6>;

inline double runaway_total_energy(const HatchardSpotnitzParams& p, const RunawayState& y) noexcept {
    return p.rho_cp * y[5] + (p.H_sei * p.W_c) * y[0] + (p.H_ne * p.W_c) * y[1]
         + (p.H_pe * p.W_p) * (1.0 - y[2]) + (p.H_el * p.W_e) * y[3];
}

inline void runaway_rhs_and_jac(
    const HatchardSpotnitzParams& p, const RunawayState& y, double q_ext,
    RunawayState& f, double J[6][6]
) noexcept {
    const double c_sei = y[0], c_ne = y[1], a_p = y[2], c_el = y[3], t_sei = y[4];
    const double t = std::max(y[5], 200.0);
    const double inv_rt = 1.0 / (kRos2GasR * t);
    const double inv_rt2 = inv_rt / t;
    const double inv_rcp = 1.0 / p.rho_cp;
    const double q1 = (p.H_sei * p.W_c) * inv_rcp;
    const double q2 = (p.H_ne * p.W_c) * inv_rcp;
    const double q3 = (p.H_pe * p.W_p) * inv_rcp;
    const double q4 = (p.H_el * p.W_e) * inv_rcp;

    const bool act1 = (c_sei > 0.0), act2 = (c_ne > 0.0);
    const bool act3 = (a_p > 0.0 && a_p < 1.0), act4 = (c_el > 0.0);
    const double k1 = act1 ? p.A_sei * std::exp(-p.Ea_sei * inv_rt) : 0.0;
    const double tun = std::exp(-std::max(t_sei, 0.0) / p.t_sei_0);
    const double k2 = act2 ? p.A_ne * tun * std::exp(-p.Ea_ne * inv_rt) : 0.0;
    const double k3 = act3 ? p.A_pe * std::exp(-p.Ea_pe * inv_rt) : 0.0;
    const double k4 = act4 ? p.A_el * std::exp(-p.Ea_el * inv_rt) : 0.0;

    const double r1 = act1 ? k1 * c_sei : 0.0;
    const double r2 = act2 ? k2 * c_ne : 0.0;
    const double r3 = act3 ? k3 * a_p * (1.0 - a_p) : 0.0;
    const double r4 = act4 ? k4 * c_el : 0.0;
    f = {{-r1, -r2, +r3, -r4, +r2, q1 * r1 + q2 * r2 + q3 * r3 + q4 * r4 + q_ext * inv_rcp}};
    if (!J) return;
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) J[i][j] = 0.0;
    const double dr1_dc = act1 ? k1 : 0.0, dr1_dt = r1 * p.Ea_sei * inv_rt2;
    const double dr2_dc = act2 ? k2 : 0.0, dr2_dtsei = (act2 && t_sei > 0.0) ? (-r2 / p.t_sei_0) : 0.0;
    const double dr2_dt = r2 * p.Ea_ne * inv_rt2;
    const double dr3_da = act3 ? k3 * (1.0 - 2.0 * a_p) : 0.0, dr3_dt = r3 * p.Ea_pe * inv_rt2;
    const double dr4_dc = act4 ? k4 : 0.0, dr4_dt = r4 * p.Ea_el * inv_rt2;

    J[0][0] = -dr1_dc; J[0][5] = -dr1_dt;
    J[1][1] = -dr2_dc; J[1][4] = -dr2_dtsei; J[1][5] = -dr2_dt;
    J[2][2] = +dr3_da; J[2][5] = +dr3_dt;
    J[3][3] = -dr4_dc; J[3][5] = -dr4_dt;
    J[4][1] = +dr2_dc; J[4][4] = +dr2_dtsei; J[4][5] = +dr2_dt;
    J[5][0] = q1 * dr1_dc; J[5][1] = q2 * dr2_dc; J[5][2] = q3 * dr3_da;
    J[5][3] = q4 * dr4_dc; J[5][4] = q2 * dr2_dtsei;
    J[5][5] = q1 * dr1_dt + q2 * dr2_dt + q3 * dr3_dt + q4 * dr4_dt;
}

inline void solve_6x6(const double a_in[6][6], const RunawayState& b_in, RunawayState& x) noexcept {
    double a[6][7];
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) a[i][j] = a_in[i][j];
        a[i][6] = b_in[i];
    }
    for (int col = 0; col < 6; ++col) {
        int piv = col;
        double mx = std::fabs(a[col][col]);
        for (int r = col + 1; r < 6; ++r) {
            if (std::fabs(a[r][col]) > mx) { mx = std::fabs(a[r][col]); piv = r; }
        }
        if (piv != col) for (int j = col; j < 7; ++j) std::swap(a[col][j], a[piv][j]);
        const double inv_p = 1.0 / a[col][col];
        for (int r = col + 1; r < 6; ++r) {
            const double fac = a[r][col] * inv_p;
            for (int j = col; j < 7; ++j) a[r][j] -= fac * a[col][j];
        }
    }
    for (int i = 5; i >= 0; --i) {
        double s = a[i][6];
        for (int j = i + 1; j < 6; ++j) s -= a[i][j] * x[j];
        x[i] = s / a[i][i];
    }
}

inline double runaway_ros2_step(
    const HatchardSpotnitzParams& p, const RunawayState& y,
    double h, double q_ext, double rtol, RunawayState& y_next
) noexcept {
    constexpr double gam = 0.29289321881345247560;
    RunawayState f0, f1, k1, k2, y_mid, rhs2;
    double J[6][6], M[6][6];
    runaway_rhs_and_jac(p, y, q_ext, f0, J);
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            M[i][j] = ((i == j) ? 1.0 : 0.0) - gam * h * J[i][j];
    solve_6x6(M, f0, k1);
    for (int i = 0; i < 6; ++i) y_mid[i] = y[i] + h * k1[i];
    runaway_rhs_and_jac(p, y_mid, q_ext, f1, nullptr);
    for (int i = 0; i < 6; ++i) rhs2[i] = f1[i] - 2.0 * k1[i];
    solve_6x6(M, rhs2, k2);
    double err_norm = 0.0;
    const double scale[6] = {1.0, 1.0, 1.0, 1.0, 1.0, 400.0};
    for (int i = 0; i < 6; ++i) {
        y_next[i] = y[i] + 1.5 * h * k1[i] + 0.5 * h * k2[i];
        const double e_i = 0.5 * h * (k1[i] + k2[i]);
        const double tol_i = 1e-2 * rtol * scale[i] + rtol * std::max(std::fabs(y[i]), std::fabs(y_next[i]));
        err_norm = std::max(err_norm, std::fabs(e_i) / std::max(tol_i, 1e-15));
    }
    return err_norm;
}

inline int advance_ros2_window(
    const HatchardSpotnitzParams& p, RunawayState& y, double dt_window,
    double q_ext, double rtol, double& max_e_rel_err
) noexcept {
    const double e0 = runaway_total_energy(p, y);
    double t = 0.0;
    double h = std::min(0.1, dt_window);
    int steps = 0;
    while (t < dt_window - 1e-13 && steps < 200000) {
        if (t + h > dt_window) h = dt_window - t;
        RunawayState y_next;
        const double err = runaway_ros2_step(p, y, h, q_ext, rtol, y_next);
        bool ok = true;
        for (int i = 0; i < 6; ++i) if (!std::isfinite(y_next[i])) ok = false;
        ok = ok && (y_next[0] >= -1e-11) && (y_next[1] >= -1e-11)
                && (y_next[2] <= 1.0 + 1e-11) && (y_next[3] >= -1e-11) && (y_next[5] >= 200.0);
        if (ok && (err <= 1.0 || h <= 1e-12)) {
            t += h;
            y = y_next;
            ++steps;
            if (q_ext == 0.0 && e0 > 0.0) {
                max_e_rel_err = std::max(max_e_rel_err, std::fabs(runaway_total_energy(p, y) - e0) / e0);
            }
            const double fac = (err > 1e-12) ? 0.85 * std::pow(err, -0.5) : 3.0;
            h = std::min(10.0, h * std::min(3.0, std::max(0.2, fac)));
        } else {
            const double fac = (ok && err > 1e-12) ? 0.8 * std::pow(err, -0.5) : 0.25;
            h = std::max(1e-12, h * std::max(0.1, std::min(0.5, fac)));
        }
    }
    return steps;
}

}  // namespace cfd_solver::phase5a
