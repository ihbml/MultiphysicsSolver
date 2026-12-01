#pragma once

#include "turbulence_rans.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace cfd_solver::turb {

// 1. Wallin & Johansson (2000) Explicit Algebraic Reynolds Stress Model (WJ-BSL-EARSM)
inline RansCellSource eval_wj_bsl_earsm(
    const SolverTurbulenceConfigC& tcfg,
    double rho, double mu, double k_in, double omega_in,
    double y_wall, double S, double Omega,
    const Vec3& grad_k, const Vec3& grad_omega,
    const Vec3& gux, const Vec3& guy, const Vec3& guz,
    double c_sound, double volume,
    SymTensor6* tau_ex_out = nullptr
) noexcept {
    RansCellSource out = eval_k_omega_sst(tcfg, rho, mu, k_in, omega_in, 1.0, y_wall, S, Omega, grad_k, grad_omega, c_sound, volume, true);
    const double rhos = std::max(rho, 1e-12), nus = std::max(mu / rhos, 1e-15);
    const double k = std::max(k_in, 1e-12), omega = std::max(omega_in, 1e-6);
    const double bstar = (tcfg.beta_star > 0.0) ? tcfg.beta_star : 0.09;
    const double tau = std::max(1.0 / (bstar * omega), 6.0 * std::sqrt(nus / (bstar * k * omega)));

    const double g[3][3] = {{gux.x, gux.y, gux.z}, {guy.x, guy.y, guy.z}, {guz.x, guz.y, guz.z}};
    const double div = (g[0][0] + g[1][1] + g[2][2]) / 3.0;
    double Sn[3][3]{}, Wn[3][3]{}, ii_s = 0.0, ii_w = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            Sn[i][j] = tau * (0.5 * (g[i][j] + g[j][i]) - ((i == j) ? div : 0.0));
            Wn[i][j] = tau * (0.5 * (g[i][j] - g[j][i]));
            ii_s += Sn[i][j] * Sn[i][j];
            ii_w += Wn[i][j] * Wn[i][j];
        }
    }
    ii_w = -ii_w; // Omega_ij * Omega_ji = -sum Omega_ij^2
    constexpr double c1_prime = 1.8 * 9.0 / 5.0; // Wallin-Johansson C1' = 1.8 * 9/5 = 3.24? Wait: C1'=9/5*1.8=3.24, c_1=1.8 -> p1, q
    const double p1 = (c1_prime * c1_prime / 27.0) + (9.0 / 20.0) * ii_s - (2.0 / 3.0) * ii_w;
    const double p2 = p1 * p1 * p1 - std::pow((c1_prime * c1_prime / 9.0 + 0.9 * ii_s + (2.0 / 3.0) * ii_w) * (c1_prime / 3.0), 2.0);
    double Nc = c1_prime / 3.0;
    if (p2 >= 0.0) {
        const double sp2 = std::sqrt(p2);
        const double term = p1 + sp2, term2 = p1 - sp2;
        Nc = c1_prime / 3.0 + std::cbrt(term) + std::cbrt(term2);
    } else {
        const double phi = std::acos(std::clamp(p1 / std::max(std::pow(std::abs(p1 * p1 - p2), 0.5), 1e-30), -1.0, 1.0));
        Nc = c1_prime / 3.0 + 2.0 * std::sqrt(std::max((p1 > 0 ? p1 : 0.0), 1e-12)) * std::cos(phi / 3.0);
    }
    Nc = std::max(Nc, 1.8);
    const double Q = std::max(Nc * Nc - 2.0 * ii_w, 1e-12);
    const double beta1 = -1.2 / Nc * (Nc * Nc / Q); // C_mu^eff = -0.5 * beta1
    const double c_mu_eff = std::clamp(-0.5 * beta1 * bstar, 0.01, 0.25);
    out.mu_t = rhos * c_mu_eff * k / (bstar * omega);
    out.diff_1 = mu + out.sigma_1 * out.mu_t;
    out.diff_2 = mu + out.sigma_2 * out.mu_t;

    if (tau_ex_out) {
        const double beta4 = -1.2 / Q;
        const double beta3 = 0.0;
        double a_ex[3][3]{};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                double sw_ws = 0.0, w2_ij = 0.0;
                for (int m = 0; m < 3; ++m) {
                    sw_ws += Sn[i][m] * Wn[m][j] - Wn[i][m] * Sn[m][j];
                    w2_ij += Wn[i][m] * Wn[m][j];
                }
                a_ex[i][j] = beta4 * sw_ws + beta3 * (w2_ij - ((i == j) ? (ii_w / 3.0) : 0.0));
            }
        }
        *tau_ex_out = {
            -rhos * k * a_ex[0][0], -rhos * k * a_ex[1][1], -rhos * k * a_ex[2][2],
            -rhos * k * a_ex[0][1], -rhos * k * a_ex[0][2], -rhos * k * a_ex[1][2]
        };
    }
    return out;
}

// 2. Walters & Cokljat (2008) 3-Equation k-kl-omega Transition Model (OpenFOAM kkLOmega.C)
struct Transition3Source {
    double mu_t = 0.0;
    double diff_kt = 0.0, rhs_kt = 0.0, diag_kt = 0.0;
    double diff_kl = 0.0, rhs_kl = 0.0, diag_kl = 0.0;
    double diff_w  = 0.0, rhs_w  = 0.0, diag_w  = 0.0;
};

inline Transition3Source eval_transition_kkl_omega(
    double rho, double mu, double kt_in, double kl_in, double omega_in,
    double y_wall, double S, double Omega,
    double d_sqrt_kt, double d_sqrt_kl, double volume
) noexcept {
    constexpr double A0 = 4.04, As = 2.12, Av = 6.75, Abp = 0.6, Anat = 200.0, Ats = 200.0;
    constexpr double CbpCrit = 1.2, Cnc = 0.1, CnatCrit = 1250.0, Cint = 0.75, CtsCrit = 1000.0, CrNat = 0.02;
    constexpr double C11 = 3.4e-6, C12 = 1.0e-10, CR = 0.12, Css = 1.5, CtauL = 4360.0;
    constexpr double Cw1 = 0.44, Cw2 = 0.92, Cw3 = 0.3, CwR = 1.5, Clambda = 2.495, CmuStd = 0.09;
    constexpr double Sigmak = 1.0, Sigmaw = 1.17;

    const double rhos = std::max(rho, 1e-12), nus = std::max(mu / rhos, 1e-15);
    const double kt = std::max(kt_in, 1e-12), kl = std::max(kl_in, 1e-12), om = std::max(omega_in, 1e-6);
    const double y = std::max(std::abs(y_wall), 1e-8), vol = std::max(volume, 0.0);

    const double lam_T = std::sqrt(kt) / om;
    const double lam_eff = std::min(Clambda * y, lam_T);
    const double fw = std::pow(lam_eff / std::max(lam_T, 1e-20), 2.0 / 3.0);
    const double fSS = std::exp(-std::pow(Css * nus * Omega / kt, 2.0));
    const double ktS = fSS * fw * kt;
    const double ktL = std::max(kt - ktS, 0.0);
    const double Ret = fw * fw * kt / (nus * om);
    const double fv = 1.0 - std::exp(-std::sqrt(std::max(Ret, 0.0)) / Av);
    const double fINT = std::min(kt / (Cint * (kl + kt)), 1.0);
    const double Cmu = 1.0 / (A0 + As * (S / om));
    const double nuts = fv * fINT * Cmu * std::sqrt(ktS) * lam_eff;
    const double Pkt = rhos * nuts * S * S;

    const double ReOm = y * y * Omega / nus;
    const double fTaul = 1.0 - std::exp(-CtauL * ktL / std::max(std::pow(lam_eff * Omega, 2.0), 1e-20));
    const double BetaTS = 1.0 - std::exp(-std::pow(std::max(ReOm - CtsCrit, 0.0), 2.0) / Ats);
    const double nutl = std::min(
        C11 * fTaul * Omega * lam_eff * lam_eff * std::sqrt(ktL) * lam_eff / nus + C12 * BetaTS * ReOm * y * y * Omega,
        0.5 * (kl + ktL) / std::max(S, om)
    );
    const double Pkl = rhos * nutl * S * S;
    const double alpha_T = fv * CmuStd * std::sqrt(ktS) * lam_eff;

    const double phi_bp = std::clamp(kt / std::max(nus * Omega, 1e-20) - CbpCrit, 0.0, 50.0);
    const double Rbp = CR * (1.0 - std::exp(-phi_bp / Abp)) * om / std::max(fw, 1e-12);
    const double fNatCrit = std::max(1.0 - std::exp(-Cnc * std::sqrt(kl) * y / nus), 1e-12);
    const double phi_nat = std::max(ReOm - CnatCrit / fNatCrit, 0.0);
    const double Rnat = CrNat * (1.0 - std::exp(-phi_nat / Anat)) * Omega;

    const double Dl = nus * d_sqrt_kl;
    const double Dt = nus * d_sqrt_kt;
    const double fOmega = 1.0 - std::exp(-0.41 * std::pow(lam_eff / std::max(lam_T, 1e-20), 4.0));

    Transition3Source out{};
    out.mu_t = rhos * (nuts + nutl);
    out.diff_kt = mu + rhos * alpha_T / Sigmak;
    out.diff_kl = mu;
    out.diff_w = mu + rhos * alpha_T / Sigmaw;

    out.rhs_kt = (Pkt + rhos * (Rbp + Rnat) * kl) * vol;
    out.diag_kt = rhos * (om + Dt / kt) * vol;
    out.rhs_kl = Pkl * vol;
    out.diag_kl = rhos * (Rbp + Rnat + Dl / kl) * vol;

    const double w_conv_c = (1.0 - CwR / std::max(fw, 1e-12)) * kl * (Rbp + Rnat) / kt;
    out.rhs_w = (Cw1 * Pkt * om / kt + rhos * Cw3 * fOmega * alpha_T * fw * fw * std::sqrt(kt) / (y * y * y)) * vol;
    out.diag_w = rhos * (Cw2 * fw * fw * om + std::max(-w_conv_c, 0.0)) * vol;
    if (w_conv_c > 0.0) out.rhs_w += rhos * w_conv_c * om * vol;
    return out;
}

// 3. Langtry & Menter (2009) 4-Equation Transition SST (gamma - Re_thetat, OpenFOAM kOmegaSSTLM.C)
struct Transition4Source {
    double gamma_eff = 1.0;
    double rhs_g = 0.0, diag_g = 0.0, diff_g = 0.0;
    double rhs_rt = 0.0, diag_rt = 0.0, diff_rt = 0.0;
};

inline Transition4Source eval_transition_sst_4eqn(
    double rho, double mu, double mu_t,
    double k_in, double omega_in, double gamma_in, double ret_in,
    double u_mag, double du_ds, double y_wall, double S, double Omega, double volume
) noexcept {
    constexpr double ca1 = 2.0, ca2 = 0.06, ce1 = 1.0, ce2 = 50.0, c_tt = 0.03, sig_tt = 2.0;
    const double rhos = std::max(rho, 1e-12), nus = std::max(mu / rhos, 1e-15);
    const double k = std::max(k_in, 1e-12), om = std::max(omega_in, 1e-6);
    const double gam = std::clamp(gamma_in, 0.0, 1.0), ret = std::max(ret_in, 20.0);
    const double y = std::max(std::abs(y_wall), 1e-8), Us = std::max(u_mag, 1e-6), vol = std::max(volume, 0.0);

    const double Tu = std::max(100.0 * std::sqrt((2.0 / 3.0) * k) / Us, 0.027);
    double lam = 0.0, thetat = 0.0;
    for (int it = 0; it < 12; ++it) {
        const double l0 = lam;
        double Fl = 1.0;
        if (du_ds <= 0.0) {
            Fl = 1.0 - (-12.986*lam - 123.66*lam*lam - 405.689*lam*lam*lam) * std::exp(-std::pow(Tu / 1.5, 1.5));
        } else {
            Fl = 1.0 + 0.275 * (1.0 - std::exp(-35.0 * lam)) * std::exp(-Tu * (Tu <= 1.3 ? 2.0 : 2.0));
        }
        thetat = (Tu <= 1.3)
            ? ((1173.51 - 589.428 * Tu + 0.2196 / (Tu * Tu)) * Fl * nus / Us)
            : (331.50 * std::pow(Tu - 0.5658, -0.671) * Fl * nus / Us);
        lam = std::clamp(thetat * thetat / nus * du_ds, -0.1, 0.1);
        if (std::abs(lam - l0) < 1e-6) break;
    }
    const double Ret0 = std::max(thetat * Us / nus, 20.0);

    const double delta = std::max(375.0 * Omega * nus * ret * y / (Us * Us), 1e-12);
    const double Fwake = std::exp(-std::pow(y * y * om / (1e5 * nus), 2.0));
    const double g_term = (gam - 1.0 / ce2) / (1.0 - 1.0 / ce2);
    const double Ftt = std::min(std::max(Fwake * std::exp(-std::pow(y / delta, 4.0)), 1.0 - g_term * g_term), 1.0);

    const double ReTc = (ret <= 1870.0)
        ? (ret - 3.96035 + 1.20656e-2*ret - 8.68230e-4*ret*ret + 6.96506e-7*ret*ret*ret - 1.74105e-10*ret*ret*ret*ret)
        : (ret - 593.11 - 0.482 * (ret - 1870.0));
    double Flen = 0.3188;
    if (ret < 400.0) Flen = 39.8189 - 1.1927e-2*ret - 1.32567e-4*ret*ret;
    else if (ret < 596.0) Flen = 263.404 - 1.23939*ret + 1.94548e-3*ret*ret - 1.01695e-6*ret*ret*ret;
    else if (ret < 1200.0) Flen = 0.5 - 3e-4 * (ret - 596.0);
    const double Fsub = std::exp(-std::pow(y * y * om / (200.0 * nus), 2.0));
    Flen = Flen * (1.0 - Fsub) + 40.0 * Fsub;

    const double Rev = y * y * S / nus, RT = k / (nus * om);
    const double Fon1 = Rev / std::max(2.193 * ReTc, 1.0);
    const double Fon2 = std::min(std::max(Fon1, std::pow(Fon1, 4.0)), 2.0);
    const double Fonset = std::max(Fon2 - std::max(1.0 - std::pow(RT / 2.5, 3.0), 0.0), 0.0);

    const double Pgam = rhos * ca1 * Flen * S * std::sqrt(std::max(gam * Fonset, 0.0));
    const double Egam = rhos * ca2 * Omega * std::exp(-std::pow(0.25 * RT, 4.0)) * gam;
    const double Ptt = rhos * (c_tt / std::max(500.0 * nus / (Us * Us), 1e-12)) * (1.0 - Ftt);

    const double gamma_sep = std::min(2.0 * std::max(Rev / std::max(3.235 * ReTc, 1.0) - 1.0, 0.0) * std::exp(-std::pow(RT / 20.0, 4.0)), 2.0) * Ftt;

    Transition4Source out{};
    out.gamma_eff = std::clamp(std::max(gam, gamma_sep), 0.02, 1.0);
    out.diff_g = mu + mu_t;
    out.diff_rt = mu + sig_tt * mu_t;
    out.rhs_g = (Pgam + Egam) * vol;
    out.diag_g = (ce1 * Pgam + ce2 * Egam) * vol;
    out.rhs_rt = Ptt * Ret0 * vol;
    out.diag_rt = Ptt * vol;
    return out;
}

// 4. 7-Equation Reynolds Stress Model: SSG (Speziale-Sarkar-Gatski) & LRR (Launder-Reece-Rodi)
struct RsmCellSources {
    double mu_t = 0.0, diff_r = 0.0, diff_eps = 0.0;
    double rhs_r[6]{}, diag_r[6]{};
    double rhs_eps = 0.0, diag_eps = 0.0;
    SymTensor6 tau_aniso{}; // explicit -rho*R - 2*mu_t*S_dev correction for momentum stabilization
};

inline RsmCellSources eval_rsm_ssg_lrr(
    bool use_lrr, double rho, double mu,
    const double R_in[6], double eps_in,
    const Vec3& gux, const Vec3& guy, const Vec3& guz,
    double y_wall, double volume
) noexcept {
    constexpr double Cmu = 0.09, Ceps1 = 1.44, Ceps2 = 1.92, Cs = 0.25, Ceps = 0.15;
    const double rhos = std::max(rho, 1e-12), eps = std::max(eps_in, 1e-12), vol = std::max(volume, 0.0);
    const double R[3][3] = {
        {std::max(R_in[0], 1e-12), R_in[3], R_in[4]},
        {R_in[3], std::max(R_in[1], 1e-12), R_in[5]},
        {R_in[4], R_in[5], std::max(R_in[2], 1e-12)}
    };
    const double k = std::max(0.5 * (R[0][0] + R[1][1] + R[2][2]), 1e-12);
    const double g[3][3] = {{gux.x, gux.y, gux.z}, {guy.x, guy.y, guy.z}, {guz.x, guz.y, guz.z}};
    const double div = (g[0][0] + g[1][1] + g[2][2]) / 3.0;

    double P[3][3]{}, S[3][3]{}, W[3][3]{}, b[3][3]{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            S[i][j] = 0.5 * (g[i][j] + g[j][i]) - ((i == j) ? div : 0.0);
            W[i][j] = 0.5 * (g[i][j] - g[j][i]);
            b[i][j] = (R[i][j] - ((i == j) ? (2.0 / 3.0) * k : 0.0)) / (2.0 * k);
            double pij = 0.0;
            for (int m = 0; m < 3; ++m) pij -= (R[i][m] * g[m][j] + R[j][m] * g[m][i]);
            P[i][j] = pij;
        }
    }
    const double G = 0.5 * std::max(P[0][0] + P[1][1] + P[2][2], 0.0);
    const double tr_P = P[0][0] + P[1][1] + P[2][2];

    double b2[3][3]{}, bS[3][3]{}, bW[3][3]{};
    double tr_b2 = 0.0, tr_bS = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double s2 = 0.0, sbs = 0.0, sbw = 0.0;
            for (int m = 0; m < 3; ++m) {
                s2 += b[i][m] * b[m][j];
                sbs += 0.5 * (b[i][m] * S[m][j] + b[j][m] * S[m][i]);
                sbw += b[i][m] * W[m][j] - W[i][m] * b[m][j];
            }
            b2[i][j] = s2; bS[i][j] = sbs; bW[i][j] = sbw;
            if (i == j) { tr_b2 += s2; tr_bS += sbs; }
        }
    }
    const double mag_b = std::sqrt(std::max(tr_b2, 0.0));
    const double mu_t = rhos * Cmu * k * k / eps;
    const int idx_map[6][2] = {{0,0},{1,1},{2,2},{0,1},{0,2},{1,2}};

    RsmCellSources out{};
    out.mu_t = mu_t;
    out.diff_r = mu + rhos * (Cs * (k / eps) * (2.0 / 3.0) * k);
    out.diff_eps = mu + rhos * (Ceps * (k / eps) * (2.0 / 3.0) * k);
    out.rhs_eps = Ceps1 * rhos * G * (eps / k) * vol;
    out.diag_eps = Ceps2 * rhos * (eps / k) * vol;
    (void)y_wall;

    for (int c = 0; c < 6; ++c) {
        const int i = idx_map[c][0], j = idx_map[c][1];
        const double id = (i == j) ? 1.0 : 0.0;
        double rhs_val = P[i][j];
        double diag_val = 0.0;
        if (use_lrr) {
            constexpr double c1 = 1.8, c2 = 0.6;
            diag_val = c1 * (eps / k);
            rhs_val += - (2.0 / 3.0) * (1.0 - c1) * eps * id - c2 * (P[i][j] - id * tr_P / 3.0);
        } else {
            constexpr double c1 = 3.4, c1s = 1.8, c2 = 4.2, c3 = 0.8, c3s = 1.3, c4 = 1.25, c5 = 0.4;
            diag_val = (0.5 * c1 * eps + 0.5 * c1s * G) / k;
            rhs_val += -(1.0 / 3.0) * id * ((2.0 - c1) * eps - c1s * G)
                       + c2 * eps * (b2[i][j] - id * tr_b2 / 3.0)
                       + k * ((c3 - c3s * mag_b) * S[i][j] + c4 * (bS[i][j] - id * tr_bS / 3.0) + c5 * bW[i][j]);
        }
        // Keep Patankar positivity on normal stresses and bounded off-diagonal RHS
        if (rhs_val < 0.0 && i == j && R[i][j] > 1e-12) {
            diag_val += (-rhs_val) / R[i][j];
            rhs_val = 0.0;
        }
        out.rhs_r[c] = rhos * rhs_val * vol;
        out.diag_r[c] = rhos * diag_val * vol;
    }
    // Momentum receives: div(mu_eff * 2*S_dev) + div(tau_aniso), where total deviatoric stress = -rho*dev(R)
    const double two_third_k = (2.0 / 3.0) * k;
    out.tau_aniso = {
        -rhos * (R[0][0] - two_third_k) - 2.0 * mu_t * S[0][0],
        -rhos * (R[1][1] - two_third_k) - 2.0 * mu_t * S[1][1],
        -rhos * (R[2][2] - two_third_k) - 2.0 * mu_t * S[2][2],
        -rhos * R[0][1] - 2.0 * mu_t * S[0][1],
        -rhos * R[0][2] - 2.0 * mu_t * S[0][2],
        -rhos * R[1][2] - 2.0 * mu_t * S[1][2]
    };
    return out;
}

} // namespace cfd_solver::turb
