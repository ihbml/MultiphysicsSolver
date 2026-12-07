#pragma once

#include "chemistry_kinetics.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace cfd_solver::chem {

// Neufeld (1972) collision integrals Omega^(1,1)* and Omega^(2,2)*
inline double omega11_neufeld(double t_star) noexcept {
    const double ts = std::max(t_star, 0.3);
    return 1.06036 * std::pow(ts, -0.15610)
         + 0.19300 * std::exp(-0.47635 * ts)
         + 1.03587 * std::exp(-1.52996 * ts)
         + 1.76474 * std::exp(-3.89411 * ts);
}

inline double omega22_neufeld(double t_star) noexcept {
    const double ts = std::max(t_star, 0.3);
    return 1.16145 * std::pow(ts, -0.14874)
         + 0.52487 * std::exp(-0.77320 * ts)
         + 2.16178 * std::exp(-2.43787 * ts);
}

// Wilke mixture viscosity [Pa s] + Hirschfelder-Curtiss mixture-averaged D_{k,m} [m^2/s]
inline void eval_wilke_hc_transport(
    const Mechanism& mech,
    const double* Y,
    double T,
    double P_pa,
    double& mu_mix_out,
    double* d_km_out
) {
    const int ns = mech.ns;
    const double tc = std::clamp(T, 200.0, 6000.0);
    const double p_safe = std::max(P_pa, 100.0);

    std::vector<double> X(static_cast<size_t>(ns), 0.0);
    const double m_mean = mech.mean_mw(Y);
    for (int k = 0; k < ns; ++k) {
        X[static_cast<size_t>(k)] = std::max(Y[k], 0.0) * (m_mean / mech.sp[static_cast<size_t>(k)].mw);
    }

    // Pure-species viscosities (Chapman-Enskog)
    std::vector<double> mu_k(static_cast<size_t>(ns), 1.8e-5);
    for (int k = 0; k < ns; ++k) {
        const auto& sk = mech.sp[static_cast<size_t>(k)];
        const double om22 = omega22_neufeld(tc / std::max(sk.eps_k_lj, 1.0));
        // mu_k [Pa s] = 2.6693e-6 * sqrt(MW_gmol * T) / (sigma_A^2 * Omega22)
        mu_k[static_cast<size_t>(k)] = 2.6693e-6 * std::sqrt((sk.mw * 1000.0) * tc) / (sk.sigma_lj * sk.sigma_lj * om22);
    }

    // Wilke mixing rule
    double mu_mix = 0.0;
    for (int k = 0; k < ns; ++k) {
        double denom = 0.0;
        for (int j = 0; j < ns; ++j) {
            const double mk = mech.sp[static_cast<size_t>(k)].mw;
            const double mj = mech.sp[static_cast<size_t>(j)].mw;
            const double term = 1.0 + std::sqrt(mu_k[static_cast<size_t>(k)] / mu_k[static_cast<size_t>(j)]) * std::pow(mj / mk, 0.25);
            const double phi_kj = (term * term) / std::sqrt(8.0 * (1.0 + mk / mj));
            denom += X[static_cast<size_t>(j)] * phi_kj;
        }
        mu_mix += (X[static_cast<size_t>(k)] * mu_k[static_cast<size_t>(k)]) / std::max(denom, 1e-30);
    }
    mu_mix_out = mu_mix;

    // Binary diffusivities D_ij (Chapman-Enskog) & Hirschfelder-Curtiss D_{k,m}
    std::vector<double> D_bin(static_cast<size_t>(ns * ns), 1e-5);
    const double p_atm = p_safe / 101325.0;
    for (int i = 0; i < ns; ++i) {
        for (int j = i; j < ns; ++j) {
            const auto& si = mech.sp[static_cast<size_t>(i)];
            const auto& sj = mech.sp[static_cast<size_t>(j)];
            const double sig_ij = 0.5 * (si.sigma_lj + sj.sigma_lj);
            const double eps_ij = std::sqrt(std::max(si.eps_k_lj * sj.eps_k_lj, 1.0));
            const double m_red = 2.0 / (1.0 / (si.mw * 1000.0) + 1.0 / (sj.mw * 1000.0));
            const double om11 = omega11_neufeld(tc / eps_ij);
            // D_ij [m^2/s] = 1.8583e-7 * T^(3/2) * sqrt(1/Mi + 1/Mj) / (P_atm * sig_ij^2 * Omega11)
            const double dij = 1.8583e-7 * std::pow(tc, 1.5) * std::sqrt(2.0 / m_red) / (p_atm * sig_ij * sig_ij * om11);
            D_bin[static_cast<size_t>(i * ns + j)] = dij;
            D_bin[static_cast<size_t>(j * ns + i)] = dij;
        }
    }

    for (int k = 0; k < ns; ++k) {
        double sum_x_over_d = 0.0;
        for (int j = 0; j < ns; ++j) {
            if (j == k) continue;
            sum_x_over_d += X[static_cast<size_t>(j)] / std::max(D_bin[static_cast<size_t>(k * ns + j)], 1e-12);
        }
        const double num = std::max(1.0 - Y[k], 1e-12);
        d_km_out[k] = (sum_x_over_d > 1e-18) ? (num / sum_x_over_d) : D_bin[static_cast<size_t>(k * ns + k)];
    }
}

// Mass-conserving Hirschfelder-Curtiss + positivity-preserving Soret diffusive flux J_k [kg/(m^2 s)]
// Guarantees sum_k J_k == 0 and Soret vanishes identically at Y_k == 0 and Y_k == 1!
inline void eval_diffusive_fluxes_with_vc(
    const Mechanism& mech,
    const double* Y,
    const double* grad_Y, // [ns * 3]
    const double* grad_T, // [3] or nullptr
    double rho,
    double T,
    const double* d_km,
    bool enable_soret,
    double* j_out         // [ns * 3]
) {
    const int ns = mech.ns;
    const double m_mean = mech.mean_mw(Y);
    const double tc = std::max(T, 200.0);
    double sum_j[3]{0.0, 0.0, 0.0};

    for (int k = 0; k < ns; ++k) {
        const double yk = std::clamp(Y[k], 0.0, 1.0);
        // Red-Team fix: positivity-preserving Soret factor vanishes at Y_k -> 0 and Y_k -> 1!
        const double alpha_t = enable_soret
            ? (-0.35 * yk * (1.0 - yk) * (std::sqrt(m_mean / mech.sp[static_cast<size_t>(k)].mw) - 1.0))
            : 0.0;
        for (int d = 0; d < 3; ++d) {
            double jk = -rho * d_km[k] * grad_Y[k * 3 + d];
            if (enable_soret && grad_T) {
                jk -= rho * d_km[k] * alpha_t * (grad_T[d] / tc);
            }
            j_out[k * 3 + d] = jk;
            sum_j[d] += jk;
        }
    }
    // Mass-conserving correction velocity V_c: J_k_corr = J_k - Y_k * sum_m J_m => sum_k J_k_corr == 0!
    for (int k = 0; k < ns; ++k) {
        const double yk = std::clamp(Y[k], 0.0, 1.0);
        for (int d = 0; d < 3; ++d) {
            j_out[k * 3 + d] -= yk * sum_j[d];
        }
    }
}

// Heterogeneous wall catalysis / washcoat: Bosanquet + slab Thiele eta_k + bulk gas-side D_km/dn Robin solve
inline void eval_wall_catalysis_robin(
    const Mechanism& mech,
    const double* Y_cell,
    double T_wall,
    double rho_wall,
    const double* d_km,
    double dn_wall,
    double washcoat_L,
    double tortuosity,
    double* y_wall_out,
    double* eta_thiele_out
) {
    constexpr double kPi = 3.14159265358979323846;
    const int ns = mech.ns;
    const double porosity = 0.4;
    const double pore_r = 1e-7; // 100 nm mesopore
    const double tau = std::max(tortuosity, 1.0);
    const double L_w = std::max(washcoat_L, 1e-6);
    const double dn = std::max(dn_wall, 1e-7);

    // Langmuir-Hinshelwood adsorption inhibition factor (1 + K_ads * Y_0)^(-1)
    const double k_ads = 5.0 * std::exp(1500.0 / std::max(T_wall, 200.0));
    const double lh_denom = 1.0 + k_ads * std::max(Y_cell[0], 0.0);
    const double k_surf_base = 2.5e3 * std::exp(-35000.0 / (kRgas * std::max(T_wall, 200.0))) / lh_denom;

    double y_sum = 0.0;
    for (int k = 0; k < ns; ++k) {
        const double mw_k = mech.sp[static_cast<size_t>(k)].mw;
        // Knudsen diffusivity D_Kn = (2/3) * r_p * sqrt(8 R T / (pi MW))
        const double d_kn = (2.0 / 3.0) * pore_r * std::sqrt(8.0 * kRgas * std::max(T_wall, 200.0) / (kPi * mw_k));
        // Bosanquet effective washcoat diffusivity
        const double d_eff = (porosity / tau) / (1.0 / std::max(d_km[k], 1e-12) + 1.0 / std::max(d_kn, 1e-12));
        // Slab Thiele modulus phi_k = L * sqrt(k_v / D_eff) and effectiveness factor eta_k = tanh(phi)/phi
        const double k_vol = (k == 0) ? (k_surf_base / L_w) : 0.0; // primary fuel oxidation on washcoat
        const double phi_k = L_w * std::sqrt(std::max(k_vol, 0.0) / std::max(d_eff, 1e-18));
        const double eta_k = (phi_k > 1e-6) ? (std::tanh(phi_k) / phi_k) : (1.0 - phi_k * phi_k / 3.0);
        if (eta_thiele_out) eta_thiele_out[k] = eta_k;

        // Red-Team fix: gas-side mass-transfer conductance uses BULK D_km / dn (not pore D_eff / dn)!
        const double k_mt = rho_wall * d_km[k] / dn;
        const double k_rxn_eff = rho_wall * eta_k * k_vol * L_w;
        const double yw = (k_mt * std::max(Y_cell[k], 0.0)) / std::max(k_mt + k_rxn_eff, 1e-30);
        y_wall_out[k] = yw;
        y_sum += yw;
    }
    // Balance inert carrier species (last species) so sum_k Y_wall == 1
    if (ns > 0 && y_sum < 1.0) {
        y_wall_out[ns - 1] += (1.0 - y_sum);
    }
}

} // namespace cfd_solver::chem
