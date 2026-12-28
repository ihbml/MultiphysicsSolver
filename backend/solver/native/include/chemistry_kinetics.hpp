#pragma once

#include "cfd_solver_abi.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver::chem {

constexpr double kRgas = 8.31446261815324;   // J / (mol K)
constexpr double kPstd = 101325.0;           // Pa

struct Nasa7Coeffs {
    double mw = 0.028;       // kg / mol
    double t_mid = 1000.0;   // K
    double low[7]{};         // T <= t_mid
    double high[7]{};        // T > t_mid
    double sigma_lj = 3.5;   // Angstrom (Lennard-Jones)
    double eps_k_lj = 100.0; // K (Lennard-Jones)
    double elem_h = 0.0;
    double elem_o = 0.0;
    double elem_c = 0.0;
    double elem_n = 0.0;
};

struct ReactionDef {
    int type = 0; // 0=Arrhenius, 1=ThirdBody, 2=Troe, 3=SRI
    bool reversible = true;
    double A = 0.0;   // SI: (mol/m^3)^(1 - sum nu_reac) / s
    double b = 0.0;
    double Ea = 0.0;  // J / mol
    double A0 = 0.0;  // low-pressure limit for Troe/SRI
    double b0 = 0.0;
    double Ea0 = 0.0;
    double troe[4]{0.5, 1e-30, 1e30, 0.0}; // a, T***, T*, T**
    double sri[5]{1.0, 0.0, 1e30, 1.0, 0.0};
    std::vector<std::pair<int, double>> reac;
    std::vector<std::pair<int, double>> prod;
    std::vector<double> eff3; // length n_species
};

struct Mechanism {
    int ns = 0;
    std::vector<Nasa7Coeffs> sp;
    std::vector<ReactionDef> rxns;

    inline double cp_molar(int k, double T) const noexcept {
        const double tc = std::clamp(T, 200.0, 6000.0);
        const double* a = (tc > sp[static_cast<size_t>(k)].t_mid) ? sp[static_cast<size_t>(k)].high : sp[static_cast<size_t>(k)].low;
        return kRgas * (a[0] + tc * (a[1] + tc * (a[2] + tc * (a[3] + tc * a[4]))));
    }
    inline double dcp_dT_molar(int k, double T) const noexcept {
        const double tc = std::clamp(T, 200.0, 6000.0);
        const double* a = (tc > sp[static_cast<size_t>(k)].t_mid) ? sp[static_cast<size_t>(k)].high : sp[static_cast<size_t>(k)].low;
        return kRgas * (a[1] + tc * (2.0 * a[2] + tc * (3.0 * a[3] + tc * 4.0 * a[4])));
    }
    inline double h_molar(int k, double T) const noexcept {
        const double tc = std::clamp(T, 200.0, 6000.0);
        const double* a = (tc > sp[static_cast<size_t>(k)].t_mid) ? sp[static_cast<size_t>(k)].high : sp[static_cast<size_t>(k)].low;
        return kRgas * tc * (a[0] + tc * (0.5 * a[1] + tc * (a[2] / 3.0 + tc * (0.25 * a[3] + 0.2 * tc * a[4]))) + a[5] / tc);
    }
    inline double s_molar(int k, double T) const noexcept {
        const double tc = std::clamp(T, 200.0, 6000.0);
        const double* a = (tc > sp[static_cast<size_t>(k)].t_mid) ? sp[static_cast<size_t>(k)].high : sp[static_cast<size_t>(k)].low;
        return kRgas * (a[0] * std::log(tc) + tc * (a[1] + tc * (0.5 * a[2] + tc * (a[3] / 3.0 + 0.25 * tc * a[4]))) + a[6]);
    }
    inline double u_molar(int k, double T) const noexcept { return h_molar(k, T) - kRgas * T; }
    inline double cv_molar(int k, double T) const noexcept { return cp_molar(k, T) - kRgas; }

    inline double mean_mw(const double* Y) const noexcept {
        double inv = 0.0;
        for (int k = 0; k < ns; ++k) inv += std::max(Y[k], 0.0) / sp[static_cast<size_t>(k)].mw;
        return (inv > 1e-30) ? (1.0 / inv) : 0.02896;
    }
    inline double enthalpy_mass(const double* Y, double T) const noexcept {
        double h = 0.0;
        for (int k = 0; k < ns; ++k) h += Y[k] * (h_molar(k, T) / sp[static_cast<size_t>(k)].mw);
        return h;
    }
    inline double internal_energy_mass(const double* Y, double T) const noexcept {
        double u = 0.0;
        for (int k = 0; k < ns; ++k) u += Y[k] * (u_molar(k, T) / sp[static_cast<size_t>(k)].mw);
        return u;
    }
    inline double cp_mass(const double* Y, double T) const noexcept {
        double cp = 0.0;
        for (int k = 0; k < ns; ++k) cp += Y[k] * (cp_molar(k, T) / sp[static_cast<size_t>(k)].mw);
        return std::max(cp, 100.0);
    }
    inline double cv_mass(const double* Y, double T) const noexcept {
        double cv = 0.0;
        for (int k = 0; k < ns; ++k) cv += Y[k] * (cv_molar(k, T) / sp[static_cast<size_t>(k)].mw);
        return std::max(cv, 100.0);
    }
};

// GRI-3.0 / O Conaire H2/O2/Ar 9-species mechanism (0:H2, 1:O2, 2:H, 3:O, 4:OH, 5:HO2, 6:H2O2, 7:H2O, 8:Ar)
inline Mechanism build_h2_o2_ar_9s() {
    Mechanism m;
    m.ns = 9;
    m.sp.resize(9);
    // H2
    m.sp[0] = {0.00201588, 1000.0,
        {2.34433112, 7.98052075e-3, -1.9478151e-5, 2.01572094e-8, -7.37611761e-12, -917.935173, 0.683010238},
        {3.33727920, -4.94024731e-5, 4.99456778e-7, -1.79566394e-10, 2.00255376e-14, -950.158922, -3.20502331},
        2.92, 38.0, 2.0, 0.0, 0.0, 0.0};
    // O2
    m.sp[1] = {0.0319988, 1000.0,
        {3.78245636, -2.99673416e-3, 9.84730201e-6, -9.68129509e-9, 3.24372837e-12, -1063.94356, 3.65767573},
        {3.28253784, 1.48308754e-3, -7.57966669e-7, 2.09470555e-10, -2.16717794e-14, -1088.45772, 5.45323129},
        3.458, 107.4, 0.0, 2.0, 0.0, 0.0};
    // H
    m.sp[2] = {0.00100794, 1000.0,
        {2.5, 0.0, 0.0, 0.0, 0.0, 25473.6599, -0.44668285},
        {2.5, 0.0, 0.0, 0.0, 0.0, 25473.6599, -0.44668285},
        2.05, 145.0, 1.0, 0.0, 0.0, 0.0};
    // O
    m.sp[3] = {0.0159994, 1000.0,
        {3.16826710, -3.27931884e-3, 6.64306396e-6, -6.12806624e-9, 2.11265971e-12, 29122.2592, 2.05193346},
        {2.56942078, -8.59741137e-5, 4.19484589e-8, -1.00177799e-11, 1.22833691e-15, 29217.5791, 4.78433864},
        2.75, 80.0, 0.0, 1.0, 0.0, 0.0};
    // OH
    m.sp[4] = {0.01700734, 1000.0,
        {3.99201543, -2.40131752e-3, 4.61793841e-6, -3.88113333e-9, 1.36411470e-12, 3615.08056, -0.103925458},
        {3.09288767, 5.48429716e-4, 1.26505228e-7, -8.79461556e-11, 1.17412376e-14, 3858.65700, 4.47669610},
        2.75, 80.0, 1.0, 1.0, 0.0, 0.0};
    // HO2
    m.sp[5] = {0.03300674, 1000.0,
        {4.30179801, -4.74912051e-3, 2.11582891e-5, -2.42763894e-8, 9.29225124e-12, 294.808040, 3.71666245},
        {4.01721090, 2.23982013e-3, -6.33658150e-7, 1.14246370e-10, -1.07908535e-14, 111.856713, 3.78510215},
        3.458, 107.4, 1.0, 2.0, 0.0, 0.0};
    // H2O2
    m.sp[6] = {0.03401468, 1000.0,
        {4.27611269, -5.42822417e-4, 1.67335701e-5, -2.15770813e-8, 8.62454363e-12, -17702.5821, 3.43505074},
        {4.16500285, 4.90831694e-3, -1.90139225e-6, 3.71185986e-10, -2.87908305e-14, -17861.7877, 2.91615662},
        3.458, 107.4, 2.0, 2.0, 0.0, 0.0};
    // H2O
    m.sp[7] = {0.01801528, 1000.0,
        {4.19864056, -2.03643410e-3, 6.52040211e-6, -5.48797062e-9, 1.77197817e-12, -30293.7267, -0.849032208},
        {3.03399249, 2.17691804e-3, -1.64072518e-7, -9.70419870e-11, 1.68200992e-14, -30004.2971, 4.96677010},
        2.605, 572.4, 2.0, 1.0, 0.0, 0.0};
    // Ar
    m.sp[8] = {0.039948, 1000.0,
        {2.5, 0.0, 0.0, 0.0, 0.0, -745.375, 4.37967491},
        {2.5, 0.0, 0.0, 0.0, 0.0, -745.375, 4.37967491},
        3.33, 136.5, 0.0, 0.0, 0.0, 0.0};

    auto add_arr = [&](double A_cgs, double b, double Ea_cal,
                       std::vector<std::pair<int, double>> r,
                       std::vector<std::pair<int, double>> p, int order) {
        ReactionDef rx;
        rx.type = 0;
        rx.reversible = true;
        // Convert cm^3/mol/s -> m^3/mol/s: factor (1e-6)^(order - 1)
        rx.A = A_cgs * std::pow(1e-6, order - 1);
        rx.b = b;
        rx.Ea = Ea_cal * 4.184;
        rx.reac = std::move(r);
        rx.prod = std::move(p);
        rx.eff3.assign(9, 1.0);
        m.rxns.push_back(std::move(rx));
    };

    // R1: H + O2 <=> O + OH
    add_arr(2.65e16, -0.6707, 17041.0, {{2, 1}, {1, 1}}, {{3, 1}, {4, 1}}, 2);
    // R2: O + H2 <=> H + OH
    add_arr(3.87e4, 2.7, 6260.0, {{3, 1}, {0, 1}}, {{2, 1}, {4, 1}}, 2);
    // R3: OH + H2 <=> H + H2O
    add_arr(2.16e8, 1.51, 3430.0, {{4, 1}, {0, 1}}, {{2, 1}, {7, 1}}, 2);
    // R4: 2 OH <=> O + H2O
    add_arr(3.57e4, 2.4, -2110.0, {{4, 2}}, {{3, 1}, {7, 1}}, 2);
    // R5: H + HO2 <=> 2 OH
    add_arr(8.4e13, 0.0, 635.0, {{2, 1}, {5, 1}}, {{4, 2}}, 2);
    // R6: H + HO2 <=> H2 + O2
    add_arr(4.48e13, 0.0, 1068.0, {{2, 1}, {5, 1}}, {{0, 1}, {1, 1}}, 2);
    // R7: OH + HO2 <=> H2O + O2
    add_arr(1.45e13, 0.0, -500.0, {{4, 1}, {5, 1}}, {{7, 1}, {1, 1}}, 2);
    // R8: H + O2 + M <=> HO2 + M (Troe falloff!)
    {
        ReactionDef rx;
        rx.type = 2; // Troe
        rx.reversible = true;
        rx.A = 4.65e12 * 1e-6;  // k_inf (2nd order)
        rx.b = 0.44;
        rx.Ea = 0.0;
        rx.A0 = 6.37e20 * 1e-12; // k_0 (3rd order)
        rx.b0 = -1.72;
        rx.Ea0 = 524.8 * 4.184;
        rx.troe[0] = 0.5; rx.troe[1] = 1e-30; rx.troe[2] = 1e30; rx.troe[3] = 0.0;
        rx.reac = {{2, 1}, {1, 1}};
        rx.prod = {{5, 1}};
        rx.eff3 = {2.0, 0.78, 1.0, 1.0, 1.0, 1.0, 1.0, 11.0, 0.67};
        m.rxns.push_back(std::move(rx));
    }
    // R9: H + OH + M <=> H2O + M (3rd body)
    {
        ReactionDef rx;
        rx.type = 1;
        rx.reversible = true;
        rx.A = 2.2e22 * 1e-12;
        rx.b = -2.0;
        rx.Ea = 0.0;
        rx.reac = {{2, 1}, {4, 1}};
        rx.prod = {{7, 1}};
        rx.eff3 = {0.73, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 3.65, 0.38};
        m.rxns.push_back(std::move(rx));
    }
    // R10: H2O2 + M <=> 2 OH + M (Troe)
    {
        ReactionDef rx;
        rx.type = 2;
        rx.reversible = true;
        rx.A = 2.95e14;          // 1st order k_inf
        rx.b = 0.0;
        rx.Ea = 48430.0 * 4.184;
        rx.A0 = 1.2e17 * 1e-6;   // 2nd order k_0
        rx.b0 = 0.0;
        rx.Ea0 = 45500.0 * 4.184;
        rx.troe[0] = 0.5; rx.troe[1] = 1e-30; rx.troe[2] = 1e30; rx.troe[3] = 0.0;
        rx.reac = {{6, 1}};
        rx.prod = {{4, 2}};
        rx.eff3 = {2.5, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 12.0, 0.64};
        m.rxns.push_back(std::move(rx));
    }
    return m;
}

// 5-species global CH4/O2/CO2/H2O/N2 mechanism
inline Mechanism build_ch4_air_5s() {
    Mechanism m;
    m.ns = 5;
    m.sp.resize(5);
    // CH4
    m.sp[0] = {0.0160425, 1000.0,
        {5.14987613, -1.36709788e-2, 4.91800599e-5, -4.84743026e-8, 1.66693956e-11, -10246.6476, -4.64130376},
        {0.074851495, 1.33909467e-2, -5.73285809e-6, 1.22292535e-9, -1.01815230e-13, -9468.34459, 18.4373180},
        3.758, 148.6, 4.0, 0.0, 1.0, 0.0};
    // O2
    m.sp[1] = {0.0319988, 1000.0,
        {3.78245636, -2.99673416e-3, 9.84730201e-6, -9.68129509e-9, 3.24372837e-12, -1063.94356, 3.65767573},
        {3.28253784, 1.48308754e-3, -7.57966669e-7, 2.09470555e-10, -2.16717794e-14, -1088.45772, 5.45323129},
        3.458, 107.4, 0.0, 2.0, 0.0, 0.0};
    // CO2
    m.sp[2] = {0.0440095, 1000.0,
        {2.35677352, 8.98459677e-3, -7.12356269e-6, 2.45919022e-9, -1.43699548e-13, -48371.9697, 9.90105222},
        {3.85746029, 4.41437026e-3, -2.21481404e-6, 5.23490188e-10, -4.72084164e-14, -48759.1660, 2.27163806},
        3.763, 244.0, 0.0, 2.0, 1.0, 0.0};
    // H2O
    m.sp[3] = {0.01801528, 1000.0,
        {4.19864056, -2.03643410e-3, 6.52040211e-6, -5.48797062e-9, 1.77197817e-12, -30293.7267, -0.849032208},
        {3.03399249, 2.17691804e-3, -1.64072518e-7, -9.70419870e-11, 1.68200992e-14, -30004.2971, 4.96677010},
        2.605, 572.4, 2.0, 1.0, 0.0, 0.0};
    // N2
    m.sp[4] = {0.0280134, 1000.0,
        {3.29867700, 1.40824040e-3, -3.96322200e-6, 5.64151500e-9, -2.44485400e-12, -1020.89990, 3.95037200},
        {2.92664000, 1.48797680e-3, -5.68476000e-7, 1.00970380e-10, -6.75335100e-15, -922.797700, 5.98052800},
        3.621, 97.53, 0.0, 0.0, 0.0, 2.0};

    ReactionDef rx;
    rx.type = 0;
    rx.reversible = false;
    rx.A = 2.119e11 * 1e-6;
    rx.b = 0.0;
    rx.Ea = 2.027e5;
    rx.reac = {{0, 1.0}, {1, 2.0}};
    rx.prod = {{2, 1.0}, {3, 2.0}};
    rx.eff3.assign(5, 1.0);
    m.rxns.push_back(std::move(rx));
    return m;
}

// 7-species 5-step global syngas/methane combustion mechanism:
// 0:CH4, 1:CO, 2:H2, 3:O2, 4:CO2, 5:H2O, 6:N2 (GRI-3.0 NASA-7 thermo, integer reaction orders, SI units).
inline Mechanism build_syngas_ch4_co_h2_air_7s() {
    Mechanism m;
    m.ns = 7;
    m.sp.resize(7);
    // 0: CH4
    m.sp[0] = {0.0160425, 1000.0,
        {5.14987613, -1.36709788e-2, 4.91800599e-5, -4.84743026e-8, 1.66693956e-11, -10246.6476, -4.64130376},
        {0.074851495, 1.33909467e-2, -5.73285809e-6, 1.22292535e-9, -1.01815230e-13, -9468.34459, 18.4373180},
        3.758, 148.6, 4.0, 0.0, 1.0, 0.0};
    // 1: CO
    m.sp[1] = {0.0280101, 1000.0,
        {3.57953347, -6.10353680e-4, 1.01681433e-6, 9.07005884e-10, -9.04424499e-13, -14344.0860, 3.50840928},
        {2.71518561, 2.06252743e-3, -9.98825771e-7, 2.30053008e-10, -2.03647716e-14, -14151.8724, 7.81868772},
        3.65, 98.1, 0.0, 1.0, 1.0, 0.0};
    // 2: H2
    m.sp[2] = {0.00201588, 1000.0,
        {2.34433112, 7.98052075e-3, -1.9478151e-5, 2.01572094e-8, -7.37611761e-12, -917.935173, 0.683010238},
        {3.33727920, -4.94024731e-5, 4.99456778e-7, -1.79566394e-10, 2.00255376e-14, -950.158922, -3.20502331},
        2.92, 38.0, 2.0, 0.0, 0.0, 0.0};
    // 3: O2
    m.sp[3] = {0.0319988, 1000.0,
        {3.78245636, -2.99673416e-3, 9.84730201e-6, -9.68129509e-9, 3.24372837e-12, -1063.94356, 3.65767573},
        {3.28253784, 1.48308754e-3, -7.57966669e-7, 2.09470555e-10, -2.16717794e-14, -1088.45772, 5.45323129},
        3.458, 107.4, 0.0, 2.0, 0.0, 0.0};
    // 4: CO2
    m.sp[4] = {0.0440095, 1000.0,
        {2.35677352, 8.98459677e-3, -7.12356269e-6, 2.45919022e-9, -1.43699548e-13, -48371.9697, 9.90105222},
        {3.85746029, 4.41437026e-3, -2.21481404e-6, 5.23490188e-10, -4.72084164e-14, -48759.1660, 2.27163806},
        3.763, 244.0, 0.0, 2.0, 1.0, 0.0};
    // 5: H2O
    m.sp[5] = {0.01801528, 1000.0,
        {4.19864056, -2.03643410e-3, 6.52040211e-6, -5.48797062e-9, 1.77197817e-12, -30293.7267, -0.849032208},
        {3.03399249, 2.17691804e-3, -1.64072518e-7, -9.70419870e-11, 1.68200992e-14, -30004.2971, 4.96677010},
        2.605, 572.4, 2.0, 1.0, 0.0, 0.0};
    // 6: N2
    m.sp[6] = {0.0280134, 1000.0,
        {3.29867700, 1.40824040e-3, -3.96322200e-6, 5.64151500e-9, -2.44485400e-12, -1020.89990, 3.95037200},
        {2.92664000, 1.48797680e-3, -5.68476000e-7, 1.00970380e-10, -6.75335100e-15, -922.797700, 5.98052800},
        3.621, 97.53, 0.0, 0.0, 0.0, 2.0};

    auto add_rxn_si = [&](bool rev, double A_si, double b, double Ea_J_mol,
                          std::vector<std::pair<int, double>> r,
                          std::vector<std::pair<int, double>> p) {
        ReactionDef rx;
        rx.type = 0;
        rx.reversible = rev;
        rx.A = A_si;
        rx.b = b;
        rx.Ea = Ea_J_mol;
        rx.reac = std::move(r);
        rx.prod = std::move(p);
        rx.eff3.assign(7, 1.0);
        m.rxns.push_back(std::move(rx));
    };

    // R1: CH4 + 2 O2 -> CO2 + 2 H2O (irrev, order 3)
    add_rxn_si(false, 2.119e5, 0.0, 2.027e5, {{0, 1.0}, {3, 2.0}}, {{4, 1.0}, {5, 2.0}});
    // R2: CH4 + H2O <=> CO + 3 H2 (steam reforming, order 2 fwd / 4 rev)
    add_rxn_si(true,  3.0e5,   0.0, 1.255e5, {{0, 1.0}, {5, 1.0}}, {{1, 1.0}, {2, 3.0}});
    // R3: 2 CO + O2 <=> 2 CO2 (CO oxidation, order 3 fwd / 2 rev)
    add_rxn_si(true,  1.0e8,   0.0, 1.674e5, {{1, 2.0}, {3, 1.0}}, {{4, 2.0}});
    // R4: 2 H2 + O2 <=> 2 H2O (H2 oxidation, order 3 fwd / 2 rev)
    add_rxn_si(true,  5.0e8,   0.0, 1.464e5, {{2, 2.0}, {3, 1.0}}, {{5, 2.0}});
    // R5: CO + H2O <=> CO2 + H2 (water-gas shift, order 2 fwd / 2 rev)
    add_rxn_si(true,  2.75e6,  0.0, 8.368e4, {{1, 1.0}, {5, 1.0}}, {{4, 1.0}, {2, 1.0}});
    return m;
}

inline Mechanism get_mechanism(int32_t id) {
    if (id == CHEM_MECH_CH4_AIR_5S) return build_ch4_air_5s();
    if (id == CHEM_MECH_SYNGAS_CH4_CO_H2_AIR_7S) return build_syngas_ch4_co_h2_air_7s();
    return build_h2_o2_ar_9s();
}

inline bool lu_factor(std::vector<double>& a, int n, std::vector<int>& piv) {
    piv.resize(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) piv[static_cast<size_t>(i)] = i;
    for (int k = 0; k < n; ++k) {
        int p = k;
        double best = std::abs(a[static_cast<size_t>(k * n + k)]);
        for (int r = k + 1; r < n; ++r) {
            const double v = std::abs(a[static_cast<size_t>(r * n + k)]);
            if (v > best) { best = v; p = r; }
        }
        if (best < 1e-300) return false;
        if (p != k) {
            std::swap(piv[static_cast<size_t>(k)], piv[static_cast<size_t>(p)]);
            for (int c = 0; c < n; ++c) std::swap(a[static_cast<size_t>(k * n + c)], a[static_cast<size_t>(p * n + c)]);
        }
        const double inv = 1.0 / a[static_cast<size_t>(k * n + k)];
        for (int r = k + 1; r < n; ++r) {
            const double f = a[static_cast<size_t>(r * n + k)] * inv;
            a[static_cast<size_t>(r * n + k)] = f;
            for (int c = k + 1; c < n; ++c) a[static_cast<size_t>(r * n + c)] -= f * a[static_cast<size_t>(k * n + c)];
        }
    }
    return true;
}

inline void lu_solve_factored(const std::vector<double>& lu, const std::vector<int>& piv, int n, const double* b, double* x) {
    for (int i = 0; i < n; ++i) x[i] = b[piv[static_cast<size_t>(i)]];
    for (int i = 1; i < n; ++i) {
        double s = x[i];
        for (int j = 0; j < i; ++j) s -= lu[static_cast<size_t>(i * n + j)] * x[j];
        x[i] = s;
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = x[i];
        for (int j = i + 1; j < n; ++j) s -= lu[static_cast<size_t>(i * n + j)] * x[j];
        x[i] = s / lu[static_cast<size_t>(i * n + i)];
    }
}

// Evaluate molar rates [mol/(m^3 s)] and optional exact analytic Jacobian d(omega)/d(C, T)
inline void eval_molar_rates_and_jac(
    const Mechanism& mech,
    const double* C_in,
    double T,
    std::vector<double>& omega,
    std::vector<double>* dwdC,
    std::vector<double>* dwdT,
    std::vector<double>* P_prod = nullptr,
    std::vector<double>* D_dest = nullptr
) {
    const int ns = mech.ns;
    omega.assign(static_cast<size_t>(ns), 0.0);
    if (dwdC) dwdC->assign(static_cast<size_t>(ns * ns), 0.0);
    if (dwdT) dwdT->assign(static_cast<size_t>(ns), 0.0);
    if (P_prod) P_prod->assign(static_cast<size_t>(ns * ns), 0.0);
    if (D_dest) D_dest->assign(static_cast<size_t>(ns * ns), 0.0);

    std::vector<double> C(static_cast<size_t>(ns));
    for (int k = 0; k < ns; ++k) C[static_cast<size_t>(k)] = std::max(C_in[k], 0.0);
    const double tc = std::clamp(T, 200.0, 6000.0);
    constexpr double kLn10 = 2.30258509299404568402;

    for (const auto& rx : mech.rxns) {
        double Meff = 0.0;
        if (rx.type >= 1) {
            for (int k = 0; k < ns; ++k) Meff += rx.eff3[static_cast<size_t>(k)] * C[static_cast<size_t>(k)];
        }
        double Kf = rx.A * std::pow(tc, rx.b) * std::exp(-rx.Ea / (kRgas * tc));
        const double dlnk_inf = rx.b / tc + rx.Ea / (kRgas * tc * tc);
        double dlnKf_dlnM = 0.0;
        double dlnKf_dT = dlnk_inf;

        if (rx.type == 1) {
            Kf *= Meff;
            dlnKf_dlnM = 1.0;
        } else if (rx.type >= 2) {
            const double k0 = rx.A0 * std::pow(tc, rx.b0) * std::exp(-rx.Ea0 / (kRgas * tc));
            const double Pr = std::max(k0 * Meff / std::max(Kf, 1e-300), 1e-300);
            const double dlnk0 = rx.b0 / tc + rx.Ea0 / (kRgas * tc * tc);
            const double dlnPr_dT = dlnk0 - dlnk_inf;
            double F = 1.0, dlnF_dlnPr = 0.0, dlnF_dT_Pr = 0.0;
            if (rx.type == 2) {
                const double e1 = std::exp(-tc / std::max(rx.troe[1], 1e-30));
                const double e2 = std::exp(-tc / std::max(rx.troe[2], 1e-30));
                const double e3 = (rx.troe[3] > 0.0) ? std::exp(-rx.troe[3] / tc) : 0.0;
                const double Fcent = std::max((1.0 - rx.troe[0]) * e1 + rx.troe[0] * e2 + e3, 1e-300);
                const double dFcent = -(1.0 - rx.troe[0]) * e1 / std::max(rx.troe[1], 1e-30)
                                    - rx.troe[0] * e2 / std::max(rx.troe[2], 1e-30)
                                    + ((rx.troe[3] > 0.0) ? (rx.troe[3] / (tc * tc)) * e3 : 0.0);
                const double logFc = std::log10(Fcent);
                const double dlogFc = dFcent / (Fcent * kLn10);
                const double lP = std::log10(Pr);
                const double c = -0.4 - 0.67 * logFc;
                const double n = 0.75 - 1.27 * logFc;
                const double d = 0.14;
                const double u = lP + c;
                const double den = n - d * u;
                const double f1 = u / den;
                const double denom2 = 1.0 + f1 * f1;
                F = std::pow(10.0, logFc / denom2);
                dlnF_dlnPr = -2.0 * n * logFc * f1 / (denom2 * denom2 * den * den);
                const double dc = -0.67 * dlogFc, dn = -1.27 * dlogFc;
                const double df1 = (dc * den - u * (dn - d * dc)) / (den * den);
                dlnF_dT_Pr = kLn10 * (dlogFc * denom2 - logFc * 2.0 * f1 * df1) / (denom2 * denom2);
            } else {
                const double lP = std::log10(Pr);
                const double X = 1.0 / (1.0 + lP * lP);
                const double B = std::max(rx.sri[0] * std::exp(-rx.sri[1] / tc) + std::exp(-tc / std::max(rx.sri[2], 1e-30)), 1e-300);
                F = std::pow(B, X) * rx.sri[3] * std::pow(tc, rx.sri[4]);
                dlnF_dlnPr = std::log(B) * (-2.0 * lP * X * X) / kLn10;
                const double dB = rx.sri[0] * std::exp(-rx.sri[1] / tc) * (rx.sri[1] / (tc * tc))
                                - std::exp(-tc / std::max(rx.sri[2], 1e-30)) / std::max(rx.sri[2], 1e-30);
                dlnF_dT_Pr = X * dB / B + rx.sri[4] / tc;
            }
            Kf *= (Pr / (1.0 + Pr)) * F;
            dlnKf_dlnM = 1.0 / (1.0 + Pr) + dlnF_dlnPr;
            dlnKf_dT = dlnk_inf + dlnPr_dT / (1.0 + Pr) + dlnF_dT_Pr + dlnF_dlnPr * dlnPr_dT;
        }

        double qf = Kf;
        for (const auto& [k, nu] : rx.reac) qf *= std::pow(C[static_cast<size_t>(k)], nu);

        double qr = 0.0, dlnKr_dT = 0.0;
        if (rx.reversible) {
            double dG = 0.0, dH = 0.0, dnu = 0.0;
            for (const auto& [k, nu] : rx.prod) {
                dG += nu * (mech.h_molar(k, tc) - tc * mech.s_molar(k, tc));
                dH += nu * mech.h_molar(k, tc);
                dnu += nu;
            }
            for (const auto& [k, nu] : rx.reac) {
                dG -= nu * (mech.h_molar(k, tc) - tc * mech.s_molar(k, tc));
                dH -= nu * mech.h_molar(k, tc);
                dnu -= nu;
            }
            const double Kc = std::max(std::exp(-dG / (kRgas * tc)) * std::pow(kPstd / (kRgas * tc), dnu), 1e-300);
            const double Kr = Kf / Kc;
            qr = Kr;
            for (const auto& [k, nu] : rx.prod) qr *= std::pow(C[static_cast<size_t>(k)], nu);
            const double dlnKc_dT = dH / (kRgas * tc * tc) - dnu / tc;
            dlnKr_dT = dlnKf_dT - dlnKc_dT;
        }

        const double qnet = qf - qr;
        for (const auto& [k, nu] : rx.prod) omega[static_cast<size_t>(k)] += nu * qnet;
        for (const auto& [k, nu] : rx.reac) omega[static_cast<size_t>(k)] -= nu * qnet;

        // Production-destruction mass flux matrix for MPRK22 (P_ij = D_ji >= 0)
        if (P_prod && D_dest) {
            auto scatter_pd = [&](const std::vector<std::pair<int, double>>& src,
                                  const std::vector<std::pair<int, double>>& dst, double rate) {
                if (rate <= 0.0) return;
                double m_tot = 0.0;
                for (const auto& [k, nu] : src) m_tot += nu * mech.sp[static_cast<size_t>(k)].mw;
                if (m_tot <= 1e-300) return;
                for (const auto& [i, nui] : dst) {
                    const double mi = nui * mech.sp[static_cast<size_t>(i)].mw;
                    for (const auto& [j, nuj] : src) {
                        const double mj = nuj * mech.sp[static_cast<size_t>(j)].mw;
                        const double transfer = rate * (mi * mj / m_tot);
                        (*P_prod)[static_cast<size_t>(i * ns + j)] += transfer;
                        (*D_dest)[static_cast<size_t>(j * ns + i)] += transfer;
                    }
                }
            };
            scatter_pd(rx.reac, rx.prod, qf);
            if (rx.reversible) scatter_pd(rx.prod, rx.reac, qr);
        }

        if (dwdC || dwdT) {
            std::vector<double> nu_net(static_cast<size_t>(ns), 0.0);
            for (const auto& [k, nu] : rx.prod) nu_net[static_cast<size_t>(k)] += nu;
            for (const auto& [k, nu] : rx.reac) nu_net[static_cast<size_t>(k)] -= nu;
            std::vector<double> dq_dC(static_cast<size_t>(ns), 0.0);
            for (const auto& [j, nu] : rx.reac) {
                if (C[static_cast<size_t>(j)] > 0.0) dq_dC[static_cast<size_t>(j)] += qf * nu / C[static_cast<size_t>(j)];
            }
            for (const auto& [j, nu] : rx.prod) {
                if (C[static_cast<size_t>(j)] > 0.0) dq_dC[static_cast<size_t>(j)] -= qr * nu / C[static_cast<size_t>(j)];
            }
            if (rx.type >= 1 && Meff > 0.0) {
                for (int j = 0; j < ns; ++j) dq_dC[static_cast<size_t>(j)] += qnet * dlnKf_dlnM * rx.eff3[static_cast<size_t>(j)] / Meff;
            }
            const double dq_dT = qf * dlnKf_dT - qr * dlnKr_dT;
            for (int i = 0; i < ns; ++i) {
                const double nui = nu_net[static_cast<size_t>(i)];
                if (nui == 0.0) continue;
                if (dwdC) {
                    for (int j = 0; j < ns; ++j) (*dwdC)[static_cast<size_t>(i * ns + j)] += nui * dq_dC[static_cast<size_t>(j)];
                }
                if (dwdT) (*dwdT)[static_cast<size_t>(i)] += nui * dq_dT;
            }
        }
    }
}

// Constant-volume or constant-pressure reactor RHS and exact variable-cp/cv Jacobian for z = (C_0..C_{ns-1}, T)
inline void eval_reactor_rhs_and_jac(
    const Mechanism& mech,
    const double* z,
    bool const_p,
    std::vector<double>& rhs,
    std::vector<double>* jac
) {
    const int ns = mech.ns;
    const int n = ns + 1;
    const double T = std::clamp(z[ns], 200.0, 6000.0);
    std::vector<double> omega, dwdC, dwdT;
    eval_molar_rates_and_jac(mech, z, T, omega, jac ? &dwdC : nullptr, jac ? &dwdT : nullptr);

    rhs.assign(static_cast<size_t>(n), 0.0);
    double num = 0.0, den = 0.0;
    std::vector<double> ek(static_cast<size_t>(ns)), ck(static_cast<size_t>(ns)), dck(static_cast<size_t>(ns));
    for (int k = 0; k < ns; ++k) {
        rhs[static_cast<size_t>(k)] = omega[static_cast<size_t>(k)];
        ek[static_cast<size_t>(k)] = const_p ? mech.h_molar(k, T) : mech.u_molar(k, T);
        ck[static_cast<size_t>(k)] = const_p ? mech.cp_molar(k, T) : mech.cv_molar(k, T);
        dck[static_cast<size_t>(k)] = mech.dcp_dT_molar(k, T);
        num += ek[static_cast<size_t>(k)] * omega[static_cast<size_t>(k)];
        den += std::max(z[k], 0.0) * ck[static_cast<size_t>(k)];
    }
    const double D = std::max(den, 1e-12);
    const double N = -num;
    rhs[static_cast<size_t>(ns)] = N / D;

    if (jac) {
        jac->assign(static_cast<size_t>(n * n), 0.0);
        for (int i = 0; i < ns; ++i) {
            for (int j = 0; j < ns; ++j) (*jac)[static_cast<size_t>(i * n + j)] = dwdC[static_cast<size_t>(i * ns + j)];
            (*jac)[static_cast<size_t>(i * n + ns)] = dwdT[static_cast<size_t>(i)];
        }
        // Exact quotient-rule temperature row: d(N/D)/dC_j & d(N/D)/dT
        for (int j = 0; j < ns; ++j) {
            double dN_dCj = 0.0;
            for (int k = 0; k < ns; ++k) dN_dCj -= ek[static_cast<size_t>(k)] * dwdC[static_cast<size_t>(k * ns + j)];
            (*jac)[static_cast<size_t>(ns * n + j)] = (dN_dCj * D - N * ck[static_cast<size_t>(j)]) / (D * D);
        }
        double dN_dT = 0.0, dD_dT = 0.0;
        for (int k = 0; k < ns; ++k) {
            dN_dT -= ck[static_cast<size_t>(k)] * omega[static_cast<size_t>(k)] + ek[static_cast<size_t>(k)] * dwdT[static_cast<size_t>(k)];
            dD_dT += std::max(z[k], 0.0) * dck[static_cast<size_t>(k)];
        }
        (*jac)[static_cast<size_t>(ns * n + ns)] = (dN_dT * D - N * dD_dT) / (D * D);
    }
}

// Recover temperature from conserved enthalpy (const P) or internal energy (const V) via Newton
inline double recover_temp_from_energy(const Mechanism& mech, const double* Y, double target_e, double T_init, bool const_p) {
    double T = std::clamp(T_init, 200.0, 6000.0);
    for (int it = 0; it < 40; ++it) {
        const double f = (const_p ? mech.enthalpy_mass(Y, T) : mech.internal_energy_mass(Y, T)) - target_e;
        const double df = const_p ? mech.cp_mass(Y, T) : mech.cv_mass(Y, T);
        const double dT = f / std::max(df, 100.0);
        T = std::clamp(T - dT, 200.0, 6000.0);
        if (std::abs(dT) < 1e-11) break;
    }
    return T;
}

// Lang-Verwer ROS3P adaptive stiff integrator (single LU factorization per step)
inline int integrate_ros3p(
    const Mechanism& mech,
    bool const_p,
    double P_pa,
    double dt_total,
    double rtol,
    double atol,
    int max_substeps,
    std::vector<double>& Y,
    double& T,
    double& rho
) {
    const int ns = mech.ns;
    const int n = ns + 1;
    const double e_target = const_p ? mech.enthalpy_mass(Y.data(), T) : mech.internal_energy_mass(Y.data(), T);

    // Exact Lang-Verwer ROS3P tableau (Hairer/Lang-Verwer 2001): W*k_i = h*f(z + sum a_ij k_j) + sum c_ij k_j
    constexpr double gam = 0.7886751345948129; // (3 + sqrt(3))/6
    constexpr double a21 = 1.0;
    constexpr double a31 = 1.0, a32 = 0.0;
    constexpr double c21 = -1.0;
    constexpr double c31 = -0.7886751345948129, c32 = -1.0773502691896257;
    constexpr double m1 = 2.0 / 3.0, m2 = 0.0, m3 = 1.0 / 3.0;
    constexpr double e1 = 1.0 / 3.0, e2 = -1.0 / 3.0, e3 = 0.0;

    std::vector<double> z(static_cast<size_t>(n), 0.0);
    for (int k = 0; k < ns; ++k) z[static_cast<size_t>(k)] = rho * std::max(Y[static_cast<size_t>(k)], 0.0) / mech.sp[static_cast<size_t>(k)].mw;
    z[static_cast<size_t>(ns)] = T;

    double t = 0.0;
    double h = std::min(dt_total, std::max(1e-9, dt_total * 0.05));
    int steps = 0;
    std::vector<double> f0, f1, f2, J, W, rhs_s(static_cast<size_t>(n)), k1(static_cast<size_t>(n)), k2(static_cast<size_t>(n)), k3(static_cast<size_t>(n)), ztmp(static_cast<size_t>(n)), znew(static_cast<size_t>(n));
    std::vector<int> piv;

    while (t < dt_total - 1e-15 && steps < max_substeps) {
        if (t + h > dt_total) h = dt_total - t;
        eval_reactor_rhs_and_jac(mech, z.data(), const_p, f0, &J);
        W.assign(static_cast<size_t>(n * n), 0.0);
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) W[static_cast<size_t>(i * n + j)] = -gam * h * J[static_cast<size_t>(i * n + j)];
            W[static_cast<size_t>(i * n + i)] += 1.0;
        }
        if (!lu_factor(W, n, piv)) { h *= 0.25; continue; }

        for (int i = 0; i < n; ++i) rhs_s[static_cast<size_t>(i)] = f0[static_cast<size_t>(i)];
        lu_solve_factored(W, piv, n, rhs_s.data(), k1.data());

        for (int i = 0; i < n; ++i) ztmp[static_cast<size_t>(i)] = z[static_cast<size_t>(i)] + h * a21 * k1[static_cast<size_t>(i)];
        eval_reactor_rhs_and_jac(mech, ztmp.data(), const_p, f1, nullptr);
        for (int i = 0; i < n; ++i) {
            double jk1 = 0.0;
            for (int m = 0; m < n; ++m) jk1 += J[static_cast<size_t>(i * n + m)] * k1[static_cast<size_t>(m)];
            rhs_s[static_cast<size_t>(i)] = f1[static_cast<size_t>(i)] + h * c21 * jk1;
        }
        lu_solve_factored(W, piv, n, rhs_s.data(), k2.data());

        for (int i = 0; i < n; ++i) ztmp[static_cast<size_t>(i)] = z[static_cast<size_t>(i)] + h * (a31 * k1[static_cast<size_t>(i)] + a32 * k2[static_cast<size_t>(i)]);
        eval_reactor_rhs_and_jac(mech, ztmp.data(), const_p, f2, nullptr);
        for (int i = 0; i < n; ++i) {
            double jsum = 0.0;
            for (int m = 0; m < n; ++m) {
                jsum += J[static_cast<size_t>(i * n + m)] * (c31 * k1[static_cast<size_t>(m)] + c32 * k2[static_cast<size_t>(m)]);
            }
            rhs_s[static_cast<size_t>(i)] = f2[static_cast<size_t>(i)] + h * jsum;
        }
        lu_solve_factored(W, piv, n, rhs_s.data(), k3.data());

        double err2 = 0.0;
        for (int i = 0; i < n; ++i) {
            znew[static_cast<size_t>(i)] = z[static_cast<size_t>(i)] + h * (m1 * k1[static_cast<size_t>(i)] + m2 * k2[static_cast<size_t>(i)] + m3 * k3[static_cast<size_t>(i)]);
            const double ei = h * (e1 * k1[static_cast<size_t>(i)] + e2 * k2[static_cast<size_t>(i)] + e3 * k3[static_cast<size_t>(i)]);
            const double sc = atol + rtol * std::max(std::abs(z[static_cast<size_t>(i)]), std::abs(znew[static_cast<size_t>(i)]));
            const double r = ei / sc;
            err2 += r * r;
        }
        const double err = std::sqrt(err2 / static_cast<double>(n));
        if (err <= 1.0 || h <= 1e-15) {
            t += h;
            ++steps;
            for (int k = 0; k < ns; ++k) z[static_cast<size_t>(k)] = std::max(znew[static_cast<size_t>(k)], 0.0);
            z[static_cast<size_t>(ns)] = std::clamp(znew[static_cast<size_t>(ns)], 200.0, 6000.0);
            // Re-sync mass fractions & constant-P density
            double rho_tot = 0.0;
            for (int k = 0; k < ns; ++k) rho_tot += z[static_cast<size_t>(k)] * mech.sp[static_cast<size_t>(k)].mw;
            if (rho_tot > 1e-30) {
                for (int k = 0; k < ns; ++k) Y[static_cast<size_t>(k)] = (z[static_cast<size_t>(k)] * mech.sp[static_cast<size_t>(k)].mw) / rho_tot;
            }
            T = recover_temp_from_energy(mech, Y.data(), e_target, z[static_cast<size_t>(ns)], const_p);
            if (const_p) {
                rho = P_pa * mech.mean_mw(Y.data()) / (kRgas * T);
                for (int k = 0; k < ns; ++k) z[static_cast<size_t>(k)] = rho * Y[static_cast<size_t>(k)] / mech.sp[static_cast<size_t>(k)].mw;
            }
            z[static_cast<size_t>(ns)] = T;
            const double fac = std::clamp(0.85 * std::pow(std::max(err, 1e-6), -1.0 / 3.0), 0.2, 4.0);
            h = std::min(h * fac, dt_total - t);
        } else {
            const double fac = std::clamp(0.85 * std::pow(err, -1.0 / 3.0), 0.1, 0.5);
            h = std::max(h * fac, 1e-15);
        }
    }
    return steps;
}

// Linear M-matrix Kopecz-Meister MPRK22(alpha) (unconditionally positive & mass-exact + T2 energy recovery)
inline int integrate_mprk22(
    const Mechanism& mech,
    bool const_p,
    double P_pa,
    double dt_total,
    double alpha_param,
    int max_substeps,
    std::vector<double>& Y,
    double& T,
    double& rho
) {
    const int ns = mech.ns;
    const double alpha = std::max(alpha_param, 0.5);
    const double b1 = 1.0 - 1.0 / (2.0 * alpha);
    const double b2 = 1.0 / (2.0 * alpha);
    const double e_target = const_p ? mech.enthalpy_mass(Y.data(), T) : mech.internal_energy_mass(Y.data(), T);
    const int nsub = std::clamp(max_substeps > 0 ? max_substeps : 200, 1, 2000);
    const double h = dt_total / static_cast<double>(nsub);

    std::vector<double> C(static_cast<size_t>(ns)), omega, P1, D1, P2, D2;
    std::vector<double> M(static_cast<size_t>(ns * ns)), Y2(static_cast<size_t>(ns)), Ynew(static_cast<size_t>(ns)), sig(static_cast<size_t>(ns));
    std::vector<int> piv;

    for (int s = 0; s < nsub; ++s) {
        if (const_p) rho = P_pa * mech.mean_mw(Y.data()) / (kRgas * T);
        for (int k = 0; k < ns; ++k) C[static_cast<size_t>(k)] = rho * std::max(Y[static_cast<size_t>(k)], 0.0) / mech.sp[static_cast<size_t>(k)].mw;
        eval_molar_rates_and_jac(mech, C.data(), T, omega, nullptr, nullptr, &P1, &D1);

        // Stage 1: linear M-matrix (1^T M = 1^T)
        M.assign(static_cast<size_t>(ns * ns), 0.0);
        for (int i = 0; i < ns; ++i) {
            double dsum = 0.0;
            for (int j = 0; j < ns; ++j) {
                if (i == j) continue;
                dsum += D1[static_cast<size_t>(i * ns + j)] / std::max(rho, 1e-30);
                M[static_cast<size_t>(i * ns + j)] = -alpha * h * (P1[static_cast<size_t>(i * ns + j)] / std::max(rho, 1e-30)) / std::max(Y[static_cast<size_t>(j)], 1e-300);
            }
            M[static_cast<size_t>(i * ns + i)] = 1.0 + alpha * h * dsum / std::max(Y[static_cast<size_t>(i)], 1e-300);
        }
        if (!lu_factor(M, ns, piv)) break;
        lu_solve_factored(M, piv, ns, Y.data(), Y2.data());
        double s2 = 0.0;
        for (double& v : Y2) { v = std::max(v, 0.0); s2 += v; }
        if (s2 > 1e-30) for (double& v : Y2) v /= s2;

        // Red-Team fix: recover intermediate temperature T2 from conserved energy before Stage 2!
        const double T2 = recover_temp_from_energy(mech, Y2.data(), e_target, T, const_p);
        const double rho2 = const_p ? (P_pa * mech.mean_mw(Y2.data()) / (kRgas * T2)) : rho;
        for (int k = 0; k < ns; ++k) C[static_cast<size_t>(k)] = rho2 * Y2[static_cast<size_t>(k)] / mech.sp[static_cast<size_t>(k)].mw;
        eval_molar_rates_and_jac(mech, C.data(), T2, omega, nullptr, nullptr, &P2, &D2);

        for (int i = 0; i < ns; ++i) {
            sig[static_cast<size_t>(i)] = std::pow(std::max(Y2[static_cast<size_t>(i)], 1e-300), 1.0 / alpha)
                                        * std::pow(std::max(Y[static_cast<size_t>(i)], 1e-300), 1.0 - 1.0 / alpha);
        }
        M.assign(static_cast<size_t>(ns * ns), 0.0);
        for (int i = 0; i < ns; ++i) {
            double dbar = 0.0;
            for (int j = 0; j < ns; ++j) {
                if (i == j) continue;
                dbar += b1 * (D1[static_cast<size_t>(i * ns + j)] / std::max(rho, 1e-30))
                      + b2 * (D2[static_cast<size_t>(i * ns + j)] / std::max(rho2, 1e-30));
                const double pbar = b1 * (P1[static_cast<size_t>(i * ns + j)] / std::max(rho, 1e-30))
                                  + b2 * (P2[static_cast<size_t>(i * ns + j)] / std::max(rho2, 1e-30));
                M[static_cast<size_t>(i * ns + j)] = -h * pbar / sig[static_cast<size_t>(j)];
            }
            M[static_cast<size_t>(i * ns + i)] = 1.0 + h * dbar / sig[static_cast<size_t>(i)];
        }
        if (!lu_factor(M, ns, piv)) break;
        lu_solve_factored(M, piv, ns, Y.data(), Ynew.data());
        double sn = 0.0;
        for (double& v : Ynew) { v = std::max(v, 0.0); sn += v; }
        if (sn > 1e-30) for (double& v : Ynew) v /= sn;
        Y = Ynew;
        T = recover_temp_from_energy(mech, Y.data(), e_target, T2, const_p);
        if (const_p) rho = P_pa * mech.mean_mw(Y.data()) / (kRgas * T);
    }
    return nsub;
}

// Compute EDC or PaSR turbulence-chemistry scaling factor kappa_tci in [0, 1]
inline double eval_tci_kappa(int32_t tci_mode, double k_turb, double eps_turb, double nu_lam, double tau_chem) noexcept {
    if (tci_mode == CHEM_TCI_LAMINAR || k_turb <= 1e-20 || eps_turb <= 1e-20) return 1.0;
    const double tau_k = std::sqrt(std::max(nu_lam, 1e-12) / eps_turb);
    const double tau_mix = (tci_mode == CHEM_TCI_PASR)
        ? std::sqrt(tau_k * (k_turb / eps_turb))
        : (0.4082 * tau_k); // Magnussen EDC C_tau = 0.4082
    if (tci_mode == CHEM_TCI_PASR) {
        return std::clamp(tau_chem / std::max(tau_chem + tau_mix, 1e-30), 0.0, 1.0);
    }
    // Magnussen EDC fine-structure fraction gamma_star = (2.1377 * (nu*eps/k^2)^0.25)^2
    const double re_t = (k_turb * k_turb) / std::max(nu_lam * eps_turb, 1e-30);
    const double gamma_l = std::min(2.1377 * std::pow(std::max(re_t, 1e-12), -0.25), 0.99);
    const double gamma_star = gamma_l * gamma_l;
    const double chi = std::clamp(tau_chem / std::max(tau_chem + tau_mix, 1e-30), 0.0, 1.0);
    return std::clamp((gamma_star * chi) / std::max(1.0 - gamma_star * (1.0 - chi), 1e-12), 0.0, 1.0);
}

// Self-check analytic reactor Jacobian against central finite differences
inline double verify_reactor_jacobian_fd(const Mechanism& mech, const double* Y, double T, double rho, bool const_p) {
    const int ns = mech.ns;
    const int n = ns + 1;
    std::vector<double> z(static_cast<size_t>(n));
    for (int k = 0; k < ns; ++k) z[static_cast<size_t>(k)] = rho * std::max(Y[k], 1e-6) / mech.sp[static_cast<size_t>(k)].mw;
    z[static_cast<size_t>(ns)] = T;

    std::vector<double> f0, J, fp, fm;
    eval_reactor_rhs_and_jac(mech, z.data(), const_p, f0, &J);
    double max_rel = 0.0;
    for (int j = 0; j < n; ++j) {
        const double h = 1e-6 * std::max(std::abs(z[static_cast<size_t>(j)]), 1.0);
        auto zp = z, zm = z;
        zp[static_cast<size_t>(j)] += h;
        zm[static_cast<size_t>(j)] -= h;
        eval_reactor_rhs_and_jac(mech, zp.data(), const_p, fp, nullptr);
        eval_reactor_rhs_and_jac(mech, zm.data(), const_p, fm, nullptr);
        for (int i = 0; i < n; ++i) {
            const double j_fd = (fp[static_cast<size_t>(i)] - fm[static_cast<size_t>(i)]) / (2.0 * h);
            const double j_an = J[static_cast<size_t>(i * n + j)];
            const double denom = std::max({std::abs(j_an), std::abs(j_fd), 1.0});
            max_rel = std::max(max_rel, std::abs(j_an - j_fd) / denom);
        }
    }
    return max_rel;
}

} // namespace cfd_solver::chem
