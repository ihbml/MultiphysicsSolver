#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>

#ifdef __CUDACC__
#define CFD_HD __host__ __device__
#else
#define CFD_HD
#endif

namespace cfd_solver::thermo {

enum class EosKind : int32_t {
    Incompressible = 0,
    IdealGas = 1,
    PengRobinson = 2,
    StiffenedGas = 3,
};

enum class TransportKind : int32_t {
    Constant = 0,
    Sutherland = 1,
    PowerLaw = 2,
};

struct EosParams {
    EosKind eos = EosKind::Incompressible;
    TransportKind transport = TransportKind::Constant;
    double p_ref = 101325.0;
    double r_specific = 287.058;
    double gamma = 1.4;
    double p_inf = 0.0;
    double t_crit = 304.13;
    double p_crit = 7.3773e6;
    double omega_ac = 0.2239;
    double rho_const = 1.0;
    double cp_const = 1005.0;
    double mu_const = 1.8e-5;
    double kappa_const = 0.025;
    double suth_c1 = 1.458e-6;
    double suth_s = 110.4;
    double prandtl = 0.71;
    double t_ref = 300.0;
};

struct ThermoState {
    double rho = 1.0;
    double p_abs = 101325.0;
    double T = 300.0;
    double e = 0.0;
    double h = 0.0;
    double cp = 1005.0;
    double cv = 717.857;
    double psi = 0.0;      // (drho/dp)_T
    double c2 = 1e12;      // speed of sound squared
    double mu = 1.8e-5;
    double kappa = 0.025;
    double Z = 1.0;        // compressibility factor p_abs / (rho R T)
    bool valid = true;
};

struct PrTerms {
    double v, b, den, A, B, I, cv_id, R;
};

CFD_HD inline double sq(double x) noexcept { return x * x; }

CFD_HD inline double positive_quadratic_root(double a, double b, double c) noexcept {
    const double disc = b * b - 4.0 * a * c;
    if (!(disc >= 0.0) || !(a > 0.0)) return -1.0;
    const double root = std::sqrt(disc);
    if (b >= 0.0) {
        return (b + root > 0.0) ? (-2.0 * c / (b + root)) : -1.0;
    }
    return (-b + root) / (2.0 * a);
}

// Closed-form Peng-Robinson terms in specific volume v = 1 / rho
// Direct adaptation from MultiphaseCompressible1PGT62SolMax/native/physics.hpp:45-93.
CFD_HD inline PrTerms compute_pr_terms(const EosParams& s, double rho) noexcept {
    constexpr double rt2 = 1.4142135623730950488;
    const double R = std::max(s.r_specific, 1e-12);
    const double tc = std::max(s.t_crit, 1e-6);
    const double pc = std::max(s.p_crit, 1e-6);
    const double v = 1.0 / std::max(rho, 1e-30);
    const double b = 0.07780 * R * tc / pc;
    const double a = 0.45724 * sq(R * tc) / pc;
    const double k = 0.37464 + 1.54226 * s.omega_ac - 0.26992 * sq(s.omega_ac);
    const double den = v * v + 2.0 * b * v - b * b;
    const double I = (v > b) ? std::log1p(2.0 * rt2 * b / (v + (1.0 - rt2) * b)) / (2.0 * rt2 * b) : 0.0;
    const double cv_id = R / std::max(s.gamma - 1.0, 1e-9);
    return {v, b, den, std::sqrt(a) * (1.0 + k), std::sqrt(a / tc) * k, I, cv_id, R};
}

CFD_HD inline void eval_transport(const EosParams& s, double T, double cp, double& mu_out, double& kappa_out) noexcept {
    const double Ts = std::max(T, 1.0);
    if (s.transport == TransportKind::Sutherland) {
        mu_out = s.suth_c1 * Ts * std::sqrt(Ts) / (Ts + std::max(s.suth_s, 1e-6));
        kappa_out = mu_out * cp / std::max(s.prandtl, 1e-6);
    } else if (s.transport == TransportKind::PowerLaw) {
        const double ratio = Ts / std::max(s.t_ref, 1.0);
        mu_out = s.mu_const * std::pow(ratio, 0.7);
        kappa_out = mu_out * cp / std::max(s.prandtl, 1e-6);
    } else {
        mu_out = s.mu_const;
        kappa_out = s.kappa_const;
    }
}

CFD_HD inline ThermoState pr_at_sqrt_t(const EosParams& s, const PrTerms& t, double w) noexcept {
    ThermoState st{};
    if (!(w > 0.0) || !(t.v > t.b)) {
        st.valid = false;
        return st;
    }
    const double T = w * w;
    const double a = sq(t.A - t.B * w);
    const double aT = t.B * t.B - t.A * t.B / w;
    const double daT_dT = 0.5 * t.A * t.B / (T * w);
    const double p = t.R * T / (t.v - t.b) - a / t.den;
    const double e = t.cv_id * T + t.A * (t.B * w - t.A) * t.I;
    const double pT = t.R / (t.v - t.b) - aT / t.den;
    const double pv = -t.R * T / sq(t.v - t.b) + 2.0 * a * (t.v + t.b) / sq(t.den);
    const double cv = t.cv_id + t.A * t.B * t.I / (2.0 * w) + (0.0 * daT_dT);
    const double c2 = t.v * t.v * (-pv + T * pT * pT / std::max(cv, 1e-12));
    const double cp = cv - T * pT * pT / std::min(pv, -1e-30);
    const double drho_dp = 1.0 / std::max(-pv * t.v * t.v, 1e-30);

    st.rho = 1.0 / t.v;
    st.p_abs = p;
    st.T = T;
    st.e = e;
    st.h = e + p * t.v;
    st.cv = cv;
    st.cp = std::max(cp, cv);
    st.psi = drho_dp;
    st.c2 = std::max(c2, 1.0);
    st.Z = p * t.v / std::max(t.R * T, 1e-30);
    eval_transport(s, T, st.cp, st.mu, st.kappa);
    st.valid = std::isfinite(e) && std::isfinite(c2) && (c2 > 0.0) && (pv < 0.0) && (cv > 0.0) && (p > 0.0);
    return st;
}

// Invert Peng-Robinson EOS for rho given (p_abs, T) via cubic in Z (analytical Cardano / Halley polish <= 4 iters)
CFD_HD inline double pr_density_from_pT(const EosParams& s, double p_abs, double T) noexcept {
    const double R = std::max(s.r_specific, 1e-12);
    const double Tc = std::max(s.t_crit, 1e-6);
    const double Pc = std::max(s.p_crit, 1e-6);
    const double Ts = std::max(T, 1.0);
    const double Ps = std::max(p_abs, 1.0);
    const double Tr = Ts / Tc;
    const double k = 0.37464 + 1.54226 * s.omega_ac - 0.26992 * sq(s.omega_ac);
    const double alpha = sq(1.0 + k * (1.0 - std::sqrt(Tr)));
    const double a = 0.45724 * sq(R * Tc) / Pc * alpha;
    const double b = 0.07780 * R * Tc / Pc;
    const double A = a * Ps / sq(R * Ts);
    const double B = b * Ps / (R * Ts);

    // Cubic: Z^3 - (1 - B) Z^2 + (A - 3 B^2 - 2 B) Z - (A B - B^2 - B^3) = 0
    const double c2 = -(1.0 - B);
    const double c1 = A - 3.0 * B * B - 2.0 * B;
    const double c0 = -(A * B - B * B - B * B * B);

    // Start from vapor-like root Z >= max(1.0, B + 0.05) using Newton + safeguard
    double Z = std::max(1.0, B + 0.1);
    for (int it = 0; it < 16; ++it) {
        const double f = ((Z + c2) * Z + c1) * Z + c0;
        const double df = (3.0 * Z + 2.0 * c2) * Z + c1;
        if (std::abs(df) < 1e-30) break;
        const double dz = f / df;
        Z = std::max(Z - dz, B + 1e-9);
        if (std::abs(dz) < 1e-13 * std::max(1.0, Z)) break;
    }
    return Ps / std::max(Z * R * Ts, 1e-30);
}

// Primary All-Mach MPV evaluation from (p_gauge, T): p_abs = s.p_ref + p_gauge
CFD_HD inline ThermoState eval_from_pT(const EosParams& s, double p_gauge, double T) noexcept {
    ThermoState st{};
    const double p_abs = std::max(s.p_ref + p_gauge, 1.0);
    const double Ts = std::max(T, 1.0);
    st.p_abs = p_abs;
    st.T = Ts;

    if (s.eos == EosKind::Incompressible) {
        st.rho = std::max(s.rho_const, 1e-30);
        st.cp = s.cp_const;
        st.cv = s.cp_const;
        st.e = s.cp_const * Ts;
        st.h = st.e + p_abs / st.rho;
        st.psi = 0.0;
        st.c2 = 1e12;
        st.Z = 1.0;
        eval_transport(s, Ts, st.cp, st.mu, st.kappa);
        return st;
    }
    if (s.eos == EosKind::IdealGas) {
        const double R = std::max(s.r_specific, 1e-12);
        const double gm1 = std::max(s.gamma - 1.0, 1e-9);
        st.cv = R / gm1;
        st.cp = s.gamma * st.cv;
        st.rho = p_abs / (R * Ts);
        st.e = st.cv * Ts;
        st.h = st.cp * Ts;
        st.psi = 1.0 / (R * Ts);
        st.c2 = s.gamma * R * Ts;
        st.Z = 1.0;
        eval_transport(s, Ts, st.cp, st.mu, st.kappa);
        return st;
    }
    if (s.eos == EosKind::StiffenedGas) {
        const double R = std::max(s.r_specific, 1e-12);
        const double gm1 = std::max(s.gamma - 1.0, 1e-9);
        st.cv = R / gm1;
        st.cp = s.gamma * st.cv;
        const double peff = std::max(p_abs + s.p_inf, 1.0);
        st.rho = peff / (gm1 * st.cv * Ts);
        st.e = (p_abs + s.gamma * s.p_inf) / (gm1 * st.rho);
        st.h = st.e + p_abs / st.rho;
        st.psi = 1.0 / (gm1 * st.cv * Ts);
        st.c2 = s.gamma * peff / st.rho;
        st.Z = p_abs / std::max(st.rho * R * Ts, 1e-30);
        eval_transport(s, Ts, st.cp, st.mu, st.kappa);
        return st;
    }
    // Peng-Robinson Real Gas
    const double rho = pr_density_from_pT(s, p_abs, Ts);
    const PrTerms pr = compute_pr_terms(s, rho);
    return pr_at_sqrt_t(s, pr, std::sqrt(Ts));
}

// Conservative compressible evaluation from (rho, p_abs) using closed-form w=sqrt(T) inversion
CFD_HD inline ThermoState eval_from_rho_p(const EosParams& s, double rho, double p_abs) noexcept {
    ThermoState st{};
    const double rhos = std::max(rho, 1e-30);
    if (s.eos == EosKind::PengRobinson) {
        const PrTerms t = compute_pr_terms(s, rhos);
        if (t.v <= t.b) {
            st.valid = false;
            return st;
        }
        const double w = positive_quadratic_root(
            t.R / (t.v - t.b) - sq(t.B) / t.den,
            2.0 * t.A * t.B / t.den,
            -sq(t.A) / t.den - p_abs
        );
        return pr_at_sqrt_t(s, t, w);
    }
    const double R = std::max(s.r_specific, 1e-12);
    const double gm1 = std::max(s.gamma - 1.0, 1e-9);
    const double off = (s.eos == EosKind::StiffenedGas) ? s.p_inf : 0.0;
    st.rho = rhos;
    st.p_abs = p_abs;
    st.cv = R / gm1;
    st.cp = (s.eos == EosKind::Incompressible) ? s.cp_const : s.gamma * st.cv;
    st.e = (p_abs + s.gamma * off) / (gm1 * rhos);
    st.h = st.e + p_abs / rhos;
    st.T = std::max((p_abs + off) / (rhos * R), 1.0);
    st.psi = (s.eos == EosKind::Incompressible) ? 0.0 : 1.0 / (gm1 * st.cv * st.T);
    st.c2 = std::max(s.gamma * (p_abs + off) / rhos, 1e-12);
    st.Z = p_abs / std::max(rhos * R * st.T, 1e-30);
    eval_transport(s, st.T, st.cp, st.mu, st.kappa);
    st.valid = (p_abs + off > 1e-12);
    return st;
}

// Conservative compressible evaluation from (rho, internal energy e) via closed-form w=sqrt(T)
CFD_HD inline ThermoState eval_from_rho_e(const EosParams& s, double rho, double e) noexcept {
    const double rhos = std::max(rho, 1e-30);
    if (s.eos == EosKind::PengRobinson) {
        const PrTerms t = compute_pr_terms(s, rhos);
        const double w = positive_quadratic_root(t.cv_id, t.A * t.B * t.I, -sq(t.A) * t.I - e);
        return pr_at_sqrt_t(s, t, w);
    }
    const double off = (s.eos == EosKind::StiffenedGas) ? s.p_inf : 0.0;
    const double p_abs = (s.gamma - 1.0) * rhos * e - s.gamma * off;
    return eval_from_rho_p(s, rhos, p_abs);
}

} // namespace cfd_solver::thermo
