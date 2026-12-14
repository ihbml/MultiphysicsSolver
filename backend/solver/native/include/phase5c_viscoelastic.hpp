#pragma once

#include "phase5c_math_types.hpp"

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd_solver::phase5c {

enum class ViscosityModel : int { Newtonian = 0, CarreauYasuda = 1, HerschelBulkley = 2 };

struct ViscosityLaw {
    ViscosityModel model = ViscosityModel::Newtonian;
    double mu0 = 1.0, muInf = 0.01, time = 1.0, yasuda = 2.0, index = 0.6;
    double consistency = 1.0, yield = 1.0, papanastasiou = 100.0, shearFloor = 1e-10;

    P5C_HD P5C_INLINE double eval(double shear) const {
        const double g = ::fabs(shear);
        if (model == ViscosityModel::CarreauYasuda) {
            return muInf + (mu0 - muInf) * ::pow(1.0 + ::pow(time * g, yasuda), (index - 1.0) / yasuda);
        }
        if (model == ViscosityModel::HerschelBulkley) {
            const double y = (g > 0.0) ? (-::expm1(-papanastasiou * g) / g) : papanastasiou;
            return consistency * ::pow(g * g + shearFloor * shearFloor, 0.5 * (index - 1.0)) + yield * y;
        }
        return mu0;
    }
};

enum class ElasticModel : int { OldroydB = 0, Giesekus = 1, LinearPTT = 2, ExponentialPTT = 3 };

struct PolymerLaw {
    ElasticModel model = ElasticModel::OldroydB;
    double lambda = 1.0;
    double eta = 1.0;
    double mobility = 0.2;
    double extensibility = 0.05;
};

struct LogCell {
    Mat psi{};
    Mat G{};
};

struct LogState {
    Mat psi{};
    Mat B{};
    Mat tau{};
    double energy = 0.0;
    double dissipation = 0.0;
    double minimum = 0.0;
    double entropy_excess = 0.0;
    bool ok = false;
};

// Divided difference of log: z / (exp(z) - 1), smooth at repeated eigenvalues
P5C_HD P5C_INLINE double bernoulli_factor(double z) {
    if (::fabs(z) < 1e-4) return 1.0 - 0.5 * z + z * z * (1.0 / 12.0 - z * z / 720.0);
    return z / ::expm1(z);
}

P5C_HD P5C_INLINE double elastic_potential(double z) {
    if (::fabs(z) < 1e-4) return z * z * (0.5 + z * (1.0 / 6.0 + z * (1.0 / 24.0 + z / 120.0)));
    return ::expm1(z) - z;
}

P5C_HD P5C_INLINE LogState constitutive_log(
    const PolymerLaw& p, const Mat& psi, const Mat& G, Mat& rate
) {
    LogState r{};
    rate = Mat{};
    if (!(p.lambda > 0.0 && p.eta >= 0.0 && p.mobility >= 0.0 && p.mobility <= 1.0)) return r;
    r.psi = sym(psi);
    const Eigen<3> eig = symmetricEigen(r.psi.a);
    if (!eig.ok || eig.d[2] > 100.0 || eig.d[0] < -100.0 || eig.d[2] - eig.d[0] > 31.0) return r;

    const Mat Q = basis(eig);
    const Mat L = trans(Q) * G * Q;
    double b[3], h[3], tr = 0.0;
    const double scale = p.eta / p.lambda;
    for (int i = 0; i < 3; ++i) {
        const double z = eig.d[i];
        b[i] = ::exp(z);
        h[i] = ::expm1(z);
        tr += h[i];
        const Mat proj = outer(Q.col(i), Q.col(i));
        r.B += proj * b[i];
        r.tau += proj * (scale * h[i]);
        r.energy += 0.5 * scale * elastic_potential(z);
    }
    double f = 1.0;
    if (p.model == ElasticModel::LinearPTT) f = 1.0 + p.extensibility * tr;
    if (p.model == ElasticModel::ExponentialPTT) f = ::exp(p.extensibility * tr);
    if (!(f > 0.0 && good(f))) return r;

    Mat local{};
    for (int i = 0; i < 3; ++i) {
        const double factor = f + ((p.model == ElasticModel::Giesekus) ? (p.mobility * h[i]) : 0.0);
        if (factor < 0.0) return r;
        local(i, i) = 2.0 * L(i, i) - factor * h[i] / (b[i] * p.lambda);
        r.dissipation += 0.5 * scale * factor * h[i] * h[i] / (b[i] * p.lambda);
        for (int j = i + 1; j < 3; ++j) {
            const double gap = eig.d[i] - eig.d[j];
            local(i, j) = local(j, i) = bernoulli_factor(gap) * L(i, j) + bernoulli_factor(-gap) * L(j, i);
        }
    }
    rate = sym(Q * local * trans(Q));
    const Eigen<3> chk = symmetricEigen(r.B.a);
    r.minimum = chk.d[0];
    r.ok = chk.ok && r.minimum > 0.0 && good(rate) && good(r.tau) && good(r.energy) && good(r.dissipation);
    return r;
}

P5C_HD P5C_INLINE LogState eval_log_state(const PolymerLaw& p, const Mat& psi) {
    Mat rate{};
    return constitutive_log(p, psi, Mat{}, rate);
}

// Implicit convexity-preserving log-conformation advance (guarantees E1 + dt*D1 <= E0 + dt*tau1:G)
P5C_HD P5C_INLINE LogState advance_log_implicit(const PolymerLaw& p, const LogCell& x, double dt) {
    const LogState old = eval_log_state(p, x.psi);
    if (!old.ok || !(dt >= 0.0)) return LogState{};
    Mat guess = old.psi;
    for (int k = 0; k < 96; ++k) {
        Mat rate{};
        LogState next = constitutive_log(p, guess, x.G, rate);
        if (!next.ok) return LogState{};
        const Mat y = old.psi + rate * dt;
        if (norm(y - guess) <= 12.0 * kEps64 * (1.0 + norm(guess))) {
            const double work = dt * inner(next.tau, x.G);
            const double excess = (next.energy + dt * next.dissipation) - (old.energy + work);
            const double tol = 512.0 * kEps64 * (1.0 + old.energy + next.energy + ::fabs(work) + dt * next.dissipation);
            next.entropy_excess = larger(0.0, excess);
            next.ok = (excess <= tol);
            return next;
        }
        guess = y;
    }
    return LogState{};
}

// Steady 1D pressure-driven viscoelastic channel benchmark
struct ViscoChannelResult {
    std::vector<double> u;
    std::vector<double> n1;
    double min_b = 1.0;
};

inline std::array<double, 4> solve_4x4(std::array<std::array<double, 4>, 4> A, std::array<double, 4> b) {
    for (int i = 0; i < 4; ++i) {
        int k = i;
        for (int j = i + 1; j < 4; ++j) if (std::fabs(A[j][i]) > std::fabs(A[k][i])) k = j;
        std::swap(A[k], A[i]);
        std::swap(b[k], b[i]);
        if (std::fabs(A[i][i]) <= 1e-15) throw std::runtime_error("Singular viscoelastic channel block.");
        for (int j = i + 1; j < 4; ++j) {
            const double v = A[j][i] / A[i][i];
            for (int c = i; c < 4; ++c) A[j][c] -= v * A[i][c];
            b[j] -= v * b[i];
        }
    }
    for (int i = 3; i >= 0; --i) {
        for (int j = i + 1; j < 4; ++j) b[i] -= A[i][j] * b[j];
        b[i] /= A[i][i];
    }
    return b;
}

inline ViscoChannelResult solve_visco_channel_1d(const PolymerLaw& p, double solvent, double grad_p, int n) {
    ViscoChannelResult res;
    res.u.assign(n + 1, 0.0);
    res.n1.assign(n, 0.0);
    std::vector<double> shear(n, 0.0);
    std::array<double, 4> x{0.0, 0.0, 0.0, 0.0};
    auto mag = [](const std::array<double, 4>& r) {
        return std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2] + r[3] * r[3]);
    };

    for (int i = 0; i < n; ++i) {
        const double target = grad_p * (i + 0.5) / static_cast<double>(n);
        auto residual = [&](const std::array<double, 4>& a, LogState* st = nullptr) {
            Mat psi{}, G{}, R{};
            psi(0, 0) = a[0]; psi(0, 1) = psi(1, 0) = a[1]; psi(1, 1) = a[2];
            G(0, 1) = a[3] / p.lambda;
            const auto s = constitutive_log(p, psi, G, R);
            if (!s.ok) throw std::runtime_error("Inadmissible viscoelastic channel iterate.");
            if (st) *st = s;
            return std::array<double, 4>{
                p.lambda * R(0, 0), p.lambda * R(0, 1), p.lambda * R(1, 1),
                solvent * a[3] + p.lambda * (s.tau(0, 1) - target)
            };
        };
        for (int it = 0; it < 45; ++it) {
            const auto f = residual(x);
            const double err = mag(f);
            if (err < 2e-11) break;
            std::array<std::array<double, 4>, 4> J{};
            for (int j = 0; j < 4; ++j) {
                const double h = 2e-6 * (1.0 + std::fabs(x[j]));
                auto a = x, b = x;
                a[j] += h; b[j] -= h;
                const auto r = residual(a), l = residual(b);
                for (int k = 0; k < 4; ++k) J[k][j] = (r[k] - l[k]) / (2.0 * h);
            }
            const auto corr = solve_4x4(J, f);
            double step = 1.0;
            while (step > 1e-8) {
                auto y = x;
                for (int j = 0; j < 4; ++j) y[j] -= step * corr[j];
                try {
                    if (mag(residual(y)) < err) { x = y; break; }
                } catch (...) {}
                step *= 0.5;
            }
        }
        LogState s;
        (void)residual(x, &s);
        shear[i] = x[3] / p.lambda;
        res.n1[i] = s.tau(0, 0) - s.tau(1, 1);
        res.min_b = smaller(res.min_b, s.minimum);
    }
    for (int i = n - 1; i >= 0; --i) res.u[i] = res.u[i + 1] + shear[i] / static_cast<double>(n);
    return res;
}

}  // namespace cfd_solver::phase5c
