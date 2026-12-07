#pragma once

#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace cfd_solver::rad {

constexpr double kSigmaSB = 5.670374419e-8;
constexpr double kPi = 3.14159265358979323846;

struct SymMat3 {
    double xx = 1.0, yy = 1.0, zz = 1.0;
    double xy = 0.0, xz = 0.0, yz = 0.0;

    static constexpr SymMat3 isotropic(double k) noexcept {
        return {k, k, k, 0.0, 0.0, 0.0};
    }

    SymMat3 operator+(const SymMat3& o) const noexcept {
        return {xx + o.xx, yy + o.yy, zz + o.zz, xy + o.xy, xz + o.xz, yz + o.yz};
    }

    SymMat3 operator*(double s) const noexcept {
        return {xx * s, yy * s, zz * s, xy * s, xz * s, yz * s};
    }

    Vec3 mul(const Vec3& v) const noexcept {
        return {
            xx * v.x + xy * v.y + xz * v.z,
            xy * v.x + yy * v.y + yz * v.z,
            xz * v.x + yz * v.y + zz * v.z,
        };
    }

    SymMat3 invert() const noexcept {
        const double c00 = yy * zz - yz * yz;
        const double c01 = xz * yz - xy * zz;
        const double c02 = xy * yz - xz * yy;
        const double det = xx * c00 + xy * c01 + xz * c02;
        if (std::abs(det) <= 1e-30) return isotropic(0.0);
        const double idet = 1.0 / det;
        return {
            c00 * idet,
            (xx * zz - xz * xz) * idet,
            (xx * yy - xy * xy) * idet,
            c01 * idet,
            c02 * idet,
            (xy * xz - xx * yz) * idet,
        };
    }
};

inline SymMat3 harmonic_tensor_avg(const SymMat3& kp, const SymMat3& kn, double wp, double wn) noexcept {
    const SymMat3 inv_f = kp.invert() * wp + kn.invert() * wn;
    return inv_f.invert();
}

inline Vec3 normalize_safe(const Vec3& v) noexcept {
    const double n = norm(v);
    return (n > 1e-30) ? (v / n) : Vec3{0.0, 0.0, 1.0};
}

inline bool solve_dense_lu_small(int n, std::vector<double>& a, std::vector<double>& b) {
    if (n <= 0) return true;
    for (int k = 0; k < n; ++k) {
        int piv = k;
        double mx = std::abs(a[static_cast<size_t>(k * n + k)]);
        for (int i = k + 1; i < n; ++i) {
            const double v = std::abs(a[static_cast<size_t>(i * n + k)]);
            if (v > mx) { mx = v; piv = i; }
        }
        if (mx < 1e-30) return false;
        if (piv != k) {
            for (int j = k; j < n; ++j) {
                std::swap(a[static_cast<size_t>(k * n + j)], a[static_cast<size_t>(piv * n + j)]);
            }
            std::swap(b[static_cast<size_t>(k)], b[static_cast<size_t>(piv)]);
        }
        const double inv = 1.0 / a[static_cast<size_t>(k * n + k)];
        for (int i = k + 1; i < n; ++i) {
            const double fac = a[static_cast<size_t>(i * n + k)] * inv;
            if (fac == 0.0) continue;
            for (int j = k + 1; j < n; ++j) {
                a[static_cast<size_t>(i * n + j)] -= fac * a[static_cast<size_t>(k * n + j)];
            }
            b[static_cast<size_t>(i)] -= fac * b[static_cast<size_t>(k)];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = b[static_cast<size_t>(i)];
        for (int j = i + 1; j < n; ++j) {
            s -= a[static_cast<size_t>(i * n + j)] * b[static_cast<size_t>(j)];
        }
        b[static_cast<size_t>(i)] = s / a[static_cast<size_t>(i * n + i)];
    }
    return true;
}

struct DiscreteOrdinate {
    Vec3 dir{};
    double weight = 0.0;
    double mu_min = 0.0, mu_max = 0.0;
    double phi_min = 0.0, phi_max = 0.0;
    double half_cone_cos = 1.0;
    bool is_gl_rect = false;
};

inline void gauss_legendre_nodes_weights(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(static_cast<size_t>(n));
    w.resize(static_cast<size_t>(n));
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 64; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-16) break;
        }
        x[static_cast<size_t>(i)] = -z;
        x[static_cast<size_t>(n - 1 - i)] = z;
        const double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[static_cast<size_t>(i)] = wi;
        w[static_cast<size_t>(n - 1 - i)] = wi;
    }
}

// sn_order: 4 -> Level-Sym S4 (24), 8 -> Truelove S8 (80), 14 -> GL 4x8 (32), 18 -> GL 8x16 (128)
inline std::vector<DiscreteOrdinate> build_sn_quadrature(int32_t sn_order) {
    std::vector<DiscreteOrdinate> dirs;
    auto add_octant_perms = [&](double a, double b, double c, double w_base) {
        std::array<double, 3> p{a, b, c};
        std::sort(p.begin(), p.end());
        std::vector<std::array<double, 3>> uniq;
        do {
            bool dup = false;
            for (const auto& u : uniq) {
                if (std::abs(p[0] - u[0]) + std::abs(p[1] - u[1]) + std::abs(p[2] - u[2]) < 1e-12) {
                    dup = true;
                    break;
                }
            }
            if (!dup) uniq.push_back(p);
        } while (std::next_permutation(p.begin(), p.end()));
        for (const auto& u : uniq) {
            for (int sx : {-1, 1}) for (int sy : {-1, 1}) for (int sz : {-1, 1}) {
                DiscreteOrdinate d;
                d.dir = normalize_safe({sx * u[0], sy * u[1], sz * u[2]});
                d.weight = w_base;
                d.half_cone_cos = 1.0 - w_base / (2.0 * kPi);
                dirs.push_back(d);
            }
        }
    };

    if (sn_order == 14 || sn_order == 18) {
        const int n_mu = (sn_order == 14) ? 4 : 8;
        const int n_phi = (sn_order == 14) ? 8 : 16;
        std::vector<double> mu, w_mu;
        gauss_legendre_nodes_weights(n_mu, mu, w_mu);
        std::vector<double> edges(static_cast<size_t>(n_mu + 1), -1.0);
        for (int i = 0; i < n_mu; ++i) edges[static_cast<size_t>(i + 1)] = edges[static_cast<size_t>(i)] + w_mu[static_cast<size_t>(i)];
        edges[static_cast<size_t>(n_mu)] = 1.0;
        const double dphi = (2.0 * kPi) / n_phi;
        for (int i = 0; i < n_mu; ++i) {
            const double st = std::sqrt(std::max(0.0, 1.0 - mu[static_cast<size_t>(i)] * mu[static_cast<size_t>(i)]));
            for (int j = 0; j < n_phi; ++j) {
                const double p0 = j * dphi, p1 = (j + 1) * dphi, pm = 0.5 * (p0 + p1);
                DiscreteOrdinate d;
                d.dir = normalize_safe({st * std::cos(pm), st * std::sin(pm), mu[static_cast<size_t>(i)]});
                d.weight = w_mu[static_cast<size_t>(i)] * dphi;
                d.mu_min = edges[static_cast<size_t>(i)];
                d.mu_max = edges[static_cast<size_t>(i + 1)];
                d.phi_min = p0; d.phi_max = p1;
                d.half_cone_cos = 1.0 - d.weight / (2.0 * kPi);
                d.is_gl_rect = true;
                dirs.push_back(d);
            }
        }
    } else if (sn_order == 8) {
        constexpr double m1 = 0.142255538748112, m2 = 0.577350269189626, m3 = 0.804008727971698, m4 = 0.979554337412296;
        constexpr double w1 = 0.1712359, w2 = 0.0992284, w3 = 0.4617179;
        const double scale = (0.5 * kPi) / (3.0 * w1 + 6.0 * w2 + w3);
        add_octant_perms(m1, m1, m4, w1 * scale);
        add_octant_perms(m1, m2, m3, w2 * scale);
        add_octant_perms(m2, m2, m2, w3 * scale);
    } else {
        const double mu1 = 0.29587585476806851990;
        const double mu2 = std::sqrt(1.0 - 2.0 * mu1 * mu1);
        add_octant_perms(mu1, mu1, mu2, (4.0 * kPi) / 24.0);
    }

    auto ksum = [&]() {
        double s = 0.0, c = 0.0;
        for (const auto& d : dirs) { const double y = d.weight - c; const double t = s + y; c = (t - s) - y; s = t; }
        return s;
    };
    const double corr = (4.0 * kPi) / std::max(ksum(), 1e-30);
    for (auto& d : dirs) {
        d.weight *= corr;
        d.half_cone_cos = 1.0 - d.weight / (2.0 * kPi);
    }
    if (!dirs.empty()) {
        dirs.back().weight += (4.0 * kPi) - ksum();
        dirs.back().half_cone_cos = 1.0 - dirs.back().weight / (2.0 * kPi);
    }
    return dirs;
}

struct WsggmBandState {
    static constexpr int kMaxBands = 5;
    int n_active = 4;
    std::array<double, kMaxBands> a_k{};
    std::array<double, kMaxBands> w_k{};
};

// mode: 1=Smith1982_MR2, 2=Smith1982_MR1, 3=Bordbar4Gray
inline WsggmBandState eval_wsggm(int32_t mode, double T_k, double p_pa, double x_h2o, double x_co2) noexcept {
    WsggmBandState st{};
    const double T = std::clamp(T_k, 300.0, 3000.0);
    const double p_atm = std::max(0.0, p_pa / 101325.0);
    const double x_sum = std::max(0.0, x_h2o + x_co2);
    const double p_rad = p_atm * x_sum;

    if (mode == 1 || mode == 2) {
        static constexpr double kp2[3] = {0.4201, 6.516, 131.9};
        static constexpr double b2[3][4] = {
            { 6.508e-1, -5.551e-4,  3.029e-7, -5.353e-11},
            {-0.2504e-1, 6.112e-4, -3.882e-7,  6.528e-11},
            { 2.718e-1, -3.118e-4,  1.221e-7, -1.612e-11}
        };
        static constexpr double kp1[3] = {0.4303, 7.055, 178.1};
        static constexpr double b1[3][4] = {
            { 5.150e-1, -2.303e-4,  0.9779e-7, -1.494e-11},
            { 0.7749e-1, 3.399e-4, -2.297e-7,   3.770e-11},
            { 1.907e-1, -1.824e-4,  0.5608e-7, -0.5122e-11}
        };
        const auto& kp = (mode == 1) ? kp2 : kp1;
        const auto& b = (mode == 1) ? b2 : b1;
        st.n_active = 4;
        double sum_w = 0.0;
        for (int k = 1; k <= 3; ++k) {
            const int j = k - 1;
            st.a_k[k] = kp[j] * p_rad;
            st.w_k[k] = std::max(0.0, b[j][0] + b[j][1] * T + b[j][2] * T * T + b[j][3] * T * T * T);
            sum_w += st.w_k[k];
        }
        if (sum_w > 1.0) {
            for (int k = 1; k <= 3; ++k) st.w_k[k] /= sum_w;
            st.w_k[0] = 0.0;
        } else {
            st.w_k[0] = 1.0 - sum_w;
        }
        return st;
    }

    // Bordbar 4-gray + 1 clear window
    st.n_active = 5;
    const double yh = (x_sum > 1e-15) ? std::clamp(x_h2o / x_sum, 0.0, 1.0) : 0.5;
    const double yc = 1.0 - yh;
    const double tr = T / 1200.0, tr2 = tr * tr, tr3 = tr2 * tr, tr4 = tr2 * tr2;
    const double kappa[4] = {
        0.055 + 0.068 * yh + 0.019 * yh * yc,
        0.880 + 0.420 * yh - 0.120 * yh * yc,
        9.600 + 4.800 * yh + 1.150 * yh * yc,
        126.0 + 49.00 * yh - 14.00 * yh * yc
    };
    const double c0[4] = {0.1650 + 0.0450 * yh, 0.2280 + 0.0320 * yh, 0.1620 + 0.0250 * yh, 0.0880 + 0.0180 * yh};
    const double c1[4] = {0.1450 - 0.0200 * yh, 0.0950 + 0.0150 * yh, -0.0280 + 0.0100 * yh, -0.0520 - 0.0080 * yh};
    const double c2[4] = {-0.0820 + 0.0100 * yh, -0.0980 - 0.0050 * yh, -0.0220 + 0.0040 * yh, 0.0160 + 0.0030 * yh};
    constexpr double c3[4] = {0.0190, 0.0260, 0.0085, -0.0022};
    constexpr double c4[4] = {-0.0018, -0.0024, -0.0008, 0.0001};
    double sum_w = 0.0;
    for (int k = 1; k <= 4; ++k) {
        const int j = k - 1;
        st.a_k[k] = kappa[j] * p_rad;
        st.w_k[k] = std::max(0.0, c0[j] + c1[j] * tr + c2[j] * tr2 + c3[j] * tr3 + c4[j] * tr4);
        sum_w += st.w_k[k];
    }
    if (sum_w > 1.0) {
        for (int k = 1; k <= 4; ++k) st.w_k[k] /= sum_w;
        st.w_k[0] = 0.0;
    } else {
        st.w_k[0] = 1.0 - sum_w;
    }
    return st;
}

} // namespace cfd_solver::rad
