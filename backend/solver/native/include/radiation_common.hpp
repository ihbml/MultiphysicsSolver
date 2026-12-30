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

// Compute region-isolated WLS temperature gradient with per-face CHT interface temperatures
// and Barth-Jespersen / Venkatakrishnan slope limiting on skewed/high-non-orthogonality cells.
inline std::vector<Vec3> compute_region_grad_t_limited(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    int32_t active_region,
    const std::vector<SymMat3>& k_mat,
    const std::vector<double>& temp,
    double r_contact
) {
    const int64_t nc = mesh.n_cells;
    std::vector<Vec3> grad(static_cast<size_t>(nc));
    std::atomic<bool> failed{false};

    // Pass 1: orthogonal interface conductance & face temperature estimates per cell
    #pragma omp parallel for schedule(static) if (nc > 2048)
    for (int64_t i = 0; i < nc; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != active_region) continue;
            const Vec3 xi = mesh.cell(i);
            const double ti = temp[si];
            std::array<ops::WlsStencilEntry, 32> ent_stack{};
            std::array<Vec3, 32> wt_stack{};
            std::array<double, 32> bound_vals{};
            std::vector<ops::WlsStencilEntry> ent_heap;
            std::vector<Vec3> wt_heap;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            const size_t deg = static_cast<size_t>((std::max)(int64_t{0}, r1 - r0));
            ops::WlsStencilEntry* entries = ent_stack.data();
            Vec3* weights = wt_stack.data();
            if (deg > ent_stack.size()) {
                ent_heap.resize(deg);
                wt_heap.resize(deg);
                entries = ent_heap.data();
                weights = wt_heap.data();
            }

            size_t cnt = 0, n_bval = 0;
            double t_min = ti, t_max = ti;
            bool high_nonorth = false;

            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const int64_t p = mesh.faces.owner[sf], n = mesh.faces.neighbor[sf];
                const int64_t other = (p == i) ? n : p;
                const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                const Vec3 xf = mesh.fcenter(f);
                const Vec3 rf = xf - xi;
                const Vec3 sf_out = mesh.farea(f) * sgn;
                const double smag = (std::max)(mesh.faces.area_mag[sf], 1e-30);

                ops::WlsStencilEntry ent{};
                ent.rf = rf;
                ent.sf_out = sf_out;
                ent.beta_other = 1.0;
                ent.face_id = f;

                if (other >= 0) {
                    const size_t so = static_cast<size_t>(other);
                    const Vec3 d_io = mesh.cell(other) - xi;
                    const double dmag = (std::max)(norm(d_io), 1e-30);
                    const double cos_g = dot(sf_out, d_io) / (smag * dmag);
                    if (cos_g < 0.70710678) high_nonorth = true; // > 45 deg

                    if (region[so] == active_region) {
                        ent.delta = d_io;
                        ent.dv = temp[so] - ti;
                        ent.beta_other = (p == i) ? mesh.faces.beta[sf] : (1.0 - mesh.faces.beta[sf]);
                        ent.has_dv = 1;
                        t_min = (std::min)(t_min, temp[so]);
                        t_max = (std::max)(t_max, temp[so]);
                    } else {
                        // Exact orthogonal 2-region interface face temperature estimate T_{f,i}
                        const Vec3 d_of = xf - mesh.cell(other);
                        const double di2 = (std::max)(norm2(rf), 1e-30);
                        const double do2 = (std::max)(norm2(d_of), 1e-30);
                        const Vec3 s_i = k_mat[si].mul(sf_out);
                        const Vec3 s_o = k_mat[so].mul(-sf_out);
                        const double G_i = (std::max)(dot(s_i, rf) / di2, 0.05 * (norm(s_i) / std::sqrt(di2)));
                        const double G_o = (std::max)(dot(s_o, d_of) / do2, 0.05 * (norm(s_o) / std::sqrt(do2)));
                        const double U_io = 1.0 / (1.0 / (std::max)(G_i, 1e-30) + r_contact / smag + 1.0 / (std::max)(G_o, 1e-30));
                        const double t_fi = ti - (U_io / (std::max)(G_i, 1e-30)) * (ti - temp[so]);
                        ent.delta = rf;
                        ent.dv = t_fi - ti;
                        ent.has_dv = 1;
                        t_min = (std::min)(t_min, t_fi);
                        t_max = (std::max)(t_max, t_fi);
                        const double cos_f = dot(sf_out, rf) / (smag * std::sqrt(di2));
                        if (cos_f < 0.70710678) high_nonorth = true;
                        if (n_bval < bound_vals.size()) bound_vals[n_bval++] = t_fi;
                    }
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi < 0) continue;
                    const auto& pbc = pm.patches[static_cast<size_t>(pi)];
                    if (pbc.bc_type == BC_EMPTY) continue;
                    const double rmag = (std::max)(norm(rf), 1e-30);
                    if (dot(sf_out, rf) / (smag * rmag) < 0.70710678) high_nonorth = true;
                    if (pbc.bc_type == BC_SYMMETRY || pbc.t_bc_type == TBC_ZERO_GRADIENT || pbc.t_bc_type == TBC_FIXED_FLUX) {
                        const double s2 = (std::max)(norm2(sf_out), 1e-30);
                        ent.delta = sf_out * (2.0 * dot(rf, sf_out) / s2);
                        ent.dv = 0.0;
                        ent.has_dv = 0;
                    } else if (pbc.t_bc_type == TBC_FIXED_VALUE) {
                        ent.delta = rf;
                        ent.dv = pbc.t_val - ti;
                        ent.has_dv = 1;
                        t_min = (std::min)(t_min, pbc.t_val);
                        t_max = (std::max)(t_max, pbc.t_val);
                        if (n_bval < bound_vals.size()) bound_vals[n_bval++] = pbc.t_val;
                    } else if (pbc.t_bc_type == TBC_ROBIN_CHT) {
                        const double di2 = (std::max)(norm2(rf), 1e-30);
                        const Vec3 s_i = k_mat[si].mul(sf_out);
                        const double Dw = (std::max)(dot(s_i, rf) / di2, 0.05 * (norm(s_i) / std::sqrt(di2)));
                        const double ha = (std::max)(pbc.q_val, 0.0) * smag;
                        const double t_fw = (Dw * ti + ha * pbc.t_val) / (std::max)(Dw + ha, 1e-30);
                        ent.delta = rf;
                        ent.dv = t_fw - ti;
                        ent.has_dv = 1;
                        t_min = (std::min)(t_min, t_fw);
                        t_max = (std::max)(t_max, t_fw);
                        if (n_bval < bound_vals.size()) bound_vals[n_bval++] = t_fw;
                    } else {
                        continue;
                    }
                }
                if (norm2(ent.delta) <= 1e-30) continue;
                entries[cnt++] = ent;
            }

            ops::compute_cell_wls_weights_safe(entries, cnt, mesh.volume[si], weights);
            Vec3 g{};
            for (size_t k = 0; k < cnt; ++k) {
                if (!entries[k].has_dv) continue;
                g += weights[k] * entries[k].dv;
            }

            // Barth-Jespersen / Venkatakrishnan slope limiter (strict monotonicity for non-orth > 45 deg)
            const double span = t_max - t_min;
            const double field_scale = (std::max)({std::abs(ti), span, 1e-12});
            const double h_i = std::cbrt((std::max)(mesh.volume[si], 1e-30));
            const double eps_abs = high_nonorth ? 0.0 : (5.0 * std::pow(h_i, 1.5));
            const double eps2_abs = eps_abs * eps_abs;
            double psi = 1.0;
            for (size_t k = 0; k < cnt; ++k) {
                if (!entries[k].has_dv) continue;
                const double df = dot(g, entries[k].rf);
                if (std::abs(df) <= 1e-15 * field_scale) continue;
                const double dm = (df > 0.0) ? (t_max - ti) : (t_min - ti);
                if (dm * df <= 0.0) { psi = 0.0; break; }
                const double y = dm / df;
                const double pk = high_nonorth
                    ? (std::min)(1.0, y)
                    : ops::venkatakrishnan_phi(y, eps2_abs / (df * df));
                psi = (std::min)(psi, pk);
            }
            (void)n_bval;
            grad[si] = g * std::clamp(psi, 0.0, 1.0);
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("compute_region_grad_t_limited failed in OpenMP region");
    return grad;
}

// Cap tangential non-orthogonal vector |T_f| <= cap_ratio * |E_f| ("limited corrected 0.5" geometric cap).
inline Vec3 cap_nonorth_vector(const Vec3& tf_star, double ef_mag, double cap_ratio = 0.5) noexcept {
    const double tf_mag = norm(tf_star);
    const double lim = cap_ratio * ef_mag;
    if (tf_mag > lim && tf_mag > 1e-30) return tf_star * (lim / tf_mag);
    return tf_star;
}

inline void eval_same_reg_face_terms(
    const FvmMeshLayout& mesh,
    const std::vector<SymMat3>& k_mat,
    const std::vector<double>& mdot,
    const std::vector<double>& cp_cell,
    const std::vector<double>& temp,
    int64_t f,
    bool use_grad,
    const std::vector<Vec3>& gT,
    double& D_star,
    double& deferred,
    double& mf_p,
    double& mf_n
) noexcept {
    const size_t sf = static_cast<size_t>(f);
    const int64_t P = mesh.faces.owner[sf], N = mesh.faces.neighbor[sf];
    const Vec3 dPN = mesh.cell(N) - mesh.cell(P), Sf = mesh.farea(f);
    const double d2 = (std::max)(norm2(dPN), 1e-30);
    const double d_mag = std::sqrt(d2);
    const double wN = mesh.faces.beta[sf], wP = 1.0 - wN;
    const SymMat3 Kf = harmonic_tensor_avg(k_mat[static_cast<size_t>(P)], k_mat[static_cast<size_t>(N)], wN, wP);
    const Vec3 Sf_star = Kf.mul(Sf);
    D_star = (std::max)(dot(Sf_star, dPN) / d2, 0.05 * (norm(Sf_star) / d_mag));
    if (use_grad) {
        const double cos_g = dot(Sf, dPN) / ((std::max)(mesh.faces.area_mag[sf], 1e-30) * d_mag);
        const Vec3 Tf_raw = Sf_star - D_star * dPN;
        const Vec3 Tf_cap = cap_nonorth_vector(Tf_raw, D_star * d_mag, 0.5);
        // Smooth skew damping above 45 deg geometric non-orthogonality + limitedSnGrad flux cap (psi = 0.5).
        const double skew_w = (cos_g >= 0.70710678) ? 1.0 : std::clamp(cos_g / 0.70710678, 0.0, 1.0);
        const double raw_def = -dot(gT[static_cast<size_t>(P)] * wP + gT[static_cast<size_t>(N)] * wN, Tf_cap) * skew_w;
        const double ortho_mag = D_star * std::abs(temp[static_cast<size_t>(N)] - temp[static_cast<size_t>(P)]);
        const double lim = (cos_g >= 0.70710678) ? ortho_mag : (0.5 * ortho_mag);
        deferred = std::clamp(raw_def, -lim, lim);
    } else {
        deferred = 0.0;
    }
    const double mf = mdot[sf];
    const double cpf = wP * cp_cell[static_cast<size_t>(P)] + wN * cp_cell[static_cast<size_t>(N)];
    mf_p = (std::max)(0.0, mf) * cpf;
    mf_n = (std::min)(0.0, mf) * cpf;
}

inline void eval_interface_face_terms(
    const FvmMeshLayout& mesh,
    const std::vector<SymMat3>& k_mat,
    const std::vector<double>& temp,
    double r_contact,
    int64_t f,
    bool use_grad,
    const std::vector<Vec3>& gT,
    double& U_PN,
    double& corr_PN
) noexcept {
    const size_t sf = static_cast<size_t>(f);
    const int64_t P = mesh.faces.owner[sf], N = mesh.faces.neighbor[sf];
    const Vec3 xf = mesh.fcenter(f), Sf = mesh.farea(f);
    const double Af = (std::max)(mesh.faces.area_mag[sf], 1e-30);
    const Vec3 dPf = xf - mesh.cell(P), dNf = xf - mesh.cell(N);
    const double dp2 = (std::max)(norm2(dPf), 1e-30), dn2 = (std::max)(norm2(dNf), 1e-30);
    const double dp_mag = std::sqrt(dp2), dn_mag = std::sqrt(dn2);
    const Vec3 sP = k_mat[static_cast<size_t>(P)].mul(Sf), sN = k_mat[static_cast<size_t>(N)].mul(-Sf);
    const double G_P = (std::max)(dot(sP, dPf) / dp2, 0.05 * (norm(sP) / dp_mag));
    const double G_N = (std::max)(dot(sN, dNf) / dn2, 0.05 * (norm(sN) / dn_mag));
    U_PN = 1.0 / (1.0 / (std::max)(G_P, 1e-30) + r_contact / Af + 1.0 / (std::max)(G_N, 1e-30));
    if (use_grad) {
        const Vec3 ts_P = cap_nonorth_vector(sP - G_P * dPf, G_P * dp_mag, 0.5);
        const Vec3 ts_N = cap_nonorth_vector(sN - G_N * dNf, G_N * dn_mag, 0.5);
        const double cos_p = dot(Sf, dPf) / (Af * dp_mag);
        const double cos_n = dot(-Sf, dNf) / (Af * dn_mag);
        const double w_p = (cos_p >= 0.70710678) ? 1.0 : std::clamp(cos_p / 0.70710678, 0.0, 1.0);
        const double w_n = (cos_n >= 0.70710678) ? 1.0 : std::clamp(cos_n / 0.70710678, 0.0, 1.0);
        const double cP = (dot(gT[static_cast<size_t>(P)], ts_P) / (std::max)(G_P, 1e-30)) * w_p;
        const double cN = (dot(gT[static_cast<size_t>(N)], ts_N) / (std::max)(G_N, 1e-30)) * w_n;
        // Exact series resistance sign: q = U_PN * ((T_P - T_N) - (cP - cN)).
        const double raw_corr = cP - cN;
        const double max_corr = 0.5 * std::abs(temp[static_cast<size_t>(P)] - temp[static_cast<size_t>(N)]);
        corr_PN = std::clamp(raw_corr, -max_corr, max_corr);
    } else {
        corr_PN = 0.0;
    }
}

inline void eval_outer_bdy_terms(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<SymMat3>& k_mat,
    const std::vector<double>& mdot,
    const std::vector<double>& cp_cell,
    const std::vector<double>& temp,
    double t_ref,
    int64_t f,
    bool use_grad,
    const std::vector<Vec3>& gT,
    double& d_add,
    double& r_add
) noexcept {
    const size_t sf = static_cast<size_t>(f);
    const int32_t pi = mesh.faces.patch_idx[sf];
    d_add = 0.0; r_add = 0.0;
    if (pi < 0) return;
    const auto& pbc = pm.patches[static_cast<size_t>(pi)];
    const int64_t P = mesh.faces.owner[sf];
    if (pbc.bc_type != BC_EMPTY && pbc.bc_type != BC_SYMMETRY) {
        const double mf = mdot[sf];
        const double cp_p = cp_cell[static_cast<size_t>(P)];
        if (mf < 0.0) {
            const double t_in = (pbc.t_bc_type == TBC_FIXED_VALUE) ? pbc.t_val : ((t_ref > 1.0) ? t_ref : 300.0);
            d_add += (-mf) * cp_p;
            r_add += (-mf) * cp_p * t_in;
        }
    }
    if (pbc.bc_type == BC_EMPTY || pbc.bc_type == BC_SYMMETRY || pbc.t_bc_type == TBC_ZERO_GRADIENT) return;
    const double Af = (std::max)(mesh.faces.area_mag[sf], 1e-30);
    if (pbc.t_bc_type == TBC_FIXED_FLUX) { r_add += pbc.q_val * Af; return; }
    const Vec3 dPf = mesh.fcenter(f) - mesh.cell(P), Sf = mesh.farea(f);
    const double d2 = (std::max)(norm2(dPf), 1e-30);
    const double d_mag = std::sqrt(d2);
    const Vec3 Sf_star = k_mat[static_cast<size_t>(P)].mul(Sf);
    const double Dw = (std::max)(dot(Sf_star, dPf) / d2, 0.05 * (norm(Sf_star) / d_mag));
    double Cnon = 0.0;
    if (use_grad) {
        const double cos_g = dot(Sf, dPf) / (Af * d_mag);
        const Vec3 Tf_cap = cap_nonorth_vector(Sf_star - Dw * dPf, Dw * d_mag, 0.5);
        const double skew_w = (cos_g >= 0.70710678) ? 1.0 : std::clamp(cos_g / 0.70710678, 0.0, 1.0);
        const double raw = -dot(gT[static_cast<size_t>(P)], Tf_cap) * skew_w;
        const double lim = 0.5 * Dw * std::abs(pbc.t_val - temp[static_cast<size_t>(P)]);
        Cnon = std::clamp(raw, -lim, lim);
    }
    if (pbc.t_bc_type == TBC_FIXED_VALUE) {
        d_add += Dw;
        r_add += Dw * pbc.t_val - Cnon;
    } else if (pbc.t_bc_type == TBC_ROBIN_CHT) {
        const double ha = (std::max)(pbc.q_val, 0.0) * Af;
        const double geff = (Dw * ha) / (std::max)(Dw + ha, 1e-30);
        d_add += geff;
        r_add += geff * pbc.t_val - (geff / (std::max)(Dw, 1e-30)) * Cnon;
    }
}

} // namespace cfd_solver::rad
