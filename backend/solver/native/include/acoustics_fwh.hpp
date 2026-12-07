#pragma once

#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver::acoustics {

struct FwhPatchSample {
    Vec3 position{};
    Vec3 normal{1.0, 0.0, 0.0};
    Vec3 normal_dot{};
    Vec3 surface_velocity{};
    Vec3 surface_acceleration{};
    Vec3 fluid_velocity{};
    Vec3 fluid_acceleration{};
    double area = 1.0;
    double area_dot = 0.0;
    double rho = 1.225;
    double rho_dot = 0.0;
    double pressure = 0.0;
    double pressure_dot = 0.0;
    bool permeable = false;
};

struct FwhPressurePair {
    double thickness = 0.0;
    double loading = 0.0;
};

// Exact permeable + moving/deforming Farassat Formulation 1A
inline FwhPressurePair eval_farassat1a_patch(
    const FwhPatchSample& f,
    const Vec3& mic,
    double c0,
    double rho0
) {
    constexpr double kPi = 3.14159265358979323846;
    const Vec3 rvec = mic - f.position;
    const double r = norm(rvec);
    if (r <= 1e-10 || c0 <= 0.0 || f.area <= 0.0) return {0.0, 0.0};

    const Vec3 rh = rvec / r;
    const Vec3 m_vec = f.surface_velocity / c0;
    const Vec3 m_dot = f.surface_acceleration / c0;
    const double m2 = dot(m_vec, m_vec);
    const double mr = dot(m_vec, rh);
    const double dopp = 1.0 - mr;
    if (m2 >= 1.0 || dopp <= 1e-6) return {0.0, 0.0};

    const double vn = dot(f.surface_velocity, f.normal);
    const double vndot = dot(f.surface_acceleration, f.normal) + dot(f.surface_velocity, f.normal_dot);
    const double rel = dot(f.fluid_velocity - f.surface_velocity, f.normal);
    const double reldot = dot(f.fluid_acceleration - f.surface_acceleration, f.normal)
                        + dot(f.fluid_velocity - f.surface_velocity, f.normal_dot);

    double q_mass = rho0 * vn;
    double q_dot = rho0 * vndot;
    Vec3 load = f.normal * f.pressure;
    Vec3 load_dot = f.normal * f.pressure_dot + f.normal_dot * f.pressure;

    if (f.permeable) {
        q_mass += f.rho * rel;
        q_dot += f.rho_dot * rel + f.rho * reldot;
        load += f.fluid_velocity * (f.rho * rel);
        load_dot += f.fluid_velocity * (f.rho_dot * rel + f.rho * reldot)
                  + f.fluid_acceleration * (f.rho * rel);
    }

    q_dot += q_mass * (f.area_dot / f.area);
    load_dot += load * (f.area_dot / f.area);

    const double lr = dot(load, rh);
    const double lm = dot(load, m_vec);
    const double motion = r * dot(m_dot, rh) + c0 * (mr - m2);
    const double d2 = dopp * dopp;
    const double d3 = d2 * dopp;

    const double p_t = q_dot / (r * d2) + q_mass * motion / (r * r * d3);
    const double p_l = dot(load_dot, rh) / (c0 * r * d2)
                     + (lr - lm) / (r * r * d2)
                     + lr * motion / (c0 * r * r * d3);
    const double inv4pi = f.area / (4.0 * kPi);
    return {p_t * inv4pi, p_l * inv4pi};
}

inline FwhPatchSample lerp_fwh_patch(const FwhPatchSample& a, const FwhPatchSample& b, double w) noexcept {
    FwhPatchSample o = a;
    auto lv = [&](const Vec3& x, const Vec3& y) -> Vec3 { return x * (1.0 - w) + y * w; };
    auto ls = [&](double x, double y) -> double { return x * (1.0 - w) + y * w; };
    o.position = lv(a.position, b.position);
    o.normal = lv(a.normal, b.normal);
    const double nn = norm(o.normal);
    if (nn > 1e-14) o.normal = o.normal / nn;
    o.normal_dot = lv(a.normal_dot, b.normal_dot);
    o.surface_velocity = lv(a.surface_velocity, b.surface_velocity);
    o.surface_acceleration = lv(a.surface_acceleration, b.surface_acceleration);
    o.fluid_velocity = lv(a.fluid_velocity, b.fluid_velocity);
    o.fluid_acceleration = lv(a.fluid_acceleration, b.fluid_acceleration);
    o.area = ls(a.area, b.area);
    o.area_dot = ls(a.area_dot, b.area_dot);
    o.rho = ls(a.rho, b.rho);
    o.rho_dot = ls(a.rho_dot, b.rho_dot);
    o.pressure = ls(a.pressure, b.pressure);
    o.pressure_dot = ls(a.pressure_dot, b.pressure_dot);
    return o;
}

// Radix-2 Cooley-Tukey FFT (in-place)
inline void fft_radix2(std::vector<std::complex<double>>& a) {
    constexpr double kPi = 3.14159265358979323846;
    const size_t n = a.size();
    if (n <= 1 || (n & (n - 1)) != 0) return;
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        const double ang = -2.0 * kPi / static_cast<double>(len);
        const std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (size_t i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (size_t j = 0; j < len / 2; ++j) {
                const auto u = a[i + j];
                const auto v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
}

// Hann-windowed single-sided Welch PSD & ANSI 1/3-octave band SPL integration
inline void compute_oaspl_and_third_octave(
    const double* p_hist,
    int32_t n_samples,
    double dt_obs,
    double p_ref,
    double* oaspl_db_out,
    int32_t n_bands,
    const double* fc_bands,
    double* band_spl_out
) {
    constexpr double kPi = 3.14159265358979323846;
    if (n_samples <= 1 || dt_obs <= 0.0) {
        if (oaspl_db_out) *oaspl_db_out = -120.0;
        if (band_spl_out) {
            for (int32_t b = 0; b < n_bands; ++b) band_spl_out[b] = -120.0;
        }
        return;
    }

    double mean_p = 0.0;
    for (int32_t i = 0; i < n_samples; ++i) mean_p += p_hist[i];
    mean_p /= static_cast<double>(n_samples);

    double ms = 0.0;
    for (int32_t i = 0; i < n_samples; ++i) {
        const double d = p_hist[i] - mean_p;
        ms += d * d;
    }
    ms /= static_cast<double>(n_samples);
    const double pref2 = std::max(p_ref * p_ref, 1e-30);
    if (oaspl_db_out) {
        *oaspl_db_out = 10.0 * std::log10(std::max(ms / pref2, 1e-30));
    }

    if (n_bands <= 0 || !fc_bands || !band_spl_out) return;

    // Largest power of 2 <= n_samples
    size_t nfft = 1;
    while ((nfft << 1) <= static_cast<size_t>(n_samples)) nfft <<= 1;
    if (nfft < 4) {
        for (int32_t b = 0; b < n_bands; ++b) band_spl_out[b] = -120.0;
        return;
    }

    std::vector<double> win(nfft, 1.0);
    double u_win = 0.0;
    for (size_t i = 0; i < nfft; ++i) {
        win[i] = 0.5 * (1.0 - std::cos(2.0 * kPi * static_cast<double>(i) / static_cast<double>(nfft)));
        u_win += win[i] * win[i];
    }

    const size_t hop = std::max<size_t>(1, nfft / 2);
    const size_t n_bins = nfft / 2 + 1;
    std::vector<double> psd(n_bins, 0.0);
    int n_seg = 0;
    std::vector<std::complex<double>> buf(nfft);
    for (size_t start = 0; start + nfft <= static_cast<size_t>(n_samples); start += hop) {
        for (size_t i = 0; i < nfft; ++i) {
            buf[i] = std::complex<double>((p_hist[start + i] - mean_p) * win[i], 0.0);
        }
        fft_radix2(buf);
        for (size_t k = 0; k < n_bins; ++k) {
            const double scale = (k == 0 || k == nfft / 2) ? 1.0 : 2.0;
            psd[k] += scale * std::norm(buf[k]) / (u_win * (1.0 / dt_obs));
        }
        ++n_seg;
    }
    if (n_seg > 0) {
        for (double& v : psd) v /= static_cast<double>(n_seg);
    }

    const double df = 1.0 / (static_cast<double>(nfft) * dt_obs);
    const double half_band = std::pow(2.0, 1.0 / 6.0);
    for (int32_t b = 0; b < n_bands; ++b) {
        const double fc = fc_bands[b];
        const double fl = fc / half_band;
        const double fu = fc * half_band;
        double e_band = 0.0;
        for (size_t k = 1; k < n_bins; ++k) {
            const double fk = static_cast<double>(k) * df;
            if (fk >= fl && fk < fu) e_band += psd[k] * df;
        }
        band_spl_out[b] = 10.0 * std::log10(std::max(e_band / pref2, 1e-30));
    }
}

} // namespace cfd_solver::acoustics
