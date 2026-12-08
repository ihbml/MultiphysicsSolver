#pragma once
// Phase 3F.4: Turbomachinery 4x4 Rodrigues Rotation Matrix, 2*pi-Periodic
// Angular-Interval AMI Overlap Weights, and Skew-Symmetric Source-Separated
// Harmonic Balance Differentiation Operator E.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>

#include "solid_fvm.hpp"

namespace cfd_solver::solid_fsi {

inline double wrap_angle_2pi(double theta) noexcept {
    constexpr double kTwoPi = 2.0 * kPi;
    double w = std::fmod(theta, kTwoPi);
    if (w < 0.0) w += kTwoPi;
    return w;
}

// Evaluates row-major 4x4 Rodrigues rotation matrix T_NB = [R(axis, theta), 0; 0, 1].
inline void eval_rodrigues_4x4(
    const double omega_axis[3],
    double theta_rad,
    double t_nb_4x4_out[16]
) {
    if (!omega_axis || !t_nb_4x4_out) {
        throw std::invalid_argument("Null pointer in Rodrigues 4x4 evaluation");
    }
    const Vec3 raw{omega_axis[0], omega_axis[1], omega_axis[2]};
    const double mag = norm(raw);
    if (!(mag > 1e-15)) {
        throw std::invalid_argument("Zero-length rotation axis in Rodrigues 4x4 evaluation");
    }
    const Vec3 k = raw / mag;
    const double c = std::cos(theta_rad);
    const double s = std::sin(theta_rad);
    const double omc = 1.0 - c;

    const Mat3 k_cross(
        0.0, -k.z, k.y,
        k.z, 0.0, -k.x,
        -k.y, k.x, 0.0
    );
    const Mat3 r_mat = Mat3::identity() + k_cross * s + (k_cross * k_cross) * omc;

    for (int i = 0; i < 16; ++i) t_nb_4x4_out[i] = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            t_nb_4x4_out[i * 4 + j] = r_mat(i, j);
        }
    }
    t_nb_4x4_out[15] = 1.0;
}

// Evaluates 2*pi-periodic angular-interval AMI overlap weights w[r, s] with
// rotor intervals shifted by +theta_rad and exact row normalization sum_s w[r, s] = 1.
inline void eval_ami_periodic_weights(
    int32_t n_rotor,
    const double* rotor_theta0,
    const double* rotor_theta1,
    int32_t n_stator,
    const double* stator_theta0,
    const double* stator_theta1,
    double theta_rad,
    double* ami_weights_out
) {
    if (n_rotor <= 0 || n_stator <= 0) return;
    if (!rotor_theta0 || !rotor_theta1 || !stator_theta0 || !stator_theta1 || !ami_weights_out) {
        throw std::invalid_argument("Null pointer in 2*pi-periodic AMI weight evaluation");
    }
    constexpr double kTwoPi = 2.0 * kPi;
    constexpr double kPeriodicOffsets[3] = {-kTwoPi, 0.0, kTwoPi};

    const size_t nr = static_cast<size_t>(n_rotor);
    const size_t ns = static_cast<size_t>(n_stator);

    for (size_t r = 0; r < nr; ++r) {
        double len_r = rotor_theta1[r] - rotor_theta0[r];
        if (len_r < 0.0) len_r += kTwoPi;
        len_r = std::clamp(len_r, 0.0, kTwoPi);
        const double r0 = wrap_angle_2pi(rotor_theta0[r] + theta_rad);
        const double r1 = r0 + len_r;

        double row_sum = 0.0;
        for (size_t s = 0; s < ns; ++s) {
            double len_s = stator_theta1[s] - stator_theta0[s];
            if (len_s < 0.0) len_s += kTwoPi;
            len_s = std::clamp(len_s, 0.0, kTwoPi);
            const double s0_base = wrap_angle_2pi(stator_theta0[s]);

            double overlap = 0.0;
            for (double off : kPeriodicOffsets) {
                const double s0 = s0_base + off;
                const double s1 = s0 + len_s;
                const double lo = std::max(r0, s0);
                const double hi = std::min(r1, s1);
                if (hi > lo) overlap += (hi - lo);
            }
            const double w = (len_r > 1e-15) ? (overlap / len_r) : 0.0;
            ami_weights_out[r * ns + s] = w;
            row_sum += w;
        }
        if (row_sum > 1e-15) {
            const double inv_sum = 1.0 / row_sum;
            for (size_t s = 0; s < ns; ++s) {
                ami_weights_out[r * ns + s] *= inv_sum;
            }
        }
    }
}

// Evaluates exact real skew-symmetric Source-Separated Harmonic Balance matrix E:
// N_T = 2*N_H + 1, E[n, m] = (2*omega/N_T) * sum_{k=1..N_H} k * sin(2*pi*k*(m-n)/N_T).
inline void eval_hb_skew_matrix(
    int32_t n_harmonics,
    double hb_omega,
    double* hb_e_mat_out
) {
    if (n_harmonics <= 0) return;
    if (!hb_e_mat_out) {
        throw std::invalid_argument("Null output buffer in Harmonic Balance matrix evaluation");
    }
    const int32_t n_t = 2 * n_harmonics + 1;
    const double nt_d = static_cast<double>(n_t);
    const double scale = (2.0 * hb_omega) / nt_d;

    for (int32_t n = 0; n < n_t; ++n) {
        hb_e_mat_out[static_cast<size_t>(n) * static_cast<size_t>(n_t) + static_cast<size_t>(n)] = 0.0;
        for (int32_t m = n + 1; m < n_t; ++m) {
            double acc = 0.0;
            const double dm = static_cast<double>(m - n);
            for (int32_t k = 1; k <= n_harmonics; ++k) {
                const double kd = static_cast<double>(k);
                acc += kd * std::sin((2.0 * kPi * kd * dm) / nt_d);
            }
            const double val = scale * acc;
            hb_e_mat_out[static_cast<size_t>(n) * static_cast<size_t>(n_t) + static_cast<size_t>(m)] = val;
            hb_e_mat_out[static_cast<size_t>(m) * static_cast<size_t>(n_t) + static_cast<size_t>(n)] = -val;
        }
    }
}

}  // namespace cfd_solver::solid_fsi
