#pragma once

#include "cfd_solver_abi.h"
#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver::ops {

// Minimal Dual number for MSVC / Clang / NVCC forward-AD & JFNK (Jv) parity with std::complex<double>.
template <typename T = double>
struct Dual {
    T val{};
    T dot{};

    constexpr Dual() = default;
    constexpr Dual(T v) : val(v), dot(T(0)) {}
    constexpr Dual(T v, T d) : val(v), dot(d) {}

    constexpr Dual operator+(const Dual& r) const noexcept { return {val + r.val, dot + r.dot}; }
    constexpr Dual operator-(const Dual& r) const noexcept { return {val - r.val, dot - r.dot}; }
    constexpr Dual operator-() const noexcept { return {-val, -dot}; }
    constexpr Dual operator*(const Dual& r) const noexcept { return {val * r.val, val * r.dot + dot * r.val}; }
    constexpr Dual operator/(const Dual& r) const noexcept {
        return {val / r.val, (dot * r.val - val * r.dot) / (r.val * r.val)};
    }
    constexpr Dual& operator+=(const Dual& r) noexcept { val += r.val; dot += r.dot; return *this; }
    constexpr Dual& operator-=(const Dual& r) noexcept { val -= r.val; dot -= r.dot; return *this; }
};

template <typename T>
inline Dual<T> sqrt(const Dual<T>& a) noexcept {
    const T s = std::sqrt(a.val);
    return {s, (s > T(0)) ? (a.dot / (T(2) * s)) : T(0)};
}

template <typename Scalar>
struct Vec3T {
    Scalar x{};
    Scalar y{};
    Scalar z{};

    constexpr Vec3T() = default;
    constexpr Vec3T(Scalar vx, Scalar vy, Scalar vz) : x(vx), y(vy), z(vz) {}
    constexpr Vec3T(const Vec3& v) : x(Scalar(v.x)), y(Scalar(v.y)), z(Scalar(v.z)) {}

    constexpr Vec3T operator+(const Vec3T& b) const noexcept { return {x + b.x, y + b.y, z + b.z}; }
    constexpr Vec3T operator-(const Vec3T& b) const noexcept { return {x - b.x, y - b.y, z - b.z}; }
    constexpr Vec3T operator-() const noexcept { return {-x, -y, -z}; }
    constexpr Vec3T operator*(const Scalar& s) const noexcept { return {x * s, y * s, z * s}; }
    constexpr Vec3T operator/(const Scalar& s) const noexcept { return {x / s, y / s, z / s}; }
};

template <typename Scalar>
inline Scalar dot_t(const Vec3T<Scalar>& a, const Vec3T<Scalar>& b) noexcept {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

template <typename Scalar>
inline Scalar norm2_t(const Vec3T<Scalar>& a) noexcept {
    return dot_t(a, a);
}

template <typename Scalar = double>
inline Scalar convection_diffusion_face_flux(
    const Scalar& m_dot,
    const Scalar& gamma_diff,
    double alpha_f,
    double beta_f,
    const Scalar& phi_p,
    const Scalar& phi_n,
    const Vec3T<Scalar>& grad_f,
    const Vec3& skew_f,
    const Vec3& k_corr_f,
    bool include_corr
) noexcept {
    const Scalar diff = gamma_diff * Scalar(alpha_f);
    // Use non-branching/real-part upwind selection safe for Dual & complex numbers
    const bool pos = std::real([&]() {
        if constexpr (std::is_same_v<Scalar, std::complex<double>>) return m_dot.real();
        else if constexpr (std::is_same_v<Scalar, Dual<double>>) return m_dot.val;
        else return static_cast<double>(m_dot);
    }()) >= 0.0;
    const Scalar phi_upw = pos ? phi_p : phi_n;
    const Scalar imp = m_dot * phi_upw + diff * (phi_p - phi_n);
    Scalar phi_ho = phi_p * Scalar(1.0 - beta_f) + phi_n * Scalar(beta_f);
    Scalar nonorth = Scalar(0.0);
    if (include_corr) {
        phi_ho = phi_ho + dot_t(grad_f, Vec3T<Scalar>(skew_f));
        nonorth = gamma_diff * dot_t(grad_f, Vec3T<Scalar>(k_corr_f));
    }
    return imp + m_dot * (phi_ho - phi_upw) - nonorth;
}

inline Vec3 solve_3x3_regularized(double a[3][3], double b[3]) noexcept {
    const double trace = std::abs(a[0][0]) + std::abs(a[1][1]) + std::abs(a[2][2]);
    const double reg = 1e-14 * std::max(trace, 1e-30);
    for (int i = 0; i < 3; ++i) {
        a[i][i] += reg;
    }
    for (int k = 0; k < 3; ++k) {
        int pivot = k;
        for (int i = k + 1; i < 3; ++i) {
            if (std::abs(a[i][k]) > std::abs(a[pivot][k])) pivot = i;
        }
        if (std::abs(a[pivot][k]) < 1e-30) continue;
        if (pivot != k) {
            for (int j = k; j < 3; ++j) std::swap(a[k][j], a[pivot][j]);
            std::swap(b[k], b[pivot]);
        }
        const double div = a[k][k];
        for (int i = k + 1; i < 3; ++i) {
            const double q = a[i][k] / div;
            for (int j = k + 1; j < 3; ++j) a[i][j] -= q * a[k][j];
            b[i] -= q * b[k];
        }
    }
    double x[3]{0.0, 0.0, 0.0};
    for (int i = 2; i >= 0; --i) {
        if (std::abs(a[i][i]) < 1e-28) {
            x[i] = 0.0;
            continue;
        }
        double q = b[i];
        for (int j = i + 1; j < 3; ++j) q -= a[i][j] * x[j];
        x[i] = q / a[i][i];
    }
    return {x[0], x[1], x[2]};
}

enum class ScalarBcKind : int32_t {
    internal = 0,
    dirichlet = 1,
    neumann_zero = 2,
    empty = 3,
    symmetry = 4
};

template <typename BcEval>
inline std::vector<Vec3> compute_gradients_wls(
    const FvmMeshLayout& mesh,
    const std::vector<double>& field,
    BcEval&& bc_eval,
    const int32_t* cell_region = nullptr,
    int32_t active_region = -1,
    ScalarBcKind interface_bc = ScalarBcKind::empty,
    double interface_val = 0.0
) {
    std::vector<Vec3> grad(static_cast<size_t>(mesh.n_cells));
    std::atomic<bool> failed{false};

    #pragma omp parallel for schedule(static) if (mesh.n_cells > 2048)
    for (int64_t i = 0; i < mesh.n_cells; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            if (active_region >= 0 && cell_region && cell_region[i] != active_region) {
                continue;
            }
            const Vec3 xi = mesh.cell(i);
            const double phi_i = field[static_cast<size_t>(i)];
            double a[3][3]{};
            double b[3]{};

            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const size_t sf = static_cast<size_t>(f);
                const int64_t p = mesh.faces.owner[sf];
                const int64_t n = mesh.faces.neighbor[sf];
                const int64_t other = (p == i) ? n : p;

                Vec3 delta{};
                double dv = 0.0;
                if (other >= 0) {
                    const bool cross_region = cell_region && (
                        (active_region >= 0 && cell_region[other] != active_region) ||
                        (active_region == -2 && cell_region[other] != cell_region[i])
                    );
                    if (cross_region) {
                        if (interface_bc == ScalarBcKind::dirichlet) {
                            delta = mesh.fcenter(f) - xi;
                            dv = interface_val - phi_i;
                        } else if (interface_bc == ScalarBcKind::symmetry || interface_bc == ScalarBcKind::neumann_zero) {
                            const Vec3 s = mesh.farea(f);
                            const double s2 = std::max(norm2(s), 1e-30);
                            const Vec3 df = mesh.fcenter(f) - xi;
                            delta = s * (2.0 * dot(df, s) / s2);
                            dv = 0.0;
                        } else {
                            continue;
                        }
                    } else {
                        delta = mesh.cell(other) - xi;
                        dv = field[static_cast<size_t>(other)] - phi_i;
                    }
                } else {
                    double bc_val = phi_i;
                    const ScalarBcKind kind = bc_eval(f, phi_i, bc_val);
                    if (kind == ScalarBcKind::dirichlet) {
                        delta = mesh.fcenter(f) - xi;
                        dv = bc_val - phi_i;
                    } else if (kind == ScalarBcKind::symmetry || kind == ScalarBcKind::neumann_zero) {
                        const Vec3 s = mesh.farea(f);
                        const double s2 = std::max(norm2(s), 1e-30);
                        const Vec3 df = mesh.fcenter(f) - xi;
                        delta = s * (2.0 * dot(df, s) / s2);
                        dv = 0.0;
                    } else {
                        continue;
                    }
                }
                const double d2 = norm2(delta);
                if (d2 <= 1e-30) continue;
                const double w = 1.0 / d2;
                const double d[3]{delta.x, delta.y, delta.z};
                for (int r = 0; r < 3; ++r) {
                    b[r] += w * d[r] * dv;
                    for (int c = 0; c < 3; ++c) {
                        a[r][c] += w * d[r] * d[c];
                    }
                }
            }
            grad[static_cast<size_t>(i)] = solve_3x3_regularized(a, b);
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("compute_gradients_wls failed in OpenMP region");
    }
    return grad;
}

template <typename BcFaceVal>
inline std::vector<Vec3> compute_gradients_gg(
    const FvmMeshLayout& mesh,
    const std::vector<double>& field,
    BcFaceVal&& bc_face_val,
    const int32_t* cell_region = nullptr,
    int32_t active_region = -1
) {
    std::vector<Vec3> grad(static_cast<size_t>(mesh.n_cells));
    std::atomic<bool> failed{false};

    #pragma omp parallel for schedule(static) if (mesh.n_cells > 2048)
    for (int64_t i = 0; i < mesh.n_cells; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            if (active_region >= 0 && cell_region && cell_region[i] != active_region) {
                continue;
            }
            const double phi_i = field[static_cast<size_t>(i)];
            Vec3 acc{};
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const double sign = static_cast<double>(mesh.cell_faces.signs[static_cast<size_t>(k)]);
                const size_t sf = static_cast<size_t>(f);
                const int64_t p = mesh.faces.owner[sf];
                const int64_t n = mesh.faces.neighbor[sf];
                const Vec3 sf_out = mesh.farea(f) * sign;

                double phi_f = phi_i;
                if (n >= 0 && (!cell_region || active_region < 0 || cell_region[n] == cell_region[p])) {
                    const double beta = mesh.faces.beta[sf];
                    phi_f = (1.0 - beta) * field[static_cast<size_t>(p)] + beta * field[static_cast<size_t>(n)];
                } else {
                    phi_f = bc_face_val(f, phi_i);
                }
                acc += sf_out * phi_f;
            }
            grad[static_cast<size_t>(i)] = acc / mesh.volume[static_cast<size_t>(i)];
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("compute_gradients_gg failed in OpenMP region");
    }
    return grad;
}

inline std::vector<double> gather_cell_divergence(
    const FvmMeshLayout& mesh,
    const std::vector<double>& face_flux
) {
    std::vector<double> div(static_cast<size_t>(mesh.n_cells), 0.0);
    std::atomic<bool> failed{false};

    #pragma omp parallel for schedule(static) if (mesh.n_cells > 2048)
    for (int64_t i = 0; i < mesh.n_cells; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            double s = 0.0;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const double sign = static_cast<double>(mesh.cell_faces.signs[static_cast<size_t>(k)]);
                s += sign * face_flux[static_cast<size_t>(f)];
            }
            div[static_cast<size_t>(i)] = s;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("gather_cell_divergence failed in OpenMP region");
    }
    return div;
}

// Templated Householder symmetry vector diffusion split (Demirdzic & Cardiff 2022)
template <typename Scalar = double>
inline void symmetry_vector_diffusion_split(
    const Scalar& gamma_v,
    const Vec3T<Scalar>& s,
    const Vec3T<Scalar>& d_fb,
    const Vec3T<Scalar>& v_p,
    Vec3T<Scalar>& d_im_diag,
    Vec3T<Scalar>& d_ex_rhs
) noexcept {
    const Scalar ds = dot_t(d_fb, s);
    const Scalar inv_ds = gamma_v / ds;
    const Scalar s_dot_v = dot_t(s, v_p);
    d_im_diag.x = inv_ds * (s.x * s.x);
    d_im_diag.y = inv_ds * (s.y * s.y);
    d_im_diag.z = inv_ds * (s.z * s.z);
    d_ex_rhs.x = -inv_ds * (s_dot_v - s.x * v_p.x) * s.x;
    d_ex_rhs.y = -inv_ds * (s_dot_v - s.y * v_p.y) * s.y;
    d_ex_rhs.z = -inv_ds * (s_dot_v - s.z * v_p.z) * s.z;
}

// Templated under-relaxation & timestep-consistent Rhie-Chow face velocity (Moukalled et al. Ch. 15.6 & 18)
template <typename Scalar = double>
inline Vec3T<Scalar> consistent_rhie_chow_face_velocity(
    const Vec3T<Scalar>& u_bar_k,
    const Vec3T<Scalar>& u_f_km1,
    const Vec3T<Scalar>& u_bar_km1,
    const Vec3T<Scalar>& u_f_old_n,
    const Vec3T<Scalar>& u_bar_old_n,
    const Scalar& d_bar_f,
    double alpha_f,
    const Vec3T<Scalar>& s_f,
    const Vec3T<Scalar>& d_f,
    const Scalar& dp_pn,
    const Vec3T<Scalar>& grad_p_bar_f,
    double alpha_u,
    const Scalar& rho_f,
    double v_f,
    double dt,
    const Scalar& a_p_bar_f,
    bool has_transient
) noexcept {
    using std::sqrt;
    const Scalar s_mag2 = norm2_t(s_f);
    const Scalar s_mag = sqrt(s_mag2);
    const Scalar grad_term = dot_t(grad_p_bar_f, d_f);
    const Vec3T<Scalar> s_unit = s_f / s_mag;
    const Scalar dp_n = d_bar_f * Scalar(alpha_f) * (dp_pn - grad_term) / s_mag;
    const Vec3T<Scalar> urf_corr = (u_f_km1 - u_bar_km1) * Scalar(1.0 - alpha_u);
    const Vec3T<Scalar> dt_corr = has_transient
        ? ((u_f_old_n - u_bar_old_n) * ((rho_f * Scalar(v_f)) / (Scalar(dt) * a_p_bar_f)))
        : Vec3T<Scalar>{};
    return u_bar_k - s_unit * dp_n + urf_corr + dt_corr;
}

} // namespace cfd_solver::ops
