#pragma once
// Phase 3F.1: 3D Cell-Centered Solid-FVM (Thermo-Elasticity, Total-Lagrangian SVK &
// Compressible Neo-Hookean, Demirdzic-Cardiff Householder Symmetry, Rhie-Chow & Newmark-Beta).

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "cfd_solver_abi.h"
#include "fvm_mesh_layout.hpp"
#include "block_matrix.hpp"
#include "linear_solvers.hpp"

namespace cfd_solver::solid_fsi {

inline constexpr double kPi = 3.141592653589793238462643383279502884;

inline double vec3_comp(const Vec3& v, int i) noexcept {
    return (i == 0) ? v.x : ((i == 1) ? v.y : v.z);
}
inline double& vec3_comp(Vec3& v, int i) noexcept {
    return (i == 0) ? v.x : ((i == 1) ? v.y : v.z);
}
inline Vec3 cross3(const Vec3& a, const Vec3& b) noexcept {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

struct Mat3 {
    double m[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};

    constexpr Mat3() = default;
    constexpr Mat3(double a00, double a01, double a02,
                   double a10, double a11, double a12,
                   double a20, double a21, double a22) noexcept {
        m[0][0] = a00; m[0][1] = a01; m[0][2] = a02;
        m[1][0] = a10; m[1][1] = a11; m[1][2] = a12;
        m[2][0] = a20; m[2][1] = a21; m[2][2] = a22;
    }

    static constexpr Mat3 zero() noexcept { return Mat3(); }
    static constexpr Mat3 identity() noexcept {
        return Mat3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    }
    static constexpr Mat3 outer(const Vec3& a, const Vec3& b) noexcept {
        return Mat3(a.x * b.x, a.x * b.y, a.x * b.z,
                    a.y * b.x, a.y * b.y, a.y * b.z,
                    a.z * b.x, a.z * b.y, a.z * b.z);
    }

    constexpr double& operator()(int r, int c) noexcept { return m[r][c]; }
    constexpr double operator()(int r, int c) const noexcept { return m[r][c]; }

    constexpr Mat3 operator+(const Mat3& o) const noexcept {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = m[i][j] + o.m[i][j];
        return r;
    }
    constexpr Mat3 operator-(const Mat3& o) const noexcept {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = m[i][j] - o.m[i][j];
        return r;
    }
    constexpr Mat3 operator*(double s) const noexcept {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = m[i][j] * s;
        return r;
    }
    constexpr Mat3& operator+=(const Mat3& o) noexcept {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) m[i][j] += o.m[i][j];
        return *this;
    }
    constexpr Vec3 operator*(const Vec3& v) const noexcept {
        return {
            m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
            m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
            m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z
        };
    }
    constexpr Mat3 operator*(const Mat3& o) const noexcept {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                r.m[i][j] = m[i][0] * o.m[0][j] + m[i][1] * o.m[1][j] + m[i][2] * o.m[2][j];
        return r;
    }
    constexpr Mat3 transpose() const noexcept {
        return Mat3(m[0][0], m[1][0], m[2][0],
                    m[0][1], m[1][1], m[2][1],
                    m[0][2], m[1][2], m[2][2]);
    }
    constexpr Mat3 sym() const noexcept {
        return Mat3(m[0][0], 0.5 * (m[0][1] + m[1][0]), 0.5 * (m[0][2] + m[2][0]),
                    0.5 * (m[0][1] + m[1][0]), m[1][1], 0.5 * (m[1][2] + m[2][1]),
                    0.5 * (m[0][2] + m[2][0]), 0.5 * (m[1][2] + m[2][1]), m[2][2]);
    }
    constexpr double trace() const noexcept { return m[0][0] + m[1][1] + m[2][2]; }
    constexpr double det() const noexcept {
        return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
             - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
             + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    }
    double frob_norm() const noexcept {
        double s = 0.0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) s += m[i][j] * m[i][j];
        return std::sqrt(s);
    }
    Mat3 inv() const noexcept {
        const double d = det();
        const double inv_d = (std::abs(d) > 1e-300) ? (1.0 / d) : 0.0;
        return Mat3(
            (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * inv_d,
            (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * inv_d,
            (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * inv_d,
            (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * inv_d,
            (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * inv_d,
            (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * inv_d,
            (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * inv_d,
            (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * inv_d,
            (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * inv_d
        );
    }
    Mat3 inv_transpose() const noexcept { return inv().transpose(); }
};

inline constexpr Mat3 operator*(double s, const Mat3& a) noexcept { return a * s; }

inline Mat3 householder_reflection(const Vec3& n_unit) noexcept {
    return Mat3::identity() - 2.0 * Mat3::outer(n_unit, n_unit);
}

inline void sym_eigen_3x3(const Mat3& a_in, double evals[3], Mat3& q_out) noexcept {
    Mat3 a = a_in.sym();
    q_out = Mat3::identity();
    for (int iter = 0; iter < 50; ++iter) {
        int p = 0, q = 1;
        double max_off = std::abs(a(0, 1));
        if (std::abs(a(0, 2)) > max_off) { p = 0; q = 2; max_off = std::abs(a(0, 2)); }
        if (std::abs(a(1, 2)) > max_off) { p = 1; q = 2; max_off = std::abs(a(1, 2)); }
        if (max_off < 1e-15) break;

        const double app = a(p, p), aqq = a(q, q), apq = a(p, q);
        const double tau = (aqq - app) / (2.0 * apq);
        const double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                      : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;

        a(p, p) = app - t * apq;
        a(q, q) = aqq + t * apq;
        a(p, q) = 0.0;
        a(q, p) = 0.0;

        const int r = 3 - p - q;
        const double arp = a(r, p), arq = a(r, q);
        a(r, p) = a(p, r) = c * arp - s * arq;
        a(r, q) = a(q, r) = s * arp + c * arq;

        for (int i = 0; i < 3; ++i) {
            const double qip = q_out(i, p), qiq = q_out(i, q);
            q_out(i, p) = c * qip - s * qiq;
            q_out(i, q) = s * qip + c * qiq;
        }
    }
    evals[0] = a(0, 0);
    evals[1] = a(1, 1);
    evals[2] = a(2, 2);
}

inline Mat3 sym_exp_3x3(const Mat3& psi) noexcept {
    double ev[3];
    Mat3 q;
    sym_eigen_3x3(psi, ev, q);
    Mat3 e = Mat3::zero();
    e(0, 0) = std::exp(ev[0]);
    e(1, 1) = std::exp(ev[1]);
    e(2, 2) = std::exp(ev[2]);
    return (q * e * q.transpose()).sym();
}

inline double sym_min_eigenvalue(const Mat3& b) noexcept {
    double ev[3];
    Mat3 q;
    sym_eigen_3x3(b, ev, q);
    return std::min({ev[0], ev[1], ev[2]});
}

struct SolidMaterial {
    double E = 200e9;
    double nu = 0.3;
    double rho = 7850.0;
    double alpha_T = 1.2e-5;

    constexpr double mu() const noexcept { return E / (2.0 * (1.0 + nu)); }
    constexpr double lambda() const noexcept { return (E * nu) / ((1.0 + nu) * (1.0 - 2.0 * nu)); }
    constexpr double ke() const noexcept { return 2.0 * mu() + lambda(); }
    constexpr double beta_T() const noexcept { return (3.0 * lambda() + 2.0 * mu()) * alpha_T; }
};

inline Mat3 compute_thermo_elastic_stress(const Mat3& grad_u, const SolidMaterial& mat, double dT) noexcept {
    const Mat3 eps = grad_u.sym();
    return eps * (2.0 * mat.mu()) + Mat3::identity() * (mat.lambda() * eps.trace() - mat.beta_T() * dT);
}

inline double thermal_stretch(const SolidMaterial& mat, double dT) noexcept {
    return (dT != 0.0 && mat.alpha_T != 0.0) ? std::max(1.0 + mat.alpha_T * dT, 0.5) : 1.0;
}

inline Mat3 compute_pk1_stress(
    const Mat3& F,
    const SolidMaterial& mat,
    int32_t material_model,
    double dT = 0.0
) noexcept {
    const double mu = mat.mu();
    const double lam = mat.lambda();
    if (material_model == SOLID_MAT_SVK) {
        const Mat3 e_gl = 0.5 * (F.transpose() * F - Mat3::identity());
        const double th = (dT != 0.0 && mat.alpha_T != 0.0) ? (mat.beta_T() * dT) : 0.0;
        const Mat3 s = (2.0 * mu) * e_gl + Mat3::identity() * (lam * e_gl.trace() - th);
        return F * s;
    }
    // Compressible Neo-Hookean multiplicative thermal split F = Fe * (s_th * I),
    // Psi_0(F, T) = s_th^3 * Psi_e(Fe) => P(F, T) = s_th^2 * Pe(Fe).
    const double s_th = thermal_stretch(mat, dT);
    const Mat3 Fe = (s_th == 1.0) ? F : (F * (1.0 / s_th));
    const double j_det = Fe.det();
    const double j_safe = (j_det > 1e-12) ? j_det : 1e-12;
    const Mat3 fe_inv_t = Fe.inv_transpose();
    const Mat3 Pe = mu * (Fe - fe_inv_t) + (lam * std::log(j_safe)) * fe_inv_t;
    return (s_th == 1.0) ? Pe : (Pe * (s_th * s_th));
}

inline Mat3 face_stiffness_tensor(const Vec3& n_unit, double ke_f, double mu_f) noexcept {
    const Mat3 nn = Mat3::outer(n_unit, n_unit);
    return nn * ke_f + (Mat3::identity() - nn) * mu_f;
}

struct SolidWlsCache {
    std::vector<Vec3> w_vec;
    std::vector<int8_t> is_sym_slot;
    std::vector<Vec3> face_normal;
    std::vector<int32_t> face_bc_type;
    std::vector<Vec3> face_bc_val;
    std::vector<double> face_d_mag;
    std::vector<Vec3> face_d_unit;
    std::vector<double> face_dn_eff;
    std::vector<double> face_tang_scale;
    std::vector<double> face_neumann_relax;
    std::vector<int64_t> bnd_neumann_faces;
    std::vector<int64_t> bnd_neumann_cells;
    std::vector<uint8_t> is_neumann_cell;
};

inline SolidWlsCache build_solid_wls_cache(
    const FvmMeshLayout& mesh,
    const int32_t* bc_type_face,
    const double* bc_val_face
) {
    SolidWlsCache cache;
    const int64_t nc = mesh.n_cells;
    const int64_t nf = mesh.n_faces;
    const size_t snf = static_cast<size_t>(nf);
    const size_t snc = static_cast<size_t>(nc);

    cache.face_normal.resize(snf);
    cache.face_bc_type.assign(snf, 0);
    cache.face_bc_val.assign(snf, Vec3{});
    cache.face_d_mag.assign(snf, 1.0);
    cache.face_d_unit.assign(snf, Vec3{});
    cache.face_dn_eff.assign(snf, 1.0);
    cache.face_tang_scale.assign(snf, 1.0);
    cache.face_neumann_relax.assign(snf, 0.65);

    std::atomic<bool> failed_f{false};
    #pragma omp parallel for schedule(static) if (nf > 2048)
    for (int64_t f = 0; f < nf; ++f) {
        if (failed_f.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sf = static_cast<size_t>(f);
            const double am = std::max(mesh.faces.area_mag[sf], 1e-30);
            const Vec3 nf_u = mesh.farea(f) / am;
            cache.face_normal[sf] = nf_u;
            const int64_t p = mesh.faces.owner[sf];
            const int64_t n = mesh.faces.neighbor[sf];
            if (n >= 0) {
                const Vec3 d = mesh.cell(n) - mesh.cell(p);
                const double dm = std::max(norm(d), 1e-15);
                cache.face_d_mag[sf] = dm;
                cache.face_d_unit[sf] = d / dm;
                cache.face_tang_scale[sf] = std::clamp(mesh.faces.area_mag[sf] / (dm * dm), 0.01, 1.0);
            } else {
                const int64_t f_orig = mesh.faces.orig_face_id[sf];
                const int32_t bct = bc_type_face ? bc_type_face[f_orig] : 0;
                cache.face_bc_type[sf] = bct;
                if (bc_val_face) {
                    cache.face_bc_val[sf] = {
                        bc_val_face[3 * f_orig + 0],
                        bc_val_face[3 * f_orig + 1],
                        bc_val_face[3 * f_orig + 2]
                    };
                }
                const Vec3 dx = mesh.fcenter(f) - mesh.cell(p);
                const double dm = std::max(norm(dx), 1e-15);
                cache.face_d_mag[sf] = dm;
                cache.face_d_unit[sf] = dx / dm;
                // Keep exact dot(dx, n) on convex faces; guard concave cut-cell slivers.
                cache.face_dn_eff[sf] = std::max(dot(dx, nf_u), 0.1 * std::max(dm, 1e-12));
            }
        } catch (...) {
            failed_f.store(true, std::memory_order_relaxed);
        }
    }
    if (failed_f.load()) {
        throw std::runtime_error("build_solid_wls_cache face loop failed in OpenMP region");
    }

    cache.is_neumann_cell.assign(snc, 0);
    for (int64_t f = 0; f < nf; ++f) {
        const size_t sf = static_cast<size_t>(f);
        if (mesh.faces.neighbor[sf] >= 0) continue;
        const int32_t bct = cache.face_bc_type[sf];
        if (bct == 0 || bct == 3) {
            cache.bnd_neumann_faces.push_back(f);
            cache.is_neumann_cell[static_cast<size_t>(mesh.faces.owner[sf])] = 1;
        }
    }
    for (int64_t c = 0; c < nc; ++c) {
        if (cache.is_neumann_cell[static_cast<size_t>(c)]) {
            cache.bnd_neumann_cells.push_back(c);
        }
    }

    const size_t total_inc = mesh.cell_faces.faces.size();
    cache.w_vec.assign(total_inc, Vec3{});
    cache.is_sym_slot.assign(total_inc, 0);

    std::atomic<bool> failed_c{false};
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int64_t c = 0; c < nc; ++c) {
        if (failed_c.load(std::memory_order_relaxed)) continue;
        try {
            int64_t b = 0, e = 0;
            mesh.cell_faces.row_bounds(c, b, e);
            const Vec3 xp = mesh.cell(c);
            Mat3 m = Mat3::zero();

            for (int64_t k = b; k < e; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const int64_t p = mesh.faces.owner[sf];
                const int64_t n = mesh.faces.neighbor[sf];
                const int64_t nbr = (p == c) ? n : p;
                Vec3 dx;
                if (nbr >= 0) {
                    dx = mesh.cell(nbr) - xp;
                } else if (cache.face_bc_type[sf] == 4) {
                    continue;  // 2D empty face (plane strain eps_zz=0)
                } else if (cache.face_bc_type[sf] == 2) {
                    cache.is_sym_slot[sk] = 1;
                    const Vec3& nf_u = cache.face_normal[sf];
                    dx = nf_u * (2.0 * dot(mesh.fcenter(f) - xp, nf_u));
                } else {
                    dx = mesh.fcenter(f) - xp;
                }
                const double w = 1.0 / std::max(norm2(dx), 1e-30);
                m += Mat3::outer(dx, dx) * w;
            }
            const double tr = m.trace();
            const double tr3 = tr * tr * tr;
            if (std::abs(m.det()) < 1e-18 * tr3) {
                m += Mat3::identity() * (1e-12 * std::max(tr, 1.0));
            }
            const Mat3 m_inv = m.inv();

            for (int64_t k = b; k < e; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const int64_t p = mesh.faces.owner[sf];
                const int64_t n = mesh.faces.neighbor[sf];
                const int64_t nbr = (p == c) ? n : p;
                Vec3 dx;
                if (nbr >= 0) {
                    dx = mesh.cell(nbr) - xp;
                } else if (cache.face_bc_type[sf] == 4) {
                    continue;  // 2D empty face
                } else if (cache.is_sym_slot[sk]) {
                    const Vec3& nf_u = cache.face_normal[sf];
                    dx = nf_u * (2.0 * dot(mesh.fcenter(f) - xp, nf_u));
                } else {
                    dx = mesh.fcenter(f) - xp;
                }
                const double w = 1.0 / std::max(norm2(dx), 1e-30);
                cache.w_vec[sk] = m_inv * (dx * w);
            }
        } catch (...) {
            failed_c.store(true, std::memory_order_relaxed);
        }
    }
    if (failed_c.load()) {
        throw std::runtime_error("build_solid_wls_cache cell loop failed in OpenMP region");
    }

    // Per-owner Neumann fixed-point relaxation safeguard for skewed/sliver cut-cells.
    const int64_t n_nc = static_cast<int64_t>(cache.bnd_neumann_cells.size());
    std::atomic<bool> failed_nr{false};
    #pragma omp parallel for schedule(static) if (n_nc > 512)
    for (int64_t idx = 0; idx < n_nc; ++idx) {
        if (failed_nr.load(std::memory_order_relaxed)) continue;
        try {
            const int64_t c = cache.bnd_neumann_cells[static_cast<size_t>(idx)];
            int64_t b = 0, e = 0;
            mesh.cell_faces.row_bounds(c, b, e);
            double lip = 0.0;
            for (int64_t k = b; k < e; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                if (mesh.faces.neighbor[sf] < 0) {
                    const int32_t bct = cache.face_bc_type[sf];
                    if (bct == 0 || bct == 3) {
                        lip = std::max(lip, cache.face_dn_eff[sf] * norm(cache.w_vec[sk]));
                    }
                }
            }
            const double rel = (lip > 0.95) ? std::clamp(0.55 / lip, 0.05, 0.65) : 0.65;
            for (int64_t k = b; k < e; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const size_t sf = static_cast<size_t>(f);
                if (mesh.faces.neighbor[sf] < 0) {
                    const int32_t bct = cache.face_bc_type[sf];
                    if (bct == 0 || bct == 3) {
                        cache.face_neumann_relax[sf] = rel;
                    }
                }
            }
        } catch (...) {
            failed_nr.store(true, std::memory_order_relaxed);
        }
    }
    if (failed_nr.load()) {
        throw std::runtime_error("build_solid_wls_cache Neumann relax failed in OpenMP region");
    }
    return cache;
}

inline Mat3 compute_solid_grad_u_cell(
    int64_t c,
    const FvmMeshLayout& mesh,
    const SolidWlsCache& cache,
    const std::vector<Vec3>& u,
    const std::vector<Vec3>& face_u
) noexcept {
    int64_t b = 0, e = 0;
    mesh.cell_faces.row_bounds(c, b, e);
    const Vec3& up = u[static_cast<size_t>(c)];
    Mat3 g = Mat3::zero();
    for (int64_t k = b; k < e; ++k) {
        const size_t sk = static_cast<size_t>(k);
        const int64_t f = mesh.cell_faces.faces[sk];
        const size_t sf = static_cast<size_t>(f);
        const int64_t p = mesh.faces.owner[sf];
        const int64_t n = mesh.faces.neighbor[sf];
        const int64_t nbr = (p == c) ? n : p;
        Vec3 du;
        if (nbr >= 0) {
            du = u[static_cast<size_t>(nbr)] - up;
        } else if (cache.face_bc_type[sf] == 4) {
            continue;  // 2D empty face
        } else if (cache.is_sym_slot[sk]) {
            const Vec3& nf_u = cache.face_normal[sf];
            du = nf_u * (-2.0 * dot(up, nf_u));
        } else {
            du = face_u[sf] - up;
        }
        g += Mat3::outer(du, cache.w_vec[sk]);
    }
    return g;
}

inline void compute_solid_grad_u(
    const FvmMeshLayout& mesh,
    const SolidWlsCache& cache,
    const std::vector<Vec3>& u,
    const std::vector<Vec3>& face_u,
    std::vector<Mat3>& grad_out
) {
    const int64_t nc = mesh.n_cells;
    grad_out.resize(static_cast<size_t>(nc));
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int64_t c = 0; c < nc; ++c) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            grad_out[static_cast<size_t>(c)] = compute_solid_grad_u_cell(c, mesh, cache, u, face_u);
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("compute_solid_grad_u failed in OpenMP region");
    }
}

inline void compute_solid_grad_u_subset(
    const std::vector<int64_t>& cells,
    const FvmMeshLayout& mesh,
    const SolidWlsCache& cache,
    const std::vector<Vec3>& u,
    const std::vector<Vec3>& face_u,
    std::vector<Mat3>& grad_out
) {
    const int64_t m = static_cast<int64_t>(cells.size());
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (m > 512)
    for (int64_t i = 0; i < m; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const int64_t c = cells[static_cast<size_t>(i)];
            grad_out[static_cast<size_t>(c)] = compute_solid_grad_u_cell(c, mesh, cache, u, face_u);
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("compute_solid_grad_u_subset failed in OpenMP region");
    }
}

inline Mat3 compute_pk1_tangent(
    const Mat3& F,
    const Mat3& G_inv_t,
    double ln_j,
    const Mat3& S_svk,
    const Mat3& dF,
    const SolidMaterial& mat,
    int32_t material_model,
    double dT = 0.0
) noexcept {
    const double mu = mat.mu();
    const double lam = mat.lambda();
    if (material_model == SOLID_MAT_LINEAR_ELASTIC) {
        const Mat3 deps = dF.sym();
        return deps * (2.0 * mu) + Mat3::identity() * (lam * deps.trace());
    }
    if (material_model == SOLID_MAT_SVK) {
        const Mat3 dE = (dF.transpose() * F + F.transpose() * dF) * 0.5;
        const Mat3 dS = dE * (2.0 * mu) + Mat3::identity() * (lam * dE.trace());
        // S_svk already carries -beta_T * dT * I, so dF * S_svk includes -beta_T * dT * dF.
        return dF * S_svk + F * dS;
    }
    // Compressible Neo-Hookean: P(F) = s_th^2 * Pe(F / s_th) => dP[dF] = s_th * dPe[dF].
    // G_inv_t = Fe^{-T} and ln_j = ln(det(Fe)) for Fe = F / s_th.
    double g_ddot_df = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            g_ddot_df += G_inv_t(i, j) * dF(i, j);
        }
    }
    const Mat3 dG = (G_inv_t * dF.transpose() * G_inv_t) * (-1.0);
    const Mat3 dPe = dF * mu + dG * (lam * ln_j - mu) + G_inv_t * (lam * g_ddot_df);
    const double s_th = thermal_stretch(mat, dT);
    return (s_th == 1.0) ? dPe : (dPe * s_th);
}

inline double solid_max_abs_vec3(const std::vector<Vec3>& v) {
    const int64_t n = static_cast<int64_t>(v.size());
    if (n <= 0) return 0.0;
    constexpr int64_t kBlock = 1024;
    const int64_t nb = (n + kBlock - 1) / kBlock;
    std::vector<double> part(static_cast<size_t>(nb), 0.0);
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (nb > 8)
    for (int64_t b = 0; b < nb; ++b) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const int64_t i0 = b * kBlock;
            const int64_t i1 = std::min(n, i0 + kBlock);
            double mx = 0.0;
            for (int64_t i = i0; i < i1; ++i) {
                const Vec3& x = v[static_cast<size_t>(i)];
                mx = std::max(mx, std::max({std::abs(x.x), std::abs(x.y), std::abs(x.z)}));
            }
            part[static_cast<size_t>(b)] = mx;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("solid_max_abs_vec3 failed in OpenMP region");
    double mx = 0.0;
    for (double p : part) mx = std::max(mx, p);
    return mx;
}

inline double solid_vec3_l2(const std::vector<Vec3>& v) {
    const double s = deterministic_tree_reduce(static_cast<int64_t>(v.size()), [&](int64_t i) -> double {
        return norm2(v[static_cast<size_t>(i)]);
    });
    return std::isfinite(s) ? std::sqrt(std::max(0.0, s)) : std::numeric_limits<double>::quiet_NaN();
}

inline double solid_min_det_f(const std::vector<Mat3>& grad_u) {
    const int64_t n = static_cast<int64_t>(grad_u.size());
    if (n <= 0) return 1.0;
    constexpr int64_t kBlock = 1024;
    const int64_t nb = (n + kBlock - 1) / kBlock;
    std::vector<double> part(static_cast<size_t>(nb), std::numeric_limits<double>::infinity());
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (nb > 8)
    for (int64_t b = 0; b < nb; ++b) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const int64_t i0 = b * kBlock;
            const int64_t i1 = std::min(n, i0 + kBlock);
            double mj = std::numeric_limits<double>::infinity();
            for (int64_t i = i0; i < i1; ++i) {
                mj = std::min(mj, (Mat3::identity() + grad_u[static_cast<size_t>(i)]).det());
            }
            part[static_cast<size_t>(b)] = mj;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("solid_min_det_f failed in OpenMP region");
    double mj = std::numeric_limits<double>::infinity();
    for (double p : part) mj = std::min(mj, p);
    return mj;
}

struct SolidSolveStats {
    int32_t newton_iters = 0;
    int32_t linear_iters = 0;
    bool converged = false;
    double rel_res = 0.0;
    double min_det_F = 1.0;
    double max_sym_tang_err = 0.0;
};

struct SolidResidualWork {
    std::vector<Mat3> grad_u;
    std::vector<Mat3> stress;  // Cauchy (linear) or PK1 (SVK / Neo-Hookean)
    std::vector<Vec3> face_u;
    std::vector<Vec3> face_trac;
    std::vector<Vec3> res;
};

struct SolidTangentBase {
    std::vector<Mat3> F;
    std::vector<Mat3> G_inv_t;
    std::vector<double> ln_j;
    std::vector<Mat3> S_svk;
    std::vector<double> dT_scaled;
    std::vector<std::array<double, 81>> cell_ainv_nl;  // exact J_c(F_c)^{-1} per Neumann cell
    std::vector<Mat3> face_F_dir;  // base F_b = I + grad_b on Dirichlet boundary faces (consistent tangent)
    std::vector<Mat3> face_kp_inv;  // cached inverse of face_stiffness_tensor for bnd_neumann_faces
    std::vector<Mat3> face_householder;
    std::vector<double> block_max_dfu;

    double dT_at(size_t sc) const noexcept {
        return (sc < dT_scaled.size()) ? dT_scaled[sc] : 0.0;
    }

    Mat3 pk1_tangent_at(size_t sc, const Mat3& dF, const SolidMaterial& mat, int32_t material_model) const noexcept {
        const Mat3 empty_m{};
        return compute_pk1_tangent(
            F[sc],
            (material_model == SOLID_MAT_NEO_HOOKEAN) ? G_inv_t[sc] : empty_m,
            (material_model == SOLID_MAT_NEO_HOOKEAN) ? ln_j[sc] : 0.0,
            (material_model == SOLID_MAT_SVK) ? S_svk[sc] : empty_m,
            dF, mat, material_model, dT_at(sc)
        );
    }

    void prepare_static(const SolidWlsCache& cache, const SolidMaterial& mat) {
        const size_t n_nf = cache.bnd_neumann_faces.size();
        face_kp_inv.resize(n_nf);
        const double ke = mat.ke();
        const double mu = mat.mu();
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_nf > 512)
        for (int64_t i = 0; i < static_cast<int64_t>(n_nf); ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t sf = static_cast<size_t>(cache.bnd_neumann_faces[static_cast<size_t>(i)]);
                face_kp_inv[static_cast<size_t>(i)] = face_stiffness_tensor(cache.face_normal[sf], ke, mu).inv();
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) throw std::runtime_error("prepare_static kp_inv failed");

        const size_t nf = cache.face_normal.size();
        face_householder.resize(nf);
        std::atomic<bool> failed_h{false};
        #pragma omp parallel for schedule(static) if (nf > 2048)
        for (int64_t f = 0; f < static_cast<int64_t>(nf); ++f) {
            if (failed_h.load(std::memory_order_relaxed)) continue;
            try {
                const size_t sf = static_cast<size_t>(f);
                if (cache.face_bc_type[sf] == 2) {
                    face_householder[sf] = householder_reflection(cache.face_normal[sf]);
                }
            } catch (...) {
                failed_h.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_h.load()) throw std::runtime_error("prepare_static householder failed");
    }

    void update_nonlinear_state(
        int64_t nc,
        const std::vector<Mat3>& grad_u,
        const SolidMaterial& mat,
        int32_t material_model,
        const std::vector<double>* cell_dT = nullptr,
        double load_scale = 1.0
    ) {
        if (material_model == SOLID_MAT_LINEAR_ELASTIC) return;
        const size_t snc = static_cast<size_t>(nc);
        F.resize(snc);
        dT_scaled.assign(snc, 0.0);
        if (material_model == SOLID_MAT_SVK) {
            S_svk.resize(snc);
        } else {
            G_inv_t.resize(snc);
            ln_j.resize(snc);
        }
        const double mu = mat.mu();
        const double lam = mat.lambda();
        const double beta_t = mat.beta_T();
        const bool has_dt = (cell_dT != nullptr && cell_dT->size() >= snc && mat.alpha_T != 0.0 && load_scale != 0.0);
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (nc > 512)
        for (int64_t c = 0; c < nc; ++c) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t sc = static_cast<size_t>(c);
                const Mat3 fc = Mat3::identity() + grad_u[sc];
                const double dT_c = has_dt ? ((*cell_dT)[sc] * load_scale) : 0.0;
                F[sc] = fc;
                dT_scaled[sc] = dT_c;
                if (material_model == SOLID_MAT_SVK) {
                    const Mat3 e_gl = 0.5 * (fc.transpose() * fc - Mat3::identity());
                    const double th = (dT_c != 0.0) ? (beta_t * dT_c) : 0.0;
                    S_svk[sc] = (2.0 * mu) * e_gl + Mat3::identity() * (lam * e_gl.trace() - th);
                } else {
                    const double s_th = thermal_stretch(mat, dT_c);
                    const Mat3 fe = (s_th == 1.0) ? fc : (fc * (1.0 / s_th));
                    const double j_det = fe.det();
                    const double j_safe = (j_det > 1e-12) ? j_det : 1e-12;
                    ln_j[sc] = std::log(j_safe);
                    G_inv_t[sc] = fe.inv_transpose();
                }
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) throw std::runtime_error("update_nonlinear_state failed");
    }
};

inline double evaluate_solid_residual(
    const FvmMeshLayout& mesh,
    const SolidWlsCache& cache,
    const SolidMaterial& mat,
    const SolverSolidConfigC& cfg,
    const std::vector<double>& cell_dT,
    const std::vector<Vec3>& u_curr,
    const std::vector<Vec3>& u_old,
    const std::vector<Vec3>& v_old,
    const std::vector<Vec3>& a_old,
    SolidResidualWork& wk,
    const SolidTangentBase* tbase = nullptr
) {
    const int64_t nc = mesh.n_cells;
    const int64_t nf = mesh.n_faces;
    const bool finite_strain = (cfg.material_model != SOLID_MAT_LINEAR_ELASTIC);
    const double alpha_rc = (cfg.rhie_chow_alpha >= 0.0) ? cfg.rhie_chow_alpha : 0.5;
    const double ke = mat.ke();
    const double mu = mat.mu();

    wk.face_u.resize(static_cast<size_t>(nf));
    std::atomic<bool> failed_fu{false};
    #pragma omp parallel for schedule(static) if (nf > 2048)
    for (int64_t f = 0; f < nf; ++f) {
        if (failed_fu.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sf = static_cast<size_t>(f);
            const int64_t p = mesh.faces.owner[sf];
            const int64_t n = mesh.faces.neighbor[sf];
            if (n >= 0) {
                const double b_w = mesh.faces.beta[sf];
                wk.face_u[sf] = u_curr[static_cast<size_t>(p)] * (1.0 - b_w) +
                                u_curr[static_cast<size_t>(n)] * b_w;
            } else if (cache.face_bc_type[sf] == 1) {
                wk.face_u[sf] = cache.face_bc_val[sf];
            } else if (cache.face_bc_type[sf] == 2) {
                const Vec3& up = u_curr[static_cast<size_t>(p)];
                wk.face_u[sf] = up - cache.face_normal[sf] * dot(up, cache.face_normal[sf]);
            } else {
                wk.face_u[sf] = u_curr[static_cast<size_t>(p)];
            }
        } catch (...) {
            failed_fu.store(true, std::memory_order_relaxed);
        }
    }
    if (failed_fu.load()) throw std::runtime_error("evaluate_solid_residual face_u failed");

    compute_solid_grad_u(mesh, cache, u_curr, wk.face_u, wk.grad_u);
    wk.stress.resize(static_cast<size_t>(nc));

    // Boundary fixed-point update restricted strictly to Neumann/pressure faces & their owner cells.
    const int64_t n_nf = static_cast<int64_t>(cache.bnd_neumann_faces.size());
    const int64_t n_nc = static_cast<int64_t>(cache.bnd_neumann_cells.size());
    if (n_nf > 0) {
        const double u_inf = solid_max_abs_vec3(u_curr);
        const double tol_fp = std::min(1e-14, 1e-14 * std::max(u_inf, 1e-15));
        const int max_fp = finite_strain ? 80 : 40;
        constexpr int64_t kBlk = 512;
        const int64_t nblk = (n_nf + kBlk - 1) / kBlk;
        std::vector<double> blk_max(static_cast<size_t>(nblk), 0.0);

        auto eval_stress_cells = [&](const std::vector<int64_t>& cells) {
            const int64_t m = static_cast<int64_t>(cells.size());
            std::atomic<bool> fail_s{false};
            #pragma omp parallel for schedule(static) if (m > 512)
            for (int64_t i = 0; i < m; ++i) {
                if (fail_s.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t sc = static_cast<size_t>(cells[static_cast<size_t>(i)]);
                    wk.stress[sc] = finite_strain
                        ? compute_pk1_stress(Mat3::identity() + wk.grad_u[sc], mat, cfg.material_model, cell_dT[sc])
                        : compute_thermo_elastic_stress(wk.grad_u[sc], mat, cell_dT[sc]);
                } catch (...) {
                    fail_s.store(true, std::memory_order_relaxed);
                }
            }
            if (fail_s.load()) throw std::runtime_error("evaluate_solid_residual bnd stress failed");
        };

        for (int pass = 0; pass < max_fp; ++pass) {
            eval_stress_cells(cache.bnd_neumann_cells);
            std::atomic<bool> fail_b{false};
            #pragma omp parallel for schedule(static) if (nblk > 4)
            for (int64_t bi = 0; bi < nblk; ++bi) {
                if (fail_b.load(std::memory_order_relaxed)) continue;
                try {
                    const int64_t i0 = bi * kBlk;
                    const int64_t i1 = std::min(n_nf, i0 + kBlk);
                    double mx = 0.0;
                    for (int64_t idx = i0; idx < i1; ++idx) {
                        const size_t sidx = static_cast<size_t>(idx);
                        const int64_t f = cache.bnd_neumann_faces[sidx];
                        const size_t sf = static_cast<size_t>(f);
                        const int32_t bct = cache.face_bc_type[sf];
                        const int64_t p = mesh.faces.owner[sf];
                        const size_t sp = static_cast<size_t>(p);
                        const Vec3& nf_u = cache.face_normal[sf];
                        const Vec3 t_bc = (bct == 3) ? (nf_u * (-cache.face_bc_val[sf].x)) : cache.face_bc_val[sf];
                        const Mat3 kp_inv = (tbase && tbase->face_kp_inv.size() == static_cast<size_t>(n_nf))
                            ? tbase->face_kp_inv[sidx]
                            : face_stiffness_tensor(nf_u, ke, mu).inv();
                        const Vec3 dx = mesh.fcenter(f) - mesh.cell(p);
                        const double dn = cache.face_dn_eff[sf];
                        const double rel = cache.face_neumann_relax[sf];
                        const Vec3 t_p = wk.stress[sp] * nf_u;
                        const Vec3 target = u_curr[sp] + wk.grad_u[sp] * dx + (kp_inv * (t_bc - t_p)) * dn;
                        const Vec3 upd = wk.face_u[sf] * (1.0 - rel) + target * rel;
                        mx = std::max(mx, norm(upd - wk.face_u[sf]));
                        wk.face_u[sf] = upd;
                    }
                    blk_max[static_cast<size_t>(bi)] = mx;
                } catch (...) {
                    fail_b.store(true, std::memory_order_relaxed);
                }
            }
            if (fail_b.load()) throw std::runtime_error("evaluate_solid_residual bnd update failed");
            double max_dfu = 0.0;
            for (double bm : blk_max) max_dfu = std::max(max_dfu, bm);
            compute_solid_grad_u_subset(cache.bnd_neumann_cells, mesh, cache, u_curr, wk.face_u, wk.grad_u);
            if (max_dfu < tol_fp) break;
        }
        (void)n_nc;
    }

    std::atomic<bool> fail_st{false};
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int64_t c = 0; c < nc; ++c) {
        if (fail_st.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sc = static_cast<size_t>(c);
            wk.stress[sc] = finite_strain
                ? compute_pk1_stress(Mat3::identity() + wk.grad_u[sc], mat, cfg.material_model, cell_dT[sc])
                : compute_thermo_elastic_stress(wk.grad_u[sc], mat, cell_dT[sc]);
        } catch (...) {
            fail_st.store(true, std::memory_order_relaxed);
        }
    }
    if (fail_st.load()) throw std::runtime_error("evaluate_solid_residual stress failed");

    const double min_j = finite_strain ? solid_min_det_f(wk.grad_u) : 1.0;

    wk.face_trac.resize(static_cast<size_t>(nf));
    std::atomic<bool> fail_ft{false};
    #pragma omp parallel for schedule(static) if (nf > 2048)
    for (int64_t f = 0; f < nf; ++f) {
        if (fail_ft.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sf = static_cast<size_t>(f);
            const int64_t p = mesh.faces.owner[sf];
            const int64_t n = mesh.faces.neighbor[sf];
            const size_t sp = static_cast<size_t>(p);
            const Vec3& nf_u = cache.face_normal[sf];

            if (n >= 0) {
                const size_t sn = static_cast<size_t>(n);
                const double bw = mesh.faces.beta[sf];
                const double gw = 1.0 - bw;
                const Mat3 sig_f = wk.stress[sp] * gw + wk.stress[sn] * bw;
                const Mat3 grad_f = wk.grad_u[sp] * gw + wk.grad_u[sn] * bw;
                const double d_mag = cache.face_d_mag[sf];
                const Vec3& d_unit = cache.face_d_unit[sf];
                const Vec3 rc_diff = (u_curr[sn] - u_curr[sp]) / d_mag - grad_f * d_unit;
                const double tang_scale = cache.face_tang_scale[sf];
                const Mat3 nn = Mat3::outer(nf_u, nf_u);
                const Mat3 k_rc = nn * ke + (Mat3::identity() - nn) * (mu * tang_scale);
                wk.face_trac[sf] = sig_f * nf_u + (k_rc * rc_diff) * alpha_rc;
            } else {
                const int32_t bct = cache.face_bc_type[sf];
                if (bct == 4) {
                    wk.face_trac[sf] = {0.0, 0.0, 0.0};
                } else if (bct == 3) {
                    wk.face_trac[sf] = nf_u * (-cache.face_bc_val[sf].x);
                } else if (bct == 0) {
                    wk.face_trac[sf] = cache.face_bc_val[sf];
                } else if (bct == 2) {
                    const Mat3 r_h = (tbase && tbase->face_householder.size() == static_cast<size_t>(nf))
                        ? tbase->face_householder[sf]
                        : householder_reflection(nf_u);
                    const Mat3 sig_f = 0.5 * (wk.stress[sp] + r_h * wk.stress[sp] * r_h);
                    const Vec3 t_raw = sig_f * nf_u;
                    wk.face_trac[sf] = nf_u * dot(t_raw, nf_u);
                } else {
                    const double d_mag = cache.face_d_mag[sf];
                    const Vec3& d_unit = cache.face_d_unit[sf];
                    const Vec3 rc_diff = (cache.face_bc_val[sf] - u_curr[sp]) / d_mag - wk.grad_u[sp] * d_unit;
                    const Mat3 k_f = face_stiffness_tensor(nf_u, ke, mu);
                    wk.face_trac[sf] = wk.stress[sp] * nf_u + (k_f * rc_diff) * alpha_rc;
                }
            }
        } catch (...) {
            fail_ft.store(true, std::memory_order_relaxed);
        }
    }
    if (fail_ft.load()) throw std::runtime_error("evaluate_solid_residual face_trac failed");

    wk.res.resize(static_cast<size_t>(nc));
    const bool newmark = (cfg.transient_mode == SOLID_TRANSIENT_NEWMARK_BETA && cfg.dt > 0.0);
    constexpr double kBetaNm = 0.25;
    std::atomic<bool> fail_r{false};
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int64_t c = 0; c < nc; ++c) {
        if (fail_r.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sc = static_cast<size_t>(c);
            Vec3 rc{};
            int64_t b = 0, e = 0;
            mesh.cell_faces.row_bounds(c, b, e);
            for (int64_t k = b; k < e; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                rc += wk.face_trac[static_cast<size_t>(f)] * (sgn * mesh.faces.area_mag[static_cast<size_t>(f)]);
            }
            if (newmark) {
                const double dt = cfg.dt;
                const Vec3 a_new = (u_curr[sc] - u_old[sc] - v_old[sc] * dt) / (kBetaNm * dt * dt)
                                 - a_old[sc] * ((1.0 - 2.0 * kBetaNm) / (2.0 * kBetaNm));
                rc -= a_new * (mat.rho * mesh.volume[sc]);
            }
            wk.res[sc] = rc;
        } catch (...) {
            fail_r.store(true, std::memory_order_relaxed);
        }
    }
    if (fail_r.load()) throw std::runtime_error("evaluate_solid_residual cell sum failed");
    return min_j;
}

// Matrix-free exact analytical directional tangent operator: out = -dR(u_base)[dv].
inline void apply_solid_tangent_op(
    const FvmMeshLayout& mesh,
    const SolidWlsCache& cache,
    const SolidMaterial& mat,
    const SolverSolidConfigC& cfg,
    const SolidTangentBase& tbase,
    const std::vector<Vec3>& dv,
    SolidResidualWork& wk,
    std::vector<Vec3>& out,
    int max_fp_lin = 30
) {
    const int64_t nc = mesh.n_cells;
    const int64_t nf = mesh.n_faces;
    const bool finite_strain = (cfg.material_model != SOLID_MAT_LINEAR_ELASTIC);
    const double alpha_rc = (cfg.rhie_chow_alpha >= 0.0) ? cfg.rhie_chow_alpha : 0.5;
    const double ke = mat.ke();
    const double mu = mat.mu();

    wk.face_u.resize(static_cast<size_t>(nf));
    std::atomic<bool> fail_fu{false};
    #pragma omp parallel for schedule(static) if (nf > 2048)
    for (int64_t f = 0; f < nf; ++f) {
        if (fail_fu.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sf = static_cast<size_t>(f);
            const int64_t p = mesh.faces.owner[sf];
            const int64_t n = mesh.faces.neighbor[sf];
            if (n >= 0) {
                const double bw = mesh.faces.beta[sf];
                wk.face_u[sf] = dv[static_cast<size_t>(p)] * (1.0 - bw) + dv[static_cast<size_t>(n)] * bw;
            } else if (cache.face_bc_type[sf] == 1) {
                wk.face_u[sf] = {0.0, 0.0, 0.0};
            } else if (cache.face_bc_type[sf] == 2) {
                const Vec3& dp = dv[static_cast<size_t>(p)];
                wk.face_u[sf] = dp - cache.face_normal[sf] * dot(dp, cache.face_normal[sf]);
            } else {
                wk.face_u[sf] = dv[static_cast<size_t>(p)];
            }
        } catch (...) {
            fail_fu.store(true, std::memory_order_relaxed);
        }
    }
    if (fail_fu.load()) throw std::runtime_error("apply_solid_tangent_op face_u failed");

    compute_solid_grad_u(mesh, cache, dv, wk.face_u, wk.grad_u);
    wk.stress.resize(static_cast<size_t>(nc));

    const int64_t n_nf = static_cast<int64_t>(cache.bnd_neumann_faces.size());
    if (n_nf > 0 && max_fp_lin > 0) {
        const double dv_inf = solid_max_abs_vec3(dv);
        const double tol_fp = 1e-14 * std::max(dv_inf, 1e-15);
        constexpr int64_t kBlk = 512;
        const int64_t nblk = (n_nf + kBlk - 1) / kBlk;
        std::vector<double> blk_max(static_cast<size_t>(nblk), 0.0);

        for (int pass = 0; pass < max_fp_lin; ++pass) {
            const int64_t m = static_cast<int64_t>(cache.bnd_neumann_cells.size());
            std::atomic<bool> fail_bs{false};
            #pragma omp parallel for schedule(static) if (m > 512)
            for (int64_t i = 0; i < m; ++i) {
                if (fail_bs.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t sc = static_cast<size_t>(cache.bnd_neumann_cells[static_cast<size_t>(i)]);
                    if (finite_strain) {
                        const Mat3 empty_m{};
                        wk.stress[sc] = compute_pk1_tangent(
                            tbase.F[sc],
                            (cfg.material_model == SOLID_MAT_NEO_HOOKEAN) ? tbase.G_inv_t[sc] : empty_m,
                            (cfg.material_model == SOLID_MAT_NEO_HOOKEAN) ? tbase.ln_j[sc] : 0.0,
                            (cfg.material_model == SOLID_MAT_SVK) ? tbase.S_svk[sc] : empty_m,
                            wk.grad_u[sc], mat, cfg.material_model, tbase.dT_at(sc)
                        );
                    } else {
                        const Mat3 deps = wk.grad_u[sc].sym();
                        wk.stress[sc] = deps * (2.0 * mu) + Mat3::identity() * (mat.lambda() * deps.trace());
                    }
                } catch (...) {
                    fail_bs.store(true, std::memory_order_relaxed);
                }
            }
            if (fail_bs.load()) throw std::runtime_error("apply_solid_tangent_op bnd stress failed");

            std::atomic<bool> fail_bu{false};
            #pragma omp parallel for schedule(static) if (nblk > 4)
            for (int64_t bi = 0; bi < nblk; ++bi) {
                if (fail_bu.load(std::memory_order_relaxed)) continue;
                try {
                    const int64_t i0 = bi * kBlk;
                    const int64_t i1 = std::min(n_nf, i0 + kBlk);
                    double mx = 0.0;
                    for (int64_t idx = i0; idx < i1; ++idx) {
                        const size_t sidx = static_cast<size_t>(idx);
                        const int64_t f = cache.bnd_neumann_faces[sidx];
                        const size_t sf = static_cast<size_t>(f);
                        const int64_t p = mesh.faces.owner[sf];
                        const size_t sp = static_cast<size_t>(p);
                        const Vec3& nf_u = cache.face_normal[sf];
                        const Vec3 dx = mesh.fcenter(f) - mesh.cell(p);
                        const double dn = cache.face_dn_eff[sf];
                        const double rel = cache.face_neumann_relax[sf];
                        const Vec3 dt_p = wk.stress[sp] * nf_u;
                        const Vec3 target = dv[sp] + wk.grad_u[sp] * dx - (tbase.face_kp_inv[sidx] * dt_p) * dn;
                        const Vec3 upd = wk.face_u[sf] * (1.0 - rel) + target * rel;
                        mx = std::max(mx, norm(upd - wk.face_u[sf]));
                        wk.face_u[sf] = upd;
                    }
                    blk_max[static_cast<size_t>(bi)] = mx;
                } catch (...) {
                    fail_bu.store(true, std::memory_order_relaxed);
                }
            }
            if (fail_bu.load()) throw std::runtime_error("apply_solid_tangent_op bnd update failed");
            double max_dfu = 0.0;
            for (double bm : blk_max) max_dfu = std::max(max_dfu, bm);
            compute_solid_grad_u_subset(cache.bnd_neumann_cells, mesh, cache, dv, wk.face_u, wk.grad_u);
            if (max_dfu < tol_fp) break;
        }
    }

    std::atomic<bool> fail_st{false};
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int64_t c = 0; c < nc; ++c) {
        if (fail_st.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sc = static_cast<size_t>(c);
            if (finite_strain) {
                const Mat3 empty_m{};
                wk.stress[sc] = compute_pk1_tangent(
                    tbase.F[sc],
                    (cfg.material_model == SOLID_MAT_NEO_HOOKEAN) ? tbase.G_inv_t[sc] : empty_m,
                    (cfg.material_model == SOLID_MAT_NEO_HOOKEAN) ? tbase.ln_j[sc] : 0.0,
                    (cfg.material_model == SOLID_MAT_SVK) ? tbase.S_svk[sc] : empty_m,
                    wk.grad_u[sc], mat, cfg.material_model, tbase.dT_at(sc)
                );
            } else {
                const Mat3 deps = wk.grad_u[sc].sym();
                wk.stress[sc] = deps * (2.0 * mu) + Mat3::identity() * (mat.lambda() * deps.trace());
            }
        } catch (...) {
            fail_st.store(true, std::memory_order_relaxed);
        }
    }
    if (fail_st.load()) throw std::runtime_error("apply_solid_tangent_op stress failed");

    wk.face_trac.resize(static_cast<size_t>(nf));
    std::atomic<bool> fail_ft{false};
    #pragma omp parallel for schedule(static) if (nf > 2048)
    for (int64_t f = 0; f < nf; ++f) {
        if (fail_ft.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sf = static_cast<size_t>(f);
            const int64_t p = mesh.faces.owner[sf];
            const int64_t n = mesh.faces.neighbor[sf];
            const size_t sp = static_cast<size_t>(p);
            const Vec3& nf_u = cache.face_normal[sf];

            if (n >= 0) {
                const size_t sn = static_cast<size_t>(n);
                const double bw = mesh.faces.beta[sf];
                const double gw = 1.0 - bw;
                const Mat3 dsig_f = wk.stress[sp] * gw + wk.stress[sn] * bw;
                const Mat3 dgrad_f = wk.grad_u[sp] * gw + wk.grad_u[sn] * bw;
                const double dm = cache.face_d_mag[sf];
                const Vec3& d_unit = cache.face_d_unit[sf];
                const Vec3 rc = (dv[sn] - dv[sp]) / dm - dgrad_f * d_unit;
                const Mat3 nn = Mat3::outer(nf_u, nf_u);
                const Mat3 k_rc = nn * ke + (Mat3::identity() - nn) * (mu * cache.face_tang_scale[sf]);
                wk.face_trac[sf] = dsig_f * nf_u + (k_rc * rc) * alpha_rc;
            } else {
                const int32_t bct = cache.face_bc_type[sf];
                if (bct == 0 || bct == 3 || bct == 4) {
                    wk.face_trac[sf] = {0.0, 0.0, 0.0};
                } else if (bct == 2) {
                    const Mat3& r_h = tbase.face_householder[sf];
                    const Mat3 dsig_f = 0.5 * (wk.stress[sp] + r_h * wk.stress[sp] * r_h);
                    const Vec3 t_raw = dsig_f * nf_u;
                    wk.face_trac[sf] = nf_u * dot(t_raw, nf_u);
                } else {
                    const double dm = cache.face_d_mag[sf];
                    const Vec3& d_unit = cache.face_d_unit[sf];
                    const Vec3 rc = dv[sp] * (-1.0 / dm) - wk.grad_u[sp] * d_unit;
                    const Mat3 k_f = face_stiffness_tensor(nf_u, ke, mu);
                    wk.face_trac[sf] = wk.stress[sp] * nf_u + (k_f * rc) * alpha_rc;
                }
            }
        } catch (...) {
            fail_ft.store(true, std::memory_order_relaxed);
        }
    }
    if (fail_ft.load()) throw std::runtime_error("apply_solid_tangent_op face_trac failed");

    out.resize(static_cast<size_t>(nc));
    const bool newmark = (cfg.transient_mode == SOLID_TRANSIENT_NEWMARK_BETA && cfg.dt > 0.0);
    const double mass_coeff = newmark ? (mat.rho / (0.25 * cfg.dt * cfg.dt)) : 0.0;
    std::atomic<bool> fail_o{false};
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int64_t c = 0; c < nc; ++c) {
        if (fail_o.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sc = static_cast<size_t>(c);
            Vec3 rc{};
            int64_t b = 0, e = 0;
            mesh.cell_faces.row_bounds(c, b, e);
            for (int64_t k = b; k < e; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                rc += wk.face_trac[static_cast<size_t>(f)] * (sgn * mesh.faces.area_mag[static_cast<size_t>(f)]);
            }
            if (newmark) {
                rc -= dv[sc] * (mass_coeff * mesh.volume[sc]);
            }
            out[sc] = -rc;
        } catch (...) {
            fail_o.store(true, std::memory_order_relaxed);
        }
    }
    if (fail_o.load()) throw std::runtime_error("apply_solid_tangent_op cell sum failed");
}

// Compact OpenMP-safe exception-catching parallel-for helper (Rule 5).
template <typename BodyFn>
inline void solid_omp_for(int64_t n, int64_t threshold, const char* label, BodyFn&& body) {
    if (n <= 0) return;
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n > threshold)
    for (int64_t i = 0; i < n; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            body(i);
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error(label);
    }
}

#include "solid_fvm_nl.hpp"

// Exact 9x9 cell-local Neumann traction elimination (OpenFOAM tractionDisplacement form).
// Eliminates the diverging Neumann boundary fixed-point loop (spectral radius > 1 on 1-cell ribs)
// using anisotropic face stiffness K_p = ke*(n x n) + mu_b*(I - n x n) with conditioning ladder.
struct SolidNeumannEliminator {
    std::vector<int32_t> cell_nidx;
    std::vector<std::array<double, 81>> cell_ainv;
    std::vector<double> face_mub;

    static Vec3 kinv_apply(const Vec3& n_u, double mub, double ke, const Vec3& v) noexcept {
        const double vn = dot(n_u, v);
        return (v - n_u * vn) * (1.0 / mub) + n_u * (vn / ke);
    }

    static Mat3 apply_ainv(const std::array<double, 81>& inv, const Mat3& b) noexcept {
        const double bv[9] = {
            b(0, 0), b(0, 1), b(0, 2),
            b(1, 0), b(1, 1), b(1, 2),
            b(2, 0), b(2, 1), b(2, 2)
        };
        Mat3 out = Mat3::zero();
        for (int r = 0; r < 3; ++r) {
            for (int q = 0; q < 3; ++q) {
                const size_t row_off = static_cast<size_t>(3 * r + q) * 9;
                double s = 0.0;
                for (int j = 0; j < 9; ++j) s += inv[row_off + static_cast<size_t>(j)] * bv[j];
                out(r, q) = s;
            }
        }
        return out;
    }

    void build(const FvmMeshLayout& mesh, const SolidWlsCache& cache, const SolidMaterial& mat) {
        const int64_t nc = mesh.n_cells;
        const int64_t nf = mesh.n_faces;
        const double ke = mat.ke();
        const double mu = mat.mu();
        const double lam = mat.lambda();
        const double mub_ladder[4] = {mu, std::sqrt(mu * ke), 0.5 * (mu + ke), ke};

        const int64_t n_nc = static_cast<int64_t>(cache.bnd_neumann_cells.size());
        cell_nidx.assign(static_cast<size_t>(nc), -1);
        for (int64_t i = 0; i < n_nc; ++i) {
            cell_nidx[static_cast<size_t>(cache.bnd_neumann_cells[static_cast<size_t>(i)])] =
                static_cast<int32_t>(i);
        }
        cell_ainv.assign(static_cast<size_t>(n_nc), {});
        face_mub.assign(static_cast<size_t>(nf), mu);

        solid_omp_for(n_nc, 512, "SolidNeumannEliminator build failed", [&](int64_t ic) {
            const int64_t c = cache.bnd_neumann_cells[static_cast<size_t>(ic)];
            int64_t b = 0, e = 0;
            mesh.cell_faces.row_bounds(c, b, e);
            auto& out = cell_ainv[static_cast<size_t>(ic)];
            bool solved = false;
            for (int lvl = 0; lvl < 4; ++lvl) {
                const double mub = mub_ladder[lvl];
                double a[9][9] = {};
                for (int r = 0; r < 9; ++r) a[r][r] = 1.0;
                for (int64_t k = b; k < e; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[sk]);
                    if (mesh.faces.neighbor[sf] >= 0) continue;
                    const int32_t bct = cache.face_bc_type[sf];
                    if (bct != 0 && bct != 3) continue;
                    const Vec3& nfu = cache.face_normal[sf];
                    const Vec3& wv = cache.w_vec[sk];
                    const double dn = cache.face_dn_eff[sf];
                    const double w3[3] = {wv.x, wv.y, wv.z};
                    for (int r = 0; r < 3; ++r) {
                        for (int q = 0; q < 3; ++q) {
                            Mat3 E = Mat3::zero();
                            E(r, q) = 1.0;
                            const Mat3 se = E.sym() * (2.0 * mu) + Mat3::identity() * (lam * E.trace());
                            const Vec3 du = (E * nfu - kinv_apply(nfu, mub, ke, se * nfu)) * dn;
                            const double dv[3] = {du.x, du.y, du.z};
                            const int col_idx = 3 * r + q;
                            for (int rr = 0; rr < 3; ++rr) {
                                for (int cc = 0; cc < 3; ++cc) {
                                    a[3 * rr + cc][col_idx] -= dv[rr] * w3[cc];
                                }
                            }
                        }
                    }
                }
                double inv[9][9] = {};
                double frob = 0.0;
                const bool ok = nl_detail::invert_9x9(a, inv, 1e-10, &frob);
                if (ok && (frob < 40.0 || lvl == 3)) {
                    for (int r = 0; r < 9; ++r)
                        for (int j = 0; j < 9; ++j) out[static_cast<size_t>(r * 9 + j)] = inv[r][j];
                    for (int64_t k2 = b; k2 < e; ++k2) {
                        const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k2)]);
                        if (mesh.faces.neighbor[sf] < 0) face_mub[sf] = mub;
                    }
                    solved = true;
                    break;
                }
            }
            if (!solved) {
                for (int r = 0; r < 9; ++r)
                    for (int j = 0; j < 9; ++j) out[static_cast<size_t>(r * 9 + j)] = (r == j) ? 1.0 : 0.0;
            }
        });
    }

    // Build exact cell-local nonlinear Neumann tangent inverses J_c(F_c)^{-1} for consistent Newton.
    void build_tangent_nl(
        const FvmMeshLayout& mesh,
        const SolidWlsCache& cache,
        const SolidMaterial& mat,
        int32_t material_model,
        const std::vector<Mat3>& grad_u,
        SolidTangentBase& tbase,
        const std::vector<double>* cell_dT = nullptr,
        double load_scale = 1.0
    ) const {
        const int64_t n_nc = static_cast<int64_t>(cache.bnd_neumann_cells.size());
        const bool has_dt = (cell_dT != nullptr && cell_dT->size() >= static_cast<size_t>(mesh.n_cells) &&
                             mat.alpha_T != 0.0 && load_scale != 0.0);
        tbase.cell_ainv_nl.resize(static_cast<size_t>(n_nc));
        solid_omp_for(n_nc, 512, "SolidNeumannEliminator build_tangent_nl failed", [&](int64_t ic) {
            const int64_t c = cache.bnd_neumann_cells[static_cast<size_t>(ic)];
            const size_t sc = static_cast<size_t>(c);
            const Mat3 F_c = Mat3::identity() + grad_u[sc];
            const double dT_c = has_dt ? ((*cell_dT)[sc] * load_scale) : 0.0;
            double jac[9][9];
            double inv[9][9];
            nl_detail::assemble_cell_neumann_jacobian_nl(
                c, mesh, cache, face_mub, mat, material_model, F_c, jac, dT_c
            );
            auto& out = tbase.cell_ainv_nl[static_cast<size_t>(ic)];
            if (nl_detail::invert_9x9(jac, inv, 1e-12, nullptr)) {
                for (int r = 0; r < 9; ++r)
                    for (int j = 0; j < 9; ++j) out[static_cast<size_t>(r * 9 + j)] = inv[r][j];
            } else {
                out = cell_ainv[static_cast<size_t>(ic)];
            }
        });
    }

    // Store base boundary deformation gradients F_b on Dirichlet faces so the tangent of the
    // boundary PK1 traction P(I + grad_b) n is linearized at F_b (not at the owner-cell F).
    void build_dirichlet_face_state(
        const FvmMeshLayout& mesh,
        const SolidWlsCache& cache,
        const std::vector<Vec3>& d,
        const std::vector<Mat3>& grad_u,
        double load_scale,
        SolidTangentBase& tbase
    ) const {
        const int64_t nf = mesh.n_faces;
        tbase.face_F_dir.assign(static_cast<size_t>(nf), Mat3::identity());
        solid_omp_for(nf, 2048, "SolidNeumannEliminator dirichlet face state failed", [&](int64_t f) {
            const size_t sf = static_cast<size_t>(f);
            if (mesh.faces.neighbor[sf] >= 0) return;
            const int32_t bct = cache.face_bc_type[sf];
            if (bct == 0 || bct == 2 || bct == 3 || bct == 4) return;
            const size_t sp = static_cast<size_t>(mesh.faces.owner[sf]);
            const Vec3& nfu = cache.face_normal[sf];
            const Vec3 s = (cache.face_bc_val[sf] * load_scale - d[sp]) * (1.0 / cache.face_dn_eff[sf]);
            const Mat3 gbf = grad_u[sp] + Mat3::outer(s - grad_u[sp] * nfu, nfu);
            tbase.face_F_dir[sf] = Mat3::identity() + gbf;
        });
    }

    // Evaluate FVM residual (inc_bc=true) or exact consistent linearized action (inc_bc=false).
    // For finite-strain residuals (tbase==nullptr), solves the cell-local 9x9 nonlinear Neumann
    // equation Phi_c(G_c)=0 by damped Newton; for tangents (tbase!=nullptr), applies J_c(F_c)^{-1}.
    void eval_operator(
        const FvmMeshLayout& mesh,
        const SolidWlsCache& cache,
        const SolidMaterial& mat,
        const SolverSolidConfigC& cfg,
        const std::vector<double>& cell_dT,
        const std::vector<Vec3>& d,
        const std::vector<Vec3>& u_old,
        const std::vector<Vec3>& v_old,
        const std::vector<Vec3>& a_old,
        bool inc_bc,
        bool finite_strain,
        const SolidTangentBase* tbase,
        SolidResidualWork& wk,
        double* min_det_f_out = nullptr,
        double load_scale = 1.0
    ) const {
        const int64_t nc = mesh.n_cells;
        const int64_t nf = mesh.n_faces;
        const size_t snc = static_cast<size_t>(nc);
        const size_t snf = static_cast<size_t>(nf);
        const double ke = mat.ke();
        const double mu = mat.mu();
        const double beta_t = mat.beta_T();
        const double alpha_rc = (cfg.rhie_chow_alpha >= 0.0) ? cfg.rhie_chow_alpha : 0.5;
        const bool newmark = (cfg.transient_mode == SOLID_TRANSIENT_NEWMARK_BETA && cfg.dt > 0.0);
        constexpr double kBetaNm = 0.25;

        wk.grad_u.resize(snc);
        wk.stress.resize(snc);
        wk.face_trac.resize(snf);
        wk.res.resize(snc);

        const bool use_nl_res = finite_strain && (tbase == nullptr);
        const bool use_nl_tan = finite_strain && (tbase != nullptr);
        const bool has_nl_ainv = use_nl_tan && (tbase->cell_ainv_nl.size() == cell_ainv.size());
        std::atomic<bool> local_nl_fail{false};

        solid_omp_for(nc, 512, "SolidNeumannEliminator grad failed", [&](int64_t c) {
            const size_t sc = static_cast<size_t>(c);
            const Vec3 up = d[sc];
            int64_t b = 0, e = 0;
            mesh.cell_faces.row_bounds(c, b, e);
            Mat3 gb = Mat3::zero();
            for (int64_t k = b; k < e; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[sk]);
                const int64_t p = mesh.faces.owner[sf];
                const int64_t n = mesh.faces.neighbor[sf];
                const int64_t nb = (p == c) ? n : p;
                Vec3 du{};
                if (nb >= 0) {
                    du = d[static_cast<size_t>(nb)] - up;
                } else {
                    const int32_t bct = cache.face_bc_type[sf];
                    if (bct == 4) continue;
                    if (bct == 2) {
                        const Vec3& nfu = cache.face_normal[sf];
                        du = nfu * (-2.0 * dot(up, nfu));
                    } else if (bct == 1) {
                        du = (inc_bc ? cache.face_bc_val[sf] * load_scale : Vec3{}) - up;
                    } else if (inc_bc) {
                        const Vec3& nfu = cache.face_normal[sf];
                        const Vec3 t_bc = (bct == 3)
                            ? (nfu * (-cache.face_bc_val[sf].x * load_scale))
                            : (cache.face_bc_val[sf] * load_scale);
                        const Vec3 t_eff = finite_strain
                            ? t_bc
                            : (t_bc + nfu * (beta_t * cell_dT[sc] * load_scale));
                        du = kinv_apply(nfu, face_mub[sf], ke, t_eff) * cache.face_dn_eff[sf];
                    }
                }
                gb += Mat3::outer(du, cache.w_vec[sk]);
            }

            const int32_t ni = cell_nidx[sc];
            Mat3 gc;
            if (ni >= 0) {
                const size_t sni = static_cast<size_t>(ni);
                gc = apply_ainv(has_nl_ainv ? tbase->cell_ainv_nl[sni] : cell_ainv[sni], gb);
                if (use_nl_res) {
                    const double dT_c = cell_dT[sc] * load_scale;
                    if (!nl_detail::solve_cell_neumann_nl(
                            c, mesh, cache, face_mub, mat, cfg.material_model, gb, gc, dT_c)) {
                        local_nl_fail.store(true, std::memory_order_relaxed);
                    }
                }
            } else {
                gc = gb;
            }
            wk.grad_u[sc] = gc;

            if (use_nl_tan) {
                wk.stress[sc] = tbase->pk1_tangent_at(sc, gc, mat, cfg.material_model);
            } else if (use_nl_res) {
                wk.stress[sc] = compute_pk1_stress(
                    Mat3::identity() + gc, mat, cfg.material_model, cell_dT[sc] * load_scale
                );
            } else {
                const double dT_eff = inc_bc ? (cell_dT[sc] * load_scale) : 0.0;
                wk.stress[sc] = compute_thermo_elastic_stress(gc, mat, dT_eff);
            }
        });

        if (min_det_f_out) {
            *min_det_f_out = use_nl_res
                ? (local_nl_fail.load() ? -1.0 : solid_min_det_f(wk.grad_u))
                : 1.0;
        }

        solid_omp_for(nf, 2048, "SolidNeumannEliminator face_trac failed", [&](int64_t f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t p = mesh.faces.owner[sf];
            const int64_t n = mesh.faces.neighbor[sf];
            const size_t sp = static_cast<size_t>(p);
            const Vec3& nfu = cache.face_normal[sf];

            if (n >= 0) {
                const size_t sn = static_cast<size_t>(n);
                const double bw = std::clamp(mesh.faces.beta[sf], 0.0, 1.0);
                const double gw = 1.0 - bw;
                const Mat3 sig_f = wk.stress[sp] * gw + wk.stress[sn] * bw;
                const Mat3 grad_f = wk.grad_u[sp] * gw + wk.grad_u[sn] * bw;
                const Vec3 rc_diff = (d[sn] - d[sp]) * (1.0 / cache.face_d_mag[sf])
                                   - grad_f * cache.face_d_unit[sf];
                const Mat3 nn = Mat3::outer(nfu, nfu);
                const Mat3 k_rc = nn * ke + (Mat3::identity() - nn) * (mu * cache.face_tang_scale[sf]);
                wk.face_trac[sf] = sig_f * nfu + (k_rc * rc_diff) * alpha_rc;
            } else {
                const int32_t bct = cache.face_bc_type[sf];
                if (bct == 4) {
                    wk.face_trac[sf] = {0.0, 0.0, 0.0};
                } else if (bct == 3) {
                    wk.face_trac[sf] = inc_bc ? (nfu * (-cache.face_bc_val[sf].x * load_scale)) : Vec3{};
                } else if (bct == 0) {
                    wk.face_trac[sf] = inc_bc ? (cache.face_bc_val[sf] * load_scale) : Vec3{};
                } else if (bct == 2) {
                    const Mat3 r_h = (tbase && tbase->face_householder.size() == snf)
                        ? tbase->face_householder[sf]
                        : householder_reflection(nfu);
                    const Mat3 sig_f = 0.5 * (wk.stress[sp] + r_h * wk.stress[sp] * r_h);
                    const Vec3 t_raw = sig_f * nfu;
                    wk.face_trac[sf] = nfu * dot(t_raw, nfu);
                } else {
                    const Vec3 bcv = inc_bc ? (cache.face_bc_val[sf] * load_scale) : Vec3{};
                    const Vec3 s = (bcv - d[sp]) * (1.0 / cache.face_dn_eff[sf]);
                    const Mat3 gbf = wk.grad_u[sp] + Mat3::outer(s - wk.grad_u[sp] * nfu, nfu);
                    Mat3 sig_b;
                    if (use_nl_tan) {
                        sig_b = (tbase->face_F_dir.size() == snf)
                            ? nl_detail::pk1_tangent_from_f(
                                tbase->face_F_dir[sf], gbf, mat, cfg.material_model, tbase->dT_at(sp)
                              )
                            : tbase->pk1_tangent_at(sp, gbf, mat, cfg.material_model);
                    } else if (use_nl_res) {
                        sig_b = compute_pk1_stress(
                            Mat3::identity() + gbf, mat, cfg.material_model, cell_dT[sp] * load_scale
                        );
                    } else {
                        sig_b = compute_thermo_elastic_stress(
                            gbf, mat, inc_bc ? (cell_dT[sp] * load_scale) : 0.0
                        );
                    }
                    wk.face_trac[sf] = sig_b * nfu;
                }
            }
        });

        solid_omp_for(nc, 512, "SolidNeumannEliminator cell sum failed", [&](int64_t c) {
            const size_t sc = static_cast<size_t>(c);
            Vec3 rc{};
            int64_t b = 0, e = 0;
            mesh.cell_faces.row_bounds(c, b, e);
            for (int64_t k = b; k < e; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[sk]);
                if (mesh.faces.neighbor[sf] < 0 && cache.face_bc_type[sf] == 4) continue;
                rc += wk.face_trac[sf] * (static_cast<double>(mesh.cell_faces.signs[sk]) * mesh.faces.area_mag[sf]);
            }
            if (newmark) {
                const double dt = cfg.dt;
                if (inc_bc) {
                    const Vec3 a_new = (d[sc] - u_old[sc] - v_old[sc] * dt) / (kBetaNm * dt * dt)
                                     - a_old[sc] * ((1.0 - 2.0 * kBetaNm) / (2.0 * kBetaNm));
                    rc -= a_new * (mat.rho * mesh.volume[sc]);
                } else {
                    rc -= d[sc] * (mat.rho * mesh.volume[sc] / (kBetaNm * dt * dt));
                }
            }
            wk.res[sc] = rc;
        });
    }
};

// Isotropic compact ke-Laplacian AMG preconditioner (DiffFormAMG + short FP64 PCG polish).
// Running 2 PCG steps per FGMRES apply corrects FP32 coarse-grid drift cleanly while scaling
// across OpenMP threads with zero coarse dense-LU bottleneck.
struct SolidIsoAmgPrecond {
    int64_t nc_ = 0;
    std::vector<int> ptr_;
    std::vector<int> col_;
    std::vector<double> g_iso_;
    std::vector<double> s_iso_;
    linear::DiffFormAMG amg_;
    mutable linear::DiffFormAMG::Workspace wk_amg_;
    mutable std::vector<double> pb_, px_, pr_, pz_, pp_, pap_;

    void build(
        const FvmMeshLayout& mesh,
        const SolidWlsCache& cache,
        const SolidMaterial& mat,
        const SolverSolidConfigC& cfg
    ) {
        nc_ = mesh.n_cells;
        const size_t snc = static_cast<size_t>(nc_);
        const double ke = mat.ke();
        const bool newmark = (cfg.transient_mode == SOLID_TRANSIENT_NEWMARK_BETA && cfg.dt > 0.0);
        constexpr double kBetaNm = 0.25;

        std::vector<std::vector<int>> nbrs(snc);
        solid_omp_for(nc_, 1024, "SolidIsoAmgPrecond adjacency failed", [&](int64_t c) {
            const size_t sc = static_cast<size_t>(c);
            auto& row = nbrs[sc];
            int64_t b = 0, e = 0;
            mesh.cell_faces.row_bounds(c, b, e);
            row.reserve(static_cast<size_t>(std::max<int64_t>(0, e - b)));
            for (int64_t k = b; k < e; ++k) {
                const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)]);
                const int64_t nb = mesh.faces.neighbor[sf];
                if (nb < 0) continue;
                row.push_back(static_cast<int>((mesh.faces.owner[sf] == c) ? nb : mesh.faces.owner[sf]));
            }
            std::sort(row.begin(), row.end());
            row.erase(std::unique(row.begin(), row.end()), row.end());
        });

        ptr_.assign(snc + 1, 0);
        for (int64_t c = 0; c < nc_; ++c) {
            ptr_[static_cast<size_t>(c) + 1] =
                ptr_[static_cast<size_t>(c)] + static_cast<int>(nbrs[static_cast<size_t>(c)].size());
        }
        col_.resize(static_cast<size_t>(ptr_[snc]));
        g_iso_.assign(col_.size(), 0.0);
        s_iso_.assign(snc, 0.0);

        solid_omp_for(nc_, 1024, "SolidIsoAmgPrecond assembly failed", [&](int64_t c) {
            const size_t sc = static_cast<size_t>(c);
            const auto& row = nbrs[sc];
            const int r0 = ptr_[sc];
            const int r1 = ptr_[sc + 1];
            std::copy(row.begin(), row.end(), col_.data() + r0);
            int64_t b = 0, e = 0;
            mesh.cell_faces.row_bounds(c, b, e);
            for (int64_t k = b; k < e; ++k) {
                const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)]);
                const int64_t nb = mesh.faces.neighbor[sf];
                const double am = mesh.faces.area_mag[sf];
                if (nb >= 0) {
                    const int other = static_cast<int>((mesh.faces.owner[sf] == c) ? nb : mesh.faces.owner[sf]);
                    const int* it = std::lower_bound(col_.data() + r0, col_.data() + r1, other);
                    const double nd = std::max(
                        dot(cache.face_normal[sf], cache.face_d_unit[sf]) * cache.face_d_mag[sf],
                        0.05 * cache.face_d_mag[sf]
                    );
                    g_iso_[static_cast<size_t>(it - col_.data())] += ke * (am / nd);
                } else if (cache.face_bc_type[sf] == 1) {
                    s_iso_[sc] += ke * (am / cache.face_dn_eff[sf]);
                }
            }
            if (newmark) {
                s_iso_[sc] += mat.rho * mesh.volume[sc] / (kBetaNm * cfg.dt * cfg.dt);
            }
        });

        amg_ = linear::DiffFormAMG(static_cast<int>(nc_), ptr_, col_, g_iso_, s_iso_);
        amg_.prepare_workspace(wk_amg_);
        pb_.resize(snc);
        px_.resize(snc);
        pr_.resize(snc);
        pz_.resize(snc);
        pp_.resize(snc);
        pap_.resize(snc);
    }

    void mul_iso(const std::vector<double>& x, std::vector<double>& y) const {
        solid_omp_for(nc_, 1024, "SolidIsoAmgPrecond spmv failed", [&](int64_t i) {
            const size_t si = static_cast<size_t>(i);
            double s = s_iso_[si] * x[si];
            for (int k = ptr_[si]; k < ptr_[si + 1]; ++k) {
                const size_t sk = static_cast<size_t>(k);
                s += g_iso_[sk] * (x[si] - x[static_cast<size_t>(col_[sk])]);
            }
            y[si] = s;
        });
    }

    void apply(const std::vector<Vec3>& rhs, std::vector<Vec3>& sol, int max_pcg = 2, double tol_pcg = 0.05) const {
        const int64_t n = nc_;
        sol.assign(static_cast<size_t>(n), Vec3{});
        auto ddot = [&](const std::vector<double>& a, const std::vector<double>& b) -> double {
            return deterministic_tree_reduce(n, [&](int64_t i) -> double {
                const size_t si = static_cast<size_t>(i);
                return a[si] * b[si];
            });
        };
        for (int d = 0; d < 3; ++d) {
            solid_omp_for(n, 2048, "SolidIsoAmgPrecond pack failed", [&](int64_t c) {
                const size_t sc = static_cast<size_t>(c);
                pb_[sc] = vec3_comp(rhs[sc], d);
                px_[sc] = 0.0;
                pr_[sc] = pb_[sc];
            });
            const double bn = std::sqrt(ddot(pb_, pb_));
            if (!(bn > 0.0) || !std::isfinite(bn)) continue;
            amg_.apply_fp32_into(pr_, pz_, wk_amg_);
            std::copy(pz_.begin(), pz_.end(), pp_.begin());
            double rz = ddot(pr_, pz_);
            if (!std::isfinite(rz) || rz <= 0.0) continue;
            for (int it = 1; it <= max_pcg; ++it) {
                mul_iso(pp_, pap_);
                const double p_ap = ddot(pp_, pap_);
                if (!(p_ap > 0.0) || !std::isfinite(p_ap)) break;
                const double al = rz / p_ap;
                solid_omp_for(n, 2048, "SolidIsoAmgPrecond axpy failed", [&](int64_t i) {
                    const size_t si = static_cast<size_t>(i);
                    px_[si] += al * pp_[si];
                    pr_[si] -= al * pap_[si];
                });
                if (it == max_pcg || std::sqrt(ddot(pr_, pr_)) / bn <= tol_pcg) break;
                amg_.apply_fp32_into(pr_, pz_, wk_amg_);
                const double rzn = ddot(pr_, pz_);
                if (!std::isfinite(rzn) || rzn <= 0.0) break;
                const double bt = rzn / rz;
                solid_omp_for(n, 2048, "SolidIsoAmgPrecond dir failed", [&](int64_t i) {
                    const size_t si = static_cast<size_t>(i);
                    pp_[si] = pz_[si] + bt * pp_[si];
                });
                rz = rzn;
            }
            solid_omp_for(n, 2048, "SolidIsoAmgPrecond unpack failed", [&](int64_t c) {
                const size_t sc = static_cast<size_t>(c);
                vec3_comp(sol[sc], d) = px_[sc];
            });
        }
    }
};

// Right-preconditioned FGMRES(m) over Vec3 fields with deterministic tree reductions.
template <typename MatVecFn, typename PrecondFn>
inline std::pair<bool, int32_t> solve_solid_fgmres(
    int64_t nc,
    const std::vector<Vec3>& b,
    std::vector<Vec3>& x,
    MatVecFn&& matvec,
    PrecondFn&& precond,
    double tol_rel,
    int max_iters,
    int restart = 40
) {
    const size_t snc = static_cast<size_t>(nc);
    x.assign(snc, Vec3{});
    const double b_norm = solid_vec3_l2(b);
    if (!std::isfinite(b_norm) || b_norm <= 1e-30) {
        return {b_norm <= 1e-30, 0};
    }
    const double target = tol_rel * b_norm;
    const int m_cap = std::min(restart, std::max(1, max_iters));

    std::vector<std::vector<Vec3>> V(static_cast<size_t>(m_cap + 1), std::vector<Vec3>(snc));
    std::vector<std::vector<Vec3>> Z(static_cast<size_t>(m_cap), std::vector<Vec3>(snc));
    std::vector<double> H(static_cast<size_t>(m_cap + 1) * static_cast<size_t>(m_cap), 0.0);
    std::vector<double> g(static_cast<size_t>(m_cap + 1), 0.0);
    std::vector<double> cs(static_cast<size_t>(m_cap), 0.0);
    std::vector<double> sn(static_cast<size_t>(m_cap), 0.0);
    std::vector<Vec3> w(snc), ax(snc), r(b);
    auto h_at = [&](int row, int col) -> double& {
        return H[static_cast<size_t>(row) * static_cast<size_t>(m_cap) + static_cast<size_t>(col)];
    };

    double rnorm = b_norm;
    int total_iters = 0;
    bool converged = false;

    while (total_iters < max_iters) {
        const int m = std::min(m_cap, max_iters - total_iters);
        std::fill(H.begin(), H.end(), 0.0);
        std::fill(g.begin(), g.end(), 0.0);
        std::fill(cs.begin(), cs.end(), 0.0);
        std::fill(sn.begin(), sn.end(), 0.0);

        const double inv_rn = 1.0 / rnorm;
        std::atomic<bool> fail_v0{false};
        #pragma omp parallel for schedule(static) if (nc > 4096)
        for (int64_t i = 0; i < nc; ++i) {
            if (fail_v0.load(std::memory_order_relaxed)) continue;
            try {
                V[0][static_cast<size_t>(i)] = r[static_cast<size_t>(i)] * inv_rn;
            } catch (...) {
                fail_v0.store(true, std::memory_order_relaxed);
            }
        }
        if (fail_v0.load()) throw std::runtime_error("solve_solid_fgmres V0 failed");
        g[0] = rnorm;

        int k_done = 0;
        for (int k = 0; k < m; ++k) {
            precond(V[static_cast<size_t>(k)], Z[static_cast<size_t>(k)]);
            matvec(Z[static_cast<size_t>(k)], w);

            // MGS with Kahan-Parlett selective reorthogonalization ("twice is enough").
            const double w_norm0 = solid_vec3_l2(w);
            auto mgs_pass = [&]() {
                for (int j = 0; j <= k; ++j) {
                    const auto& vj = V[static_cast<size_t>(j)];
                    const double hij = deterministic_tree_reduce(nc, [&](int64_t i) -> double {
                        const size_t si = static_cast<size_t>(i);
                        return dot(w[si], vj[si]);
                    });
                    h_at(j, k) += hij;
                    std::atomic<bool> fail_ax{false};
                    #pragma omp parallel for schedule(static) if (nc > 4096)
                    for (int64_t i = 0; i < nc; ++i) {
                        if (fail_ax.load(std::memory_order_relaxed)) continue;
                        try {
                            w[static_cast<size_t>(i)] -= vj[static_cast<size_t>(i)] * hij;
                        } catch (...) {
                            fail_ax.store(true, std::memory_order_relaxed);
                        }
                    }
                    if (fail_ax.load()) throw std::runtime_error("solve_solid_fgmres orthog failed");
                }
            };
            mgs_pass();
            double h_next = solid_vec3_l2(w);
            if (h_next < 0.5 * w_norm0) {
                mgs_pass();
                h_next = solid_vec3_l2(w);
            }
            h_at(k + 1, k) = h_next;
            if (!std::isfinite(h_next)) break;
            if (h_next > 1e-300) {
                const double inv_h = 1.0 / h_next;
                auto& vk1 = V[static_cast<size_t>(k + 1)];
                std::atomic<bool> fail_vn{false};
                #pragma omp parallel for schedule(static) if (nc > 4096)
                for (int64_t i = 0; i < nc; ++i) {
                    if (fail_vn.load(std::memory_order_relaxed)) continue;
                    try {
                        vk1[static_cast<size_t>(i)] = w[static_cast<size_t>(i)] * inv_h;
                    } catch (...) {
                        fail_vn.store(true, std::memory_order_relaxed);
                    }
                }
                if (fail_vn.load()) throw std::runtime_error("solve_solid_fgmres norm failed");
            }

            for (int j = 0; j < k; ++j) {
                const double hj = h_at(j, k);
                const double hj1 = h_at(j + 1, k);
                h_at(j, k) = cs[static_cast<size_t>(j)] * hj + sn[static_cast<size_t>(j)] * hj1;
                h_at(j + 1, k) = -sn[static_cast<size_t>(j)] * hj + cs[static_cast<size_t>(j)] * hj1;
            }
            const double hk = h_at(k, k);
            const double hk1 = h_at(k + 1, k);
            const double denom = std::hypot(hk, hk1);
            if (denom < 1e-300) break;
            cs[static_cast<size_t>(k)] = hk / denom;
            sn[static_cast<size_t>(k)] = hk1 / denom;
            h_at(k, k) = denom;
            h_at(k + 1, k) = 0.0;
            g[static_cast<size_t>(k + 1)] = -sn[static_cast<size_t>(k)] * g[static_cast<size_t>(k)];
            g[static_cast<size_t>(k)] *= cs[static_cast<size_t>(k)];

            k_done = k + 1;
            ++total_iters;
            if (std::abs(g[static_cast<size_t>(k + 1)]) <= target) break;
        }

        if (k_done == 0) break;
        std::vector<double> y(static_cast<size_t>(k_done), 0.0);
        for (int i = k_done - 1; i >= 0; --i) {
            double s = g[static_cast<size_t>(i)];
            for (int j = i + 1; j < k_done; ++j) {
                s -= h_at(i, j) * y[static_cast<size_t>(j)];
            }
            const double diag = h_at(i, i);
            y[static_cast<size_t>(i)] = (std::abs(diag) > 1e-300) ? (s / diag) : 0.0;
        }

        for (int j = 0; j < k_done; ++j) {
            const double yj = y[static_cast<size_t>(j)];
            const auto& zj = Z[static_cast<size_t>(j)];
            std::atomic<bool> fail_upd{false};
            #pragma omp parallel for schedule(static) if (nc > 4096)
            for (int64_t i = 0; i < nc; ++i) {
                if (fail_upd.load(std::memory_order_relaxed)) continue;
                try {
                    x[static_cast<size_t>(i)] += zj[static_cast<size_t>(i)] * yj;
                } catch (...) {
                    fail_upd.store(true, std::memory_order_relaxed);
                }
            }
            if (fail_upd.load()) throw std::runtime_error("solve_solid_fgmres x update failed");
        }

        matvec(x, ax);
        std::atomic<bool> fail_res{false};
        #pragma omp parallel for schedule(static) if (nc > 4096)
        for (int64_t i = 0; i < nc; ++i) {
            if (fail_res.load(std::memory_order_relaxed)) continue;
            try {
                r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
            } catch (...) {
                fail_res.store(true, std::memory_order_relaxed);
            }
        }
        if (fail_res.load()) throw std::runtime_error("solve_solid_fgmres residual failed");
        const double new_rnorm = solid_vec3_l2(r);
        if (!std::isfinite(new_rnorm)) break;
        if (new_rnorm <= target) {
            converged = true;
            break;
        }
        if (new_rnorm >= 0.999999 * rnorm) break;
        rnorm = new_rnorm;
    }
    return {converged, total_iters};
}

inline SolidSolveStats solve_solid_fvm_system(
    const FvmMeshLayout& mesh,
    const SolidWlsCache& cache,
    const SolidMaterial& mat,
    const SolverSolidConfigC& cfg,
    const std::vector<double>& cell_dT,
    std::vector<Vec3>& u,
    std::vector<Vec3>& v,
    std::vector<Vec3>& a,
    std::vector<Mat3>& sigma_cauchy_out
) {
    SolidSolveStats stats;
    const int64_t nc = mesh.n_cells;
    const int ndof = static_cast<int>(3 * nc);
    const std::vector<Vec3> u_old = u;
    const std::vector<Vec3> v_old = v;
    const std::vector<Vec3> a_old = a;

    SolidTangentBase tbase;
    tbase.prepare_static(cache, mat);

    const int max_newton = (cfg.max_newton_iters > 0) ? cfg.max_newton_iters : 25;
    const int max_lin = (cfg.max_linear_iters > 0) ? cfg.max_linear_iters : 1000;
    const double tol = (cfg.tol_rel > 0.0) ? cfg.tol_rel : 1e-10;
    const bool finite_strain = (cfg.material_model != SOLID_MAT_LINEAR_ELASTIC);

    SolidResidualWork wk;
    SolidNeumannEliminator ne_elim;
    double min_j = 1.0;
    if (ndof <= 240) {
        min_j = evaluate_solid_residual(
            mesh, cache, mat, cfg, cell_dT, u, u_old, v_old, a_old, wk, &tbase
        );
    } else {
        ne_elim.build(mesh, cache, mat);
        ne_elim.eval_operator(
            mesh, cache, mat, cfg, cell_dT, u, u_old, v_old, a_old,
            true, finite_strain, nullptr, wk, &min_j
        );
    }
    double max_face_force = 0.0;
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        max_face_force = std::max(max_face_force, norm(wk.face_trac[sf]) * mesh.faces.area_mag[sf]);
    }
    const double r_abs_tol = std::max(1e-13, 1e-13 * max_face_force);
    const double r0 = solid_vec3_l2(wk.res);
    const double scale = (r0 > 1e-30) ? r0 : 1.0;
    stats.min_det_F = min_j;

    if (r0 <= r_abs_tol) {
        stats.converged = true;
        stats.rel_res = 0.0;
    } else if (ndof <= 240) {
        // Exact analytical dense Jacobian for small problems (zero coloring, zero FD noise).
        SolidResidualWork wk_t;
        std::vector<Vec3> e_vec(static_cast<size_t>(nc));
        std::vector<Vec3> col_out(static_cast<size_t>(nc));
        std::vector<double> mat_d(static_cast<size_t>(ndof) * static_cast<size_t>(ndof), 0.0);
        std::vector<double> rhs(static_cast<size_t>(ndof), 0.0);

        for (int iter = 1; iter <= max_newton; ++iter) {
            tbase.update_nonlinear_state(nc, wk.grad_u, mat, cfg.material_model, &cell_dT, 1.0);
            std::fill(mat_d.begin(), mat_d.end(), 0.0);
            for (int c = 0; c < static_cast<int>(nc); ++c) {
                for (int dir = 0; dir < 3; ++dir) {
                    std::fill(e_vec.begin(), e_vec.end(), Vec3{});
                    vec3_comp(e_vec[static_cast<size_t>(c)], dir) = 1.0;
                    apply_solid_tangent_op(mesh, cache, mat, cfg, tbase, e_vec, wk_t, col_out, 60);
                    const int jcol = 3 * c + dir;
                    for (int r = 0; r < static_cast<int>(nc); ++r) {
                        const Vec3& rv = col_out[static_cast<size_t>(r)];
                        mat_d[static_cast<size_t>(3 * r + 0) * ndof + jcol] = rv.x;
                        mat_d[static_cast<size_t>(3 * r + 1) * ndof + jcol] = rv.y;
                        mat_d[static_cast<size_t>(3 * r + 2) * ndof + jcol] = rv.z;
                    }
                }
            }
            for (int c = 0; c < static_cast<int>(nc); ++c) {
                rhs[static_cast<size_t>(3 * c + 0)] = wk.res[static_cast<size_t>(c)].x;
                rhs[static_cast<size_t>(3 * c + 1)] = wk.res[static_cast<size_t>(c)].y;
                rhs[static_cast<size_t>(3 * c + 2)] = wk.res[static_cast<size_t>(c)].z;
            }
            // Partial-pivoting dense solve.
            for (int k = 0; k < ndof; ++k) {
                int piv = k;
                double best = std::abs(mat_d[static_cast<size_t>(k) * ndof + k]);
                for (int i = k + 1; i < ndof; ++i) {
                    const double val = std::abs(mat_d[static_cast<size_t>(i) * ndof + k]);
                    if (val > best) { best = val; piv = i; }
                }
                if (best < 1e-24) {
                    mat_d[static_cast<size_t>(k) * ndof + k] += 1e-12;
                } else if (piv != k) {
                    for (int j = k; j < ndof; ++j) {
                        std::swap(mat_d[static_cast<size_t>(k) * ndof + j], mat_d[static_cast<size_t>(piv) * ndof + j]);
                    }
                    std::swap(rhs[static_cast<size_t>(k)], rhs[static_cast<size_t>(piv)]);
                }
                const double inv_d = 1.0 / mat_d[static_cast<size_t>(k) * ndof + k];
                for (int i = k + 1; i < ndof; ++i) {
                    const double fac = mat_d[static_cast<size_t>(i) * ndof + k] * inv_d;
                    for (int j = k + 1; j < ndof; ++j) {
                        mat_d[static_cast<size_t>(i) * ndof + j] -= fac * mat_d[static_cast<size_t>(k) * ndof + j];
                    }
                    rhs[static_cast<size_t>(i)] -= fac * rhs[static_cast<size_t>(k)];
                }
            }
            std::vector<double> du_flat(static_cast<size_t>(ndof), 0.0);
            for (int i = ndof - 1; i >= 0; --i) {
                double s = rhs[static_cast<size_t>(i)];
                for (int j = i + 1; j < ndof; ++j) {
                    s -= mat_d[static_cast<size_t>(i) * ndof + j] * du_flat[static_cast<size_t>(j)];
                }
                du_flat[static_cast<size_t>(i)] = s / mat_d[static_cast<size_t>(i) * ndof + i];
            }
            stats.linear_iters += 1;

            double step = 1.0;
            const double r_prev = solid_vec3_l2(wk.res);
            std::vector<Vec3> u_cand(static_cast<size_t>(nc));
            SolidResidualWork wk_cand;
            double cand_j = 1.0;
            double r_cand = r_prev;
            for (int ls = 0; ls < 12; ++ls) {
                for (int64_t c = 0; c < nc; ++c) {
                    const size_t sc = static_cast<size_t>(c);
                    u_cand[sc] = u[sc] + Vec3{
                        step * du_flat[3 * sc + 0],
                        step * du_flat[3 * sc + 1],
                        step * du_flat[3 * sc + 2]
                    };
                }
                cand_j = evaluate_solid_residual(
                    mesh, cache, mat, cfg, cell_dT, u_cand, u_old, v_old, a_old, wk_cand, &tbase
                );
                r_cand = solid_vec3_l2(wk_cand.res);
                if ((!finite_strain || cand_j > 0.0) && (r_cand < r_prev || r_cand <= 1e-12)) break;
                step *= 0.5;
            }
            u = std::move(u_cand);
            wk = std::move(wk_cand);
            stats.newton_iters = iter;
            stats.rel_res = r_cand / scale;
            stats.min_det_F = cand_j;
            if ((stats.rel_res <= tol || r_cand <= 1e-12) && (!finite_strain || cand_j > 0.0)) {
                stats.converged = true;
                break;
            }
        }
    } else {
        // Large 3D meshes: OpenMP 9x9 exact Neumann elimination + DiffFormAMG-PCG preconditioned FGMRES.
        SolidIsoAmgPrecond precond;
        precond.build(mesh, cache, mat, cfg);
        SolidResidualWork wk_t;
        std::vector<Vec3> du(static_cast<size_t>(nc));
        std::vector<Vec3> u_cand(static_cast<size_t>(nc));
        SolidResidualWork wk_cand;

        const bool newmark = (cfg.transient_mode == SOLID_TRANSIENT_NEWMARK_BETA && cfg.dt > 0.0);
        const int restart = (nc <= 65000) ? 180 : 80;

        auto run_newton_stage = [&](
            double lam,
            double stage_tol,
            int stage_max_it,
            bool abort_on_small_step,
            std::vector<Vec3>& u_stage,
            SolidResidualWork& wk_stage,
            double& stage_rel_out,
            double& stage_j_out
        ) -> bool {
            double cur_j = 1.0;
            ne_elim.eval_operator(
                mesh, cache, mat, cfg, cell_dT, u_stage, u_old, v_old, a_old,
                true, finite_strain, nullptr, wk_stage, &cur_j, lam
            );
            double r_prev = solid_vec3_l2(wk_stage.res);
            stage_rel_out = r_prev / scale;
            stage_j_out = cur_j;
            if (!std::isfinite(r_prev) || (finite_strain && cur_j <= 0.0)) {
                return false;
            }
            if (stage_rel_out <= stage_tol || r_prev <= 1e-12) {
                return true;
            }

            for (int iter = 1; iter <= stage_max_it; ++iter) {
                if (finite_strain) {
                    tbase.update_nonlinear_state(nc, wk_stage.grad_u, mat, cfg.material_model, &cell_dT, lam);
                    ne_elim.build_tangent_nl(
                        mesh, cache, mat, cfg.material_model, wk_stage.grad_u, tbase, &cell_dT, lam
                    );
                    ne_elim.build_dirichlet_face_state(mesh, cache, u_stage, wk_stage.grad_u, lam, tbase);
                }
                const double cur_rel = r_prev / scale;
                const double inner_tol = finite_strain
                    ? std::clamp(0.1 * cur_rel, std::max(1e-12, 0.05 * stage_tol), 1e-3)
                    : std::min(stage_tol, cur_rel > 0.0 ? (0.9 * stage_tol / cur_rel) : 1e-8);
                const int iters_this = std::max(1, max_lin);

                auto matvec = [&](const std::vector<Vec3>& vin, std::vector<Vec3>& vout) {
                    ne_elim.eval_operator(
                        mesh, cache, mat, cfg, cell_dT, vin, u_old, v_old, a_old,
                        false, finite_strain, finite_strain ? &tbase : nullptr, wk_t, nullptr, lam
                    );
                    vout.resize(static_cast<size_t>(nc));
                    solid_omp_for(nc, 2048, "solid tangent negate failed", [&](int64_t c) {
                        const size_t sc = static_cast<size_t>(c);
                        vout[sc] = wk_t.res[sc] * (-1.0);
                    });
                };
                auto apply_pre = [&](const std::vector<Vec3>& rin, std::vector<Vec3>& zout) {
                    precond.apply(rin, zout, 2, 0.05);
                };
                const auto [lin_ok, lin_its] = solve_solid_fgmres(
                    nc, wk_stage.res, du, matvec, apply_pre, inner_tol, iters_this, restart
                );
                (void)lin_ok;
                stats.linear_iters += lin_its;

                double step = 1.0;
                double cand_j = 1.0;
                double r_cand = r_prev;
                bool ls_ok = false;
                const int max_ls = finite_strain ? 16 : 4;
                for (int ls = 0; ls < max_ls; ++ls) {
                    solid_omp_for(nc, 4096, "solid line search update failed", [&](int64_t c) {
                        const size_t sc = static_cast<size_t>(c);
                        u_cand[sc] = u_stage[sc] + du[sc] * step;
                    });
                    ne_elim.eval_operator(
                        mesh, cache, mat, cfg, cell_dT, u_cand, u_old, v_old, a_old,
                        true, finite_strain, nullptr, wk_cand, &cand_j, lam
                    );
                    r_cand = solid_vec3_l2(wk_cand.res);
                    if ((!finite_strain || cand_j > 0.0) &&
                        std::isfinite(r_cand) && (r_cand < r_prev || r_cand <= 1e-12)) {
                        ls_ok = true;
                        break;
                    }
                    step *= 0.5;
                }

                ++stats.newton_iters;
                if (!ls_ok) {
                    stage_rel_out = r_prev / scale;
                    stage_j_out = cur_j;
                    return false;
                }
                u_stage.swap(u_cand);
                wk_stage = std::move(wk_cand);
                r_prev = r_cand;
                cur_j = cand_j;
                stage_rel_out = r_cand / scale;
                stage_j_out = cand_j;
                if ((stage_rel_out <= stage_tol || r_cand <= 1e-12) && (!finite_strain || cand_j > 0.0)) {
                    return true;
                }
                if (abort_on_small_step && finite_strain && step <= 0.125) {
                    return false;
                }
            }
            return false;
        };

        const bool u_is_zero = (solid_vec3_l2(u) <= 1e-30);
        double final_rel = r0 / scale;
        double final_j = min_j;
        bool ok = false;

        if (!finite_strain) {
            ok = run_newton_stage(1.0, tol, std::min(max_newton, 3), false, u, wk, final_rel, final_j);
        } else if (newmark) {
            ok = run_newton_stage(1.0, tol, max_newton, false, u, wk, final_rel, final_j);
        } else {
            // Fast direct full-load attempt; switch to adaptive continuation on severe nonlinearity.
            const std::vector<Vec3> u_start = u;
            ok = run_newton_stage(
                1.0, tol, std::min(max_newton, 12), u_is_zero, u, wk, final_rel, final_j
            );
            if (!ok && u_is_zero) {
                std::vector<Vec3> u_acc(static_cast<size_t>(nc), Vec3{});
                std::vector<Vec3> u_prev(static_cast<size_t>(nc), Vec3{});
                std::vector<Vec3> u_try(static_cast<size_t>(nc), Vec3{});
                SolidResidualWork wk_try;
                double lam = 0.0;
                double lam_prev = 0.0;
                double dlam = 0.2;
                bool has_prev = false;
                const int max_steps = 64;

                for (int ls_step = 0; ls_step < max_steps && lam < 1.0 - 1e-12; ++ls_step) {
                    const double lam_try = std::min(1.0, lam + dlam);
                    const bool is_final = (lam_try >= 1.0 - 1e-12);
                    if (has_prev && (lam - lam_prev) > 1e-12) {
                        const double ratio = (lam_try - lam) / (lam - lam_prev);
                        solid_omp_for(nc, 4096, "solid predictor update failed", [&](int64_t c) {
                            const size_t sc = static_cast<size_t>(c);
                            u_try[sc] = u_acc[sc] + (u_acc[sc] - u_prev[sc]) * ratio;
                        });
                    } else {
                        u_try = u_acc;
                    }
                    const double stage_tol = is_final ? tol : std::max(tol, 1e-5 * lam_try);
                    const int newt_before = stats.newton_iters;
                    double stage_rel = 1.0;
                    double stage_j = 1.0;
                    const bool step_ok = run_newton_stage(
                        lam_try, stage_tol, 15, false, u_try, wk_try, stage_rel, stage_j
                    );
                    if (!step_ok && has_prev) {
                        // Retry from unextrapolated state before halving load step.
                        u_try = u_acc;
                        const bool retry_ok = run_newton_stage(
                            lam_try, stage_tol, 15, false, u_try, wk_try, stage_rel, stage_j
                        );
                        if (!retry_ok) {
                            dlam *= 0.5;
                            if (dlam < 1e-3) break;
                            continue;
                        }
                    } else if (!step_ok) {
                        dlam *= 0.5;
                        if (dlam < 1e-3) break;
                        continue;
                    }

                    const int newt_used = stats.newton_iters - newt_before;
                    lam_prev = lam;
                    u_prev = u_acc;
                    lam = lam_try;
                    u_acc.swap(u_try);
                    wk = std::move(wk_try);
                    has_prev = true;
                    final_rel = stage_rel;
                    final_j = stage_j;
                    if (is_final) {
                        ok = (final_rel <= tol && final_j > 0.0);
                        break;
                    }
                    if (newt_used <= 4) {
                        dlam = std::min(0.5, dlam * 1.5);
                    } else if (newt_used >= 9) {
                        dlam *= 0.8;
                    }
                }
                if (has_prev) {
                    u = std::move(u_acc);
                } else {
                    u = u_start;
                }
            }
        }
        stats.rel_res = final_rel;
        stats.min_det_F = final_j;
        stats.converged = ok && (!finite_strain || final_j > 0.0);
    }

    if (cfg.transient_mode == SOLID_TRANSIENT_NEWMARK_BETA && cfg.dt > 0.0) {
        constexpr double kBetaNm = 0.25;
        constexpr double kGammaNm = 0.5;
        const double dt = cfg.dt;
        std::atomic<bool> fail_nm{false};
        #pragma omp parallel for schedule(static) if (nc > 1024)
        for (int64_t c = 0; c < nc; ++c) {
            if (fail_nm.load(std::memory_order_relaxed)) continue;
            try {
                const size_t sc = static_cast<size_t>(c);
                const Vec3 a_new = (u[sc] - u_old[sc] - v_old[sc] * dt) / (kBetaNm * dt * dt)
                                 - a_old[sc] * ((1.0 - 2.0 * kBetaNm) / (2.0 * kBetaNm));
                v[sc] = v_old[sc] + (a_old[sc] * (1.0 - kGammaNm) + a_new * kGammaNm) * dt;
                a[sc] = a_new;
            } catch (...) {
                fail_nm.store(true, std::memory_order_relaxed);
            }
        }
        if (fail_nm.load()) throw std::runtime_error("solid Newmark update failed");
    }

    sigma_cauchy_out.resize(static_cast<size_t>(nc));
    std::atomic<bool> fail_sig{false};
    #pragma omp parallel for schedule(static) if (nc > 1024)
    for (int64_t c = 0; c < nc; ++c) {
        if (fail_sig.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sc = static_cast<size_t>(c);
            if (finite_strain) {
                const Mat3 F = Mat3::identity() + wk.grad_u[sc];
                const double j_det = std::max(F.det(), 1e-12);
                sigma_cauchy_out[sc] = ((wk.stress[sc] * F.transpose()) * (1.0 / j_det)).sym();
            } else {
                sigma_cauchy_out[sc] = wk.stress[sc].sym();
            }
        } catch (...) {
            fail_sig.store(true, std::memory_order_relaxed);
        }
    }
    if (fail_sig.load()) throw std::runtime_error("solid Cauchy stress output failed");

    const int64_t nf = mesh.n_faces;
    constexpr int64_t kSBlk = 1024;
    const int64_t nsblk = (nf + kSBlk - 1) / kSBlk;
    std::vector<double> sym_part(static_cast<size_t>(nsblk), 0.0);
    std::atomic<bool> fail_sym{false};
    #pragma omp parallel for schedule(static) if (nsblk > 8)
    for (int64_t bi = 0; bi < nsblk; ++bi) {
        if (fail_sym.load(std::memory_order_relaxed)) continue;
        try {
            const int64_t f0 = bi * kSBlk;
            const int64_t f1 = std::min(nf, f0 + kSBlk);
            double mx = 0.0;
            for (int64_t f = f0; f < f1; ++f) {
                const size_t sf = static_cast<size_t>(f);
                if (mesh.faces.neighbor[sf] < 0 && cache.face_bc_type[sf] == 2) {
                    const Vec3& t = wk.face_trac[sf];
                    const Vec3& nf_u = cache.face_normal[sf];
                    const Vec3 t_tang = t - nf_u * dot(t, nf_u);
                    mx = std::max(mx, norm(t_tang) / std::max(norm(t), 1.0));
                }
            }
            sym_part[static_cast<size_t>(bi)] = mx;
        } catch (...) {
            fail_sym.store(true, std::memory_order_relaxed);
        }
    }
    if (fail_sym.load()) throw std::runtime_error("solid symmetry error reduction failed");
    double max_sym = 0.0;
    for (double p : sym_part) max_sym = std::max(max_sym, p);
    stats.max_sym_tang_err = max_sym;
    return stats;
}

}  // namespace cfd_solver::solid_fsi
