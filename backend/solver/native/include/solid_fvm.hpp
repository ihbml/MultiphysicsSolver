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

inline Mat3 compute_pk1_stress(const Mat3& F, const SolidMaterial& mat, int32_t material_model) noexcept {
    const double mu = mat.mu();
    const double lam = mat.lambda();
    if (material_model == SOLID_MAT_SVK) {
        const Mat3 e_gl = 0.5 * (F.transpose() * F - Mat3::identity());
        const Mat3 s = (2.0 * mu) * e_gl + Mat3::identity() * (lam * e_gl.trace());
        return F * s;
    }
    const double j_det = F.det();
    const double j_safe = (j_det > 1e-12) ? j_det : 1e-12;
    const Mat3 f_inv_t = F.inv_transpose();
    return mu * (F - f_inv_t) + (lam * std::log(j_safe)) * f_inv_t;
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
};

inline SolidWlsCache build_solid_wls_cache(
    const FvmMeshLayout& mesh,
    const int32_t* bc_type_face,
    const double* bc_val_face
) {
    SolidWlsCache cache;
    const size_t nf = static_cast<size_t>(mesh.n_faces);
    cache.face_normal.resize(nf);
    cache.face_bc_type.assign(nf, 0);
    cache.face_bc_val.assign(nf, Vec3{});

    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const double am = std::max(mesh.faces.area_mag[sf], 1e-30);
        cache.face_normal[sf] = mesh.farea(f) / am;
        if (mesh.faces.neighbor[sf] < 0) {
            const int64_t f_orig = mesh.faces.orig_face_id[sf];
            if (bc_type_face) cache.face_bc_type[sf] = bc_type_face[f_orig];
            if (bc_val_face) {
                cache.face_bc_val[sf] = {
                    bc_val_face[3 * f_orig + 0],
                    bc_val_face[3 * f_orig + 1],
                    bc_val_face[3 * f_orig + 2]
                };
            }
        }
    }

    const size_t total_inc = mesh.cell_faces.faces.size();
    cache.w_vec.assign(total_inc, Vec3{});
    cache.is_sym_slot.assign(total_inc, 0);

    for (int64_t c = 0; c < mesh.n_cells; ++c) {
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
                continue; // 2D empty face (plane strain eps_zz=0; for plane stress sigma_zz=0 use free traction bct=0 on z-faces)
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
        if (std::abs(m.det()) < 1e-24 * tr * tr * tr) {
            m += Mat3::identity() * (1e-14 * std::max(tr, 1.0));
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
                continue; // 2D empty face
            } else if (cache.is_sym_slot[sk]) {
                const Vec3& nf_u = cache.face_normal[sf];
                dx = nf_u * (2.0 * dot(mesh.fcenter(f) - xp, nf_u));
            } else {
                dx = mesh.fcenter(f) - xp;
            }
            const double w = 1.0 / std::max(norm2(dx), 1e-30);
            cache.w_vec[sk] = m_inv * (dx * w);
        }
    }
    return cache;
}

inline void compute_solid_grad_u(
    const FvmMeshLayout& mesh,
    const SolidWlsCache& cache,
    const std::vector<Vec3>& u,
    const std::vector<Vec3>& face_u,
    std::vector<Mat3>& grad_out
) {
    grad_out.assign(static_cast<size_t>(mesh.n_cells), Mat3::zero());
    for (int64_t c = 0; c < mesh.n_cells; ++c) {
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
                continue; // 2D empty face
            } else if (cache.is_sym_slot[sk]) {
                const Vec3& nf_u = cache.face_normal[sf];
                du = nf_u * (-2.0 * dot(up, nf_u));
            } else {
                du = face_u[sf] - up;
            }
            g += Mat3::outer(du, cache.w_vec[sk]);
        }
        grad_out[static_cast<size_t>(c)] = g;
    }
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
    std::vector<Mat3> stress; // Cauchy (linear) or PK1 (SVK / Neo-Hookean)
    std::vector<Vec3> face_u;
    std::vector<Vec3> face_trac;
    std::vector<Vec3> res;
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
    SolidResidualWork& wk
) {
    const int64_t nc = mesh.n_cells;
    const int64_t nf = mesh.n_faces;
    const bool finite_strain = (cfg.material_model != SOLID_MAT_LINEAR_ELASTIC);
    const double alpha_rc = (cfg.rhie_chow_alpha >= 0.0) ? cfg.rhie_chow_alpha : 0.5;

    wk.face_u.resize(static_cast<size_t>(nf));
    for (int64_t f = 0; f < nf; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t p = mesh.faces.owner[sf];
        const int64_t n = mesh.faces.neighbor[sf];
        if (n >= 0) {
            const double b_w = mesh.faces.beta[sf];
            wk.face_u[sf] = u_curr[static_cast<size_t>(p)] * (1.0 - b_w) + u_curr[static_cast<size_t>(n)] * b_w;
        } else if (cache.face_bc_type[sf] == 1) {
            wk.face_u[sf] = cache.face_bc_val[sf];
        } else if (cache.face_bc_type[sf] == 2) {
            const Vec3& up = u_curr[static_cast<size_t>(p)];
            wk.face_u[sf] = up - cache.face_normal[sf] * dot(up, cache.face_normal[sf]);
        } else {
            wk.face_u[sf] = u_curr[static_cast<size_t>(p)];
        }
    }

    compute_solid_grad_u(mesh, cache, u_curr, wk.face_u, wk.grad_u);
    wk.stress.resize(static_cast<size_t>(nc));

    // Fixed-point convergence of Neumann/Pressure boundary face displacements
    const int max_fp = finite_strain ? 80 : 40;
    for (int pass = 0; pass < max_fp; ++pass) {
        for (int64_t c = 0; c < nc; ++c) {
            const size_t sc = static_cast<size_t>(c);
            if (finite_strain) {
                wk.stress[sc] = compute_pk1_stress(Mat3::identity() + wk.grad_u[sc], mat, cfg.material_model);
            } else {
                wk.stress[sc] = compute_thermo_elastic_stress(wk.grad_u[sc], mat, cell_dT[sc]);
            }
        }
        double max_dfu = 0.0;
        for (int64_t f = 0; f < nf; ++f) {
            const size_t sf = static_cast<size_t>(f);
            if (mesh.faces.neighbor[sf] >= 0) continue;
            const int32_t bct = cache.face_bc_type[sf];
            if (bct == 4) continue; // 2D empty face
            if (bct != 0 && bct != 3) continue;
            const int64_t p = mesh.faces.owner[sf];
            const size_t sp = static_cast<size_t>(p);
            const Vec3& nf_u = cache.face_normal[sf];
            const Vec3 t_bc = (bct == 3) ? (nf_u * (-cache.face_bc_val[sf].x)) : cache.face_bc_val[sf];
            const Mat3 k_p = face_stiffness_tensor(nf_u, mat.ke(), mat.mu());
            const Vec3 dx = mesh.fcenter(f) - mesh.cell(p);
            const double dn = std::max(dot(dx, nf_u), 1e-12);
            const Vec3 t_p = wk.stress[sp] * nf_u;
            const Vec3 target = u_curr[sp] + wk.grad_u[sp] * dx + (k_p.inv() * (t_bc - t_p)) * dn;
            const Vec3 upd = wk.face_u[sf] * 0.35 + target * 0.65;
            max_dfu = std::max(max_dfu, norm(upd - wk.face_u[sf]));
            wk.face_u[sf] = upd;
        }
        compute_solid_grad_u(mesh, cache, u_curr, wk.face_u, wk.grad_u);
        if (max_dfu < 1e-14) break;
    }

    double min_j = 1.0;
    if (finite_strain) min_j = std::numeric_limits<double>::infinity();
    for (int64_t c = 0; c < nc; ++c) {
        const size_t sc = static_cast<size_t>(c);
        if (finite_strain) {
            const Mat3 F = Mat3::identity() + wk.grad_u[sc];
            min_j = std::min(min_j, F.det());
            wk.stress[sc] = compute_pk1_stress(F, mat, cfg.material_model);
        } else {
            wk.stress[sc] = compute_thermo_elastic_stress(wk.grad_u[sc], mat, cell_dT[sc]);
        }
    }

    wk.face_trac.resize(static_cast<size_t>(nf));
    for (int64_t f = 0; f < nf; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t p = mesh.faces.owner[sf];
        const int64_t n = mesh.faces.neighbor[sf];
        const size_t sp = static_cast<size_t>(p);
        const Vec3& nf_u = cache.face_normal[sf];
        const Mat3 k_f = face_stiffness_tensor(nf_u, mat.ke(), mat.mu());

        if (n >= 0) {
            const size_t sn = static_cast<size_t>(n);
            const double bw = mesh.faces.beta[sf];
            const double gw = 1.0 - bw;
            const Mat3 sig_f = wk.stress[sp] * gw + wk.stress[sn] * bw;
            const Mat3 grad_f = wk.grad_u[sp] * gw + wk.grad_u[sn] * bw;
            const Vec3 d = mesh.cell(n) - mesh.cell(p);
            const double d_mag = std::max(norm(d), 1e-15);
            const Vec3 rc_diff = (u_curr[sn] - u_curr[sp]) / d_mag - grad_f * (d / d_mag);
            const double tang_scale = std::clamp(mesh.faces.area_mag[sf] / (d_mag * d_mag), 0.01, 1.0);
            const Mat3 nn = Mat3::outer(nf_u, nf_u);
            const Mat3 k_rc = nn * mat.ke() + (Mat3::identity() - nn) * (mat.mu() * tang_scale);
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
                const Mat3 r_h = householder_reflection(nf_u);
                const Mat3 sig_f = 0.5 * (wk.stress[sp] + r_h * wk.stress[sp] * r_h);
                const Vec3 t_raw = sig_f * nf_u;
                wk.face_trac[sf] = nf_u * dot(t_raw, nf_u);
            } else {
                const Vec3 d = mesh.fcenter(f) - mesh.cell(p);
                const double d_mag = std::max(norm(d), 1e-15);
                const Vec3 rc_diff = (cache.face_bc_val[sf] - u_curr[sp]) / d_mag - wk.grad_u[sp] * (d / d_mag);
                wk.face_trac[sf] = wk.stress[sp] * nf_u + (k_f * rc_diff) * alpha_rc;
            }
        }
    }

    wk.res.assign(static_cast<size_t>(nc), Vec3{});
    const bool newmark = (cfg.transient_mode == SOLID_TRANSIENT_NEWMARK_BETA && cfg.dt > 0.0);
    constexpr double kBetaNm = 0.25;
    for (int64_t c = 0; c < nc; ++c) {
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
    }
    return min_j;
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
    const int nc = static_cast<int>(mesh.n_cells);
    const int ndof = 3 * nc;
    const std::vector<Vec3> u_old = u;
    const std::vector<Vec3> v_old = v;
    const std::vector<Vec3> a_old = a;

    // Build 2-ring cell adjacency and greedy distance-2 graph coloring
    std::vector<std::vector<int>> ring1(static_cast<size_t>(nc));
    for (int c = 0; c < nc; ++c) {
        int64_t b = 0, e = 0;
        mesh.cell_faces.row_bounds(c, b, e);
        auto& nb = ring1[static_cast<size_t>(c)];
        nb.push_back(c);
        for (int64_t k = b; k < e; ++k) {
            const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
            const int64_t p = mesh.faces.owner[static_cast<size_t>(f)];
            const int64_t q = mesh.faces.neighbor[static_cast<size_t>(f)];
            const int64_t o = (p == c) ? q : p;
            if (o >= 0) nb.push_back(static_cast<int>(o));
        }
        std::sort(nb.begin(), nb.end());
        nb.erase(std::unique(nb.begin(), nb.end()), nb.end());
    }
    std::vector<std::vector<int>> ring2(static_cast<size_t>(nc));
    for (int c = 0; c < nc; ++c) {
        auto& r2 = ring2[static_cast<size_t>(c)];
        for (int n1 : ring1[static_cast<size_t>(c)]) {
            for (int n2 : ring1[static_cast<size_t>(n1)]) r2.push_back(n2);
        }
        std::sort(r2.begin(), r2.end());
        r2.erase(std::unique(r2.begin(), r2.end()), r2.end());
    }

    std::vector<int> color(static_cast<size_t>(nc), -1);
    std::vector<int> forb;
    int n_colors = 0;
    for (int c = 0; c < nc; ++c) {
        forb.clear();
        for (int r : ring2[static_cast<size_t>(c)]) {
            for (int other : ring2[static_cast<size_t>(r)]) {
                if (other != c && color[static_cast<size_t>(other)] >= 0) {
                    forb.push_back(color[static_cast<size_t>(other)]);
                }
            }
        }
        std::sort(forb.begin(), forb.end());
        int cid = 0;
        for (int fc : forb) {
            if (fc == cid) ++cid;
            else if (fc > cid) break;
        }
        color[static_cast<size_t>(c)] = cid;
        n_colors = std::max(n_colors, cid + 1);
    }

    auto vec3_l2 = [](const std::vector<Vec3>& vec) {
        double s = 0.0;
        for (const auto& x : vec) s += norm2(x);
        return std::sqrt(s);
    };

    SolidResidualWork wk;
    double min_j = evaluate_solid_residual(mesh, cache, mat, cfg, cell_dT, u, u_old, v_old, a_old, wk);
    const double r0 = vec3_l2(wk.res);
    const double scale = (r0 > 1e-30) ? r0 : 1.0;
    stats.min_det_F = min_j;

    const int max_newton = (cfg.max_newton_iters > 0) ? cfg.max_newton_iters : 25;
    const int max_lin = (cfg.max_linear_iters > 0) ? cfg.max_linear_iters : 1000;
    const double tol = (cfg.tol_rel > 0.0) ? cfg.tol_rel : 1e-10;
    const bool finite_strain = (cfg.material_model != SOLID_MAT_LINEAR_ELASTIC);

    if (r0 <= 1e-13) {
        stats.converged = true;
        stats.rel_res = 0.0;
    } else {
        std::vector<std::pair<int, std::pair<int, double>>> trips;
        SolidResidualWork wp, wm;
        std::vector<Vec3> u_plus(static_cast<size_t>(nc)), u_minus(static_cast<size_t>(nc));

        for (int iter = 1; iter <= max_newton; ++iter) {
            trips.clear();
            const double eps = 1e-7;
            for (int col = 0; col < n_colors; ++col) {
                for (int dir = 0; dir < 3; ++dir) {
                    u_plus = u;
                    u_minus = u;
                    for (int c = 0; c < nc; ++c) {
                        if (color[static_cast<size_t>(c)] == col) {
                            vec3_comp(u_plus[static_cast<size_t>(c)], dir) += eps;
                            vec3_comp(u_minus[static_cast<size_t>(c)], dir) -= eps;
                        }
                    }
                    evaluate_solid_residual(mesh, cache, mat, cfg, cell_dT, u_plus, u_old, v_old, a_old, wp);
                    evaluate_solid_residual(mesh, cache, mat, cfg, cell_dT, u_minus, u_old, v_old, a_old, wm);

                    const double inv_2eps = 0.5 / eps;
                    for (int c = 0; c < nc; ++c) {
                        if (color[static_cast<size_t>(c)] != col) continue;
                        const int col_dof = 3 * c + dir;
                        for (int r : ring2[static_cast<size_t>(c)]) {
                            const Vec3 dr = (wp.res[static_cast<size_t>(r)] - wm.res[static_cast<size_t>(r)]) * (-inv_2eps);
                            for (int d = 0; d < 3; ++d) {
                                const double val = vec3_comp(dr, d);
                                if (std::abs(val) > 0.0) {
                                    trips.push_back({3 * r + d, {col_dof, val}});
                                }
                            }
                        }
                    }
                }
            }

            const linear::CSR<double> j_mat = linear::build_csr_from_triplets(ndof, trips, ndof);
            std::vector<double> rhs(static_cast<size_t>(ndof), 0.0);
            for (int c = 0; c < nc; ++c) {
                rhs[static_cast<size_t>(3 * c + 0)] = wk.res[static_cast<size_t>(c)].x;
                rhs[static_cast<size_t>(3 * c + 1)] = wk.res[static_cast<size_t>(c)].y;
                rhs[static_cast<size_t>(3 * c + 2)] = wk.res[static_cast<size_t>(c)].z;
            }

            std::vector<double> du_flat;
            if (ndof <= 240) {
                du_flat = linear::dense_solve(j_mat, rhs);
                stats.linear_iters += 1;
            } else {
                auto rep = linear::solve_bicgstab(j_mat, rhs, nullptr, 1e-13, max_lin);
                if (!rep.converged) {
                    rep = linear::solve_pressure_system(j_mat, rhs, 1, 1e-12, max_lin);
                }
                du_flat = std::move(rep.x);
                stats.linear_iters += rep.iterations;
            }

            double step = 1.0;
            const double r_prev = vec3_l2(wk.res);
            std::vector<Vec3> u_cand(static_cast<size_t>(nc));
            SolidResidualWork wk_cand;
            double cand_j = 1.0;
            double r_cand = r_prev;

            for (int ls = 0; ls < 12; ++ls) {
                for (int c = 0; c < nc; ++c) {
                    u_cand[static_cast<size_t>(c)] = u[static_cast<size_t>(c)] + Vec3{
                        step * du_flat[static_cast<size_t>(3 * c + 0)],
                        step * du_flat[static_cast<size_t>(3 * c + 1)],
                        step * du_flat[static_cast<size_t>(3 * c + 2)]
                    };
                }
                cand_j = evaluate_solid_residual(mesh, cache, mat, cfg, cell_dT, u_cand, u_old, v_old, a_old, wk_cand);
                r_cand = vec3_l2(wk_cand.res);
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
    }

    if (cfg.transient_mode == SOLID_TRANSIENT_NEWMARK_BETA && cfg.dt > 0.0) {
        constexpr double kBetaNm = 0.25;
        constexpr double kGammaNm = 0.5;
        const double dt = cfg.dt;
        for (int c = 0; c < nc; ++c) {
            const size_t sc = static_cast<size_t>(c);
            const Vec3 a_new = (u[sc] - u_old[sc] - v_old[sc] * dt) / (kBetaNm * dt * dt)
                             - a_old[sc] * ((1.0 - 2.0 * kBetaNm) / (2.0 * kBetaNm));
            v[sc] = v_old[sc] + (a_old[sc] * (1.0 - kGammaNm) + a_new * kGammaNm) * dt;
            a[sc] = a_new;
        }
    }

    sigma_cauchy_out.resize(static_cast<size_t>(nc));
    for (int c = 0; c < nc; ++c) {
        const size_t sc = static_cast<size_t>(c);
        if (finite_strain) {
            const Mat3 F = Mat3::identity() + wk.grad_u[sc];
            const double j_det = std::max(F.det(), 1e-12);
            sigma_cauchy_out[sc] = ((wk.stress[sc] * F.transpose()) * (1.0 / j_det)).sym();
        } else {
            sigma_cauchy_out[sc] = wk.stress[sc].sym();
        }
    }

    double max_sym = 0.0;
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        if (mesh.faces.neighbor[sf] < 0 && cache.face_bc_type[sf] == 2) {
            const Vec3& t = wk.face_trac[sf];
            const Vec3& nf_u = cache.face_normal[sf];
            const Vec3 t_tang = t - nf_u * dot(t, nf_u);
            max_sym = std::max(max_sym, norm(t_tang) / std::max(norm(t), 1.0));
        }
    }
    stats.max_sym_tang_err = max_sym;
    return stats;
}

}  // namespace cfd_solver::solid_fsi
