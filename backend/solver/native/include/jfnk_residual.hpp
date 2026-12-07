#pragma once

#include "coupled_assembly.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

template <typename Scalar>
inline double scalar_real(const Scalar& v) noexcept {
    if constexpr (std::is_same_v<Scalar, std::complex<double>>) return v.real();
    else if constexpr (std::is_same_v<Scalar, ops::Dual<double>>) return v.val;
    else return static_cast<double>(v);
}

struct WlsCellPrecomp {
    struct Mat3 { double m[3][3]{}; };
    std::vector<Mat3> g_inv_p;
    std::vector<Mat3> g_inv_u;
};

inline WlsCellPrecomp::Mat3 invert_3x3_reg(const double a_in[3][3]) noexcept {
    double a[3][3]{};
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) a[r][c] = a_in[r][c];
    }
    const double trace = std::abs(a[0][0]) + std::abs(a[1][1]) + std::abs(a[2][2]);
    const double reg = 1e-14 * std::max(trace, 1e-30);
    for (int i = 0; i < 3; ++i) a[i][i] += reg;

    WlsCellPrecomp::Mat3 inv;
    for (int i = 0; i < 3; ++i) inv.m[i][i] = 1.0;

    for (int k = 0; k < 3; ++k) {
        int piv = k;
        for (int i = k + 1; i < 3; ++i) {
            if (std::abs(a[i][k]) > std::abs(a[piv][k])) piv = i;
        }
        if (std::abs(a[piv][k]) < 1e-30) continue;
        if (piv != k) {
            for (int j = 0; j < 3; ++j) {
                std::swap(a[k][j], a[piv][j]);
                std::swap(inv.m[k][j], inv.m[piv][j]);
            }
        }
        const double id = 1.0 / a[k][k];
        for (int j = 0; j < 3; ++j) {
            a[k][j] *= id;
            inv.m[k][j] *= id;
        }
        for (int i = 0; i < 3; ++i) {
            if (i == k) continue;
            const double q = a[i][k];
            for (int j = 0; j < 3; ++j) {
                a[i][j] -= q * a[k][j];
                inv.m[i][j] -= q * inv.m[k][j];
            }
        }
    }
    return inv;
}

inline WlsCellPrecomp build_wls_precomp(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    bool body_force_active = false
) {
    WlsCellPrecomp out;
    const size_t nc = static_cast<size_t>(mesh.n_cells);
    out.g_inv_p.resize(nc);
    out.g_inv_u.resize(nc);

    for (int64_t i = 0; i < mesh.n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (region[si] != 0) continue;
        const Vec3 xi = mesh.cell(i);
        double ap[3][3]{};
        double au[3][3]{};

        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
            const size_t sf = static_cast<size_t>(f);
            const int64_t p = mesh.faces.owner[sf], n = mesh.faces.neighbor[sf];
            const int64_t other = (p == i) ? n : p;
            if (other >= 0) {
                if (region[static_cast<size_t>(other)] != 0) {
                    const Vec3 s = mesh.farea(f);
                    const double s2 = std::max(norm2(s), 1e-30);
                    const Vec3 df = mesh.fcenter(f) - xi;
                    const Vec3 dm = s * (2.0 * dot(df, s) / s2);
                    if (!body_force_active && norm2(dm) > 1e-30) {
                        const double wp = 1.0 / norm2(dm);
                        const double da[3]{dm.x, dm.y, dm.z};
                        for (int r = 0; r < 3; ++r)
                            for (int c = 0; c < 3; ++c) ap[r][c] += wp * da[r] * da[c];
                    }
                    if (norm2(df) > 1e-30) {
                        const double wu = 1.0 / norm2(df);
                        const double da[3]{df.x, df.y, df.z};
                        for (int r = 0; r < 3; ++r)
                            for (int c = 0; c < 3; ++c) au[r][c] += wu * da[r] * da[c];
                    }
                    continue;
                }
                const Vec3 d = mesh.cell(other) - xi;
                const double d2 = norm2(d);
                if (d2 <= 1e-30) continue;
                const double w = 1.0 / d2;
                const double da[3]{d.x, d.y, d.z};
                for (int r = 0; r < 3; ++r) {
                    for (int c = 0; c < 3; ++c) {
                        ap[r][c] += w * da[r] * da[c];
                        au[r][c] += w * da[r] * da[c];
                    }
                }
            } else {
                const int32_t pi = mesh.faces.patch_idx[sf];
                const int32_t bc = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                if (bc == BC_EMPTY) continue;
                const Vec3 s = mesh.farea(f);
                const double s2 = std::max(norm2(s), 1e-30);
                const Vec3 df = mesh.fcenter(f) - xi;
                const Vec3 dm = s * (2.0 * dot(df, s) / s2);

                const bool include_p = (bc == BC_OUTLET_PRESSURE) || !body_force_active;
                if (include_p) {
                    const Vec3 dp = (bc == BC_OUTLET_PRESSURE) ? df : dm;
                    if (norm2(dp) > 1e-30) {
                        const double wp = 1.0 / norm2(dp);
                        const double da[3]{dp.x, dp.y, dp.z};
                        for (int r = 0; r < 3; ++r)
                            for (int c = 0; c < 3; ++c) ap[r][c] += wp * da[r] * da[c];
                    }
                }
                const Vec3 du = (bc == BC_OUTLET_PRESSURE || bc == BC_SYMMETRY) ? dm : df;
                if (norm2(du) > 1e-30) {
                    const double wu = 1.0 / norm2(du);
                    const double da[3]{du.x, du.y, du.z};
                    for (int r = 0; r < 3; ++r)
                        for (int c = 0; c < 3; ++c) au[r][c] += wu * da[r] * da[c];
                }
            }
        }
        out.g_inv_p[si] = invert_3x3_reg(ap);
        out.g_inv_u[si] = invert_3x3_reg(au);
    }
    return out;
}

template <typename Scalar, typename BcEval>
inline std::vector<ops::Vec3T<Scalar>> compute_wls_grad_t(
    const FvmMeshLayout& mesh,
    const std::vector<WlsCellPrecomp::Mat3>& g_inv,
    const std::vector<Scalar>& field,
    const std::vector<int32_t>& region,
    BcEval&& bc_eval,
    ops::ScalarBcKind interface_bc = ops::ScalarBcKind::empty,
    double interface_val = 0.0
) {
    std::vector<ops::Vec3T<Scalar>> grad(static_cast<size_t>(mesh.n_cells));
    std::atomic<bool> failed{false};

    #pragma omp parallel for schedule(static) if (mesh.n_cells > 1024)
    for (int64_t i = 0; i < mesh.n_cells; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0) continue;
            const Vec3 xi = mesh.cell(i);
            const Scalar phi_i = field[si];
            Scalar b[3]{Scalar(0.0), Scalar(0.0), Scalar(0.0)};

            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const size_t sf = static_cast<size_t>(f);
                const int64_t p = mesh.faces.owner[sf], n = mesh.faces.neighbor[sf];
                const int64_t other = (p == i) ? n : p;
                Vec3 delta{};
                Scalar dv = Scalar(0.0);
                if (other >= 0) {
                    if (region[static_cast<size_t>(other)] != 0) {
                        if (interface_bc == ops::ScalarBcKind::dirichlet) {
                            delta = mesh.fcenter(f) - xi;
                            dv = Scalar(interface_val) - phi_i;
                        } else if (interface_bc == ops::ScalarBcKind::neumann_zero || interface_bc == ops::ScalarBcKind::symmetry) {
                            const Vec3 s = mesh.farea(f);
                            const double s2 = std::max(norm2(s), 1e-30);
                            const Vec3 df = mesh.fcenter(f) - xi;
                            delta = s * (2.0 * dot(df, s) / s2);
                            dv = Scalar(0.0);
                        } else {
                            continue;
                        }
                    } else {
                        delta = mesh.cell(other) - xi;
                        dv = field[static_cast<size_t>(other)] - phi_i;
                    }
                } else {
                    Scalar bc_v = phi_i;
                    const ops::ScalarBcKind kind = bc_eval(f, phi_i, bc_v);
                    if (kind == ops::ScalarBcKind::dirichlet) {
                        delta = mesh.fcenter(f) - xi;
                        dv = bc_v - phi_i;
                    } else if (kind == ops::ScalarBcKind::neumann_zero || kind == ops::ScalarBcKind::symmetry) {
                        const Vec3 s = mesh.farea(f);
                        const double s2 = std::max(norm2(s), 1e-30);
                        const Vec3 df = mesh.fcenter(f) - xi;
                        delta = s * (2.0 * dot(df, s) / s2);
                        dv = Scalar(0.0);
                    } else {
                        continue;
                    }
                }
                const double d2 = norm2(delta);
                if (d2 <= 1e-30) continue;
                const double w = 1.0 / d2;
                b[0] += dv * Scalar(w * delta.x);
                b[1] += dv * Scalar(w * delta.y);
                b[2] += dv * Scalar(w * delta.z);
            }
            const auto& gi = g_inv[si].m;
            grad[si] = ops::Vec3T<Scalar>{
                Scalar(gi[0][0]) * b[0] + Scalar(gi[0][1]) * b[1] + Scalar(gi[0][2]) * b[2],
                Scalar(gi[1][0]) * b[0] + Scalar(gi[1][1]) * b[1] + Scalar(gi[1][2]) * b[2],
                Scalar(gi[2][0]) * b[0] + Scalar(gi[2][1]) * b[1] + Scalar(gi[2][2]) * b[2],
            };
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("compute_wls_grad_t failed in OpenMP region");
    }
    return grad;
}

template <typename Scalar>
inline void evaluate_coupled_residual_t(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const WlsCellPrecomp& wls,
    const std::vector<int32_t>& region,
    const SolverConfigC& cfg,
    const std::vector<Scalar>& x_state,
    const std::vector<double>& d_mob_frozen,
    const PressureAnchorState& pa,
    std::vector<Scalar>& residual_out
) {
    const int64_t n_cells = mesh.n_cells;
    const bool use_nonorth = (cfg.enable_nonorth_corr != 0);
    const bool enable_mrf = (cfg.enable_mrf != 0);
    const Vec3 omega{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]};
    const Vec3 mrf_orig{cfg.mrf_origin[0], cfg.mrf_origin[1], cfg.mrf_origin[2]};

    std::vector<Scalar> ux(static_cast<size_t>(n_cells));
    std::vector<Scalar> uy(static_cast<size_t>(n_cells));
    std::vector<Scalar> uz(static_cast<size_t>(n_cells));
    std::vector<Scalar> pv(static_cast<size_t>(n_cells));
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        ux[si] = x_state[si * 4 + 0];
        uy[si] = x_state[si * 4 + 1];
        uz[si] = x_state[si * 4 + 2];
        pv[si] = x_state[si * 4 + 3];
    }

    const bool body_force_active = enable_mrf || (cfg.beta_thermal != 0.0);

    auto p_bc = [&](int64_t f, const Scalar& p_i, Scalar& ov) -> ops::ScalarBcKind {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi < 0) return ops::ScalarBcKind::internal;
        const auto& bc = pm.patches[static_cast<size_t>(pi)];
        if (bc.bc_type == BC_OUTLET_PRESSURE) {
            ov = Scalar(bc.p_val);
            return ops::ScalarBcKind::dirichlet;
        }
        if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
        if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
        if (body_force_active) return ops::ScalarBcKind::empty;
        ov = p_i;
        return ops::ScalarBcKind::neumann_zero;
    };
    auto u_bc = [&](int comp) {
        return [&, comp](int64_t f, const Scalar& u_i, Scalar& ov) -> ops::ScalarBcKind {
            const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
            if (pi < 0) return ops::ScalarBcKind::internal;
            const auto& bc = pm.patches[static_cast<size_t>(pi)];
            if (bc.bc_type == BC_INLET_VELOCITY || bc.bc_type == BC_MOVING_WALL || bc.bc_type == BC_WALL_NOSLIP) {
                double uw = (bc.bc_type == BC_WALL_NOSLIP) ? 0.0 : bc.u_val[comp];
                if (enable_mrf && bc.bc_type == BC_MOVING_WALL) {
                    const Vec3 u_rot = cross_vec(omega, mesh.fcenter(f) - mrf_orig);
                    uw += (comp == 0) ? u_rot.x : (comp == 1 ? u_rot.y : u_rot.z);
                }
                ov = Scalar(uw);
                return ops::ScalarBcKind::dirichlet;
            }
            if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
            if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
            ov = u_i;
            return ops::ScalarBcKind::neumann_zero;
        };
    };

    const ops::ScalarBcKind p_iface_bc = body_force_active ? ops::ScalarBcKind::empty : ops::ScalarBcKind::neumann_zero;
    const auto gp = compute_wls_grad_t<Scalar>(mesh, wls.g_inv_p, pv, region, p_bc, p_iface_bc);
    const auto gux = compute_wls_grad_t<Scalar>(mesh, wls.g_inv_u, ux, region, u_bc(0), ops::ScalarBcKind::dirichlet, 0.0);
    const auto guy = compute_wls_grad_t<Scalar>(mesh, wls.g_inv_u, uy, region, u_bc(1), ops::ScalarBcKind::dirichlet, 0.0);
    const auto guz = compute_wls_grad_t<Scalar>(mesh, wls.g_inv_u, uz, region, u_bc(2), ops::ScalarBcKind::dirichlet, 0.0);

    residual_out.assign(static_cast<size_t>(n_cells) * 4, Scalar(0.0));
    std::atomic<bool> failed{false};

    #pragma omp parallel for schedule(static) if (n_cells > 1024)
    for (int64_t i = 0; i < n_cells; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0) {
                for (int c = 0; c < 4; ++c) residual_out[si * 4 + c] = x_state[si * 4 + c];
                continue;
            }
            const double vol_i = std::max(mesh.volume[si], 1e-30);
            Scalar res[4]{Scalar(0.0), Scalar(0.0), Scalar(0.0), Scalar(0.0)};

            if (enable_mrf) {
                const Scalar ox = Scalar(cfg.rho * vol_i * omega.x);
                const Scalar oy = Scalar(cfg.rho * vol_i * omega.y);
                const Scalar oz = Scalar(cfg.rho * vol_i * omega.z);
                res[0] += oy * uz[si] - oz * uy[si];
                res[1] += oz * ux[si] - ox * uz[si];
                res[2] += ox * uy[si] - oy * ux[si];
            }

            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const double sign = static_cast<double>(mesh.cell_faces.signs[sk]);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;
                const Vec3 s_out = mesh.farea(f) * sign;
                const double alpha_f = mesh.faces.alpha[sf];
                const double s_arr[3]{s_out.x, s_out.y, s_out.z};

                if (other >= 0) {
                    const size_t so = static_cast<size_t>(other);
                    if (region[so] == 0) {
                        const double beta_pn = mesh.faces.beta[sf];
                        const double w_other = (pn == i) ? beta_pn : (1.0 - beta_pn);
                        const double w_self = 1.0 - w_other;
                        const double d_f = (1.0 - beta_pn) * d_mob_frozen[static_cast<size_t>(pn)]
                                         + beta_pn * d_mob_frozen[static_cast<size_t>(nb)];
                        const double rc_cond = cfg.rho * d_f * alpha_f;

                        const ops::Vec3T<Scalar> u_self{ux[si], uy[si], uz[si]};
                        const ops::Vec3T<Scalar> u_oth{ux[so], uy[so], uz[so]};
                        ops::Vec3T<Scalar> u_face = u_self * Scalar(w_self) + u_oth * Scalar(w_other);
                        if (use_nonorth && mesh.is_corrected(f)) {
                            const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                            const Vec3 skew_v{mesh.corr.skew_x[cidx], mesh.corr.skew_y[cidx], mesh.corr.skew_z[cidx]};
                            const auto g_ux_f = gux[static_cast<size_t>(pn)] * Scalar(1.0 - beta_pn) + gux[static_cast<size_t>(nb)] * Scalar(beta_pn);
                            const auto g_uy_f = guy[static_cast<size_t>(pn)] * Scalar(1.0 - beta_pn) + guy[static_cast<size_t>(nb)] * Scalar(beta_pn);
                            const auto g_uz_f = guz[static_cast<size_t>(pn)] * Scalar(1.0 - beta_pn) + guz[static_cast<size_t>(nb)] * Scalar(beta_pn);
                            u_face.x += ops::dot_t(g_ux_f, ops::Vec3T<Scalar>(skew_v));
                            u_face.y += ops::dot_t(g_uy_f, ops::Vec3T<Scalar>(skew_v));
                            u_face.z += ops::dot_t(g_uz_f, ops::Vec3T<Scalar>(skew_v));
                        }
                        const ops::Vec3T<Scalar> gp_bar = gp[static_cast<size_t>(pn)] * Scalar(1.0 - beta_pn)
                                                        + gp[static_cast<size_t>(nb)] * Scalar(beta_pn);
                        const Vec3 d_vec = mesh.fdelta(f) * sign;
                        const Scalar rc_corr = Scalar(rc_cond) * ((pv[so] - pv[si]) - ops::dot_t(gp_bar, ops::Vec3T<Scalar>(d_vec)));
                        const Scalar m_dot_abs = Scalar(cfg.rho) * ops::dot_t(u_face, ops::Vec3T<Scalar>(s_out)) - rc_corr;
                        Scalar m_dot_rel = m_dot_abs;
                        if (enable_mrf) {
                            const Vec3 uf = cross_vec(omega, mesh.fcenter(f) - mrf_orig);
                            m_dot_rel -= Scalar(cfg.rho * dot(uf, s_out));
                        }
                        res[3] += m_dot_abs;

                        const Scalar p_f = pv[si] * Scalar(w_self) + pv[so] * Scalar(w_other);
                        const Scalar* u_self_c[3]{&ux[si], &uy[si], &uz[si]};
                        const Scalar* u_oth_c[3]{&ux[so], &uy[so], &uz[so]};
                        const Scalar uf_c[3]{u_face.x, u_face.y, u_face.z};
                        const std::vector<ops::Vec3T<Scalar>>* gu_arr[3]{&gux, &guy, &guz};
                        for (int c = 0; c < 3; ++c) {
                            Scalar nonorth_f = Scalar(0.0);
                            if (use_nonorth && mesh.is_corrected(f)) {
                                const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                                const Vec3 kcorr = Vec3{mesh.corr.kx[cidx], mesh.corr.ky[cidx], mesh.corr.kz[cidx]} * sign;
                                const auto gf = (*gu_arr[c])[static_cast<size_t>(pn)] * Scalar(1.0 - beta_pn)
                                              + (*gu_arr[c])[static_cast<size_t>(nb)] * Scalar(beta_pn);
                                nonorth_f = Scalar(cfg.mu) * ops::dot_t(gf, ops::Vec3T<Scalar>(kcorr));
                            }
                            const Scalar diff_f = Scalar(cfg.mu * alpha_f) * (*u_self_c[c] - *u_oth_c[c]) - nonorth_f;
                            res[c] += m_dot_rel * uf_c[c] + diff_f + p_f * Scalar(s_arr[c]);
                        }
                    } else {
                        const Scalar diff = Scalar(cfg.mu * fluid_solid_wall_alpha(mesh, f, i, sign));
                        res[0] += diff * ux[si] + pv[si] * Scalar(s_arr[0]);
                        res[1] += diff * uy[si] + pv[si] * Scalar(s_arr[1]);
                        res[2] += diff * uz[si] + pv[si] * Scalar(s_arr[2]);
                    }
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    const auto& bc = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)] : SolverPatchBcC{};
                    if (pi >= 0 && bc.bc_type == BC_EMPTY) continue;
                    const double diff = cfg.mu * alpha_f;
                    const Vec3 dfb = mesh.fcenter(f) - mesh.cell(i);
                    const Scalar p_wall = body_force_active
                        ? (pv[si] + ops::dot_t(gp[si], ops::Vec3T<Scalar>(dfb)))
                        : pv[si];

                    if (pi >= 0 && bc.bc_type == BC_INLET_VELOCITY) {
                        const Vec3 ub{bc.u_val[0], bc.u_val[1], bc.u_val[2]};
                        const double m_abs = cfg.rho * dot(ub, s_out);
                        double m_rel = m_abs;
                        if (enable_mrf) m_rel -= cfg.rho * dot(cross_vec(omega, mesh.fcenter(f) - mrf_orig), s_out);
                        const double uba[3]{ub.x, ub.y, ub.z};
                        const Scalar uc[3]{ux[si], uy[si], uz[si]};
                        for (int c = 0; c < 3; ++c) {
                            res[c] += Scalar(diff) * (uc[c] - Scalar(uba[c])) + Scalar(m_rel * uba[c]) + p_wall * Scalar(s_arr[c]);
                        }
                        res[3] += Scalar(m_abs);
                    } else if (pi < 0 || bc.bc_type == BC_WALL_NOSLIP || bc.bc_type == BC_MOVING_WALL) {
                        Vec3 uw{0.0, 0.0, 0.0};
                        if (pi >= 0 && bc.bc_type == BC_MOVING_WALL) {
                            uw = Vec3{bc.u_val[0], bc.u_val[1], bc.u_val[2]};
                            if (enable_mrf) uw += cross_vec(omega, mesh.fcenter(f) - mrf_orig);
                        }
                        const double uwa[3]{uw.x, uw.y, uw.z};
                        const Scalar uc[3]{ux[si], uy[si], uz[si]};
                        for (int c = 0; c < 3; ++c) {
                            res[c] += Scalar(diff) * (uc[c] - Scalar(uwa[c])) + p_wall * Scalar(s_arr[c]);
                        }
                        res[3] += Scalar(cfg.rho * dot(uw, s_out));
                    } else if (bc.bc_type == BC_OUTLET_PRESSURE) {
                        const ops::Vec3T<Scalar> u_p{ux[si], uy[si], uz[si]};
                        const double rc_cond = cfg.rho * d_mob_frozen[si] * alpha_f;
                        const Scalar rc_corr = Scalar(rc_cond) * ((Scalar(bc.p_val) - pv[si]) - ops::dot_t(gp[si], ops::Vec3T<Scalar>(dfb)));
                        const Scalar m_abs = Scalar(cfg.rho) * ops::dot_t(u_p, ops::Vec3T<Scalar>(s_out)) - rc_corr;
                        Scalar m_rel = m_abs;
                        if (enable_mrf) m_rel -= Scalar(cfg.rho * dot(cross_vec(omega, mesh.fcenter(f) - mrf_orig), s_out));
                        const bool out_pos = scalar_real(m_rel) >= 0.0;
                        const Scalar uc[3]{ux[si], uy[si], uz[si]};
                        for (int c = 0; c < 3; ++c) {
                            res[c] += (out_pos ? m_rel * uc[c] : Scalar(0.0)) + Scalar(bc.p_val * s_arr[c]);
                        }
                        res[3] += m_abs;
                    } else if (bc.bc_type == BC_SYMMETRY) {
                        ops::Vec3T<Scalar> dim_d{}, dex_r{};
                        ops::symmetry_vector_diffusion_split<Scalar>(
                            Scalar(cfg.mu), ops::Vec3T<Scalar>(s_out),
                            ops::Vec3T<Scalar>(dfb),
                            ops::Vec3T<Scalar>{ux[si], uy[si], uz[si]}, dim_d, dex_r
                        );
                        res[0] += dim_d.x * ux[si] - dex_r.x + p_wall * Scalar(s_arr[0]);
                        res[1] += dim_d.y * uy[si] - dex_r.y + p_wall * Scalar(s_arr[1]);
                        res[2] += dim_d.z * uz[si] - dex_r.z + p_wall * Scalar(s_arr[2]);
                    }
                }
            }
            for (int c = 0; c < 4; ++c) residual_out[si * 4 + c] = res[c];
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("evaluate_coupled_residual_t failed in OpenMP region");
    }
    if (pa.any_anchor) {
        for (int64_t i = 0; i < n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (pa.is_anchor[si] != 0) {
                residual_out[si * 4 + 3] = pv[si];
            }
        }
    }
}

} // namespace cfd_solver
