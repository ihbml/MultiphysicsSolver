#pragma once

#include "opt_brinkman_forward.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace cfd_solver::opt {

// Exact atomic-free reverse-mode adjoint of precomputed-weight WLS cell gradients.
template <typename Scalar>
inline void compute_wls_gradient_adjoint(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Vec3T<Scalar>>& bar_grad,
    std::vector<Scalar>& bar_phi,
    std::vector<Scalar>& bar_b_phi) {
    const int nc = mesh.n_cells;
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int c = 0; c < nc; ++c) {
        const Vec3T<Scalar>& bg_c = bar_grad[c];
        Scalar bphi_c{0};
        for (int k = mesh.cell_wls_csr.offsets[c]; k < mesh.cell_wls_csr.offsets[c + 1]; ++k) {
            const int id = mesh.cell_wls_csr.nbr_id[k];
            const auto& wk = mesh.wls_weights[k];
            Scalar s_c{};
            if constexpr (std::is_same_v<Scalar, double>) {
                s_c = scale_real(to_real(wk.x), bg_c.x) +
                      scale_real(to_real(wk.y), bg_c.y) +
                      scale_real(to_real(wk.z), bg_c.z);
            } else {
                s_c = dot3(wk, bg_c);
            }
            bphi_c -= s_c;
            if (mesh.cell_wls_csr.is_bface[k] != 0) {
                bar_b_phi[id] += s_c;
            } else {
                const int rk = mesh.cell_wls_csr.rev_idx[k];
                const auto& wr = mesh.wls_weights[rk];
                const auto& bg_id = bar_grad[id];
                if constexpr (std::is_same_v<Scalar, double>) {
                    bphi_c += scale_real(to_real(wr.x), bg_id.x) +
                              scale_real(to_real(wr.y), bg_id.y) +
                              scale_real(to_real(wr.z), bg_id.z);
                } else {
                    bphi_c += dot3(wr, bg_id);
                }
            }
        }
        bar_phi[c] += bphi_c;
    }
}

template <typename Scalar>
struct FaceBarOut {
    Scalar u0{0}, u1{0}, v0{0}, v1{0}, w0{0}, w1{0}, p0{0}, p1{0}, T0{0}, T1{0};
    Scalar inv_d0{0}, inv_d1{0}, k0{0}, k1{0};
    Vec3T<Scalar> gu0{}, gu1{}, gv0{}, gv1{}, gw0{}, gw1{}, gp0{}, gp1{}, gT0{}, gT1{};
};

template <typename Scalar>
struct OptAdjointWorkspace {
    std::vector<Scalar> u_c, v_c, w_c, p_c, T_c;
    std::vector<Scalar> alpha_c, k_c, d_c, aP_c;
    std::vector<Scalar> bu, bv, bw, bp, bT;
    std::vector<Vec3T<Scalar>> gu, gv, gw, gp, gT;
    std::vector<FaceBarOut<Scalar>> fbar;
    std::vector<Scalar> bar_u, bar_v, bar_w, bar_p, bar_T;
    std::vector<Scalar> bar_alpha, bar_k, bar_qv, bar_inv_d;
    std::vector<Vec3T<Scalar>> bar_gu, bar_gv, bar_gw, bar_gp, bar_gT;
    std::vector<Scalar> bbu, bbv, bbw, bbp, bbT;

    void ensure(int nc, int nf) {
        if (static_cast<int>(u_c.size()) != nc) {
            u_c.resize(nc); v_c.resize(nc); w_c.resize(nc); p_c.resize(nc); T_c.resize(nc);
            alpha_c.resize(nc); k_c.resize(nc); d_c.resize(nc); aP_c.resize(nc);
            gu.resize(nc); gv.resize(nc); gw.resize(nc); gp.resize(nc); gT.resize(nc);
            bar_u.resize(nc); bar_v.resize(nc); bar_w.resize(nc); bar_p.resize(nc); bar_T.resize(nc);
            bar_alpha.resize(nc); bar_k.resize(nc); bar_qv.resize(nc); bar_inv_d.resize(nc);
            bar_gu.resize(nc); bar_gv.resize(nc); bar_gw.resize(nc); bar_gp.resize(nc); bar_gT.resize(nc);
        }
        if (static_cast<int>(bu.size()) != nf) {
            bu.resize(nf); bv.resize(nf); bw.resize(nf); bp.resize(nf); bT.resize(nf);
            fbar.resize(nf);
            bbu.resize(nf); bbv.resize(nf); bbw.resize(nf); bbp.resize(nf); bbT.resize(nf);
        }
        std::fill(bu.begin(), bu.end(), Scalar(0));
        std::fill(bv.begin(), bv.end(), Scalar(0));
        std::fill(bw.begin(), bw.end(), Scalar(0));
        std::fill(bp.begin(), bp.end(), Scalar(0));
        std::fill(bT.begin(), bT.end(), Scalar(0));
        std::fill(fbar.begin(), fbar.end(), FaceBarOut<Scalar>{});
        std::fill(bar_alpha.begin(), bar_alpha.end(), Scalar(0));
        std::fill(bar_qv.begin(), bar_qv.end(), Scalar(0));
        std::fill(bbu.begin(), bbu.end(), Scalar(0));
        std::fill(bbv.begin(), bbv.end(), Scalar(0));
        std::fill(bbw.begin(), bbw.end(), Scalar(0));
        std::fill(bbp.begin(), bbp.end(), Scalar(0));
        std::fill(bbT.begin(), bbT.end(), Scalar(0));
    }
};

template <typename Scalar>
struct ResidualAdjointOut {
    std::vector<Scalar> bar_U;
    std::vector<Scalar> bar_gamma;
};

// Exact matrix-free, atomic-free reverse-mode adjoint of eval_coupled_residual
// using a reusable OptAdjointWorkspace and cancellation-free dD_f/d(1/d_P).
template <typename Scalar>
inline void eval_coupled_residual_adjoint_ws(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& U,
    const std::vector<Scalar>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    const std::vector<Scalar>& psi,
    OptAdjointWorkspace<Scalar>& ws,
    ResidualAdjointOut<Scalar>& out) {
    const int nc = mesh.n_cells;
    const int nf = mesh.n_faces;
    const int nint = mesh.n_internal_faces;
    ws.ensure(nc, nf);

    const Scalar rho(cfg.rho);
    const Scalar mu(cfg.mu);
    const Scalar cp(cfg.cp);
    const Scalar k_fluid(cfg.k_fluid);
    const Scalar k_solid(cfg.k_solid);
    const Scalar alpha_min(cfg.alpha_min);
    const Scalar alpha_max(cfg.alpha_max);
    const Scalar q_alpha(cfg.q_alpha);
    const Scalar q_k(cfg.q_k);
    const Scalar qv_fluid(cfg.q_vol_fluid);
    const Scalar qv_solid(cfg.q_vol_solid);
    const bool include_rc_d_gamma = (cfg.include_rhie_chow_d_gamma != 0);

    auto& u_c = ws.u_c; auto& v_c = ws.v_c; auto& w_c = ws.w_c; auto& p_c = ws.p_c; auto& T_c = ws.T_c;
    auto& alpha_c = ws.alpha_c; auto& k_c = ws.k_c; auto& d_c = ws.d_c; auto& aP_c = ws.aP_c;
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int c = 0; c < nc; ++c) {
        u_c[c] = U[5 * c + 0];
        v_c[c] = U[5 * c + 1];
        w_c[c] = U[5 * c + 2];
        p_c[c] = U[5 * c + 3];
        T_c[c] = U[5 * c + 4];
        const Scalar g = gamma_bar[c];
        alpha_c[c] = brinkman_ramp_alpha(g, alpha_min, alpha_max, q_alpha);
        k_c[c] = brinkman_ramp_k(g, k_fluid, k_solid, q_k);
    }

    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int c = 0; c < nc; ++c) {
        const Vec3T<Scalar> uc(u_c[c], v_c[c], w_c[c]);
        Scalar a_diff{0};
        Scalar a_conv{0};
        for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
            const int f = mesh.cell_face_csr.face_idx[k];
            if (mesh.face_nbr[f] < 0 && mesh.patches[mesh.face_patch[f]].bc_type == BC_EMPTY) {
                continue;
            }
            a_diff += mu * mesh.face_e_over_d[f];
            const Scalar us = dot3(uc, mesh.face_area_vec[f]);
            a_conv += Scalar(0.5) * rho * cs_smooth_abs(us, cfg.eps_conv);
        }
        aP_c[c] = a_diff + a_conv + mesh.cell_volume[c] * alpha_c[c];
        d_c[c] = mesh.cell_volume[c] / aP_c[c];
    }

    auto& bu = ws.bu; auto& bv = ws.bv; auto& bw = ws.bw; auto& bp = ws.bp; auto& bT = ws.bT;
    #pragma omp parallel for schedule(static) if (nf - nint > 512)
    for (int f = nint; f < nf; ++f) {
        const int c0 = mesh.face_owner[f];
        const OptPatchSpec& patch = mesh.patches[mesh.face_patch[f]];
        if (patch.bc_type == BC_INLET_VELOCITY) {
            bu[f] = Scalar(patch.u_val[0]);
            bv[f] = Scalar(patch.u_val[1]);
            bw[f] = Scalar(patch.u_val[2]);
            bp[f] = p_c[c0];
            bT[f] = (patch.t_bc_type == TBC_FIXED_VALUE) ? Scalar(patch.t_val) : T_c[c0];
        } else if (patch.bc_type == BC_OUTLET_PRESSURE) {
            bu[f] = u_c[c0];
            bv[f] = v_c[c0];
            bw[f] = w_c[c0];
            bp[f] = Scalar(patch.p_val);
            bT[f] = T_c[c0];
        } else if (patch.bc_type == BC_SYMMETRY || patch.bc_type == BC_EMPTY) {
            bu[f] = u_c[c0];
            bv[f] = v_c[c0];
            bw[f] = w_c[c0];
            bp[f] = p_c[c0];
            bT[f] = T_c[c0];
        } else {
            bu[f] = Scalar(0);
            bv[f] = Scalar(0);
            bw[f] = Scalar(0);
            bp[f] = p_c[c0];
            bT[f] = (patch.t_bc_type == TBC_FIXED_VALUE) ? Scalar(patch.t_val) : T_c[c0];
        }
    }

    auto& gu = ws.gu; auto& gv = ws.gv; auto& gw = ws.gw; auto& gp = ws.gp; auto& gT = ws.gT;
    mesh.compute_wls_gradient(u_c, bu, gu);
    mesh.compute_wls_gradient(v_c, bv, gv);
    mesh.compute_wls_gradient(w_c, bw, gw);
    mesh.compute_wls_gradient(p_c, bp, gp);
    mesh.compute_wls_gradient(T_c, bT, gT);

    auto& fbar = ws.fbar;

    // Internal faces (independent per face -> atomic-free).
    #pragma omp parallel for schedule(static) if (nint > 1024)
    for (int f = 0; f < nint; ++f) {
        const int c0 = mesh.face_owner[f];
        const int c1 = mesh.face_nbr[f];
        const Scalar bfu = psi[5 * c0 + 0] - psi[5 * c1 + 0];
        const Scalar bfv = psi[5 * c0 + 1] - psi[5 * c1 + 1];
        const Scalar bfw = psi[5 * c0 + 2] - psi[5 * c1 + 2];
        const Scalar bfp = psi[5 * c0 + 3] - psi[5 * c1 + 3];
        const Scalar bfT = psi[5 * c0 + 4] - psi[5 * c1 + 4];

        const Scalar beta = mesh.face_beta[f];
        const Scalar omb = Scalar(1.0) - beta;
        const Vec3T<Scalar>& S_f = mesh.face_area_vec[f];
        const Vec3T<Scalar>& T_f = mesh.face_T[f];
        const Scalar E_over_d = mesh.face_e_over_d[f];

        const Scalar d0 = d_c[c0], d1 = d_c[c1];
        const Scalar D_f = Scalar(1.0) / (omb / d0 + beta / d1);
        const Scalar k0 = k_c[c0], k1 = k_c[c1];
        const Scalar k_f = Scalar(1.0) / (omb / k0 + beta / k1);

        const Vec3T<Scalar> u_bar(beta * u_c[c0] + omb * u_c[c1],
                                  beta * v_c[c0] + omb * v_c[c1],
                                  beta * w_c[c0] + omb * w_c[c1]);
        const Vec3T<Scalar> gp_bar = beta * gp[c0] + omb * gp[c1];
        const Scalar dp_f = p_c[c1] - p_c[c0];
        const Scalar brack = E_over_d * dp_f + dot3(gp_bar, T_f) - dot3(gp_bar, S_f);
        const Scalar u_n_rc = dot3(u_bar, S_f) - D_f * brack;
        const Scalar mdot = rho * u_n_rc;
        const Scalar abs_mdot = cs_smooth_abs(mdot, cfg.eps_upw);
        const Scalar sgn_mdot = mdot / abs_mdot;

        const Vec3T<Scalar> gT_bar = beta * gT[c0] + omb * gT[c1];
        FaceBarOut<Scalar>& fb = fbar[f];
        Scalar bmdot = bfp;

        auto rev_conv = [&](const Scalar& bf, const Scalar& phi0, const Scalar& phi1,
                            Scalar& bphi0, Scalar& bphi1) {
            bmdot += bf * Scalar(0.5) * ((phi0 + phi1) - sgn_mdot * (phi1 - phi0));
            bphi0 += bf * Scalar(0.5) * (mdot + abs_mdot);
            bphi1 += bf * Scalar(0.5) * (mdot - abs_mdot);
        };
        rev_conv(bfu, u_c[c0], u_c[c1], fb.u0, fb.u1);
        rev_conv(bfv, v_c[c0], v_c[c1], fb.v0, fb.v1);
        rev_conv(bfw, w_c[c0], w_c[c1], fb.w0, fb.w1);

        const Scalar bp_f = bfu * S_f.x + bfv * S_f.y + bfw * S_f.z;
        fb.p0 += bp_f * beta;
        fb.p1 += bp_f * omb;

        auto rev_visc = [&](const Scalar& bf, Scalar& bphi0, Scalar& bphi1,
                            Vec3T<Scalar>& bg0, Vec3T<Scalar>& bg1) {
            const Scalar bdiff = -bf * mu;
            bphi1 += bdiff * E_over_d;
            bphi0 -= bdiff * E_over_d;
            const Vec3T<Scalar> bg_bar = bdiff * T_f;
            bg0 += beta * bg_bar;
            bg1 += omb * bg_bar;
        };
        rev_visc(bfu, fb.u0, fb.u1, fb.gu0, fb.gu1);
        rev_visc(bfv, fb.v0, fb.v1, fb.gv0, fb.gv1);
        rev_visc(bfw, fb.w0, fb.w1, fb.gw0, fb.gw1);

        // Energy flux + cancellation-free harmonic k_f derivative.
        {
            rev_conv(bfT * cp, T_c[c0], T_c[c1], fb.T0, fb.T1);
            const Scalar cond_term = E_over_d * (T_c[c1] - T_c[c0]) + dot3(gT_bar, T_f);
            const Scalar bk_f = -bfT * cond_term;
            const Scalar bcond = -bfT * k_f;
            fb.T1 += bcond * E_over_d;
            fb.T0 -= bcond * E_over_d;
            const Vec3T<Scalar> bgT_bar = bcond * T_f;
            fb.gT0 += beta * bgT_bar;
            fb.gT1 += omb * bgT_bar;

            const Scalar rk0 = k_f / k0;
            const Scalar rk1 = k_f / k1;
            fb.k0 += bk_f * (omb * rk0 * rk0);
            fb.k1 += bk_f * (beta * rk1 * rk1);
        }

        const Scalar bun_rc = bmdot * rho;
        const Vec3T<Scalar> bu_bar = bun_rc * S_f;
        fb.u0 += beta * bu_bar.x;
        fb.u1 += omb * bu_bar.x;
        fb.v0 += beta * bu_bar.y;
        fb.v1 += omb * bu_bar.y;
        fb.w0 += beta * bu_bar.z;
        fb.w1 += omb * bu_bar.z;

        const Scalar bD_f = -bun_rc * brack;
        const Scalar bbrack = -bun_rc * D_f;
        fb.p1 += bbrack * E_over_d;
        fb.p0 -= bbrack * E_over_d;
        const Vec3T<Scalar> bgp_bar = bbrack * (T_f - S_f);
        fb.gp0 += beta * bgp_bar;
        fb.gp1 += omb * bgp_bar;

        if (include_rc_d_gamma) {
            // D_f = (omb * inv_d0 + beta * inv_d1)^{-1} => dD_f/d(inv_d0) = -D_f^2 * omb
            const Scalar m_dD2 = -bD_f * (D_f * D_f);
            fb.inv_d0 += m_dD2 * omb;
            fb.inv_d1 += m_dD2 * beta;
        }
    }

    // Boundary faces reverse pass.
    #pragma omp parallel for schedule(static) if (nf - nint > 512)
    for (int f = nint; f < nf; ++f) {
        const int c0 = mesh.face_owner[f];
        const OptPatchSpec& patch = mesh.patches[mesh.face_patch[f]];
        if (patch.bc_type == BC_EMPTY) continue;

        const Scalar bfu = psi[5 * c0 + 0];
        const Scalar bfv = psi[5 * c0 + 1];
        const Scalar bfw = psi[5 * c0 + 2];
        const Scalar bfp = psi[5 * c0 + 3];
        const Scalar bfT = psi[5 * c0 + 4];
        const Vec3T<Scalar>& S_f = mesh.face_area_vec[f];
        const Vec3T<Scalar>& T_f = mesh.face_T[f];
        const Scalar E_over_d = mesh.face_e_over_d[f];
        FaceBarOut<Scalar>& fb = fbar[f];

        if (patch.bc_type == BC_INLET_VELOCITY) {
            const Vec3T<Scalar> uin(Scalar(patch.u_val[0]), Scalar(patch.u_val[1]), Scalar(patch.u_val[2]));
            const Scalar mdot = rho * dot3(uin, S_f);
            fb.p0 += bfu * S_f.x + bfv * S_f.y + bfw * S_f.z;
            fb.u0 += bfu * mu * E_over_d;
            fb.gu0 -= (bfu * mu) * T_f;
            fb.v0 += bfv * mu * E_over_d;
            fb.gv0 -= (bfv * mu) * T_f;
            fb.w0 += bfw * mu * E_over_d;
            fb.gw0 -= (bfw * mu) * T_f;
            if (patch.t_bc_type == TBC_FIXED_VALUE) {
                const Scalar tin(patch.t_val);
                fb.k0 -= bfT * (E_over_d * (tin - T_c[c0]) + dot3(gT[c0], T_f));
                fb.T0 += bfT * k_c[c0] * E_over_d;
                fb.gT0 -= (bfT * k_c[c0]) * T_f;
            } else {
                fb.T0 += bfT * cp * mdot;
            }
        } else if (patch.bc_type == BC_OUTLET_PRESSURE) {
            const Vec3T<Scalar> uc(u_c[c0], v_c[c0], w_c[c0]);
            const Scalar p_out(patch.p_val);
            const Scalar dp_b = p_out - p_c[c0];
            const Scalar brack = E_over_d * dp_b + dot3(gp[c0], T_f) - dot3(gp[c0], S_f);
            const Scalar u_n_rc = dot3(uc, S_f) - d_c[c0] * brack;
            const Scalar mdot = rho * u_n_rc;

            fb.u0 += bfu * mdot;
            fb.v0 += bfv * mdot;
            fb.w0 += bfw * mdot;
            fb.T0 += bfT * cp * mdot;

            const Scalar bmdot = bfp + bfu * u_c[c0] + bfv * v_c[c0] + bfw * w_c[c0] +
                                 bfT * cp * T_c[c0];
            const Scalar bun_rc = bmdot * rho;
            fb.u0 += bun_rc * S_f.x;
            fb.v0 += bun_rc * S_f.y;
            fb.w0 += bun_rc * S_f.z;
            if (include_rc_d_gamma) {
                // d_c = 1/inv_d0 => d(u_n_rc)/d(inv_d0) = +d_c^2 * brack
                fb.inv_d0 += (bun_rc * brack) * (d_c[c0] * d_c[c0]);
            }
            const Scalar bbrack = -bun_rc * d_c[c0];
            fb.p0 -= bbrack * E_over_d;
            fb.gp0 += bbrack * (T_f - S_f);
        } else if (patch.bc_type == BC_SYMMETRY) {
            fb.p0 += bfu * S_f.x + bfv * S_f.y + bfw * S_f.z;
        } else {
            fb.p0 += bfu * S_f.x + bfv * S_f.y + bfw * S_f.z;
            fb.u0 += bfu * mu * E_over_d;
            fb.gu0 -= (bfu * mu) * T_f;
            fb.v0 += bfv * mu * E_over_d;
            fb.gv0 -= (bfv * mu) * T_f;
            fb.w0 += bfw * mu * E_over_d;
            fb.gw0 -= (bfw * mu) * T_f;
            if (patch.t_bc_type == TBC_FIXED_VALUE) {
                const Scalar tw(patch.t_val);
                fb.k0 -= bfT * (E_over_d * (tw - T_c[c0]) + dot3(gT[c0], T_f));
                fb.T0 += bfT * k_c[c0] * E_over_d;
                fb.gT0 -= (bfT * k_c[c0]) * T_f;
            }
        }
    }

    auto& bar_u = ws.bar_u; auto& bar_v = ws.bar_v; auto& bar_w = ws.bar_w;
    auto& bar_p = ws.bar_p; auto& bar_T = ws.bar_T;
    auto& bar_alpha = ws.bar_alpha; auto& bar_k = ws.bar_k; auto& bar_qv = ws.bar_qv;
    auto& bar_inv_d = ws.bar_inv_d;
    auto& bar_gu = ws.bar_gu; auto& bar_gv = ws.bar_gv; auto& bar_gw = ws.bar_gw;
    auto& bar_gp = ws.bar_gp; auto& bar_gT = ws.bar_gT;

    // Atomic-free CellFaceCSR gather.
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int c = 0; c < nc; ++c) {
        Scalar bu_a{0}, bv_a{0}, bw_a{0}, bp_a{0}, bT_a{0}, binv_d_a{0}, bk_a{0};
        Vec3T<Scalar> bgu_a{}, bgv_a{}, bgw_a{}, bgp_a{}, bgT_a{};
        for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
            const int f = mesh.cell_face_csr.face_idx[k];
            const FaceBarOut<Scalar>& fb = fbar[f];
            if (mesh.cell_face_csr.sign[k] > 0) {
                bu_a += fb.u0; bv_a += fb.v0; bw_a += fb.w0; bp_a += fb.p0; bT_a += fb.T0;
                binv_d_a += fb.inv_d0; bk_a += fb.k0;
                bgu_a += fb.gu0; bgv_a += fb.gv0; bgw_a += fb.gw0; bgp_a += fb.gp0; bgT_a += fb.gT0;
            } else {
                bu_a += fb.u1; bv_a += fb.v1; bw_a += fb.w1; bp_a += fb.p1; bT_a += fb.T1;
                binv_d_a += fb.inv_d1; bk_a += fb.k1;
                bgu_a += fb.gu1; bgv_a += fb.gv1; bgw_a += fb.gw1; bgp_a += fb.gp1; bgT_a += fb.gT1;
            }
        }
        const Scalar V = mesh.cell_volume[c];
        bu_a += psi[5 * c + 0] * V * alpha_c[c];
        bv_a += psi[5 * c + 1] * V * alpha_c[c];
        bw_a += psi[5 * c + 2] * V * alpha_c[c];
        bar_alpha[c] += V * (psi[5 * c + 0] * u_c[c] + psi[5 * c + 1] * v_c[c] + psi[5 * c + 2] * w_c[c]);
        bar_qv[c] -= V * psi[5 * c + 4];

        bar_u[c] = bu_a; bar_v[c] = bv_a; bar_w[c] = bw_a; bar_p[c] = bp_a; bar_T[c] = bT_a;
        bar_inv_d[c] = binv_d_a; bar_k[c] = bk_a;
        bar_gu[c] = bgu_a; bar_gv[c] = bgv_a; bar_gw[c] = bgw_a; bar_gp[c] = bgp_a; bar_gT[c] = bgT_a;
    }

    // Reverse WLS gradients into cell & boundary face values.
    auto& bbu = ws.bbu; auto& bbv = ws.bbv; auto& bbw = ws.bbw; auto& bbp = ws.bbp; auto& bbT = ws.bbT;
    compute_wls_gradient_adjoint(mesh, bar_gu, bar_u, bbu);
    compute_wls_gradient_adjoint(mesh, bar_gv, bar_v, bbv);
    compute_wls_gradient_adjoint(mesh, bar_gw, bar_w, bbw);
    compute_wls_gradient_adjoint(mesh, bar_gp, bar_p, bbp);
    compute_wls_gradient_adjoint(mesh, bar_gT, bar_T, bbT);

    for (int f = nint; f < nf; ++f) {
        const int c0 = mesh.face_owner[f];
        const OptPatchSpec& patch = mesh.patches[mesh.face_patch[f]];
        if (patch.bc_type == BC_INLET_VELOCITY) {
            bar_p[c0] += bbp[f];
            if (patch.t_bc_type != TBC_FIXED_VALUE) bar_T[c0] += bbT[f];
        } else if (patch.bc_type == BC_OUTLET_PRESSURE) {
            bar_u[c0] += bbu[f];
            bar_v[c0] += bbv[f];
            bar_w[c0] += bbw[f];
            bar_T[c0] += bbT[f];
        } else if (patch.bc_type == BC_SYMMETRY) {
            bar_u[c0] += bbu[f];
            bar_v[c0] += bbv[f];
            bar_w[c0] += bbw[f];
            bar_p[c0] += bbp[f];
            bar_T[c0] += bbT[f];
        } else if (patch.bc_type != BC_EMPTY) {
            bar_p[c0] += bbp[f];
            if (patch.t_bc_type != TBC_FIXED_VALUE) bar_T[c0] += bbT[f];
        }
    }

    // Reverse Rhie-Chow cell inverse mobility inv_d = aP_c / V_c (cancellation-free).
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int c = 0; c < nc; ++c) {
        const Scalar bar_aP = bar_inv_d[c] / mesh.cell_volume[c];
        const Vec3T<Scalar> uc(u_c[c], v_c[c], w_c[c]);
        for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
            const int f = mesh.cell_face_csr.face_idx[k];
            if (mesh.face_nbr[f] < 0 && mesh.patches[mesh.face_patch[f]].bc_type == BC_EMPTY) {
                continue;
            }
            const Scalar us = dot3(uc, mesh.face_area_vec[f]);
            const Scalar abs_us = cs_smooth_abs(us, cfg.eps_conv);
            const Scalar bus = bar_aP * Scalar(0.5) * rho * (us / abs_us);
            bar_u[c] += bus * mesh.face_area_vec[f].x;
            bar_v[c] += bus * mesh.face_area_vec[f].y;
            bar_w[c] += bus * mesh.face_area_vec[f].z;
        }
        bar_alpha[c] += bar_aP * mesh.cell_volume[c];
    }

    out.bar_U.resize(5 * nc);
    out.bar_gamma.resize(nc);
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int c = 0; c < nc; ++c) {
        out.bar_U[5 * c + 0] = bar_u[c];
        out.bar_U[5 * c + 1] = bar_v[c];
        out.bar_U[5 * c + 2] = bar_w[c];
        out.bar_U[5 * c + 3] = bar_p[c];
        out.bar_U[5 * c + 4] = bar_T[c];

        const Scalar g = gamma_bar[c];
        const Scalar da_dg = -(alpha_max - alpha_min) * (q_alpha * (q_alpha + Scalar(1.0))) /
                             ((q_alpha + g) * (q_alpha + g));
        const Scalar dk_dg = (k_fluid - k_solid) * (q_k * (Scalar(1.0) + q_k)) /
                             ((q_k + g) * (q_k + g));
        const Scalar dqv_dg = qv_fluid - qv_solid;
        out.bar_gamma[c] = bar_alpha[c] * da_dg + bar_k[c] * dk_dg + bar_qv[c] * dqv_dg;
    }
}

template <typename Scalar>
inline void eval_coupled_residual_adjoint(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& U,
    const std::vector<Scalar>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    const std::vector<Scalar>& psi,
    ResidualAdjointOut<Scalar>& out) {
    OptAdjointWorkspace<Scalar> ws;
    eval_coupled_residual_adjoint_ws(mesh, U, gamma_bar, cfg, psi, ws, out);
}

template <typename Scalar>
struct ObjectiveEval {
    Scalar value{0};
    Scalar dp_pa{0};
    Scalar t_mean_k{0};
    Scalar t_ks_k{0};
    std::vector<Scalar> dJ_dU;
};

template <typename Scalar>
inline void eval_objective_and_partials(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& U,
    const SolverOptBrinkmanConfigC& cfg,
    ObjectiveEval<Scalar>& out) {
    const int nc = mesh.n_cells;
    const int nf = mesh.n_faces;
    const int nint = mesh.n_internal_faces;
    out.dJ_dU.assign(5 * nc, Scalar(0));
    Scalar total{0};

    // 1. Area-weighted inlet-outlet pressure drop.
    Scalar a_in{0}, pa_in{0}, a_out{0}, pa_out{0};
    for (int f = nint; f < nf; ++f) {
        const OptPatchSpec& patch = mesh.patches[mesh.face_patch[f]];
        if (patch.bc_type == BC_INLET_VELOCITY) {
            const int c0 = mesh.face_owner[f];
            a_in += mesh.face_area[f];
            pa_in += mesh.face_area[f] * U[5 * c0 + 3];
        } else if (patch.bc_type == BC_OUTLET_PRESSURE) {
            a_out += mesh.face_area[f];
            pa_out += mesh.face_area[f] * Scalar(patch.p_val);
        }
    }
    const Scalar p_in_mean = (to_real(a_in) > 0.0) ? (pa_in / a_in) : Scalar(0);
    const Scalar p_out_mean = (to_real(a_out) > 0.0) ? (pa_out / a_out) : Scalar(0);
    out.dp_pa = p_in_mean - p_out_mean;
    if (cfg.w_dp != 0.0 && to_real(a_in) > 0.0) {
        total += Scalar(cfg.w_dp) * out.dp_pa;
        const Scalar inv_a = Scalar(cfg.w_dp) / a_in;
        for (int f = nint; f < nf; ++f) {
            if (mesh.patches[mesh.face_patch[f]].bc_type == BC_INLET_VELOCITY) {
                const int c0 = mesh.face_owner[f];
                out.dJ_dU[5 * c0 + 3] += inv_a * mesh.face_area[f];
            }
        }
    }

    // 2. Volume-weighted mean temperature & thermal compliance.
    Scalar v_tot{0}, s_t{0}, s_t2{0};
    for (int c = 0; c < nc; ++c) {
        const Scalar V = mesh.cell_volume[c];
        const Scalar dT = U[5 * c + 4] - Scalar(cfg.t_ref);
        v_tot += V;
        s_t += V * dT;
        s_t2 += V * dT * dT;
    }
    out.t_mean_k = Scalar(cfg.t_ref) + s_t / v_tot;
    if (cfg.w_t_mean != 0.0 || cfg.w_t_comp != 0.0) {
        total += Scalar(cfg.w_t_mean) * (s_t / v_tot) + Scalar(cfg.w_t_comp) * (s_t2 / v_tot);
        for (int c = 0; c < nc; ++c) {
            const Scalar V = mesh.cell_volume[c];
            const Scalar dT = U[5 * c + 4] - Scalar(cfg.t_ref);
            out.dJ_dU[5 * c + 4] += Scalar(cfg.w_t_mean) * (V / v_tot) +
                                    Scalar(cfg.w_t_comp) * (Scalar(2.0) * V * dT / v_tot);
        }
    }

    // 3. Overflow-free KS peak temperature aggregation.
    double t_shift = to_real(U[4]);
    for (int c = 1; c < nc; ++c) {
        t_shift = std::max(t_shift, to_real(U[5 * c + 4]));
    }
    const double ks_rho_val = (cfg.ks_rho > 0.0) ? cfg.ks_rho : 0.5;
    const Scalar ks_rho(ks_rho_val);
    Scalar sum_exp{0};
    std::vector<Scalar> exps(nc);
    for (int c = 0; c < nc; ++c) {
        exps[c] = cs_exp(ks_rho * (U[5 * c + 4] - Scalar(t_shift)));
        sum_exp += exps[c];
    }
    out.t_ks_k = Scalar(t_shift) + cs_log(sum_exp) / ks_rho;
    if (cfg.w_ks != 0.0) {
        total += Scalar(cfg.w_ks) * (out.t_ks_k - Scalar(cfg.t_ref));
        for (int c = 0; c < nc; ++c) {
            out.dJ_dU[5 * c + 4] += Scalar(cfg.w_ks) * (exps[c] / sum_exp);
        }
    }
    out.value = total;
}

struct AdjointSolveStats {
    bool converged = false;
    int gmres_iters = 0;
    double rel_res = 0.0;
};

template <typename Scalar>
inline bool solve_coupled_discrete_adjoint(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& U,
    const std::vector<Scalar>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    const ObjectiveEval<Scalar>& obj,
    std::vector<Scalar>& dJ_dgamma_bar_out,
    AdjointSolveStats& stats,
    std::vector<Scalar>* psi_out = nullptr) {
    const int nc = mesh.n_cells;
    const int ndof = 5 * nc;
    const int max_gmres = std::max(50, cfg.max_gmres_iters);
    const int base_restart = std::max(10, cfg.gmres_restart);
    const int restart = (cfg.alpha_max >= 1e5 && nc <= 4096)
        ? std::max(base_restart, std::min(max_gmres, 180))
        : base_restart;
    const double adj_tol = (cfg.tol_adjoint > 0.0) ? cfg.tol_adjoint : 1e-12;

    std::vector<Scalar> rhs(ndof), rhs_scaled(ndof), v_phys(ndof), mu(ndof, Scalar(0));
    for (int i = 0; i < ndof; ++i) rhs[i] = -obj.dJ_dU[i];

    Block5SparseCSR<Scalar> j_raw, j_eq;
    Block5Equilibration eq;
    assemble_block_jacobian_d1_fast(mesh, U, gamma_bar, cfg, j_raw);
    eq.build(mesh, U, j_raw, cfg);
    eq.apply_to_bsr(j_raw, j_eq);
    j_eq.factorize_ilu0();

    #pragma omp parallel for schedule(static) if (ndof > 4096)
    for (int i = 0; i < ndof; ++i) rhs_scaled[i] = scale_real(eq.Dc[i], rhs[i]);

    std::unique_ptr<OptCprPreconditioner> cpr;
    if constexpr (!kIsComplexV<Scalar>) {
        if (nc >= 64) {
            cpr = std::make_unique<OptCprPreconditioner>(j_raw, j_eq, eq, true);
        }
    }

    OptAdjointWorkspace<Scalar> adj_ws;
    ResidualAdjointOut<Scalar> adj_tmp;
    auto matvec_T = [&](const std::vector<Scalar>& v, std::vector<Scalar>& y) {
        #pragma omp parallel for schedule(static) if (ndof > 4096)
        for (int i = 0; i < ndof; ++i) v_phys[i] = scale_real(eq.Dr[i], v[i]);
        eval_coupled_residual_adjoint_ws(mesh, U, gamma_bar, cfg, v_phys, adj_ws, adj_tmp);
        y.resize(ndof);
        #pragma omp parallel for schedule(static) if (ndof > 4096)
        for (int i = 0; i < ndof; ++i) y[i] = scale_real(eq.Dc[i], adj_tmp.bar_U[i]);
    };
    auto prec_T = [&](const std::vector<Scalar>& b, std::vector<Scalar>& x) {
        if constexpr (!kIsComplexV<Scalar>) {
            if (cpr) {
                cpr->apply_T(b, x);
                return;
            }
        }
        j_eq.apply_ilu0_T(b, x);
    };

    int g_it = 0;
    const bool ok = gmres_solve(ndof, matvec_T, prec_T, rhs_scaled, mu, adj_tol, max_gmres, restart, &g_it);
    stats.gmres_iters = g_it;

    std::vector<Scalar> psi(ndof);
    #pragma omp parallel for schedule(static) if (ndof > 4096)
    for (int i = 0; i < ndof; ++i) psi[i] = scale_real(eq.Dr[i], mu[i]);

    ResidualAdjointOut<Scalar> final_adj;
    eval_coupled_residual_adjoint_ws(mesh, U, gamma_bar, cfg, psi, adj_ws, final_adj);
    std::vector<Scalar> r(ndof);
    for (int i = 0; i < ndof; ++i) r[i] = rhs[i] - final_adj.bar_U[i];
    const double rhs_norm = std::max(1.0, real_l2_norm(rhs));
    stats.rel_res = real_l2_norm(r) / rhs_norm;

    // Up to 2 unscaled-residual iterative refinement passes reusing factored j_eq and CPR.
    if (stats.rel_res > adj_tol) {
        std::vector<Scalar> rhs_ref(ndof), dmu(ndof);
        for (int ref = 0; ref < 2 && stats.rel_res > adj_tol; ++ref) {
            #pragma omp parallel for schedule(static) if (ndof > 4096)
            for (int i = 0; i < ndof; ++i) rhs_ref[i] = scale_real(eq.Dc[i], r[i]);
            dmu.assign(ndof, Scalar(0));
            int ref_it = 0;
            gmres_solve(ndof, matvec_T, prec_T, rhs_ref, dmu,
                        std::min(adj_tol, 1e-12), max_gmres, restart, &ref_it);
            stats.gmres_iters += ref_it;
            std::vector<Scalar> psi_try(ndof);
            #pragma omp parallel for schedule(static) if (ndof > 4096)
            for (int i = 0; i < ndof; ++i) psi_try[i] = psi[i] + scale_real(eq.Dr[i], dmu[i]);
            ResidualAdjointOut<Scalar> adj_try;
            eval_coupled_residual_adjoint_ws(mesh, U, gamma_bar, cfg, psi_try, adj_ws, adj_try);
            std::vector<Scalar> r_try(ndof);
            for (int i = 0; i < ndof; ++i) r_try[i] = rhs[i] - adj_try.bar_U[i];
            const double new_rel = real_l2_norm(r_try) / rhs_norm;
            if (new_rel < stats.rel_res) {
                psi.swap(psi_try);
                final_adj = std::move(adj_try);
                r.swap(r_try);
                const bool stop_early = (new_rel >= 0.5 * stats.rel_res);
                stats.rel_res = new_rel;
                if (stop_early) break;
            } else {
                break;
            }
        }
    }

    stats.converged = ok || (stats.rel_res <= std::max(adj_tol * 10.0, 1e-10));
    dJ_dgamma_bar_out = std::move(final_adj.bar_gamma);
    if (psi_out) *psi_out = std::move(psi);
    return stats.converged;
}

}  // namespace cfd_solver::opt
