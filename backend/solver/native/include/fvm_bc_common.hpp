#pragma once

#include "cfd_solver_abi.h"
#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

inline double harmonic_kappa(double kp, double kn, double beta) noexcept {
    // beta = L_P / d, (1 - beta) = L_N / d => 1/k_f = beta/kp + (1-beta)/kn
    const double den = (1.0 - beta) * kp + beta * kn;
    return (den > 1e-30) ? (kp * kn / den) : 0.0;
}

inline double directional_mobility(const Vec3& dv, const Vec3& sf) noexcept {
    const double s_mag2 = std::max(norm2(sf), 1e-30);
    return (dv.x * sf.x * sf.x + dv.y * sf.y * sf.y + dv.z * sf.z * sf.z) / s_mag2;
}

inline Vec3 cross_vec(const Vec3& a, const Vec3& b) noexcept {
    return {
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    };
}

struct PatchMap {
    std::vector<SolverPatchBcC> patches;
    std::vector<int32_t> face_patch_orig;
};

inline PatchMap build_patch_map(
    int64_t n_faces,
    const int64_t* neighbour,
    int32_t n_patches,
    const SolverPatchBcC* patches_in
) {
    PatchMap pm;
    pm.face_patch_orig.assign(static_cast<size_t>(n_faces), -1);
    if (n_patches > 0 && patches_in) {
        pm.patches.assign(patches_in, patches_in + n_patches);
        for (int32_t pi = 0; pi < n_patches; ++pi) {
            const int64_t s = pm.patches[static_cast<size_t>(pi)].start_face;
            const int64_t k = pm.patches[static_cast<size_t>(pi)].num_faces;
            if (s < 0 || k < 0 || s + k > n_faces) {
                throw std::invalid_argument("SolverPatchBcC start_face/num_faces out of bounds");
            }
            for (int64_t f = s; f < s + k; ++f) {
                if (neighbour[f] >= 0) {
                    throw std::invalid_argument("SolverPatchBcC covers an internal face");
                }
                if (pm.face_patch_orig[static_cast<size_t>(f)] != -1) {
                    throw std::invalid_argument("Overlapping patch boundary faces detected");
                }
                pm.face_patch_orig[static_cast<size_t>(f)] = pi;
            }
        }
    }
    return pm;
}

inline void validate_region_and_kappa(
    int64_t n_cells,
    const int32_t* cell_region,
    const double* cell_kappa,
    double default_kappa,
    std::vector<int32_t>& region_out,
    std::vector<double>& kappa_out,
    bool& has_fluid_cells
) {
    region_out.assign(static_cast<size_t>(n_cells), 0);
    kappa_out.assign(static_cast<size_t>(n_cells), default_kappa);
    has_fluid_cells = false;
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (cell_region) region_out[si] = (cell_region[i] == 0 ? 0 : 1);
        if (region_out[si] == 0) has_fluid_cells = true;
        if (cell_kappa) {
            if (!(cell_kappa[i] > 0.0) || !std::isfinite(cell_kappa[i])) {
                throw std::invalid_argument("non-positive or non-finite cell_kappa");
            }
            kappa_out[si] = cell_kappa[i];
        }
    }
}

inline void validate_finite_inputs(
    int64_t n_cells,
    const double* u_io,
    const double* p_io,
    const double* t_io,
    bool check_t
) {
    for (int64_t i = 0; i < n_cells; ++i) {
        if (!std::isfinite(u_io[3 * i + 0]) || !std::isfinite(u_io[3 * i + 1]) || !std::isfinite(u_io[3 * i + 2])) {
            throw std::invalid_argument("Non-finite value in initial velocity field u_io");
        }
        if (!std::isfinite(p_io[i])) {
            throw std::invalid_argument("Non-finite value in initial pressure field p_io");
        }
        if (check_t && t_io && !std::isfinite(t_io[i])) {
            throw std::invalid_argument("Non-finite value in initial temperature field t_io");
        }
    }
}

inline bool is_all_finite(const std::vector<double>& v) noexcept {
    for (double x : v) {
        if (!std::isfinite(x)) return false;
    }
    return true;
}

inline double fluid_solid_wall_alpha(
    const FvmMeshLayout& mesh,
    int64_t f,
    int64_t fluid_cell,
    double sign
) noexcept {
    const Vec3 s_out = mesh.farea(f) * sign;
    const Vec3 d_cf = mesh.fcenter(f) - mesh.cell(fluid_cell);
    const double denom = dot(d_cf, s_out);
    if (denom > 1e-30) {
        return norm2(s_out) / denom;
    }
    return 2.0 * mesh.faces.alpha[static_cast<size_t>(f)];
}

struct PressureAnchorState {
    int n_components = 0;
    std::vector<int32_t> cell_comp;
    std::vector<int8_t> comp_has_fixed_p;
    std::vector<int64_t> comp_anchor;
    std::vector<uint8_t> is_anchor;
    bool any_anchor = false;
    int64_t first_anchor = -1;
};

inline PressureAnchorState find_pressure_anchor_components(
    int64_t n_cells,
    int64_t n_faces,
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    bool has_fluid_cells,
    bool enable_mrf = false,
    Vec3 mrf_omega = {},
    Vec3 mrf_origin = {}
) {
    (void)n_faces;
    PressureAnchorState st;
    const size_t nc = static_cast<size_t>(n_cells);
    st.cell_comp.assign(nc, -1);
    st.is_anchor.assign(nc, 0);
    if (!has_fluid_cells) return st;

    std::vector<int64_t> queue;
    queue.reserve(nc);
    for (int64_t seed = 0; seed < n_cells; ++seed) {
        const size_t sseed = static_cast<size_t>(seed);
        if (region[sseed] != 0 || st.cell_comp[sseed] >= 0) continue;

        const int cid = st.n_components++;
        st.cell_comp[sseed] = cid;
        queue.clear();
        queue.push_back(seed);

        int64_t min_cell = seed;
        bool has_fixed_p = false;
        double net_vol_flux = 0.0;
        double abs_vol_flux = 0.0;

        for (size_t qh = 0; qh < queue.size(); ++qh) {
            const int64_t c = queue[qh];
            if (c < min_cell) min_cell = c;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(c, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf];
                const int64_t nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == c) ? nb : pn;
                if (other >= 0) {
                    const size_t so = static_cast<size_t>(other);
                    if (region[so] == 0 && st.cell_comp[so] < 0) {
                        st.cell_comp[so] = cid;
                        queue.push_back(other);
                    }
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi < 0) continue;
                    const auto& bc = pm.patches[static_cast<size_t>(pi)];
                    if (bc.bc_type == BC_OUTLET_PRESSURE) {
                        has_fixed_p = true;
                    } else if (bc.bc_type == BC_INLET_VELOCITY || bc.bc_type == BC_MOVING_WALL) {
                        Vec3 ub{bc.u_val[0], bc.u_val[1], bc.u_val[2]};
                        if (enable_mrf && bc.bc_type == BC_MOVING_WALL) {
                            ub += cross_vec(mrf_omega, mesh.fcenter(f) - mrf_origin);
                        }
                        const Vec3 s_out = mesh.farea(f) * static_cast<double>(mesh.cell_faces.signs[sk]);
                        const double vf = dot(ub, s_out);
                        net_vol_flux += vf;
                        abs_vol_flux += std::abs(vf);
                    }
                }
            }
        }

        if (!has_fixed_p && abs_vol_flux > 1e-12 && std::abs(net_vol_flux) > 1e-5 * abs_vol_flux) {
            throw std::invalid_argument(
                "Closed fluid component has non-zero net prescribed boundary flux without pressure outlet"
            );
        }

        st.comp_has_fixed_p.push_back(has_fixed_p ? 1 : 0);
        if (!has_fixed_p) {
            st.comp_anchor.push_back(min_cell);
            st.is_anchor[static_cast<size_t>(min_cell)] = 1;
            st.any_anchor = true;
            if (st.first_anchor < 0 || min_cell < st.first_anchor) {
                st.first_anchor = min_cell;
            }
        } else {
            st.comp_anchor.push_back(-1);
        }
    }
    return st;
}

inline void project_component_zero_mean(
    std::vector<double>& p,
    const AlignedDoubleVec& volume,
    const PressureAnchorState& pa
) {
    if (!pa.any_anchor || pa.n_components <= 0) return;
    std::vector<double> sum_pv(static_cast<size_t>(pa.n_components), 0.0);
    std::vector<double> sum_v(static_cast<size_t>(pa.n_components), 0.0);
    const size_t n = p.size();
    for (size_t i = 0; i < n; ++i) {
        const int32_t cid = pa.cell_comp[i];
        if (cid >= 0 && !pa.comp_has_fixed_p[static_cast<size_t>(cid)]) {
            sum_pv[static_cast<size_t>(cid)] += p[i] * volume[i];
            sum_v[static_cast<size_t>(cid)] += volume[i];
        }
    }
    for (size_t i = 0; i < n; ++i) {
        const int32_t cid = pa.cell_comp[i];
        if (cid >= 0 && !pa.comp_has_fixed_p[static_cast<size_t>(cid)] && sum_v[static_cast<size_t>(cid)] > 1e-30) {
            p[i] -= sum_pv[static_cast<size_t>(cid)] / sum_v[static_cast<size_t>(cid)];
        }
    }
}

struct OuterResidualStats {
    double res_u = 0.0;
    double res_p = 0.0;
    double res_t = 0.0;
    double max_cont_err = 0.0;
    double mass_imb = 0.0;
    double cont_tol = 1e-9;
    bool all_finite = true;
};

inline OuterResidualStats compute_outer_residuals(
    const FvmMeshLayout& mesh,
    const std::vector<int32_t>& region,
    bool has_fluid_cells,
    double rho,
    double tol_rel,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& p,
    const std::vector<double>& temp,
    const std::vector<double>& ux_prev,
    const std::vector<double>& uy_prev,
    const std::vector<double>& uz_prev,
    const std::vector<double>& p_prev,
    const std::vector<double>& t_prev,
    const std::vector<double>& face_mass,
    bool check_temp
) {
    OuterResidualStats st;
    const int64_t n_cells = mesh.n_cells;
    const int64_t n_faces = mesh.n_faces;

    int64_t n_fluid = 0;
    double p_sum = 0.0, t_sum = 0.0;
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (!std::isfinite(ux[si]) || !std::isfinite(uy[si]) || !std::isfinite(uz[si]) || !std::isfinite(p[si]) ||
            (check_temp && !std::isfinite(temp[si]))) {
            st.all_finite = false;
            return st;
        }
        if (region[si] == 0) {
            ++n_fluid;
            p_sum += p[si];
        }
        if (check_temp) t_sum += temp[si];
    }
    double max_fm = 0.0;
    double sum_area = 0.0;
    for (int64_t f = 0; f < n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        if (!std::isfinite(face_mass[sf])) {
            st.all_finite = false;
            return st;
        }
        max_fm = std::max(max_fm, std::abs(face_mass[sf]));
        sum_area += mesh.faces.area_mag[sf];
    }

    const double p_mean = (n_fluid > 0) ? (p_sum / static_cast<double>(n_fluid)) : 0.0;
    const double t_mean = (check_temp && n_cells > 0) ? (t_sum / static_cast<double>(n_cells)) : 0.0;

    double du2 = 0.0, u2 = 0.0, dp2 = 0.0, p_dev2 = 0.0, dt2 = 0.0, t_dev2 = 0.0;
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (region[si] == 0) {
            const double dux = ux[si] - ux_prev[si];
            const double duy = uy[si] - uy_prev[si];
            const double duz = uz[si] - uz_prev[si];
            du2 += dux * dux + duy * duy + duz * duz;
            u2 += ux[si] * ux[si] + uy[si] * uy[si] + uz[si] * uz[si];
            const double dpv = p[si] - p_prev[si];
            dp2 += dpv * dpv;
            const double pdev = p[si] - p_mean;
            p_dev2 += pdev * pdev;
        }
        if (check_temp) {
            const double dtv = temp[si] - t_prev[si];
            dt2 += dtv * dtv;
            const double tdev = temp[si] - t_mean;
            t_dev2 += tdev * tdev;
        }
    }

    const double u_rms = (n_fluid > 0) ? std::sqrt(u2 / static_cast<double>(n_fluid)) : 0.0;
    const double p_dyn_scale = std::sqrt(static_cast<double>(std::max<int64_t>(n_fluid, 1))) * rho * u_rms * u_rms;
    const double du_norm = std::sqrt(du2);
    const double u_norm = std::sqrt(u2);
    const double dp_norm = std::sqrt(dp2);
    const double p_scale = std::max(std::sqrt(p_dev2), p_dyn_scale);
    st.res_u = (du_norm <= 1e-14 && u_norm <= 1e-13) ? 0.0 : (du_norm / std::max(u_norm, 1e-30));
    st.res_p = (dp_norm <= 1e-14 && p_scale <= 1e-13) ? 0.0 : (dp_norm / std::max(p_scale, 1e-30));
    if (check_temp) {
        const double t_floor = std::sqrt(static_cast<double>(std::max<int64_t>(n_cells, 1)));
        st.res_t = std::sqrt(dt2) / std::max({std::sqrt(t_dev2), t_floor, 1e-30});
    }

    if (has_fluid_cells) {
        double max_div = 0.0, sum_div = 0.0;
        for (int64_t i = 0; i < n_cells; ++i) {
            if (region[static_cast<size_t>(i)] != 0) continue;
            double div_i = 0.0;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                div_i += static_cast<double>(mesh.cell_faces.signs[sk]) *
                         face_mass[static_cast<size_t>(mesh.cell_faces.faces[sk])];
            }
            max_div = std::max(max_div, std::abs(div_i));
            sum_div += div_i;
        }
        st.max_cont_err = max_div;
        st.mass_imb = sum_div;
    }
    const double mean_area = (n_faces > 0) ? (sum_area / static_cast<double>(n_faces)) : 1.0;
    const double m_ref = std::max({max_fm, rho * u_rms * mean_area, 1e-12});
    st.cont_tol = std::max(tol_rel * m_ref, 1e-9);
    return st;
}

inline std::vector<double> build_aa_block_inv_scale(
    const FvmMeshLayout& mesh,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& p,
    const std::vector<double>& face_mass,
    const std::vector<double>& temp,
    double rho,
    bool enable_energy
) {
    const size_t n4 = ux.size();
    const size_t nf_sz = face_mass.size();
    std::vector<double> inv_sc(4 * n4 + nf_sz + (enable_energy ? n4 : 0), 1.0);
    double u2_s = 0.0, p_mean = 0.0, t_mean = 0.0, fm2_s = 0.0, area2_s = 0.0;
    for (size_t i = 0; i < n4; ++i) {
        u2_s += ux[i] * ux[i] + uy[i] * uy[i] + uz[i] * uz[i];
        p_mean += p[i];
        if (enable_energy) t_mean += temp[i];
    }
    const double dn4 = static_cast<double>(std::max<size_t>(n4, 1));
    const double dnf = static_cast<double>(std::max<size_t>(nf_sz, 1));
    p_mean /= dn4;
    t_mean /= dn4;
    double p_dev2 = 0.0, t_dev2 = 0.0;
    for (size_t i = 0; i < n4; ++i) {
        const double pd = p[i] - p_mean;
        p_dev2 += pd * pd;
        if (enable_energy) { const double td = temp[i] - t_mean; t_dev2 += td * td; }
    }
    for (size_t f = 0; f < nf_sz; ++f) {
        fm2_s += face_mass[f] * face_mass[f];
        area2_s += mesh.faces.area_mag[f] * mesh.faces.area_mag[f];
    }
    const double u_sc = std::max(std::sqrt(u2_s / dn4), 1e-3);
    const double p_sc = std::max({std::sqrt(p_dev2 / dn4), rho * u_sc * u_sc, 1e-3});
    const double fm_sc = std::max({std::sqrt(fm2_s / dnf), rho * u_sc * std::sqrt(area2_s / dnf), 1e-6});
    const double t_sc = std::max(std::sqrt(t_dev2 / dn4), 1.0);
    const double wu = 1.0 / (u_sc * std::sqrt(3.0 * dn4));
    const double wp = 1.0 / (p_sc * std::sqrt(dn4));
    const double wfm = 1.0 / (fm_sc * std::sqrt(dnf));
    const double wt = 1.0 / (t_sc * std::sqrt(dn4));
    for (size_t i = 0; i < n4; ++i) {
        inv_sc[i] = wu; inv_sc[n4 + i] = wu; inv_sc[2 * n4 + i] = wu; inv_sc[3 * n4 + i] = wp;
    }
    for (size_t f = 0; f < nf_sz; ++f) inv_sc[4 * n4 + f] = wfm;
    if (enable_energy) {
        for (size_t i = 0; i < n4; ++i) inv_sc[4 * n4 + nf_sz + i] = wt;
    }
    return inv_sc;
}

inline void rebuild_face_velocity_history(
    const FvmMeshLayout& mesh,
    const std::vector<int32_t>& region,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& face_mass,
    double rho,
    std::vector<Vec3>& u_face_prev,
    std::vector<Vec3>& u_bar_prev
) {
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
        Vec3 ub{};
        if (nb >= 0 && region[static_cast<size_t>(pn)] == 0 && region[static_cast<size_t>(nb)] == 0) {
            const double beta = mesh.faces.beta[sf];
            ub = Vec3{ux[pn], uy[pn], uz[pn]} * (1.0 - beta) + Vec3{ux[nb], uy[nb], uz[nb]} * beta;
        } else if (nb < 0 && region[static_cast<size_t>(pn)] == 0) {
            ub = Vec3{ux[pn], uy[pn], uz[pn]};
        }
        const double smag2 = norm2(mesh.farea(f));
        if (smag2 > 1e-30) {
            const Vec3 sf_vec = mesh.farea(f);
            const double smag = std::sqrt(smag2);
            const Vec3 n_unit = sf_vec / smag;
            const double u_n = face_mass[sf] / (rho * smag);
            u_face_prev[sf] = (ub - n_unit * dot(ub, n_unit)) + n_unit * u_n;
            u_bar_prev[sf] = ub;
        }
    }
}

inline int64_t find_pressure_anchor_state(
    int64_t n_cells,
    int64_t n_faces,
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    bool has_fluid_cells,
    bool& need_anchor_out
) {
    const auto st = find_pressure_anchor_components(n_cells, n_faces, mesh, pm, region, has_fluid_cells);
    need_anchor_out = st.any_anchor;
    return st.first_anchor;
}

} // namespace cfd_solver
