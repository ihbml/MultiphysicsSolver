#pragma once

#include "fvm_bc_common.hpp"
#include "radiation_common.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace cfd_solver::rad {

struct BoundaryFaceAngularData {
    int64_t face_id = -1;
    int32_t patch_id = -1;
    Vec3 normal{};
    double C_half = kPi;
    std::vector<double> D_out;
    std::vector<double> D_in;
    std::vector<int32_t> refl_row_ptr;
    std::vector<int32_t> refl_col_m;
    std::vector<double> refl_weight;
};

struct OrdinateWavefront {
    std::vector<int64_t> level_ptr;
    std::vector<int64_t> level_cells;
    int32_t n_levels = 0;
    int32_t n_cycle_breaks = 0;
};

inline std::vector<OrdinateWavefront> build_fvdom_wavefronts(
    const FvmMeshLayout& mesh,
    const std::vector<int32_t>& region,
    const std::vector<DiscreteOrdinate>& dirs
) {
    const int64_t nc = mesh.n_cells;
    const int32_t n_dir = static_cast<int32_t>(dirs.size());
    std::vector<OrdinateWavefront> wfs(static_cast<size_t>(n_dir));

    for (int32_t l = 0; l < n_dir; ++l) {
        const Vec3 Ol = dirs[static_cast<size_t>(l)].dir;
        std::vector<std::vector<int64_t>> adj(static_cast<size_t>(nc));
        std::vector<int32_t> in_deg(static_cast<size_t>(nc), 0);

        for (int64_t f = 0; f < mesh.n_faces; ++f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t p = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            if (nb < 0 || region[static_cast<size_t>(p)] != 0 || region[static_cast<size_t>(nb)] != 0) continue;
            const double flux = dot(Ol, mesh.farea(f));
            if (flux > 1e-15) {
                adj[static_cast<size_t>(p)].push_back(nb);
                in_deg[static_cast<size_t>(nb)]++;
            } else if (flux < -1e-15) {
                adj[static_cast<size_t>(nb)].push_back(p);
                in_deg[static_cast<size_t>(p)]++;
            }
        }

        OrdinateWavefront& wf = wfs[static_cast<size_t>(l)];
        wf.level_cells.reserve(static_cast<size_t>(nc));
        wf.level_ptr.push_back(0);
        std::vector<uint8_t> vis(static_cast<size_t>(nc), 0);
        std::vector<int64_t> frontier;
        int64_t total_fluid = 0;
        for (int64_t c = 0; c < nc; ++c) {
            if (region[static_cast<size_t>(c)] != 0) continue;
            ++total_fluid;
            if (in_deg[static_cast<size_t>(c)] == 0) frontier.push_back(c);
        }

        int64_t vis_cnt = 0;
        int32_t breaks = 0;
        while (vis_cnt < total_fluid) {
            if (frontier.empty()) {
                int64_t best_c = -1;
                int32_t best_d = (std::numeric_limits<int32_t>::max)();
                for (int64_t c = 0; c < nc; ++c) {
                    const size_t sc = static_cast<size_t>(c);
                    if (region[sc] == 0 && !vis[sc] && in_deg[sc] < best_d) {
                        best_d = in_deg[sc];
                        best_c = c;
                    }
                }
                if (best_c < 0) break;
                frontier.push_back(best_c);
                ++breaks;
            }
            std::vector<int64_t> next_f;
            for (int64_t u : frontier) {
                const size_t su = static_cast<size_t>(u);
                if (vis[su]) continue;
                vis[su] = 1;
                wf.level_cells.push_back(u);
                ++vis_cnt;
            }
            for (int64_t u : frontier) {
                for (int64_t v : adj[static_cast<size_t>(u)]) {
                    const size_t sv = static_cast<size_t>(v);
                    if (!vis[sv] && --in_deg[sv] <= 0) next_f.push_back(v);
                }
            }
            wf.level_ptr.push_back(static_cast<int64_t>(wf.level_cells.size()));
            frontier = std::move(next_f);
        }
        wf.n_levels = static_cast<int32_t>(wf.level_ptr.size()) - 1;
        wf.n_cycle_breaks = breaks;
    }
    return wfs;
}

inline std::vector<BoundaryFaceAngularData> build_fvdom_boundary_angular(
    const FvmMeshLayout& mesh,
    const std::vector<int32_t>& region,
    const std::vector<DiscreteOrdinate>& dirs,
    bool enable_overhang,
    bool enable_sinkhorn
) {
    const int32_t n_dir = static_cast<int32_t>(dirs.size());
    std::vector<BoundaryFaceAngularData> out;
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t p = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
        bool is_fluid_bdy = false;
        Vec3 n_out{};
        int32_t pid = mesh.faces.patch_idx[sf];
        if (nb < 0 && region[static_cast<size_t>(p)] == 0) {
            is_fluid_bdy = true;
            n_out = normalize_safe(mesh.farea(f));
        } else if (nb >= 0 && (region[static_cast<size_t>(p)] == 0) != (region[static_cast<size_t>(nb)] == 0)) {
            is_fluid_bdy = true;
            n_out = (region[static_cast<size_t>(p)] == 0) ? normalize_safe(mesh.farea(f)) : -normalize_safe(mesh.farea(f));
            pid = -2; // internal fluid-solid interface
        }
        if (!is_fluid_bdy) continue;

        BoundaryFaceAngularData ba;
        ba.face_id = f;
        ba.patch_id = pid;
        ba.normal = n_out;
        ba.D_out.assign(static_cast<size_t>(n_dir), 0.0);
        ba.D_in.assign(static_cast<size_t>(n_dir), 0.0);

        for (int32_t l = 0; l < n_dir; ++l) {
            const auto& d = dirs[static_cast<size_t>(l)];
            const double cn = dot(d.dir, ba.normal);
            const double Fl = d.weight * cn;
            bool overhang = false;
            if (enable_overhang) {
                if (d.is_gl_rect) {
                    int n_pos = 0, n_neg = 0;
                    for (double muc : {d.mu_min, d.mu_max}) {
                        const double st = std::sqrt(std::max(0.0, 1.0 - muc * muc));
                        for (double phic : {d.phi_min, d.phi_max}) {
                            const double v = dot(Vec3{st * std::cos(phic), st * std::sin(phic), muc}, ba.normal);
                            if (v > 0.0) ++n_pos;
                            if (v < 0.0) ++n_neg;
                        }
                    }
                    overhang = (n_pos > 0 && n_neg > 0);
                } else {
                    const double sin_cone = std::sqrt(std::max(0.0, 1.0 - d.half_cone_cos * d.half_cone_cos));
                    overhang = (std::abs(cn) < sin_cone);
                }
            }
            if (!overhang) {
                if (Fl >= 0.0) ba.D_out[static_cast<size_t>(l)] = Fl;
                else ba.D_in[static_cast<size_t>(l)] = Fl;
            } else {
                constexpr int NP = 12;
                double raw_out = 0.0, raw_in = 0.0;
                if (d.is_gl_rect) {
                    const double dmu = (d.mu_max - d.mu_min) / NP, dph = (d.phi_max - d.phi_min) / NP, dw = dmu * dph;
                    for (int im = 0; im < NP; ++im) {
                        const double mup = d.mu_min + (im + 0.5) * dmu;
                        const double st = std::sqrt(std::max(0.0, 1.0 - mup * mup));
                        for (int ip = 0; ip < NP; ++ip) {
                            const double php = d.phi_min + (ip + 0.5) * dph;
                            const double vn = dot(Vec3{st * std::cos(php), st * std::sin(php), mup}, ba.normal);
                            if (vn > 0.0) raw_out += dw * vn;
                            else raw_in += dw * vn;
                        }
                    }
                } else {
                    const Vec3 up = (std::abs(d.dir.z) < 0.9) ? Vec3{0, 0, 1} : Vec3{1, 0, 0};
                    const Vec3 t1 = normalize_safe(cross_vec(up, d.dir));
                    const Vec3 t2 = cross_vec(d.dir, t1);
                    const double dw = d.weight / (NP * NP), omc = 1.0 - d.half_cone_cos;
                    for (int ir = 0; ir < NP; ++ir) {
                        const double ca = 1.0 - ((ir + 0.5) / NP) * omc;
                        const double sa = std::sqrt(std::max(0.0, 1.0 - ca * ca));
                        for (int ia = 0; ia < NP; ++ia) {
                            const double ang = (2.0 * kPi * (ia + 0.5)) / NP;
                            const Vec3 Op = normalize_safe(d.dir * ca + (t1 * std::cos(ang) + t2 * std::sin(ang)) * sa);
                            const double vn = dot(Op, ba.normal);
                            if (vn > 0.0) raw_out += dw * vn;
                            else raw_in += dw * vn;
                        }
                    }
                }
                if (Fl >= 0.0) {
                    ba.D_in[static_cast<size_t>(l)] = (std::min)(0.0, raw_in);
                    ba.D_out[static_cast<size_t>(l)] = Fl - ba.D_in[static_cast<size_t>(l)];
                } else {
                    ba.D_out[static_cast<size_t>(l)] = (std::max)(0.0, raw_out);
                    ba.D_in[static_cast<size_t>(l)] = Fl - ba.D_out[static_cast<size_t>(l)];
                }
            }
        }

        double s_out = 0.0, s_in = 0.0;
        for (int32_t l = 0; l < n_dir; ++l) {
            s_out += ba.D_out[static_cast<size_t>(l)];
            s_in += (-ba.D_in[static_cast<size_t>(l)]);
        }
        ba.C_half = (std::max)(0.5 * (s_out + s_in), 1e-30);

        std::vector<int32_t> in_list, out_list;
        for (int32_t l = 0; l < n_dir; ++l) {
            if (ba.D_in[static_cast<size_t>(l)] < -1e-15) in_list.push_back(l);
            if (ba.D_out[static_cast<size_t>(l)] > 1e-15) out_list.push_back(l);
        }
        const int ni = static_cast<int>(in_list.size()), no = static_cast<int>(out_list.size());
        std::vector<double> M(static_cast<size_t>(ni * no), 0.0);
        const double sig_a = std::sqrt(4.0 * kPi / (std::max)(n_dir, 1));
        for (int ii = 0; ii < ni; ++ii) {
            const int32_t l = in_list[static_cast<size_t>(ii)];
            const Vec3 ol = dirs[static_cast<size_t>(l)].dir;
            const Vec3 refl = ol - ba.normal * (2.0 * dot(ol, ba.normal));
            std::vector<std::pair<double, int>> cand;
            cand.reserve(static_cast<size_t>(no));
            for (int jj = 0; jj < no; ++jj) {
                const double cs = std::clamp(dot(refl, dirs[static_cast<size_t>(out_list[static_cast<size_t>(jj)])].dir), -1.0, 1.0);
                cand.push_back({std::acos(cs), jj});
            }
            std::sort(cand.begin(), cand.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            if (!cand.empty() && (!enable_sinkhorn || cand[0].first < 1e-10)) {
                M[static_cast<size_t>(ii * no + cand[0].second)] = -ba.D_in[static_cast<size_t>(l)];
            } else if (!cand.empty()) {
                const int kk = (std::min)(4, no);
                for (int t = 0; t < kk; ++t) {
                    const double ang = cand[static_cast<size_t>(t)].first;
                    M[static_cast<size_t>(ii * no + cand[static_cast<size_t>(t)].second)] = std::exp(-(ang * ang) / (0.5 * sig_a * sig_a)) + 1e-6;
                }
            }
        }
        if (enable_sinkhorn && ni > 0 && no > 0) {
            for (int jj = 0; jj < no; ++jj) {
                double cs_sum = 0.0;
                for (int ii = 0; ii < ni; ++ii) cs_sum += M[static_cast<size_t>(ii * no + jj)];
                if (cs_sum < 1e-15) {
                    const Vec3 om = dirs[static_cast<size_t>(out_list[static_cast<size_t>(jj)])].dir;
                    const Vec3 refl = om - ba.normal * (2.0 * dot(om, ba.normal));
                    std::vector<std::pair<double, int>> cand;
                    for (int ii = 0; ii < ni; ++ii) {
                        const double cs = std::clamp(dot(refl, dirs[static_cast<size_t>(in_list[static_cast<size_t>(ii)])].dir), -1.0, 1.0);
                        cand.push_back({std::acos(cs), ii});
                    }
                    std::sort(cand.begin(), cand.end());
                    const int kk = (std::min)(3, ni);
                    for (int t = 0; t < kk; ++t) {
                        const double ang = cand[static_cast<size_t>(t)].first;
                        M[static_cast<size_t>(cand[static_cast<size_t>(t)].second * no + jj)] += std::exp(-(ang * ang) / (0.5 * sig_a * sig_a)) + 1e-6;
                    }
                }
            }
            for (int sk = 0; sk < 80; ++sk) {
                for (int ii = 0; ii < ni; ++ii) {
                    double rs = 0.0;
                    for (int jj = 0; jj < no; ++jj) rs += M[static_cast<size_t>(ii * no + jj)];
                    if (rs > 1e-30) {
                        const double fac = (-ba.D_in[static_cast<size_t>(in_list[static_cast<size_t>(ii)])]) / rs;
                        for (int jj = 0; jj < no; ++jj) M[static_cast<size_t>(ii * no + jj)] *= fac;
                    }
                }
                for (int jj = 0; jj < no; ++jj) {
                    double cs = 0.0;
                    for (int ii = 0; ii < ni; ++ii) cs += M[static_cast<size_t>(ii * no + jj)];
                    if (cs > 1e-30) {
                        const double fac = ba.D_out[static_cast<size_t>(out_list[static_cast<size_t>(jj)])] / cs;
                        for (int ii = 0; ii < ni; ++ii) M[static_cast<size_t>(ii * no + jj)] *= fac;
                    }
                }
            }
        }
        ba.refl_row_ptr.assign(static_cast<size_t>(n_dir + 1), 0);
        std::vector<int32_t> in_pos(static_cast<size_t>(n_dir), -1);
        for (int ii = 0; ii < ni; ++ii) in_pos[static_cast<size_t>(in_list[static_cast<size_t>(ii)])] = ii;
        for (int32_t l = 0; l < n_dir; ++l) {
            ba.refl_row_ptr[static_cast<size_t>(l)] = static_cast<int32_t>(ba.refl_col_m.size());
            const int ii = in_pos[static_cast<size_t>(l)];
            if (ii >= 0) {
                const double dmag = -ba.D_in[static_cast<size_t>(l)];
                for (int jj = 0; jj < no; ++jj) {
                    const double v = M[static_cast<size_t>(ii * no + jj)];
                    if (v > 1e-16 && dmag > 1e-30) {
                        ba.refl_col_m.push_back(out_list[static_cast<size_t>(jj)]);
                        ba.refl_weight.push_back(v / dmag);
                    }
                }
            }
        }
        ba.refl_row_ptr[static_cast<size_t>(n_dir)] = static_cast<int32_t>(ba.refl_col_m.size());
        out.push_back(std::move(ba));
    }
    return out;
}

inline void solve_radiation_fvdom(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const SolverRadiationConfigC& rcfg,
    const std::vector<double>& patch_eps,
    const std::vector<double>& patch_spec,
    const std::vector<double>& temp,
    std::vector<double>& g_out,
    std::vector<double>& rad_diag_out,
    std::vector<double>& rad_rhs_out,
    std::vector<double>& q_rad_patch_out,
    int& total_sweeps_acc
) {
    const int64_t nc = mesh.n_cells;
    const size_t ncu = static_cast<size_t>(nc);
    const auto dirs = build_sn_quadrature(rcfg.sn_order > 0 ? rcfg.sn_order : 4);
    const int32_t n_dir = static_cast<int32_t>(dirs.size());
    const auto wfs = build_fvdom_wavefronts(mesh, region, dirs);
    const auto bdy = build_fvdom_boundary_angular(mesh, region, dirs, rcfg.enable_overhang_pixelation != 0, rcfg.enable_specular_sinkhorn != 0);
    const size_t n_bdy = bdy.size();

    std::vector<int32_t> face_to_bdy(static_cast<size_t>(mesh.n_faces), -1);
    for (size_t b = 0; b < n_bdy; ++b) face_to_bdy[static_cast<size_t>(bdy[b].face_id)] = static_cast<int32_t>(b);

    const double n_ref = (rcfg.refractive_index > 0.0) ? rcfg.refractive_index : 1.0;
    const double n2_sb = n_ref * n_ref * kSigmaSB;
    const double a_gray = std::max(rcfg.absorption_coeff, 0.0);
    const double sig_s = std::max(rcfg.scattering_coeff, 0.0);
    const double g_aniso = std::clamp(rcfg.phase_anisotropy, -1.0, 1.0);
    const double eps_def = (rcfg.wall_emissivity >= 0.0) ? std::clamp(rcfg.wall_emissivity, 0.0, 1.0) : 0.8;
    const double spec_def = std::clamp(rcfg.wall_specularity, 0.0, 1.0);
    const int max_it = (rcfg.max_rad_iters > 0) ? rcfg.max_rad_iters : 120;
    const int aa_depth = std::clamp(rcfg.aa_depth > 0 ? rcfg.aa_depth : 6, 0, 12);
    const double tol = (rcfg.rad_tol > 0.0) ? rcfg.rad_tol : 1e-10;
    const int n_bands = (rcfg.enable_wsggm == 1 || rcfg.enable_wsggm == 2) ? 4 : ((rcfg.enable_wsggm == 3) ? 5 : 1);

    std::vector<double> G_tot(ncu, 0.0), a_eff(ncu, (n_bands > 1) ? 0.0 : a_gray);
    q_rad_patch_out.assign(pm.patches.size(), 0.0);

    std::vector<double> I_fld(static_cast<size_t>(n_dir) * ncu, 0.0);
    std::vector<double> G_band(ncu, 0.0), I_b(ncu, 0.0), a_band(ncu, a_gray);
    std::vector<double> I_wall(n_bdy * static_cast<size_t>(n_dir), 0.0);

    for (int band = 0; band < n_bands; ++band) {
        for (size_t c = 0; c < ncu; ++c) {
            if (region[c] != 0) continue;
            const double ib_full = n2_sb * std::pow(std::max(temp[c], 1.0), 4.0) / kPi;
            if (n_bands == 1) {
                a_band[c] = a_gray;
                I_b[c] = ib_full;
            } else {
                const auto ws = eval_wsggm(rcfg.enable_wsggm, temp[c], rcfg.wsggm_p_pa > 0.0 ? rcfg.wsggm_p_pa : 101325.0,
                                           rcfg.wsggm_x_h2o, rcfg.wsggm_x_co2);
                a_band[c] = ws.a_k[static_cast<size_t>(band)];
                I_b[c] = ws.w_k[static_cast<size_t>(band)] * ib_full;
            }
            if (band == 0 && n_bands == 1) a_eff[c] = a_band[c];
        }
        std::fill(I_fld.begin(), I_fld.end(), 0.0);
        std::fill(G_band.begin(), G_band.end(), 0.0);

        auto update_walls = [&]() {
            for (size_t b = 0; b < n_bdy; ++b) {
                const auto& ba = bdy[b];
                const int64_t f = ba.face_id;
                const int64_t p_cell = (region[static_cast<size_t>(mesh.faces.owner[static_cast<size_t>(f)])] == 0)
                    ? mesh.faces.owner[static_cast<size_t>(f)] : mesh.faces.neighbor[static_cast<size_t>(f)];
                const int64_t o_cell = (p_cell == mesh.faces.owner[static_cast<size_t>(f)])
                    ? mesh.faces.neighbor[static_cast<size_t>(f)] : mesh.faces.owner[static_cast<size_t>(f)];
                const int32_t pi = ba.patch_id;
                double eps = eps_def, f_spec = spec_def, tw = temp[static_cast<size_t>(p_cell)];
                bool is_sym = false;
                if (pi >= 0 && static_cast<size_t>(pi) < pm.patches.size()) {
                    const auto& pbc = pm.patches[static_cast<size_t>(pi)];
                    if (pbc.bc_type == BC_EMPTY || pbc.bc_type == BC_SYMMETRY) {
                        is_sym = true;
                    } else {
                        if (static_cast<size_t>(pi) < patch_eps.size() && patch_eps[static_cast<size_t>(pi)] >= 0.0) {
                            eps = std::clamp(patch_eps[static_cast<size_t>(pi)], 0.0, 1.0);
                        }
                        if (static_cast<size_t>(pi) < patch_spec.size() && patch_spec[static_cast<size_t>(pi)] >= 0.0) {
                            f_spec = std::clamp(patch_spec[static_cast<size_t>(pi)], 0.0, 1.0);
                        }
                        if ((pbc.bc_type == BC_WALL_NOSLIP || pbc.bc_type == BC_MOVING_WALL || pbc.bc_type == BC_INLET_VELOCITY) &&
                            pbc.t_bc_type == TBC_FIXED_VALUE) {
                            tw = pbc.t_val;
                        }
                    }
                } else if (o_cell >= 0) {
                    tw = 0.5 * (temp[static_cast<size_t>(p_cell)] + temp[static_cast<size_t>(o_cell)]);
                }
                if (is_sym) { eps = 0.0; f_spec = 1.0; }

                // Porting fix #2: read wall WSGGM weight from adjacent owner cell p_cell (never hardcoded index 0)
                double ib_w = n2_sb * std::pow(std::max(tw, 1.0), 4.0) / kPi;
                if (n_bands > 1) {
                    const auto ws = eval_wsggm(rcfg.enable_wsggm, temp[static_cast<size_t>(p_cell)],
                                               rcfg.wsggm_p_pa > 0.0 ? rcfg.wsggm_p_pa : 101325.0,
                                               rcfg.wsggm_x_h2o, rcfg.wsggm_x_co2);
                    ib_w *= ws.w_k[static_cast<size_t>(band)];
                }
                double q_in = 0.0;
                for (int32_t m = 0; m < n_dir; ++m) {
                    const double d_o = ba.D_out[static_cast<size_t>(m)];
                    if (d_o > 0.0) q_in += d_o * I_fld[static_cast<size_t>(m) * ncu + static_cast<size_t>(p_cell)];
                }
                // Porting fix #3: optional exact_isotherm_bc uses eps * ib_w (preserving I === Ib when Tw = Tgas)
                const double emit_fac = (rcfg.exact_isotherm_bc != 0) ? 1.0 : (kPi / ba.C_half);
                const double diff_term = eps * emit_fac * ib_w + ((1.0 - eps) * (1.0 - f_spec) / ba.C_half) * q_in;
                for (int32_t l = 0; l < n_dir; ++l) {
                    const size_t wi = b * static_cast<size_t>(n_dir) + static_cast<size_t>(l);
                    if (ba.D_in[static_cast<size_t>(l)] < 0.0) {
                        double i_refl = 0.0;
                        if (f_spec > 0.0) {
                            for (int32_t p = ba.refl_row_ptr[static_cast<size_t>(l)]; p < ba.refl_row_ptr[static_cast<size_t>(l + 1)]; ++p) {
                                i_refl += ba.refl_weight[static_cast<size_t>(p)] *
                                          I_fld[static_cast<size_t>(ba.refl_col_m[static_cast<size_t>(p)]) * ncu + static_cast<size_t>(p_cell)];
                            }
                        }
                        I_wall[wi] = diff_term + (1.0 - eps) * f_spec * i_refl;
                    } else {
                        I_wall[wi] = 0.0;
                    }
                }
            }
        };

        const size_t vlen = ncu + n_bdy * static_cast<size_t>(n_dir);
        std::vector<double> x_cur(vlen), f_cur(vlen), x_last(vlen), f_last(vlen);
        std::vector<std::vector<double>> dx_hist, df_hist;
        update_walls();

        for (int outer = 1; outer <= max_it; ++outer) {
            std::copy(G_band.begin(), G_band.end(), x_cur.begin());
            std::copy(I_wall.begin(), I_wall.end(), x_cur.begin() + static_cast<std::vector<double>::difference_type>(ncu));

            for (int32_t l = 0; l < n_dir; ++l) {
                const Vec3 Ol = dirs[static_cast<size_t>(l)].dir;
                const double wl = dirs[static_cast<size_t>(l)].weight;
                const auto& wf = wfs[static_cast<size_t>(l)];
                double* Il = I_fld.data() + static_cast<size_t>(l) * ncu;
                for (int32_t lvl = 0; lvl < wf.n_levels; ++lvl) {
                    const int64_t lb = wf.level_ptr[static_cast<size_t>(lvl)];
                    const int64_t le = wf.level_ptr[static_cast<size_t>(lvl + 1)];
                    std::atomic<bool> failed{false};
                    #pragma omp parallel for schedule(static) if ((le - lb) > 64)
                    for (int64_t idx_c = lb; idx_c < le; ++idx_c) {
                        if (failed.load(std::memory_order_relaxed)) continue;
                        try {
                            const int64_t c = wf.level_cells[static_cast<size_t>(idx_c)];
                            const size_t sc = static_cast<size_t>(c);
                            const double V = std::max(mesh.volume[sc], 1e-30);
                            double in_scat = 0.0;
                            if (sig_s > 0.0) {
                                if (std::abs(g_aniso) < 1e-14) in_scat = sig_s * G_band[sc] / (4.0 * kPi);
                                else {
                                    double s = 0.0;
                                    for (int32_t m = 0; m < n_dir; ++m) {
                                        s += dirs[static_cast<size_t>(m)].weight * (1.0 + g_aniso * dot(Ol, dirs[static_cast<size_t>(m)].dir)) *
                                             I_fld[static_cast<size_t>(m) * ncu + sc];
                                    }
                                    in_scat = sig_s * s / (4.0 * kPi);
                                }
                            }
                            double diag = (a_band[sc] + sig_s) * V;
                            double rhs = (a_band[sc] * I_b[sc] + in_scat) * V;
                            int64_t r0 = 0, r1 = 0;
                            mesh.cell_faces.row_bounds(c, r0, r1);
                            for (int64_t k = r0; k < r1; ++k) {
                                const size_t sk = static_cast<size_t>(k);
                                const int64_t f = mesh.cell_faces.faces[sk];
                                const size_t sf = static_cast<size_t>(f);
                                const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                                const int64_t other = (mesh.faces.owner[sf] == c) ? mesh.faces.neighbor[sf] : mesh.faces.owner[sf];
                                const int32_t bi = face_to_bdy[sf];
                                if (bi >= 0) {
                                    const auto& ba = bdy[static_cast<size_t>(bi)];
                                    const double Aw = mesh.faces.area_mag[sf];
                                    diag += Aw * (ba.D_out[static_cast<size_t>(l)] / wl);
                                    rhs += Aw * ((-ba.D_in[static_cast<size_t>(l)]) / wl) *
                                           I_wall[static_cast<size_t>(bi) * static_cast<size_t>(n_dir) + static_cast<size_t>(l)];
                                } else if (other >= 0) {
                                    const double flux = sgn * dot(Ol, mesh.farea(f));
                                    if (flux >= 0.0) diag += flux;
                                    else rhs += (-flux) * Il[static_cast<size_t>(other)];
                                }
                            }
                            Il[sc] = (diag > 1e-30) ? (rhs / diag) : 0.0;
                        } catch (...) {
                            failed.store(true, std::memory_order_relaxed);
                        }
                    }
                    if (failed.load()) throw std::runtime_error("OpenMP failure in solve_radiation_fvdom");
                }
            }

            std::fill(G_band.begin(), G_band.end(), 0.0);
            for (int32_t l = 0; l < n_dir; ++l) {
                const double wl = dirs[static_cast<size_t>(l)].weight;
                const double* Il = I_fld.data() + static_cast<size_t>(l) * ncu;
                for (size_t c = 0; c < ncu; ++c) G_band[c] += wl * Il[c];
            }
            update_walls();
            ++total_sweeps_acc;

            std::copy(G_band.begin(), G_band.end(), f_cur.begin());
            std::copy(I_wall.begin(), I_wall.end(), f_cur.begin() + static_cast<std::vector<double>::difference_type>(ncu));
            double max_d = 0.0, max_s = 1.0;
            for (size_t i = 0; i < vlen; ++i) {
                f_cur[i] -= x_cur[i];
                max_d = (std::max)(max_d, std::abs(f_cur[i]));
                max_s = (std::max)(max_s, std::abs(x_cur[i] + f_cur[i]));
            }
            if ((max_d / max_s) < tol) break;

            if (aa_depth > 0) {
                if (outer > 1) {
                    std::vector<double> dx(vlen), df(vlen);
                    for (size_t i = 0; i < vlen; ++i) { dx[i] = x_cur[i] - x_last[i]; df[i] = f_cur[i] - f_last[i]; }
                    if (static_cast<int>(dx_hist.size()) >= aa_depth) { dx_hist.erase(dx_hist.begin()); df_hist.erase(df_hist.begin()); }
                    dx_hist.push_back(std::move(dx)); df_hist.push_back(std::move(df));
                }
                x_last = x_cur; f_last = f_cur;
                if (!df_hist.empty()) {
                    const int k = static_cast<int>(df_hist.size());
                    std::vector<double> Gm(static_cast<size_t>(k * k), 0.0), ra(static_cast<size_t>(k), 0.0);
                    double ds = 0.0;
                    for (int i = 0; i < k; ++i) {
                        for (int j = i; j < k; ++j) {
                            double s = 0.0;
                            for (size_t p = 0; p < vlen; ++p) s += df_hist[static_cast<size_t>(i)][p] * df_hist[static_cast<size_t>(j)][p];
                            Gm[static_cast<size_t>(i * k + j)] = Gm[static_cast<size_t>(j * k + i)] = s;
                        }
                        ds = (std::max)(ds, Gm[static_cast<size_t>(i * k + i)]);
                        double rv = 0.0;
                        for (size_t p = 0; p < vlen; ++p) rv += df_hist[static_cast<size_t>(i)][p] * f_cur[p];
                        ra[static_cast<size_t>(i)] = rv;
                    }
                    for (int i = 0; i < k; ++i) Gm[static_cast<size_t>(i * k + i)] += 1e-14 * (std::max)(1.0, ds);
                    if (solve_dense_lu_small(k, Gm, ra)) {
                        std::vector<double> cand(vlen);
                        bool cand_ok = true;
                        for (size_t p = 0; p < vlen; ++p) {
                            double val = x_cur[p] + f_cur[p];
                            for (int i = 0; i < k; ++i) val -= ra[static_cast<size_t>(i)] * (dx_hist[static_cast<size_t>(i)][p] + df_hist[static_cast<size_t>(i)][p]);
                            if (!std::isfinite(val)) { cand_ok = false; break; }
                            cand[p] = (std::max)(0.0, val);
                        }
                        if (cand_ok) {
                            x_cur.swap(cand);
                            std::copy(x_cur.begin(), x_cur.begin() + static_cast<std::vector<double>::difference_type>(ncu), G_band.begin());
                            std::copy(x_cur.begin() + static_cast<std::vector<double>::difference_type>(ncu), x_cur.end(), I_wall.begin());
                        }
                    }
                }
            }
        }

        for (size_t c = 0; c < ncu; ++c) G_tot[c] += G_band[c];
        for (size_t b = 0; b < n_bdy; ++b) {
            const auto& ba = bdy[b];
            if (ba.patch_id < 0 || static_cast<size_t>(ba.patch_id) >= q_rad_patch_out.size()) continue;
            const int64_t f = ba.face_id;
            const int64_t p_cell = (region[static_cast<size_t>(mesh.faces.owner[static_cast<size_t>(f)])] == 0)
                ? mesh.faces.owner[static_cast<size_t>(f)] : mesh.faces.neighbor[static_cast<size_t>(f)];
            double qin = 0.0, qout = 0.0;
            for (int32_t l = 0; l < n_dir; ++l) {
                qin += ba.D_out[static_cast<size_t>(l)] * I_fld[static_cast<size_t>(l) * ncu + static_cast<size_t>(p_cell)];
                qout += (-ba.D_in[static_cast<size_t>(l)]) * I_wall[b * static_cast<size_t>(n_dir) + static_cast<size_t>(l)];
            }
            q_rad_patch_out[static_cast<size_t>(ba.patch_id)] += (qout - qin) * mesh.faces.area_mag[static_cast<size_t>(f)];
        }
        if (n_bands > 1) {
            for (size_t c = 0; c < ncu; ++c) {
                if (region[c] != 0) continue;
                const auto ws = eval_wsggm(rcfg.enable_wsggm, temp[c], rcfg.wsggm_p_pa > 0.0 ? rcfg.wsggm_p_pa : 101325.0,
                                           rcfg.wsggm_x_h2o, rcfg.wsggm_x_co2);
                a_eff[c] += ws.w_k[static_cast<size_t>(band)] * ws.a_k[static_cast<size_t>(band)];
            }
        }
    }

    g_out = std::move(G_tot);
    rad_diag_out.assign(ncu, 0.0);
    rad_rhs_out.assign(ncu, 0.0);
    for (size_t c = 0; c < ncu; ++c) {
        if (region[c] != 0) continue;
        const double v_i = std::max(mesh.volume[c], 1e-30);
        const double ts = std::max(temp[c], 1.0);
        const double eb4 = 4.0 * n2_sb * std::pow(ts, 4.0);
        rad_diag_out[c] = 16.0 * a_eff[c] * n2_sb * (ts * ts * ts) * v_i;
        rad_rhs_out[c] = a_eff[c] * (g_out[c] + 3.0 * eb4) * v_i;
    }
}

} // namespace cfd_solver::rad
