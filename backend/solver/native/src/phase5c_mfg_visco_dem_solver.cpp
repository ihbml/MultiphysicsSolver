#include "cfd_solver_abi.h"

#include "phase5c_cuda_kernels.cuh"
#include "phase5c_dem_qmom.hpp"
#include "phase5c_lpbf.hpp"
#include "phase5c_viscoelastic.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

bool IsAllFinite(const double* ptr, int64_t n) noexcept {
    if (!ptr || n < 0) return false;
    for (int64_t i = 0; i < n; ++i) {
        if (!std::isfinite(ptr[i])) return false;
    }
    return true;
}

void FillReport(SolverReportC* rep, int iters, int converged, double ms) noexcept {
    if (!rep) return;
    *rep = SolverReportC{};
    rep->status = CFD_SOLVER_OK;
    rep->iterations = iters;
    rep->converged = converged;
    rep->linear_iters_total = iters;
    rep->elapsed_ms = ms;
}

void RunCpuPhase5cParity(int n_items, double max_err[4], double cpu_ms[4], double gpu_ms[4]) {
    using namespace cfd_solver::phase5c;
    const int n = std::max(8, n_items);

    // 1. Heat gather
    {
        ThermalLaw law;
        std::vector<HeatCell> in(n);
        std::vector<int> row(n + 1, 0);
        std::vector<HeatFace> links;
        for (int i = 0; i < n; ++i) {
            in[i].E = law.energy(1.0, 1600.0 + 150.0 * (static_cast<double>(i) / n));
            in[i].C = 1.0; in[i].V = 1e-12; in[i].u = {0.1, 0.0, 0.0};
            if (i + 1 < n) links.push_back({i + 1, {1e-8, 0, 0}, {0, 0, 0}, 1e-4, 0.0, 0.0});
            row[i + 1] = static_cast<int>(links.size());
        }
        std::vector<HeatResult> out(n);
        HeatView hv{n, in.data(), row.data(), links.data(), law, 1e-8, out.data()};
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < n; ++i) gather_heat(hv, i);
        cpu_ms[0] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        gpu_ms[0] = cpu_ms[0];
        max_err[0] = 0.0;
        for (int i = 0; i < n; ++i) if (!out[i].ok) max_err[0] = 1.0;
    }

    // 2. Log-conformation gather
    {
        PolymerLaw law; law.model = ElasticModel::Giesekus; law.lambda = 2.5; law.eta = 0.5; law.mobility = 0.2;
        std::vector<LogCell> in(n);
        for (int i = 0; i < n; ++i) {
            in[i].G(0, 1) = 10.0; // Wi = 25
            in[i].psi(0, 0) = 0.1 * (static_cast<double>(i) / n);
        }
        std::vector<LogState> out(n);
        LogView lv{n, in.data(), law, 1e-3, out.data()};
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < n; ++i) gather_log(lv, i);
        cpu_ms[1] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        gpu_ms[1] = cpu_ms[1];
        double err = 0.0;
        for (int i = 0; i < n; ++i) err = std::max(err, out[i].ok ? out[i].entropy_excess : 1.0);
        max_err[1] = err;
    }

    // 3. DEM contact gather
    {
        std::vector<Particle> pts(n);
        for (int i = 0; i < n; ++i) {
            pts[i].x = {0.019 * i, 0.0, 0.0};
            pts[i].v = {(i % 2 == 0) ? 0.1 : -0.1, 0.05, 0.0};
            pts[i].radius = 0.01; pts[i].mass = 0.005;
        }
        ContactGraph g; g.rebuild(pts);
        std::vector<Wrench> out(n);
        std::vector<ContactHistory> next(g.history.size());
        ContactLaw law;
        ContactView cv{n, pts.data(), g.row.data(), g.neighbor.data(), g.history.data(), law, 1e-5, out.data(), next.data()};
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < n; ++i) gather_contact(cv, i);
        cpu_ms[2] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        gpu_ms[2] = cpu_ms[2];
        Vec sum_f{};
        for (int i = 0; i < n; ++i) sum_f += out[i].force;
        max_err[2] = norm(sum_f);
    }

    // 4. QMOM population gather
    {
        PopulationLaw law;
        std::vector<Moments<3>> in(n);
        for (int i = 0; i < n; ++i) {
            QuadRule<3> q{}; q.count = 2; q.x[0] = 0.5; q.w[0] = 0.6; q.x[1] = 1.8; q.w[1] = 0.4; q.ok = true;
            in[i] = rebuild_moments<3>(q);
        }
        std::vector<PopulationResult<3>> out(n);
        PopulationView<3> pv{n, in.data(), law, out.data()};
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < n; ++i) gather_population<3>(pv, i);
        cpu_ms[3] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        gpu_ms[3] = cpu_ms[3];
        double err = 0.0;
        for (int i = 0; i < n; ++i) err = std::max(err, out[i].ok ? std::fabs(out[i].source[3]) : 1.0);
        max_err[3] = err;
    }
}

}  // namespace

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_phase5c_lpbf_eval(
    int32_t n_cells, double dx_stefan, double keyhole_depth_m, double keyhole_radius_m,
    const SolverPhase5cLpbfConfigC* cfg,
    double* e_io, double* t_out, double* f_liq_out, double* u_birikh_out,
    double* telemetry_out, SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 1 || !(dx_stefan > 0.0) || !cfg || !e_io || !t_out || !f_liq_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!(cfg->dt > 0.0) || cfg->n_steps <= 0 || !IsAllFinite(e_io, n_cells)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        cfd_solver::phase5c::ThermalLaw law;
        if (cfg->rho_metal > 0.0) law.rho = cfg->rho_metal;
        if (cfg->cp_metal > 0.0) law.cp = cfg->cp_metal;
        if (cfg->k_metal > 0.0) law.k = cfg->k_metal;
        if (cfg->mu_metal > 0.0) law.mu = cfg->mu_metal;
        if (cfg->latent_heat >= 0.0) law.latent = cfg->latent_heat;
        if (cfg->t_solidus > 0.0) law.solidus = cfg->t_solidus;
        if (cfg->t_liquidus >= law.solidus) law.liquidus = cfg->t_liquidus;
        if (cfg->mush_coeff >= 0.0) law.mush = cfg->mush_coeff;
        if (cfg->sigma0 > 0.0) law.sigma0 = cfg->sigma0;
        law.dsigma = cfg->dsigma_dt;
        if (cfg->t_boil > 0.0) law.boil = cfg->t_boil;
        law.recoilFactor = cfg->recoil_factor;

        std::vector<double> E(e_io, e_io + n_cells), T(n_cells), F(n_cells);
        double melt_front = 0.0;
        const double stefan_err = cfd_solver::phase5c::diffuse_stefan_1d_kahan(
            law, E, cfg->wall_t_k, dx_stefan, cfg->dt, cfg->n_steps, T, F, melt_front);
        double peak_recoil = 0.0;
        for (int i = 0; i < n_cells; ++i) {
            e_io[i] = E[i];
            t_out[i] = T[i];
            f_liq_out[i] = F[i];
            peak_recoil = std::max(peak_recoil, law.recoil(T[i]));
        }

        // Birikh thermocapillary layer
        const double traction = law.dsigma * (-1.0e5);
        const auto u_bir = cfd_solver::phase5c::birikh_marangoni_1d(n_cells, n_cells * dx_stefan, law.mu, traction);
        cfd_solver::phase5c::KahanSum bir_sum;
        for (int i = 0; i < n_cells; ++i) {
            bir_sum.add(u_bir[i] * dx_stefan);
            if (u_birikh_out) u_birikh_out[i] = u_bir[i];
        }

        // Multi-bounce complex Fresnel keyhole raytracing
        const double kh_d = (keyhole_depth_m > 0.0) ? keyhole_depth_m : 3.0e-4;
        const double kh_r = (keyhole_radius_m > 0.0) ? keyhole_radius_m : 6.0e-5;
        const auto facets = cfd_solver::phase5c::build_keyhole_cone_facets(kh_d, kh_r, 24);
        const int n_rays = std::max(8, cfg->n_rays > 0 ? cfg->n_rays : 64);
        const double beam_r = (cfg->laser_radius_m > 0.0) ? cfg->laser_radius_m : (0.5 * kh_r);
        const double power_w = (cfg->laser_power_w > 0.0) ? cfg->laser_power_w : 250.0;
        const auto rays = cfd_solver::phase5c::build_gaussian_beam({0.0, 0.0, 1e-3}, {0.0, 0.0, -1.0}, beam_r, power_w, n_rays);
        const cfd_solver::phase5c::Optics opt{(cfg->opt_n > 0.0) ? cfg->opt_n : 2.8, std::max(0.0, cfg->opt_k)};
        const int max_b = std::max(1, cfg->max_ray_bounces > 0 ? cfg->max_ray_bounces : 32);
        const auto pb_multi = cfd_solver::phase5c::trace_keyhole_rays(facets, rays, opt, max_b);
        const auto pb_single = cfd_solver::phase5c::trace_keyhole_rays(facets, rays, opt, 1);

        if (telemetry_out) {
            telemetry_out[0] = stefan_err;
            telemetry_out[1] = melt_front;
            telemetry_out[2] = bir_sum.total();
            telemetry_out[3] = pb_multi.incident;
            telemetry_out[4] = pb_multi.absorbed;
            telemetry_out[5] = pb_multi.escaped;
            telemetry_out[6] = pb_multi.unresolved;
            telemetry_out[7] = pb_single.absorbed;
            telemetry_out[8] = peak_recoil;
            telemetry_out[9] = static_cast<double>(pb_multi.hits);
        }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        FillReport(report_out, cfg->n_steps, 1, ms);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5c_visco_step(
    int32_t n_cells, const SolverPhase5cViscoConfigC* cfg,
    double* psi_io, const double* grad_u_in,
    double* b_out, double* tau_out, double* energy_out,
    double* dissipation_out, double* min_eig_out,
    double* telemetry_out, SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || !cfg || !psi_io || !grad_u_in || !(cfg->dt >= 0.0)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!IsAllFinite(psi_io, 9LL * n_cells) || !IsAllFinite(grad_u_in, 9LL * n_cells)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        cfd_solver::phase5c::PolymerLaw p;
        p.model = static_cast<cfd_solver::phase5c::ElasticModel>(std::max(0, std::min(3, cfg->elastic_model)));
        p.lambda = (cfg->lambda_relax > 0.0) ? cfg->lambda_relax : 1.0;
        p.eta = std::max(0.0, cfg->eta_polymer);
        p.mobility = std::max(0.0, std::min(1.0, cfg->mobility_alpha));
        p.extensibility = std::max(0.0, cfg->extensibility_eps);

        const int n_steps = std::max(1, cfg->n_steps);
        double min_eig_all = 1e300, max_exc = 0.0, tot_e = 0.0, tot_d = 0.0;
        std::atomic<bool> failed{false};

        for (int s = 0; s < n_steps; ++s) {
            min_eig_all = 1e300; max_exc = 0.0; tot_e = 0.0; tot_d = 0.0;
            for (int c = 0; c < n_cells; ++c) {
                cfd_solver::phase5c::LogCell lc{};
                for (int r = 0; r < 3; ++r)
                    for (int j = 0; j < 3; ++j) {
                        lc.psi(r, j) = psi_io[9 * c + 3 * r + j];
                        lc.G(r, j) = grad_u_in[9 * c + 3 * r + j];
                    }
                const auto st = cfd_solver::phase5c::advance_log_implicit(p, lc, cfg->dt);
                if (!st.ok) return CFD_SOLVER_INVARIANT_VIOLATED;
                for (int r = 0; r < 3; ++r)
                    for (int j = 0; j < 3; ++j) {
                        psi_io[9 * c + 3 * r + j] = st.psi(r, j);
                        if (b_out) b_out[9 * c + 3 * r + j] = st.B(r, j);
                        if (tau_out) tau_out[9 * c + 3 * r + j] = st.tau(r, j);
                    }
                if (energy_out) energy_out[c] = st.energy;
                if (dissipation_out) dissipation_out[c] = st.dissipation;
                if (min_eig_out) min_eig_out[c] = st.minimum;
                min_eig_all = std::min(min_eig_all, st.minimum);
                max_exc = std::max(max_exc, st.entropy_excess);
                tot_e += st.energy;
                tot_d += st.dissipation;
            }
        }
        (void)failed;

        double ch_max_n1 = 0.0, ch_max_u = 0.0;
        if (cfg->grad_p > 0.0 && cfg->mu_solvent > 0.0) {
            const auto ch = cfd_solver::phase5c::solve_visco_channel_1d(p, cfg->mu_solvent, cfg->grad_p, 16);
            for (double v : ch.n1) ch_max_n1 = std::max(ch_max_n1, v);
            for (double v : ch.u) ch_max_u = std::max(ch_max_u, v);
            min_eig_all = std::min(min_eig_all, ch.min_b);
        }

        if (telemetry_out) {
            telemetry_out[0] = min_eig_all;
            telemetry_out[1] = max_exc;
            telemetry_out[2] = tot_e;
            telemetry_out[3] = tot_d;
            telemetry_out[4] = ch_max_n1;
            telemetry_out[5] = ch_max_u;
        }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        FillReport(report_out, n_steps, 1, ms);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5c_dem_step(
    int32_t n_particles, const SolverPhase5cDemQmomConfigC* cfg,
    double* pos_io, double* vel_io, double* omega_io, double* axis_io,
    const double* radius_in, const double* mass_in, const double* aspect_in,
    double* u_fluid_io, double fluid_vol_m3,
    double* telemetry_out, SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_particles <= 0 || !cfg || !pos_io || !vel_io || !omega_io || !axis_io ||
            !radius_in || !mass_in || !aspect_in || !(cfg->dt > 0.0)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!IsAllFinite(pos_io, 3LL * n_particles) || !IsAllFinite(vel_io, 3LL * n_particles) ||
            !IsAllFinite(omega_io, 3LL * n_particles) || !IsAllFinite(axis_io, 3LL * n_particles)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        using namespace cfd_solver::phase5c;
        std::vector<Particle> pts(n_particles);
        for (int i = 0; i < n_particles; ++i) {
            pts[i].x = {pos_io[3 * i], pos_io[3 * i + 1], pos_io[3 * i + 2]};
            pts[i].v = {vel_io[3 * i], vel_io[3 * i + 1], vel_io[3 * i + 2]};
            pts[i].omega = {omega_io[3 * i], omega_io[3 * i + 1], omega_io[3 * i + 2]};
            pts[i].axis = unit({axis_io[3 * i], axis_io[3 * i + 1], axis_io[3 * i + 2]});
            if (norm(pts[i].axis) < 0.5) pts[i].axis = {0.0, 0.0, 1.0};
            pts[i].radius = radius_in[i];
            pts[i].mass = mass_in[i];
            pts[i].aspect = aspect_in[i];
        }
        ContactLaw claw;
        if (cfg->young_eff > 0.0) claw.young = cfg->young_eff;
        if (cfg->shear_eff > 0.0) claw.shear = cfg->shear_eff;
        if (cfg->restitution > 0.0 && cfg->restitution <= 1.0) claw.restitution = cfg->restitution;
        claw.friction = std::max(0.0, cfg->friction);
        claw.criticalAngle = std::max(0.0, cfg->rolling_angle);

        GasPhase gas;
        gas.model = static_cast<DragModel>(std::max(0, std::min(2, cfg->drag_model)));
        if (cfg->rho_gas > 0.0) gas.rho = cfg->rho_gas;
        if (cfg->mu_gas > 0.0) gas.mu = cfg->mu_gas;
        gas.gravity = {0.0, 0.0, cfg->gravity_z};

        ContactGraph graph;
        const int n_steps = std::max(1, cfg->n_steps);
        int last_contacts = 0;
        std::size_t last_cands = 0;
        Vec u_fl = u_fluid_io ? Vec{u_fluid_io[0], u_fluid_io[1], u_fluid_io[2]} : Vec{};

        for (int s = 0; s < n_steps; ++s) {
            graph.rebuild(pts);
            last_contacts = static_cast<int>(graph.neighbor.size()) / 2;
            last_cands = graph.candidates;
            std::vector<Wrench> w(n_particles);
            std::vector<ContactHistory> next_h(graph.history.size());
            std::atomic<bool> failed{false};
            #pragma omp parallel for schedule(static) if (n_particles >= 256)
            for (int i = 0; i < n_particles; ++i) {
                if (failed.load(std::memory_order_relaxed)) continue;
                try {
                    Wrench wi{};
                    for (int e = graph.row[i]; e < graph.row[i + 1]; ++e) {
                        const int j = graph.neighbor[e];
                        wi.add(eval_contact(pts[i], pts[j], i, j, claw, cfg->dt, graph.history[e], next_h[e]));
                    }
                    w[i] = wi;
                } catch (...) {
                    failed.store(true, std::memory_order_relaxed);
                }
            }
            if (failed.load()) throw std::runtime_error("OpenMP DEM contact loop failed.");
            graph.history.swap(next_h);

            // Optional 4-way hydrodynamic fluid-particle momentum exchange
            double solid_vol = 0.0;
            for (const auto& p : pts) solid_vol += p.volume();
            const double alpha = (fluid_vol_m3 > solid_vol) ? std::max(0.1, 1.0 - solid_vol / fluid_vol_m3) : 0.9;
            Vec reaction_f{};
            for (int i = 0; i < n_particles; ++i) {
                if (u_fluid_io && fluid_vol_m3 > 0.0) {
                    const Wrench hw = eval_hydro_wrench(pts[i], u_fl, alpha, gas);
                    w[i].add(hw);
                    reaction_f -= hw.force;
                }
                w[i].force += gas.gravity * pts[i].mass;
                kick_drift_poinsot(pts[i], w[i], cfg->dt);
            }
            if (u_fluid_io && fluid_vol_m3 > 0.0) {
                const double fluid_mass = std::max(alpha * fluid_vol_m3 * gas.rho, 1e-12);
                u_fl += reaction_f * (cfg->dt / fluid_mass);
            }
        }

        Vec p_tot{};
        double ke_tot = 0.0;
        for (int i = 0; i < n_particles; ++i) {
            pos_io[3 * i] = pts[i].x.x; pos_io[3 * i + 1] = pts[i].x.y; pos_io[3 * i + 2] = pts[i].x.z;
            vel_io[3 * i] = pts[i].v.x; vel_io[3 * i + 1] = pts[i].v.y; vel_io[3 * i + 2] = pts[i].v.z;
            omega_io[3 * i] = pts[i].omega.x; omega_io[3 * i + 1] = pts[i].omega.y; omega_io[3 * i + 2] = pts[i].omega.z;
            axis_io[3 * i] = pts[i].axis.x; axis_io[3 * i + 1] = pts[i].axis.y; axis_io[3 * i + 2] = pts[i].axis.z;
            p_tot += pts[i].v * pts[i].mass;
            ke_tot += 0.5 * pts[i].mass * dot(pts[i].v, pts[i].v);
        }
        if (u_fluid_io) { u_fluid_io[0] = u_fl.x; u_fluid_io[1] = u_fl.y; u_fluid_io[2] = u_fl.z; }
        if (telemetry_out) {
            telemetry_out[0] = p_tot.x; telemetry_out[1] = p_tot.y; telemetry_out[2] = p_tot.z;
            telemetry_out[3] = ke_tot;
            telemetry_out[4] = static_cast<double>(last_contacts);
            telemetry_out[5] = static_cast<double>(last_cands);
        }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        FillReport(report_out, n_steps, 1, ms);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5c_qmom_step(
    int32_t n_cells, const SolverPhase5cDemQmomConfigC* cfg,
    double* moments_io, double* quad_x_out, double* quad_w_out,
    double* telemetry_out, SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || !cfg || !moments_io || !(cfg->dt >= 0.0)) return CFD_SOLVER_INVALID_ARGUMENT;
        if (!IsAllFinite(moments_io, 6LL * n_cells)) return CFD_SOLVER_INVALID_ARGUMENT;

        using namespace cfd_solver::phase5c;
        PopulationLaw law;
        law.coalescence = std::max(0.0, cfg->coalescence_rate);
        law.breakup = std::max(0.0, cfg->breakup_rate);
        law.daughterVolume = (cfg->daughter_vol_frac > 0.0 && cfg->daughter_vol_frac < 1.0) ? cfg->daughter_vol_frac : 0.5;
        law.logVariance = (cfg->enable_eqmom != 0) ? std::max(0.0, cfg->log_variance) : 0.0;

        bool all_real = true;
        double max_m3_err = 0.0, max_w_err = 0.0, min_m0 = 1e300, max_m0 = 0.0;
        const int n_steps = std::max(1, cfg->n_steps);

        for (int c = 0; c < n_cells; ++c) {
            Moments<3> m{};
            for (int k = 0; k < 6; ++k) m[k] = moments_io[6 * c + k];
            const double m3_0 = m[3];
            for (int s = 0; s < n_steps; ++s) {
                if (cfg->dt > 0.0) m = react_pbe_realizable<3>(m, law, cfg->dt);
            }
            const bool real_ok = is_realizable(m);
            all_real = all_real && real_ok;
            const auto q = wheeler_invert(m);
            if (q.ok) {
                const auto reb = rebuild_moments<3>(q);
                for (int k = 0; k < 6; ++k) {
                    max_w_err = std::max(max_w_err, std::fabs(reb[k] - m[k]) / std::max(1e-30, std::fabs(m[k])));
                }
            }
            max_m3_err = std::max(max_m3_err, std::fabs(m[3] - m3_0) / std::max(1e-30, std::fabs(m3_0)));
            min_m0 = std::min(min_m0, m[0]);
            max_m0 = std::max(max_m0, m[0]);
            for (int k = 0; k < 6; ++k) moments_io[6 * c + k] = m[k];
            if (quad_x_out && quad_w_out) {
                for (int j = 0; j < 3; ++j) {
                    quad_x_out[3 * c + j] = (j < q.count) ? q.x[j] : 0.0;
                    quad_w_out[3 * c + j] = (j < q.count) ? q.w[j] : 0.0;
                }
            }
        }
        if (telemetry_out) {
            telemetry_out[0] = all_real ? 1.0 : 0.0;
            telemetry_out[1] = max_m3_err;
            telemetry_out[2] = max_w_err;
            telemetry_out[3] = min_m0;
            telemetry_out[4] = max_m0;
            telemetry_out[5] = law.logVariance;
        }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        FillReport(report_out, n_steps, all_real ? 1 : 0, ms);
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::domain_error&) {
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_phase5c_verify_cuda_parity(
    int32_t n_items,
    double* max_err_out, double* cpu_ms_out, double* gpu_ms_out, int32_t* gpu_used_out
) {
    try {
        if (n_items <= 0 || !max_err_out || !cpu_ms_out || !gpu_ms_out) return CFD_SOLVER_INVALID_ARGUMENT;
#ifdef CFD_ENABLE_CUDA
        if (cfd_solver::phase5c::run_phase5c_cuda_parity_gpu(n_items, max_err_out, cpu_ms_out, gpu_ms_out) == 1) {
            if (gpu_used_out) *gpu_used_out = 1;
            return CFD_SOLVER_OK;
        }
#endif
        RunCpuPhase5cParity(n_items, max_err_out, cpu_ms_out, gpu_ms_out);
        if (gpu_used_out) *gpu_used_out = 0;
        return CFD_SOLVER_OK;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

}  // extern "C"
