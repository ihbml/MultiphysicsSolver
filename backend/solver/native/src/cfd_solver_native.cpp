#include "cfd_solver_abi.h"
#include "phase3_abi_layout.hpp"
#include "phase4_abi_layout.hpp"
#include "phase5a_abi_layout.hpp"
#include "phase5c_abi_layout.hpp"
#include "phase5d_abi_layout.hpp"
#include "fvm_operators.hpp"
#include "gpu_linear_solver.hpp"
#include "gpu_radiation.hpp"
#include "insitu_postproc.hpp"
#include "solver_backend.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <string>

static_assert(sizeof(SolverConfigC) == 224, "SolverConfigC size mismatch");
static_assert(offsetof(SolverConfigC, dt) == 32, "SolverConfigC.dt offset mismatch");
static_assert(offsetof(SolverConfigC, linear_tol) == 104, "SolverConfigC.linear_tol offset mismatch");
static_assert(offsetof(SolverConfigC, anderson_m) == 112, "SolverConfigC.anderson_m offset mismatch");
static_assert(offsetof(SolverConfigC, mrf_omega) == 128, "SolverConfigC.mrf_omega offset mismatch");
static_assert(offsetof(SolverConfigC, t_ref) == 216, "SolverConfigC.t_ref offset mismatch");

static_assert(sizeof(SolverPatchBcC) == 112, "SolverPatchBcC size mismatch");
static_assert(offsetof(SolverPatchBcC, u_val) == 24, "SolverPatchBcC.u_val offset mismatch");
static_assert(offsetof(SolverPatchBcC, name) == 80, "SolverPatchBcC.name offset mismatch");

static_assert(sizeof(SolverReportC) == 112, "SolverReportC size mismatch");
static_assert(offsetof(SolverReportC, n_seg0_fast) == 16, "SolverReportC.n_seg0_fast offset mismatch");
static_assert(offsetof(SolverReportC, mass_imbalance) == 88, "SolverReportC.mass_imbalance offset mismatch");
static_assert(offsetof(SolverReportC, linear_iters_total) == 96, "SolverReportC.linear_iters_total offset mismatch");
static_assert(offsetof(SolverReportC, final_cfl) == 104, "SolverReportC.final_cfl offset mismatch");

static_assert(sizeof(SolverThermoConfigC) == 96, "SolverThermoConfigC size mismatch");
static_assert(offsetof(SolverThermoConfigC, p_ref) == 16, "SolverThermoConfigC.p_ref offset mismatch");
static_assert(offsetof(SolverThermoConfigC, prandtl) == 88, "SolverThermoConfigC.prandtl offset mismatch");
static_assert(sizeof(SolverTurbulenceConfigC) == 184, "SolverTurbulenceConfigC size mismatch");
static_assert(offsetof(SolverTurbulenceConfigC, pr_t) == 24, "SolverTurbulenceConfigC.pr_t offset mismatch");
static_assert(offsetof(SolverTurbulenceConfigC, turb_alpha) == 64, "SolverTurbulenceConfigC.turb_alpha offset mismatch");
static_assert(offsetof(SolverTurbulenceConfigC, geko_c_sep) == 128, "SolverTurbulenceConfigC.geko_c_sep offset mismatch");
static_assert(offsetof(SolverTurbulenceConfigC, qcr_c_cr1) == 176, "SolverTurbulenceConfigC.qcr_c_cr1 offset mismatch");
static_assert(sizeof(SolverContinuumConfigC) == 128, "SolverContinuumConfigC size mismatch");
static_assert(offsetof(SolverContinuumConfigC, darcy_inv_k) == 80, "SolverContinuumConfigC.darcy_inv_k offset mismatch");
static_assert(offsetof(SolverContinuumConfigC, forchheimer_c2) == 104, "SolverContinuumConfigC.forchheimer_c2 offset mismatch");
static_assert(sizeof(SolverExecConfigC) == 40, "SolverExecConfigC size mismatch");
static_assert(offsetof(SolverExecConfigC, emood_beta) == 32, "SolverExecConfigC.emood_beta offset mismatch");
static_assert(sizeof(SolverHarmonicConfigC) == 72, "SolverHarmonicConfigC size mismatch");
static_assert(offsetof(SolverHarmonicConfigC, forcing_amp_p) == 64, "SolverHarmonicConfigC.forcing_amp_p offset mismatch");
static_assert(sizeof(SolverForcesReportC) == 96, "SolverForcesReportC size mismatch");
static_assert(offsetof(SolverForcesReportC, p_mean) == 88, "SolverForcesReportC.p_mean offset mismatch");
static_assert(sizeof(SolverRadiationConfigC) == 112, "SolverRadiationConfigC size mismatch");
static_assert(offsetof(SolverRadiationConfigC, absorption_coeff) == 32, "SolverRadiationConfigC.absorption_coeff offset mismatch");
static_assert(offsetof(SolverRadiationConfigC, rad_tol) == 104, "SolverRadiationConfigC.rad_tol offset mismatch");
static_assert(sizeof(SolverChtConfigC) == 48, "SolverChtConfigC size mismatch");
static_assert(offsetof(SolverChtConfigC, r_contact) == 16, "SolverChtConfigC.r_contact offset mismatch");
static_assert(offsetof(SolverChtConfigC, h_robin) == 40, "SolverChtConfigC.h_robin offset mismatch");

namespace cfd_solver {

int32_t run_scalar_mms_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    double gamma,
    const double* u_const,
    const double* source_cell,
    const int32_t* bc_type_face,
    const double* bc_val_face,
    const SolverConfigC& cfg,
    double* phi_out,
    SolverReportC* report_out
);

int32_t run_flow_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* cell_kappa,
    const int32_t* cell_region,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const SolverConfigC& cfg,
    double* u_io,
    double* p_io,
    double* t_io,
    double* face_mass_out,
    SolverReportC* report_out
);

int32_t run_coupled_flow_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* cell_kappa,
    const int32_t* cell_region,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const SolverConfigC& cfg,
    double* u_io,
    double* p_io,
    double* t_io,
    double* face_mass_out,
    SolverReportC* report_out
);

int32_t run_jfnk_flow_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* cell_kappa,
    const int32_t* cell_region,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const SolverConfigC& cfg,
    double* u_io,
    double* p_io,
    double* t_io,
    double* face_mass_out,
    SolverReportC* report_out
);

int32_t verify_jfnk_jvp_complex_step_impl(double* max_err_out);

int32_t run_flow_ex_impl(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes, const double* face_centres, const double* face_areas,
    const double* cell_kappa, const int32_t* cell_region, const double* wall_dist_in,
    int32_t n_patches, const SolverPatchBcC* patches_in, const SolverConfigC& cfg,
    const SolverExecConfigC* exec_cfg, const SolverThermoConfigC* thermo_cfg,
    const SolverTurbulenceConfigC* turb_cfg, const SolverContinuumConfigC* cont_cfg,
    double* u_io, double* p_io, double* t_io, double* turb_io, double* rho_io, double* face_mass_out,
    SolverReportC* report_out
);

int32_t run_compressible_impl(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes, const double* face_centres, const double* face_areas,
    int32_t n_patches, const SolverPatchBcC* patches_in, const SolverConfigC& cfg,
    const SolverExecConfigC* exec_cfg, const SolverThermoConfigC* thermo_cfg,
    double* rho_io, double* u_io, double* p_io, double* t_io, SolverReportC* report_out
);

int32_t run_harmonic_balance_impl(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes, const double* face_centres, const double* face_areas,
    const double* cell_kappa, const int32_t* cell_region, int32_t n_patches, const SolverPatchBcC* patches_in,
    const SolverConfigC& cfg, const SolverExecConfigC* exec_cfg, const SolverThermoConfigC* thermo_cfg,
    const SolverTurbulenceConfigC* turb_cfg, const SolverHarmonicConfigC* hb_cfg_in,
    double* u_slices_io, double* p_slices_io, double* t_slices_io, double* turb_slices_io,
    SolverReportC* report_out
);

int32_t run_radiation_cht_impl(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes, const double* face_centres, const double* face_areas,
    const double* cell_kappa_tensor, const double* cell_kappa, const int32_t* cell_region,
    const double* cell_q_vol, const double* face_mass_flux, int32_t n_patches, const SolverPatchBcC* patches_in,
    const double* patch_emissivity, const double* patch_specularity,
    const SolverConfigC& cfg, const SolverExecConfigC* exec_cfg,
    const SolverRadiationConfigC* rad_cfg, const SolverChtConfigC* cht_cfg,
    double* t_io, double* g_io, double* q_rad_wall_out, SolverReportC* report_out
);

int32_t compute_s2s_viewfactors_impl(
    int32_t n_surfaces, const int32_t* vert_offsets, const double* verts_xyz,
    const double* inward_normals, const double* areas, const double* emissivities, const double* temperatures,
    int32_t enable_sinkhorn, double* vf_out, double* radiosity_out, double* q_net_out
);

} // namespace cfd_solver

namespace {
thread_local std::string g_last_solver_error;
}

extern "C" {

CFD_SOLVER_API const char* cfd_solver_abi_layout_json(void) {
    static const char* kLayoutJson =
        "{\"solver_abi_version\":2,\"structs\":{"
        "\"SolverConfigC\":{\"size\":224,\"offsets\":{"
        "\"coupling_mode\":0,\"max_iters\":4,\"piso_correctors\":8,\"nonorth_correctors\":12,"
        "\"enable_energy\":16,\"use_wls_grad\":20,\"linear_solver\":24,\"enable_nonorth_corr\":28,"
        "\"dt\":32,\"alpha_u\":40,\"alpha_p\":48,\"alpha_t\":56,\"rho\":64,\"mu\":72,"
        "\"cp\":80,\"kappa\":88,\"tol_rel\":96,\"linear_tol\":104,"
        "\"anderson_m\":112,\"gcro_dr_k\":116,\"preconditioner_mode\":120,\"enable_mrf\":124,"
        "\"mrf_omega\":128,\"mrf_origin\":152,\"pseudo_cfl\":176,\"beta_thermal\":184,"
        "\"gravity\":192,\"t_ref\":216}},"
        "\"SolverPatchBcC\":{\"size\":112,\"offsets\":{"
        "\"start_face\":0,\"num_faces\":8,\"bc_type\":16,\"t_bc_type\":20,"
        "\"u_val\":24,\"p_val\":48,\"t_val\":56,\"q_val\":64,\"region_id\":72,\"patch_id\":76,\"name\":80}},"
        "\"SolverReportC\":{\"size\":112,\"offsets\":{"
        "\"status\":0,\"iterations\":4,\"converged\":8,\"pressure_solves\":12,"
        "\"n_seg0_fast\":16,\"n_seg1_corr\":24,\"n_seg2_halo_fast\":32,\"n_seg3_halo_corr\":40,"
        "\"residual_u\":48,\"residual_p\":56,\"residual_t\":64,\"max_continuity_err\":72,"
        "\"elapsed_ms\":80,\"mass_imbalance\":88,"
        "\"linear_iters_total\":96,\"aa_steps_accepted\":100,\"final_cfl\":104}},"
        "\"SolverThermoConfigC\":{\"size\":96,\"offsets\":{"
        "\"eos_mode\":0,\"transport_mode\":4,\"enable_viscous_heating\":8,\"enable_pressure_work\":12,"
        "\"p_ref\":16,\"r_specific\":24,\"gamma\":32,\"p_inf\":40,\"t_crit\":48,\"p_crit\":56,"
        "\"omega_ac\":64,\"suth_c1\":72,\"suth_s\":80,\"prandtl\":88}},"
        "\"SolverTurbulenceConfigC\":{\"size\":184,\"offsets\":{"
        "\"model\":0,\"wall_law\":4,\"enable_curvature_corr\":8,\"enable_gamma_transition\":12,"
        "\"enable_compressibility_corr\":16,\"enable_low_re_corr\":20,\"pr_t\":24,\"c_sgs\":32,"
        "\"k_inlet\":40,\"omega_inlet\":48,\"nu_t_inlet\":56,\"turb_alpha\":64,"
        "\"enable_kato_launder\":72,\"enable_qcr_corner\":76,\"enable_prod_limiter\":80,"
        "\"enable_wall_dist_free\":84,\"sbes_les_submodel\":88,\"pad1\":92,"
        "\"prod_clip_factor\":96,\"sc_t\":104,\"a1_sst\":112,\"beta_star\":120,"
        "\"geko_c_sep\":128,\"geko_c_nw\":136,\"geko_c_mix\":144,\"geko_c_jet\":152,"
        "\"geko_c_bf_tur\":160,\"geko_c_bf_lam\":168,\"qcr_c_cr1\":176}},"
        "\"SolverContinuumConfigC\":{\"size\":128,\"offsets\":{"
        "\"rheology_mode\":0,\"enable_porous\":4,\"porous_region_id\":8,\"pad0\":12,"
        "\"mu_0\":16,\"mu_inf\":24,\"k_cons\":32,\"n_index\":40,\"lambda_cy\":48,\"a_cy\":56,"
        "\"tau_y\":64,\"m_papanastasiou\":72,\"darcy_inv_k\":80,\"forchheimer_c2\":104}},"
        "\"SolverExecConfigC\":{\"size\":40,\"offsets\":{"
        "\"backend_mode\":0,\"gpu_precond_mode\":4,\"enable_implicit_wls\":8,\"enable_thomas_lines\":12,"
        "\"enable_visc_transpose\":16,\"compress_flux_mode\":20,\"enable_emood\":24,\"pad0\":28,\"emood_beta\":32}},"
        "\"SolverHarmonicConfigC\":{\"size\":72,\"offsets\":{"
        "\"n_harmonics\":0,\"max_hb_iters\":4,\"forcing_patch_id\":8,\"pad0\":12,"
        "\"omega_rad_s\":16,\"pseudo_cfl_hb\":24,\"tol_hb\":32,\"forcing_amp_u\":40,\"forcing_amp_p\":64}},"
        "\"SolverForcesReportC\":{\"size\":96,\"offsets\":{"
        "\"fp\":0,\"fv\":24,\"ftotal\":48,\"q_wall\":72,\"area_total\":80,\"p_mean\":88}},"
        "\"SolverRadiationConfigC\":{\"size\":112,\"offsets\":{"
        "\"model\":0,\"sn_order\":4,\"enable_wsggm\":8,\"enable_overhang_pixelation\":12,"
        "\"enable_specular_sinkhorn\":16,\"max_rad_iters\":20,\"aa_depth\":24,\"exact_isotherm_bc\":28,"
        "\"absorption_coeff\":32,\"scattering_coeff\":40,\"phase_anisotropy\":48,\"refractive_index\":56,"
        "\"wall_emissivity\":64,\"wall_specularity\":72,\"wsggm_x_h2o\":80,\"wsggm_x_co2\":88,"
        "\"wsggm_p_pa\":96,\"rad_tol\":104}},"
        "\"SolverChtConfigC\":{\"size\":48,\"offsets\":{"
        "\"coupling_mode\":0,\"max_cht_iters\":4,\"enable_radiation_coupling\":8,\"pad0\":12,"
        "\"r_contact\":16,\"aitken_omega_init\":24,\"cht_tol\":32,\"h_robin\":40}}"
        CFD_SOLVER_PHASE3_ABI_LAYOUT_JSON
        CFD_SOLVER_PHASE4_ABI_LAYOUT_JSON
        CFD_SOLVER_PHASE5A_ABI_LAYOUT_JSON
        CFD_SOLVER_PHASE5C_ABI_LAYOUT_JSON
        CFD_SOLVER_PHASE5D_ABI_LAYOUT_JSON
        "}}";
    return kLayoutJson;
}

CFD_SOLVER_API const char* cfd_solver_last_error(void) {
    return g_last_solver_error.c_str();
}

CFD_SOLVER_API int32_t cfd_solver_verify_ad_complex_step(double* max_err_out) {
    try {
        g_last_solver_error.clear();
        if (!max_err_out) {
            g_last_solver_error = "INVALID_ARGUMENT: null max_err_out";
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        using DualD = cfd_solver::ops::Dual<double>;
        using CplxD = std::complex<double>;
        constexpr double h_cs = 1e-30;

        // Compare Dual forward-AD vs Complex-Step (h_cs = 1e-30) on both core templated kernels
        const DualD m_d(0.35, 1.0), gam_d(0.02, 0.0), pp_d(1.2, 0.4), pn_d(-0.7, -0.2);
        const cfd_solver::ops::Vec3T<DualD> gf_d({0.5, 0.1}, {-0.3, 0.0}, {0.1, 0.0});
        const cfd_solver::Vec3 skew{0.01, -0.02, 0.005};
        const cfd_solver::Vec3 kcorr{0.003, 0.004, -0.002};
        const DualD f_dual = cfd_solver::ops::convection_diffusion_face_flux<DualD>(
            m_d, gam_d, 1.8, 0.47, pp_d, pn_d, gf_d, skew, kcorr, true
        );

        const CplxD m_c(0.35, h_cs), gam_c(0.02, 0.0), pp_c(1.2, 0.4 * h_cs), pn_c(-0.7, -0.2 * h_cs);
        const cfd_solver::ops::Vec3T<CplxD> gf_c({0.5, 0.1 * h_cs}, {-0.3, 0.0}, {0.1, 0.0});
        const CplxD f_cs = cfd_solver::ops::convection_diffusion_face_flux<CplxD>(
            m_c, gam_c, 1.8, 0.47, pp_c, pn_c, gf_c, skew, kcorr, true
        );
        const double err1 = std::abs(f_dual.dot - f_cs.imag() / h_cs);

        // Test consistent_rhie_chow_face_velocity sensitivity wrt d_bar_f and dp_pn
        const cfd_solver::ops::Vec3T<DualD> ubar_d({1.1, 0.3}, {0.2, 0.0}, {-0.1, 0.0});
        const cfd_solver::ops::Vec3T<DualD> sf_d({0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}); // replaced below
        (void)sf_d;
        const cfd_solver::Vec3 sf_raw{0.02, 0.005, 0.001};
        const cfd_solver::Vec3 df_raw{0.01, 0.002, 0.0};
        const auto rc_dual = cfd_solver::ops::consistent_rhie_chow_face_velocity<DualD>(
            ubar_d, cfd_solver::ops::Vec3T<DualD>(cfd_solver::Vec3{1.0, 0.2, -0.1}),
            cfd_solver::ops::Vec3T<DualD>(cfd_solver::Vec3{1.05, 0.2, -0.1}),
            cfd_solver::ops::Vec3T<DualD>(cfd_solver::Vec3{0.9, 0.1, 0.0}),
            cfd_solver::ops::Vec3T<DualD>(cfd_solver::Vec3{0.92, 0.1, 0.0}),
            DualD(0.05, 1.0), 0.18,
            cfd_solver::ops::Vec3T<DualD>(sf_raw), cfd_solver::ops::Vec3T<DualD>(df_raw),
            DualD(12.5, -2.0), cfd_solver::ops::Vec3T<DualD>(cfd_solver::Vec3{950.0, 120.0, -30.0}),
            0.7, DualD(1.225, 0.0), 1e-4, 0.01, DualD(4.2, 0.5), true
        );
        const cfd_solver::ops::Vec3T<CplxD> ubar_c({1.1, 0.3 * h_cs}, {0.2, 0.0}, {-0.1, 0.0});
        const auto rc_cs = cfd_solver::ops::consistent_rhie_chow_face_velocity<CplxD>(
            ubar_c, cfd_solver::ops::Vec3T<CplxD>(cfd_solver::Vec3{1.0, 0.2, -0.1}),
            cfd_solver::ops::Vec3T<CplxD>(cfd_solver::Vec3{1.05, 0.2, -0.1}),
            cfd_solver::ops::Vec3T<CplxD>(cfd_solver::Vec3{0.9, 0.1, 0.0}),
            cfd_solver::ops::Vec3T<CplxD>(cfd_solver::Vec3{0.92, 0.1, 0.0}),
            CplxD(0.05, h_cs), 0.18,
            cfd_solver::ops::Vec3T<CplxD>(sf_raw), cfd_solver::ops::Vec3T<CplxD>(df_raw),
            CplxD(12.5, -2.0 * h_cs), cfd_solver::ops::Vec3T<CplxD>(cfd_solver::Vec3{950.0, 120.0, -30.0}),
            0.7, CplxD(1.225, 0.0), 1e-4, 0.01, CplxD(4.2, 0.5 * h_cs), true
        );
        const double err2 = std::max({
            std::abs(rc_dual.x.dot - rc_cs.x.imag() / h_cs),
            std::abs(rc_dual.y.dot - rc_cs.y.imag() / h_cs),
            std::abs(rc_dual.z.dot - rc_cs.z.imag() / h_cs),
        });
        *max_err_out = std::max(err1, err2);
        return CFD_SOLVER_OK;
    } catch (const std::exception& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        g_last_solver_error = "unknown native exception";
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_verify_jfnk_jvp_complex_step(double* max_err_out) {
    try {
        g_last_solver_error.clear();
        if (!max_err_out) {
            g_last_solver_error = "INVALID_ARGUMENT: null max_err_out";
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        return cfd_solver::verify_jfnk_jvp_complex_step_impl(max_err_out);
    } catch (const std::domain_error& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (const std::exception& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        g_last_solver_error = "unknown native exception";
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_run_scalar_mms(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    double gamma,
    const double* u_const,
    const double* source_cell,
    const int32_t* bc_type_face,
    const double* bc_val_face,
    const SolverConfigC* cfg,
    double* phi_out,
    SolverReportC* report_out
) {
    try {
        g_last_solver_error.clear();
        if (!owner || !neighbour || !cell_centres || !cell_volumes || !face_centres ||
            !face_areas || !source_cell || !bc_type_face || !bc_val_face || !cfg || !phi_out) {
            g_last_solver_error = "INVALID_ARGUMENT: null pointer passed to cfd_solver_run_scalar_mms";
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        return cfd_solver::run_scalar_mms_impl(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, gamma, u_const, source_cell,
            bc_type_face, bc_val_face, *cfg, phi_out, report_out
        );
    } catch (const std::domain_error& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (const std::invalid_argument& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        g_last_solver_error = "unknown native exception";
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_run_flow(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* cell_kappa,
    const int32_t* cell_region,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const SolverConfigC* cfg,
    double* u_io,
    double* p_io,
    double* t_io,
    double* face_mass_out,
    SolverReportC* report_out
) {
    try {
        g_last_solver_error.clear();
        if (!owner || !neighbour || !cell_centres || !cell_volumes || !face_centres ||
            !face_areas || !cfg || !u_io || !p_io) {
            g_last_solver_error = "INVALID_ARGUMENT: null pointer passed to cfd_solver_run_flow";
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (cfg->coupling_mode == SOLVER_MODE_COUPLED_4X4 || cfg->coupling_mode == SOLVER_MODE_COUPLED_5X5) {
            return cfd_solver::run_coupled_flow_impl(
                n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
                face_centres, face_areas, cell_kappa, cell_region,
                n_patches, patches, *cfg, u_io, p_io, t_io, face_mass_out, report_out
            );
        }
        if (cfg->coupling_mode == SOLVER_MODE_JFNK_COUPLED) {
            return cfd_solver::run_jfnk_flow_impl(
                n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
                face_centres, face_areas, cell_kappa, cell_region,
                n_patches, patches, *cfg, u_io, p_io, t_io, face_mass_out, report_out
            );
        }
        return cfd_solver::run_flow_impl(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, cell_kappa, cell_region,
            n_patches, patches, *cfg, u_io, p_io, t_io, face_mass_out, report_out
        );
    } catch (const std::domain_error& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (const std::invalid_argument& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        g_last_solver_error = "unknown native exception";
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_compute_insitu(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* u_cell,
    double rho,
    double mu,
    double* q_out,
    double* lambda2_out,
    double* wss_out,
    double* yplus_out
) {
    try {
        g_last_solver_error.clear();
        return cfd_solver::compute_insitu_fields_impl(
            n_cells, n_faces, owner, neighbour,
            cell_centres, cell_volumes, face_centres, face_areas,
            n_patches, patches, u_cell, rho, mu,
            q_out, lambda2_out, wss_out, yplus_out
        );
    } catch (const std::domain_error& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (const std::invalid_argument& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        g_last_solver_error = "unknown native exception";
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_trace_streamlines(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* u_cell,
    int32_t n_seeds,
    const double* seed_xyz,
    const int64_t* seed_cells,
    double dt_step,
    int32_t max_steps,
    double* points_out,
    int32_t* counts_out
) {
    try {
        g_last_solver_error.clear();
        return cfd_solver::trace_streamlines_impl(
            n_cells, n_faces, owner, neighbour,
            cell_centres, cell_volumes, face_centres, face_areas,
            n_patches, patches, u_cell, n_seeds, seed_xyz, seed_cells,
            dt_step, max_steps, points_out, counts_out
        );
    } catch (const std::domain_error& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_INVARIANT_VIOLATED;
    } catch (const std::invalid_argument& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        g_last_solver_error = "unknown native exception";
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API const char* cfd_solver_cuda_info_json(void) {
#ifdef CFD_ENABLE_CUDA
    return cfd_solver::cuda_info_json_impl();
#else
    return "{\"compiled\":false,\"available\":false,\"device_count\":0,\"devices\":[]}";
#endif
}

CFD_SOLVER_API int32_t cfd_solver_cuda_verify_parity(
    int32_t n_cells,
    double* max_err_out,
    double* cpu_ms_out,
    double* gpu_ms_out
) {
    try {
        g_last_solver_error.clear();
#ifdef CFD_ENABLE_CUDA
        return cfd_solver::cuda_verify_parity_impl(n_cells, max_err_out, cpu_ms_out, gpu_ms_out);
#else
        (void)n_cells;
        (void)max_err_out;
        (void)cpu_ms_out;
        (void)gpu_ms_out;
        g_last_solver_error = "CUDA backend not compiled into cfd_solver_native";
        return CFD_SOLVER_INVALID_ARGUMENT;
#endif
    } catch (const std::exception& ex) {
        g_last_solver_error = ex.what();
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        g_last_solver_error = "unknown native exception";
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_run_flow_ex(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes, const double* face_centres, const double* face_areas,
    const double* cell_kappa, const int32_t* cell_region, const double* wall_dist_in,
    int32_t n_patches, const SolverPatchBcC* patches, const SolverConfigC* cfg,
    const SolverExecConfigC* exec_cfg, const SolverThermoConfigC* thermo_cfg,
    const SolverTurbulenceConfigC* turb_cfg, const SolverContinuumConfigC* cont_cfg,
    double* u_io, double* p_io, double* t_io, double* turb_io, double* rho_io, double* face_mass_out,
    SolverReportC* report_out
) {
    try {
        g_last_solver_error.clear();
        if (!cfg || !report_out) return CFD_SOLVER_INVALID_ARGUMENT;
        const int32_t rc = cfd_solver::run_flow_ex_impl(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes, face_centres, face_areas,
            cell_kappa, cell_region, wall_dist_in, n_patches, patches, *cfg, exec_cfg, thermo_cfg,
            turb_cfg, cont_cfg, u_io, p_io, t_io, turb_io, rho_io, face_mass_out, report_out
        );
        if (rc == CFD_SOLVER_DIVERGED) {
            g_last_solver_error = "CFD_SOLVER_DIVERGED at iter=" + std::to_string(report_out->iterations) +
                " res_u=" + std::to_string(report_out->residual_u) +
                " res_p=" + std::to_string(report_out->residual_p) +
                " res_t=" + std::to_string(report_out->residual_t);
        }
        return rc;
    } catch (const std::domain_error& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVARIANT_VIOLATED; }
      catch (const std::invalid_argument& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVALID_ARGUMENT; }
      catch (const std::exception& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_EXCEPTION_OR_OOM; }
      catch (...) { g_last_solver_error = "unknown native exception"; return CFD_SOLVER_EXCEPTION_OR_OOM; }
}

CFD_SOLVER_API int32_t cfd_solver_run_compressible(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes, const double* face_centres, const double* face_areas,
    int32_t n_patches, const SolverPatchBcC* patches, const SolverConfigC* cfg,
    const SolverExecConfigC* exec_cfg, const SolverThermoConfigC* thermo_cfg,
    double* rho_io, double* u_io, double* p_io, double* t_io, SolverReportC* report_out
) {
    try {
        g_last_solver_error.clear();
        if (!cfg || !report_out) return CFD_SOLVER_INVALID_ARGUMENT;
        return cfd_solver::run_compressible_impl(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes, face_centres, face_areas,
            n_patches, patches, *cfg, exec_cfg, thermo_cfg, rho_io, u_io, p_io, t_io, report_out
        );
    } catch (const std::domain_error& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVARIANT_VIOLATED; }
      catch (const std::invalid_argument& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVALID_ARGUMENT; }
      catch (const std::exception& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_EXCEPTION_OR_OOM; }
      catch (...) { g_last_solver_error = "unknown native exception"; return CFD_SOLVER_EXCEPTION_OR_OOM; }
}

CFD_SOLVER_API int32_t cfd_solver_run_harmonic_balance(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes, const double* face_centres, const double* face_areas,
    const double* cell_kappa, const int32_t* cell_region, int32_t n_patches, const SolverPatchBcC* patches,
    const SolverConfigC* cfg, const SolverExecConfigC* exec_cfg, const SolverThermoConfigC* thermo_cfg,
    const SolverTurbulenceConfigC* turb_cfg, const SolverHarmonicConfigC* hb_cfg,
    double* u_slices_io, double* p_slices_io, double* t_slices_io, double* turb_slices_io,
    SolverReportC* report_out
) {
    try {
        g_last_solver_error.clear();
        if (!cfg || !report_out) return CFD_SOLVER_INVALID_ARGUMENT;
        return cfd_solver::run_harmonic_balance_impl(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes, face_centres, face_areas,
            cell_kappa, cell_region, n_patches, patches, *cfg, exec_cfg, thermo_cfg, turb_cfg, hb_cfg,
            u_slices_io, p_slices_io, t_slices_io, turb_slices_io, report_out
        );
    } catch (const std::domain_error& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVARIANT_VIOLATED; }
      catch (const std::invalid_argument& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVALID_ARGUMENT; }
      catch (const std::exception& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_EXCEPTION_OR_OOM; }
      catch (...) { g_last_solver_error = "unknown native exception"; return CFD_SOLVER_EXCEPTION_OR_OOM; }
}

CFD_SOLVER_API int32_t cfd_solver_compute_boundary_forces(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* face_centres, const double* face_areas,
    int32_t n_patches, const SolverPatchBcC* patches,
    const double* u_cell, const double* p_cell, const double* t_cell,
    const double* mu_eff_cell, const double* kappa_eff_cell, SolverForcesReportC* forces_out
) {
    try {
        g_last_solver_error.clear();
        return cfd_solver::compute_boundary_forces_impl(
            n_cells, n_faces, owner, neighbour, cell_centres, face_centres, face_areas,
            n_patches, patches, u_cell, p_cell, t_cell, mu_eff_cell, kappa_eff_cell, forces_out
        );
    } catch (const std::invalid_argument& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVALID_ARGUMENT; }
      catch (const std::exception& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_EXCEPTION_OR_OOM; }
      catch (...) { g_last_solver_error = "unknown native exception"; return CFD_SOLVER_EXCEPTION_OR_OOM; }
}

CFD_SOLVER_API int32_t cfd_solver_slice_plane(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* face_centres,
    const double* u_cell, const double* p_cell, const double* t_cell,
    const double* plane_origin, const double* plane_normal,
    int32_t max_points, double* points_out, int32_t* count_out
) {
    try {
        g_last_solver_error.clear();
        return cfd_solver::slice_mesh_plane_impl(
            n_cells, n_faces, owner, neighbour, cell_centres, face_centres,
            u_cell, p_cell, t_cell, plane_origin, plane_normal, max_points, points_out, count_out
        );
    } catch (const std::invalid_argument& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVALID_ARGUMENT; }
      catch (const std::exception& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_EXCEPTION_OR_OOM; }
      catch (...) { g_last_solver_error = "unknown native exception"; return CFD_SOLVER_EXCEPTION_OR_OOM; }
}

CFD_SOLVER_API int32_t cfd_solver_verify_gpu_precond_parity(
    int32_t n_cells, int32_t precond_mode, int32_t backend_mode,
    double* max_err_out, int32_t* iters_out, double* gpu_ms_out
) {
    try {
        g_last_solver_error.clear();
        return cfd_solver::verify_gpu_precond_parity_impl(
            n_cells, precond_mode, backend_mode, max_err_out, iters_out, gpu_ms_out
        );
    } catch (const std::exception& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_EXCEPTION_OR_OOM; }
      catch (...) { g_last_solver_error = "unknown native exception"; return CFD_SOLVER_EXCEPTION_OR_OOM; }
}

CFD_SOLVER_API int32_t cfd_solver_run_radiation_cht(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes, const double* face_centres, const double* face_areas,
    const double* cell_kappa_tensor, const double* cell_kappa, const int32_t* cell_region,
    const double* cell_q_vol, const double* face_mass_flux, int32_t n_patches, const SolverPatchBcC* patches,
    const double* patch_emissivity, const double* patch_specularity,
    const SolverConfigC* cfg, const SolverExecConfigC* exec_cfg,
    const SolverRadiationConfigC* rad_cfg, const SolverChtConfigC* cht_cfg,
    double* t_io, double* g_io, double* q_rad_wall_out, SolverReportC* report_out
) {
    try {
        g_last_solver_error.clear();
        if (!cfg || !report_out) return CFD_SOLVER_INVALID_ARGUMENT;
        return cfd_solver::run_radiation_cht_impl(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes, face_centres, face_areas,
            cell_kappa_tensor, cell_kappa, cell_region, cell_q_vol, face_mass_flux, n_patches, patches,
            patch_emissivity, patch_specularity, *cfg, exec_cfg, rad_cfg, cht_cfg,
            t_io, g_io, q_rad_wall_out, report_out
        );
    } catch (const std::domain_error& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVARIANT_VIOLATED; }
      catch (const std::invalid_argument& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVALID_ARGUMENT; }
      catch (const std::exception& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_EXCEPTION_OR_OOM; }
      catch (...) { g_last_solver_error = "unknown native exception"; return CFD_SOLVER_EXCEPTION_OR_OOM; }
}

CFD_SOLVER_API int32_t cfd_solver_compute_s2s_viewfactors(
    int32_t n_surfaces, const int32_t* vert_offsets, const double* verts_xyz,
    const double* inward_normals, const double* areas, const double* emissivities, const double* temperatures,
    int32_t enable_sinkhorn, double* vf_out, double* radiosity_out, double* q_net_out
) {
    try {
        g_last_solver_error.clear();
        return cfd_solver::compute_s2s_viewfactors_impl(
            n_surfaces, vert_offsets, verts_xyz, inward_normals, areas,
            emissivities, temperatures, enable_sinkhorn, vf_out, radiosity_out, q_net_out
        );
    } catch (const std::invalid_argument& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVALID_ARGUMENT; }
      catch (const std::exception& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_EXCEPTION_OR_OOM; }
      catch (...) { g_last_solver_error = "unknown native exception"; return CFD_SOLVER_EXCEPTION_OR_OOM; }
}

CFD_SOLVER_API int32_t cfd_solver_verify_gpu_radiation_parity(
    int32_t mode, double* max_err_out, double* cpu_ms_out, double* gpu_ms_out
) {
    try {
        g_last_solver_error.clear();
        return cfd_solver::verify_gpu_radiation_parity_impl(mode, max_err_out, cpu_ms_out, gpu_ms_out);
    } catch (const std::invalid_argument& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_INVALID_ARGUMENT; }
      catch (const std::exception& ex) { g_last_solver_error = ex.what(); return CFD_SOLVER_EXCEPTION_OR_OOM; }
      catch (...) { g_last_solver_error = "unknown native exception"; return CFD_SOLVER_EXCEPTION_OR_OOM; }
}

} // extern "C"
