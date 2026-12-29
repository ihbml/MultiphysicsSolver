use super::scenes::AnimKind::{self, *};
use super::stream::FrameSource;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExplainerSolver {
    Native,
    OpenFoam,
    Export,
}

impl ExplainerSolver {
    pub const fn label(self) -> &'static str {
        match self {
            Self::Native => "Native C++20/GPU",
            Self::OpenFoam => "OpenFOAM",
            Self::Export => "Export/Spec",
        }
    }
}

pub type OpenAsset = fn() -> Option<Box<dyn FrameSource>>;

pub struct ExplainerModel {
    pub key: &'static str,
    pub title: &'static str,
    pub category: &'static str,
    pub equation: &'static str,
    pub when: &'static str,
    pub solver: ExplainerSolver,
    pub kind: AnimKind,
    pub asset: Option<OpenAsset>,
}

const fn item(
    key: &'static str,
    title: &'static str,
    category: &'static str,
    equation: &'static str,
    when: &'static str,
    solver: ExplainerSolver,
    kind: AnimKind,
) -> ExplainerModel {
    ExplainerModel { key, title, category, equation, when, solver, kind, asset: None }
}

use ExplainerSolver::{Export as Ex, Native as Na, OpenFoam as Of};

/// Pure-ASCII engineering explainer catalog spanning all 10 procedural animation families.
pub static EXPLAINER_CATALOG: &[ExplainerModel] = &[
    // Structural / Ansys Mechanics material models (19)
    item("neo_hookean", "Neo-Hookean", "Hyperelastic", "W = C10*(I1 - 3) + (J - 1)^2 / d1",
        "Low-to-moderate elastomer strain (< 50%) from a single shear stiffness.", Ex, HyperelasticStretch),
    item("mooney_rivlin", "Mooney-Rivlin", "Hyperelastic", "W = C10*(I1-3) + C01*(I2-3) + (J-1)^2/d1",
        "General rubber seals up to ~100% strain with uniaxial and biaxial test data.", Ex, HyperelasticStretch),
    item("yeoh", "Yeoh (3-Term)", "Hyperelastic", "W = sum C_i0 * (I1 - 3)^i, i=1..3",
        "Large-stretch carbon-black rubber capturing upturn chain locking.", Ex, HyperelasticStretch),
    item("ogden", "Ogden", "Hyperelastic", "W = sum (mu_i / alpha_i)*(lam1^a + lam2^a + lam3^a - 3)",
        "High-strain foams, gels, and soft tissue fitted across multi-axial tests.", Ex, HyperelasticStretch),
    item("arruda_boyce", "Arruda-Boyce 8-Chain", "Hyperelastic", "W = mu * sum c_k/lam_m^(2k-2) * (I1^k - 3^k)",
        "Physics-based polymer network model using only shear modulus and locking stretch.", Ex, HyperelasticStretch),
    item("prony_shear", "Prony Shear Series", "Viscoelastic", "G(t) = G_inf + sum G_i * exp(-t / tau_i)",
        "Time-dependent shear stress relaxation and damping in polymers.", Ex, ViscoelasticProny),
    item("prony_bulk", "Prony Bulk Series", "Viscoelastic", "K(t) = K_inf + sum K_i * exp(-t / tau_i)",
        "Volumetric creep and relaxation under hydrostatic compression loads.", Ex, ViscoelasticProny),
    item("wlf", "WLF Time-Temp Shift", "Viscoelastic", "log10(aT) = -C1*(T - Tr) / (C2 + T - Tr)",
        "Shift viscoelastic Prony relaxation times across glass-transition temperatures.", Ex, ViscoelasticProny),
    item("plastic_bilinear", "Bilinear Plasticity", "Plasticity", "sigma = sigma_y + E_tan * eps_pl",
        "Simple metal yielding with constant post-yield tangent hardening slope.", Ex, PlasticityHysteresis),
    item("plastic_multilinear", "Multilinear Plasticity", "Plasticity", "sigma = f(eps_pl) piecewise curve",
        "Monotonic tensile curves with nonlinear strain hardening above yield.", Ex, PlasticityHysteresis),
    item("chaboche", "Chaboche Kinematic", "Plasticity", "d(alpha_k) = (2/3)*C_k*d(eps_pl) - gamma_k*alpha_k*dp",
        "Cyclic loading, Bauschinger effect, and ratcheting in structural alloys.", Ex, PlasticityHysteresis),
    item("johnson_cook", "Johnson-Cook", "Plasticity", "sigma = (A + B*ep^n)*(1 + C*ln(edot*))*(1 - T*^m)",
        "High-strain-rate impact, machining, and thermal softening plasticity.", Ex, PlasticityHysteresis),
    item("creep_norton", "Norton Creep", "Creep", "d(eps_cr)/dt = C1 * sigma^C2 * exp(-C3 / T)",
        "Steady-state secondary creep in hot turbine blades and exhaust ducts.", Ex, ViscoelasticProny),
    item("creep_time", "Time-Hardening Creep", "Creep", "d(eps_cr)/dt = C1 * sigma^C2 * t^C3 * exp(-C4 / T)",
        "Primary transient creep deceleration after initial high-temperature loading.", Ex, ViscoelasticProny),
    item("fatigue_sn", "S-N Stress-Life", "Fatigue", "sigma_a = sigma_f' * (2*Nf)^b",
        "High-cycle fatigue (> 1e5 cycles) under mainly elastic stress swings.", Ex, PlasticityHysteresis),
    item("fatigue_en", "E-N Strain-Life", "Fatigue", "eps_a = (sf'/E)*(2*Nf)^b + ef'*(2*Nf)^c",
        "Low-cycle fatigue with cyclic notch plasticity and hysteresis loops.", Ex, PlasticityHysteresis),
    item("tsai_wu", "Tsai-Wu Failure", "Composites", "F_i*sigma_i + F_ij*sigma_i*sigma_j <= 1",
        "Interactive orthotropic failure envelope for laminated composite plies.", Ex, AnisotropicRve),
    item("puck", "Puck Inter-Fiber", "Composites", "f_E(sigma_n, tau_nt, tau_nl) <= 1",
        "Distinguishes fiber breakage from matrix cracking angle in CFRP plies.", Ex, AnisotropicRve),
    item("czm", "Cohesive Zone (CZM)", "Interface", "T = K*delta*(1 - D), D in [0, 1]",
        "Adhesive debonding, delamination, and fracture-energy controlled separation.", Ex, HyperelasticStretch),
    // Fluid & Multiphysics models (14)
    item("sutherland", "Sutherland Viscosity", "Gas Transport", "mu(T) = mu0 * (T/T0)^1.5 * (T0 + S)/(T + S)",
        "Compressible air and gas dynamic viscosity across wide temperature ranges.", Na, RealGasPengRobinson),
    item("nasa7", "NASA-7 Thermo Poly", "Thermodynamics", "cp/R = a1 + a2*T + a3*T^2 + a4*T^3 + a5*T^4",
        "Temperature-dependent heat capacity, enthalpy, and entropy for gas species.", Na, RealGasPengRobinson),
    item("peng_robinson", "Peng-Robinson EOS", "Real Gas", "p = R*T/(v - b) - a(T)/(v^2 + 2*b*v - b^2)",
        "High-pressure or cryogenic vapors near saturation and critical dome.", Of, RealGasPengRobinson),
    item("redlich_kwong", "Redlich-Kwong EOS", "Real Gas", "p = R*T/(v - b) - a/(sqrt(T)*v*(v + b))",
        "Moderately non-ideal gas compressibility without acentric factor fit.", Of, RealGasPengRobinson),
    item("carreau_yasuda", "Carreau-Yasuda", "Non-Newtonian", "eta = eta_inf + (eta0-eta_inf)*(1+(lam*g)^a)^((n-1)/a)",
        "Polymer melts, blood, and slurries transitioning between viscosity plateaus.", Of, ShearThinningRheo),
    item("herschel_bulkley", "Herschel-Bulkley", "Non-Newtonian", "tau = tau_y + K * gdot^n",
        "Yield-stress fluids such as pastes, concrete, and drilling muds.", Of, ShearThinningRheo),
    item("cross", "Cross Viscosity", "Non-Newtonian", "eta = eta_inf + (eta0 - eta_inf)/(1 + (lam*gdot)^m)",
        "Smooth shear-thinning viscosity drop for injection molding and paints.", Of, ShearThinningRheo),
    item("jca_poroacoustic", "JCA Poroacoustics", "Acoustics", "rho_e(w), K_e(w) from phi, sigma, alpha_inf, Lam, Lam'",
        "Equivalent-fluid sound absorption inside open-cell foams and liners.", Of, PoroacousticJca),
    item("radiation_fvdom", "Radiation (fvDOM)", "Heat Transfer", "s dot grad(I) = -(a+s_s)*I + a*n^2*sigma*T^4/pi",
        "Participating media and surface-to-surface radiative heat exchange.", Of, ThermalRunawayLightOff),
    item("arrhenius", "Arrhenius Kinetics", "Chemistry", "k(T) = A * T^b * exp(-Ea / (R*T))",
        "Temperature-activated reaction rates, combustion, and catalyst light-off.", Of, ThermalRunawayLightOff),
    item("battery_abuse", "Battery Runaway", "Electrochemistry", "Q_abuse = sum Q_j * A_j * exp(-Ea_j / (R*T))",
        "4-stage Li-ion SEI, separator, cathode, and electrolyte exothermic cascade.", Of, ThermalRunawayLightOff),
    item("anisotropic_rve", "Anisotropic Tensor", "Conduction", "q = -K * grad(T), K = R * diag(k1, k2, k3) * R^T",
        "Fiber-reinforced composites and laminated cores with directional k.", Na, AnisotropicRve),
    item("magnetic_bh", "Magnetic B-H Curve", "Electromagnetics", "B = mu0 * (H + M(H)) with saturation & coercivity",
        "Nonlinear ferromagnetic core saturation and hysteresis loss in MHD/EM.", Ex, MagneticBH),
    item("solidification_mushy", "Mushy Zone PCM", "Phase Change", "S_m = -A_mush*(1 - f)^2 / (f^3 + eps) * u",
        "Alloy casting, welding pools, and latent-heat phase change fronts.", Of, PhaseChangeMushy),
    // Physics & CFD constants / module IDs (11)
    item("sst_a1", "SST Limiter a1", "Turbulence Const", "nu_t = a1 * k / max(a1*omega, S*F2)",
        "Bradshaw stress-limiter constant (default 0.31) controlling APG separation.", Na, ShearThinningRheo),
    item("sst_beta_i", "SST Closure beta_i", "Turbulence Const", "D_omega = beta * omega^2 (blended F1)",
        "Near-wall dissipation constant (0.075 inner, 0.0828 outer) in k-omega SST.", Na, ShearThinningRheo),
    item("sst_prt", "Turbulent Prandtl Pr_t", "Heat Transfer Const", "alpha_t = nu_t / Pr_t (default 0.85)",
        "Ratio of eddy momentum to eddy thermal diffusivity in wall heat transfer.", Na, ShearThinningRheo),
    item("r_contact", "Thermal Contact R_c", "CHT Interface", "q = (T_a - T_b) / R_contact",
        "Interface resistance across bolted joints, thermal pads, and gaps.", Na, AnisotropicRve),
    item("mushy_const", "Mushy Constant A_mush", "Phase Change Const", "A_mush = 1e5..1e7 kg/(m^3*s)",
        "Darcy drag coefficient arresting velocity inside the solidifying mushy zone.", Of, PhaseChangeMushy),
    item("surface_tension", "Surface Tension sigma", "Multiphase Const", "F_sv = sigma * kappa * grad(alpha)",
        "CSF capillary force governing droplets, menisci, and bubble coalescence.", Of, PhaseChangeMushy),
    item("viscous_sst", "Viscous k-omega SST", "Flow Module", "div(rho*u*u) = -grad(p) + div((mu+mu_t)*grad(u))",
        "General industrial RANS balancing near-wall accuracy and free-stream insensitivity.", Na, ShearThinningRheo),
    item("energy_cht", "Energy / CHT", "Thermal Module", "div(rho*u*h) = div(k_eff * grad(T)) + S_h",
        "Coupled fluid convection and solid conduction across shared interfaces.", Na, AnisotropicRve),
    item("species_chem", "Species & Reactions", "Chemistry Module", "div(rho*u*Y_i) = div(D_eff*grad(Y_i)) + omega_i",
        "Multi-component scalar transport, mixing, and finite-rate chemistry.", Of, ThermalRunawayLightOff),
    item("dpm_model", "Discrete Phase (DPM)", "Lagrangian Module", "m_p * du_p/dt = F_drag + F_grav + F_therm",
        "Sparse sprays, droplets, or dust particles tracked in the carrier flow.", Of, ShearThinningRheo),
    item("multiphase_vof", "Multiphase VOF", "Interface Module", "d(alpha)/dt + div(alpha*u) = 0, alpha in [0, 1]",
        "Sharp immiscible liquid-gas free surfaces, sloshing, and filling flows.", Of, PhaseChangeMushy),
];

fn alias_target(key: &str) -> Option<&'static str> {
    if key.eq_ignore_ascii_case("viscous")
        || key.eq_ignore_ascii_case("turbulence")
        || key.eq_ignore_ascii_case("k-omega sst")
    {
        return Some("viscous_sst");
    }
    if key.eq_ignore_ascii_case("energy") || key.eq_ignore_ascii_case("cht") {
        return Some("energy_cht");
    }
    if key.eq_ignore_ascii_case("radiation") || key.eq_ignore_ascii_case("fvdom") {
        return Some("radiation_fvdom");
    }
    if key.eq_ignore_ascii_case("species")
        || key.eq_ignore_ascii_case("chemistry")
        || key.eq_ignore_ascii_case("combustion")
    {
        return Some("species_chem");
    }
    if key.eq_ignore_ascii_case("battery") || key.eq_ignore_ascii_case("thermal_runaway") {
        return Some("battery_abuse");
    }
    if key.eq_ignore_ascii_case("solidification") || key.eq_ignore_ascii_case("melting") {
        return Some("solidification_mushy");
    }
    if key.eq_ignore_ascii_case("multiphase") || key.eq_ignore_ascii_case("vof") {
        return Some("multiphase_vof");
    }
    if key.eq_ignore_ascii_case("dpm")
        || key.eq_ignore_ascii_case("particles")
        || key.eq_ignore_ascii_case("lagrangian")
    {
        return Some("dpm_model");
    }
    if key.eq_ignore_ascii_case("poroacoustic")
        || key.eq_ignore_ascii_case("acoustics")
        || key.eq_ignore_ascii_case("jca")
    {
        return Some("jca_poroacoustic");
    }
    if key.eq_ignore_ascii_case("mhd")
        || key.eq_ignore_ascii_case("magnetics")
        || key.eq_ignore_ascii_case("bh")
    {
        return Some("magnetic_bh");
    }
    if key.eq_ignore_ascii_case("composite")
        || key.eq_ignore_ascii_case("rve")
        || key.eq_ignore_ascii_case("anisotropic")
    {
        return Some("anisotropic_rve");
    }
    None
}

/// Resolve a model key: exact match, case-insensitive fallback, then module-ID alias.
pub fn find_explainer_idx(key: &str) -> Option<usize> {
    let trimmed = key.trim();
    if trimmed.is_empty() {
        return None;
    }
    if let Some(i) = EXPLAINER_CATALOG.iter().position(|m| m.key == trimmed) {
        return Some(i);
    }
    if let Some(i) = EXPLAINER_CATALOG.iter().position(|m| m.key.eq_ignore_ascii_case(trimmed)) {
        return Some(i);
    }
    let mapped = alias_target(trimmed)?;
    EXPLAINER_CATALOG.iter().position(|m| m.key == mapped)
}
