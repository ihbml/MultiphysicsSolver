//! Extended built-in physics module schemas (Radiation..Fiber + OperatingConditions & MovingMesh).

use std::collections::BTreeMap;

use super::physics_catalog::{mk, pb, pf, pi, ps, pt, vis_bool, vis_param_in, vis_var_not, Ctx};
use crate::ipc::ModuleSchema;

fn radiation_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::vis("Model & Options", "Radiation Model", vis_var_not(&["Off"]));
    pf(&mut p, &c, "emissivity", "Surface Emissivity", "Default radiative wall emissivity.", 0.85, 0.0, 1.0, "-");
    pf(&mut p, &c, "absorption_coeff", "Absorption Coeff", "Participating-medium absorption coefficient.", 0.5, 0.0, 1e5, "1/m");
    pf(&mut p, &c, "scattering_coeff", "Scattering Coeff", "Isotropic radiative scattering coefficient.", 0.0, 0.0, 1e5, "1/m");
    pi(&mut p, &c, "spectral_bands", "Spectral Bands", "Number of non-gray wavelength bands.", 1, 1.0, 64.0, "-");
    ps(&mut p, &c, "solar_load_mode", "Solar Load Model", "Optional external solar radiation loading.", &["Off", "Solar Ray Tracing", "Solar Irradiation"], "Off");
    pf(&mut p, &c, "rad_urf", "Radiation URF", "Under-relaxation factor for radiative intensity.", 0.8, 0.05, 1.0, "-");
    pb(&mut p, &c, "wsggm_enabled", "Enable WSGGM", "Weighted-sum-of-gray-gases absorption model.", false);

    let ca = Ctx::vis("Model & Options", "Angular Discretization", vis_var_not(&["Off"]));
    pi(&mut p, &ca, "n_theta", "n_theta Quadrature", "Legacy polar ordinate count.", 4, 1.0, 32.0, "-");
    pi(&mut p, &ca, "n_phi", "n_phi Quadrature", "Legacy azimuthal ordinate count.", 4, 1.0, 32.0, "-");
    pi(&mut p, &ca, "theta_divisions", "Theta Divisions", "Polar angular discretization divisions.", 4, 1.0, 32.0, "-");
    pi(&mut p, &ca, "phi_divisions", "Phi Divisions", "Azimuthal angular discretization divisions.", 4, 1.0, 32.0, "-");
    pi(&mut p, &ca, "theta_pixels", "Theta Pixels", "Polar pixelation subdivisions per control angle.", 3, 1.0, 16.0, "-");
    pi(&mut p, &ca, "phi_pixels", "Phi Pixels", "Azimuthal pixelation subdivisions per control angle.", 3, 1.0, 16.0, "-");

    mk(
        "Radiation", "Thermal Radiation", "radiation",
        "Surface-to-surface and participating-medium radiative heat transfer models.",
        &["Off", "Rosseland", "P1", "Discrete Transfer (DTRM)", "Surface to Surface (S2S)", "Discrete Ordinates (fvDOM)", "Monte Carlo (MC)"],
        "Discrete Ordinates (fvDOM)", &["Energy"], p,
    )
}

fn multiphase_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c1 = Ctx::new("Model & Options", "Phase Setup");
    pi(&mut p, &c1, "n_eulerian_phases", "Eulerian Phases", "Number of interacting phases tracked.", 2, 2.0, 16.0, "-");
    pb(&mut p, &c1, "coupled_level_set_vof", "Coupled Level-Set + VOF", "Enhance curvature accuracy with level set.", false);
    ps(&mut p, &c1, "vof_formulation", "VOF Formulation", "Volume-fraction time discretization.", &["Explicit", "Implicit"], "Explicit");
    ps(&mut p, &c1, "interface_modeling", "Interface Modeling", "Phase interface reconstruction mode.", &["Sharp", "Sharp/Dispersed", "Dispersed"], "Sharp");
    pb(&mut p, &c1, "interfacial_anti_diffusion", "Interfacial Anti-Diffusion", "Apply compressive anti-diffusion on interfaces.", false);
    pb(&mut p, &c1, "open_channel_flow", "Open Channel Flow", "Enable gravity-driven free-surface wave options.", false);
    pb(&mut p, &c1, "implicit_body_force", "Implicit Body Force", "Stabilize pressure-gradient buoyancy balance.", false);

    let c2 = Ctx::new("Model & Options", "Numerics & Interface");
    pf(&mut p, &c2, "vol_frac_cutoff", "Volume Fraction Cutoff", "Minimum volume fraction clamping threshold.", 1e-6, 1e-12, 0.1, "-");
    pf(&mut p, &c2, "vof_courant_max", "Max VOF Courant #", "Sub-cycling Courant limit for explicit VOF.", 0.25, 0.01, 2.0, "-");
    pf(&mut p, &c2, "surface_tension_n_m", "Surface Tension", "Liquid-gas interfacial surface tension.", 0.0728, 0.0, 10.0, "N/m");

    let cc = Ctx::new("Cavitation & Forces", "Cavitation & Interphase");
    ps(&mut p, &cc, "cavitation_model", "Cavitation Model", "Mass-transfer cavitation closure.", &["Off", "Schnerr-Sauer", "Zwart-Gerber-Belamri"], "Off");
    pf(&mut p, &Ctx::vis("Cavitation & Forces", "Cavitation & Interphase", vis_param_in("cavitation_model", &["Schnerr-Sauer", "Zwart-Gerber-Belamri"])), "vapor_pressure_pa", "Vapor Pressure", "Saturation vapor pressure threshold.", 2340.0, 0.0, 1e7, "Pa");
    ps(&mut p, &cc, "drag_model", "Interphase Drag", "Eulerian dispersed-phase drag law.", &["Schiller-Naumann", "Ishii-Zuber", "Gidaspow"], "Schiller-Naumann");
    ps(&mut p, &cc, "lift_model", "Interphase Lift", "Lateral shear-induced interphase lift force.", &["None", "Tomiyama", "Saffman-Mei"], "None");

    mk(
        "Multiphase", "Multiphase Flow", "multiphase",
        "VOF, Mixture, Wet Steam, Eulerian multiphase, cavitation, and interphase forces.",
        &["Volume of Fluid (VOF)", "Mixture", "Wet Steam", "Eulerian"],
        "Volume of Fluid (VOF)", &[], p,
    )
}

fn species_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::new("Model & Options", "Kinetics & Transport");
    ps(&mut p, &c, "reaction_kinetics", "Reaction Kinetics", "Chemistry-turbulence closure model.", &["laminarArrhenius", "eddyDissipationConcept", "partiallyStirredReactor", "surfaceHeterogeneousKinetics"], "laminarArrhenius");
    pf(&mut p, &c, "activation_ea_kj", "Activation Energy Ea", "Arrhenius activation energy barrier.", 84.0, 0.0, 2000.0, "kJ/mol");
    pf(&mut p, &c, "pre_exp_a", "Pre-Exponential Factor A", "Arrhenius frequency pre-exponential factor.", 1.2e5, 0.0, 1e20, "1/s");
    pf(&mut p, &c, "schmidt_number", "Turbulent Schmidt #", "Ratio of turbulent momentum to mass diffusivity.", 0.7, 0.01, 100.0, "-");
    pb(&mut p, &c, "inlet_diffusion", "Inlet Diffusion", "Include diffusive species flux at inlets.", true);
    pb(&mut p, &c, "thermal_diffusion_soret", "Thermal Diffusion (Soret)", "Couple species flux to temperature gradients.", false);

    let co = Ctx::new("Model & Options", "ODE & Turbulence-Chemistry");
    ps(&mut p, &co, "ode_integrator", "ODE Integrator", "Stiff chemical kinetics time integrator.", &["ROS3P", "MPRK22", "Seulex", "EulerImplicit"], "ROS3P");
    ps(&mut p, &co, "tci_mode", "TCI Closure", "Turbulence-chemistry interaction mode.", &["Laminar", "EDC", "PaSR"], "Laminar");
    pf(&mut p, &co, "lewis_number", "Lewis Number", "Ratio of thermal to mass diffusivity.", 1.0, 0.05, 20.0, "-");

    mk(
        "Species", "Species & Combustion", "reactions",
        "Multi-species transport, chemical kinetics, stiff ODE integration, and combustion closures.",
        &["Species Transport", "Non-Premixed Combustion", "Premixed Combustion", "Partially Premixed Combustion", "Composition PDF Transport"],
        "Species Transport", &["Energy"], p,
    )
}

fn dpm_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let ct = Ctx::new("Tracking", "Tracking Controls");
    pb(&mut p, &ct, "interaction_continuous_phase", "Interact w/ Continuous Phase", "Two-way Eulerian-Lagrangian coupling.", true);
    pb(&mut p, &ct, "unsteady_particle_tracking", "Unsteady Particle Tracking", "Advance parcels transiently with fluid.", false);
    pb(&mut p, &ct, "high_res_tracking", "High-Resolution Tracking", "Node-based high-accuracy face traversal.", true);
    pi(&mut p, &ct, "max_steps", "Max Tracking Steps", "Maximum integration steps per parcel.", 50000, 10.0, 10_000_000.0, "-");
    pi(&mut p, &ct, "step_length_factor", "Step Length Factor", "ODE integration steps per cell crossing.", 5, 1.0, 1000.0, "-");
    pb(&mut p, &ct, "specify_length_scale", "Specify Length Scale", "Override automatic step sizing.", false);

    let cp = Ctx::new("Physical Models", "Forces & Phase Change");
    pb(&mut p, &cp, "thermophoretic_force", "Thermophoretic Force", "Drive fine particles down T gradients.", false);
    pb(&mut p, &cp, "saffman_lift", "Saffman Lift Force", "Shear-induced lift on small particles.", false);
    pb(&mut p, &cp, "virtual_mass", "Virtual Mass Force", "Fluid acceleration displaced by particles.", false);
    pb(&mut p, &cp, "pressure_gradient_force", "Pressure Gradient Force", "Background fluid pressure-gradient force.", false);
    pb(&mut p, &cp, "erosion_accretion", "Erosion / Accretion", "Wall material removal/deposition tracking.", false);
    pb(&mut p, &cp, "pressure_dep_boiling", "Pressure-Dep. Boiling", "Adjust boiling point with local pressure.", false);
    pb(&mut p, &cp, "temp_dep_latent_heat", "Temp-Dep. Latent Heat", "Temperature-dependent vaporization enthalpy.", false);
    pb(&mut p, &cp, "dem_collision", "DEM Collision", "Deterministic soft-sphere collisions.", false);
    pb(&mut p, &cp, "stochastic_collision", "Stochastic Collision", "Statistical droplet collision/coalescence.", false);
    pb(&mut p, &cp, "breakup", "Droplet Breakup", "Secondary aerodynamic droplet breakup.", false);

    mk(
        "DPM", "Discrete Phase (DPM)", "multiphase",
        "Lagrangian parcel tracking, forces, erosion, and spray physics.",
        &["coupledLagrangian", "oneWayLagrangian"],
        "coupledLagrangian", &[], p,
    )
}

fn battery_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let cm = Ctx::new("Model Options", "MSMD Coupling");
    ps(&mut p, &cm, "echem_model", "E-Chem Submodel", "Electrochemical polarization submodel.", &["NTGK/DCIR", "Equivalent Circuit Model", "Newman P2D", "User-defined"], "NTGK/DCIR");
    pb(&mut p, &cm, "reduced_order_method", "Reduced Order Method", "Enable ROM acceleration for multi-cell packs.", false);
    pb(&mut p, &cm, "joule_heat_passive_zones", "Joule Heat in Passive Zones", "Include Ohmic heating in busbars/tabs.", true);
    pb(&mut p, &cm, "echem_heat_source", "E-Chem Heat Source", "Reversible and polarization heat sources.", true);
    pf(&mut p, &cm, "current_urf", "Current URF", "Under-relaxation factor for current potential.", 0.8, 0.05, 1.0, "-");
    pf(&mut p, &cm, "voltage_urf", "Voltage URF", "Under-relaxation factor for terminal voltage.", 1.0, 0.05, 1.0, "-");
    pb(&mut p, &cm, "cluster_cells", "Cluster Cells", "Group identical series/parallel cells.", true);

    let ce = Ctx::new("Electrical", "Operating Point & Limits");
    pf(&mut p, &ce, "nominal_capacity_ah", "Nominal Capacity", "Rated single-cell or pack capacity.", 14.6, 0.001, 10000.0, "Ah");
    ps(&mut p, &ce, "solution_option", "Solution Option", "Operating load specification mode.", &["Specified C-Rate", "Specified System Current", "Specified System Voltage", "Specified System Power", "Specified Resistance", "Profile Table", "Boundary Conditions"], "Specified C-Rate");
    pf(&mut p, &Ctx::vis("Electrical", "Operating Point & Limits", vis_param_in("solution_option", &["Specified C-Rate"])), "c_rate", "C-Rate", "Normalized charge/discharge rate.", 1.0, 0.0, 100.0, "C");
    pf(&mut p, &Ctx::vis("Electrical", "Operating Point & Limits", vis_param_in("solution_option", &["Specified System Current"])), "system_current_a", "System Current", "Prescribed electrical current.", 1.0, -10000.0, 10000.0, "A");
    pf(&mut p, &Ctx::vis("Electrical", "Operating Point & Limits", vis_param_in("solution_option", &["Specified System Voltage"])), "system_voltage_v", "System Voltage", "Prescribed terminal voltage.", 4.0, 0.0, 2000.0, "V");
    pf(&mut p, &Ctx::vis("Electrical", "Operating Point & Limits", vis_param_in("solution_option", &["Specified System Power"])), "system_power_w", "System Power", "Prescribed electrical power load.", 60.0, -1e6, 1e6, "W");
    pf(&mut p, &Ctx::vis("Electrical", "Operating Point & Limits", vis_param_in("solution_option", &["Specified Resistance"])), "ext_resistance_ohm", "External Resistance", "External load resistance.", 1.0, 0.0, 1e6, "Ohm");
    pf(&mut p, &ce, "min_stop_voltage_v", "Min Stop Voltage", "Lower discharge cutoff voltage.", 3.0, 0.0, 2000.0, "V");
    pf(&mut p, &ce, "max_stop_voltage_v", "Max Stop Voltage", "Upper charge cutoff voltage.", 4.3, 0.0, 2000.0, "V");
    ps(&mut p, &ce, "stop_criterion", "Stop Criterion", "Cycle termination criterion.", &["Voltage", "SOC"], "Voltage");

    let cecm = Ctx::new("ECM & Thermal Runaway", "2RC Equivalent Circuit");
    pf(&mut p, &cecm, "ecm_r0_ohm", "Series Resistance R0", "Instantaneous Ohmic internal resistance.", 0.015, 1e-6, 100.0, "Ohm");
    pf(&mut p, &cecm, "ecm_r1_ohm", "RC Branch 1 Resistance R1", "Fast charge-transfer polarization resistance.", 0.010, 1e-6, 100.0, "Ohm");
    pf(&mut p, &cecm, "ecm_c1_f", "RC Branch 1 Capacitance C1", "Fast double-layer capacitance.", 1500.0, 1e-3, 1e7, "F");
    pf(&mut p, &cecm, "ecm_r2_ohm", "RC Branch 2 Resistance R2", "Slow diffusion polarization resistance.", 0.008, 1e-6, 100.0, "Ohm");
    pf(&mut p, &cecm, "ecm_c2_f", "RC Branch 2 Capacitance C2", "Slow concentration polarization capacitance.", 3000.0, 1e-3, 1e7, "F");

    let ctr = Ctx::new("ECM & Thermal Runaway", "Thermal Runaway");
    pb(&mut p, &ctr, "runaway_enabled", "Enable Thermal Runaway", "Activate Arrhenius exothermic abuse kinetics.", false);
    pf(&mut p, &Ctx::vis("ECM & Thermal Runaway", "Thermal Runaway", vis_bool("runaway_enabled")), "runaway_ea_j_mol", "Activation Energy Ea", "Exothermic runaway activation energy.", 1.35e5, 1e3, 1e7, "J/mol");
    pf(&mut p, &Ctx::vis("ECM & Thermal Runaway", "Thermal Runaway", vis_bool("runaway_enabled")), "runaway_h_rxn_j_kg", "Heat of Reaction H_rxn", "Specific exothermic decomposition heat.", 1.5e6, 1e3, 1e9, "J/kg");

    mk(
        "Battery", "Battery (MSMD / CHT)", "thermal",
        "Multi-Scale Multi-Domain electrochemical-thermal battery modeling, 2RC ECM, and thermal runaway.",
        &["MSMD", "CHT Coupling", "FMU-CHT Coupling", "Circuit Network"],
        "MSMD", &["Energy"], p,
    )
}

fn acoustics_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::new("Model & Options", "Acoustic Parameters");
    pf(&mut p, &c, "far_field_density", "Far-Field Density", "Ambient fluid density.", 1.225, 0.001, 2000.0, "kg/m³");
    pf(&mut p, &c, "sound_speed_ms", "Speed of Sound", "Ambient speed of sound c0.", 340.0, 10.0, 10000.0, "m/s");
    pf(&mut p, &c, "ref_acoustic_power_w", "Ref Acoustic Power", "Reference power for dB SPL.", 1e-12, 1e-20, 1.0, "W");
    pi(&mut p, &c, "n_realizations", "Realizations", "Stochastic velocity realizations.", 200, 1.0, 10000.0, "-");
    pi(&mut p, &c, "n_fourier_modes", "Fourier Modes", "Fourier modes per realization.", 50, 1.0, 5000.0, "-");
    mk("Acoustics", "Acoustics", "acoustics", "Aeroacoustic broadband noise and far-field analogies (FWH/Curle).", &["Broadband Noise Sources", "Ffowcs Williams-Hawkings (FWH)", "Curle Analogy"], "Broadband Noise Sources", &[], p)
}

fn ewf_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::vis("Model & Options", "Film Properties", vis_var_not(&["Off"]));
    pb(&mut p, &c, "ewf_enabled", "Enable Wall Film", "Activate thin liquid film transport.", true);
    pf(&mut p, &c, "film_density", "Film Density", "Liquid wall-film density.", 1000.0, 1.0, 20000.0, "kg/m³");
    pf(&mut p, &c, "film_viscosity", "Film Viscosity", "Dynamic viscosity of liquid film.", 0.001, 1e-7, 1000.0, "Pa·s");
    mk("EWF", "Eulerian Wall Film (EWF)", "multiphase", "2D kinematic thin-film transport on wall boundaries.", &["kinematicThinFilm", "Off"], "kinematicThinFilm", &[], p)
}

fn porous_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::new("Model & Options", "Resistance & HEX");
    pf(&mut p, &c, "porosity", "Porosity", "Open fluid volume fraction.", 0.45, 0.001, 1.0, "-");
    pf(&mut p, &c, "darcy_d", "Viscous Resistance D", "Inverse permeability 1/alpha.", 1e7, 0.0, 1e15, "1/m²");
    pf(&mut p, &c, "forchheimer_f", "Inertial Resistance F", "Quadratic loss coefficient C2.", 100.0, 0.0, 1e8, "1/m");
    pb(&mut p, &c, "dual_cell_mode", "Dual-Cell HEX", "Dual-cell cross-flow heat exchanger.", false);
    pb(&mut p, &c, "macro_hex_mode", "Macro HEX", "Lumped NTU/effectiveness HEX.", false);
    mk("Porous", "Porous Media & HEX", "flow_turbulence", "Darcy-Forchheimer resistance and simplified HEX models.", &["darcyForchheimer", "dualCellHEX", "macroHEX"], "darcyForchheimer", &[], p)
}

fn structural_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::vis("Model & Options", "Elasticity & Thermal Stress", vis_var_not(&["Off"]));
    pb(&mut p, &c, "thermal_effects", "Thermal Expansion", "Include coupled thermal strain.", true);
    pf(&mut p, &c, "youngs_modulus_gpa", "Young's Modulus", "Isotropic elastic modulus E.", 200.0, 0.001, 2000.0, "GPa");
    pf(&mut p, &c, "poisson_ratio", "Poisson's Ratio", "Lateral-to-axial strain ratio nu.", 0.3, -0.99, 0.499, "-");
    pf(&mut p, &c, "rayleigh_alpha", "Rayleigh Damping alpha", "Mass-proportional Rayleigh damping coefficient.", 0.01, 0.0, 100.0, "1/s");
    pf(&mut p, &c, "rayleigh_beta", "Rayleigh Damping beta", "Stiffness-proportional Rayleigh damping coefficient.", 0.002, 0.0, 10.0, "s");
    ps(&mut p, &c, "fsi_coupling", "FSI Coupling Accelerator", "Partitioned fluid-structure interface stabilization.", &["Aitken-Delta2", "IQN-ILS", "Fixed-URF"], "Aitken-Delta2");
    mk("Structural", "Structural Mechanics", "solver", "Fluid-structure and thermo-mechanical stress analysis.", &["Linear Elasticity", "Nonlinear Elasticity", "Off"], "Linear Elasticity", &[], p)
}

fn potential_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::new("Model & Options", "Electrical Potential");
    pb(&mut p, &c, "include_joule_heating", "Include Joule Heating", "Add Ohmic heating to energy equation.", false);
    pf(&mut p, &c, "elec_conductivity_s_m", "Elec. Conductivity", "Isotropic electrical conductivity sigma.", 3.5e7, 1e-12, 1e10, "S/m");
    ps(&mut p, &c, "electrochem_mode", "Electrochem Submodel", "Optional electrochemical reaction submodel.", &["None", "Lithium-ion Battery Model", "Electrolysis and H2 Pump Model"], "None");
    mk("Potential", "Potential / Electrochemistry", "mhd", "Electrical potential, Joule heating, and electrochemistry.", &["Potential Equation", "Li-Ion Battery", "Electrolysis H2"], "Potential Equation", &[], p)
}

fn vbm_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::new("Model & Options", "Rotor Disk Setup");
    pb(&mut p, &c, "vbm_enabled", "Enable VBM", "Apply blade-element momentum sources.", true);
    pi(&mut p, &c, "num_rotor_zones", "Rotor Zones", "Number of virtual rotor disks.", 1, 1.0, 32.0, "-");
    pf(&mut p, &c, "rotor_rpm", "Rotor Speed", "Primary virtual blade disk RPM.", 3000.0, 0.0, 200_000.0, "rpm");
    mk("VBM", "Virtual Blade Model (VBM)", "flow_turbulence", "Time-averaged actuator-disk rotor momentum model.", &["Embedded Disk", "Floating Disk"], "Embedded Disk", &[], p)
}

fn fiber_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let c = Ctx::vis("Model & Options", "Drag, Heat & Rheology", vis_var_not(&["Off"]));
    pt(&mut p, &c, "drag_model", "Drag Model", "Air-drag correlation identifier.", "const-drag");
    pf(&mut p, &c, "drag_coeff", "Drag Coefficient", "Dimensionless filament drag factor.", 0.0, 0.0, 100.0, "-");
    pf(&mut p, &c, "htc_w_m2k", "Heat Transfer Coeff", "Convective HTC along fiber.", 200.0, 0.0, 1e6, "W/(m²·K)");
    pf(&mut p, &c, "mtc_ms", "Mass Transfer Coeff", "Evaporation mass transfer coefficient.", 0.05, 0.0, 100.0, "m/s");
    ps(&mut p, &c, "rheology_model", "Rheology Model", "Polymer viscosity law.", &["newtonian", "power-law"], "newtonian");
    pf(&mut p, &c, "zero_shear_visc", "Zero-Shear Viscosity", "Limiting melt viscosity.", 0.0, 0.0, 1e6, "Pa·s");
    pf(&mut p, &c, "flow_index_n", "Flow Index n", "Power-law shear-thinning exponent.", 1.0, 0.05, 5.0, "-");
    mk("Fiber", "Fiber Model", "multiphase", "1D melt-spun and dry-spun polymer filament coupling.", &["Melt Spun Fibers", "Dry Spun Fibers", "Off"], "Melt Spun Fibers", &[], p)
}

fn operating_conditions_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let co = Ctx::new("Operating Point", "Operating Conditions");
    pf(&mut p, &co, "p_operating_pa", "Operating Pressure", "Reference gauge-to-absolute pressure.", 101325.0, 0.0, 1e9, "Pa");
    pf(&mut p, &co, "t_operating_k", "Operating Temperature", "Ambient reference temperature.", 298.15, 1.0, 6000.0, "K");
    pf(&mut p, &co, "gravity_x_ms2", "Gravity X", "X-component of gravitational acceleration.", 0.0, -1000.0, 1000.0, "m/s²");
    pf(&mut p, &co, "gravity_y_ms2", "Gravity Y", "Y-component of gravitational acceleration.", -9.81, -1000.0, 1000.0, "m/s²");
    pf(&mut p, &co, "gravity_z_ms2", "Gravity Z", "Z-component of gravitational acceleration.", 0.0, -1000.0, 1000.0, "m/s²");

    let cr = Ctx::new("Reference Values", "Reference Quantities");
    pf(&mut p, &cr, "ref_area_m2", "Reference Area", "Characteristic projected area for Cd/Cl.", 0.01, 1e-12, 1e6, "m²");
    pf(&mut p, &cr, "ref_length_m", "Reference Length", "Characteristic chord/diameter length scale.", 0.062, 1e-9, 1e4, "m");
    pf(&mut p, &cr, "ref_velocity_ms", "Reference Velocity", "Free-stream reference velocity magnitude.", 45.0, 0.0, 1e5, "m/s");
    pf(&mut p, &cr, "ref_density_kg_m3", "Reference Density", "Reference fluid density for normalization.", 1.225, 1e-9, 1e5, "kg/m³");

    mk(
        "OperatingConditions", "Operating & Reference", "domain",
        "Operating pressure/temperature, gravity vector, and aerodynamic reference quantities.",
        &["Standard Atmosphere (101325 Pa)", "Custom Operating", "Vacuum / High-Altitude"],
        "Standard Atmosphere (101325 Pa)", &[], p,
    )
}

fn moving_mesh_schema() -> ModuleSchema {
    let mut p = BTreeMap::new();
    let cm = Ctx::new("Motion Setup", "Rotation & Axis");
    pf(&mut p, &cm, "mrf_rpm", "Rotational Speed", "Zone angular speed in revolutions per minute.", 3000.0, -500_000.0, 500_000.0, "rpm");
    pf(&mut p, &cm, "axis_x", "Rotation Axis X", "X-component of rotation axis direction.", 0.0, -1.0, 1.0, "-");
    pf(&mut p, &cm, "axis_y", "Rotation Axis Y", "Y-component of rotation axis direction.", 1.0, -1.0, 1.0, "-");
    pf(&mut p, &cm, "axis_z", "Rotation Axis Z", "Z-component of rotation axis direction.", 0.0, -1.0, 1.0, "-");
    pf(&mut p, &cm, "origin_x_m", "Origin X", "X-coordinate of rotation axis origin.", 0.0, -1e6, 1e6, "m");
    pf(&mut p, &cm, "origin_y_m", "Origin Y", "Y-coordinate of rotation axis origin.", 0.0, -1e6, 1e6, "m");
    pf(&mut p, &cm, "origin_z_m", "Origin Z", "Z-coordinate of rotation axis origin.", 0.0, -1e6, 1e6, "m");

    let cr = Ctx::new("Rigid Body / Options", "6-DOF & Remeshing");
    pf(&mut p, &cr, "body_mass_kg", "Rigid Body Mass", "Inertial mass for 6-DOF solver coupling.", 1.5, 1e-6, 1e9, "kg");
    pb(&mut p, &cr, "remesh_enabled", "Enable Dynamic Remeshing", "Allow topology remeshing during large motion.", false);

    mk(
        "MovingMesh", "MRF, Sliding & 6-DOF", "flow_turbulence",
        "Multiple reference frames (MRF), sliding AMI meshes, 6-DOF rigid-body motion, and overset.",
        &["MRF (Frozen Rotor)", "Sliding Mesh (AMI)", "6-DOF Rigid Body", "Overset (Chimera)"],
        "MRF (Frozen Rotor)", &[], p,
    )
}

/// Returns the 14 extended built-in physics module schemas concatenated into the 17-module catalog.
pub(super) fn build_extended_schemas() -> Vec<ModuleSchema> {
    vec![
        radiation_schema(), multiphase_schema(), species_schema(), dpm_schema(), battery_schema(),
        acoustics_schema(), ewf_schema(), porous_schema(), structural_schema(), potential_schema(),
        vbm_schema(), fiber_schema(), operating_conditions_schema(), moving_mesh_schema(),
    ]
}
