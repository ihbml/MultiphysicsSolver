"""Data-driven UI schema catalog (Paket 3.B v0.3.0 & Paket 3.C v0.3.1).

Mirrors ``frontend/cockpit_rs/src/state/physics_catalog.rs`` and
``physics_catalog_ext.rs`` 1:1 while keeping backward compatibility with
legacy IPC tests (``turbulence_intensity``, ``wall_treatment``, etc.).

Every ``visible_if`` strictly follows the Rust serde contract in
``frontend/cockpit_rs/src/ipc/protocol.rs``:
  - ``variant_in``: list[str]
  - ``variant_not_in``: list[str]
  - ``param_eq``: dict[str, str]
  - ``param_in``: dict[str, list[str]]
  - ``param_bool_true``: list[str]
"""

from __future__ import annotations

from copy import deepcopy
from typing import Any, Dict, List, Optional


def _vis(
    variant_in: Optional[List[str]] = None,
    variant_not_in: Optional[List[str]] = None,
    param_eq: Optional[Dict[str, str]] = None,
    param_in: Optional[Dict[str, List[str]]] = None,
    param_bool_true: Optional[List[str]] = None,
) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    if variant_in:
        out["variant_in"] = list(variant_in)
    if variant_not_in:
        out["variant_not_in"] = list(variant_not_in)
    if param_eq:
        out["param_eq"] = {str(k): str(v) for k, v in param_eq.items()}
    if param_in:
        out["param_in"] = {str(k): [str(x) for x in vs] for k, vs in param_in.items()}
    if param_bool_true:
        out["param_bool_true"] = [str(k) for k in param_bool_true]
    return out


def _pf(
    tab: str, group: str, label: str, desc: str, default: float,
    lo: float, hi: float, unit_si: str, status: str = "supported",
    vis: Optional[Dict[str, Any]] = None, display_unit: Optional[str] = None,
) -> Dict[str, Any]:
    d: Dict[str, Any] = {
        "type": "float", "label": label, "description": desc,
        "default": float(default), "min": float(lo), "max": float(hi),
        "unit_si": unit_si, "tab": tab, "group": group, "support_status": status,
    }
    if display_unit:
        d["display_unit_default"] = display_unit
    if vis:
        d["visible_if"] = vis
    return d


def _pi(
    tab: str, group: str, label: str, desc: str, default: int,
    lo: float, hi: float, unit_si: str = "-", status: str = "supported",
    vis: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    d: Dict[str, Any] = {
        "type": "int", "label": label, "description": desc,
        "default": int(default), "min": float(lo), "max": float(hi),
        "unit_si": unit_si, "tab": tab, "group": group, "support_status": status,
    }
    if vis:
        d["visible_if"] = vis
    return d


def _pb(
    tab: str, group: str, label: str, desc: str, default: bool,
    status: str = "supported", vis: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    d: Dict[str, Any] = {
        "type": "bool", "label": label, "description": desc,
        "default": bool(default), "unit_si": "-",
        "tab": tab, "group": group, "support_status": status,
    }
    if vis:
        d["visible_if"] = vis
    return d


def _ps(
    tab: str, group: str, label: str, desc: str, options: List[str],
    default: str, status: str = "supported", vis: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    d: Dict[str, Any] = {
        "type": "select", "label": label, "description": desc,
        "options": list(options), "default": default, "unit_si": "-",
        "tab": tab, "group": group, "support_status": status,
    }
    if vis:
        d["visible_if"] = vis
    return d


def _pt(
    tab: str, group: str, label: str, desc: str, default: str,
    status: str = "supported", vis: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    d: Dict[str, Any] = {
        "type": "string", "label": label, "description": desc,
        "default": default, "unit_si": "-",
        "tab": tab, "group": group, "support_status": status,
    }
    if vis:
        d["visible_if"] = vis
    return d


def _pl(
    tab: str, group: str, label: str, desc: str, default: List[str],
    status: str = "supported", vis: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    d: Dict[str, Any] = {
        "type": "list", "label": label, "description": desc,
        "default": list(default), "unit_si": "-",
        "tab": tab, "group": group, "support_status": status,
    }
    if vis:
        d["visible_if"] = vis
    return d


def _mk(
    module_id: str, display_name: str, ui_category: str, description: str,
    variants: List[str], default_variant: str, requires: List[str],
    parameters: Dict[str, Any], support_status: str = "supported",
) -> Dict[str, Any]:
    return {
        "module_id": module_id, "display_name": display_name,
        "ui_category": ui_category, "description": description,
        "variants": list(variants), "default_variant": default_variant,
        "requires_modules": list(requires), "support_status": support_status,
        "parameters": parameters,
    }


def _viscous_schema() -> Dict[str, Any]:
    turb_off = ["Inviscid", "Laminar"]
    vt = _vis(variant_not_in=turb_off)
    vi = _vis(variant_not_in=["Inviscid"])
    kw = ["k-omega SST", "SST k-omega", "k-omega Standard", "k-omega GEKO", "k-omega BSL", "Transition SST (4 eqn)"]
    vk = _vis(variant_in=kw)
    vke = _vis(variant_in=["k-epsilon", "k-epsilon (2 eqn)"])
    vsa = _vis(variant_in=["Spalart-Allmaras", "Spalart-Allmaras (1 eqn)"])
    vtr = _vis(variant_in=["Transition SST (4 eqn)", "Transition k-kl-omega (3 eqn)"])
    vles = _vis(variant_in=["LES WALE", "LES (WALE)", "DES / IDDES", "SAS"])
    p: Dict[str, Any] = {
        "turbulence_intensity": _pf("Model & Options", "Inlet Turbulence", "Turbulenzintensität I", "Freistrom-Turbulenzgrad am Einlass", 0.05, 0.001, 0.50, "-", "supported", vt, "%"),
        "turbulence_intensity_pct": _pf("Model & Options", "Inlet Turbulence", "Turbulence Intensity", "Inlet turbulence intensity I (%)", 5.0, 0.01, 50.0, "%", "supported", vt),
        "turbulent_length_scale_m": _pf("Model & Options", "Inlet Turbulence", "Turbulent Length Scale", "Characteristic eddy length scale at inlet", 0.01, 1e-6, 100.0, "m", "supported", vt),
        "wall_treatment": _ps("Model & Options", "Near-Wall & Options", "Wandbehandlung", "Auflösung der laminaren Unterschicht vs. Wandfunktionen", ["lowRe_yPlus1", "nutkWallFunction"], "lowRe_yPlus1", "supported", _vis(variant_in=["k-omega SST", "Spalart-Allmaras", "Spalart-Allmaras (1 eqn)", "k-epsilon", "k-epsilon (2 eqn)"])),
        "target_y_plus": _pf("Model & Options", "Near-Wall & Options", "Target y+", "Target dimensionless wall distance for BL sizing", 0.9, 0.05, 300.0, "-", "supported", vt),
        "near_wall_treatment": _ps("Model & Options", "Near-Wall & Options", "Near-Wall Treatment", "Wall function or low-Re resolution strategy", ["correlation", "lowRe_yPlus1", "enhancedWallTreatment", "standardWallFn", "scalableWallFn"], "correlation", "supported", vt),
        "low_re_corrections": _pb("Model & Options", "Near-Wall & Options", "Low-Re Corrections", "Enable damping functions for low-Re boundary layers", False, "planned", vt),
        "viscous_work": _pb("Model & Options", "Near-Wall & Options", "Viscous Heating", "Include viscous dissipation term in energy equation", False, "supported", vi),
        "transition_model": _ps("Model & Options", "Near-Wall & Options", "Transition Model", "Boundary-layer transition formulation", ["none", "gamma-ReTheta", "intermittency"], "none", "supported", vt),
        "curvature_correction": _pb("Model & Options", "Corrections", "Curvature Correction", "Streamline curvature and rotation sensitizer", False, "supported", vt),
        "ccurv": _pf("Model & Options", "Corrections", "Ccurv Factor", "Empirical multiplier for curvature correction", 1.0, 0.0, 10.0, "-", "supported", _vis(variant_not_in=turb_off, param_bool_true=["curvature_correction"])),
        "corner_flow_correction": _pb("Model & Options", "Corrections", "Corner Flow Correction", "Anisotropic correction for secondary corner vortices", False, "planned", vt),
        "ccorner": _pf("Model & Options", "Corrections", "Ccorner Factor", "Empirical multiplier for corner flow correction", 1.0, 0.0, 10.0, "-", "planned", _vis(variant_not_in=turb_off, param_bool_true=["corner_flow_correction"])),
        "production_kato_launder": _pb("Model & Options", "Corrections", "Production Kato-Launder", "Suppress stagnation TKE spike via strain-vorticity product", False, "planned", vt),
        "production_limiter": _pb("Model & Options", "Corrections", "Production Limiter", "Clip excessive TKE production near stagnation zones", True, "supported", vt),
        "alpha_star_inf": _pf("Model Constants", "k-omega SST Constants", "Alpha*_inf", "High-Re damping coefficient alpha*_inf", 1.0, 0.01, 5.0, "-", "planned", vk),
        "alpha_inf": _pf("Model Constants", "k-omega SST Constants", "Alpha_inf", "Asymptotic omega-production coefficient alpha_inf", 0.52, 0.01, 5.0, "-", "planned", vk),
        "beta_star_inf": _pf("Model Constants", "k-omega SST Constants", "Beta*_inf", "Maps to kOmegaSSTCoeffs.betaStar", 0.09, 0.001, 1.0, "-", "supported", vk),
        "a1": _pf("Model Constants", "k-omega SST Constants", "a1 (SST Limiter)", "Maps to kOmegaSSTCoeffs.a1", 0.31, 0.01, 2.0, "-", "supported", vk),
        "beta_i_inner": _pf("Model Constants", "k-omega SST Constants", "Beta_i (Inner)", "Maps to kOmegaSSTCoeffs.beta1", 0.075, 0.001, 1.0, "-", "supported", vk),
        "beta_i_outer": _pf("Model Constants", "k-omega SST Constants", "Beta_i (Outer)", "Maps to kOmegaSSTCoeffs.beta2", 0.0828, 0.001, 1.0, "-", "supported", vk),
        "tke_inner_prandtl": _pf("Model Constants", "k-omega SST Constants", "TKE (Inner) Prandtl #", "Maps to kOmegaSSTCoeffs.alphaK1 = 1/val", 1.176, 0.1, 10.0, "-", "supported", vk),
        "tke_outer_prandtl": _pf("Model Constants", "k-omega SST Constants", "TKE (Outer) Prandtl #", "Maps to kOmegaSSTCoeffs.alphaK2 = 1/val", 1.0, 0.1, 10.0, "-", "supported", vk),
        "sdr_inner_prandtl": _pf("Model Constants", "k-omega SST Constants", "SDR (Inner) Prandtl #", "Maps to kOmegaSSTCoeffs.alphaOmega1 = 1/val", 2.0, 0.1, 10.0, "-", "supported", vk),
        "sdr_outer_prandtl": _pf("Model Constants", "k-omega SST Constants", "SDR (Outer) Prandtl #", "Maps to kOmegaSSTCoeffs.alphaOmega2 = 1/val", 1.168, 0.1, 10.0, "-", "supported", vk),
        "energy_prandtl": _pf("Model Constants", "k-omega SST Constants", "Energy Prandtl #", "Turbulent Prandtl number Pr_t for energy transport", 0.85, 0.1, 5.0, "-", "supported", vk),
        "wall_prandtl": _pf("Model Constants", "k-omega SST Constants", "Wall Prandtl #", "Wall-adjacent turbulent Prandtl number (0/alphat)", 0.85, 0.1, 5.0, "-", "supported", vk),
        "prod_limiter_clip": _pf("Model Constants", "k-omega SST Constants", "Production Limiter Clip Factor", "Maps to kOmegaSSTCoeffs.c1", 10.0, 1.0, 100.0, "-", "supported", _vis(variant_in=kw, param_bool_true=["production_limiter"])),
        "ke_variant": _ps("Model Constants", "k-epsilon Constants", "k-epsilon Sub-Model", "Two-equation k-epsilon closure formulation", ["Standard", "RNG", "Realizable"], "Standard", "supported", vke),
        "c_mu": _pf("Model Constants", "k-epsilon Constants", "C_mu", "Maps to kEpsilonCoeffs.Cmu", 0.09, 0.01, 0.5, "-", "supported", vke),
        "c1_epsilon": _pf("Model Constants", "k-epsilon Constants", "C1-epsilon", "Maps to kEpsilonCoeffs.C1", 1.44, 0.5, 3.0, "-", "supported", vke),
        "c2_epsilon": _pf("Model Constants", "k-epsilon Constants", "C2-epsilon", "Maps to kEpsilonCoeffs.C2", 1.92, 0.5, 4.0, "-", "supported", vke),
        "sigma_k_eps": _pf("Model Constants", "k-epsilon Constants", "TKE Prandtl # (sigma_k)", "Maps to kEpsilonCoeffs.sigmaK", 1.0, 0.1, 5.0, "-", "supported", vke),
        "sigma_eps": _pf("Model Constants", "k-epsilon Constants", "Epsilon Prandtl # (sigma_eps)", "Maps to kEpsilonCoeffs.sigmaEps", 1.3, 0.1, 5.0, "-", "supported", vke),
        "sa_cb1": _pf("Model Constants", "Spalart-Allmaras Constants", "C_b1", "Maps to SpalartAllmarasCoeffs.Cb1", 0.1355, 0.01, 1.0, "-", "supported", vsa),
        "sa_cb2": _pf("Model Constants", "Spalart-Allmaras Constants", "C_b2", "Maps to SpalartAllmarasCoeffs.Cb2", 0.622, 0.05, 2.0, "-", "supported", vsa),
        "sa_cv1": _pf("Model Constants", "Spalart-Allmaras Constants", "C_v1", "Maps to SpalartAllmarasCoeffs.Cv1", 7.1, 1.0, 20.0, "-", "supported", vsa),
        "sa_sigma": _pf("Model Constants", "Spalart-Allmaras Constants", "Sigma", "Maps to SpalartAllmarasCoeffs.sigmaNut", 0.6667, 0.1, 5.0, "-", "supported", vsa),
        "sa_cw2": _pf("Model Constants", "Spalart-Allmaras Constants", "C_w2", "Maps to SpalartAllmarasCoeffs.Cw2", 0.3, 0.05, 2.0, "-", "supported", vsa),
        "sa_cw3": _pf("Model Constants", "Spalart-Allmaras Constants", "C_w3", "Maps to SpalartAllmarasCoeffs.Cw3", 2.0, 0.5, 10.0, "-", "supported", vsa),
        "trans_ca1": _pf("Model Constants", "Transition Constants", "C_a1", "Intermittency production constant Ca1", 2.0, 0.1, 10.0, "-", "supported", vtr),
        "trans_ce1": _pf("Model Constants", "Transition Constants", "C_e1", "Intermittency destruction constant Ce1", 1.0, 0.1, 10.0, "-", "supported", vtr),
        "trans_ca2": _pf("Model Constants", "Transition Constants", "C_a2", "Transition relaminarization constant Ca2", 0.06, 0.001, 1.0, "-", "supported", vtr),
        "trans_ce2": _pf("Model Constants", "Transition Constants", "C_e2", "Transition damping constant Ce2", 50.0, 1.0, 200.0, "-", "supported", vtr),
        "trans_sigma_f": _pf("Model Constants", "Transition Constants", "Sigma_f", "Intermittency turbulent Prandtl number", 1.0, 0.1, 10.0, "-", "supported", vtr),
        "trans_sigma_theta": _pf("Model Constants", "Transition Constants", "Sigma_theta_t", "Momentum-thickness Re_theta_t Prandtl number", 2.0, 0.1, 10.0, "-", "supported", vtr),
        "les_subgrid_model": _ps("Model Constants", "LES / DES Constants", "Subgrid-Scale Model", "LES subgrid eddy-viscosity closure", ["WALE", "Smagorinsky", "Dynamic-kEqn"], "WALE", "supported", vles),
        "les_cw": _pf("Model Constants", "LES / DES Constants", "C_w (WALE)", "WALE subgrid-scale constant Cw", 0.325, 0.05, 1.0, "-", "supported", vles),
        "les_cs": _pf("Model Constants", "LES / DES Constants", "C_s (Smagorinsky)", "Smagorinsky subgrid-scale constant Cs", 0.1, 0.01, 0.5, "-", "supported", vles),
        "des_cdes": _pf("Model Constants", "LES / DES Constants", "C_DES", "DES/IDDES length-scale shielding constant", 0.65, 0.1, 2.0, "-", "supported", vles),
    }
    return _mk(
        "Viscous", "Viscous & Turbulence", "flow_turbulence",
        "Momentum viscosity, RANS/SRS/LES turbulence closures, near-wall treatment, and model constants.",
        [
            "Inviscid", "Laminar", "Spalart-Allmaras (1 eqn)", "k-epsilon (2 eqn)",
            "k-omega SST", "k-omega Standard", "k-omega GEKO", "k-omega BSL",
            "Transition k-kl-omega (3 eqn)", "Transition SST (4 eqn)",
            "Reynolds Stress (7 eqn)", "SAS", "DES / IDDES", "LES (WALE)",
        ],
        "k-omega SST", [], p, "supported",
    )


def _energy_schema() -> Dict[str, Any]:
    sh_v = _vis(param_bool_true=["shell_conduction_enabled"])
    sm_v = _vis(param_bool_true=["solidification_enabled"])
    p: Dict[str, Any] = {
        "cht_coupling_mode": _ps("Thermal Wall BC", "Boundary Formulation", "CHT-Kopplungsmodus", "Thermische Kopplung für Festkörperzonen", ["none", "conjugate_heat_transfer"], "none"),
        "thermal_bc_mode": _ps("Thermal Wall BC", "Boundary Formulation", "Thermal Wall Condition", "Heat-transfer formulation on thermal walls", ["Heat Flux", "Temperature", "Convective Heat Transfer", "Radiation", "Mixed", "Coupled (CHT)", "System Coupling"], "Coupled (CHT)"),
        "heat_flux_w_m2": _pf("Thermal Wall BC", "Boundary Formulation", "Heat Flux", "Prescribed wall-normal heat flux", 0.0, -1e9, 1e9, "W/m^2", "supported", _vis(param_in={"thermal_bc_mode": ["Heat Flux"]})),
        "wall_temp_k": _pf("Thermal Wall BC", "Boundary Formulation", "Wall Temperature", "Prescribed isothermal wall temperature", 1180.0, 1.0, 6000.0, "K", "supported", _vis(param_in={"thermal_bc_mode": ["Temperature"]})),
        "h_conv_w_m2k": _pf("Thermal Wall BC", "Boundary Formulation", "Heat Transfer Coeff", "External convective heat transfer coefficient", 120.0, 0.0, 1e6, "W/(m^2*K)", "supported", _vis(param_in={"thermal_bc_mode": ["Convective Heat Transfer", "Mixed"]})),
        "t_free_stream_k": _pf("Thermal Wall BC", "Boundary Formulation", "Free-Stream Temp", "Bulk ambient temperature T_inf", 300.0, 1.0, 6000.0, "K", "supported", _vis(param_in={"thermal_bc_mode": ["Convective Heat Transfer", "Mixed"]})),
        "ext_emissivity": _pf("Thermal Wall BC", "Boundary Formulation", "External Emissivity", "Surface emissivity to external enclosure", 0.85, 0.0, 1.0, "-", "supported", _vis(param_in={"thermal_bc_mode": ["Radiation", "Mixed"]})),
        "t_ext_rad_k": _pf("Thermal Wall BC", "Boundary Formulation", "External Rad Temp", "Far-field radiation sink temperature", 300.0, 1.0, 6000.0, "K", "supported", _vis(param_in={"thermal_bc_mode": ["Radiation", "Mixed"]})),
        "r_contact_m2kw": _pf("Thermal Wall BC", "Boundary Formulation", "Contact Resistance", "Interfacial thermal contact resistance", 1.2e-4, 0.0, 10.0, "m^2*K/W", "supported", _vis(param_in={"thermal_bc_mode": ["Coupled (CHT)", "System Coupling"]})),
        "shell_conduction_enabled": _pb("Shell Conduction", "Thin Wall Shell Layers", "Enable Shell Conduction", "Resolve planar/through-thickness conduction inside thin walls", False),
        "shell_thickness_m": _pf("Shell Conduction", "Thin Wall Shell Layers", "Shell Thickness", "Physical thickness of thin shell layer", 0.002, 1e-6, 1.0, "m", "supported", sh_v),
        "shell_layers": _pi("Shell Conduction", "Thin Wall Shell Layers", "Shell Layers", "Virtual through-thickness shell layers", 1, 1.0, 20.0, "-", "supported", sh_v),
        "shell_k_wm_k": _pf("Shell Conduction", "Thin Wall Shell Layers", "Shell Conductivity k", "Isotropic shell thermal conductivity", 16.3, 1e-4, 5000.0, "W/(m*K)", "supported", sh_v),
        "internal_heat_gen_w_m3": _pf("Shell Conduction", "Thin Wall Shell Layers", "Heat Generation Rate", "Volumetric internal heat source", 0.0, -1e12, 1e12, "W/m^3"),
        "solidification_enabled": _pb("Solidification", "Solidification & Melting", "Enable Solidification/Melting", "Activate enthalpy-porosity phase-change tracking", False),
        "segregation_rule": _ps("Solidification", "Solidification & Melting", "Micro-Segregation Rule", "Solute redistribution rule between liquidus/solidus", ["Lever Rule", "Scheil Rule"], "Lever Rule", "supported", sm_v),
        "back_diffusion": _pb("Solidification", "Solidification & Melting", "Back-Diffusion", "Solid-state solute back-diffusion correction", False, "planned", sm_v),
        "mushy_zone_const": _pf("Solidification", "Solidification & Melting", "Mushy Zone Constant", "Darcy damping constant A_mush (Cu)", 100000.0, 1.0, 1e9, "kg/(m^3*s)", "supported", sm_v),
        "include_pull_velocities": _pb("Solidification", "Solidification & Melting", "Include Pull Velocities", "Account for casting pull velocity", False, "planned", sm_v),
        "eos_model": _ps("Thermophysics & Sources", "Thermophysical Laws & Reference", "Equation of State", "Density-pressure-temperature state relation", ["Perfect Gas", "Incompressible Ideal Gas", "Boussinesq", "Peng-Robinson"], "Perfect Gas"),
        "cp_model": _ps("Thermophysics & Sources", "Thermophysical Laws & Reference", "Specific Heat Cp Model", "Specific heat temperature-dependence law", ["Constant", "JANAF Polynomial", "Piecewise-Linear"], "Constant"),
        "k_model": _ps("Thermophysics & Sources", "Thermophysical Laws & Reference", "Conductivity k Model", "Thermal conductivity transport law", ["Constant", "Sutherland", "Kinetic Theory"], "Constant"),
        "t_ref_k": _pf("Thermophysics & Sources", "Thermophysical Laws & Reference", "Reference Temperature", "Reference state temperature T_ref", 298.15, 1.0, 6000.0, "K"),
        "p_operating_pa": _pf("Thermophysics & Sources", "Thermophysical Laws & Reference", "Operating Pressure", "Reference thermodynamic pressure", 101325.0, 0.0, 1e9, "Pa"),
        "buoyancy_enabled": _pb("Thermophysics & Sources", "Source Terms & Buoyancy", "Enable Buoyancy", "Include gravitational buoyancy body force", False),
        "gravity_y_ms2": _pf("Thermophysics & Sources", "Source Terms & Buoyancy", "Gravity Y", "Vertical gravitational acceleration component", -9.81, -1000.0, 1000.0, "m/s^2", "supported", _vis(param_bool_true=["buoyancy_enabled"])),
        "viscous_dissipation": _pb("Thermophysics & Sources", "Source Terms & Buoyancy", "Viscous Dissipation", "Include viscous heating term in energy balance", False, "planned"),
        "pressure_work": _pb("Thermophysics & Sources", "Source Terms & Buoyancy", "Pressure Work (dp/dt)", "Include compressible pressure-work term", False, "planned"),
        "volumetric_heat_source_w_m3": _pf("Thermophysics & Sources", "Source Terms & Buoyancy", "Volumetric Heat Source", "Uniform volumetric energy source term", 0.0, -1e12, 1e12, "W/m^3"),
    }
    return _mk(
        "Energy", "Multi-Region CHT · Energy", "thermal",
        "Energy transport, CHT wall BCs, shell conduction, solidification, and thermophysics/sources.",
        ["sensibleEnthalpy", "sensibleInternalEnergy", "totalEnthalpy"],
        "sensibleEnthalpy", [], p, "supported",
    )


def _numerics_schema() -> Dict[str, Any]:
    p = {
        "grad_scheme": _ps("Discretization", "Spatial & Temporal Schemes", "Gradient Scheme", "Discrete cell-centered gradient reconstruction", ["Gauss linear", "leastSquares", "cellLimited Gauss linear 1"], "Gauss linear"),
        "div_u_scheme": _ps("Discretization", "Spatial & Temporal Schemes", "Momentum Convection", "Advection scheme for velocity transport", ["Second Order Upwind", "MUSCL", "QUICK", "First Order Upwind"], "Second Order Upwind"),
        "div_t_scheme": _ps("Discretization", "Spatial & Temporal Schemes", "Energy Convection", "Advection scheme for energy/temperature", ["Second Order Upwind", "limitedLinear 1", "First Order Upwind"], "Second Order Upwind"),
        "div_turb_scheme": _ps("Discretization", "Spatial & Temporal Schemes", "Turbulence Convection", "Advection scheme for turbulence scalars", ["First Order Upwind", "Second Order Upwind"], "First Order Upwind"),
        "pressure_interp": _ps("Discretization", "Spatial & Temporal Schemes", "Pressure Interpolation", "Face pressure reconstruction method", ["Second Order", "PRESTO!", "Body Force Weighted"], "Second Order"),
        "n_non_ortho_correctors": _pi("Discretization", "Spatial & Temporal Schemes", "Non-Ortho Correctors", "Explicit non-orthogonal diffusion correction loops", 2, 0.0, 10.0),
        "time_scheme": _ps("Discretization", "Spatial & Temporal Schemes", "Time Discretization", "Steady-state or implicit temporal integration", ["steadyState", "Euler (BDF1)", "backward (BDF2)", "Crank-Nicolson"], "steadyState"),
        "urf_p": _pf("Relaxation & Tolerances", "Under-Relaxation Factors", "Pressure URF", "Under-relaxation factor for pressure", 0.3, 0.01, 1.0, "-"),
        "urf_u": _pf("Relaxation & Tolerances", "Under-Relaxation Factors", "Momentum URF", "Under-relaxation factor for velocity", 0.7, 0.01, 1.0, "-"),
        "urf_t": _pf("Relaxation & Tolerances", "Under-Relaxation Factors", "Energy URF", "Under-relaxation factor for energy", 0.9, 0.01, 1.0, "-"),
        "urf_k": _pf("Relaxation & Tolerances", "Under-Relaxation Factors", "TKE (k) URF", "Under-relaxation factor for k", 0.7, 0.01, 1.0, "-"),
        "urf_omega": _pf("Relaxation & Tolerances", "Under-Relaxation Factors", "Omega / Eps URF", "Under-relaxation factor for omega/epsilon", 0.7, 0.01, 1.0, "-"),
        "urf_rho": _pf("Relaxation & Tolerances", "Under-Relaxation Factors", "Density URF", "Under-relaxation factor for density", 1.0, 0.01, 1.0, "-"),
        "tol_p": _pf("Relaxation & Tolerances", "Convergence Criteria", "Pressure Tolerance", "Linear solver residual target for pressure", 1e-6, 1e-15, 1.0, "-"),
        "tol_u": _pf("Relaxation & Tolerances", "Convergence Criteria", "Momentum Tolerance", "Linear solver residual target for velocity", 1e-6, 1e-15, 1.0, "-"),
        "tol_t": _pf("Relaxation & Tolerances", "Convergence Criteria", "Energy Tolerance", "Linear solver residual target for energy", 1e-7, 1e-15, 1.0, "-"),
        "max_inner_iters": _pi("Relaxation & Tolerances", "Convergence Criteria", "Max Inner Iterations", "Maximum linear/PIMPLE corrector iterations", 50, 1.0, 1000.0),
    }
    return _mk("Numerics", "Solver & Numerics", "solver", "Pressure-velocity coupling, discretization schemes, under-relaxation factors, and solver tolerances.", ["Coupled (JFNK/AMG)", "SIMPLE", "SIMPLEC", "PISO", "PIMPLE"], "Coupled (JFNK/AMG)", [], p)


def _operating_conditions_schema() -> Dict[str, Any]:
    p = {
        "p_operating_pa": _pf("Operating Point", "Operating Conditions", "Operating Pressure", "Reference gauge-to-absolute pressure", 101325.0, 0.0, 1e9, "Pa"),
        "t_operating_k": _pf("Operating Point", "Operating Conditions", "Operating Temperature", "Ambient reference temperature", 298.15, 1.0, 6000.0, "K"),
        "ref_pressure_point": _pl("Operating Point", "Operating Conditions", "Reference Pressure Point", "Reference coordinate [x, y, z] in m", ["0.0", "0.0", "0.0"]),
        "gravity_x_ms2": _pf("Operating Point", "Operating Conditions", "Gravity X", "X gravitational acceleration", 0.0, -1000.0, 1000.0, "m/s^2"),
        "gravity_y_ms2": _pf("Operating Point", "Operating Conditions", "Gravity Y", "Y gravitational acceleration", -9.81, -1000.0, 1000.0, "m/s^2"),
        "gravity_z_ms2": _pf("Operating Point", "Operating Conditions", "Gravity Z", "Z gravitational acceleration", 0.0, -1000.0, 1000.0, "m/s^2"),
        "ref_area_m2": _pf("Reference Values", "Reference Quantities", "Reference Area", "Characteristic projected area A_ref", 0.01, 1e-12, 1e6, "m^2"),
        "ref_length_m": _pf("Reference Values", "Reference Quantities", "Reference Length", "Characteristic length L_ref", 0.062, 1e-9, 1e4, "m"),
        "ref_velocity_ms": _pf("Reference Values", "Reference Quantities", "Reference Velocity", "Free-stream reference velocity U_inf", 45.0, 0.0, 1e5, "m/s"),
        "ref_density_kg_m3": _pf("Reference Values", "Reference Quantities", "Reference Density", "Reference density rho_inf", 1.225, 1e-9, 1e5, "kg/m^3"),
    }
    return _mk("OperatingConditions", "Operating & Reference", "domain", "Operating pressure/temperature, gravity vector, and aerodynamic reference quantities.", ["Standard Atmosphere (101325 Pa)", "Custom Operating", "Vacuum / High-Altitude"], "Standard Atmosphere (101325 Pa)", [], p)


def _moving_mesh_schema() -> Dict[str, Any]:
    p = {
        "mrf_rpm": _pf("Motion Setup", "Rotation & Axis", "Rotational Speed", "Zone angular speed in RPM", 3000.0, -500000.0, 500000.0, "rpm"),
        "axis_x": _pf("Motion Setup", "Rotation & Axis", "Rotation Axis X", "X rotation axis component", 0.0, -1.0, 1.0, "-"),
        "axis_y": _pf("Motion Setup", "Rotation & Axis", "Rotation Axis Y", "Y rotation axis component", 1.0, -1.0, 1.0, "-"),
        "axis_z": _pf("Motion Setup", "Rotation & Axis", "Rotation Axis Z", "Z rotation axis component", 0.0, -1.0, 1.0, "-"),
        "origin_x_m": _pf("Motion Setup", "Rotation & Axis", "Origin X", "Rotation axis origin X", 0.0, -1e6, 1e6, "m"),
        "origin_y_m": _pf("Motion Setup", "Rotation & Axis", "Origin Y", "Rotation axis origin Y", 0.0, -1e6, 1e6, "m"),
        "origin_z_m": _pf("Motion Setup", "Rotation & Axis", "Origin Z", "Rotation axis origin Z", 0.0, -1e6, 1e6, "m"),
        "body_mass_kg": _pf("Rigid Body / Options", "6-DOF & Remeshing", "Rigid Body Mass", "Inertial mass for 6-DOF coupling", 1.5, 1e-6, 1e9, "kg", "planned"),
        "remesh_enabled": _pb("Rigid Body / Options", "6-DOF & Remeshing", "Enable Dynamic Remeshing", "Allow topology remeshing during large motion", False, "planned"),
    }
    return _mk("MovingMesh", "MRF, Sliding & 6-DOF", "flow_turbulence", "Multiple reference frames (MRF), sliding AMI meshes, 6-DOF rigid-body motion, and overset.", ["MRF (Frozen Rotor)", "Sliding Mesh (AMI)", "6-DOF Rigid Body", "Overset (Chimera)"], "MRF (Frozen Rotor)", [], p)


def _ext_schemas() -> List[Dict[str, Any]]:
    vo = _vis(variant_not_in=["Off"])
    return [
        _mk("Radiation", "Thermal Radiation", "radiation", "Surface-to-surface and participating-medium radiative heat transfer models.", ["Off", "Rosseland", "P1", "Discrete Transfer (DTRM)", "Surface to Surface (S2S)", "Discrete Ordinates (fvDOM)", "Monte Carlo (MC)"], "Discrete Ordinates (fvDOM)", ["Energy"], {
            "emissivity": _pf("Model & Options", "Radiation Model", "Surface Emissivity", "Default wall emissivity", 0.85, 0.0, 1.0, "-", "supported", vo),
            "absorption_coeff": _pf("Model & Options", "Radiation Model", "Absorption Coeff", "Absorption coefficient a", 0.5, 0.0, 1e5, "1/m", "supported", vo),
            "scattering_coeff": _pf("Model & Options", "Radiation Model", "Scattering Coeff", "Scattering coefficient sigma_s", 0.0, 0.0, 1e5, "1/m", "supported", vo),
            "spectral_bands": _pi("Model & Options", "Radiation Model", "Spectral Bands", "Non-gray wavelength bands", 1, 1.0, 64.0, "-", "planned", vo),
            "solar_load_mode": _ps("Model & Options", "Radiation Model", "Solar Load Model", "External solar radiation loading", ["Off", "Solar Ray Tracing", "Solar Irradiation"], "Off", "planned", vo),
            "rad_urf": _pf("Model & Options", "Radiation Model", "Radiation URF", "Under-relaxation for radiative intensity", 0.8, 0.05, 1.0, "-", "supported", vo),
            "wsggm_enabled": _pb("Model & Options", "Radiation Model", "Enable WSGGM", "Smith (1982) weighted-sum-of-gray-gases model", False, "supported", vo),
            "n_theta": _pi("Model & Options", "Angular Discretization", "n_theta Quadrature", "Legacy polar ordinate count", 4, 1.0, 32.0, "-", "supported", vo),
            "n_phi": _pi("Model & Options", "Angular Discretization", "n_phi Quadrature", "Legacy azimuthal ordinate count", 4, 1.0, 32.0, "-", "supported", vo),
            "theta_divisions": _pi("Model & Options", "Angular Discretization", "Theta Divisions", "Polar divisions", 4, 1.0, 32.0, "-", "supported", vo),
            "phi_divisions": _pi("Model & Options", "Angular Discretization", "Phi Divisions", "Azimuthal divisions", 4, 1.0, 32.0, "-", "supported", vo),
            "theta_pixels": _pi("Model & Options", "Angular Discretization", "Theta Pixels", "Polar pixelation", 3, 1.0, 16.0, "-", "supported", vo),
            "phi_pixels": _pi("Model & Options", "Angular Discretization", "Phi Pixels", "Azimuthal pixelation", 3, 1.0, 16.0, "-", "supported", vo),
        }),
        _mk("Multiphase", "Multiphase Flow", "multiphase", "VOF, Mixture, Wet Steam, Eulerian multiphase, cavitation, and interphase forces.", ["Volume of Fluid (VOF)", "Mixture", "Wet Steam", "Eulerian", "VoF_InterfaceTracking", "Eulerian_Eulerian"], "Volume of Fluid (VOF)", [], {
            "primary_phase": _pt("Model & Options", "Phase Setup", "Primäre Phase", "Primary phase name", "water"),
            "secondary_phase": _pt("Model & Options", "Phase Setup", "Sekundäre Phase", "Secondary phase name", "air"),
            "n_eulerian_phases": _pi("Model & Options", "Phase Setup", "Eulerian Phases", "Number of interacting phases", 2, 2.0, 16.0, "-", "planned"),
            "coupled_level_set_vof": _pb("Model & Options", "Phase Setup", "Coupled Level-Set + VOF", "Enhance curvature with level set", False, "planned"),
            "vof_formulation": _ps("Model & Options", "Phase Setup", "VOF Formulation", "Time discretization", ["Explicit", "Implicit"], "Explicit"),
            "interface_modeling": _ps("Model & Options", "Phase Setup", "Interface Modeling", "Interface reconstruction mode", ["Sharp", "Sharp/Dispersed", "Dispersed"], "Sharp"),
            "interfacial_anti_diffusion": _pb("Model & Options", "Phase Setup", "Interfacial Anti-Diffusion", "Compressive anti-diffusion", False),
            "open_channel_flow": _pb("Model & Options", "Phase Setup", "Open Channel Flow", "Gravity free-surface wave options", False, "planned"),
            "implicit_body_force": _pb("Model & Options", "Phase Setup", "Implicit Body Force", "Stabilize buoyancy pressure balance", False, "supported"),
            "vol_frac_cutoff": _pf("Model & Options", "Numerics & Interface", "Volume Fraction Cutoff", "Alpha clamping threshold", 1e-6, 1e-12, 0.1, "-"),
            "vof_courant_max": _pf("Model & Options", "Numerics & Interface", "Max VOF Courant #", "Sub-cycling Courant limit", 0.25, 0.01, 2.0, "-"),
            "surface_tension_n_m": _pf("Model & Options", "Numerics & Interface", "Surface Tension", "Interfacial surface tension sigma", 0.0728, 0.0, 10.0, "N/m"),
            "cavitation_model": _ps("Cavitation & Forces", "Cavitation & Interphase", "Cavitation Model", "Mass-transfer cavitation closure", ["Off", "Schnerr-Sauer", "Zwart-Gerber-Belamri", "Kunz", "Lee"], "Off"),
            "vapor_pressure_pa": _pf("Cavitation & Forces", "Cavitation & Interphase", "Vapor Pressure", "Saturation vapor pressure", 2340.0, 0.0, 1e7, "Pa", "supported", _vis(param_in={"cavitation_model": ["Schnerr-Sauer", "Zwart-Gerber-Belamri", "Kunz", "Lee"]})),
            "drag_model": _ps("Cavitation & Forces", "Cavitation & Interphase", "Interphase Drag", "Dispersed-phase drag law", ["Schiller-Naumann", "Ishii-Zuber", "Gidaspow"], "Schiller-Naumann", "planned"),
            "lift_model": _ps("Cavitation & Forces", "Cavitation & Interphase", "Interphase Lift", "Interphase lift force", ["None", "Tomiyama", "Saffman-Mei"], "None", "planned"),
        }),
        _mk("Species", "Species & Combustion", "reactions", "Multi-species transport, chemical kinetics, stiff ODE integration, and combustion closures.", ["Species Transport", "Non-Premixed Combustion", "Premixed Combustion", "Partially Premixed Combustion", "Composition PDF Transport", "Finite-Rate / Eddy-Dissipation", "Surface Heterogeneous Kinetics / Generic Catalysis", "Inert Species Transport"], "Species Transport", ["Energy"], {
            "species": _pl("Model & Options", "Kinetics & Transport", "Speziesliste", "Transportierte chemische Spezies", ["O2", "N2"]),
            "reactions_file": _pt("Model & Options", "Kinetics & Transport", "Reaktionsmechanismus", "Pfad zur Reaktionsdatei", "constant/reactions"),
            "reaction_model": _ps("Model & Options", "Kinetics & Transport", "Reaktionskinetik", "Reaction kinetics model", ["laminarArrhenius", "eddyDissipationConcept", "partiallyStirredReactor", "surfaceHeterogeneousKinetics"], "laminarArrhenius"),
            "reaction_kinetics": _ps("Model & Options", "Kinetics & Transport", "Reaction Kinetics", "Chemistry-turbulence closure", ["laminarArrhenius", "eddyDissipationConcept", "partiallyStirredReactor", "surfaceHeterogeneousKinetics"], "laminarArrhenius"),
            "activation_ea_kj": _pf("Model & Options", "Kinetics & Transport", "Activation Energy Ea", "Arrhenius activation energy", 84.0, 0.0, 2000.0, "kJ/mol"),
            "pre_exp_a": _pf("Model & Options", "Kinetics & Transport", "Pre-Exponential Factor A", "Arrhenius frequency factor", 1.2e5, 0.0, 1e20, "1/s"),
            "schmidt_number": _pf("Model & Options", "Kinetics & Transport", "Turbulent Schmidt #", "Momentum-to-mass diffusivity ratio", 0.7, 0.01, 100.0, "-"),
            "inlet_diffusion": _pb("Model & Options", "Kinetics & Transport", "Inlet Diffusion", "Diffusive species flux at inlets", True),
            "thermal_diffusion_soret": _pb("Model & Options", "Kinetics & Transport", "Thermal Diffusion (Soret)", "Couple species flux to grad T", False),
            "ode_integrator": _ps("Model & Options", "ODE & Turbulence-Chemistry", "ODE Integrator", "Stiff chemistry ODE integrator", ["ROS3P", "MPRK22", "Seulex", "EulerImplicit"], "ROS3P"),
            "tci_mode": _ps("Model & Options", "ODE & Turbulence-Chemistry", "TCI Closure", "Turbulence-chemistry interaction", ["Laminar", "EDC", "PaSR"], "Laminar"),
            "lewis_number": _pf("Model & Options", "ODE & Turbulence-Chemistry", "Lewis Number", "Thermal-to-mass diffusivity ratio", 1.0, 0.05, 20.0, "-"),
        }),
        _mk("DPM", "Discrete Phase (DPM)", "multiphase", "Lagrangian parcel tracking, forces, erosion, and spray physics.", ["coupledLagrangian", "oneWayLagrangian"], "coupledLagrangian", [], {
            "interaction_continuous_phase": _pb("Tracking", "Tracking Controls", "Interact w/ Continuous Phase", "Two-way coupling", True),
            "unsteady_particle_tracking": _pb("Tracking", "Tracking Controls", "Unsteady Particle Tracking", "Transient parcel advancement", False),
            "high_res_tracking": _pb("Tracking", "Tracking Controls", "High-Resolution Tracking", "High-accuracy face traversal", True),
            "max_steps": _pi("Tracking", "Tracking Controls", "Max Tracking Steps", "Max steps per parcel", 50000, 10.0, 1e7),
            "step_length_factor": _pi("Tracking", "Tracking Controls", "Step Length Factor", "Steps per cell crossing", 5, 1.0, 1000.0),
            "specify_length_scale": _pb("Tracking", "Tracking Controls", "Specify Length Scale", "Override automatic step sizing", False),
            "thermophoretic_force": _pb("Physical Models", "Forces & Phase Change", "Thermophoretic Force", "Drive fine particles down grad T", False, "planned"),
            "saffman_lift": _pb("Physical Models", "Forces & Phase Change", "Saffman Lift Force", "Shear-induced lift force", False, "planned"),
            "virtual_mass": _pb("Physical Models", "Forces & Phase Change", "Virtual Mass Force", "Added displaced fluid mass", False, "planned"),
            "pressure_gradient_force": _pb("Physical Models", "Forces & Phase Change", "Pressure Gradient Force", "Background grad p force", False, "planned"),
            "erosion_accretion": _pb("Physical Models", "Forces & Phase Change", "Erosion / Accretion", "Wall material removal/deposition", False, "planned"),
            "pressure_dep_boiling": _pb("Physical Models", "Forces & Phase Change", "Pressure-Dep. Boiling", "Pressure-dependent boiling point", False, "planned"),
            "temp_dep_latent_heat": _pb("Physical Models", "Forces & Phase Change", "Temp-Dep. Latent Heat", "T-dependent latent heat", False, "planned"),
            "dem_collision": _pb("Physical Models", "Forces & Phase Change", "DEM Collision", "Soft-sphere DEM collisions", False, "supported"),
            "stochastic_collision": _pb("Physical Models", "Forces & Phase Change", "Stochastic Collision", "Statistical droplet collision", False, "planned"),
            "breakup": _pb("Physical Models", "Forces & Phase Change", "Droplet Breakup", "Secondary droplet breakup", False, "planned"),
        }),
        _mk("Battery", "Battery (MSMD / CHT)", "thermal", "Multi-Scale Multi-Domain electrochemical-thermal battery modeling, 2RC ECM, and thermal runaway.", ["MSMD", "CHT Coupling", "FMU-CHT Coupling", "Circuit Network"], "MSMD", ["Energy"], {
            "echem_model": _ps("Model Options", "MSMD Coupling", "E-Chem Submodel", "Electrochemical submodel", ["NTGK/DCIR", "Equivalent Circuit Model", "Newman P2D", "User-defined"], "NTGK/DCIR"),
            "reduced_order_method": _pb("Model Options", "MSMD Coupling", "Reduced Order Method", "Koopman-ROM pack acceleration", False),
            "joule_heat_passive_zones": _pb("Model Options", "MSMD Coupling", "Joule Heat in Passive Zones", "Ohmic heating in tabs/busbars", True),
            "echem_heat_source": _pb("Model Options", "MSMD Coupling", "E-Chem Heat Source", "Reversible and polarization heat", True),
            "current_urf": _pf("Model Options", "MSMD Coupling", "Current URF", "Current potential URF", 0.8, 0.05, 1.0, "-"),
            "voltage_urf": _pf("Model Options", "MSMD Coupling", "Voltage URF", "Terminal voltage URF", 1.0, 0.05, 1.0, "-"),
            "cluster_cells": _pb("Model Options", "MSMD Coupling", "Cluster Cells", "Group identical cells", True, "planned"),
            "nominal_capacity_ah": _pf("Electrical", "Operating Point & Limits", "Nominal Capacity", "Rated capacity", 14.6, 0.001, 10000.0, "Ah"),
            "solution_option": _ps("Electrical", "Operating Point & Limits", "Solution Option", "Load mode", ["Specified C-Rate", "Specified System Current", "Specified System Voltage", "Specified System Power", "Specified Resistance", "Profile Table", "Boundary Conditions"], "Specified C-Rate"),
            "c_rate": _pf("Electrical", "Operating Point & Limits", "C-Rate", "Charge/discharge C-rate", 1.0, 0.0, 100.0, "C", "supported", _vis(param_in={"solution_option": ["Specified C-Rate"]})),
            "system_current_a": _pf("Electrical", "Operating Point & Limits", "System Current", "Prescribed current", 1.0, -10000.0, 10000.0, "A", "supported", _vis(param_in={"solution_option": ["Specified System Current"]})),
            "system_voltage_v": _pf("Electrical", "Operating Point & Limits", "System Voltage", "Prescribed voltage", 4.0, 0.0, 2000.0, "V", "supported", _vis(param_in={"solution_option": ["Specified System Voltage"]})),
            "system_power_w": _pf("Electrical", "Operating Point & Limits", "System Power", "Prescribed power", 60.0, -1e6, 1e6, "W", "supported", _vis(param_in={"solution_option": ["Specified System Power"]})),
            "ext_resistance_ohm": _pf("Electrical", "Operating Point & Limits", "External Resistance", "External load resistance", 1.0, 0.0, 1e6, "Ohm", "supported", _vis(param_in={"solution_option": ["Specified Resistance"]})),
            "min_stop_voltage_v": _pf("Electrical", "Operating Point & Limits", "Min Stop Voltage", "Lower cutoff voltage", 3.0, 0.0, 2000.0, "V"),
            "max_stop_voltage_v": _pf("Electrical", "Operating Point & Limits", "Max Stop Voltage", "Upper cutoff voltage", 4.3, 0.0, 2000.0, "V"),
            "stop_criterion": _ps("Electrical", "Operating Point & Limits", "Stop Criterion", "Cycle stop criterion", ["Voltage", "SOC"], "Voltage"),
            "ecm_r0_ohm": _pf("ECM & Thermal Runaway", "2RC Equivalent Circuit", "Series Resistance R0", "Ohmic resistance", 0.015, 1e-6, 100.0, "Ohm"),
            "ecm_r1_ohm": _pf("ECM & Thermal Runaway", "2RC Equivalent Circuit", "R1", "Fast polarization resistance", 0.010, 1e-6, 100.0, "Ohm"),
            "ecm_c1_f": _pf("ECM & Thermal Runaway", "2RC Equivalent Circuit", "C1", "Fast capacitance", 1500.0, 1e-3, 1e7, "F"),
            "ecm_r2_ohm": _pf("ECM & Thermal Runaway", "2RC Equivalent Circuit", "R2", "Slow polarization resistance", 0.008, 1e-6, 100.0, "Ohm"),
            "ecm_c2_f": _pf("ECM & Thermal Runaway", "2RC Equivalent Circuit", "C2", "Slow capacitance", 3000.0, 1e-3, 1e7, "F"),
            "runaway_enabled": _pb("ECM & Thermal Runaway", "Thermal Runaway", "Enable Thermal Runaway", "Hatchard-Spotnitz Arrhenius abuse", False),
            "runaway_ea_j_mol": _pf("ECM & Thermal Runaway", "Thermal Runaway", "Activation Energy Ea", "Runaway Ea", 1.35e5, 1e3, 1e7, "J/mol", "supported", _vis(param_bool_true=["runaway_enabled"])),
            "runaway_h_rxn_j_kg": _pf("ECM & Thermal Runaway", "Thermal Runaway", "Heat of Reaction H_rxn", "Exothermic heat", 1.5e6, 1e3, 1e9, "J/kg", "supported", _vis(param_bool_true=["runaway_enabled"])),
        }),
        _mk("Acoustics", "Acoustics", "acoustics", "Aeroacoustic broadband noise, Helmholtz-PML, and FWH analogies.", ["Broadband Noise Sources", "Ffowcs Williams-Hawkings (FWH)", "Curle Analogy"], "Broadband Noise Sources", [], {
            "far_field_density": _pf("Model & Options", "Acoustic Parameters", "Far-Field Density", "Ambient fluid density", 1.225, 0.001, 2000.0, "kg/m^3"),
            "sound_speed_ms": _pf("Model & Options", "Acoustic Parameters", "Speed of Sound", "Ambient speed of sound c0", 340.0, 10.0, 10000.0, "m/s"),
            "ref_acoustic_power_w": _pf("Model & Options", "Acoustic Parameters", "Ref Acoustic Power", "Reference power for dB SPL", 1e-12, 1e-20, 1.0, "W"),
            "n_realizations": _pi("Model & Options", "Acoustic Parameters", "Realizations", "Stochastic realizations", 200, 1.0, 10000.0),
            "n_fourier_modes": _pi("Model & Options", "Acoustic Parameters", "Fourier Modes", "Fourier modes per realization", 50, 1.0, 5000.0),
        }),
        _mk("EWF", "Eulerian Wall Film (EWF)", "multiphase", "2D kinematic thin-film transport on wall boundaries.", ["kinematicThinFilm", "Off"], "kinematicThinFilm", [], {
            "ewf_enabled": _pb("Model & Options", "Film Properties", "Enable Wall Film", "Activate thin liquid film", True, "supported", vo),
            "film_density": _pf("Model & Options", "Film Properties", "Film Density", "Wall-film density", 1000.0, 1.0, 20000.0, "kg/m^3", "supported", vo),
            "film_viscosity": _pf("Model & Options", "Film Properties", "Film Viscosity", "Wall-film dynamic viscosity", 0.001, 1e-7, 1000.0, "Pa*s", "supported", vo),
        }),
        _mk("Porous", "Porous Media & HEX", "flow_turbulence", "Darcy-Forchheimer resistance and simplified HEX models.", ["darcyForchheimer", "dualCellHEX", "macroHEX"], "darcyForchheimer", [], {
            "porosity": _pf("Model & Options", "Resistance & HEX", "Porosity", "Open fluid volume fraction", 0.45, 0.001, 1.0, "-"),
            "darcy_d": _pf("Model & Options", "Resistance & HEX", "Viscous Resistance D", "Inverse permeability 1/alpha", 1e7, 0.0, 1e15, "1/m^2"),
            "forchheimer_f": _pf("Model & Options", "Resistance & HEX", "Inertial Resistance F", "Quadratic loss coefficient C2", 100.0, 0.0, 1e8, "1/m"),
            "dual_cell_mode": _pb("Model & Options", "Resistance & HEX", "Dual-Cell HEX", "Dual-cell cross-flow HEX", False),
            "macro_hex_mode": _pb("Model & Options", "Resistance & HEX", "Macro HEX", "Lumped NTU/effectiveness HEX", False, "planned"),
        }),
        _mk("Structural", "Structural Mechanics", "solver", "Fluid-structure and thermo-mechanical stress analysis.", ["Linear Elasticity", "Nonlinear Elasticity", "Off"], "Linear Elasticity", [], {
            "thermal_effects": _pb("Model & Options", "Elasticity & Thermal Stress", "Thermal Expansion", "Coupled thermal strain", True, "supported", vo),
            "youngs_modulus_gpa": _pf("Model & Options", "Elasticity & Thermal Stress", "Young's Modulus", "Elastic modulus E", 200.0, 0.001, 2000.0, "GPa", "supported", vo),
            "poisson_ratio": _pf("Model & Options", "Elasticity & Thermal Stress", "Poisson's Ratio", "Poisson ratio nu", 0.3, -0.99, 0.499, "-", "supported", vo),
            "rayleigh_alpha": _pf("Model & Options", "Elasticity & Thermal Stress", "Rayleigh Damping alpha", "Mass-proportional damping", 0.01, 0.0, 100.0, "1/s", "supported", vo),
            "rayleigh_beta": _pf("Model & Options", "Elasticity & Thermal Stress", "Rayleigh Damping beta", "Stiffness-proportional damping", 0.002, 0.0, 10.0, "s", "supported", vo),
            "fsi_coupling": _ps("Model & Options", "Elasticity & Thermal Stress", "FSI Coupling Accelerator", "Partitioned FSI accelerator", ["Aitken-Delta2", "IQN-ILS", "Fixed-URF"], "Aitken-Delta2", "supported", vo),
        }),
        _mk("Potential", "Potential / Electrochemistry", "mhd", "Electrical potential, Joule heating, and electrochemistry (PEMWE/PEMFC).", ["Potential Equation", "Li-Ion Battery", "Electrolysis H2"], "Potential Equation", [], {
            "include_joule_heating": _pb("Model & Options", "Electrical Potential", "Include Joule Heating", "Add Ohmic heating to energy", False),
            "elec_conductivity_s_m": _pf("Model & Options", "Electrical Potential", "Elec. Conductivity", "Electrical conductivity sigma", 3.5e7, 1e-12, 1e10, "S/m"),
            "electrochem_mode": _ps("Model & Options", "Electrical Potential", "Electrochem Submodel", "Electrochemical reaction submodel", ["None", "Lithium-ion Battery Model", "Electrolysis and H2 Pump Model"], "None"),
        }),
        _mk("VBM", "Virtual Blade Model (VBM)", "flow_turbulence", "Time-averaged actuator-disk rotor momentum model.", ["Embedded Disk", "Floating Disk"], "Embedded Disk", [], {
            "vbm_enabled": _pb("Model & Options", "Rotor Disk Setup", "Enable VBM", "Apply blade-element momentum sources", True),
            "num_rotor_zones": _pi("Model & Options", "Rotor Disk Setup", "Rotor Zones", "Number of virtual rotor disks", 1, 1.0, 32.0),
            "rotor_rpm": _pf("Model & Options", "Rotor Disk Setup", "Rotor Speed", "Primary virtual blade disk RPM", 3000.0, 0.0, 200000.0, "rpm"),
        }),
        _mk("Fiber", "Fiber Model", "multiphase", "1D melt-spun and dry-spun polymer filament coupling.", ["Melt Spun Fibers", "Dry Spun Fibers", "Off"], "Melt Spun Fibers", [], {
            "drag_model": _pt("Model & Options", "Drag, Heat & Rheology", "Drag Model", "Air-drag correlation identifier", "const-drag", "planned", vo),
            "drag_coeff": _pf("Model & Options", "Drag, Heat & Rheology", "Drag Coefficient", "Dimensionless filament drag", 0.0, 0.0, 100.0, "-", "planned", vo),
            "htc_w_m2k": _pf("Model & Options", "Drag, Heat & Rheology", "Heat Transfer Coeff", "HTC along fiber", 200.0, 0.0, 1e6, "W/(m^2*K)", "planned", vo),
            "mtc_ms": _pf("Model & Options", "Drag, Heat & Rheology", "Mass Transfer Coeff", "Evaporation MTC", 0.05, 0.0, 100.0, "m/s", "planned", vo),
            "rheology_model": _ps("Model & Options", "Drag, Heat & Rheology", "Rheology Model", "Polymer viscosity law", ["newtonian", "power-law"], "newtonian", "planned", vo),
            "zero_shear_visc": _pf("Model & Options", "Drag, Heat & Rheology", "Zero-Shear Viscosity", "Limiting melt viscosity", 0.0, 0.0, 1e6, "Pa*s", "planned", vo),
            "flow_index_n": _pf("Model & Options", "Drag, Heat & Rheology", "Flow Index n", "Power-law exponent", 1.0, 0.05, 5.0, "-", "planned", vo),
        }, "planned"),
        _mk("Ablation", "Ablation & TPS", "high_enthalpy", "Surface recession, charring pyrolysis, and TPS ablation.", ["surfaceRecessionKinetic", "charringPyrolysis1D"], "surfaceRecessionKinetic", ["Energy"], {
            "a_pre": _pf("Model & Options", "Ablation Kinetics", "Pre-Exponential A", "Arrhenius pre-exponential factor", 1.2e5, 0.0, 1e20, "1/s"),
            "ea_j_mol": _pf("Model & Options", "Ablation Kinetics", "Activation Energy Ea", "Activation energy", 1.8e5, 0.0, 1e7, "J/mol"),
            "molar_mass_char": _pf("Model & Options", "Ablation Kinetics", "Char Molar Mass", "Char species molar mass", 0.012, 1e-4, 1.0, "kg/mol"),
        }),
        _mk("MHD", "Magnetohydrodynamics (MHD)", "mhd", "Coupled Lorentz force (J x B), induced currents, and plasma/MHD.", ["lorentzForceCoupled", "lowRmAPhi"], "lorentzForceCoupled", [], {
            "magnetic_permeability": _pf("Model & Options", "MHD Properties", "Magnetic Permeability", "Permeability mu", 1.2566e-6, 1e-12, 1.0, "H/m"),
            "electrical_conductivity": _pf("Model & Options", "MHD Properties", "Electrical Conductivity", "Conductivity sigma", 3.5e7, 1e-12, 1e10, "S/m"),
            "apply_lorentz_force": _pb("Model & Options", "MHD Properties", "Apply Lorentz Force", "Couple J x B body force", True),
        }),
        _mk("SurfaceMonitors", "Surface & Convergence Monitors", "solver", "Live Cl/Cd/Cm reports, mass balance, probes, and auto-stop criteria.", ["Force & Moment Reports", "Mass & Flux Balance", "Point Probes"], "Force & Moment Reports", [], {
            "monitor_patches": _pl("Reports", "Forces & Integrals", "Monitor Patches", "Patches for force/moment integration", ["wall"]),
            "report_cl_cd_cm": _pb("Reports", "Forces & Integrals", "Report Cl / Cd / Cm", "Compute aerodynamic coefficients", True),
            "report_mass_balance": _pb("Reports", "Forces & Integrals", "Mass Flow Balance", "Check inlet/outlet net mass flux", True),
            "stop_residual_target": _pf("Convergence Stop", "Auto-Stop", "Stop Residual Target", "Terminate when residuals drop below target", 1e-5, 1e-15, 1.0, "-"),
            "stop_stall_patience": _pi("Convergence Stop", "Auto-Stop", "Stall Patience", "Iterations before plateau stop", 200, 10.0, 100000.0),
        }),
        _mk("Expressions", "Expressions & Profiles", "setup", "7D SI-validated boundary profiles and fvOptions source expressions.", ["Boundary Profile", "fvOptions Source", "CSV Table"], "Boundary Profile", [], {
            "expression_text": _pt("Definition", "Expression", "SI Expression", "Validated expression (e.g. 10.0 * (1 - (y/0.05)^2))", "0.0"),
            "target_unit_si": _pt("Definition", "Expression", "Target SI Unit", "Expected unit (e.g. m/s, K, Pa, W/m^3)", "m/s"),
            "profile_csv_path": _pt("Definition", "CSV Profile", "CSV Profile Path", "Optional path to CSV profile table", ""),
        }),
        _mk("Solidification", "Solidification & Melting", "thermal", "Enthalpy-porosity solidification, mushy zone damping, and micro-segregation.", ["Lever Rule", "Scheil Rule"], "Lever Rule", ["Energy"], {
            "segregation_rule": _ps("Model & Options", "Solidification", "Segregation Rule", "Solute redistribution rule", ["Lever Rule", "Scheil Rule"], "Lever Rule"),
            "back_diffusion": _pb("Model & Options", "Solidification", "Back-Diffusion", "Solid-state back diffusion", False, "planned"),
            "mushy_zone_const": _pf("Model & Options", "Solidification", "Mushy Zone Constant", "Darcy damping Cu", 100000.0, 1.0, 1e9, "kg/(m^3*s)"),
            "t_solidus_k": _pf("Model & Options", "Solidification", "Solidus Temp", "Solidus temperature", 820.0, 1.0, 6000.0, "K"),
            "t_liquidus_k": _pf("Model & Options", "Solidification", "Liquidus Temp", "Liquidus temperature", 900.0, 1.0, 6000.0, "K"),
            "latent_heat_j_kg": _pf("Model & Options", "Solidification", "Latent Heat", "Latent heat of fusion", 390000.0, 0.0, 1e8, "J/kg"),
            "include_pull_velocities": _pb("Model & Options", "Solidification", "Include Pull Velocities", "Casting pull velocity", False, "planned"),
        }),
        _mk("Icing", "In-Flight Icing (faMesh)", "multiphase", "4-regime Messinger/Myers runback icing on surface faMesh (Phase 5D).", ["Messinger-Myers", "Rime Ice", "Glaze Ice"], "Messinger-Myers", ["Energy"], {
            "lwc_kg_m3": _pf("Model & Options", "Cloud Conditions", "Liquid Water Content", "Cloud LWC", 0.001, 0.0, 0.1, "kg/m^3"),
            "mvd_m": _pf("Model & Options", "Cloud Conditions", "Droplet MVD", "Median volume diameter", 2.0e-5, 1e-7, 1e-2, "m"),
            "exposure_time_s": _pf("Model & Options", "Cloud Conditions", "Exposure Time", "Icing exposure duration", 60.0, 0.1, 1e5, "s"),
        }),
        _mk("PopulationBalance", "Population Balance (QMOM)", "multiphase", "Adaptive Wheeler QMOM / Lognormal-EQMOM moment transport (Phase 5C).", ["Wheeler QMOM", "Lognormal EQMOM"], "Wheeler QMOM", ["Multiphase"], {
            "n_quad_nodes": _pi("Model & Options", "Moments", "Quadrature Nodes", "Number of QMOM nodes", 4, 2.0, 8.0),
            "enable_coalescence": _pb("Model & Options", "Kernels", "Coalescence", "Enable coalescence kernel", True),
            "enable_breakage": _pb("Model & Options", "Kernels", "Breakage", "Enable breakage kernel", False),
        }),
    ]


_SCHEMA_BY_ID: Dict[str, Dict[str, Any]] = {
    s["module_id"]: s
    for s in [_viscous_schema(), _energy_schema(), _numerics_schema(), _operating_conditions_schema(), _moving_mesh_schema(), *_ext_schemas()]
}


def get_module_ui_schema(module_id: str) -> Dict[str, Any]:
    """Return a deep copy of the Ansys-grade UI schema for ``module_id``."""
    if module_id not in _SCHEMA_BY_ID:
        raise KeyError(f"Unknown UI schema module_id '{module_id}'")
    return deepcopy(_SCHEMA_BY_ID[module_id])


def get_feature_support_matrix() -> Dict[str, str]:
    """Confirm Paket 3.B.F / 3.C support status for CaseGenerator & native solver."""
    return {
        "kOmegaSSTCoeffs": "supported",
        "kEpsilonCoeffs": "supported",
        "SpalartAllmarasCoeffs": "supported",
        "externalWallHeatFluxTemperature": "supported",
        "shellConduction": "supported",
        "solidificationMeltingSource": "supported",
        "solidification_segregation_back_diffusion": "planned",
        "Radiation_fvDOM_P1_S2S": "supported",
        "Radiation_SolarLoad": "planned",
        "Multiphase_VOF_Cavitation": "supported",
        "Multiphase_WetSteam_Eulerian": "planned",
        "DPM_DEM_Basic": "supported",
        "DPM_10_ForceFlags": "planned",
        "Battery_ECM_2RC_Runaway": "supported",
        "Battery_P2D_NTGK_Cluster": "planned",
        "Potential_Electrochemistry": "supported",
        "VBM_ActuationDisk": "supported",
        "Fiber": "planned",
        "Icing_faMesh_Phase5D": "supported",
        "PopulationBalance_QMOM_Phase5C": "supported",
        "Numerics_Schemes_URF": "supported",
        "OperatingConditions_Gravity_Ref": "supported",
        "MovingMesh_MRF": "supported",
        "MovingMesh_6DOF_Overset": "planned",
        "SurfaceMonitors_FunctionObjects": "supported",
        "Expressions_7D_SI": "supported",
        "spatial_rule_dsl": "supported",
        "materials_upsert": "supported",
    }
