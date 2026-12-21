"""
registry.py
===========
Zentrales Registry-System für alle physikalischen Module des CFD-Solvers.
Registriert Standardmodule und erlaubt dynamisches Aktivieren/Deaktivieren.
"""

from __future__ import annotations
from typing import Any, Dict, List, Optional, Union
from .base_module import BasePhysicsModule
from .monolithic_fsi import MonolithicFSIModule
from .plugin_registry import get_module_spec_registry
from .pro_modules import build_pro_modules
from .ui_schemas import get_module_ui_schema


_MODULE_ALIASES: Dict[str, str] = {
    "Energy": "Energy",
    "Energy & Heat": "Energy",
    "Viscous": "Viscous & Turbulence",
    "Viscous & Turbulence": "Viscous & Turbulence",
    "Multiphase": "Multiphase",
    "Species": "Species & Chemistry",
    "Species & Chemistry": "Species & Chemistry",
    "DPM": "Discrete Phase (DPM)",
    "EWF": "Eulerian Wall Film (EWF)",
    "Radiation": "Radiation",
    "Acoustics": "Acoustics",
    "Ablation": "Ablation & TPS",
    "Battery": "Battery Simulation",
    "MHD": "Magnetohydrodynamics (MHD)",
    "Porous": "Porous Media & Heat Exchanger",
    "Structural": "Monolithic Eulerian FSI",
    "MonolithicFSI": "Monolithic Eulerian FSI",
    "FSI": "Monolithic Eulerian FSI",
    "Potential": "Potential / Electrochemistry",
    "Electrochemistry": "Potential / Electrochemistry",
    "VBM": "Virtual Blade Model (VBM)",
    "Fiber": "Fiber Model",
    "Numerics": "Numerics",
    "OperatingConditions": "OperatingConditions",
    "MovingMesh": "MovingMesh",
    "SurfaceMonitors": "SurfaceMonitors",
    "Expressions": "Expressions",
    "Solidification": "Solidification",
    "Icing": "Icing",
    "PopulationBalance": "PopulationBalance",
}


class EnergyModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Energy",
            category="Thermal",
            description="Löst die thermische Energiegleichung (Enthalpie h / interne Energie e, CHT-Kopplung)."
        )
        self.config.enabled = True
        self.config.model_variant = "sensibleEnthalpy"

    def get_supported_solvers(self) -> List[str]:
        return ["chtMultiRegionFoam", "buoyantPimpleFoam", "reactingFoam", "rhoPimpleFoam"]

    def get_required_fields(self) -> List[str]:
        return ["T", "h", "thermo:Cp", "thermo:rho"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        p = self.config.parameters
        eos_map = {
            "perfect gas": "perfectGas",
            "incompressible ideal gas": "incompressiblePerfectGas",
            "boussinesq": "Boussinesq",
            "peng-robinson": "PengRobinsonGas",
        }
        cp_map = {
            "constant": "hConst",
            "janaf polynomial": "janaf",
            "piecewise-linear": "hPolynomial",
        }
        k_map = {
            "constant": "const",
            "sutherland": "sutherland",
            "kinetic theory": "sutherland",
        }
        eos = eos_map.get(str(p.get("eos_model", "Perfect Gas")).lower(), "perfectGas")
        thermo = cp_map.get(str(p.get("cp_model", "Constant")).lower(), "hConst")
        transport = k_map.get(str(p.get("k_model", "Constant")).lower(), "const")
        energy_type = str(self.config.model_variant or "sensibleEnthalpy")
        if energy_type not in ("sensibleEnthalpy", "sensibleInternalEnergy", "totalEnthalpy"):
            energy_type = "sensibleEnthalpy"
        out: Dict[str, str] = {
            "constant/thermophysicalProperties": (
                "thermoType\n{\n    type heRhoThermo;\n    mixture pureMixture;\n"
                f"    transport {transport};\n    thermo {thermo};\n    equationOfState {eos};\n"
                f"    specie specie;\n    energy {energy_type};\n}}\n"
            )
        }
        if p.get("buoyancy_enabled"):
            gy = float(p.get("gravity_y_ms2", -9.81))
            out["constant/g"] = (
                "dimensions      [0 1 -2 0 0 0 0];\n"
                f"value           (0 {gy:g} 0);\n"
            )
        fv_blocks: List[str] = []
        if p.get("solidification_enabled"):
            cu = float(p.get("mushy_zone_const", 1e5))
            seg = str(p.get("segregation_rule", "Lever Rule"))
            fv_blocks.append(
                "solidificationMeltingSource1\n{\n"
                "    type            solidificationMeltingSource;\n"
                "    active          yes;\n    selectionMode   all;\n"
                "    solidificationMeltingSourceCoeffs\n    {\n"
                f"        Cu              {cu:g};\n"
                f"        // segregation_rule: {seg}\n"
                "        Tsol            820;\n        Tliq            900;\n"
                "        L               390000;\n        rhoRef          2700;\n"
                "        beta            2.3e-5;\n        q               0.001;\n    }\n}\n"
            )
        q_vol = float(p.get("volumetric_heat_source_w_m3", 0.0)) + float(p.get("internal_heat_gen_w_m3", 0.0))
        if abs(q_vol) > 0.0:
            fv_blocks.append(
                "energyHeatSource\n{\n    type            semiImplicitSource;\n"
                "    active          yes;\n    selectionMode   all;\n"
                "    semiImplicitSourceCoeffs\n    {\n        volumeMode      specific;\n"
                f"        injectionRateSuSp\n        {{\n            h   ({q_vol:g} 0);\n        }}\n    }}\n}}\n"
            )
        if fv_blocks:
            out["system/fvOptions"] = "\n".join(fv_blocks)
        return out

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Energy")


class ViscousTurbulenceModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Viscous & Turbulence",
            category="Flow",
            description="Laminare und turbulente Strömungsmodelle (RANS: k-omega SST, k-epsilon, SA; LES: WALE, Smagorinsky; DES/IDDES)."
        )
        self.config.enabled = True
        self.config.model_variant = "kOmegaSST"

    def get_supported_solvers(self) -> List[str]:
        return ["*"]  # Universal

    def get_required_fields(self) -> List[str]:
        return ["U", "p", "nut", "k", "omega"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        variant = str(self.config.model_variant).strip()
        v_low = variant.lower()
        p = self.config.parameters
        if v_low in ("laminar", "inviscid"):
            body = "simulationType laminar;\n"
        elif v_low.startswith("les") or v_low.startswith("des") or v_low.startswith("iddes") or v_low == "sas":
            if "iddes" in v_low:
                les_model = "SpalartAllmarasIDDES"
            elif "des" in v_low:
                les_model = "SpalartAllmarasDES"
            elif "smagorinsky" in v_low or str(p.get("les_subgrid_model", "")).lower() == "smagorinsky":
                les_model = "Smagorinsky"
            elif "keqn" in v_low or "keqn" in str(p.get("les_subgrid_model", "")).lower():
                les_model = "kEqn"
            elif "wale" in v_low:
                les_model = "WALE"
            else:
                les_model = variant[3:].strip() or "WALE"
            coeffs = ""
            if les_model == "WALE":
                coeffs = f"\n    WALECoeffs\n    {{\n        Cw {float(p.get('les_cw', 0.325)):g};\n    }}"
            elif les_model == "Smagorinsky":
                coeffs = f"\n    SmagorinskyCoeffs\n    {{\n        Cs {float(p.get('les_cs', 0.1)):g};\n    }}"
            elif "DES" in les_model:
                coeffs = f"\n    {les_model}Coeffs\n    {{\n        CDES {float(p.get('des_cdes', 0.65)):g};\n    }}"
            body = (
                f"simulationType  LES;\nLES\n{{\n    LESModel {les_model};\n"
                f"    turbulence on;\n    printCoeffs on;\n    delta cubeRootVol;{coeffs}\n}}"
            )
        else:
            if "transition sst" in v_low:
                ras_model = "kOmegaSSTLM"
            elif "k-kl-omega" in v_low:
                ras_model = "kkLOmega"
            elif "k-omega" in v_low or "sst" in v_low:
                ras_model = "kOmegaSST"
            elif "k-epsilon" in v_low:
                sub = str(p.get("ke_variant", "Standard")).lower()
                ras_model = "RNGkEpsilon" if sub == "rng" else ("realizableKE" if sub == "realizable" else "kEpsilon")
            elif "spalart" in v_low:
                ras_model = "SpalartAllmaras"
            elif "reynolds stress" in v_low:
                ras_model = "SSG"
            else:
                ras_model = variant

            coeffs_block = ""
            if ras_model in ("kOmegaSST", "kOmegaSSTLM"):
                ak1 = 1.0 / max(float(p.get("tke_inner_prandtl", 1.176)), 1e-6)
                ak2 = 1.0 / max(float(p.get("tke_outer_prandtl", 1.0)), 1e-6)
                aw1 = 1.0 / max(float(p.get("sdr_inner_prandtl", 2.0)), 1e-6)
                aw2 = 1.0 / max(float(p.get("sdr_outer_prandtl", 1.168)), 1e-6)
                coeffs_block = (
                    "\n    kOmegaSSTCoeffs\n    {\n"
                    f"        alphaK1         {ak1:.6g};\n"
                    f"        alphaK2         {ak2:.6g};\n"
                    f"        alphaOmega1     {aw1:.6g};\n"
                    f"        alphaOmega2     {aw2:.6g};\n"
                    f"        beta1           {float(p.get('beta_i_inner', 0.075)):g};\n"
                    f"        beta2           {float(p.get('beta_i_outer', 0.0828)):g};\n"
                    f"        betaStar        {float(p.get('beta_star_inf', 0.09)):g};\n"
                    f"        a1              {float(p.get('a1', 0.31)):g};\n"
                    f"        c1              {float(p.get('prod_limiter_clip', 10.0)):g};\n"
                    "    }"
                )
            elif ras_model in ("kEpsilon", "RNGkEpsilon", "realizableKE"):
                coeffs_block = (
                    f"\n    {ras_model}Coeffs\n    {{\n"
                    f"        Cmu             {float(p.get('c_mu', 0.09)):g};\n"
                    f"        C1              {float(p.get('c1_epsilon', 1.44)):g};\n"
                    f"        C2              {float(p.get('c2_epsilon', 1.92)):g};\n"
                    f"        sigmaK          {float(p.get('sigma_k_eps', 1.0)):g};\n"
                    f"        sigmaEps        {float(p.get('sigma_eps', 1.3)):g};\n"
                    "    }"
                )
            elif ras_model == "SpalartAllmaras":
                coeffs_block = (
                    "\n    SpalartAllmarasCoeffs\n    {\n"
                    f"        Cb1             {float(p.get('sa_cb1', 0.1355)):g};\n"
                    f"        Cb2             {float(p.get('sa_cb2', 0.622)):g};\n"
                    f"        Cv1             {float(p.get('sa_cv1', 7.1)):g};\n"
                    f"        sigmaNut        {float(p.get('sa_sigma', 0.6667)):g};\n"
                    f"        Cw2             {float(p.get('sa_cw2', 0.3)):g};\n"
                    f"        Cw3             {float(p.get('sa_cw3', 2.0)):g};\n"
                    "    }"
                )
            prt = float(p.get("energy_prandtl", 0.85))
            body = (
                f"simulationType RAS;\nRAS\n{{\n    RASModel {ras_model};\n"
                f"    turbulence on;\n    printCoeffs on;\n    Prt {prt:g};{coeffs_block}\n}}"
            )
        return {"constant/turbulenceProperties": body}

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Viscous")


class MultiphaseModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Multiphase",
            category="Multiphase",
            description="Phasenströmungen: Volume of Fluid (VOF), Euler-Euler Zweiphasenströmung, Kavitation und Phasenumwandlung."
        )
        self.config.model_variant = "VoF_InterfaceTracking"

    def get_supported_solvers(self) -> List[str]:
        return ["interFoam", "interIsoFoam", "twoPhaseEulerFoam", "multiphaseEulerFoam"]

    def get_required_fields(self) -> List[str]:
        return ["alpha.phase1", "alpha.phase2", "p_rgh", "gh"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        return {
            "constant/transportProperties": (
                "phases (water air);\nwater\n{\n    transportModel Newtonian;\n    nu 1e-06;\n    rho 1000;\n}\n"
                "air\n{\n    transportModel Newtonian;\n    nu 1.48e-05;\n    rho 1;\n}\nsigma 0.07;\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Multiphase")


class SpeciesChemistryModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Species & Chemistry",
            category="Reactions",
            description="Mehrkomponententransport, Finite-Rate-Reaktionskinetik, heterogene Oberflächenkatalyse und Verbrennung."
        )
        self.config.model_variant = "finiteRateKinetics"
        self.config.parameters = {
            "species": ["Ydefault"],
            "reaction_model": "finiteRateKinetics",
            "reactions_file": "constant/reactions",
            "thermo_file": "constant/thermophysicalProperties",
        }

    def get_supported_solvers(self) -> List[str]:
        return ["reactingFoam", "chtMultiRegionFoam", "rhoReactingFoam", "buoyantReactingFoam"]

    def get_required_fields(self) -> List[str]:
        species_list = self.config.parameters.get("species", ["Ydefault"])
        return list(species_list)

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        species_list = self.config.parameters.get("species", ["Ydefault"])
        specie_names = " ".join(species_list)
        return {
            "constant/chemistryProperties": (
                "chemistryType\n{\n    method ode;\n    solver EulerImplicit;\n}\n"
                "chemistry on;\ninitialChemicalTimeStep 1e-07;\n"
            ),
            "constant/thermophysicalProperties": (
                "thermoType\n{\n"
                "    type            heRhoThermo;\n"
                "    mixture         multiComponentMixture;\n"
                "    transport       sutherland;\n"
                "    thermo          janaf;\n"
                "    energy          sensibleEnthalpy;\n"
                "    equationOfState perfectGas;\n"
                "    specie          specie;\n"
                "}\n\n"
                f"species\n(\n    {specie_names}\n);\n"
            ),
        }

    def validate_dependencies(self, active_modules: Dict[str, BasePhysicsModule]) -> List[str]:
        warnings = []
        if not active_modules.get("Energy", None) or not active_modules["Energy"].config.enabled:
            warnings.append("Species & Chemistry erfordert aktives Energy-Modul zur Enthalpie- und Temperaturberechnung.")
        return warnings

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Species")


class DpmLagrangianModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Discrete Phase (DPM)",
            category="Lagrangian",
            description="Diskrete Partikelverfolgung (Lagrange), Tropfenzerstäubung (Spray Break-up), Verdunstung und Partikel-Kollision."
        )
        self.config.model_variant = "coupledLagrangian"

    def get_supported_solvers(self) -> List[str]:
        return ["DPMFoam", "sprayFoam", "coalChemistryFoam"]

    def get_required_fields(self) -> List[str]:
        return ["lagrangian/defaultCloud/positions", "lagrangian/defaultCloud/d", "lagrangian/defaultCloud/U"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        return {
            "constant/kinematicCloudProperties": (
                "solution\n{\n    active true;\n    coupled true;\n    cellValueSourceCorrection on;\n"
                "    maxCo 0.3;\n    interpolationSchemes\n    {\n        cell cell;\n        cellPoint cellPoint;\n    }\n}"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("DPM")


class EulerianWallFilmModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Eulerian Wall Film (EWF)",
            category="Film",
            description="Flüssigkeitsfilm auf Wandflächen: Abscheidung, Wandreibung, Gravitationsabfluss, Filmentgasung und Verdampfung."
        )
        self.config.model_variant = "kinematicThinFilm"

    def get_supported_solvers(self) -> List[str]:
        return ["surfaceFilmFoam", "chtMultiRegionFoam", "reactingFoam"]

    def get_required_fields(self) -> List[str]:
        return ["filmHeight", "deltaf", "Uf", "Tf"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        return {
            "constant/surfaceFilmProperties": (
                "surfaceFilmModel kinematicThinFilm;\n"
                "kinematicThinFilmCoeffs\n{\n    viscosityModel constant;\n    filmViscosity 0.001;\n"
                "    density 1000;\n}\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("EWF")


class RadiationModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Radiation",
            category="Thermal",
            description="Thermische Strahlungstransport-Modelle: fvDOM (Discrete Ordinates Method), P1-Approximation, viewFactor."
        )
        self.config.model_variant = "fvDOM"

    def get_supported_solvers(self) -> List[str]:
        return ["chtMultiRegionFoam", "buoyantReactingFoam", "buoyantPimpleFoam"]

    def get_required_fields(self) -> List[str]:
        return ["G", "qr", "qin"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        return {
            "constant/radiationProperties": (
                "radiation on;\nradiationModel fvDOM;\n"
                "fvDOMCoeffs\n{\n    nPhi 3;\n    nTheta 3;\n    convergence 1e-4;\n    maxIter 10;\n}\n"
                "absorptionEmissionModel constantAbsorptionEmission;\n"
                "constantAbsorptionEmissionCoeffs\n{\n    a 0.5;\n    e 0.5;\n    E 0;\n}\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Radiation")


class AcousticsModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Acoustics",
            category="Aeroacoustics",
            description="Strömungsakustik & Schallemissionen: Curle-Analogie, Ffowcs Williams-Hawkings (FWH), Breitband-Lärmquellen."
        )
        self.config.model_variant = "fwhAnalogy"

    def get_supported_solvers(self) -> List[str]:
        return ["pimpleFoam", "rhoPimpleFoam", "icoFoam"]

    def get_required_fields(self) -> List[str]:
        return ["pPrime2Mean", "acousticPower", "soundPressureLevel"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        return {
            "system/acousticProperties": (
                "type noise;\nlibs (\"libfieldFunctionObjects.so\");\n"
                "writeControl timeStep;\nwriteInterval 1;\n"
                "windowModel Hanning;\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Acoustics")


class AblationModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Ablation & TPS",
            category="High-Enthalpy",
            description="Oberflächenablation, chemische Erosion, Sublimation und Hitzeschutz (TPS) bei Hochtemperatur- und Wiedereintrittsströmungen."
        )
        self.config.model_variant = "surfaceRecessionKinetic"

    def get_supported_solvers(self) -> List[str]:
        return ["hy2Foam", "rhoCentralFoam", "reactingFoam"]

    def get_required_fields(self) -> List[str]:
        return ["recessionRate", "ablationMassFlux", "charDensity", "virginDensity"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        return {
            "constant/ablationProperties": (
                "ablationModel ArrheniusSurfaceAblation;\n"
                "ArrheniusSurfaceAblationCoeffs\n{\n    A_pre 1.2e5;\n    Ea 1.8e5;\n    molarMassChar 0.012;\n}\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Ablation")


class BatteryThermalModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Battery Simulation",
            category="Electrochemical",
            description="Elektrochemisch-thermisches Zellmodell: Equivalent Circuit Model (ECM), Joule-Wärme, Entropiewärme und thermisches Durchgehen."
        )
        self.config.model_variant = "equivalentCircuitModel"

    def get_supported_solvers(self) -> List[str]:
        return ["chtMultiRegionFoam", "buoyantPimpleFoam"]

    def get_required_fields(self) -> List[str]:
        return ["SoC", "cellVoltage", "qJoule", "qEntropic", "qRunaway"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        return {
            "constant/batteryProperties": (
                "batteryModel EquivalentCircuit2RC;\n"
                "EquivalentCircuit2RCCoeffs\n{\n    nominalCapacityAh 5.0;\n    R0 0.015;\n    R1 0.010;\n    C1 1500;\n    R2 0.008;\n    C2 3000;\n}\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Battery")


class MhdPlasmaModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Magnetohydrodynamics (MHD)",
            category="Electromagnetics",
            description="Kopplung von Strömung und Magnetfeldern: Lorentz-Kraft (J x B), induzierte Ströme, elektrische Leitfähigkeit und Lichtbogen/Plasma."
        )
        self.config.model_variant = "lorentzForceCoupled"

    def get_supported_solvers(self) -> List[str]:
        return ["mhdFoam", "magneticFoam"]

    def get_required_fields(self) -> List[str]:
        return ["B", "J", "electricPotential_V", "lorentzForce"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        return {
            "constant/mhdProperties": (
                "magneticPermeability 1.2566e-06;\n"
                "electricalConductivity 3.5e07;\n"
                "applyLorentzForce on;\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("MHD")


class PorousHexModule(BasePhysicsModule):
    def __init__(self):
        super().__init__(
            name="Porous Media & Heat Exchanger",
            category="Porous",
            description="Poröse Zonen nach Darcy-Forchheimer, Wabenkörper, Katalysatorbetten und Dual-Cell Wärmetauscher."
        )
        self.config.model_variant = "darcyForchheimer"

    def get_supported_solvers(self) -> List[str]:
        return ["chtMultiRegionFoam", "simpleFoam", "pimpleFoam"]

    def get_required_fields(self) -> List[str]:
        return ["porosity", "darcyD", "forchheimerF"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        return {
            "constant/porousZoneProperties": (
                "porousZone\n{\n    coordinateSystem\n    {\n        type cartesian;\n    }\n"
                "    Darcy (1e7 1e7 1e7);\n    Forchheimer (100 100 100);\n}\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Porous")


class ModuleRegistry:
    """Zentrale Schaltstelle für alle Physikmodule."""

    def __init__(self):
        self._modules: Dict[str, BasePhysicsModule] = {}
        self._register_defaults()

    def _register_defaults(self):
        modules = [
            EnergyModule(),
            ViscousTurbulenceModule(),
            MultiphaseModule(),
            SpeciesChemistryModule(),
            DpmLagrangianModule(),
            EulerianWallFilmModule(),
            RadiationModule(),
            AcousticsModule(),
            AblationModule(),
            BatteryThermalModule(),
            MhdPlasmaModule(),
            PorousHexModule(),
            MonolithicFSIModule(),
            *build_pro_modules(),
        ]
        for m in modules:
            self._modules[m.name] = m

    def _resolve_module_name(self, name: str) -> Optional[str]:
        """Resolve an exact module key, alias, or declarative ModuleSpec alias to ``self._modules``."""
        if name in self._modules:
            return name
        alias_target = _MODULE_ALIASES.get(name)
        if alias_target is not None and alias_target in self._modules:
            return alias_target
        spec_reg = get_module_spec_registry()
        if spec_reg.has(name):
            spec = spec_reg.get(name)
            candidates = (spec.display_name, spec.id, *spec.aliases)
            for cand in candidates:
                if cand in self._modules:
                    return cand
        for mod_key, mod in self._modules.items():
            ui = mod.get_ui_schema()
            if ui.get("module_id") == name or ui.get("display_name") == name:
                return mod_key
        return None

    def get_module(self, name: str) -> Optional[BasePhysicsModule]:
        resolved = self._resolve_module_name(name)
        return self._modules.get(resolved) if resolved is not None else None

    def get_all_modules(self) -> Dict[str, BasePhysicsModule]:
        return self._modules

    def enable_module(self, name: str, variant: Optional[str] = None):
        resolved = self._resolve_module_name(name)
        if resolved is not None:
            self._modules[resolved].config.enabled = True
            if variant:
                self._modules[resolved].config.model_variant = variant

    def disable_module(self, name: str):
        resolved = self._resolve_module_name(name)
        if resolved is not None:
            self._modules[resolved].config.enabled = False

    def validate_configuration(self) -> List[str]:
        warnings = []
        for mod in self._modules.values():
            if mod.config.enabled:
                warnings.extend(mod.validate_dependencies(self._modules))

        spec_reg = get_module_spec_registry()
        enabled_ids = set()
        for mod_key, mod in self._modules.items():
            if mod.config.enabled and spec_reg.has(mod_key):
                enabled_ids.add(spec_reg.get(mod_key).id)
        for spec_id in sorted(enabled_ids):
            spec = spec_reg.get(spec_id)
            for conflict_id in spec.conflicts:
                if conflict_id in enabled_ids:
                    warnings.append(f"Module '{spec.display_name}' conflicts with '{conflict_id}'.")
        return warnings

    def export_ui_schema(self, module_id: Optional[str] = None) -> Union[Dict[str, Any], List[Dict[str, Any]]]:
        """Exportiert das deklarative UI-Schema für das Rust-Frontend (nTop-Block-Stack & Property Inspector).

        Args:
            module_id: Optionaler Bezeichner für ein einzelnes Modul. Wenn None, werden alle Schemata geliefert.

        Returns:
            Einzelnes Schema-Dictionary oder Liste aller Modul-Schemata.
        """
        if module_id is not None:
            resolved = self._resolve_module_name(module_id)
            if resolved is not None:
                if resolved == "Monolithic Eulerian FSI":
                    return get_module_ui_schema("Structural")
                return self._modules[resolved].get_ui_schema()
            raise KeyError(f"Module '{module_id}' not found in registry")
        out: List[Dict[str, Any]] = []
        for mod_key, mod in self._modules.items():
            out.append(get_module_ui_schema("Structural") if mod_key == "Monolithic Eulerian FSI" else mod.get_ui_schema())
        return out
