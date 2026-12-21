"""Formal pro-level physics modules requested by the Rust cockpit (Paket 3.C).

Provides ``Numerics``, ``OperatingConditions``, ``MovingMesh``,
``SurfaceMonitors``, ``Expressions``, ``Solidification``, ``Icing``,
``PopulationBalance``, ``Electrochemistry``, ``VirtualBladeModel``, and ``Fiber``.
"""

from __future__ import annotations

import json
import math
from typing import Any, Dict, List

from .base_module import BasePhysicsModule
from .ui_schemas import get_module_ui_schema


class NumericsModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="Numerics",
            category="Solver",
            description="Pressure-velocity coupling, discretization schemes, URFs, and tolerances.",
        )
        self.config.model_variant = "Coupled (JFNK/AMG)"

    def get_supported_solvers(self) -> List[str]:
        return ["*"]

    def get_required_fields(self) -> List[str]:
        return []

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        spec = {"algorithm": self.config.model_variant, "parameters": dict(self.config.parameters)}
        return {"system/numericsSpec.json": json.dumps(spec, indent=2)}

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Numerics")


class OperatingConditionsModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="OperatingConditions",
            category="Domain",
            description="Operating pressure/temperature, gravity vector, and aerodynamic reference values.",
        )
        self.config.model_variant = "Standard Atmosphere (101325 Pa)"

    def get_supported_solvers(self) -> List[str]:
        return ["*"]

    def get_required_fields(self) -> List[str]:
        return []

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        p = self.config.parameters
        gx = float(p.get("gravity_x_ms2", 0.0))
        gy = float(p.get("gravity_y_ms2", -9.81))
        gz = float(p.get("gravity_z_ms2", 0.0))
        g_dict = (
            "dimensions      [0 1 -2 0 0 0 0];\n"
            f"value           ({gx:g} {gy:g} {gz:g});\n"
        )
        ref_spec = {
            "p_operating_pa": float(p.get("p_operating_pa", 101325.0)),
            "t_operating_k": float(p.get("t_operating_k", 298.15)),
            "ref_pressure_point": p.get("ref_pressure_point", [0.0, 0.0, 0.0]),
            "ref_area_m2": float(p.get("ref_area_m2", 0.01)),
            "ref_length_m": float(p.get("ref_length_m", 0.062)),
            "ref_velocity_ms": float(p.get("ref_velocity_ms", 45.0)),
            "ref_density_kg_m3": float(p.get("ref_density_kg_m3", 1.225)),
        }
        return {
            "constant/g": g_dict,
            "system/operatingConditions.json": json.dumps(ref_spec, indent=2),
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("OperatingConditions")


class MovingMeshModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="MovingMesh",
            category="Flow",
            description="Multiple reference frames (MRF), sliding AMI meshes, 6-DOF rigid-body motion, and overset.",
        )
        self.config.model_variant = "MRF (Frozen Rotor)"

    def get_supported_solvers(self) -> List[str]:
        return ["simpleFoam", "pimpleFoam", "rhoSimpleFoam", "rhoPimpleFoam", "chtMultiRegionFoam"]

    def get_required_fields(self) -> List[str]:
        return []

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        p = self.config.parameters
        rpm = float(p.get("mrf_rpm", 3000.0))
        omega = rpm * 2.0 * math.pi / 60.0
        ox, oy, oz = float(p.get("origin_x_m", 0.0)), float(p.get("origin_y_m", 0.0)), float(p.get("origin_z_m", 0.0))
        ax, ay, az = float(p.get("axis_x", 0.0)), float(p.get("axis_y", 1.0)), float(p.get("axis_z", 0.0))
        zone_name = str(p.get("cell_zone", "rotatingZone"))
        v_low = str(self.config.model_variant).lower()
        if "mrf" in v_low:
            body = (
                f"{zone_name}\n{{\n"
                "    cellZone        " + f"{zone_name};\n"
                "    active          yes;\n"
                "    nonRotatingPatches ();\n"
                f"    origin          ({ox:g} {oy:g} {oz:g});\n"
                f"    axis            ({ax:g} {ay:g} {az:g});\n"
                f"    omega           {omega:.8g};\n"
                "}\n"
            )
            return {"constant/MRFProperties": body}
        dyn = (
            "dynamicFvMesh   dynamicMotionSolverFvMesh;\n"
            "motionSolver    solidBody;\n"
            f"cellZone        {zone_name};\n"
            "solidBodyMotionFunction rotatingMotion;\n"
            "rotatingMotionCoeffs\n{\n"
            f"    origin          ({ox:g} {oy:g} {oz:g});\n"
            f"    axis            ({ax:g} {ay:g} {az:g});\n"
            f"    omega           {omega:.8g};\n"
            "}\n"
        )
        return {"constant/dynamicMeshDict": dyn}

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("MovingMesh")


class SurfaceMonitorsModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="SurfaceMonitors",
            category="Solver",
            description="Force/moment reports (Cl/Cd/Cm), mass balance, surface integrals, probes, and stop criteria.",
        )
        self.config.model_variant = "Force & Moment Reports"

    def get_supported_solvers(self) -> List[str]:
        return ["*"]

    def get_required_fields(self) -> List[str]:
        return []

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        p = self.config.parameters
        patches = p.get("monitor_patches", ["wall"])
        if isinstance(patches, str):
            patches = [patches]
        patch_str = " ".join(str(x) for x in patches) or "wall"
        lines = [
            "forcesMonitor\n{\n    type            forces;\n    libs            (\"libforces.so\");\n"
            f"    patches         ({patch_str});\n    rho             rhoInf;\n    rhoInf          1.225;\n"
            "    CofR            (0 0 0);\n}\n",
        ]
        if p.get("report_cl_cd_cm", True):
            lines.append(
                "forceCoeffsMonitor\n{\n    type            forceCoeffs;\n    libs            (\"libforces.so\");\n"
                f"    patches         ({patch_str});\n    rho             rhoInf;\n    rhoInf          1.225;\n"
                "    liftDir         (0 1 0);\n    dragDir         (1 0 0);\n    pitchAxis       (0 0 1);\n"
                "    magUInf         10.0;\n    lRef            1.0;\n    Aref            1.0;\n}\n"
            )
        if p.get("report_mass_balance", True):
            lines.append(
                "massFlowMonitor\n{\n    type            surfaceFieldValue;\n    libs            (\"libfieldFunctionObjects.so\");\n"
                "    operation       sum;\n    regionType      patch;\n    name            outlet;\n"
                "    fields          (phi);\n}\n"
            )
        return {"system/surfaceMonitors": "\n".join(lines)}

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("SurfaceMonitors")


class ExpressionsModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="Expressions",
            category="Setup",
            description="7D SI-validated boundary profiles and fvOptions source expressions.",
        )
        self.config.model_variant = "Boundary Profile"

    def get_supported_solvers(self) -> List[str]:
        return ["*"]

    def get_required_fields(self) -> List[str]:
        return []

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        return {"system/expressionsSpec.json": json.dumps(dict(self.config.parameters), indent=2)}

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Expressions")


class SolidificationModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="Solidification",
            category="Thermal",
            description="Enthalpy-porosity solidification & melting (solidificationMeltingSource).",
        )
        self.config.model_variant = "Lever Rule"

    def get_supported_solvers(self) -> List[str]:
        return ["chtMultiRegionFoam", "buoyantPimpleFoam", "buoyantSimpleFoam"]

    def get_required_fields(self) -> List[str]:
        return ["T", "liquidFraction"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        p = self.config.parameters
        cu = float(p.get("mushy_zone_const", 1e5))
        t_sol = float(p.get("t_solidus_k", 820.0))
        t_liq = float(p.get("t_liquidus_k", 900.0))
        latent = float(p.get("latent_heat_j_kg", 3.9e5))
        seg = str(p.get("segregation_rule", self.config.model_variant))
        body = (
            "solidificationMeltingSource1\n{\n"
            "    type            solidificationMeltingSource;\n"
            "    active          yes;\n"
            "    selectionMode   all;\n"
            "    solidificationMeltingSourceCoeffs\n    {\n"
            f"        Tsol            {t_sol:g};\n"
            f"        Tliq            {t_liq:g};\n"
            f"        L               {latent:g};\n"
            f"        Cu              {cu:g};\n"
            f"        // segregationRule: {seg} (back_diffusion={bool(p.get('back_diffusion', False))})\n"
            "        rhoRef          2700;\n"
            "        beta            2.3e-5;\n"
            "        q               0.001;\n"
            "    }\n}\n"
        )
        return {"system/fvOptions": body}

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Solidification")


class IcingModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="Icing",
            category="Multiphase",
            description="4-regime Messinger/Myers runback icing on surface faMesh (Phase 5D).",
        )
        self.config.model_variant = "Messinger-Myers"

    def get_supported_solvers(self) -> List[str]:
        return ["multiphysics_cpp20", "surfaceFilmFoam"]

    def get_required_fields(self) -> List[str]:
        return ["iceThickness", "betaCollection"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        p = self.config.parameters
        return {
            "constant/icingProperties": (
                f"icingModel      {self.config.model_variant};\n"
                f"lwc             {float(p.get('lwc_kg_m3', 0.001)):g};\n"
                f"mvd             {float(p.get('mvd_m', 2e-5)):g};\n"
                f"exposureTime    {float(p.get('exposure_time_s', 60.0)):g};\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Icing")


class PopulationBalanceModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="PopulationBalance",
            category="Multiphase",
            description="Adaptive Wheeler QMOM / Lognormal-EQMOM moment transport (Phase 5C).",
        )
        self.config.model_variant = "Wheeler QMOM"

    def get_supported_solvers(self) -> List[str]:
        return ["multiphysics_cpp20", "multiphaseEulerFoam"]

    def get_required_fields(self) -> List[str]:
        return ["M0", "M1", "M2", "M3"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        p = self.config.parameters
        return {
            "constant/populationBalanceProperties": (
                f"pbmModel        \"{self.config.model_variant}\";\n"
                f"nQuadNodes      {int(p.get('n_quad_nodes', 4))};\n"
                f"coalescence     {'on' if p.get('enable_coalescence', True) else 'off'};\n"
                f"breakage        {'on' if p.get('enable_breakage', False) else 'off'};\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("PopulationBalance")


class ElectrochemistryModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="Potential / Electrochemistry",
            category="Electromagnetics",
            description="Electrical potential, Joule heating, and PEMWE/PEMFC electrochemistry.",
        )
        self.config.model_variant = "Potential Equation"

    def get_supported_solvers(self) -> List[str]:
        return ["multiphysics_cpp20", "chtMultiRegionFoam"]

    def get_required_fields(self) -> List[str]:
        return ["electricPotential_V", "J"]

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        p = self.config.parameters
        return {
            "constant/electrochemistryProperties": (
                f"model                   \"{self.config.model_variant}\";\n"
                f"includeJouleHeating     {'on' if p.get('include_joule_heating', False) else 'off'};\n"
                f"electricalConductivity  {float(p.get('elec_conductivity_s_m', 3.5e7)):g};\n"
                f"electrochemMode         \"{p.get('electrochem_mode', 'None')}\";\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Potential")


class VirtualBladeModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="Virtual Blade Model (VBM)",
            category="Flow",
            description="Time-averaged actuator-disk rotor momentum model.",
        )
        self.config.model_variant = "Embedded Disk"

    def get_supported_solvers(self) -> List[str]:
        return ["simpleFoam", "pimpleFoam", "rhoSimpleFoam"]

    def get_required_fields(self) -> List[str]:
        return []

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        p = self.config.parameters
        rpm = float(p.get("rotor_rpm", 3000.0))
        return {
            "system/fvOptions": (
                "actuationDisk1\n{\n"
                "    type            actuationDiskSource;\n"
                f"    active          {'yes' if p.get('vbm_enabled', True) else 'no'};\n"
                "    selectionMode   cellSet;\n    cellSet         rotorDisk;\n"
                f"    // rotor_rpm={rpm:g}, num_rotor_zones={int(p.get('num_rotor_zones', 1))}\n"
                "    diskDir         (1 0 0);\n    Cp              0.4;\n    Ct              0.5;\n    diskArea        1.0;\n"
                "}\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("VBM")


class FiberModule(BasePhysicsModule):
    def __init__(self) -> None:
        super().__init__(
            name="Fiber Model",
            category="Multiphase",
            description="1D melt-spun and dry-spun polymer filament coupling (planned).",
        )
        self.config.model_variant = "Melt Spun Fibers"

    def get_supported_solvers(self) -> List[str]:
        return []

    def get_required_fields(self) -> List[str]:
        return []

    def generate_dictionary_entries(self, case_dir: str) -> Dict[str, str]:
        _ = case_dir
        return {
            "constant/fiberProperties": (
                f"// status: planned\nmodel \"{self.config.model_variant}\";\n"
            )
        }

    def get_ui_schema(self) -> Dict[str, Any]:
        return get_module_ui_schema("Fiber")


def build_pro_modules() -> List[BasePhysicsModule]:
    """Instantiate all Paket 3.C formal modules (all default disabled)."""
    return [
        NumericsModule(),
        OperatingConditionsModule(),
        MovingMeshModule(),
        SurfaceMonitorsModule(),
        ExpressionsModule(),
        SolidificationModule(),
        IcingModule(),
        PopulationBalanceModule(),
        ElectrochemistryModule(),
        VirtualBladeModule(),
        FiberModule(),
    ]
