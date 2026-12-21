"""Helper handlers for Frontend Paket 3.B / 3.C & M2–M4 IPC endpoints."""

from __future__ import annotations

import struct
from typing import Any, Dict, List, Optional, Sequence, Tuple
import numpy as np

from backend.meshing.models import (
    CurvatureSizingConfig,
    FarfieldPadding,
    InflationConfig,
    MeshingConfig,
)
from backend.physics_modules.registry import ModuleRegistry
from backend.ipc.dimensions import SI_BASE_UNITS


_CFDFLD01_MAGIC = b"CFDFLD01"
_CFDFLD01_VERSION = 1


def apply_module_configs(
    registry: ModuleRegistry,
    active_modules: Optional[Sequence[str]],
    module_configs: Any,
) -> Tuple[List[Dict[str, str]], List[str]]:
    """Apply optional ``module_configs`` (dict or list) and active list onto ``registry``."""
    errors: List[Dict[str, str]] = []
    enabled_keys: set[str] = set()

    if active_modules is not None:
        for raw_name in active_modules:
            mod = registry.get_module(str(raw_name))
            if mod is not None:
                enabled_keys.add(mod.name)

    def _apply_one(raw_id: str, cfg: Dict[str, Any]) -> None:
        mod = registry.get_module(str(raw_id))
        if mod is None:
            errors.append({
                "parameter_path": f"module_configs.{raw_id}",
                "code": "MODULE_NOT_FOUND",
                "message": f"Module '{raw_id}' not found in ModuleRegistry",
            })
            return
        if cfg.get("enabled") is False:
            mod.config.enabled = False
        elif cfg.get("enabled") is True or active_modules is None:
            enabled_keys.add(mod.name)
        variant = cfg.get("variant") or cfg.get("model_variant")
        if variant is not None and str(variant).strip():
            mod.config.model_variant = str(variant).strip()
        params = cfg.get("parameters")
        if isinstance(params, dict):
            mod.config.parameters.update(params)

    if isinstance(module_configs, dict):
        for mid, cfg in module_configs.items():
            if isinstance(cfg, dict):
                _apply_one(str(mid), cfg)
    elif isinstance(module_configs, list):
        for item in module_configs:
            if isinstance(item, dict):
                mid = item.get("module_id") or item.get("name")
                if mid:
                    _apply_one(str(mid), item)

    if active_modules is not None or module_configs is not None:
        for mod_name, mod in registry.get_all_modules().items():
            mod.config.enabled = mod_name in enabled_keys

    active_out = [m.name for m in registry.get_all_modules().values() if m.config.enabled]
    return errors, active_out


def build_meshing_config_from_params(
    params: Dict[str, Any],
    base_h: float,
    domain_mode: str,
) -> Tuple[MeshingConfig, List[Dict[str, Any]]]:
    """Build ``MeshingConfig`` honoring ``inflation``, ``refinement_zones``, and ``farfield_padding``."""
    h_min = base_h * 0.2
    h_max = base_h * 2.0

    zones_raw = params.get("refinement_zones") or []
    zones: List[Dict[str, Any]] = []
    if isinstance(zones_raw, list):
        for z in zones_raw:
            if not isinstance(z, dict):
                continue
            zones.append(dict(z))
            if "size_m" in z and z["size_m"] is not None:
                h_min = min(h_min, max(1e-6, float(z["size_m"])))
            elif "level" in z and z["level"] is not None:
                lvl = max(0, min(8, int(z["level"])))
                h_min = min(h_min, max(1e-6, base_h / float(2 ** lvl)))

    inf_raw = params.get("inflation") or params.get("boundary_layers")
    inflation: Optional[InflationConfig] = None
    if isinstance(inf_raw, dict) and inf_raw.get("enabled", True):
        n_layers = int(inf_raw.get("n_layers", inf_raw.get("num_layers", 5)))
        h1 = float(inf_raw.get("first_layer_thickness_m", inf_raw.get("first_layer_height", base_h * 0.05)))
        gr = float(inf_raw.get("growth_ratio", inf_raw.get("growth_rate", inf_raw.get("expansion_ratio", 1.2))))
        if n_layers > 0 and h1 > 0.0 and gr >= 1.0:
            inflation = InflationConfig(num_layers=n_layers, first_layer_height=h1, growth_rate=gr)

    pad_raw = params.get("farfield_padding")
    farfield_padding: Optional[FarfieldPadding] = None
    if isinstance(pad_raw, dict):
        farfield_padding = FarfieldPadding.from_dict(pad_raw)
    elif isinstance(pad_raw, (int, float)):
        v = float(pad_raw)
        farfield_padding = FarfieldPadding(upstream=v, downstream=v * 2.0, lateral_y=v, lateral_z=v)
    elif isinstance(pad_raw, (list, tuple)) and len(pad_raw) == 4:
        farfield_padding = FarfieldPadding(
            upstream=float(pad_raw[0]), downstream=float(pad_raw[1]),
            lateral_y=float(pad_raw[2]), lateral_z=float(pad_raw[3]),
        )

    cfg = MeshingConfig(
        domain_mode=domain_mode,  # type: ignore[arg-type]
        sizing=CurvatureSizingConfig(h0=base_h, h_min=h_min, h_max=h_max),
        inflation=inflation,
        farfield_padding=farfield_padding,
    )
    return cfg, zones


def pack_field_binary_f32(
    data: np.ndarray,
    dimensions: Sequence[int],
    is_vector: bool,
) -> Tuple[bytes, int, int]:
    """Pack a cell/patch scalar or vector field into compact ``CFDFLD01`` float32 bytes.

    Header layout (52 bytes, little-endian):
      - magic ``CFDFLD01`` (8s)
      - version ``1`` (u32)
      - n_elements (u64)
      - n_components (u32)
      - dimensions ``[kg, m, s, K, mol, A, cd]`` (7 x i32)
    Followed by flat ``float32`` payload.
    """
    arr = np.asarray(data, dtype=np.float32)
    if is_vector:
        arr2 = np.ascontiguousarray(arr.reshape(-1, 3), dtype="<f4")
        n_elems, n_comps = int(arr2.shape[0]), 3
    else:
        arr2 = np.ascontiguousarray(arr.ravel(), dtype="<f4")
        n_elems, n_comps = int(arr2.shape[0]), 1
    dims7 = [int(dimensions[i]) if i < len(dimensions) else 0 for i in range(7)]
    header = struct.pack(
        "<8sIQI7i",
        _CFDFLD01_MAGIC, _CFDFLD01_VERSION, n_elems, n_comps, *dims7,
    )
    return header + arr2.tobytes(), n_elems, n_comps


def validate_si_expression_payload(params: Dict[str, Any]) -> Dict[str, Any]:
    """Validate an expression syntax & optional unit declaration (7D SI)."""
    from backend.native_rust.expression_engine import ExpressionEngine

    expr = str(params.get("expression", params.get("expression_text", ""))).strip()
    if not expr:
        raise ValueError("expressions.validate requires a non-empty 'expression'")
    target_unit = str(params.get("target_unit_si", "-")).strip()
    sample_x = np.asarray(params.get("sample_x", [0.0, 0.5, 1.0]), dtype=np.float64)
    sample_y = np.asarray(params.get("sample_y", [0.0, 0.5, 1.0]), dtype=np.float64)
    sample_z = np.asarray(params.get("sample_z", [0.0, 0.5, 1.0]), dtype=np.float64)
    try:
        eng = ExpressionEngine()
        vals = eng.evaluate_boundary_profile(expr, sample_x, sample_y, sample_z)
        ok = bool(np.all(np.isfinite(vals)))
        return {
            "is_valid": ok,
            "expression": expr,
            "target_unit_si": target_unit,
            "si_base_units": list(SI_BASE_UNITS),
            "sample_values": [float(v) for v in np.asarray(vals).ravel()[:8]],
            "errors": [] if ok else ["Expression produced non-finite values on sample coordinates"],
        }
    except Exception as exc:
        return {
            "is_valid": False,
            "expression": expr,
            "target_unit_si": target_unit,
            "si_base_units": list(SI_BASE_UNITS),
            "sample_values": [],
            "errors": [str(exc)],
        }


def run_insitu_slice_endpoint(
    params: Dict[str, Any],
    mesh_cache: Dict[str, Dict[str, Any]],
) -> Dict[str, Any]:
    """Compute an in-situ plane slice or line probe over ``mesh_id`` or ``case_dir``."""
    from backend.ipc.results_compare_handlers import run_insitu_slice_v032

    return run_insitu_slice_v032(params, mesh_cache)
