"""Helpers for CaseGenerator Paket 3.B / 3.C extensions and Spatial-Rule DSL.

Provides:
- Safe AST-based ``evaluate_spatial_rule_dsl`` (``normal.x``, ``center.y``, ``area``, ``patch_type``)
- Rich patch payload normalization (``flow_bc_kind``, ``thermal_bc_mode``, ``shell_conduction``)
- Thermal OpenFOAM ``0/T`` boundary condition writer (``externalWallHeatFluxTemperature``,
  ``turbulentTemperatureCoupledBaffleMixed``, ``thicknessLayers`` / ``kappaLayers``)
- ``Numerics`` mapping onto ``fvSchemes`` and ``fvSolution``
- OpenFOAM ASCII result field writer for converged ``native_cpp20`` runs
"""

from __future__ import annotations

import ast
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple
import numpy as np


def _normalize_dsl_syntax(expr: str) -> str:
    """Convert C-style ``&&``, ``||``, ``!`` outside string literals into Python boolean ops."""
    out: List[str] = []
    i = 0
    n = len(expr)
    quote: Optional[str] = None
    while i < n:
        ch = expr[i]
        if quote is not None:
            out.append(ch)
            if ch == "\\" and i + 1 < n:
                out.append(expr[i + 1])
                i += 2
                continue
            if ch == quote:
                quote = None
            i += 1
            continue
        if ch in ("'", '"'):
            quote = ch
            out.append(ch)
            i += 1
        elif expr[i : i + 2] == "&&":
            out.append(" and ")
            i += 2
        elif expr[i : i + 2] == "||":
            out.append(" or ")
            i += 2
        elif ch == "!" and (i + 1 >= n or expr[i + 1] != "="):
            out.append(" not ")
            i += 1
        else:
            out.append(ch)
            i += 1
    return "".join(out)


def evaluate_spatial_rule_dsl(
    expr: str,
    vertices: np.ndarray,
    faces: np.ndarray,
    normals: Optional[np.ndarray] = None,
    patch_types: Optional[Sequence[str]] = None,
) -> np.ndarray:
    """Safely evaluate a topology-independent spatial BC selector DSL over triangles.

    Supported fields: ``normal.{x,y,z}``, ``center.{x,y,z}``, ``area``, ``patch_type``.
    Supports ``&&``, ``||``, ``!``, ``&``, ``|``, comparisons, arithmetic, and parentheses.
    """
    n_faces = len(faces)
    if n_faces == 0:
        return np.empty(0, dtype=np.int32)
    clean_expr = _normalize_dsl_syntax(str(expr).strip())
    if not clean_expr:
        raise ValueError("spatial_rule_dsl expression must not be empty")

    v0 = vertices[faces[:, 0]]
    v1 = vertices[faces[:, 1]]
    v2 = vertices[faces[:, 2]]
    centers = (v0 + v1 + v2) / 3.0
    cross = np.cross(v1 - v0, v2 - v0)
    cross_norm = np.linalg.norm(cross, axis=1)
    areas = 0.5 * cross_norm
    if normals is not None and len(normals) == n_faces:
        n_arr = np.asarray(normals, dtype=np.float64)
        n_len = np.linalg.norm(n_arr, axis=1, keepdims=True)
        unit_n = np.where(n_len > 1e-15, n_arr / np.maximum(n_len, 1e-15), 0.0)
    else:
        unit_n = np.where(cross_norm[:, None] > 1e-15, cross / np.maximum(cross_norm[:, None], 1e-15), 0.0)

    if patch_types is not None and len(patch_types) == n_faces:
        pt_arr = np.asarray([str(x) for x in patch_types], dtype=object)
    else:
        pt_arr = np.full(n_faces, "wall", dtype=object)

    env: Dict[str, Any] = {
        "normal.x": unit_n[:, 0], "normal.y": unit_n[:, 1], "normal.z": unit_n[:, 2],
        "center.x": centers[:, 0], "center.y": centers[:, 1], "center.z": centers[:, 2],
        "area": areas,
        "patch_type": pt_arr,
    }

    tree = ast.parse(clean_expr, mode="eval")

    def _eval(node: ast.AST) -> Any:
        if isinstance(node, ast.Expression):
            return _eval(node.body)
        if isinstance(node, ast.Constant):
            if isinstance(node.value, (int, float, bool, str)):
                return node.value
            raise ValueError(f"Unsupported constant in spatial_rule_dsl: {node.value!r}")
        if isinstance(node, ast.Name):
            if node.id in env:
                return env[node.id]
            raise ValueError(f"Unknown identifier '{node.id}' in spatial_rule_dsl")
        if isinstance(node, ast.Attribute):
            if isinstance(node.value, ast.Name):
                key = f"{node.value.id}.{node.attr}"
                if key in env:
                    return env[key]
            raise ValueError("Unsupported attribute access in spatial_rule_dsl")
        if isinstance(node, ast.UnaryOp):
            val = _eval(node.operand)
            if isinstance(node.op, ast.USub):
                return -val
            if isinstance(node.op, ast.UAdd):
                return +val
            if isinstance(node.op, ast.Not):
                return np.logical_not(val)
            raise ValueError("Unsupported unary op in spatial_rule_dsl")
        if isinstance(node, ast.BinOp):
            lv, rv = _eval(node.left), _eval(node.right)
            if isinstance(node.op, ast.Add):
                return lv + rv
            if isinstance(node.op, ast.Sub):
                return lv - rv
            if isinstance(node.op, ast.Mult):
                return lv * rv
            if isinstance(node.op, ast.Div):
                return lv / rv
            if isinstance(node.op, ast.BitAnd):
                return np.logical_and(lv, rv)
            if isinstance(node.op, ast.BitOr):
                return np.logical_or(lv, rv)
            raise ValueError("Unsupported binary op in spatial_rule_dsl")
        if isinstance(node, ast.BoolOp):
            res = np.broadcast_to(np.asarray(_eval(node.values[0]), dtype=bool), (n_faces,)).copy()
            for v in node.values[1:]:
                vr = np.asarray(_eval(v), dtype=bool)
                res = np.logical_and(res, vr) if isinstance(node.op, ast.And) else np.logical_or(res, vr)
            return res
        if isinstance(node, ast.Compare):
            left = _eval(node.left)
            acc = np.ones(n_faces, dtype=bool)
            for op, comp in zip(node.ops, node.comparators):
                right = _eval(comp)
                if isinstance(op, ast.Lt):
                    cur = left < right
                elif isinstance(op, ast.LtE):
                    cur = left <= right
                elif isinstance(op, ast.Gt):
                    cur = left > right
                elif isinstance(op, ast.GtE):
                    cur = left >= right
                elif isinstance(op, ast.Eq):
                    cur = left == right
                elif isinstance(op, ast.NotEq):
                    cur = left != right
                else:
                    raise ValueError("Unsupported comparison operator in spatial_rule_dsl")
                acc = np.logical_and(acc, np.asarray(cur, dtype=bool))
                left = right
            return acc
        raise ValueError(f"Unsupported syntax '{type(node).__name__}' in spatial_rule_dsl")

    mask = np.broadcast_to(np.asarray(_eval(tree), dtype=bool), (n_faces,))
    return np.flatnonzero(mask).astype(np.int32)


def normalize_patches_payload(
    patches: Any,
) -> Tuple[Dict[str, str], Dict[str, Dict[str, Any]]]:
    """Accept legacy ``{name: type}`` dict OR rich Paket 3.B.E patch list."""
    simple_map: Dict[str, str] = {}
    rich_meta: Dict[str, Dict[str, Any]] = {}
    if isinstance(patches, dict):
        for pname, val in patches.items():
            if isinstance(val, dict):
                ptype = str(val.get("flow_bc_kind") or val.get("patch_type") or "wall")
                simple_map[str(pname)] = ptype
                rich_meta[str(pname)] = dict(val)
            else:
                simple_map[str(pname)] = str(val)
    elif isinstance(patches, list):
        for item in patches:
            if not isinstance(item, dict):
                continue
            pname = str(item.get("patch_name") or item.get("name") or "wall")
            ptype = str(item.get("flow_bc_kind") or item.get("patch_type") or "wall")
            simple_map[pname] = ptype
            rich_meta[pname] = dict(item)
    return simple_map, rich_meta


def format_thermal_patch_bc(meta: Dict[str, Any], default_t: str = "300", is_solid: bool = False) -> Optional[str]:
    """Format an OpenFOAM ``0/T`` boundary entry from Paket 3.B.E thermal/shell metadata."""
    mode = str(meta.get("thermal_bc_mode") or "").strip()
    if not mode:
        return None
    tp = meta.get("thermal_params") if isinstance(meta.get("thermal_params"), dict) else {}
    sc = meta.get("shell_conduction") if isinstance(meta.get("shell_conduction"), dict) else {}
    m_low = mode.lower()

    if m_low == "temperature":
        tw = float(tp.get("wall_temp_k", meta.get("wall_temp_k", default_t)))
        return f"        type            fixedValue;\n        value           uniform {tw:g};"

    if m_low == "heat flux":
        q = float(tp.get("heat_flux_w_m2", meta.get("heat_flux_w_m2", 0.0)))
        lines = [
            "        type            externalWallHeatFluxTemperature;",
            "        mode            flux;",
            f"        q               uniform {q:g};",
            "        kappaMethod     " + ("solidThermo;" if is_solid else "fluidThermo;"),
            f"        value           uniform {default_t};",
        ]
        _append_shell_layers(lines, sc, tp)
        return "\n".join(lines)

    if m_low in ("convective heat transfer", "radiation", "mixed"):
        h = float(tp.get("h_conv_w_m2k", 10.0)) if m_low != "radiation" else 0.0
        ta = float(tp.get("t_free_stream_k", tp.get("t_ext_rad_k", default_t)))
        if m_low == "radiation":
            ta = float(tp.get("t_ext_rad_k", default_t))
        lines = [
            "        type            externalWallHeatFluxTemperature;",
            "        mode            coefficient;",
            f"        h               uniform {h:g};",
            f"        Ta              uniform {ta:g};",
            "        kappaMethod     " + ("solidThermo;" if is_solid else "fluidThermo;"),
            f"        value           uniform {default_t};",
        ]
        if m_low in ("radiation", "mixed"):
            em = float(tp.get("ext_emissivity", 0.85))
            lines.append(f"        emissivity      {em:g};")
        _append_shell_layers(lines, sc, tp)
        return "\n".join(lines)

    if "coupled" in m_low or "system coupling" in m_low:
        lines = [
            "        type            compressible::turbulentTemperatureCoupledBaffleMixed;",
            f"        value           uniform {default_t};",
            "        Tnbr            T;",
            "        kappaMethod     " + ("solidThermo;" if is_solid else "fluidThermo;"),
        ]
        _append_shell_layers(lines, sc, tp)
        return "\n".join(lines)

    return None


def _append_shell_layers(lines: List[str], sc: Dict[str, Any], tp: Dict[str, Any]) -> None:
    if sc.get("enabled"):
        layers = max(1, int(sc.get("layers", 1)))
        th = float(sc.get("thickness_m", 0.001)) / float(layers)
        k_val = float(sc.get("k_wm_k", 16.27))
        t_str = " ".join(f"{th:g}" for _ in range(layers))
        k_str = " ".join(f"{k_val:g}" for _ in range(layers))
        lines.append(f"        thicknessLayers ({t_str});")
        lines.append(f"        kappaLayers     ({k_str});")
        q_gen = float(sc.get("internal_heat_gen_w_m3", 0.0))
        if abs(q_gen) > 0.0:
            lines.append(f"        // shell internal_heat_gen_w_m3 = {q_gen:g}")
    else:
        r_c = float(tp.get("r_contact_m2kw", 0.0))
        if r_c > 0.0:
            lines.append(f"        thicknessLayers ({r_c:g});")
            lines.append("        kappaLayers     (1);")


def map_div_scheme(name: str, is_steady: bool, is_vector: bool = False) -> str:
    prefix = "bounded " if is_steady else ""
    key = str(name).strip().lower()
    if "first order" in key:
        return f"{prefix}Gauss upwind"
    if "muscl" in key:
        return f"{prefix}Gauss MUSCL"
    if "quick" in key:
        return f"{prefix}Gauss QUICK"
    if "limitedlinear" in key:
        return f"{prefix}Gauss limitedLinearV 1" if is_vector else f"{prefix}Gauss limitedLinear 1"
    return f"{prefix}Gauss linearUpwind grad(U)" if is_vector else f"{prefix}Gauss linearUpwind default"


def map_time_scheme(name: str, is_steady: bool) -> str:
    key = str(name).strip().lower()
    if "steady" in key or (is_steady and not key):
        return "steadyState"
    if "bdf2" in key or "backward" in key:
        return "backward"
    if "crank" in key:
        return "CrankNicolson 0.9"
    return "Euler"


def build_numerics_fv_schemes_body(numerics: Dict[str, Any], is_steady: bool) -> Tuple[str, str, str]:
    ddt = map_time_scheme(numerics.get("time_scheme", "steadyState" if is_steady else "Euler (BDF1)"), is_steady)
    grad = str(numerics.get("grad_scheme", "Gauss linear"))
    if grad == "Gauss linear" and is_steady:
        grad_block = "    default         Gauss linear;\n    grad(U)         cellLimited Gauss linear 1;"
    else:
        grad_block = f"    default         {grad};\n    grad(U)         {grad};"
    div_u = map_div_scheme(numerics.get("div_u_scheme", "Second Order Upwind"), is_steady, is_vector=True)
    div_t = map_div_scheme(numerics.get("div_t_scheme", "Second Order Upwind"), is_steady, is_vector=False)
    div_turb = map_div_scheme(numerics.get("div_turb_scheme", "First Order Upwind"), is_steady, is_vector=False)
    div_block = (
        "    default         none;\n"
        f"    div(phi,U)      {div_u};\n"
        f"    div(phi,K)      {div_t};\n"
        f"    div(phi,h)      {div_t};\n"
        f"    div(phi,e)      {div_t};\n"
        f"    div(phi,k)      {div_turb};\n"
        f"    div(phi,omega)  {div_turb};\n"
        f"    div(phi,epsilon) {div_turb};\n"
        "    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;\n"
        "    div((nuEff*dev2(T(grad(U))))) Gauss linear;"
    )
    return ddt, grad_block, div_block


def _write_openfoam_ascii_field(
    path: Path, class_name: str, obj_name: str, dims: str,
    values: np.ndarray, patch_names: Sequence[str], is_vector: bool,
) -> None:
    arr = np.asarray(values, dtype=np.float64)
    n = arr.shape[0]
    if is_vector:
        val_lines = "\n".join(f"({r[0]:.8g} {r[1]:.8g} {r[2]:.8g})" for r in arr)
        list_type = "vector"
    else:
        val_lines = "\n".join(f"{float(v):.8g}" for v in arr.ravel())
        list_type = "scalar"
    bnd = "\n".join(f"    {pn}\n    {{\n        type            zeroGradient;\n    }}" for pn in patch_names)
    text = (
        "FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
        f"    class       {class_name};\n    location    \"{path.parent.name}\";\n    object      {obj_name};\n}}\n\n"
        f"dimensions      {dims};\n\n"
        f"internalField   nonuniform List<{list_type}>\n{n}\n(\n{val_lines}\n);\n\n"
        f"boundaryField\n{{\n{bnd}\n}}\n"
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def write_native_results_to_openfoam(
    case_dir: Path,
    time_dir: str,
    u_field: Optional[np.ndarray],
    p_field: Optional[np.ndarray],
    t_field: Optional[np.ndarray],
    patch_names: Sequence[str],
    is_compressible: bool = False,
) -> List[str]:
    """Persist converged native C++20 fields into ``case_dir/<time_dir>/{U,p,T}``."""
    out_dir = Path(case_dir) / str(time_dir)
    written: List[str] = []
    if u_field is not None and len(u_field) > 0:
        u_arr = np.asarray(u_field, dtype=np.float64).reshape(-1, 3)
        _write_openfoam_ascii_field(out_dir / "U", "volVectorField", "U", "[0 1 -1 0 0 0 0]", u_arr, patch_names, True)
        written.append("U")
    if p_field is not None and len(p_field) > 0:
        p_dims = "[1 -1 -2 0 0 0 0]" if is_compressible else "[0 2 -2 0 0 0 0]"
        _write_openfoam_ascii_field(out_dir / "p", "volScalarField", "p", p_dims, np.asarray(p_field).ravel(), patch_names, False)
        written.append("p")
    if t_field is not None and len(t_field) > 0:
        _write_openfoam_ascii_field(out_dir / "T", "volScalarField", "T", "[0 0 0 1 0 0 0]", np.asarray(t_field).ravel(), patch_names, False)
        written.append("T")
    return written


def sanitize_material_slug(name: str) -> str:
    slug = re.sub(r"[^a-zA-Z0-9_-]+", "_", str(name).strip().lower()).strip("_")
    return slug or "custom_material"
