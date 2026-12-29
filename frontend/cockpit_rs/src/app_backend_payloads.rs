//! Pure JSON payload builders converting `CockpitState` into backend IPC v0.3.1 requests.

use std::path::Path;

use serde_json::{json, Map, Value};

use crate::state::{CockpitState, ParamValue};

const THERMAL_PARAM_KEYS: &[&str] = &[
    "heat_flux_w_m2",
    "wall_temp_k",
    "h_conv_w_m2k",
    "t_free_stream_k",
    "ext_emissivity",
    "t_ext_rad_k",
    "r_contact_m2kw",
];

fn param_value_to_json(v: &ParamValue) -> Value {
    match v {
        ParamValue::Float(x) => json!(x),
        ParamValue::Bool(b) => Value::Bool(*b),
        ParamValue::Text(s) => Value::String(s.clone()),
    }
}

fn map_patch_bc_type(bc_type: &str) -> &'static str {
    let l = bc_type.to_ascii_lowercase();
    if l.contains("inlet") { "velocity_inlet" }
    else if l.contains("outlet") { "pressure_outlet" }
    else if l.contains("sym") { "symmetry" }
    else { "wall" }
}

fn snap_farfield_mult(value: f32, snap_quarter_l: bool) -> f64 {
    let clamped = value.max(0.0_f32);
    f64::from(if snap_quarter_l { (clamped * 4.0_f32).round() * 0.25_f32 } else { clamped })
}

/// Serializes active physics blocks into `module_configs` keyed by `module_id`.
pub fn build_module_configs_json(state: &CockpitState) -> Value {
    let mut modules = Map::new();
    for block in &state.active_blocks {
        let params: Map<String, Value> = block
            .values
            .iter()
            .map(|(k, v)| (k.clone(), param_value_to_json(v)))
            .collect();
        modules.insert(
            block.module_id.clone(),
            json!({
                "variant": block.variant,
                "enabled": true,
                "parameters": Value::Object(params),
            }),
        );
    }
    Value::Object(modules)
}

/// Extracts a flat JSON parameter object for an active module (e.g. `"Numerics"`).
pub fn extract_module_params_json(state: &CockpitState, module_id: &str) -> Option<Value> {
    let block = state.active_blocks.iter().find(|b| b.module_id == module_id)?;
    let params: Map<String, Value> = block
        .values
        .iter()
        .map(|(k, v)| (k.clone(), param_value_to_json(v)))
        .collect();
    Some(Value::Object(params))
}

fn global_energy_thermal_defaults(state: &CockpitState) -> (Value, Map<String, Value>, Value) {
    let Some(b) = state.active_blocks.iter().find(|b| b.module_id == "Energy") else {
        return (Value::Null, Map::new(), Value::Null);
    };
    let mode = match b.values.get("thermal_bc_mode") {
        Some(ParamValue::Text(s)) => Value::String(s.clone()),
        _ => Value::Null,
    };
    let mut tp = Map::new();
    for &k in THERMAL_PARAM_KEYS {
        if let Some(v) = b.values.get(k) { tp.insert(k.to_string(), param_value_to_json(v)); }
    }
    let enabled = matches!(b.values.get("shell_conduction_enabled"), Some(ParamValue::Bool(true)));
    let shell = if enabled {
        let mut s = Map::from_iter([("enabled".into(), Value::Bool(true))]);
        for (src, dst) in [("shell_thickness_m", "thickness_m"), ("shell_layers", "layers"), ("shell_k_wm_k", "k_wm_k")] {
            if let Some(v) = b.values.get(src) { s.insert(dst.into(), param_value_to_json(v)); }
        }
        Value::Object(s)
    } else { json!({ "enabled": false }) };
    (mode, tp, shell)
}

/// Builds the rich v0.3.1 patch specification array with per-patch BC isolation and DSL rules.
pub fn build_rich_patches_json(state: &CockpitState) -> Value {
    let (global_mode, global_params, global_shell) = global_energy_thermal_defaults(state);
    let items: Vec<Value> = state.patches.iter().map(|patch| {
        let store_dsl = state.spatial_rules.rules.iter()
            .find(|r| r.enabled && (r.target_groups.contains(&patch.id) || r.name.eq_ignore_ascii_case(&patch.name)))
            .and_then(|r| r.predicate.as_ref().map(|p| p.to_rhai()).or_else(|| {
                let s = r.rhai_preview.trim();
                (!s.is_empty()).then(|| s.to_string())
            }));
        let bc = state.setup_tree.patch_bcs.get(&patch.id);
        let flow_bc_kind = bc.map(|c| c.flow_bc_kind.as_str()).filter(|s| !s.trim().is_empty()).unwrap_or(patch.bc_type.as_str());
        let patch_type = map_patch_bc_type(flow_bc_kind);
        let (thermal_bc_mode, thermal_params, shell_conduction) = if patch_type != "wall" {
            (Value::Null, Map::new(), Value::Null)
        } else if let Some(c) = bc {
            let mode = if c.thermal_bc_mode.trim().is_empty() { Value::Null } else { Value::String(c.thermal_bc_mode.clone()) };
            let mut tp = Map::new();
            for (k, v) in [
                ("wall_temp_k", c.wall_temp_k), ("heat_flux_w_m2", c.heat_flux_w_m2),
                ("h_conv_w_m2k", c.h_conv_w_m2k), ("t_free_stream_k", c.t_free_stream_k),
                ("ext_emissivity", c.ext_emissivity), ("t_ext_rad_k", c.t_ext_rad_k),
                ("r_contact_m2kw", c.r_contact_m2kw), ("internal_heat_gen_w_m3", c.internal_heat_gen_w_m3),
            ] { tp.insert(k.into(), json!(v)); }
            let shell = if c.shell_conduction_enabled {
                json!({ "enabled": true, "thickness_m": c.shell_thickness_m, "layers": c.shell_layers, "k_wm_k": c.shell_k_wm_k })
            } else { json!({ "enabled": false }) };
            (mode, tp, shell)
        } else {
            (global_mode.clone(), global_params.clone(), global_shell.clone())
        };
        let dsl = bc.and_then(|c| c.spatial_rule_dsl.clone()).filter(|s| !s.trim().is_empty()).or(store_dsl);
        let mut obj = Map::from_iter([
            ("patch_name".into(), Value::String(patch.name.clone())),
            ("patch_type".into(), Value::String(patch_type.to_string())),
            ("flow_bc_kind".into(), Value::String(flow_bc_kind.to_string())),
            ("thermal_bc_mode".into(), thermal_bc_mode),
            ("thermal_params".into(), Value::Object(thermal_params)),
            ("shell_conduction".into(), shell_conduction),
            ("spatial_rule_dsl".into(), dsl.map(Value::String).unwrap_or(Value::Null)),
        ]);
        if let Some(c) = bc {
            if patch_type == "velocity_inlet" { obj.insert("velocity_mag_ms".into(), json!(c.velocity_mag_ms)); }
            if patch_type == "pressure_outlet" || c.gauge_pressure_pa.abs() > 0.0 {
                obj.insert("gauge_pressure_pa".into(), json!(c.gauge_pressure_pa));
            }
        }
        Value::Object(obj)
    }).collect();
    Value::Array(items)
}

/// Builds the Paket 3.G cell zone specification array from `state.setup_tree.cell_zones`.
pub fn build_cell_zones_json(state: &CockpitState) -> Value {
    Value::Array(state.setup_tree.cell_zones.iter().map(|z| json!({
        "name": z.name, "kind": z.kind, "material": z.material,
        "mrf": { "enabled": z.mrf_enabled, "rpm": z.mrf_rpm, "axis": z.mrf_axis, "origin": z.mrf_origin },
        "porous": { "enabled": z.porous_enabled, "darcy_d": z.darcy_d, "forchheimer_f": z.forchheimer_f },
        "heat_source_w_m3": z.heat_source_w_m3, "battery_role": z.battery_role,
    })).collect())
}

/// Builds the Paket 3.G solver initialization payload from `state.setup_tree.init_cfg`.
pub fn build_initialization_json(state: &CockpitState) -> Value {
    let init = &state.setup_tree.init_cfg;
    let region_patches: Vec<Value> = init.region_patches.iter()
        .map(|rp| json!({ "zone_or_register": rp.zone_or_register, "field": rp.field, "value": rp.value }))
        .collect();
    let trimmed = init.warmstart_ip_path.trim();
    let warmstart_ip = if trimmed.is_empty() { Value::Null } else { Value::String(trimmed.to_string()) };
    json!({
        "method": init.method, "ref_zone": init.ref_zone, "init_p_pa": init.init_p_pa,
        "init_u_ms": init.init_u_ms, "init_t_k": init.init_t_k, "init_k": init.init_k,
        "init_omega": init.init_omega, "warmstart_ip_path": warmstart_ip,
        "region_patches": Value::Array(region_patches),
    })
}

/// Builds the Paket 3.G report definition and stopping-criterion array.
pub fn build_report_definitions_json(state: &CockpitState) -> Value {
    Value::Array(state.setup_tree.report_defs.iter().map(|r| json!({
        "name": r.name, "kind": r.kind, "targets": r.targets, "field": r.field, "direction": r.direction,
        "stop_criterion": { "enabled": r.stop_enabled, "std_tol": r.stop_std_tol, "window_iters": r.stop_window_iters },
    })).collect())
}

/// Builds the full `mesh.generate` request payload including inflation and farfield padding.
pub fn build_mesh_generate_params(state: &CockpitState, case_dir: &Path, out_buf: &Path) -> Value {
    let base_cell_size_m = (state.backend.mesh_base_cell_mm * 1.0e-3).max(1.0e-6);
    let ff = &state.gizmos.farfield;
    let lat = snap_farfield_mult(ff.lateral_l, ff.snap_quarter_l);
    let mut params = json!({
        "case_dir": case_dir.to_string_lossy(),
        "base_cell_size_m": base_cell_size_m,
        "domain_mode": state.backend.mesh_domain_mode,
        "output_buffer_path": out_buf.to_string_lossy(),
        "async": false,
        "inflation": {
            "enabled": state.backend.bl_layers > 0,
            "n_layers": state.backend.bl_layers,
            "first_layer_thickness_m": (state.backend.bl_first_layer_um * 1.0e-6).max(1.0e-9),
            "growth_ratio": state.backend.bl_growth_ratio,
        },
        "farfield_padding": {
            "upstream": snap_farfield_mult(ff.upstream_l, ff.snap_quarter_l),
            "downstream": snap_farfield_mult(ff.downstream_l, ff.snap_quarter_l),
            "lateral_y": lat,
            "lateral_z": lat,
        },
    });
    if let Some(obj) = params.as_object_mut() {
        if let Some(gid) = &state.backend.active_geometry_id {
            obj.insert("geometry_id".into(), Value::String(gid.clone()));
        } else if let Some(cad) = &state.backend.active_cad_path {
            obj.insert("cad_path".into(), Value::String(cad.to_string_lossy().into_owned()));
        }
        if !state.backend.refinement_zones.is_empty() {
            let zones: Vec<Value> = state
                .backend
                .refinement_zones
                .iter()
                .map(|z| {
                    let mut m = Map::new();
                    m.insert("target_patch".into(), Value::String(z.target_patch.clone()));
                    m.insert("level".into(), json!(z.level));
                    m.insert("radius_m".into(), json!(z.radius_m));
                    if let Some(sz) = z.size_m {
                        m.insert("size_m".into(), json!(sz));
                    }
                    Value::Object(m)
                })
                .collect();
            obj.insert("refinement_zones".into(), Value::Array(zones));
        }
    }
    params
}

/// Maps backend OpenFOAM field names to canonical viewport `ScalarFieldId` presets.
pub fn field_id_from_name(name: &str) -> Option<crate::state::post_state::ScalarFieldId> {
    use crate::state::post_state::ScalarFieldId as F;
    match name {
        "T" | "Temperature" => Some(F::Temperature),
        "p" | "p_rgh" | "Pressure" => Some(F::Pressure),
        "U" | "VelocityMag" => Some(F::VelocityMag),
        "Cp" => Some(F::Cp),
        "yPlus" | "y+" => Some(F::YPlus),
        "Q_criterion" | "Q" => Some(F::QCriterion),
        _ => None,
    }
}

/// Returns `(rho [kg/m^3], nu [m^2/s])` for the selected fluid material (air fallback).
pub fn fluid_rho_nu(state: &CockpitState) -> (f64, f64) {
    if let Some(m) = state.materials.iter().find(|m| m.name == state.selected_fluid_material) {
        let rho = m.density.max(1e-6);
        (rho, (m.viscosity.unwrap_or(1.825e-5).max(1e-12) / rho).max(1e-9))
    } else {
        (1.225, 1.5e-5)
    }
}

/// Extracts scalar magnitudes from a JSON array/number payload (vectors become L2 norms).
pub fn extract_field_scalars(val: &Value) -> Vec<f32> {
    match val {
        Value::Array(items) => items
            .iter()
            .map(|e| match e {
                Value::Number(n) => n.as_f64().unwrap_or(f64::NAN) as f32,
                Value::Array(c) => c.iter().filter_map(|x| x.as_f64()).map(|x| x * x).sum::<f64>().sqrt() as f32,
                _ => f32::NAN,
            })
            .collect(),
        Value::Number(n) => vec![n.as_f64().unwrap_or(f64::NAN) as f32],
        _ => Vec::new(),
    }
}

/// Averages cell scalars to vertices, updates colormap/range, and marks viewport dirty.
pub fn apply_cell_scalars_to_post(
    state: &mut CockpitState,
    cell_scalars: Vec<f32>,
    colormap: Option<crate::render::colormaps::ColormapId>,
    zero_lock: bool,
    real_meta: Option<(String, Option<crate::state::post_state::ScalarFieldId>)>,
) {
    let (n_verts, n_tris) = (state.surface.positions_f64.len(), cell_scalars.len().min(state.surface.indices.len() / 3));
    let (mut vert_sum, mut vert_cnt) = (vec![0.0_f64; n_verts], vec![0u32; n_verts]);
    let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
    for (t, &v) in cell_scalars.iter().enumerate() {
        if v.is_finite() { lo = lo.min(v); hi = hi.max(v); }
        if t < n_tris && v.is_finite() {
            for k in 0..3 {
                let vi = state.surface.indices[t * 3 + k] as usize;
                if vi < n_verts { vert_sum[vi] += f64::from(v); vert_cnt[vi] += 1; }
            }
        }
    }
    let vertex_scalars = vert_sum.into_iter().zip(vert_cnt)
        .map(|(s, c)| if c > 0 { (s / f64::from(c)) as f32 } else { 0.0_f32 }).collect();
    if !lo.is_finite() || !hi.is_finite() { lo = 0.0; hi = 1.0; }
    else if (hi - lo).abs() < 1.0e-6 { hi = lo + 1.0; }
    if zero_lock { let lim = lo.abs().max(hi.abs()).max(1.0e-6); lo = -lim; hi = lim; }
    if let Some(cmap) = colormap { state.post.colormap = cmap; }
    state.post.zero_lock = zero_lock; state.post.flat_per_cell = true;
    if let Some((nm, id)) = real_meta {
        state.post.set_real_field(nm, id, vertex_scalars, cell_scalars, lo, hi);
    } else {
        state.post.min_val = lo; state.post.max_val = hi; state.post.auto_range = false;
        state.post.cell_scalars = cell_scalars; state.post.vertex_scalars = vertex_scalars;
    }
    state.shading = crate::state::ShadingMode::UnlitScientific;
    state.sci_lut_dirty = true; state.custom_field_upload_pending = true;
    state.previz_dirty = true; state.viewport_dirty = true;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builds_module_configs_and_flat_params() {
        let mut state = CockpitState::default();
        state.add_block_by_id("Numerics");
        let configs = build_module_configs_json(&state);
        assert!(configs.get("Viscous").is_some());
        assert_eq!(configs["Viscous"]["enabled"], Value::Bool(true));
        assert_eq!(configs["Viscous"]["variant"], json!("k-omega SST"));
        assert!(configs["Viscous"]["parameters"].is_object());
        let num = extract_module_params_json(&state, "Numerics").expect("numerics active");
        assert!(num.get("urf_p").is_some());
        assert!(extract_module_params_json(&state, "NonExistent").is_none());
    }

    #[test]
    fn builds_rich_patches_with_per_patch_bc_isolation() {
        use crate::state::PatchEntry;

        let mut state = CockpitState::default();
        if let Some(e) = state.active_blocks.iter_mut().find(|b| b.module_id == "Energy") {
            e.values.insert("thermal_bc_mode".into(), ParamValue::Text("HeatFlux".into()));
            e.values.insert("shell_conduction_enabled".into(), ParamValue::Bool(true));
        }
        state.patches = vec![
            PatchEntry { id: 10, name: "inlet_main".into(), bc_type: "Velocity Inlet".into(), visible: true, triangle_count: 10 },
            PatchEntry { id: 20, name: "hot_wall".into(), bc_type: "No-Slip Wall".into(), visible: true, triangle_count: 20 },
            PatchEntry { id: 30, name: "fallback_wall".into(), bc_type: "No-Slip Wall".into(), visible: true, triangle_count: 15 },
            PatchEntry { id: 40, name: "outlet_main".into(), bc_type: "Pressure Outlet".into(), visible: true, triangle_count: 12 },
        ];
        state.setup_tree.sync_patch_bcs(&state.patches);
        state.setup_tree.patch_bcs.remove(&30);
        state.setup_tree.patch_bcs.remove(&40);
        let inlet_cfg = state.setup_tree.patch_bcs.get_mut(&10).unwrap();
        inlet_cfg.velocity_mag_ms = 22.5;
        let wall_cfg = state.setup_tree.patch_bcs.get_mut(&20).unwrap();
        wall_cfg.thermal_bc_mode = "Mixed".into();
        wall_cfg.wall_temp_k = 410.0;
        wall_cfg.shell_conduction_enabled = true;
        wall_cfg.shell_thickness_m = 0.002;
        wall_cfg.shell_layers = 3;
        wall_cfg.shell_k_wm_k = 167.0;
        wall_cfg.spatial_rule_dsl = Some("x > 0.05".into());

        let patches = build_rich_patches_json(&state);
        let arr = patches.as_array().expect("patch array");
        assert_eq!(arr.len(), 4);
        assert_eq!(arr[0]["patch_type"], json!("velocity_inlet"));
        assert_eq!(arr[0]["velocity_mag_ms"], json!(22.5));
        assert!(arr[0]["thermal_bc_mode"].is_null());
        assert!(arr[0]["shell_conduction"].is_null());
        assert!(arr[0]["thermal_params"].as_object().unwrap().is_empty());
        assert_eq!(arr[1]["patch_type"], json!("wall"));
        assert_eq!(arr[1]["thermal_bc_mode"], json!("Mixed"));
        assert_eq!(arr[1]["thermal_params"]["wall_temp_k"], json!(410.0));
        assert_eq!(arr[1]["shell_conduction"]["enabled"], Value::Bool(true));
        assert_eq!(arr[1]["shell_conduction"]["layers"], json!(3));
        assert_eq!(arr[1]["spatial_rule_dsl"], json!("x > 0.05"));
        assert_eq!(arr[2]["thermal_bc_mode"], json!("HeatFlux"));
        assert_eq!(arr[2]["shell_conduction"]["enabled"], Value::Bool(true));
        assert_eq!(arr[3]["patch_type"], json!("pressure_outlet"));
        assert!(arr[3]["thermal_bc_mode"].is_null());
    }

    #[test]
    fn builds_paket_3g_cell_zones_init_and_report_defs() {
        use crate::state::setup_tree::RegionPatchRule;

        let mut state = CockpitState::default();
        state.setup_tree.cell_zones[0].mrf_enabled = true;
        state.setup_tree.cell_zones[0].mrf_rpm = 1800.0;
        state.setup_tree.cell_zones[1].heat_source_w_m3 = 5.0e5;
        state.setup_tree.init_cfg.warmstart_ip_path = "run0/warm.ip".into();
        state.setup_tree.init_cfg.region_patches.push(RegionPatchRule {
            zone_or_register: "solid_blade".into(),
            field: "T".into(),
            value: 520.0,
        });

        let zones = build_cell_zones_json(&state);
        let zarr = zones.as_array().expect("cell zones array");
        assert_eq!(zarr.len(), 2);
        assert_eq!(zarr[0]["mrf"]["enabled"], Value::Bool(true));
        assert_eq!(zarr[0]["mrf"]["rpm"], json!(1800.0));
        assert_eq!(zarr[0]["porous"]["enabled"], Value::Bool(false));
        assert_eq!(zarr[1]["heat_source_w_m3"], json!(5.0e5));

        let init = build_initialization_json(&state);
        assert_eq!(init["method"], json!("hybrid"));
        assert_eq!(init["warmstart_ip_path"], json!("run0/warm.ip"));
        assert_eq!(init["region_patches"][0]["zone_or_register"], json!("solid_blade"));
        assert_eq!(init["region_patches"][0]["value"], json!(520.0));

        let reps = build_report_definitions_json(&state);
        let rarr = reps.as_array().expect("report defs array");
        assert_eq!(rarr.len(), 3);
        assert_eq!(rarr[0]["name"], json!("report-cd"));
        assert_eq!(rarr[0]["stop_criterion"]["enabled"], Value::Bool(true));
        assert_eq!(rarr[0]["stop_criterion"]["window_iters"], json!(50));
    }

    #[test]
    fn builds_mesh_generate_params_with_inflation_and_farfield() {
        let mut state = CockpitState::default();
        state.backend.active_geometry_id = Some("geo_1234".into());
        state.backend.bl_layers = 6;
        state.backend.bl_first_layer_um = 20.0;
        let out = build_mesh_generate_params(&state, Path::new("/tmp/case"), Path::new("/tmp/m.cfdmsh02"));
        assert_eq!(out["geometry_id"], json!("geo_1234"));
        assert_eq!(out["async"], Value::Bool(false));
        assert_eq!(out["inflation"]["enabled"], Value::Bool(true));
        assert_eq!(out["inflation"]["n_layers"], json!(6));
        assert!((out["inflation"]["first_layer_thickness_m"].as_f64().unwrap() - 20.0e-6).abs() < 1e-12);
        assert!((out["farfield_padding"]["upstream"].as_f64().unwrap() - 1.5).abs() < 1e-9);
        assert!((out["farfield_padding"]["downstream"].as_f64().unwrap() - 2.5).abs() < 1e-9);
        assert!((out["farfield_padding"]["lateral_y"].as_f64().unwrap() - 1.25).abs() < 1e-9);
        assert!((out["farfield_padding"]["lateral_z"].as_f64().unwrap() - 1.25).abs() < 1e-9);
        assert!(out.get("refinement_zones").is_none());
    }

    #[test]
    fn build_mesh_generate_params_with_refinement_zones() {
        use crate::state::backend_session::RefinementZoneSpec;

        let mut state = CockpitState::default();
        state.backend.refinement_zones.push(RefinementZoneSpec {
            target_patch: "blade_wall".into(),
            level: 4,
            radius_m: 0.025,
            size_m: Some(0.002),
        });
        state.backend.refinement_zones.push(RefinementZoneSpec {
            target_patch: "inlet".into(),
            level: 2,
            radius_m: 0.05,
            size_m: None,
        });
        let out = build_mesh_generate_params(&state, Path::new("/tmp/case"), Path::new("/tmp/m.cfdmsh02"));
        let zones = out["refinement_zones"].as_array().expect("refinement_zones array");
        assert_eq!(zones.len(), 2);
        assert_eq!(zones[0]["target_patch"], json!("blade_wall"));
        assert_eq!(zones[0]["level"], json!(4));
        assert!((zones[0]["radius_m"].as_f64().unwrap() - 0.025).abs() < 1e-12);
        assert!((zones[0]["size_m"].as_f64().unwrap() - 0.002).abs() < 1e-12);
        assert_eq!(zones[1]["target_patch"], json!("inlet"));
        assert_eq!(zones[1]["level"], json!(2));
        assert!(zones[1].get("size_m").is_none());
    }
}
