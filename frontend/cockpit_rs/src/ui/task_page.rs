//! Context-sensitive Task Page inspector docked beside or below the Simulation Outline Tree.

use std::collections::BTreeMap;

use egui::{Color32, CornerRadius, Margin, RichText, Stroke};

use crate::ipc::{ModuleSchema, ParameterSchema};
use crate::state::backend_session::{BackendAction, RefinementZoneSpec, SolverExecMode};
use crate::state::physics_catalog;
use crate::state::setup_tree::{PatchBcConfig, TaskPageDockMode, TreeNodeId};
use crate::state::{ActivePhysicsBlock, CockpitState, ParamValue, WorkspaceTab};
use crate::ui::hover_explainer::HoverExplainerState;
use crate::ui::theme::{current_tokens, ThemeTokens};

const SST_CONSTANTS: &[(&str, &str, f64, f64, f64, &str)] = &[
    ("alpha_star_inf", "Alpha*_inf", 1.0, 0.01, 5.0, "viscous_sst"),
    ("alpha_inf", "Alpha_inf", 0.52, 0.01, 5.0, "viscous_sst"),
    ("beta_star_inf", "Beta*_inf", 0.09, 0.001, 1.0, "viscous_sst"),
    ("a1", "a1 (SST Limiter)", 0.31, 0.01, 2.0, "sst_a1"),
    ("beta_i_inner", "Beta_i (Inner)", 0.075, 0.001, 1.0, "sst_beta_i"),
    ("beta_i_outer", "Beta_i (Outer)", 0.0828, 0.001, 1.0, "sst_beta_i"),
    ("tke_inner_prandtl", "TKE Pr (Inner)", 1.176, 0.1, 10.0, "viscous_sst"),
    ("tke_outer_prandtl", "TKE Pr (Outer)", 1.0, 0.1, 10.0, "viscous_sst"),
    ("sdr_inner_prandtl", "SDR Pr (Inner)", 2.0, 0.1, 10.0, "viscous_sst"),
    ("sdr_outer_prandtl", "SDR Pr (Outer)", 1.168, 0.1, 10.0, "viscous_sst"),
    ("energy_prandtl", "Energy Pr_t", 0.85, 0.1, 5.0, "sst_prt"),
    ("wall_prandtl", "Wall Pr_t", 0.85, 0.1, 5.0, "sst_prt"),
    ("prod_limiter_clip", "Prod Limiter", 10.0, 1.0, 100.0, "viscous_sst"),
];

pub fn effective_dock_mode(ctx: &egui::Context, state: &CockpitState) -> TaskPageDockMode {
    if state.setup_tree.dock_mode_user_override { state.setup_tree.dock_mode }
    else if ctx.screen_rect().width() >= 1400.0 { TaskPageDockMode::SideBySide }
    else { TaskPageDockMode::Stacked }
}

pub fn draw_task_page_panel(ctx: &egui::Context, state: &mut CockpitState, hover: &mut HoverExplainerState) {
    if state.zen_mode
        || state.setup_tree.details_collapsed
        || !matches!(state.tab, WorkspaceTab::Setup | WorkspaceTab::Solve)
        || effective_dock_mode(ctx, state) != TaskPageDockMode::SideBySide
    {
        return;
    }
    let t = current_tokens(ctx);
    egui::SidePanel::left("cfd_task_page_panel").resizable(true).default_width(375.0).width_range(290.0..=480.0)
        .frame(egui::Frame::new().fill(t.panel).stroke(Stroke::new(1.0_f32, t.hairline)).inner_margin(Margin::same(8)))
        .show(ctx, |ui| draw_task_page_contents(ui, state, hover));
}

pub fn draw_task_page_contents(ui: &mut egui::Ui, state: &mut CockpitState, hover: &mut HoverExplainerState) {
    let t = current_tokens(ui.ctx());
    let selected = state.setup_tree.selected.clone();
    draw_header(ui, state, &t, &selected);
    rule(ui, t.hairline);
    let body_h = (ui.available_height() - 34.0).max(60.0);
    egui::ScrollArea::vertical().id_salt("cfd_task_page_body").max_height(body_h).auto_shrink([false, false]).show(ui, |ui| {
        match selected.clone() {
            TreeNodeId::PatchBc(pid) => crate::ui::task_page_bc::draw_patch_bc_task_page(ui, state, hover, pid),
            TreeNodeId::CellZone(ref zn) => crate::ui::task_page_bc::draw_cell_zone_task_page(ui, state, hover, zn),
            node @ (TreeNodeId::SolMethods | TreeNodeId::SolControls | TreeNodeId::SolReportDefs
                | TreeNodeId::SolMonitors | TreeNodeId::SolCellRegisters | TreeNodeId::SolInit
                | TreeNodeId::SolActivities | TreeNodeId::SolRun) => {
                crate::ui::task_page_solution::draw_solution_task_page(ui, state, hover, &node);
            }
            TreeNodeId::Model(ref mod_id) => draw_model_page(ui, state, hover, mod_id),
            TreeNodeId::GeometryBodies => draw_geometry_page(ui, state, &t),
            TreeNodeId::NamedSelections => draw_named_selections_page(ui, state, &t),
            TreeNodeId::CoordSystems => draw_coord_systems_page(ui, state, &t),
            TreeNodeId::MeshGlobal => draw_mesh_global_page(ui, state, &t),
            TreeNodeId::MeshInflation => draw_mesh_inflation_page(ui, state, &t),
            TreeNodeId::MeshRefinementZones => draw_mesh_refinement_page(ui, state, &t),
            TreeNodeId::MeshQuality => draw_mesh_quality_page(ui, state, &t),
            TreeNodeId::SetupGeneral => draw_setup_general_page(ui, state, &t),
            TreeNodeId::MaterialsOverview => draw_materials_page(ui, state, &t),
            TreeNodeId::MeshInterfaces => draw_mesh_interfaces_page(ui, state, &t),
            TreeNodeId::DynamicMesh => draw_dynamic_mesh_page(ui, state, &t),
            TreeNodeId::OperatingConditions => draw_operating_page(ui, state, &t),
            TreeNodeId::NamedExpressions => draw_named_expressions_page(ui, state),
            TreeNodeId::ResSurfaces | TreeNodeId::ResGraphics | TreeNodeId::ResPlots | TreeNodeId::ResReports => {
                ui.label(RichText::new(format!("{} opens in the Post workspace.", selected.title())).size(10.5).color(t.text_muted));
                ui.add_space(6.0);
                if ui.button("Open Post Workspace").clicked() { state.set_tab(WorkspaceTab::Post); }
            }
        }
    });
    rule(ui, t.hairline);
    draw_footer(ui, state, &t, &selected);
}

pub fn draw_param_pin(ui: &mut egui::Ui, state: &mut CockpitState, id: &str, label: &str, unit: &str, val: f64) {
    let t = current_tokens(ui.ctx());
    let bound = state.setup_tree.is_param_bound(id);
    let fill = if bound { tint(t.info_col, 56) } else { Color32::TRANSPARENT };
    let stroke = Stroke::new(1.0_f32, if bound { t.info_col } else { t.hairline });
    let txt = if bound { RichText::new("P").monospace().strong().size(8.8).color(t.info_col) }
        else { RichText::new("P").monospace().size(8.8).color(t.text_muted) };
    if ui.add_sized([18.0, 16.0], egui::Button::new(txt).fill(fill).stroke(stroke).corner_radius(CornerRadius::same(2)))
        .on_hover_text("Bind/unbind parameter for Param & Opt / DOE").clicked()
    {
        state.setup_tree.toggle_param_binding(id, label, unit, val);
    }
}

fn draw_header(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens, selected: &TreeNodeId) {
    let title = match selected {
        TreeNodeId::PatchBc(pid) => state.patches.iter().find(|p| p.id == *pid)
            .map(|p| format!("BC: {}", p.name)).unwrap_or_else(|| selected.title()),
        _ => selected.title(),
    };
    let (badge_lbl, badge_col) = support_badge(state, t, selected);
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 5.0;
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if btn(ui, "x", t.text_primary, t.elevated, t.hairline, false).on_hover_text("Collapse Task Page").clicked() { state.setup_tree.details_collapsed = true; }
            if let TreeNodeId::Model(id) = selected {
                if btn(ui, "Expand ->", t.text_primary, t.active_pill, t.active_border, false).clicked() {
                    state.config_modal_module_id = Some(if id == "Solidification" { "Energy" } else { id.as_str() }.into());
                }
            }
            egui::Frame::new().fill(tint(badge_col, 32)).stroke(Stroke::new(1.0_f32, badge_col))
                .corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(4, 1))
                .show(ui, |ui| ui.label(RichText::new(badge_lbl).monospace().strong().size(8.0).color(badge_col)));
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.add(egui::Label::new(RichText::new(title).strong().size(11.8).color(t.text_primary)).truncate());
            });
        });
    });
}

fn draw_footer(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens, selected: &TreeNodeId) {
    ui.horizontal(|ui| {
        let (lbl, col) = if state.setup_tree.dirty { ("Modified", t.warn_col) } else { ("Synced", t.text_muted) };
        ui.label(RichText::new(lbl).monospace().size(9.0).color(col));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if btn(ui, "Apply", t.primary_cta_fg, t.primary_cta, Color32::TRANSPARENT, true).clicked() {
                state.setup_tree.dirty = false; state.viewport_dirty = true; state.previz_dirty = true;
                state.sync_graph(); state.last_status_msg = format!("Applied settings for {}", selected.title());
            }
            if btn(ui, "Revert", t.text_primary, t.active_pill, t.hairline, false)
                .on_hover_text("Edits apply live; use Reset Defaults or reload project to revert.").clicked()
            { state.last_status_msg = "Revert note: edits are live; use Reset Defaults or reload project.".into(); }
            if btn(ui, "Reset Defaults", t.text_muted, t.elevated, t.hairline, false).clicked() { reset_node_defaults(state, selected); }
        });
    });
}

fn draw_model_page(ui: &mut egui::Ui, state: &mut CockpitState, hover: &mut HoverExplainerState, mod_id: &str) {
    let t = current_tokens(ui.ctx());
    if mod_id.eq_ignore_ascii_case("Viscous") { draw_viscous_two_col(ui, state, hover, &t); return; }
    let is_solid = mod_id == "Solidification";
    let schema_id = if is_solid { "Energy" } else { mod_id };
    let Some(sc) = state.schema_catalog.iter().find(|s| s.module_id == schema_id).cloned()
        .or_else(|| physics_catalog::build_fallback_schemas().into_iter().find(|s| s.module_id == schema_id))
    else {
        ui.label(RichText::new(format!("No schema found for module {mod_id}.")).size(10.2).color(t.text_muted));
        return;
    };

    let block_idx = state.active_blocks.iter().position(|b| b.module_id == schema_id);
    if is_solid {
        let Some(idx) = block_idx else {
            let r = ui.button("Enable Energy + Solidification");
            hover.hover_key("Solidification", &r);
            if r.clicked() {
                state.add_block_by_id("Energy");
                if let Some(en) = state.active_blocks.iter_mut().find(|b| b.module_id == "Energy") { en.values.insert("solidification_enabled".into(), ParamValue::Bool(true)); }
                state.setup_tree.dirty = true;
            }
            return;
        };
        let mut en = matches!(state.active_blocks[idx].values.get("solidification_enabled"), Some(ParamValue::Bool(true)));
        let r = ui.checkbox(&mut en, "Enable Solidification / Melting");
        hover.hover_key("Solidification", &r);
        if r.changed() { state.active_blocks[idx].values.insert("solidification_enabled".into(), ParamValue::Bool(en)); state.setup_tree.dirty = true; }
    } else {
        let mut enabled = block_idx.is_some();
        let r = ui.checkbox(&mut enabled, format!("Enable {}", sc.display_name));
        hover.hover_key(mod_id, &r);
        if r.changed() {
            if enabled { state.add_block_by_id(schema_id); } else { state.remove_block_by_id(schema_id); }
            state.setup_tree.dirty = true; return;
        }
        if block_idx.is_none() {
            if !sc.description.is_empty() { ui.label(RichText::new(&sc.description).size(10.0).color(t.text_muted)); }
            return;
        }
    }
    let Some(idx) = block_idx else { return; };
    let mut blk = state.active_blocks[idx].clone();
    physics_catalog::hydrate_block_defaults(&mut blk);
    let mut changed = false;
    if !is_solid && !sc.variants.is_empty() {
        ui.horizontal(|ui| {
            hover.hover_key(mod_id, &ui.label(RichText::new("Model").size(10.0).color(t.text_muted)));
            let prev = blk.variant.clone();
            combo_pick(ui, ("tp_var", schema_id), &mut blk.variant, &sc.variants, ui.available_width().max(110.0));
            changed |= blk.variant != prev;
        });
        ui.add_space(3.0);
    }
    let tabs = collect_tabs(&sc, is_solid);
    let tab_id = egui::Id::new(("tp_mod_tab", mod_id));
    let mut active_tab = ui.data_mut(|d| d.get_temp::<String>(tab_id)).unwrap_or_else(|| tabs[0].clone());
    if !tabs.contains(&active_tab) { active_tab = tabs[0].clone(); }
    if tabs.len() > 1 {
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 3.0;
            for name in &tabs {
                let on = *name == active_tab;
                let (fg, fill, st) = if on { (t.text_primary, t.active_pill, t.active_border) } else { (t.text_muted, Color32::TRANSPARENT, t.hairline) };
                if btn(ui, name, fg, fill, st, false).clicked() { active_tab = name.clone(); }
            }
        });
        ui.data_mut(|d| d.insert_temp(tab_id, active_tab.clone()));
        ui.add_space(3.0);
    }
    for (k, p) in &sc.parameters {
        if p.tab.as_deref().unwrap_or("General") != active_tab || !param_visible(p, &blk.variant, &blk.values) { continue; }
        let Some(val) = blk.values.get_mut(k) else { continue; };
        let unit = p.display_unit_default.as_deref().or(p.unit_si.as_deref()).unwrap_or("-");
        changed |= draw_schema_param_row(ui, state, hover, &t, mod_id, k, p, unit, val, explainer_for_param(mod_id, k));
    }
    if changed { state.active_blocks[idx] = blk; state.setup_tree.dirty = true; state.previz_dirty = true; }
}

fn draw_viscous_two_col(ui: &mut egui::Ui, state: &mut CockpitState, hover: &mut HoverExplainerState, t: &ThemeTokens) {
    let Some(idx) = state.active_blocks.iter().position(|b| b.module_id == "Viscous") else {
        let r = ui.button("Enable Viscous Model (k-omega SST)");
        hover.hover_key("viscous_sst", &r);
        if r.clicked() { state.add_block_by_id("Viscous"); state.setup_tree.dirty = true; }
        return;
    };
    let variants = state.schema_catalog.iter().find(|s| s.module_id == "Viscous")
        .map(|s| s.variants.clone()).filter(|v| !v.is_empty())
        .unwrap_or_else(|| vec!["k-omega SST".into(), "Laminar".into(), "k-epsilon (2 eqn)".into()]);
    let mut blk = state.active_blocks[idx].clone(); physics_catalog::hydrate_block_defaults(&mut blk); let mut changed = false;
    ui.columns(2, |cols| {
        let l = &mut cols[0];
        l.label(RichText::new("Model & Options").strong().size(10.0).color(t.text_muted));
        hover.hover_key("viscous_sst", &l.label(RichText::new("Variant").size(9.5).color(t.text_muted)));
        let prev_v = blk.variant.clone(); combo_pick(l, "tp_visc_var", &mut blk.variant, &variants, l.available_width().max(90.0)); changed |= blk.variant != prev_v;
        l.label(RichText::new("Near-Wall Treatment").size(9.4).color(t.text_muted));
        let nwt = get_text_mut(&mut blk, "near_wall_treatment", "correlation"); let prev_nw = nwt.clone();
        combo_pick_str(l, "tp_visc_nwt", nwt, &["correlation", "lowRe_yPlus1", "enhancedWallTreatment", "standardWallFn", "scalableWallFn"], l.available_width().max(90.0));
        changed |= *nwt != prev_nw;
        for (k, lbl) in [("viscous_work", "Viscous Heating"), ("curvature_correction", "Curvature Corr."), ("corner_flow_correction", "Corner Flow Corr."), ("production_kato_launder", "Kato-Launder Prod."), ("production_limiter", "Production Limiter")] {
            let r = l.checkbox(get_bool_mut(&mut blk, k), RichText::new(lbl).size(9.4)); hover.hover_key("viscous_sst", &r); changed |= r.changed();
        }
        l.label(RichText::new("Transition Model").size(9.4).color(t.text_muted));
        let tr = get_text_mut(&mut blk, "transition_model", "none"); let prev_tr = tr.clone();
        combo_pick_str(l, "tp_visc_trans", tr, &["none", "gamma-ReTheta", "intermittency"], l.available_width().max(90.0)); changed |= *tr != prev_tr;
        changed |= visc_row(l, state, hover, &mut blk, "turbulence_intensity_pct", "Turb. Int.", 5.0, 0.01..=50.0, "%", "viscous_sst");
        changed |= visc_row(l, state, hover, &mut blk, "target_y_plus", "Target y+", 0.9, 0.05..=300.0, "-", "viscous_sst");
        let r = &mut cols[1];
        r.label(RichText::new("SST Model Constants").strong().size(10.0).color(t.text_muted));
        for &(k, lbl, def, lo, hi, ek) in SST_CONSTANTS { changed |= visc_row(r, state, hover, &mut blk, k, lbl, def, lo..=hi, "-", ek); }
    });
    if changed { state.active_blocks[idx] = blk; state.setup_tree.dirty = true; state.previz_dirty = true; }
}

#[allow(clippy::too_many_arguments)]
fn visc_row(ui: &mut egui::Ui, state: &mut CockpitState, hover: &mut HoverExplainerState, blk: &mut ActivePhysicsBlock, key: &str, label: &str, def: f64, range: std::ops::RangeInclusive<f64>, unit: &str, exp_key: &str) -> bool {
    let (t, (lo, hi), val) = (current_tokens(ui.ctx()), (*range.start(), *range.end()), get_float_mut(blk, key, def));
    let mut changed = false;
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 2.0;
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            draw_param_pin(ui, state, &format!("model.Viscous.{key}"), label, unit, *val);
            let dr = ui.add(egui::DragValue::new(val).range(range).speed(((hi - lo) * 0.002).clamp(1e-5, 0.2)).max_decimals(4));
            hover.hover_key(exp_key, &dr); changed |= dr.changed();
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                hover.hover_key(exp_key, &ui.add(egui::Label::new(RichText::new(label).size(9.2).color(t.text_primary)).truncate()));
            });
        });
    });
    changed
}

#[allow(clippy::too_many_arguments)]
fn draw_schema_param_row(ui: &mut egui::Ui, state: &mut CockpitState, hover: &mut HoverExplainerState, t: &ThemeTokens, mod_id: &str, key: &str, p: &ParameterSchema, unit: &str, val: &mut ParamValue, exp_key: &str) -> bool {
    let mut changed = false;
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 3.0;
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            match val {
                ParamValue::Float(f) => {
                    draw_param_pin(ui, state, &format!("model.{mod_id}.{key}"), &p.label, unit, *f);
                    if !unit.is_empty() && unit != "-" { ui.label(RichText::new(unit).monospace().size(8.6).color(t.text_muted)); }
                    let (lo, hi) = (p.min.unwrap_or(-1e12), p.max.unwrap_or(1e12));
                    let dr = if p.param_type == "int" {
                        let mut iv = f.round() as i64;
                        let r = ui.add(egui::DragValue::new(&mut iv).range((lo as i64)..=(hi as i64)));
                        if r.changed() { *f = iv as f64; changed = true; } r
                    } else {
                        let spd = if f.abs() > 0.0 && f.abs() < 1e-2 { (f.abs() * 0.02).max(1e-12) } else { 0.05 };
                        let r = ui.add(egui::DragValue::new(f).range(lo..=hi).speed(spd).max_decimals(4));
                        if r.changed() { changed = true; } r
                    };
                    hover.hover_key(exp_key, &dr);
                }
                ParamValue::Bool(b) => { let r = ui.checkbox(b, ""); hover.hover_key(exp_key, &r); changed |= r.changed(); }
                ParamValue::Text(s) if !p.options.is_empty() => { let prev = s.clone(); combo_pick(ui, ("tp_p", mod_id, key), s, &p.options, 118.0); changed |= *s != prev; }
                ParamValue::Text(s) => { changed |= ui.add(egui::TextEdit::singleline(s).desired_width(108.0)).changed(); }
            }
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                hover.hover_key(exp_key, &ui.add(egui::Label::new(RichText::new(&p.label).size(9.7).color(t.text_primary)).truncate()).on_hover_text(&p.description));
            });
        });
    });
    changed
}

fn draw_geometry_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    let s = &state.surface;
    kv(ui, t, "Body Name", &s.name);
    kv(ui, t, "Watertight", if s.open_edge_count == 0 { "YES (0 open)" } else { "NO (open edges)" });
    kv(ui, t, "Verts / Tris", &format!("{} / {}", s.vertex_count(), s.triangle_count()));
    kv(ui, t, "Patches", &format!("{}", state.patches.len()));
    kv(ui, t, "Bounds [m]", &format!("{:.3} x {:.3} x {:.3}", s.aabb_max[0] - s.aabb_min[0], s.aabb_max[1] - s.aabb_min[1], s.aabb_max[2] - s.aabb_min[2]));
    ui.horizontal(|ui| { ui.label(RichText::new("Import Unit").size(9.6).color(t.text_muted)); combo_pick_str(ui, "tp_import_unit", &mut state.import_unit, &["m", "mm", "cm", "in", "ft"], 70.0); });
    ui.horizontal(|ui| {
        if ui.button("Import CAD...").clicked() { state.import_cad_requested = true; }
        if ui.button("GLOBE Preview").clicked() { state.backend.push_action(BackendAction::PreviewGlobe); }
    });
    if let Some(gp) = &state.backend.last_globe_preview {
        ui.label(RichText::new(format!("Cl {:+.3} | Cd {:.4} | Re {:.2e}", gp.cl_est, gp.cd_p_est + gp.cd_f_est, gp.reynolds_num)).monospace().size(9.2).color(t.ok_col));
    }
}

fn draw_named_selections_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    ui.horizontal(|ui| {
        ui.label(RichText::new(format!("{} rules", state.spatial_rules.rules.len())).monospace().size(9.4).color(t.text_muted));
        if ui.small_button("Test Overlap").clicked() { state.spatial_rules.add_demo_overlap_conflict(); state.face_style_dirty = true; state.previz_dirty = true; state.viewport_dirty = true; state.sync_graph(); }
    });
    for ov in &state.spatial_rules.overlaps { ui.label(RichText::new(format!("CONFLICT p{}: {} vs {}", ov.face_group, ov.rule_a, ov.rule_b)).monospace().size(9.0).color(t.err_col)); }
    let (mut dirty, mut rem) = (false, None);
    for r in &mut state.spatial_rules.rules {
        ui.horizontal(|ui| {
            dirty |= ui.checkbox(&mut r.enabled, "").changed();
            ui.label(RichText::new(format!("[{}] {}", r.kind.short_tag(), r.name)).size(9.8).color(t.text_primary));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| { if ui.small_button("x").clicked() { rem = Some(r.id.clone()); } });
        });
    }
    if let Some(id) = rem { state.spatial_rules.remove_rule(&id); dirty = true; }
    if dirty { let f = state.focused_rule_id.clone(); state.spatial_rules.recompute_styles(f.as_deref()); state.face_style_dirty = true; state.viewport_dirty = true; state.sync_graph(); }
}

fn draw_coord_systems_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    let mut dirty = ui.checkbox(&mut state.gizmos.mrf.enabled, "Enable MRF Rotating Frame").changed();
    let (mut rpm, mut rad) = (state.gizmos.mrf.rpm, state.gizmos.mrf.radius_m);
    dirty |= pinned_drag(ui, state, t, "csys.mrf_rpm", "MRF RPM", "rpm", &mut rpm, 0.0..=200_000.0, 100.0);
    dirty |= pinned_drag(ui, state, t, "csys.mrf_radius_m", "Rotor Radius [m]", "m", &mut rad, 0.001..=10.0, 0.005);
    state.gizmos.mrf.rpm = rpm;
    state.gizmos.mrf.radius_m = rad;
    kv(ui, t, "Tip Speed / Mach", &format!("{:.1} m/s / {:.2}", state.gizmos.mrf.tip_speed_ms(), state.gizmos.mrf.tip_mach()));
    if dirty { state.previz_dirty = true; state.viewport_dirty = true; state.setup_tree.dirty = true; }
}

fn draw_mesh_global_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    let mut base_mm = state.backend.mesh_base_cell_mm;
    if pinned_drag(ui, state, t, "mesh.base_cell_mm", "Base Cell [mm]", "mm", &mut base_mm, 0.05..=500.0, 0.2) {
        state.backend.mesh_base_cell_mm = base_mm; state.setup_tree.dirty = true;
    }
    ui.horizontal(|ui| {
        ui.label(RichText::new("Domain Mode").size(9.6).color(t.text_muted));
        let prev = state.backend.mesh_domain_mode.clone();
        combo_pick_str(ui, "tp_domain_mode", &mut state.backend.mesh_domain_mode, &["internal_fluid", "external_fluid", "cht_coupled", "solid_only"], 140.0);
        if state.backend.mesh_domain_mode != prev { state.setup_tree.dirty = true; }
    });
    ui.add_space(4.0);
    if ui.button("Generate Mesh").clicked() { state.backend.push_action(BackendAction::GenerateMesh); }
}

fn draw_mesh_inflation_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    ui.horizontal(|ui| {
        ui.label(RichText::new("BL Layers").size(9.6).color(t.text_muted));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.add(egui::DragValue::new(&mut state.backend.bl_layers).range(0..=40)).changed() { state.setup_tree.dirty = true; }
        });
    });
    let mut gr = state.backend.bl_growth_ratio;
    if drag_row(ui, t, "Growth Ratio", &mut gr, 1.05..=2.0, 0.01, 3) { state.backend.bl_growth_ratio = gr; state.setup_tree.dirty = true; }
    let mut dy1_um = state.backend.bl_first_layer_um;
    if pinned_drag(ui, state, t, "mesh.bl_first_layer_um", "1st Layer [um]", "um", &mut dy1_um, 0.05..=5000.0, 0.5) {
        state.backend.bl_first_layer_um = dy1_um; state.setup_tree.dirty = true;
    }
    rule(ui, t.hairline);
    ui.label(RichText::new("Schlichting y+ <-> 1st Layer Calculator").strong().size(10.0).color(t.text_primary));
    let cid = egui::Id::new("tp_yplus_calc");
    let (mut u_inf, mut l_ref, mut rho, mut mu, mut tgt_yp) = ui.data_mut(|d| {
        d.get_temp::<(f64, f64, f64, f64, f64)>(cid).unwrap_or((45.0, 0.062, 1.225, 1.81e-5, 1.0))
    });
    drag_row(ui, t, "U_inf [m/s]", &mut u_inf, 0.1..=2000.0, 0.5, 4);
    drag_row(ui, t, "L_char [m]", &mut l_ref, 1e-4..=100.0, 0.005, 4);
    drag_row(ui, t, "rho [kg/m^3]", &mut rho, 1e-4..=20000.0, 0.05, 4);
    drag_row(ui, t, "mu [Pa*s]", &mut mu, 1e-8..=100.0, 1e-6, 6);
    drag_row(ui, t, "Target y+", &mut tgt_yp, 0.05..=300.0, 0.1, 3);
    ui.data_mut(|d| d.insert_temp(cid, (u_inf, l_ref, rho, mu, tgt_yp)));

    let re = (rho * u_inf * l_ref / mu.max(1e-12)).max(1.0);
    let cf = (2.0 * re.log10().max(1.0) - 0.65).max(0.5).powf(-2.3);
    let u_tau = (0.5 * cf * u_inf * u_inf).sqrt().max(1e-12);
    let est_dy1_um = (tgt_yp * mu / (rho.max(1e-12) * u_tau)) * 1e6;
    let cur_yp = (rho * u_tau * (dy1_um * 1e-6)) / mu.max(1e-12);
    kv(ui, t, "Re_L / Cf", &format!("{re:.2e} / {cf:.4e}"));
    kv(ui, t, "Required dy1", &format!("{est_dy1_um:.2} um"));
    kv(ui, t, "Current y+", &format!("{cur_yp:.2}"));
    if ui.button("Apply dy1 to BL").clicked() { state.backend.bl_first_layer_um = est_dy1_um.clamp(0.05, 5000.0); state.setup_tree.dirty = true; }
}

fn draw_mesh_refinement_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    if ui.small_button("+ Add Refinement Zone").clicked() {
        let target_patch = state.patches.first().map(|p| p.name.clone()).unwrap_or_else(|| "wall".into());
        state.backend.refinement_zones.push(RefinementZoneSpec { target_patch, level: 2, radius_m: 0.02, size_m: None });
        state.setup_tree.dirty = true;
    }
    let names: Vec<String> = state.patches.iter().map(|p| p.name.clone()).collect();
    let mut rem = None;
    for (i, z) in state.backend.refinement_zones.iter_mut().enumerate() {
        egui::Frame::new().fill(t.elevated).stroke(Stroke::new(1.0_f32, t.hairline)).inner_margin(Margin::same(4)).show(ui, |ui| {
            ui.horizontal(|ui| {
                combo_pick(ui, ("tp_ref_p", i), &mut z.target_patch, &names, 105.0);
                ui.add(egui::DragValue::new(&mut z.level).range(1..=6).prefix("L"));
                ui.add(egui::DragValue::new(&mut z.radius_m).range(1e-4..=10.0).speed(0.005).suffix("m"));
                if ui.small_button("x").clicked() { rem = Some(i); }
            });
        });
    }
    if let Some(i) = rem { state.backend.refinement_zones.remove(i); state.setup_tree.dirty = true; }
}

fn draw_mesh_quality_page(ui: &mut egui::Ui, state: &CockpitState, t: &ThemeTokens) {
    let q = &state.solve.quality;
    kv(ui, t, "Non-Ortho (mean/max)", &format!("{:.1} / {:.1} deg", q.mean_non_ortho, q.max_non_ortho));
    kv(ui, t, "Skewness (mean/max)", &format!("{:.2} / {:.2}", q.mean_skew, q.max_skew));
    kv(ui, t, "Aspect Ratio (mean/max)", &format!("{:.1} / {:.1}", q.mean_ar, q.max_ar));
    if let Some(mo) = state.backend.min_ortho_quality { kv(ui, t, "Min Ortho Quality", &format!("{mo:.3}")); }
    kv(ui, t, "Worst Cell ID", &format!("#{}", q.worst_cell_id));
    kv(ui, t, "Worst Pos [m]", &format!("({:.3}, {:.3}, {:.3})", q.worst_cell_pos[0], q.worst_cell_pos[1], q.worst_cell_pos[2]));
    kv(ui, t, "Worst Skew / y+", &format!("{:.2} / {:.2}", q.worst_skew, q.worst_yplus));
    kv(ui, t, "NaN Cells", &format!("{}", q.nan_count));
}

fn draw_setup_general_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    ui.horizontal(|ui| {
        ui.label(RichText::new("Time").size(9.6).color(t.text_muted));
        for m in ["Steady", "Transient"] {
            if ui.selectable_label(state.setup_tree.solution.time_formulation == m, m).clicked() { state.setup_tree.solution.time_formulation = m.into(); state.setup_tree.dirty = true; }
        }
    });
    ui.horizontal(|ui| {
        ui.label(RichText::new("Solver Mode").size(9.6).color(t.text_muted));
        egui::ComboBox::from_id_salt("tp_solver_mode").selected_text(state.backend.selected_solver_mode.label()).width(140.0)
            .show_ui(ui, |ui| { for m in SolverExecMode::ALL { ui.selectable_value(&mut state.backend.selected_solver_mode, m, m.label()); } });
    });
    ui.horizontal(|ui| { ui.label(RichText::new("MPI Ranks").size(9.6).color(t.text_muted)); ui.add(egui::DragValue::new(&mut state.backend.mpi_ranks).range(1..=1024)); });
    ui.horizontal(|ui| { ui.label(RichText::new("Case Name").size(9.6).color(t.text_muted)); ui.add(egui::TextEdit::singleline(&mut state.backend.case_name).desired_width(140.0)); });
    ui.horizontal(|ui| {
        if ui.button("Validate Case").clicked() { state.backend.push_action(BackendAction::ValidateCase); }
        if ui.button("Generate Case").clicked() { state.backend.push_action(BackendAction::GenerateCase); }
    });
}

fn draw_materials_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    let fluids: Vec<String> = state.materials.iter().filter(|m| m.is_fluid()).map(|m| m.name.clone()).collect();
    let solids: Vec<String> = state.materials.iter().filter(|m| m.is_solid()).map(|m| m.name.clone()).collect();
    ui.horizontal(|ui| { ui.label(RichText::new("Fluid").size(9.6).color(t.text_muted)); combo_pick(ui, "tp_mat_fluid", &mut state.selected_fluid_material, &fluids, 150.0); });
    ui.horizontal(|ui| { ui.label(RichText::new("Solid").size(9.6).color(t.text_muted)); combo_pick(ui, "tp_mat_solid", &mut state.selected_solid_material, &solids, 150.0); });
    ui.add_space(6.0);
    if ui.add(egui::Button::new(RichText::new("Open Material Studio...").strong().size(11.0).color(t.primary_cta_fg))
        .fill(t.primary_cta).stroke(Stroke::NONE).corner_radius(CornerRadius::same(2)).min_size(egui::vec2(ui.available_width(), 26.0))).clicked()
    { state.backend.material_editor_open = true; }
}

fn draw_mesh_interfaces_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    let ifaces: Vec<_> = state.patches.iter().filter(|p| {
        let lc = p.bc_type.to_ascii_lowercase();
        lc.contains("cht") || lc.contains("ami") || lc.contains("cyclic") || lc.contains("periodic")
    }).collect();
    if ifaces.is_empty() { ui.label(RichText::new("No coupled/AMI mesh interfaces detected.").size(10.0).color(t.text_muted)); }
    else { for p in ifaces { kv(ui, t, &p.name, &p.bc_type); } }
    if ui.button("Sync Patches").clicked() { state.backend.push_action(BackendAction::SyncPatchesToBackend); }
}

fn draw_dynamic_mesh_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    ui.checkbox(&mut state.gizmos.mrf.enabled, "MRF Rotating Zone");
    let mut rpm = state.gizmos.mrf.rpm;
    if drag_row(ui, t, "RPM", &mut rpm, 0.0..=200_000.0, 100.0, 1) { state.gizmos.mrf.rpm = rpm; }
    if ui.button("Open MovingMesh Dialog...").clicked() { state.config_modal_module_id = Some("MovingMesh".into()); }
}

fn draw_operating_page(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens) {
    let Some(idx) = state.active_blocks.iter().position(|b| b.module_id == "OperatingConditions") else {
        if ui.button("Enable OperatingConditions Block").clicked() { state.add_block_by_id("OperatingConditions"); } return;
    };
    let mut blk = state.active_blocks[idx].clone(); physics_catalog::hydrate_block_defaults(&mut blk); let mut changed = false;
    for (k, lbl, def, unit, lo, hi, spd) in [
        ("p_operating_pa", "p_op [Pa]", 101325.0, "Pa", 0.0, 1e9, 100.0), ("t_operating_k", "T_op [K]", 298.15, "K", 1.0, 6000.0, 1.0),
        ("gravity_x_ms2", "g_x [m/s^2]", 0.0, "m/s^2", -1000.0, 1000.0, 0.1), ("gravity_y_ms2", "g_y [m/s^2]", -9.81, "m/s^2", -1000.0, 1000.0, 0.1),
        ("gravity_z_ms2", "g_z [m/s^2]", 0.0, "m/s^2", -1000.0, 1000.0, 0.1), ("ref_area_m2", "A_ref [m^2]", 0.01, "m^2", 1e-12, 1e6, 0.001),
        ("ref_length_m", "L_ref [m]", 0.062, "m", 1e-9, 1e4, 0.002), ("ref_velocity_ms", "U_inf [m/s]", 45.0, "m/s", 0.0, 1e5, 0.5),
    ] { changed |= pinned_drag(ui, state, t, &format!("op.{k}"), lbl, unit, get_float_mut(&mut blk, k, def), lo..=hi, spd); }
    if changed { state.active_blocks[idx] = blk; state.setup_tree.dirty = true; }
}

fn draw_named_expressions_page(ui: &mut egui::Ui, state: &mut CockpitState) {
    if ui.small_button("+ Add Expression").clicked() { let n = state.setup_tree.named_expressions.len() + 1; state.setup_tree.named_expressions.push((format!("expr_{n}"), "1.0".into(), "-".into())); state.setup_tree.dirty = true; }
    let mut rem = None;
    for (i, (name, expr, unit)) in state.setup_tree.named_expressions.iter_mut().enumerate() {
        ui.horizontal(|ui| { ui.add(egui::TextEdit::singleline(name).desired_width(68.0)); ui.add(egui::TextEdit::singleline(expr).desired_width(115.0)); ui.add(egui::TextEdit::singleline(unit).desired_width(36.0)); if ui.small_button("x").clicked() { rem = Some(i); } });
    }
    if let Some(i) = rem { state.setup_tree.named_expressions.remove(i); state.setup_tree.dirty = true; }
}

fn reset_node_defaults(state: &mut CockpitState, selected: &TreeNodeId) {
    match selected {
        TreeNodeId::Model(id) if id == "Solidification" => {
            if let Some(en) = state.active_blocks.iter_mut().find(|b| b.module_id == "Energy") { physics_catalog::reset_block_tab_defaults(en, "Solidification"); }
        }
        TreeNodeId::Model(id) => { if let Some(b) = state.active_blocks.iter_mut().find(|b| b.module_id == *id) { physics_catalog::reset_block_defaults(b); } }
        TreeNodeId::PatchBc(pid) => { if let Some(e) = state.patches.iter().find(|p| p.id == *pid).cloned() { state.setup_tree.patch_bcs.insert(*pid, PatchBcConfig::from_patch_entry(&e)); } }
        TreeNodeId::MeshGlobal | TreeNodeId::MeshInflation | TreeNodeId::MeshRefinementZones => state.backend.reset_mesh_defaults(),
        TreeNodeId::SetupGeneral | TreeNodeId::SolMethods | TreeNodeId::SolControls | TreeNodeId::SolRun => state.backend.reset_solver_defaults(),
        _ => {}
    }
    state.setup_tree.dirty = true; state.sync_graph();
    state.last_status_msg = format!("Reset defaults for {}", selected.title());
}

fn support_badge(state: &CockpitState, t: &ThemeTokens, node: &TreeNodeId) -> (&'static str, Color32) {
    let key = match node { TreeNodeId::Model(id) => id.as_str(), TreeNodeId::DynamicMesh => "MovingMesh", TreeNodeId::OperatingConditions => "OperatingConditions", _ => "" };
    let sc_st = (!key.is_empty()).then(|| state.schema_catalog.iter().find(|s| s.module_id == key).and_then(|s| s.support_status.as_deref())).flatten();
    if let Some(st) = sc_st.or_else(|| (!key.is_empty()).then(|| state.backend.feature_support_matrix.get(key).map(String::as_str)).flatten()) {
        return match st.to_ascii_lowercase().as_str() { "supported" => ("SUPPORTED", t.ok_col), "planned" => ("PLANNED", t.warn_col), _ => ("EXPORT", t.text_muted) };
    }
    match node {
        TreeNodeId::Model(id) if matches!(id.as_str(), "Structural" | "Potential" | "Fiber" | "VBM" | "EWF") => ("EXPORT", t.text_muted),
        TreeNodeId::Model(id) if matches!(id.as_str(), "Solidification" | "Acoustics" | "Battery" | "DPM") => ("PLANNED", t.warn_col),
        TreeNodeId::DynamicMesh | TreeNodeId::NamedExpressions => ("PLANNED", t.warn_col),
        _ => ("SUPPORTED", t.ok_col),
    }
}

fn collect_tabs(schema: &ModuleSchema, only_solidification: bool) -> Vec<String> {
    if only_solidification { return vec!["Solidification".into()]; }
    let mut tabs = Vec::new();
    for p in schema.parameters.values() {
        let name = p.tab.as_deref().unwrap_or("General");
        if !tabs.iter().any(|t| t == name) { tabs.push(name.to_string()); }
    }
    if tabs.is_empty() { tabs.push("General".into()); }
    tabs
}

fn param_visible(p: &ParameterSchema, variant: &str, values: &BTreeMap<String, ParamValue>) -> bool {
    p.visible_if.as_ref().is_none_or(|vis| vis.matches_all(
        variant,
        |k| values.get(k).map(|v| match v { ParamValue::Text(s) => s.clone(), ParamValue::Bool(b) => b.to_string(), ParamValue::Float(f) => f.to_string() }),
        |k| matches!(values.get(k), Some(ParamValue::Bool(true))),
    ))
}

fn explainer_for_param<'a>(mod_id: &'a str, key: &str) -> &'a str {
    match key {
        "a1" => "sst_a1", "beta_i_inner" | "beta_i_outer" => "sst_beta_i",
        "energy_prandtl" | "wall_prandtl" => "sst_prt", "r_contact_m2kw" => "r_contact",
        "mushy_zone_const" => "mushy_const", "surface_tension_n_m" => "surface_tension",
        "emissivity" => "radiation_fvdom", "activation_ea_kj" => "arrhenius", _ => mod_id,
    }
}

fn get_float_mut<'a>(b: &'a mut ActivePhysicsBlock, k: &str, def: f64) -> &'a mut f64 {
    let e = b.values.entry(k.into()).or_insert(ParamValue::Float(def));
    if !matches!(e, ParamValue::Float(_)) { *e = ParamValue::Float(def); }
    match e { ParamValue::Float(v) => v, _ => unreachable!() }
}
fn get_bool_mut<'a>(b: &'a mut ActivePhysicsBlock, k: &str) -> &'a mut bool {
    let e = b.values.entry(k.into()).or_insert(ParamValue::Bool(false));
    if !matches!(e, ParamValue::Bool(_)) { *e = ParamValue::Bool(false); }
    match e { ParamValue::Bool(v) => v, _ => unreachable!() }
}
fn get_text_mut<'a>(b: &'a mut ActivePhysicsBlock, k: &str, def: &str) -> &'a mut String {
    let e = b.values.entry(k.into()).or_insert_with(|| ParamValue::Text(def.into()));
    if !matches!(e, ParamValue::Text(_)) { *e = ParamValue::Text(def.into()); }
    match e { ParamValue::Text(v) => v, _ => unreachable!() }
}

fn btn(ui: &mut egui::Ui, label: &str, fg: Color32, fill: Color32, border: Color32, strong: bool) -> egui::Response {
    let rt = if strong { RichText::new(label).strong().size(10.0).color(fg) } else { RichText::new(label).size(9.6).color(fg) };
    let stroke = if border == Color32::TRANSPARENT { Stroke::NONE } else { Stroke::new(1.0_f32, border) };
    ui.add(egui::Button::new(rt).fill(fill).stroke(stroke).corner_radius(CornerRadius::same(2)))
}
fn combo_pick(ui: &mut egui::Ui, id: impl std::hash::Hash, cur: &mut String, opts: &[String], w: f32) {
    egui::ComboBox::from_id_salt(id).selected_text(cur.as_str()).width(w).show_ui(ui, |ui| { for o in opts { ui.selectable_value(cur, o.clone(), o); } });
}
fn combo_pick_str(ui: &mut egui::Ui, id: impl std::hash::Hash, cur: &mut String, opts: &[&str], w: f32) {
    egui::ComboBox::from_id_salt(id).selected_text(cur.as_str()).width(w).show_ui(ui, |ui| { for &o in opts { ui.selectable_value(cur, o.to_string(), o); } });
}
#[allow(clippy::too_many_arguments)]
fn pinned_drag(ui: &mut egui::Ui, state: &mut CockpitState, t: &ThemeTokens, id: &str, label: &str, unit: &str, val: &mut f64, range: std::ops::RangeInclusive<f64>, spd: f64) -> bool {
    let mut changed = false;
    ui.horizontal(|ui| {
        ui.label(RichText::new(label).size(9.6).color(t.text_muted));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            draw_param_pin(ui, state, id, label, unit, *val);
            changed = ui.add(egui::DragValue::new(val).range(range).speed(spd).max_decimals(4)).changed();
        });
    });
    changed
}
fn drag_row(ui: &mut egui::Ui, t: &ThemeTokens, lbl: &str, val: &mut f64, range: std::ops::RangeInclusive<f64>, spd: f64, dec: usize) -> bool {
    let mut changed = false;
    ui.horizontal(|ui| {
        ui.label(RichText::new(lbl).size(9.5).color(t.text_muted));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| { changed = ui.add(egui::DragValue::new(val).range(range).speed(spd).max_decimals(dec)).changed(); });
    });
    changed
}
fn kv(ui: &mut egui::Ui, t: &ThemeTokens, k: &str, v: &str) {
    ui.horizontal(|ui| {
        ui.label(RichText::new(k).size(9.6).color(t.text_muted));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| { ui.label(RichText::new(v).monospace().size(9.6).color(t.text_primary)); });
    });
}
fn rule(ui: &mut egui::Ui, col: Color32) {
    ui.add_space(3.0);
    let (r, _) = ui.allocate_exact_size(egui::vec2(ui.available_width().max(1.0), 1.0), egui::Sense::hover());
    ui.painter().line_segment([egui::pos2(r.min.x, r.center().y), egui::pos2(r.max.x, r.center().y)], Stroke::new(1.0_f32, col));
    ui.add_space(3.0);
}
fn tint(col: Color32, alpha: u8) -> Color32 { Color32::from_rgba_unmultiplied(col.r(), col.g(), col.b(), alpha) }
