//! Modal configuration dialog for Ansys-inspired multiphysics modules with dynamic tabs and `visible_if` filtering.

use std::collections::BTreeMap;

use egui::{Color32, CornerRadius, Margin, RichText, Stroke};

use crate::ipc::{ModuleSchema, ParameterSchema};
use crate::state::backend_session::BackendAction;
use crate::state::physics_catalog::{
    build_fallback_schemas, hydrate_block_defaults, reset_block_defaults, reset_block_tab_defaults,
};
use crate::state::{ActivePhysicsBlock, CockpitState, ParamValue};
use crate::ui::display_units::DisplayUnitPrefs;
use crate::ui::theme::{category_stripe_color, current_tokens, ThemeTokens};

#[derive(Default)]
struct ModalActions {
    close: bool,
    apply_close: bool,
    enable_add: bool,
    reset: bool,
    reset_tab: bool,
    dirty: bool,
    vis_trigger: bool,
}

pub fn draw_module_config_modal(ctx: &egui::Context, state: &mut CockpitState) {
    let Some(module_id) = state.config_modal_module_id.clone() else {
        clear_stale_open_draft(ctx);
        return;
    };
    if ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
        clear_modal_draft(ctx, &module_id);
        state.config_modal_module_id = None;
        return;
    }

    let (schema, from_fallback) = match state.schema_catalog.iter().find(|s| s.module_id == module_id).cloned() {
        Some(sc) => (sc, false),
        None => match build_fallback_schemas().into_iter().find(|s| s.module_id == module_id) {
            Some(sc) => (sc, true),
            None => {
                clear_modal_draft(ctx, &module_id);
                state.config_modal_module_id = None;
                return;
            }
        },
    };

    let t = current_tokens(ctx);
    let stripe = category_stripe_color(&schema.ui_category);
    let open_mod_id = egui::Id::new("cfd_cfg_modal_open_mod");
    let draft_id = egui::Id::new(("cfd_cfg_modal_draft", module_id.as_str()));
    let prev_open = ctx.data(|d| d.get_temp::<String>(open_mod_id));
    let switched_mod = prev_open.as_deref() != Some(module_id.as_str());
    if switched_mod {
        if let Some(prev) = prev_open {
            clear_modal_draft(ctx, &prev);
        }
        ctx.data_mut(|d| {
            d.remove::<ActivePhysicsBlock>(draft_id);
            d.insert_temp(open_mod_id, module_id.clone());
        });
    }

    let block_idx = state.active_blocks.iter().position(|b| b.module_id == module_id);
    let mut draft = block_idx.map(|idx| {
        let mut blk = if switched_mod {
            state.active_blocks[idx].clone()
        } else {
            ctx.data(|d| d.get_temp::<ActivePhysicsBlock>(draft_id))
                .unwrap_or_else(|| state.active_blocks[idx].clone())
        };
        ensure_schema_defaults(&mut blk, &schema);
        blk
    });

    let mut is_open = true;
    let mut act = ModalActions::default();
    let mut active_tab_name: Option<String> = None;
    let mut pending_expr_validate: Option<(String, String)> = None;
    let support_matrix = &state.backend.feature_support_matrix;
    let expr_check = state.backend.last_expression_check.as_ref();
    let display_units = state.backend.display_units;
    let frame = egui::Frame::new()
        .fill(t.panel)
        .stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(Margin::same(12));

    egui::Window::new(format!("{} - Configuration", schema.display_name))
        .id(egui::Id::new("cfd_module_config_modal"))
        .open(&mut is_open)
        .order(egui::Order::Foreground)
        .collapsible(false)
        .resizable(true)
        .default_width(680.0)
        .min_width(540.0)
        .max_width(920.0)
        .pivot(egui::Align2::CENTER_CENTER)
        .default_pos(ctx.screen_rect().center())
        .frame(frame)
        .show(ctx, |ui| {
            draw_header_card(
                ui,
                &t,
                &schema,
                stripe,
                support_matrix,
                draft.as_mut(),
                &mut act,
            );
            ui.add_space(8.0);

            if let Some(block) = draft.as_mut() {
                let tabs = collect_tabs(&schema);
                let tab_id = egui::Id::new(("cfd_cfg_modal_tab", module_id.as_str()));
                let mut active_tab = ctx.data_mut(|d| d.get_temp::<String>(tab_id)).unwrap_or_else(|| tabs[0].clone());
                if !tabs.contains(&active_tab) { active_tab = tabs[0].clone(); }

                draw_tab_strip(ui, &t, &tabs, &mut active_tab);
                ctx.data_mut(|d| d.insert_temp(tab_id, active_tab.clone()));
                active_tab_name = Some(active_tab.clone());
                ui.separator();

                draw_tab_body(ui, &t, &module_id, &schema, &active_tab, block, display_units, &mut act);
                if module_id == "Expressions" {
                    ui.add_space(4.0);
                    if let Some(req) = draw_expressions_validate_bar(ui, &t, block, expr_check) {
                        pending_expr_validate = Some(req);
                    }
                }
            } else {
                draw_inactive_card(ui, &t, &schema, &mut act);
            }

            ui.add_space(6.0);
            ui.separator();
            ui.add_space(2.0);
            draw_footer_bar(ui, &t, block_idx.is_some(), &mut act);
        });

    if let Some((expression, target_unit_si)) = pending_expr_validate {
        state.backend.push_action(BackendAction::ValidateExpression {
            expression,
            target_unit_si,
        });
    }
    apply_modal_actions(
        ctx,
        state,
        &module_id,
        &schema,
        from_fallback,
        active_tab_name.as_deref(),
        draft,
        is_open,
        act,
    );
}

fn clear_modal_draft(ctx: &egui::Context, module_id: &str) {
    ctx.data_mut(|d| {
        d.remove::<ActivePhysicsBlock>(egui::Id::new(("cfd_cfg_modal_draft", module_id)));
        d.remove::<String>(egui::Id::new("cfd_cfg_modal_open_mod"));
    });
}

fn clear_stale_open_draft(ctx: &egui::Context) {
    let open_mod_id = egui::Id::new("cfd_cfg_modal_open_mod");
    if let Some(prev) = ctx.data(|d| d.get_temp::<String>(open_mod_id)) {
        clear_modal_draft(ctx, &prev);
    }
}

fn draw_header_card(
    ui: &mut egui::Ui,
    t: &ThemeTokens,
    schema: &ModuleSchema,
    stripe: Color32,
    support_matrix: &BTreeMap<String, String>,
    block: Option<&mut ActivePhysicsBlock>,
    act: &mut ModalActions,
) {
    let support_status = schema
        .support_status
        .as_deref()
        .or_else(|| support_matrix.get(&schema.module_id).map(String::as_str));
    let hdr = egui::Frame::new()
        .fill(t.canvas)
        .stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(Margin { left: 12, right: 10, top: 8, bottom: 8 })
        .show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            ui.vertical(|ui| {
                ui.horizontal(|ui| {
                    ui.label(RichText::new(&schema.display_name).strong().size(14.0).color(t.text_primary));
                    egui::Frame::new().fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.active_border)).corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(5, 1)).show(ui, |ui| {
                        ui.label(RichText::new(&schema.module_id).monospace().size(9.5).color(t.text_muted));
                    });
                    if let Some(status) = support_status {
                        draw_support_badge(ui, t, status);
                    }
                    if let Some(blk) = block {
                        if !schema.variants.is_empty() {
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                let prev = blk.variant.clone();
                                egui::ComboBox::from_id_salt(("cfg_var", schema.module_id.as_str()))
                                    .selected_text(&blk.variant)
                                    .width(210.0)
                                    .show_ui(ui, |ui| {
                                        for v in &schema.variants { ui.selectable_value(&mut blk.variant, v.clone(), v); }
                                    });
                                if blk.variant != prev { act.dirty = true; act.vis_trigger = true; }
                                ui.label(RichText::new("Model").size(10.5).color(t.text_muted));
                            });
                        }
                    }
                });
                if !schema.description.is_empty() {
                    ui.add(egui::Label::new(RichText::new(&schema.description).size(10.5).color(t.text_muted)).wrap_mode(egui::TextWrapMode::Wrap));
                }
            });
        });
    let r = hdr.response.rect;
    ui.painter().rect_filled(egui::Rect::from_min_max(r.min, egui::pos2(r.min.x + 4.0, r.max.y)), 1.0, stripe);
}

fn draw_tab_strip(ui: &mut egui::Ui, t: &ThemeTokens, tabs: &[String], active_tab: &mut String) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 4.0;
        for name in tabs {
            let active = name.as_str() == active_tab.as_str();
            let fill = if active { t.active_pill } else { Color32::TRANSPARENT };
            let txt = RichText::new(name).size(11.5).color(if active { t.text_primary } else { t.text_muted });
            let resp = ui.add(egui::Button::new(txt).fill(fill).stroke(Stroke::NONE).corner_radius(CornerRadius::same(2)));
            if active {
                let r = resp.rect;
                ui.painter().rect_filled(egui::Rect::from_min_max(egui::pos2(r.min.x + 2.0, r.max.y - 2.0), egui::pos2(r.max.x - 2.0, r.max.y)), 0.0, t.primary_cta);
            }
            if resp.clicked() { *active_tab = name.clone(); }
        }
    });
}

#[allow(clippy::too_many_arguments)]
fn draw_tab_body(
    ui: &mut egui::Ui,
    t: &ThemeTokens,
    module_id: &str,
    schema: &ModuleSchema,
    active_tab: &str,
    block: &mut ActivePhysicsBlock,
    display_units: DisplayUnitPrefs,
    act: &mut ModalActions,
) {
    let groups = collect_visible_groups(schema, active_tab, &block.variant, &block.values);
    egui::ScrollArea::vertical()
        .id_salt(("cfg_scroll", module_id, active_tab))
        .max_height(380.0)
        .auto_shrink([false, true])
        .show(ui, |ui| {
            if groups.is_empty() {
                ui.add_space(12.0);
                ui.label(RichText::new(format!("No tunable parameters apply for variant \"{}\".", block.variant)).size(11.0).color(t.text_muted));
                ui.add_space(12.0);
                return;
            }
            for (group_name, entries) in groups {
                egui::Frame::new().fill(t.canvas).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)).inner_margin(Margin::same(10)).show(ui, |ui| {
                    ui.set_min_width(ui.available_width());
                    ui.label(RichText::new(&group_name).strong().size(10.5).color(t.text_muted));
                    ui.add_space(4.0);
                    let col_w = ((ui.available_width() - 16.0) * 0.5).max(220.0);
                    egui::Grid::new(("cfg_grid", module_id, group_name.as_str())).num_columns(2).spacing([16.0, 6.0]).show(ui, |ui| {
                        for chunk in entries.chunks(2) {
                            for (key, p) in chunk {
                                if let Some(val) = block.values.get_mut(*key) {
                                    if draw_modal_param_cell(ui, t, col_w, module_id, key.as_str(), p, val, display_units) {
                                        act.dirty = true;
                                        if matches!(p.param_type.as_str(), "bool" | "select") { act.vis_trigger = true; }
                                    }
                                } else {
                                    ui.allocate_space(egui::vec2(col_w, 20.0));
                                }
                            }
                            if chunk.len() == 1 { ui.allocate_space(egui::vec2(col_w, 20.0)); }
                            ui.end_row();
                        }
                    });
                });
                ui.add_space(6.0);
            }
        });
}

fn draw_inactive_card(ui: &mut egui::Ui, t: &ThemeTokens, schema: &ModuleSchema, act: &mut ModalActions) {
    egui::Frame::new().fill(t.canvas).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)).inner_margin(Margin::same(16)).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.label(RichText::new(format!("\"{}\" is not yet enabled in the active simulation pipeline.", schema.display_name)).size(12.0).color(t.text_primary));
        if !schema.requires_modules.is_empty() {
            ui.add_space(4.0);
            ui.label(RichText::new(format!("Requires modules: {}", schema.requires_modules.join(", "))).monospace().size(10.0).color(t.text_muted));
        }
        ui.add_space(10.0);
        let btn = egui::Button::new(RichText::new("Enable & Add Module").strong().size(11.5).color(t.primary_cta_fg)).fill(t.primary_cta).stroke(Stroke::NONE).corner_radius(CornerRadius::same(2));
        if ui.add(btn).clicked() { act.enable_add = true; }
    });
}

fn draw_footer_bar(ui: &mut egui::Ui, t: &ThemeTokens, has_block: bool, act: &mut ModalActions) {
    ui.horizontal(|ui| {
        if has_block {
            let rst_mod = egui::Button::new(RichText::new("Reset Module Defaults").size(11.0).color(t.text_muted)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2));
            if ui.add(rst_mod).clicked() { act.reset = true; }
            let rst_tab = egui::Button::new(RichText::new("Reset Tab").size(11.0).color(t.text_muted)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2));
            if ui.add(rst_tab).clicked() { act.reset_tab = true; }
        }
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if has_block {
                let apply = egui::Button::new(RichText::new("Apply & Close").strong().size(11.5).color(t.primary_cta_fg)).fill(t.primary_cta).stroke(Stroke::NONE).corner_radius(CornerRadius::same(2));
                if ui.add(apply).clicked() { act.apply_close = true; }
            }
            let close = egui::Button::new(RichText::new("Close").size(11.0).color(t.text_primary)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2));
            if ui.add(close).clicked() { act.close = true; }
        });
    });
}

#[allow(clippy::too_many_arguments)]
fn apply_modal_actions(
    ctx: &egui::Context,
    state: &mut CockpitState,
    module_id: &str,
    schema: &ModuleSchema,
    from_fallback: bool,
    active_tab: Option<&str>,
    mut draft: Option<ActivePhysicsBlock>,
    is_open: bool,
    act: ModalActions,
) {
    if act.enable_add && !state.active_blocks.iter().any(|b| b.module_id == module_id) {
        let mut fresh = ActivePhysicsBlock::from_schema(schema);
        if from_fallback { hydrate_block_defaults(&mut fresh); }
        state.active_blocks.push(fresh);
        state.sync_graph();
        state.previz_dirty = true;
        state.viewport_dirty = true;
        state.last_status_msg = format!("Enabled {}", schema.display_name);
        ctx.request_repaint();
    }
    if act.reset {
        if let Some(block) = draft.as_mut() {
            if from_fallback {
                reset_block_defaults(block);
            } else {
                let fresh = ActivePhysicsBlock::from_schema(schema);
                block.variant = fresh.variant;
                block.values = fresh.values;
            }
            ctx.request_repaint();
        }
    }
    if act.reset_tab {
        if let Some(tab_name) = active_tab {
            if let Some(block) = draft.as_mut() {
                reset_block_tab_defaults(block, tab_name);
                if !from_fallback {
                    let fresh = ActivePhysicsBlock::from_schema(schema);
                    for (k, p) in &schema.parameters {
                        if p.tab.as_deref().unwrap_or("General") == tab_name {
                            if let Some(v) = fresh.values.get(k) {
                                block.values.insert(k.clone(), v.clone());
                            }
                        }
                    }
                }
                ctx.request_repaint();
            }
        }
    }
    if act.dirty && act.vis_trigger {
        ctx.request_repaint();
    }
    if act.apply_close {
        let mut applied_variant = String::new();
        if let Some(draft_block) = draft.take() {
            applied_variant = draft_block.variant.clone();
            if let Some(live) = state.active_blocks.iter_mut().find(|b| b.module_id == module_id) {
                *live = draft_block;
            }
        }
        state.sync_graph();
        state.previz_dirty = true;
        state.viewport_dirty = true;
        state.last_status_msg = format!("Updated {} ({})", schema.display_name, applied_variant);
        clear_modal_draft(ctx, module_id);
        state.config_modal_module_id = None;
    } else if act.close || !is_open {
        clear_modal_draft(ctx, module_id);
        state.config_modal_module_id = None;
    } else if let Some(draft_block) = draft {
        ctx.data_mut(|d| d.insert_temp(egui::Id::new(("cfd_cfg_modal_draft", module_id)), draft_block));
    }
}

fn ensure_schema_defaults(block: &mut ActivePhysicsBlock, schema: &ModuleSchema) {
    let fresh = ActivePhysicsBlock::from_schema(schema);
    if block.variant.is_empty() { block.variant = fresh.variant; }
    for (k, v) in fresh.values { block.values.entry(k).or_insert(v); }
}

fn collect_tabs(schema: &ModuleSchema) -> Vec<String> {
    let mut tabs: Vec<String> = Vec::new();
    for p in schema.parameters.values() {
        let t = p.tab.as_deref().unwrap_or("General");
        if !tabs.iter().any(|e| e == t) { tabs.push(t.into()); }
    }
    if tabs.is_empty() { tabs.push("General".into()); }
    tabs.sort_by_key(|t| (tab_order_rank(t), t.clone()));
    tabs
}

fn tab_order_rank(tab: &str) -> usize {
    match tab {
        "Model & Options"
        | "Model Options"
        | "Tracking"
        | "Thermal Wall BC"
        | "Discretization"
        | "Operating Point"
        | "Motion Setup" => 0,
        "Model Constants"
        | "Physical Models"
        | "Electrical"
        | "Shell Conduction"
        | "Relaxation & Tolerances"
        | "Reference Values"
        | "Rigid Body / Options" => 1,
        "Solidification"
        | "Cavitation & Forces"
        | "ECM & Thermal Runaway" => 2,
        "Thermophysics & Sources" => 3,
        _ => 10,
    }
}

fn group_order_rank(group: &str) -> usize {
    match group {
        "Inlet Turbulence"
        | "Phase Setup"
        | "Boundary Formulation"
        | "Spatial & Temporal Schemes"
        | "Under-Relaxation Factors"
        | "Radiation Model"
        | "Operating Conditions"
        | "Rotation & Axis"
        | "2RC Equivalent Circuit" => 0,
        "Near-Wall & Options"
        | "Numerics & Interface"
        | "Angular Discretization"
        | "Convergence Criteria"
        | "Reference Quantities"
        | "6-DOF & Remeshing"
        | "k-omega SST Constants"
        | "Thermophysical Laws & Reference"
        | "Thermal Runaway" => 1,
        "Corrections"
        | "k-epsilon Constants"
        | "ODE & Turbulence-Chemistry"
        | "Cavitation & Interphase"
        | "Source Terms & Buoyancy" => 2,
        "Spalart-Allmaras Constants" => 3,
        "Transition Constants" => 4,
        "LES / DES Constants" => 5,
        _ => 10,
    }
}

fn is_param_visible(p: &ParameterSchema, variant: &str, values: &BTreeMap<String, ParamValue>) -> bool {
    let Some(vis) = &p.visible_if else { return true };
    vis.matches_all(
        variant,
        |k| match values.get(k) {
            Some(ParamValue::Text(s)) => Some(s.clone()),
            Some(ParamValue::Bool(b)) => Some(b.to_string()),
            Some(ParamValue::Float(f)) => Some(f.to_string()),
            None => None,
        },
        |k| matches!(values.get(k), Some(ParamValue::Bool(true))),
    )
}

fn collect_visible_groups<'a>(
    schema: &'a ModuleSchema,
    active_tab: &str,
    variant: &str,
    values: &BTreeMap<String, ParamValue>,
) -> Vec<(String, Vec<(&'a String, &'a ParameterSchema)>)> {
    let mut grouped: BTreeMap<String, Vec<(&'a String, &'a ParameterSchema)>> = BTreeMap::new();
    for (k, p) in &schema.parameters {
        if p.tab.as_deref().unwrap_or("General") == active_tab && is_param_visible(p, variant, values) {
            grouped.entry(p.group.as_deref().unwrap_or("Parameters").into()).or_default().push((k, p));
        }
    }
    let mut out: Vec<_> = grouped.into_iter().collect();
    out.sort_by_key(|(g, _)| (group_order_rank(g), g.clone()));
    out
}

#[allow(clippy::too_many_arguments)]
fn draw_modal_param_cell(
    ui: &mut egui::Ui,
    t: &ThemeTokens,
    col_w: f32,
    module_id: &str,
    key: &str,
    p: &ParameterSchema,
    val: &mut ParamValue,
    display_units: DisplayUnitPrefs,
) -> bool {
    let mut changed = false;
    let unit_si_tag = p.unit_si.as_deref().unwrap_or("");
    let is_convertible = matches!(val, ParamValue::Float(_))
        && p.param_type != "int"
        && matches!(unit_si_tag, "K" | "Pa" | "m");
    let unit = if is_convertible {
        display_units.si_to_display(unit_si_tag, 0.0).1
    } else {
        p.display_unit_default.as_deref().or(p.unit_si.as_deref()).unwrap_or("")
    };
    let show_unit = !unit.is_empty() && unit != "-";

    ui.allocate_ui_with_layout(egui::vec2(col_w, 22.0), egui::Layout::right_to_left(egui::Align::Center), |ui| {
        ui.set_max_width(col_w);
        if show_unit {
            ui.add_sized([44.0, 18.0], egui::Label::new(RichText::new(unit).monospace().size(9.0).color(t.text_muted)).truncate()).on_hover_text(unit);
        }
        match val {
            ParamValue::Float(f) => {
                let (lo_si, hi_si) = (p.min.unwrap_or(-1.0e12), p.max.unwrap_or(1.0e12));
                let resp = if p.param_type == "int" {
                    let mut iv = f.round() as i64;
                    let r = ui.add(egui::DragValue::new(&mut iv).range((lo_si.round() as i64)..=(hi_si.round() as i64)).speed(1.0));
                    if r.changed() { *f = iv as f64; changed = true; }
                    r
                } else if is_convertible {
                    let (mut disp_val, _) = display_units.si_to_display(unit_si_tag, *f);
                    let (dlo, _) = display_units.si_to_display(unit_si_tag, lo_si);
                    let (dhi, _) = display_units.si_to_display(unit_si_tag, hi_si);
                    let (lo, hi) = if dlo <= dhi { (dlo, dhi) } else { (dhi, dlo) };
                    let spd = if disp_val.abs() > 0.0 && disp_val.abs() < 1e-2 { (disp_val.abs() * 0.02).max(1e-15) }
                        else if p.min.is_some() && p.max.is_some() && disp_val.abs() < 1e3 { ((hi - lo) * 0.002).clamp(1e-6, 1.0) }
                        else { (disp_val.abs() * 0.02).max(1e-6) };
                    let r = ui.add(egui::DragValue::new(&mut disp_val).range(lo..=hi).speed(spd).custom_formatter(|n, _| format_sci_or_fixed(n)));
                    if r.changed() {
                        *f = display_units.display_to_si(unit_si_tag, disp_val);
                        changed = true;
                    }
                    r
                } else {
                    let spd = if f.abs() > 0.0 && f.abs() < 1e-2 { (f.abs() * 0.02).max(1e-15) }
                        else if p.min.is_some() && p.max.is_some() && f.abs() < 1e3 { ((hi_si - lo_si) * 0.002).clamp(1e-6, 1.0) }
                        else { (f.abs() * 0.02).max(1e-6) };
                    let r = ui.add(egui::DragValue::new(f).range(lo_si..=hi_si).speed(spd).custom_formatter(|n, _| format_sci_or_fixed(n)));
                    if r.changed() { changed = true; }
                    r
                };
                if !p.description.is_empty() { resp.on_hover_text(&p.description); }
            }
            ParamValue::Bool(b) => {
                let r = ui.checkbox(b, "");
                if r.changed() { changed = true; }
                if !p.description.is_empty() { r.on_hover_text(&p.description); }
            }
            ParamValue::Text(s) => {
                if !p.options.is_empty() {
                    let cb_w = if show_unit { 105.0 } else { 138.0 };
                    egui::ComboBox::from_id_salt(("cfg_p", module_id, key)).selected_text(s.as_str()).width(cb_w).show_ui(ui, |ui| {
                        for opt in &p.options {
                            if ui.selectable_value(s, opt.clone(), opt).changed() { changed = true; }
                        }
                    });
                } else {
                    let te_w = if show_unit { 92.0 } else { 126.0 };
                    let r = ui.add(egui::TextEdit::singleline(s).desired_width(te_w));
                    if r.changed() { changed = true; }
                    if !p.description.is_empty() { r.on_hover_text(&p.description); }
                }
            }
        }
        if let Some(status) = p.support_status.as_deref() {
            if status.eq_ignore_ascii_case("planned") {
                ui.label(RichText::new("[PLANNED]").monospace().size(8.5).color(t.warn_col))
                    .on_hover_text("Planned parameter (not yet active in solver backend)");
            } else if status.eq_ignore_ascii_case("unsupported") {
                ui.label(RichText::new("[N/A]").monospace().size(8.5).color(t.text_muted))
                    .on_hover_text("Unsupported parameter in current backend");
            }
        }
        ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
            ui.add(egui::Label::new(RichText::new(&p.label).size(10.5).color(t.text_primary)).truncate()).on_hover_text(&p.description);
        });
    });
    changed
}

fn draw_support_badge(ui: &mut egui::Ui, t: &ThemeTokens, status: &str) {
    let (label, color) = match status.to_ascii_lowercase().as_str() {
        "supported" => ("SUPPORTED", t.ok_col),
        "planned" => ("PLANNED", t.warn_col),
        "unsupported" => ("UNSUPPORTED", t.text_muted),
        _ => return,
    };
    egui::Frame::new()
        .fill(Color32::from_rgba_unmultiplied(color.r(), color.g(), color.b(), 28))
        .stroke(Stroke::new(1.0_f32, color))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(Margin::symmetric(5, 1))
        .show(ui, |ui| {
            ui.label(RichText::new(label).monospace().strong().size(8.5).color(color));
        });
}

fn draw_expressions_validate_bar(
    ui: &mut egui::Ui,
    t: &ThemeTokens,
    block: &ActivePhysicsBlock,
    expr_check: Option<&(bool, String)>,
) -> Option<(String, String)> {
    let expression = ["expression_text", "expression"]
        .into_iter()
        .find_map(|k| match block.values.get(k) {
            Some(ParamValue::Text(s)) if !s.trim().is_empty() => Some(s.trim().to_string()),
            _ => None,
        })
        .unwrap_or_default();
    let target_unit_si = match block.values.get("target_unit_si") {
        Some(ParamValue::Text(s)) if !s.trim().is_empty() => s.trim().to_string(),
        _ => "-".to_string(),
    };
    let can_validate = !expression.is_empty();
    let mut trigger = None;

    egui::Frame::new()
        .fill(t.canvas)
        .stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(Margin::symmetric(8, 5))
        .show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            ui.horizontal(|ui| {
                let fg = if can_validate { t.text_primary } else { t.text_muted };
                let btn = egui::Button::new(RichText::new("Validate via Backend").size(10.5).color(fg))
                    .fill(t.active_pill)
                    .stroke(Stroke::new(1.0_f32, if can_validate { t.active_border } else { t.hairline }))
                    .corner_radius(CornerRadius::same(2));
                if ui.add_enabled(can_validate, btn).clicked() {
                    trigger = Some((expression, target_unit_si));
                }
                if let Some((ok, msg)) = expr_check {
                    let (prefix, col) = if *ok { ("OK", t.ok_col) } else { ("ERR", t.err_col) };
                    ui.add(
                        egui::Label::new(
                            RichText::new(format!("{prefix}: {msg}"))
                                .monospace()
                                .size(9.5)
                                .color(col),
                        )
                        .wrap_mode(egui::TextWrapMode::Wrap),
                    );
                }
            });
        });

    trigger
}

fn format_sci_or_fixed(v: f64) -> String {
    let a = v.abs();
    if a == 0.0 { "0".into() }
    else if !(1e-3..1e5).contains(&a) { format!("{v:.2e}") }
    else if a >= 100.0 { format!("{v:.2}") }
    else if a >= 1.0 { format!("{v:.3}") }
    else { format!("{v:.4}") }
}
