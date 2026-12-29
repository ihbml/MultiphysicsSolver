//! Material Studio modal: Engineering Data library, physics toolbox, property editor, and SimLab.
//! Pure ASCII UI labels, styled strictly from `crate::ui::theme::current_tokens`.

use egui::{Color32, CornerRadius, Margin, RichText, Stroke};

use crate::state::backend_session::BackendAction;
use crate::state::material_studio::{
    MaterialCategoryFilter, MaterialSpecV2, ModelSupportBadge, StudioLeftTab, StudioMainTab,
    ToolboxModelDef, TOOLBOX_MODELS,
};
use crate::state::CockpitState;
use crate::ui::hover_explainer::HoverExplainerState;
use crate::ui::material_property_editor::draw_property_editor;
use crate::ui::material_sim_lab::draw_sim_lab;
use crate::ui::theme::{current_tokens, ThemeTokens};

const CATEGORY_FILTERS: [(MaterialCategoryFilter, &str); 7] = [
    (MaterialCategoryFilter::All, "All"),
    (MaterialCategoryFilter::Gas, "Gas"),
    (MaterialCategoryFilter::Liquid, "Liquid"),
    (MaterialCategoryFilter::Solid, "Solid"),
    (MaterialCategoryFilter::CatalystPorous, "Porous"),
    (MaterialCategoryFilter::Mixture, "Mix"),
    (MaterialCategoryFilter::Custom, "Custom"),
];

pub fn draw_material_studio_modal(ctx: &egui::Context, state: &mut CockpitState, hover: &mut HoverExplainerState) {
    if !state.backend.material_editor_open { return; }
    // Dismiss an open or pending hover explainer before closing Material Studio on Escape.
    if !hover.handle_escape(ctx) && ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
        state.backend.material_editor_open = false;
        return;
    }
    if state.material_studio.materials.is_empty() && !state.materials.is_empty() {
        state.material_studio.hydrate_from_entries(&state.materials);
    }

    let t = current_tokens(ctx);
    let screen = ctx.screen_rect();
    let max_rect = screen.shrink(24.0_f32);
    let (max_w, max_h) = (max_rect.width().max(320.0_f32), max_rect.height().max(260.0_f32));
    let (def_w, def_h) = (1080.0_f32.min(max_w), 680.0_f32.min(max_h));

    let active_ids: Vec<String> = state.active_blocks.iter().map(|b| b.module_id.clone()).collect();
    let compat_warnings = state.material_studio.check_active_module_compatibility(&active_ids);
    let (mut is_open, mut close_clicked, mut save_clicked) = (true, false, false);
    let frame = egui::Frame::new().fill(t.panel).stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2)).inner_margin(Margin::same(10));

    egui::Window::new("Material Studio - Engineering Data")
        .id(egui::Id::new("cfd_material_studio_modal"))
        .open(&mut is_open).order(egui::Order::Foreground).collapsible(false).resizable(false)
        .pivot(egui::Align2::CENTER_CENTER).default_pos(screen.center())
        .fixed_size([def_w, def_h])
        .frame(frame)
        .show(ctx, |ui| {
            let inner_w = (def_w - 20.0_f32).max(280.0_f32);
            ui.set_max_width(inner_w);
            draw_studio_header(ui, &t, state, &compat_warnings);
            ui.add_space(6.0_f32);
            let body_h = (ui.available_height() - 40.0_f32).max(160.0_f32);
            let left_w = 250.0_f32.min((inner_w * 0.30_f32).max(195.0_f32));
            let right_w = (inner_w - left_w - 14.0_f32).max(220.0_f32);

            ui.horizontal_top(|ui| {
                ui.allocate_ui_with_layout(
                    egui::vec2(left_w, body_h),
                    egui::Layout::top_down(egui::Align::Min),
                    |ui| {
                        ui.set_width(left_w);
                        ui.set_max_width(left_w);
                        ui.set_clip_rect(ui.max_rect());
                        draw_left_column(ui, &t, state, hover, body_h);
                    },
                );
                ui.separator();
                ui.allocate_ui_with_layout(
                    egui::vec2(right_w, body_h),
                    egui::Layout::top_down(egui::Align::Min),
                    |ui| {
                        ui.set_width(right_w);
                        ui.set_max_width(right_w);
                        ui.set_clip_rect(ui.max_rect());
                        draw_main_area(ui, &t, state, hover, body_h);
                    },
                );
            });

            ui.add_space(4.0_f32);
            ui.separator();
            ui.add_space(2.0_f32);
            draw_footer(ui, &t, state, &mut close_clicked, &mut save_clicked);
        });

    if save_clicked {
        if let Some(spec) = state.material_studio.to_backend_upsert_json() {
            let name = state.material_studio.selected_material().map(|m| m.name.clone()).unwrap_or_else(|| "material".into());
            state.backend.push_action(BackendAction::UpsertMaterial { spec, persist: true });
            state.material_studio.dirty = false;
            state.material_studio.last_status = format!("Queued save for {name}");
        }
    }
    if close_clicked || !is_open { state.backend.material_editor_open = false; }
}

fn draw_studio_header(ui: &mut egui::Ui, t: &ThemeTokens, state: &CockpitState, compat_warnings: &[String]) {
    let mat = state.material_studio.selected_material();
    egui::Frame::new().fill(t.canvas).stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(10, 6))
        .show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            ui.horizontal(|ui| {
                if let Some(m) = mat {
                    ui.label(RichText::new(&m.name).strong().size(13.5_f32).color(t.text_primary));
                    if state.material_studio.dirty {
                        ui.label(RichText::new("[*]").monospace().size(10.0_f32).color(t.warn_col)).on_hover_text("Unsaved edits");
                    }
                    pill_badge(ui, t, m.category.label(), t.info_col);
                    let (src_lbl, src_col) = if is_builtin(m) { ("Built-in", t.text_muted) } else { (m.source.as_str(), t.ok_col) };
                    pill_badge(ui, t, src_lbl, src_col);
                    if m.tags.iter().any(|tag| tag == "[Simulated RVE]") { pill_badge(ui, t, "Simulated RVE", t.info_col); }
                } else {
                    ui.label(RichText::new("No material selected").strong().size(13.0_f32).color(t.text_muted));
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if compat_warnings.is_empty() {
                        status_traffic_pill(ui, t, "OK", t.ok_col)
                            .on_hover_text("All enabled material models match active physics modules.");
                    } else {
                        let lbl = format!("WARN ({})", compat_warnings.len());
                        status_traffic_pill(ui, t, &lbl, t.warn_col).on_hover_text(compat_warnings.join("\n"));
                    }
                });
            });
            if !compat_warnings.is_empty() {
                ui.add_space(3.0_f32);
                egui::Frame::new().fill(t.warn_col.gamma_multiply(0.12_f32))
                    .stroke(Stroke::new(1.0_f32, t.warn_col.gamma_multiply(0.55_f32)))
                    .corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(6, 3))
                    .show(ui, |ui| {
                        ui.set_min_width(ui.available_width());
                        let txt = format!("Module compatibility: {}", compat_warnings.join(" | "));
                        ui.add(egui::Label::new(RichText::new(txt).size(9.5_f32).color(t.warn_col)).wrap_mode(egui::TextWrapMode::Wrap));
                    });
            }
        });
}

fn draw_left_column(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState, hover: &mut HoverExplainerState, body_h: f32) {
    egui::Frame::new().fill(t.canvas).stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2)).inner_margin(Margin::same(6))
        .show(ui, |ui| {
            ui.set_min_height((body_h - 12.0_f32).max(120.0_f32));
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0_f32;
                let cur = state.material_studio.left_tab;
                if tab_button(ui, t, cur == StudioLeftTab::Library, "Library").clicked() { state.material_studio.left_tab = StudioLeftTab::Library; }
                if tab_button(ui, t, cur == StudioLeftTab::Toolbox, "Toolbox").clicked() { state.material_studio.left_tab = StudioLeftTab::Toolbox; }
            });
            ui.add_space(4.0_f32);
            ui.separator();
            ui.add_space(4.0_f32);
            match state.material_studio.left_tab {
                StudioLeftTab::Library => draw_library_tab(ui, t, state),
                StudioLeftTab::Toolbox => draw_toolbox_tab(ui, t, state, hover),
            }
        });
}

fn draw_library_tab(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = egui::vec2(3.0_f32, 3.0_f32);
        for (filter, label) in CATEGORY_FILTERS {
            let active = state.material_studio.category_filter == filter;
            let btn = egui::Button::new(RichText::new(label).size(9.5_f32).color(if active { t.text_primary } else { t.text_muted }))
                .fill(if active { t.active_pill } else { t.elevated })
                .stroke(Stroke::new(1.0_f32, if active { t.active_border } else { t.hairline }))
                .corner_radius(CornerRadius::same(2));
            if ui.add(btn).clicked() { state.material_studio.category_filter = filter; }
        }
    });
    ui.add_space(4.0_f32);
    ui.add(egui::TextEdit::singleline(&mut state.material_studio.search_query).hint_text("Search materials...").desired_width(ui.available_width()));
    ui.add_space(4.0_f32);

    let has_sel = state.material_studio.selected_material().is_some();
    let sel_builtin = state.material_studio.selected_material().is_some_and(is_builtin);
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 4.0_f32;
        if ui.add(small_btn(t, "+ New", t.ok_col)).clicked() { state.material_studio.new_material(); sync_selected_prop_key(state); }
        if ui.add_enabled(has_sel, small_btn(t, "Clone", t.active_border)).clicked() { state.material_studio.clone_selected(); sync_selected_prop_key(state); }
        let del = ui.add_enabled(has_sel && !sel_builtin, small_btn(t, "Delete", t.err_col.gamma_multiply(0.75_f32)));
        if del.clicked() { state.material_studio.delete_selected(); sync_selected_prop_key(state); }
        if sel_builtin { del.on_hover_text("Built-in entries cannot be deleted; Clone to edit."); }
    });
    ui.add_space(4.0_f32);

    let filter = state.material_studio.category_filter;
    let query = state.material_studio.search_query.trim().to_ascii_lowercase();
    let selected_id = state.material_studio.selected_id.clone();
    let visible: Vec<(String, String, &'static str, &'static str, Color32)> = state.material_studio.materials.iter()
        .filter(|m| {
            let cat_ok = filter == MaterialCategoryFilter::All || m.category == filter || (filter == MaterialCategoryFilter::Custom && !is_builtin(m));
            let txt_ok = query.is_empty() || m.name.to_ascii_lowercase().contains(&query) || m.raw_category.to_ascii_lowercase().contains(&query);
            cat_ok && txt_ok
        })
        .map(|m| {
            let (bt, bc) = if is_builtin(m) { ("Built-in", t.text_muted) } else if m.source == "Cloned" { ("Cloned", t.info_col) } else { ("Custom", t.ok_col) };
            (m.id.clone(), m.name.clone(), m.category.label(), bt, bc)
        })
        .collect();

    let mut next_selected: Option<String> = None;
    let list_h = (ui.available_height() - 4.0_f32).max(80.0_f32);
    egui::ScrollArea::vertical().id_salt("mat_studio_lib_scroll").max_height(list_h).auto_shrink([false, false]).show(ui, |ui| {
        if visible.is_empty() {
            ui.label(RichText::new("No matching materials.").size(10.0_f32).color(t.text_muted));
            return;
        }
        for (id, name, cat_lbl, badge_txt, badge_col) in visible {
            let is_sel = selected_id.as_deref() == Some(id.as_str());
            let resp = egui::Frame::new()
                .fill(if is_sel { t.active_pill } else { t.elevated })
                .stroke(Stroke::new(1.0_f32, if is_sel { t.active_border } else { t.hairline }))
                .corner_radius(CornerRadius::same(2))
                .inner_margin(Margin { left: 8, right: 6, top: 4, bottom: 4 })
                .show(ui, |ui| {
                    ui.set_min_width(ui.available_width());
                    ui.add(egui::Label::new(RichText::new(&name).strong().size(10.5_f32).color(t.text_primary)).truncate());
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(cat_lbl).monospace().size(8.5_f32).color(t.text_muted));
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.label(RichText::new(badge_txt).monospace().size(8.5_f32).color(badge_col));
                        });
                    });
                });
            let r = resp.response.rect;
            if is_sel {
                ui.painter().rect_filled(egui::Rect::from_min_max(r.min, egui::pos2(r.min.x + 3.0_f32, r.max.y)), CornerRadius::same(1), t.primary_cta);
            }
            if ui.interact(r, egui::Id::new(("mat_studio_lib_row", &id)), egui::Sense::click()).clicked() {
                next_selected = Some(id);
            }
            ui.add_space(2.0_f32);
        }
    });
    if let Some(id) = next_selected { state.material_studio.selected_id = Some(id); sync_selected_prop_key(state); }
}

fn draw_toolbox_tab(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState, hover: &mut HoverExplainerState) {
    let q_id = egui::Id::new("mat_studio_toolbox_query");
    let mut query = ui.data_mut(|d| d.get_temp::<String>(q_id)).unwrap_or_default();
    ui.add(egui::TextEdit::singleline(&mut query).hint_text("Search models...").desired_width(ui.available_width()));
    ui.data_mut(|d| d.insert_temp(q_id, query.clone()));
    ui.add_space(3.0_f32);
    ui.label(RichText::new("Hover row for physics card; Alt+click pins.").size(8.5_f32).color(t.text_muted));
    ui.add_space(3.0_f32);

    let ql = query.trim().to_ascii_lowercase();
    let matches_q = |d: &&ToolboxModelDef| {
        ql.is_empty() || d.name.to_ascii_lowercase().contains(&ql)
            || d.group.to_ascii_lowercase().contains(&ql) || d.prop_key.to_ascii_lowercase().contains(&ql)
    };
    let mut groups: Vec<&'static str> = Vec::new();
    for def in TOOLBOX_MODELS.iter().filter(matches_q) {
        if !groups.contains(&def.group) { groups.push(def.group); }
    }

    let has_sel = state.material_studio.selected_material().is_some();
    let mut attach_def: Option<&'static ToolboxModelDef> = None;
    let list_h = (ui.available_height() - 4.0_f32).max(80.0_f32);
    egui::ScrollArea::vertical().id_salt("mat_studio_toolbox_scroll").max_height(list_h).auto_shrink([false, false]).show(ui, |ui| {
        if groups.is_empty() {
            ui.label(RichText::new("No matching toolbox models.").size(10.0_f32).color(t.text_muted));
            return;
        }
        for group in groups {
            ui.add_space(3.0_f32);
            ui.label(RichText::new(group).strong().size(9.5_f32).color(t.text_muted));
            for def in TOOLBOX_MODELS.iter().filter(|d| d.group == group && matches_q(d)) {
                let (short_badge, badge_col) = badge_short(def.badge, t);
                let row_frame = egui::Frame::new().fill(t.elevated).stroke(Stroke::new(1.0_f32, t.hairline))
                    .corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(5, 3))
                    .show(ui, |ui| {
                        ui.set_min_width(ui.available_width());
                        ui.horizontal(|ui| {
                            ui.spacing_mut().item_spacing.x = 4.0_f32;
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                let plus = egui::Button::new(RichText::new("+").strong().size(10.0_f32).color(if has_sel { t.text_primary } else { t.text_muted }))
                                    .fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.active_border))
                                    .corner_radius(CornerRadius::same(2)).min_size(egui::vec2(20.0_f32, 18.0_f32));
                                let plus_resp = ui.add_enabled(has_sel, plus);
                                hover.hover_key(def.explainer_key, &plus_resp);
                                if plus_resp.clicked() { attach_def = Some(def); }
                                plus_resp.on_hover_text(format!("Attach {} to selected material", def.name));

                                let b_resp = pill_badge_resp(ui, t, short_badge, badge_col);
                                hover.hover_key(def.explainer_key, &b_resp);
                                b_resp.on_hover_text(def.badge.label());

                                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                                    let lbl = ui.add(egui::Label::new(RichText::new(def.name).size(9.5_f32).color(t.text_primary)).truncate().sense(egui::Sense::click()));
                                    hover.hover_key(def.explainer_key, &lbl);
                                });
                            });
                        });
                    });
                let row_resp = ui.interact(row_frame.response.rect, egui::Id::new(("mat_studio_tb_row", def.id)), egui::Sense::hover());
                hover.hover_key(def.explainer_key, &row_resp);
                ui.add_space(2.0_f32);
            }
        }
    });
    if let Some(def) = attach_def {
        state.material_studio.attach_toolbox_model(def);
        state.material_studio.main_tab = StudioMainTab::Properties;
    }
}

fn draw_main_area(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState, hover: &mut HoverExplainerState, body_h: f32) {
    ui.vertical(|ui| {
        ui.set_min_height(body_h);
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 6.0_f32;
            let cur = state.material_studio.main_tab;
            if tab_button(ui, t, cur == StudioMainTab::Properties, "Properties & Curves").clicked() { state.material_studio.main_tab = StudioMainTab::Properties; }
            if tab_button(ui, t, cur == StudioMainTab::SimLab, "Simulate Material (Test Lab & RVE)").clicked() { state.material_studio.main_tab = StudioMainTab::SimLab; }
        });
        ui.add_space(4.0_f32);
        ui.separator();
        ui.add_space(4.0_f32);
        let content_h = (ui.available_height() - 4.0_f32).max(120.0_f32);
        egui::ScrollArea::vertical().id_salt("mat_studio_main_scroll").max_height(content_h).auto_shrink([false, false]).show(ui, |ui| {
            match state.material_studio.main_tab {
                StudioMainTab::Properties => draw_property_editor(ui, state, hover),
                StudioMainTab::SimLab => draw_sim_lab(ui, state, hover),
            }
        });
    });
}

fn draw_footer(ui: &mut egui::Ui, t: &ThemeTokens, state: &CockpitState, close_clicked: &mut bool, save_clicked: &mut bool) {
    let status = state.backend.last_material_upsert_msg.as_deref().filter(|s| !s.is_empty()).unwrap_or(state.material_studio.last_status.as_str());
    let sl = status.to_ascii_lowercase();
    let status_col = if sl.starts_with("err") || sl.contains("error") || sl.contains("fail") { t.err_col }
        else if sl.contains("saved") || sl.contains("applied") || sl.contains("loaded") { t.ok_col }
        else { t.text_muted };
    let can_save = state.material_studio.selected_material().is_some();

    ui.horizontal(|ui| {
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            let (fg, bg) = if can_save { (t.primary_cta_fg, t.primary_cta) } else { (t.text_muted, t.elevated) };
            let save_btn = egui::Button::new(RichText::new("Save Material to Backend").strong().size(11.0_f32).color(fg)).fill(bg).stroke(Stroke::NONE).corner_radius(CornerRadius::same(2));
            if ui.add_enabled(can_save, save_btn).clicked() { *save_clicked = true; }
            let close_btn = egui::Button::new(RichText::new("Close").size(11.0_f32).color(t.text_primary)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2));
            if ui.add(close_btn).clicked() { *close_clicked = true; }
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.add(egui::Label::new(RichText::new(status).monospace().size(9.5_f32).color(status_col)).truncate()).on_hover_text(status);
            });
        });
    });
}

fn is_builtin(m: &MaterialSpecV2) -> bool { m.source.eq_ignore_ascii_case("library") }

fn sync_selected_prop_key(state: &mut CockpitState) {
    if let Some(k) = state.material_studio.selected_material().and_then(|m| m.properties.first()).map(|p| p.key.clone()) {
        state.material_studio.selected_prop_key = k;
    }
}

fn badge_short(badge: ModelSupportBadge, t: &ThemeTokens) -> (&'static str, Color32) {
    match badge {
        ModelSupportBadge::NativeCpp20Gpu => ("Native", t.ok_col),
        ModelSupportBadge::OpenFoam => ("Foam", t.warn_col),
        ModelSupportBadge::ExportSpec => ("Export", t.text_muted),
    }
}

fn tab_button(ui: &mut egui::Ui, t: &ThemeTokens, active: bool, label: &str) -> egui::Response {
    let resp = ui.add(
        egui::Button::new(RichText::new(label).strong().size(10.5_f32).color(if active { t.text_primary } else { t.text_muted }))
            .fill(if active { t.active_pill } else { Color32::TRANSPARENT })
            .stroke(Stroke::new(1.0_f32, if active { t.active_border } else { t.hairline }))
            .corner_radius(CornerRadius::same(2)),
    );
    if active {
        let r = resp.rect;
        ui.painter().hline((r.left() + 1.0_f32)..=(r.right() - 1.0_f32), r.bottom() - 1.0_f32, Stroke::new(2.0_f32, t.tab_underline));
    }
    resp
}

fn pill_badge(ui: &mut egui::Ui, t: &ThemeTokens, label: &str, color: Color32) { let _ = pill_badge_resp(ui, t, label, color); }

fn pill_badge_resp(ui: &mut egui::Ui, t: &ThemeTokens, label: &str, color: Color32) -> egui::Response {
    egui::Frame::new().fill(t.elevated).stroke(Stroke::new(1.0_f32, color.gamma_multiply(0.6_f32)))
        .corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(4, 1))
        .show(ui, |ui| { ui.label(RichText::new(label).monospace().size(8.5_f32).color(color)); }).response
}

fn status_traffic_pill(ui: &mut egui::Ui, _t: &ThemeTokens, label: &str, color: Color32) -> egui::Response {
    egui::Frame::new().fill(color.gamma_multiply(0.16_f32)).stroke(Stroke::new(1.0_f32, color.gamma_multiply(0.75_f32)))
        .corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(7, 2))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0_f32;
                let (dot, _) = ui.allocate_exact_size(egui::vec2(7.0_f32, 7.0_f32), egui::Sense::hover());
                ui.painter().circle_filled(dot.center(), 3.0_f32, color);
                ui.label(RichText::new(label).monospace().size(9.5_f32).color(color));
            });
        }).response
}

fn small_btn(t: &ThemeTokens, label: &str, border: Color32) -> egui::Button<'static> {
    egui::Button::new(RichText::new(label).size(9.5_f32).color(t.text_primary))
        .fill(t.elevated).stroke(Stroke::new(1.0_f32, border)).corner_radius(CornerRadius::same(2))
}
