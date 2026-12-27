//! Custom Material Editor modal with solid/gas/liquid thermophysics and orthotropic conductivity.

use egui::{Color32, CornerRadius, Margin, RichText, Stroke};

use crate::state::backend_session::BackendAction;
use crate::state::CockpitState;
use crate::ui::theme::{current_tokens, ThemeTokens};

#[derive(Clone)]
struct MaterialEditorDraft {
    name: String,
    category: String,
    density: f64,
    specific_heat: f64,
    viscosity: f64,
    molecular_weight: f64,
    orthotropic_k: bool,
    k_iso: f64,
    k_tensor: [f64; 3],
    use_sutherland: bool,
    sutherland_as: f64,
    sutherland_ts: f64,
    persist: bool,
}

impl Default for MaterialEditorDraft {
    fn default() -> Self {
        Self {
            name: "Inconel_718_Custom".into(), category: "solid".into(),
            density: 8190.0, specific_heat: 435.0, viscosity: 1.825e-5, molecular_weight: 58.69,
            orthotropic_k: false, k_iso: 11.4, k_tensor: [11.4, 11.4, 22.8],
            use_sutherland: false, sutherland_as: 1.458e-6, sutherland_ts: 110.4, persist: true,
        }
    }
}

#[derive(Default)]
struct MaterialModalActions { close: bool, reset: bool, save: bool }

pub fn draw_material_editor_modal(ctx: &egui::Context, state: &mut CockpitState) {
    if !state.backend.material_editor_open { return; }
    if ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
        state.backend.material_editor_open = false;
        return;
    }

    let t = current_tokens(ctx);
    let draft_id = egui::Id::new("cfd_material_editor_draft");
    let mut draft = ctx.data_mut(|d| d.get_temp::<MaterialEditorDraft>(draft_id)).unwrap_or_default();
    let mut is_open = true;
    let mut act = MaterialModalActions::default();
    let is_fluid = is_fluid_category(&draft.category);
    let stripe = if is_fluid { t.info_col } else { t.warn_col };
    let can_save = !draft.name.trim().is_empty() && draft.density.is_finite() && draft.density > 0.0
        && draft.specific_heat.is_finite() && draft.specific_heat > 0.0;
    let status_msg = state.backend.last_material_upsert_msg.clone();
    let frame = egui::Frame::new().fill(t.panel).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)).inner_margin(Margin::same(12));

    egui::Window::new("Custom Material Editor")
        .id(egui::Id::new("cfd_material_editor_modal"))
        .open(&mut is_open)
        .order(egui::Order::Foreground)
        .collapsible(false)
        .resizable(true)
        .default_width(560.0)
        .min_width(460.0)
        .max_width(760.0)
        .pivot(egui::Align2::CENTER_CENTER)
        .default_pos(ctx.screen_rect().center())
        .frame(frame)
        .show(ctx, |ui| {
            draw_header_card(ui, &t, &draft, is_fluid, stripe);
            ui.add_space(8.0);
            egui::ScrollArea::vertical()
                .id_salt("material_editor_scroll")
                .max_height((ctx.screen_rect().height() - 155.0).max(220.0))
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    draw_identity_card(ui, &t, &mut draft);
                    ui.add_space(6.0);
                    draw_thermophysics_card(ui, &t, &mut draft, is_fluid);
                    ui.add_space(6.0);
                    draw_conductivity_card(ui, &t, &mut draft);

                    if !can_save {
                        ui.add_space(6.0);
                        ui.label(RichText::new("ERR: Name must be non-empty; density and Cp must be > 0.").monospace().size(9.5).color(t.err_col));
                    }
                    if let Some(msg) = &status_msg {
                        ui.add_space(6.0);
                        let lower = msg.to_ascii_lowercase();
                        let col = if lower.starts_with("err") || lower.contains("error") || lower.contains("fail") { t.err_col } else { t.ok_col };
                        egui::Frame::new().fill(t.canvas).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(8, 5)).show(ui, |ui| {
                            ui.set_min_width(ui.available_width());
                            ui.add(egui::Label::new(RichText::new(msg).monospace().size(9.5).color(col)).wrap_mode(egui::TextWrapMode::Wrap));
                        });
                    }
                });

            ui.add_space(6.0);
            ui.separator();
            ui.add_space(2.0);
            draw_footer_bar(ui, &t, can_save, &mut draft.persist, &mut act);
        });

    if act.reset { draft = MaterialEditorDraft::default(); }
    if act.save && can_save {
        let spec = build_material_spec(&draft);
        state.backend.push_action(BackendAction::UpsertMaterial { spec, persist: draft.persist });
    }
    if act.close || !is_open { state.backend.material_editor_open = false; }
    ctx.data_mut(|d| d.insert_temp(draft_id, draft));
}

fn draw_header_card(ui: &mut egui::Ui, t: &ThemeTokens, draft: &MaterialEditorDraft, is_fluid: bool, stripe: Color32) {
    let hdr = egui::Frame::new().fill(t.canvas).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2))
        .inner_margin(Margin { left: 12, right: 10, top: 8, bottom: 8 }).show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            ui.horizontal(|ui| {
                ui.label(RichText::new("Custom Material Definition").strong().size(14.0).color(t.text_primary));
                egui::Frame::new().fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.active_border)).corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(5, 1)).show(ui, |ui| {
                    let tag = if is_fluid { format!("FLUID / {}", draft.category.to_ascii_uppercase()) } else { "SOLID".into() };
                    ui.label(RichText::new(tag).monospace().size(9.5).color(stripe));
                });
            });
            ui.label(RichText::new("Properties are defined in SI units and synced to the backend materials DB.").size(10.5).color(t.text_muted));
        });
    let r = hdr.response.rect;
    ui.painter().rect_filled(egui::Rect::from_min_max(r.min, egui::pos2(r.min.x + 4.0, r.max.y)), 1.0, stripe);
}

fn draw_identity_card(ui: &mut egui::Ui, t: &ThemeTokens, draft: &mut MaterialEditorDraft) {
    card_frame(t).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.label(RichText::new("Identity").strong().size(10.5).color(t.text_muted));
        ui.add_space(4.0);
        let col_w = ((ui.available_width() - 16.0) * 0.5).max(190.0);
        egui::Grid::new("mat_editor_id_grid").num_columns(2).spacing([16.0, 6.0]).show(ui, |ui| {
            ui.allocate_ui_with_layout(egui::vec2(col_w, 22.0), egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.add(egui::TextEdit::singleline(&mut draft.name).desired_width((col_w - 64.0).max(110.0)));
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    ui.label(RichText::new("Name").size(10.5).color(t.text_primary));
                });
            });
            ui.allocate_ui_with_layout(egui::vec2(col_w, 22.0), egui::Layout::right_to_left(egui::Align::Center), |ui| {
                egui::ComboBox::from_id_salt("mat_editor_category").selected_text(draft.category.as_str()).width(120.0).show_ui(ui, |ui| {
                    for cat in ["solid", "gas", "liquid"] {
                        ui.selectable_value(&mut draft.category, cat.into(), cat);
                    }
                });
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    ui.label(RichText::new("Category").size(10.5).color(t.text_primary));
                });
            });
            ui.end_row();
        });
    });
}

fn draw_thermophysics_card(ui: &mut egui::Ui, t: &ThemeTokens, draft: &mut MaterialEditorDraft, is_fluid: bool) {
    card_frame(t).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.label(RichText::new("Thermophysical Properties").strong().size(10.5).color(t.text_muted));
        ui.add_space(4.0);
        let col_w = ((ui.available_width() - 16.0) * 0.5).max(190.0);
        egui::Grid::new("mat_editor_thermo_grid").num_columns(2).spacing([16.0, 6.0]).show(ui, |ui| {
            draw_float_cell(ui, t, col_w, "Density", &mut draft.density, 0.0..=1.0e6, "kg/m^3");
            draw_float_cell(ui, t, col_w, "Specific Heat Cp", &mut draft.specific_heat, 0.0..=1.0e6, "J/(kg*K)");
            ui.end_row();
            draw_float_cell(ui, t, col_w, "Molecular Weight", &mut draft.molecular_weight, 0.001..=1.0e5, "kg/kmol");
            if is_fluid {
                draw_float_cell(ui, t, col_w, "Dynamic Viscosity", &mut draft.viscosity, 1.0e-12..=1.0e4, "Pa*s");
            } else {
                ui.allocate_space(egui::vec2(col_w, 22.0));
            }
            ui.end_row();
        });
        if is_fluid {
            ui.add_space(4.0);
            ui.checkbox(&mut draft.use_sutherland, "Use Sutherland viscosity law");
            if draft.use_sutherland {
                ui.add_space(2.0);
                egui::Grid::new("mat_editor_sutherland_grid").num_columns(2).spacing([16.0, 6.0]).show(ui, |ui| {
                    draw_float_cell(ui, t, col_w, "Sutherland As", &mut draft.sutherland_as, 1.0e-12..=1.0e-2, "Pa*s/K^0.5");
                    draw_float_cell(ui, t, col_w, "Sutherland Ts", &mut draft.sutherland_ts, 0.0..=5000.0, "K");
                    ui.end_row();
                });
            }
        }
    });
}

fn draw_conductivity_card(ui: &mut egui::Ui, t: &ThemeTokens, draft: &mut MaterialEditorDraft) {
    card_frame(t).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.horizontal(|ui| {
            ui.label(RichText::new("Thermal Conductivity").strong().size(10.5).color(t.text_muted));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.checkbox(&mut draft.orthotropic_k, "Orthotropic tensor [kxx, kyy, kzz]");
            });
        });
        ui.add_space(4.0);
        let col_w = ((ui.available_width() - 16.0) * 0.5).max(190.0);
        if draft.orthotropic_k {
            egui::Grid::new("mat_editor_k_tensor_grid").num_columns(2).spacing([16.0, 6.0]).show(ui, |ui| {
                draw_float_cell(ui, t, col_w, "k_xx", &mut draft.k_tensor[0], 0.0..=1.0e5, "W/(m*K)");
                draw_float_cell(ui, t, col_w, "k_yy", &mut draft.k_tensor[1], 0.0..=1.0e5, "W/(m*K)");
                ui.end_row();
                draw_float_cell(ui, t, col_w, "k_zz", &mut draft.k_tensor[2], 0.0..=1.0e5, "W/(m*K)");
                let mean_k = (draft.k_tensor[0] + draft.k_tensor[1] + draft.k_tensor[2]) / 3.0;
                ui.allocate_ui_with_layout(egui::vec2(col_w, 22.0), egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    ui.label(RichText::new(format!("Scalar mean: {} W/(m*K)", format_sci_or_fixed(mean_k))).monospace().size(9.5).color(t.text_muted));
                });
                ui.end_row();
            });
        } else {
            draw_float_cell(ui, t, col_w, "Isotropic k", &mut draft.k_iso, 0.0..=1.0e5, "W/(m*K)");
        }
    });
}

fn draw_footer_bar(ui: &mut egui::Ui, t: &ThemeTokens, can_save: bool, persist: &mut bool, act: &mut MaterialModalActions) {
    ui.horizontal(|ui| {
        let rst = egui::Button::new(RichText::new("Reset Defaults").size(11.0).color(t.text_muted))
            .fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2));
        if ui.add(rst).clicked() { act.reset = true; }
        ui.add_space(6.0);
        ui.checkbox(persist, "Persist to DB");
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            let (fg, bg) = if can_save { (t.primary_cta_fg, t.primary_cta) } else { (t.text_muted, t.elevated) };
            let save = egui::Button::new(RichText::new("Save Material to Backend").strong().size(11.5).color(fg))
                .fill(bg).stroke(Stroke::NONE).corner_radius(CornerRadius::same(2));
            if ui.add_enabled(can_save, save).clicked() { act.save = true; }
            let close = egui::Button::new(RichText::new("Close").size(11.0).color(t.text_primary))
                .fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2));
            if ui.add(close).clicked() { act.close = true; }
        });
    });
}

fn draw_float_cell(ui: &mut egui::Ui, t: &ThemeTokens, col_w: f32, label: &str, val: &mut f64, range: std::ops::RangeInclusive<f64>, unit: &str) {
    let spd = if val.abs() > 0.0 && val.abs() < 1.0e-2 { (val.abs() * 0.02).max(1.0e-12) } else { (val.abs() * 0.01).max(0.01) };
    ui.allocate_ui_with_layout(egui::vec2(col_w, 22.0), egui::Layout::right_to_left(egui::Align::Center), |ui| {
        ui.set_max_width(col_w);
        ui.add_sized([56.0, 18.0], egui::Label::new(RichText::new(unit).monospace().size(8.5).color(t.text_muted)).truncate()).on_hover_text(unit);
        ui.add(egui::DragValue::new(val).range(range).speed(spd).custom_formatter(|n, _| format_sci_or_fixed(n)));
        ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
            ui.add(egui::Label::new(RichText::new(label).size(10.5).color(t.text_primary)).truncate());
        });
    });
}

fn card_frame(t: &ThemeTokens) -> egui::Frame {
    egui::Frame::new().fill(t.canvas).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)).inner_margin(Margin::same(10))
}

fn is_fluid_category(category: &str) -> bool {
    category == "gas" || category == "liquid"
}

fn build_material_spec(draft: &MaterialEditorDraft) -> serde_json::Value {
    let mut obj = serde_json::Map::new();
    obj.insert("name".into(), serde_json::json!(draft.name.trim()));
    obj.insert("category".into(), serde_json::json!(draft.category));
    obj.insert("density".into(), serde_json::json!(draft.density));
    obj.insert("specific_heat".into(), serde_json::json!(draft.specific_heat));
    obj.insert("molecular_weight".into(), serde_json::json!(draft.molecular_weight));
    if is_fluid_category(&draft.category) {
        obj.insert("viscosity".into(), serde_json::json!(draft.viscosity));
        if draft.use_sutherland {
            obj.insert("sutherland_coeffs".into(), serde_json::json!({ "As": draft.sutherland_as, "Ts": draft.sutherland_ts }));
        }
    }
    if draft.orthotropic_k {
        let mean_k = (draft.k_tensor[0] + draft.k_tensor[1] + draft.k_tensor[2]) / 3.0;
        obj.insert("thermal_conductivity_tensor".into(), serde_json::json!(draft.k_tensor));
        obj.insert("thermal_conductivity".into(), serde_json::json!(mean_k));
    } else {
        obj.insert("thermal_conductivity".into(), serde_json::json!(draft.k_iso));
    }
    serde_json::Value::Object(obj)
}

fn format_sci_or_fixed(v: f64) -> String {
    let a = v.abs();
    if a == 0.0 { "0".into() } else if !(1e-3..1e5).contains(&a) { format!("{v:.3e}") } else if a >= 100.0 { format!("{v:.2}") } else if a >= 1.0 { format!("{v:.3}") } else { format!("{v:.4}") }
}
