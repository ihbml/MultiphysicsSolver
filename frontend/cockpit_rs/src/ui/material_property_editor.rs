//! Material property editor: scalar summary, 4 input modes, CSV paste, auto-fit, and live plot.
//! Pure ASCII UI labels, styled strictly from `crate::ui::theme::current_tokens`.

use egui::{Color32, CornerRadius, Margin, RichText, Stroke};
use egui_plot::{Corner, Legend, Line, LineStyle, Plot, PlotPoints, Points, VLine};

use crate::calc::si_units::{check_expression, Dim, UnitRegistry, BASE_UNITS};
use crate::state::material_studio::{
    evaluate_property_curve, parse_xy_pairs_csv, run_experiment_auto_fit, validate_table_monotonic,
    InterpMode, MaterialPropertySpec, MaterialSpecV2, ModelSupportBadge, PropertyInputMode, PropertyLawKind,
};
use crate::state::CockpitState;
use crate::ui::display_units::DisplayUnitPrefs;
use crate::ui::hover_explainer::HoverExplainerState;
use crate::ui::theme::{current_tokens, ThemeTokens};

const ALL_LAWS: [(PropertyLawKind, &str); 12] = [
    (PropertyLawKind::Constant, "Constant"),
    (PropertyLawKind::Sutherland, "Sutherland"),
    (PropertyLawKind::Nasa7, "NASA-7 Polynomial"),
    (PropertyLawKind::PengRobinson, "Peng-Robinson EOS"),
    (PropertyLawKind::CarreauYasuda, "Carreau-Yasuda"),
    (PropertyLawKind::YeohHyperelastic, "Yeoh 3-Term"),
    (PropertyLawKind::OgdenHyperelastic, "Ogden 2-Term"),
    (PropertyLawKind::PronyViscoelastic, "Prony Shear Series"),
    (PropertyLawKind::JohnsonCookPlasticity, "Johnson-Cook"),
    (PropertyLawKind::JcaPoroacoustic, "JCA Poroacoustic"),
    (PropertyLawKind::OrthotropicConductivity, "Orthotropic k"),
    (PropertyLawKind::CustomExpression, "Custom Expression"),
];

pub fn draw_property_editor(ui: &mut egui::Ui, state: &mut CockpitState, hover: &mut HoverExplainerState) {
    let t = current_tokens(ui.ctx());
    if state.material_studio.selected_material().is_none() {
        ui.centered_and_justified(|ui| {
            ui.label(RichText::new("Select or create a material in the Library tab.").size(11.5_f32).color(t.text_muted));
        });
        return;
    }

    let units = state.backend.display_units;
    draw_scalar_summary_card(ui, &t, state);
    ui.add_space(6.0_f32);

    let (chips, has_rve_tag, selected_key) = {
        let mat = state.material_studio.selected_material().unwrap();
        let has_rve = mat.tags.iter().any(|tg| tg == "[Simulated RVE]");
        let list: Vec<(String, String, ModelSupportBadge, String, bool)> = mat.properties.iter()
            .map(|p| {
                let is_rve = p.key == "thermal_conductivity" && (has_rve || p.coeffs.iter().any(|(k, _)| k == "k_xx"));
                (p.key.clone(), p.label.clone(), p.badge, p.explainer_key.clone(), is_rve)
            }).collect();
        (list, has_rve, state.material_studio.selected_prop_key.clone())
    };

    let mut next_prop_key: Option<String> = None;
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = egui::vec2(4.0_f32, 4.0_f32);
        for (key, label, badge, explainer, is_rve) in &chips {
            let active = key == &selected_key;
            let (b_txt, b_col) = badge_short(badge, &t);
            let mut txt = format!("{label} [{b_txt}]");
            if *is_rve || (has_rve_tag && key == "thermal_conductivity") { txt.push_str(" [Simulated RVE]"); }
            let fg = if *is_rve { t.info_col } else if active { t.text_primary } else { t.text_muted };
            let btn = egui::Button::new(RichText::new(txt).size(9.5_f32).color(fg))
                .fill(if active { t.active_pill } else { t.elevated })
                .stroke(Stroke::new(1.0_f32, if active { t.active_border } else { b_col.gamma_multiply(0.55_f32) }))
                .corner_radius(CornerRadius::same(2));
            let resp = ui.add(btn);
            hover.hover_key(explainer, &resp);
            if resp.clicked() { next_prop_key = Some(key.clone()); }
        }
    });
    if let Some(k) = next_prop_key { state.material_studio.selected_prop_key = k; }

    let active_key = {
        let sel = state.material_studio.selected_prop_key.clone();
        let resolved = state.material_studio.selected_material()
            .and_then(|m| if m.properties.iter().any(|p| p.key == sel) { Some(sel.clone()) } else { m.properties.first().map(|p| p.key.clone()) })
            .unwrap_or(sel);
        state.material_studio.selected_prop_key = resolved.clone();
        resolved
    };

    let (mut dirty, mut clear_csv_err) = (false, false);
    let mut csv_err: Option<String> = None;
    let mut status_update: Option<String> = None;
    let mut remove_key: Option<String> = None;
    let mut next_after_remove: Option<String> = None;
    let mut plot_snap: Option<MaterialPropertySpec> = None;

    if let Some(mat) = state.material_studio.selected_material_mut() {
        let is_core = matches!(active_key.as_str(), "density" | "specific_heat" | "thermal_conductivity");
        if let Some(prop) = mat.properties.iter_mut().find(|p| p.key == active_key) {
            ui.add_space(6.0_f32);
            card_frame(&t).show(ui, |ui| {
                ui.set_min_width(ui.available_width());
                ui.horizontal(|ui| {
                    let lbl = ui.label(RichText::new(format!("{} [{}]", prop.label, prop.unit)).strong().size(11.5_f32).color(t.text_primary));
                    hover.hover_key(&prop.explainer_key, &lbl);
                    let (_, b_col) = badge_short(&prop.badge, &t);
                    ui.label(RichText::new(prop.badge.label()).monospace().size(9.0_f32).color(b_col));
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if !is_core && ui.add(small_btn(&t, "Remove", t.err_col.gamma_multiply(0.55_f32))).clicked() {
                            remove_key = Some(active_key.clone());
                        }
                        if ui.checkbox(&mut prop.enabled, "Enabled").changed() { dirty = true; }
                    });
                });
                ui.add_space(4.0_f32);
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing.x = 4.0_f32;
                    for (mode, label) in [
                        (PropertyInputMode::Constant, "Constant"),
                        (PropertyInputMode::Tabular, "Tabular"),
                        (PropertyInputMode::Equation, "Equation"),
                        (PropertyInputMode::ExperimentFit, "Experiment -> Fit"),
                    ] {
                        if mode_tab_btn(ui, &t, prop.mode == mode, label).clicked() { prop.mode = mode; dirty = true; }
                    }
                });
                ui.add_space(5.0_f32);
                ui.separator();
                ui.add_space(5.0_f32);

                match prop.mode {
                    PropertyInputMode::Constant => draw_constant_mode(ui, &t, prop, units, hover, &mut dirty),
                    PropertyInputMode::Tabular => draw_tabular_mode(ui, &t, prop, &mut dirty, &mut csv_err, &mut clear_csv_err, &mut status_update),
                    PropertyInputMode::Equation => draw_equation_mode(ui, &t, prop, hover, &mut dirty),
                    PropertyInputMode::ExperimentFit => draw_experiment_fit_mode(ui, &t, prop, &mut dirty, &mut csv_err, &mut clear_csv_err, &mut status_update),
                }
                if let Some(ref err) = csv_err { ui.add_space(4.0_f32); banner(ui, &t, err, t.err_col); }
            });
            if remove_key.is_none() { plot_snap = Some(prop.clone()); }
        }
        if let Some(rk) = remove_key {
            mat.properties.retain(|p| p.key != rk);
            dirty = true;
            next_after_remove = mat.properties.first().map(|p| p.key.clone());
            status_update = Some(format!("Removed property {rk}"));
        }
    }

    if let Some(k) = next_after_remove { state.material_studio.selected_prop_key = k; }
    if clear_csv_err { state.material_studio.csv_import_error = None; }
    if let Some(err) = csv_err { state.material_studio.csv_import_error = Some(err); }
    if let Some(msg) = status_update { state.material_studio.last_status = msg; }
    if dirty { state.material_studio.dirty = true; }

    if let Some(mut snap) = plot_snap {
        ui.add_space(6.0_f32);
        let (mut x_min, mut x_max, mut p_pa) = (snap.x_min, snap.x_max, snap.coeff("p_pa", 101_325.0));
        draw_live_plot_card(ui, &t, &mut snap, &mut x_min, &mut x_max, &mut p_pa);
        let mut plot_dirty = false;
        if let Some(mat) = state.material_studio.selected_material_mut() {
            if let Some(prop) = mat.prop_mut(&snap.key) {
                if (prop.x_min - x_min).abs() > 1e-12 || (prop.x_max - x_max).abs() > 1e-12 {
                    prop.x_min = x_min; prop.x_max = x_max; plot_dirty = true;
                }
                if prop.law == PropertyLawKind::PengRobinson && (prop.coeff("p_pa", 101_325.0) - p_pa).abs() > 1e-9 {
                    prop.set_coeff("p_pa", p_pa); plot_dirty = true;
                }
            }
        }
        if plot_dirty { state.material_studio.dirty = true; }
    }
}

fn draw_scalar_summary_card(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    let builtin = state.material_studio.selected_material().is_some_and(|m| m.source.eq_ignore_ascii_case("library"));
    let mut changed = false;
    card_frame(t).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        if let Some(mat) = state.material_studio.selected_material_mut() {
            ui.horizontal(|ui| {
                ui.label(RichText::new("Core Scalars (SI)").strong().size(10.0_f32).color(t.text_muted));
                if builtin {
                    ui.label(RichText::new("(Built-in read-only - Clone to edit)").size(9.0_f32).color(t.text_muted));
                } else {
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.add(egui::TextEdit::singleline(&mut mat.name).desired_width(150.0_f32)).changed() { changed = true; }
                        ui.label(RichText::new("Name").size(9.5_f32).color(t.text_muted));
                    });
                }
            });
            ui.add_space(3.0_f32);
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing = egui::vec2(10.0_f32, 3.0_f32);
                changed |= draw_scalar_field(ui, t, "rho", "kg/m^3", mat, "density", builtin);
                changed |= draw_scalar_field(ui, t, "Cp", "J/kg-K", mat, "specific_heat", builtin);
                changed |= draw_scalar_field(ui, t, "k", "W/m-K", mat, "thermal_conductivity", builtin);
                if mat.prop("viscosity").is_some() {
                    changed |= draw_scalar_field(ui, t, "mu", "Pa-s", mat, "viscosity", builtin);
                } else {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("M").monospace().size(9.5_f32).color(t.text_muted));
                        if builtin {
                            ui.label(RichText::new(format!("{} kg/kmol", fmt_val(mat.molecular_weight))).monospace().size(9.5_f32).color(t.text_primary));
                        } else {
                            let sp = drag_speed(mat.molecular_weight);
                            if ui.add(egui::DragValue::new(&mut mat.molecular_weight).range(0.001..=1.0e5).speed(sp).custom_formatter(|v, _| fmt_val(v))).changed() { changed = true; }
                            ui.label(RichText::new("kg/kmol").monospace().size(8.5_f32).color(t.text_muted));
                        }
                    });
                }
            });
        }
    });
    if changed { state.material_studio.dirty = true; }
}

fn draw_scalar_field(ui: &mut egui::Ui, t: &ThemeTokens, short: &str, unit: &str, mat: &mut MaterialSpecV2, key: &str, read_only: bool) -> bool {
    let Some(prop) = mat.prop_mut(key) else { return false; };
    let mut dirty = false;
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 3.0_f32;
        ui.label(RichText::new(short).monospace().size(9.5_f32).color(t.text_muted));
        if read_only {
            ui.label(RichText::new(format!("{} {unit}", fmt_val(prop.constant_value))).monospace().size(9.5_f32).color(t.text_primary));
        } else {
            let sp = drag_speed(prop.constant_value);
            if ui.add(egui::DragValue::new(&mut prop.constant_value).range(0.0..=1.0e12).speed(sp).custom_formatter(|v, _| fmt_val(v))).changed() { dirty = true; }
            ui.label(RichText::new(unit).monospace().size(8.5_f32).color(t.text_muted));
        }
    });
    dirty
}

fn draw_constant_mode(ui: &mut egui::Ui, t: &ThemeTokens, prop: &mut MaterialPropertySpec, units: DisplayUnitPrefs, hover: &mut HoverExplainerState, dirty: &mut bool) {
    ui.horizontal(|ui| {
        ui.label(RichText::new("Constant Value (SI)").size(10.0_f32).color(t.text_muted));
        let sp = drag_speed(prop.constant_value);
        let dv = ui.add(egui::DragValue::new(&mut prop.constant_value).range(-1.0e18..=1.0e18).speed(sp).custom_formatter(|v, _| fmt_val(v)));
        hover.hover_key(&prop.explainer_key, &dv);
        if dv.changed() { *dirty = true; }
        ui.label(RichText::new(&prop.unit).monospace().size(9.5_f32).color(t.text_primary));
        if let Some(hint) = conversion_hint(&prop.unit, prop.constant_value, units) {
            ui.label(RichText::new(hint).monospace().size(9.0_f32).color(t.info_col));
        }
    });
}

fn draw_tabular_mode(
    ui: &mut egui::Ui, t: &ThemeTokens, prop: &mut MaterialPropertySpec,
    dirty: &mut bool, csv_err: &mut Option<String>, clear_csv_err: &mut bool, status_update: &mut Option<String>,
) {
    ui.horizontal(|ui| {
        ui.label(RichText::new("Interpolation").size(10.0_f32).color(t.text_muted));
        egui::ComboBox::from_id_salt(("mat_prop_interp", &prop.key)).selected_text(interp_label(prop.interp_mode)).width(110.0_f32).show_ui(ui, |ui| {
            for mode in [InterpMode::Linear, InterpMode::Akima, InterpMode::Pchip, InterpMode::Log] {
                if ui.selectable_value(&mut prop.interp_mode, mode, interp_label(mode)).changed() { *dirty = true; }
            }
        });
        if ui.add(small_btn(t, "+ Row", t.ok_col)).clicked() {
            let (lx, ly) = prop.table_rows.last().copied().unwrap_or((prop.x_min, prop.constant_value));
            prop.table_rows.push((lx + ((prop.x_max - prop.x_min).abs() * 0.1).max(1.0), ly));
            *dirty = true;
        }
    });
    if let Some(warn) = validate_table_monotonic(&prop.table_rows) {
        ui.add_space(3.0_f32);
        banner(ui, t, &format!("Table warning: {warn}"), t.warn_col);
    }
    ui.add_space(3.0_f32);
    let mut remove_idx: Option<usize> = None;
    egui::ScrollArea::vertical().id_salt(("mat_prop_table_scroll", &prop.key)).max_height(125.0_f32).show(ui, |ui| {
        egui::Grid::new(("mat_prop_xy_grid", &prop.key)).num_columns(3).spacing([8.0_f32, 3.0_f32]).show(ui, |ui| {
            ui.label(RichText::new(&prop.axis_label).monospace().size(9.0_f32).color(t.text_muted));
            ui.label(RichText::new(format!("{} [{}]", prop.label, prop.unit)).monospace().size(9.0_f32).color(t.text_muted));
            ui.label("");
            ui.end_row();
            for (i, row) in prop.table_rows.iter_mut().enumerate() {
                let (sp0, sp1) = (drag_speed(row.0), drag_speed(row.1));
                if ui.add(egui::DragValue::new(&mut row.0).speed(sp0).custom_formatter(|v, _| fmt_val(v))).changed() { *dirty = true; }
                if ui.add(egui::DragValue::new(&mut row.1).speed(sp1).custom_formatter(|v, _| fmt_val(v))).changed() { *dirty = true; }
                if ui.add(small_btn(t, "x", t.err_col.gamma_multiply(0.6_f32))).clicked() { remove_idx = Some(i); }
                ui.end_row();
            }
        });
    });
    if let Some(i) = remove_idx { prop.table_rows.remove(i); *dirty = true; }

    ui.add_space(4.0_f32);
    let draft_id = egui::Id::new(("mat_prop_csv_draft", &prop.key));
    let mut draft = ui.data_mut(|d| d.get_temp::<String>(draft_id)).unwrap_or_default();
    ui.label(RichText::new("Paste CSV/Excel (x, y pairs)").size(9.5_f32).color(t.text_muted));
    ui.add(egui::TextEdit::multiline(&mut draft).desired_rows(3).desired_width(ui.available_width()).font(egui::FontId::monospace(9.5_f32)).hint_text("300, 1.85e-5\n400, 2.28e-5"));
    if ui.add(small_btn(t, "Parse CSV", t.info_col)).clicked() {
        match parse_xy_pairs_csv(&draft) {
            Ok(rows) => { let n = rows.len(); prop.table_rows = rows; *clear_csv_err = true; *dirty = true; *status_update = Some(format!("Imported {n} tabular rows")); }
            Err(err) => *csv_err = Some(sanitize_ascii(&err)),
        }
    }
    ui.data_mut(|d| d.insert_temp(draft_id, draft));
}

fn draw_equation_mode(ui: &mut egui::Ui, t: &ThemeTokens, prop: &mut MaterialPropertySpec, hover: &mut HoverExplainerState, dirty: &mut bool) {
    let prev_law = prop.law;
    ui.horizontal(|ui| {
        ui.label(RichText::new("Model Law").size(10.0_f32).color(t.text_muted));
        let combo = egui::ComboBox::from_id_salt(("mat_prop_law", &prop.key)).selected_text(law_label(prop.law)).width(185.0_f32).show_ui(ui, |ui| {
            for (law, lbl) in ALL_LAWS { ui.selectable_value(&mut prop.law, law, lbl); }
        });
        hover.hover_key(&prop.explainer_key, &combo.response);
    });
    if prop.law != prev_law { ensure_law_default_coeffs(prop); *dirty = true; }

    if !prop.coeffs.is_empty() {
        ui.add_space(4.0_f32);
        egui::Grid::new(("mat_prop_coeffs", &prop.key)).num_columns(4).spacing([8.0_f32, 4.0_f32]).show(ui, |ui| {
            let mut col = 0usize;
            for (name, val) in &mut prop.coeffs {
                let lbl = ui.label(RichText::new(name.as_str()).monospace().size(9.5_f32).color(t.text_muted));
                hover.hover_key(&prop.explainer_key, &lbl);
                let sp = drag_speed(*val);
                let dv = ui.add(egui::DragValue::new(val).speed(sp).custom_formatter(|v, _| fmt_val(v)));
                hover.hover_key(&prop.explainer_key, &dv);
                if dv.changed() { *dirty = true; }
                col += 1;
                if col % 2 == 0 { ui.end_row(); }
            }
            if col % 2 == 1 { ui.end_row(); }
        });
    }

    ui.add_space(4.0_f32);
    ui.horizontal(|ui| {
        ui.label(RichText::new("SI Expression").size(9.5_f32).color(t.text_muted));
        let te = egui::TextEdit::singleline(&mut prop.expression).font(egui::FontId::monospace(9.5_f32))
            .hint_text("e.g. mu * (T / 300)^0.7").desired_width((ui.available_width() - 8.0_f32).max(120.0_f32));
        if ui.add(te).on_hover_text("Symbols: p, rho, U, T, mu, kappa, R_air, gamma, yPlus, x, y, z").changed() { *dirty = true; }
    });
    if !prop.expression.trim().is_empty() {
        let reg = UnitRegistry::default();
        match check_expression(&prop.expression, &reg) {
            Ok(typed) => { ui.label(RichText::new(format!("OK: {} [{}]", typed.quantity(), format_dim_ascii(typed.dim))).monospace().size(9.0_f32).color(t.ok_col)); }
            Err(err) => { ui.add(egui::Label::new(RichText::new(format!("ERR: {}", sanitize_ascii(&err.to_string()))).monospace().size(9.0_f32).color(t.err_col)).wrap_mode(egui::TextWrapMode::Wrap)); }
        }
    } else if prop.law == PropertyLawKind::CustomExpression {
        ui.label(RichText::new("Empty expression falls back to built-in parametric law coefficients above.").size(8.5_f32).color(t.text_muted));
    }
}

fn draw_experiment_fit_mode(
    ui: &mut egui::Ui, t: &ThemeTokens, prop: &mut MaterialPropertySpec,
    dirty: &mut bool, csv_err: &mut Option<String>, clear_csv_err: &mut bool, status_update: &mut Option<String>,
) {
    ui.label(RichText::new("Raw experimental (x, y) data (comma, tab, semicolon, or space):").size(9.5_f32).color(t.text_muted));
    ui.add(egui::TextEdit::multiline(&mut prop.experiment_csv_draft).desired_rows(4).desired_width(ui.available_width()).font(egui::FontId::monospace(9.5_f32)).hint_text("1.1, 4.2e4\n1.3, 1.3e5\n1.6, 2.8e5\n2.0, 5.4e5"));
    ui.add_space(3.0_f32);
    ui.horizontal(|ui| {
        if ui.add(small_btn(t, "Load Exp CSV", t.info_col)).clicked() {
            match parse_xy_pairs_csv(&prop.experiment_csv_draft) {
                Ok(rows) => { let n = rows.len(); prop.experiment_rows = rows; *clear_csv_err = true; *dirty = true; *status_update = Some(format!("Loaded {n} experiment points")); }
                Err(err) => *csv_err = Some(sanitize_ascii(&err)),
            }
        }
        if ui.add_enabled(!prop.experiment_rows.is_empty(), small_btn(t, "Auto-Fit", t.ok_col)).clicked() {
            run_experiment_auto_fit(prop);
            *dirty = true;
            if let Some(fit) = &prop.fit_result {
                *status_update = Some(format!("Auto-fit: R^2 = {:.4}, RMSE = {:.3e}", fit.r_squared, fit.rmse));
            }
        }
        ui.label(RichText::new(format!("Loaded points: {}", prop.experiment_rows.len())).monospace().size(9.0_f32).color(t.text_muted));
    });

    if let Some(fit) = &prop.fit_result {
        ui.add_space(5.0_f32);
        let r2_col = if fit.r_squared >= 0.95 { t.ok_col } else if fit.r_squared >= 0.80 { t.warn_col } else { t.err_col };
        let stab_col = if fit.stability_ok { t.ok_col } else { t.err_col };
        egui::Frame::new().fill(t.elevated).stroke(Stroke::new(1.0_f32, stab_col.gamma_multiply(0.55_f32)))
            .corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(8, 5))
            .show(ui, |ui| {
                ui.set_min_width(ui.available_width());
                ui.horizontal_wrapped(|ui| {
                    ui.label(RichText::new(format!("R^2 = {:.5}", fit.r_squared)).monospace().size(9.5_f32).color(r2_col));
                    ui.label(RichText::new("|").monospace().size(9.5_f32).color(t.hairline));
                    ui.label(RichText::new(format!("RMSE = {:.3e}", fit.rmse)).monospace().size(9.5_f32).color(t.text_primary));
                    ui.label(RichText::new("|").monospace().size(9.5_f32).color(t.hairline));
                    ui.label(RichText::new(sanitize_ascii(&fit.stability_note)).monospace().size(9.5_f32).color(stab_col));
                });
                if !fit.fitted_params.is_empty() {
                    let params = fit.fitted_params.iter().map(|(k, v)| format!("{k} = {}", fmt_val(*v))).collect::<Vec<_>>().join("  |  ");
                    ui.label(RichText::new(params).monospace().size(9.0_f32).color(t.text_muted));
                }
            });
    }
}

fn draw_live_plot_card(ui: &mut egui::Ui, t: &ThemeTokens, prop: &mut MaterialPropertySpec, x_min: &mut f64, x_max: &mut f64, p_pa: &mut f64) {
    card_frame(t).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing = egui::vec2(8.0_f32, 3.0_f32);
            ui.label(RichText::new("Live Property Evaluator").strong().size(10.5_f32).color(t.text_primary));
            let (lo_l, hi_l) = if prop.axis_label.contains("T ") { ("T_min [K]", "T_max [K]") } else { ("x_min", "x_max") };
            let (sp_lo, sp_hi, sp_p) = (drag_speed(*x_min), drag_speed(*x_max), drag_speed(*p_pa));
            ui.label(RichText::new(lo_l).size(9.5_f32).color(t.text_muted));
            ui.add(egui::DragValue::new(x_min).speed(sp_lo).custom_formatter(|v, _| fmt_val(v)));
            ui.label(RichText::new(hi_l).size(9.5_f32).color(t.text_muted));
            ui.add(egui::DragValue::new(x_max).speed(sp_hi).custom_formatter(|v, _| fmt_val(v)));
            ui.label(RichText::new("p [Pa]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::DragValue::new(p_pa).range(1.0..=1.0e9).speed(sp_p).custom_formatter(|v, _| fmt_val(v)));
        });
        if *x_max <= *x_min { *x_max = *x_min + 1.0; }
        if prop.law == PropertyLawKind::PengRobinson { prop.set_coeff("p_pa", *p_pa); }

        let (curve, warn) = evaluate_property_curve(prop, *x_min, *x_max, 96);
        if let Some(w) = warn { ui.add_space(3.0_f32); banner(ui, t, &sanitize_ascii(&w), t.warn_col); }
        ui.add_space(4.0_f32);

        let curve_pts: Vec<[f64; 2]> = curve.into_iter().filter(|(x, y)| x.is_finite() && y.is_finite()).map(|(x, y)| [x, y]).collect();
        let is_exp = prop.mode == PropertyInputMode::ExperimentFit;
        let exp_pts: Vec<[f64; 2]> = if is_exp { prop.experiment_rows.iter().copied().filter(|(x, y)| x.is_finite() && y.is_finite()).map(|(x, y)| [x, y]).collect() } else { Vec::new() };
        let fit_pts: Vec<[f64; 2]> = if is_exp {
            prop.fit_result.as_ref().map(|f| f.fitted_curve.iter().copied().filter(|(x, y)| x.is_finite() && y.is_finite()).map(|(x, y)| [x, y]).collect()).unwrap_or_default()
        } else { Vec::new() };
        let t_sol = prop.coeffs.iter().find(|(k, _)| k == "t_solidus_k" || k == "t_sol").map(|(_, v)| *v);
        let t_liq = prop.coeffs.iter().find(|(k, _)| k == "t_liquidus_k" || k == "t_liq").map(|(_, v)| *v);

        Plot::new(("mat_studio_eval_plot", &prop.key))
            .height(195.0_f32).x_axis_label(&prop.axis_label).y_axis_label(format!("{} [{}]", prop.label, prop.unit))
            .label_formatter(|name, pt| format!("{name}\nx = {:.3e}\ny = {:.3e}", pt.x, pt.y))
            .legend(Legend::default().position(Corner::RightTop).background_alpha(0.78_f32).text_style(egui::TextStyle::Small))
            .show(ui, |plot_ui| {
                if !curve_pts.is_empty() { plot_ui.line(Line::new(PlotPoints::new(curve_pts)).color(t.info_col).width(2.0_f32).name("Model Curve")); }
                if !fit_pts.is_empty() { plot_ui.line(Line::new(PlotPoints::new(fit_pts)).color(t.ok_col).width(1.8_f32).style(LineStyle::dashed_dense()).name("OLS Fit")); }
                if !exp_pts.is_empty() { plot_ui.points(Points::new(exp_pts).color(t.warn_col).radius(4.0_f32).name("Exp Data")); }
                if let Some(ts) = t_sol { plot_ui.vline(VLine::new(ts).color(t.info_col.gamma_multiply(0.8_f32)).width(1.2_f32).style(LineStyle::dashed_dense()).name("T_solidus")); }
                if let Some(tl) = t_liq { plot_ui.vline(VLine::new(tl).color(t.err_col.gamma_multiply(0.8_f32)).width(1.2_f32).style(LineStyle::dashed_dense()).name("T_liquidus")); }
            });
    });
}

fn ensure_law_default_coeffs(prop: &mut MaterialPropertySpec) {
    let defaults: &[(&str, f64)] = match prop.law {
        PropertyLawKind::Constant | PropertyLawKind::CustomExpression => &[],
        PropertyLawKind::Sutherland => &[("mu0", 1.716e-5), ("t0", 273.15), ("s", 110.4)],
        PropertyLawKind::Nasa7 => &[("a0", 3.5683962), ("a1", -6.78729429e-4), ("a2", 1.55371476e-6), ("a3", -3.2993706e-12), ("a4", -4.66395387e-13), ("mw", 28.966)],
        PropertyLawKind::PengRobinson => &[("tc", 132.63), ("pc", 3.786e6), ("omega", 0.035), ("mw", 28.966), ("p_pa", 101_325.0)],
        PropertyLawKind::CarreauYasuda => &[("eta0", 0.056), ("eta_inf", 0.00345), ("lambda", 3.313), ("a", 2.0), ("n", 0.3568)],
        PropertyLawKind::YeohHyperelastic => &[("c10", 1.2e5), ("c20", -1.5e4), ("c30", 3.0e3)],
        PropertyLawKind::OgdenHyperelastic => &[("mu1", 4.0e5), ("alpha1", 1.3), ("mu2", 1.5e4), ("alpha2", 5.0)],
        PropertyLawKind::PronyViscoelastic => &[("g0", 2.0e6), ("g1", 0.35), ("tau1", 1.2), ("g2", 0.25), ("tau2", 6.0)],
        PropertyLawKind::JohnsonCookPlasticity => &[("a", 3.5e8), ("b", 2.75e8), ("n", 0.36), ("c", 0.022), ("eps_dot_0", 1.0), ("eps_dot", 1.0)],
        PropertyLawKind::JcaPoroacoustic => &[("phi", 0.94), ("sigma", 2.2e4), ("alpha_inf", 1.08), ("lambda_v", 6.5e-5), ("lambda_th", 1.3e-4)],
        PropertyLawKind::OrthotropicConductivity => &[("k11", 45.0), ("k22", 6.5), ("k33", 6.5), ("theta_deg", 0.0)],
    };
    for &(k, v) in defaults { if !prop.coeffs.iter().any(|(ek, _)| ek == k) { prop.coeffs.push((k.into(), v)); } }
}

fn conversion_hint(unit: &str, v: f64, prefs: DisplayUnitPrefs) -> Option<String> {
    match unit {
        "K" => { let (dv, lbl) = prefs.si_to_display("K", v); Some(if lbl != "K" { format!("(= {dv:.2} {lbl})") } else { format!("(= {:.2} degC)", v - 273.15) }) }
        "Pa" => { let (dv, lbl) = prefs.si_to_display("Pa", v); Some(if lbl != "Pa" { format!("(= {dv:.4} {lbl})") } else { format!("(= {:.4} bar)", v / 100_000.0) }) }
        "m" => { let (dv, lbl) = prefs.si_to_display("m", v); Some(if lbl != "m" { format!("(= {dv:.3} {lbl})") } else { format!("(= {:.3} mm)", v * 1000.0) }) }
        _ => None,
    }
}

fn format_dim_ascii(dim: Dim) -> String {
    let mut parts = Vec::new();
    for (i, &exp) in dim.0.iter().enumerate() {
        if exp.abs() < 1.0e-6 { continue; }
        if (exp - 1.0).abs() < 1.0e-6 { parts.push(BASE_UNITS[i].to_string()); }
        else if (exp.round() - exp).abs() < 1.0e-5 { parts.push(format!("{}^{}", BASE_UNITS[i], exp.round() as i32)); }
        else { parts.push(format!("{}^{exp:.1}", BASE_UNITS[i])); }
    }
    if parts.is_empty() { "1".to_string() } else { parts.join("*") }
}

fn sanitize_ascii(s: &str) -> String { s.chars().map(|c| if c.is_ascii() { c } else { '-' }).collect() }

fn badge_short(badge: &ModelSupportBadge, t: &ThemeTokens) -> (&'static str, Color32) {
    match badge { ModelSupportBadge::NativeCpp20Gpu => ("Native", t.ok_col), ModelSupportBadge::OpenFoam => ("Foam", t.warn_col), ModelSupportBadge::ExportSpec => ("Export", t.text_muted) }
}

fn interp_label(mode: InterpMode) -> &'static str {
    match mode { InterpMode::Linear => "Linear", InterpMode::Akima => "Akima", InterpMode::Pchip => "PCHIP", InterpMode::Log => "Log-Log" }
}

fn law_label(law: PropertyLawKind) -> &'static str { ALL_LAWS.iter().find(|(k, _)| *k == law).map_or("Law", |(_, lbl)| *lbl) }

fn card_frame(t: &ThemeTokens) -> egui::Frame {
    egui::Frame::new().fill(t.canvas).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)).inner_margin(Margin::same(8))
}

fn banner(ui: &mut egui::Ui, _t: &ThemeTokens, msg: &str, color: Color32) {
    egui::Frame::new().fill(color.gamma_multiply(0.12_f32)).stroke(Stroke::new(1.0_f32, color.gamma_multiply(0.6_f32)))
        .corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(6, 3))
        .show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            ui.add(egui::Label::new(RichText::new(msg).monospace().size(9.0_f32).color(color)).wrap_mode(egui::TextWrapMode::Wrap));
        });
}

fn mode_tab_btn(ui: &mut egui::Ui, t: &ThemeTokens, active: bool, label: &str) -> egui::Response {
    let resp = ui.add(
        egui::Button::new(RichText::new(label).size(10.0_f32).color(if active { t.text_primary } else { t.text_muted }))
            .fill(if active { t.active_pill } else { t.elevated })
            .stroke(Stroke::new(1.0_f32, if active { t.active_border } else { t.hairline }))
            .corner_radius(CornerRadius::same(2)),
    );
    if active {
        let r = resp.rect;
        ui.painter().hline((r.left() + 1.0_f32)..=(r.right() - 1.0_f32), r.bottom() - 1.0_f32, Stroke::new(2.0_f32, t.tab_underline));
    }
    resp
}

fn small_btn(t: &ThemeTokens, label: &str, border: Color32) -> egui::Button<'static> {
    egui::Button::new(RichText::new(label).size(9.5_f32).color(t.text_primary))
        .fill(t.elevated).stroke(Stroke::new(1.0_f32, border)).corner_radius(CornerRadius::same(2))
}

fn drag_speed(v: f64) -> f64 { let a = v.abs(); if a == 0.0 { 0.1 } else if a < 1.0e-3 { (a * 0.02).max(1.0e-12) } else { a * 0.01 } }

fn fmt_val(v: f64) -> String {
    let a = v.abs();
    if a == 0.0 { "0".into() } else if !(1.0e-3..1.0e5).contains(&a) { format!("{v:.3e}") } else if a >= 100.0 { format!("{v:.2}") } else if a >= 1.0 { format!("{v:.3}") } else { format!("{v:.4}") }
}
