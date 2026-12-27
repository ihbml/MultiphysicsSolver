//! Post-Processing UI:
//! - Compact nTop-style left operator stack (`Backend Results`, `Field`, `Colormap`,
//!   3D visualization cards via `post_viz_cards`, `Line Probe`, SI calculator)
//! - Bottom plot drawer delegating to `post_engineering_drawer`
//! - Matte-carbon vertical viewport legend sampled bit-for-bit from `build_lut_rgba_ex`
//! All UI labels use strictly pure ASCII characters for bitmap-font safety.

use egui::{Color32, CornerRadius, FontId, Pos2, Rect, RichText, Stroke, StrokeKind};

use crate::render::colormaps::{build_lut_rgba_ex, pick_signal_color, ColormapId};
use crate::state::backend_session::BackendAction;
use crate::state::post_state::ScalarFieldId;
use crate::state::CockpitState;
use crate::ui::post_viz_cards::{draw_post_viz_cards, draw_striped_card, paint_lut_strip};
use crate::ui::theme::{
    current_tokens, matte_toggle, AMBER_GOLD, ELECTRIC_BLUE_TINT, VIBRANT_PINK,
};

const LEGEND_STEPS: usize = 64;
const LEGEND_TICKS: usize = 6;
const PREVIEW_STEPS: usize = 64;

/// Renders the compact nTop-style Post operator cards in the left panel.
pub fn draw_post_operator_stack(ui: &mut egui::Ui, state: &mut CockpitState) {
    ui.spacing_mut().slider_width = 104.0_f32;
    let (mut lut_dirty, mut field_dirty, mut view_dirty) = (false, false, false);

    egui::ScrollArea::vertical()
        .id_salt("post_operator_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            ui.set_max_width(ui.available_width());
        draw_backend_results_card(ui, state);
        ui.add_space(5.0_f32);
        draw_field_card(ui, state, &mut lut_dirty, &mut field_dirty, &mut view_dirty);
        ui.add_space(5.0_f32);
        draw_colormap_card(ui, state, &mut lut_dirty, &mut field_dirty, &mut view_dirty);
        ui.add_space(5.0_f32);
        draw_post_viz_cards(ui, state, &mut lut_dirty, &mut field_dirty, &mut view_dirty);
        ui.add_space(5.0_f32);
        draw_line_probe_card(ui, state, &mut view_dirty);
        ui.add_space(5.0_f32);
        crate::ui::compare_hud::draw_si_calculator_card(ui, state);
    });

    if lut_dirty { state.sci_lut_dirty = true; }
    if field_dirty { state.sci_field_dirty = true; }
    if lut_dirty || field_dirty || view_dirty {
        state.previz_dirty = true;
        state.viewport_dirty = true;
    }
}

fn draw_field_card(
    ui: &mut egui::Ui,
    state: &mut CockpitState,
    lut_dirty: &mut bool,
    field_dirty: &mut bool,
    view_dirty: &mut bool,
) {
    let t = current_tokens(ui.ctx());
    let units = state.backend.display_units;
    draw_striped_card(ui, AMBER_GOLD, |ui| {
        let field = state.post.active_field;
        let unit_si = field.unit();
        let (mut d_lo, disp_unit) = units.si_to_display(unit_si, f64::from(state.post.min_val));
        let (mut d_hi, _) = units.si_to_display(unit_si, f64::from(state.post.max_val));

        ui.horizontal(|ui| {
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let (badge, col, tip) = if state.post.has_real_field {
                    let name = if state.post.loaded_field_name.is_empty() {
                        "Loaded or derived field"
                    } else {
                        state.post.loaded_field_name.as_str()
                    };
                    ("[Real]", t.ok_col, format!("Active real field: {name}"))
                } else {
                    ("[Demo]", t.warn_col, "Synthetic preview field".to_string())
                };
                ui.label(RichText::new(badge).monospace().size(9.5_f32).color(col))
                    .on_hover_text(tip);
                ui.label(RichText::new("Unlit").monospace().size(9.5_f32).color(t.text_muted));
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    let title = format!("Field: {} [{disp_unit}]", field.label());
                    ui.add(
                        egui::Label::new(RichText::new(&title).strong().size(11.5_f32).color(t.text_primary))
                            .truncate(),
                    )
                    .on_hover_text(title);
                });
            });
        });

        let mut next_field = field;
        egui::ComboBox::from_id_salt("post_scalar_field")
            .selected_text(format!("{} [{disp_unit}]", next_field.label()))
            .width(ui.available_width())
            .show_ui(ui, |ui| {
                for f in ScalarFieldId::ALL {
                    let (_, u_lbl) = units.si_to_display(f.unit(), 0.0_f64);
                    ui.selectable_value(&mut next_field, f, format!("{} [{u_lbl}]", f.label()));
                }
            });
        if next_field != state.post.active_field {
            state.post.apply_field_preset(&state.surface, next_field);
            *lut_dirty = true;
            *field_dirty = true;
            *view_dirty = true;
        }

        let speed = ((d_hi - d_lo).abs().max(1.0_f64) * 0.005_f64).max(1.0e-3_f64);
        ui.horizontal(|ui| {
            ui.label(RichText::new("Min").size(10.0_f32).color(t.text_muted));
            if ui.add(egui::DragValue::new(&mut d_lo).speed(speed).max_decimals(3)).changed() {
                state.post.min_val = units.display_to_si(unit_si, d_lo) as f32;
                state.post.auto_range = false;
                if state.post.zero_lock {
                    let lim = state.post.min_val.abs().max(1.0e-6_f32);
                    state.post.min_val = -lim;
                    state.post.max_val = lim;
                } else if state.post.min_val >= state.post.max_val {
                    state.post.max_val = state.post.min_val + 1.0e-4_f32;
                }
                if !state.post.has_real_field { *field_dirty = true; }
                *view_dirty = true;
            }
            ui.label(RichText::new("Max").size(10.0_f32).color(t.text_muted));
            if ui.add(egui::DragValue::new(&mut d_hi).speed(speed).max_decimals(3)).changed() {
                state.post.max_val = units.display_to_si(unit_si, d_hi) as f32;
                state.post.auto_range = false;
                if state.post.zero_lock {
                    let lim = state.post.max_val.abs().max(1.0e-6_f32);
                    state.post.min_val = -lim;
                    state.post.max_val = lim;
                } else if state.post.max_val <= state.post.min_val {
                    state.post.min_val = state.post.max_val - 1.0e-4_f32;
                }
                if !state.post.has_real_field { *field_dirty = true; }
                *view_dirty = true;
            }
        });

        ui.horizontal(|ui| {
            if matte_toggle(ui, state.post.auto_range, "Auto Range").clicked() {
                state.post.auto_range = !state.post.auto_range;
                state.post.rebuild_field_buffers(&state.surface);
                if !state.post.has_real_field { *field_dirty = true; }
                *view_dirty = true;
            }
            if matte_toggle(ui, state.post.zero_lock, "Zero-Lock").clicked() {
                state.post.zero_lock = !state.post.zero_lock;
                if state.post.auto_range {
                    state.post.rebuild_field_buffers(&state.surface);
                } else if state.post.zero_lock {
                    let lim = state.post.min_val.abs().max(state.post.max_val.abs()).max(1.0e-6_f32);
                    state.post.min_val = -lim;
                    state.post.max_val = lim;
                }
                if !state.post.has_real_field { *field_dirty = true; }
                *view_dirty = true;
            }
        });
    });
}

fn draw_colormap_card(
    ui: &mut egui::Ui,
    state: &mut CockpitState,
    lut_dirty: &mut bool,
    field_dirty: &mut bool,
    view_dirty: &mut bool,
) {
    let t = current_tokens(ui.ctx());
    draw_striped_card(ui, AMBER_GOLD, |ui| {
        ui.label(RichText::new(format!("Colormap: {} | Unlit", state.post.colormap.label())).strong().size(11.5_f32).color(t.text_primary));
        let mut next_cmap = state.post.colormap;
        egui::ComboBox::from_id_salt("post_colormap")
            .selected_text(next_cmap.label())
            .width(ui.available_width())
            .show_ui(ui, |ui| {
                for c in ColormapId::ALL { ui.selectable_value(&mut next_cmap, c, c.label()); }
            });
        if next_cmap != state.post.colormap {
            state.post.colormap = next_cmap;
            *lut_dirty = true;
        }

        let (bar_rect, _) = ui.allocate_exact_size(egui::vec2(ui.available_width().max(80.0_f32), 14.0_f32), egui::Sense::hover());
        let lut = build_lut_rgba_ex(state.post.colormap, state.post.discrete_bands, state.post.viz.reverse_lut);
        paint_lut_strip(ui.painter(), bar_rect, &lut, PREVIEW_STEPS, false);
        ui.painter().rect_stroke(bar_rect, CornerRadius::ZERO, Stroke::new(1.0_f32, t.hairline), StrokeKind::Inside);

        ui.horizontal(|ui| {
            let lbl = if state.post.discrete_bands <= 1 { "Bands: Cont.".to_string() } else { format!("Bands: {}", state.post.discrete_bands) };
            ui.allocate_ui_with_layout(egui::vec2(78.0_f32, 18.0_f32), egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.label(RichText::new(lbl).monospace().size(10.0_f32).color(t.text_muted));
            });
            ui.spacing_mut().slider_width = (ui.available_width() - 4.0_f32).max(56.0_f32);
            if ui.add(egui::Slider::new(&mut state.post.discrete_bands, 1..=24).show_value(false)).changed() { *lut_dirty = true; }
        });

        ui.horizontal(|ui| {
            if matte_toggle(ui, state.post.viz.reverse_lut, "Reverse").clicked() {
                state.post.viz.reverse_lut = !state.post.viz.reverse_lut;
                *lut_dirty = true;
                *view_dirty = true;
            }
            if matte_toggle(ui, state.post.viz.log_scale, "Log").clicked() {
                state.post.viz.log_scale = !state.post.viz.log_scale;
                *lut_dirty = true;
                *view_dirty = true;
            }
        });

        ui.horizontal_wrapped(|ui| {
            if ui.checkbox(&mut state.post.show_iso_lines, "Iso-Contour Lines").changed() { *view_dirty = true; }
            if ui.checkbox(&mut state.post.flat_per_cell, "Flat per Cell").changed() {
                state.post.rebuild_field_buffers(&state.surface);
                if !state.post.has_real_field { *field_dirty = true; }
                *view_dirty = true;
            }
            if ui.checkbox(&mut state.post.oor_hatching, "OOR Hatching").changed() { *view_dirty = true; }
            if ui.checkbox(&mut state.post.inject_demo_nan, "Inject Demo NaN").changed() {
                state.post.rebuild_field_buffers(&state.surface);
                *field_dirty = true;
            }
        });

        if !state.post.colormap.is_lstar_monotone() {
            ui.label(RichText::new("WARN: Non-monotone L* (not grayscale-uniform)").size(9.5_f32).color(AMBER_GOLD));
        }
    });
}

fn draw_line_probe_card(ui: &mut egui::Ui, state: &mut CockpitState, view_dirty: &mut bool) {
    let t = current_tokens(ui.ctx());
    let has_mesh = state.backend.active_mesh_id.is_some() || state.backend.active_case_dir.is_some();
    let units = state.backend.display_units;
    draw_striped_card(ui, VIBRANT_PINK, |ui| {
        egui::CollapsingHeader::new(RichText::new("Legacy Line Rake (pA-pB)").strong().size(11.0_f32).color(t.text_primary))
            .id_salt("post_legacy_line_rake_hdr")
            .default_open(false)
            .show(ui, |ui| {
                let lp = &mut state.post.line_probe;
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Rake Active").size(10.0_f32).color(t.text_muted));
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if matte_toggle(ui, lp.enabled, if lp.enabled { "Active" } else { "Off" }).clicked() {
                            lp.enabled = !lp.enabled;
                            *view_dirty = true;
                        }
                    });
                });
                ui.label(RichText::new(format!("pA: [{:+.3}, {:+.3}, {:+.3}] m", lp.point_a[0], lp.point_a[1], lp.point_a[2])).monospace().size(9.5_f32).color(t.text_muted));
                ui.label(RichText::new(format!("pB: [{:+.3}, {:+.3}, {:+.3}] m ({} pts)", lp.point_b[0], lp.point_b[1], lp.point_b[2], lp.n_samples)).monospace().size(9.5_f32).color(t.text_muted));
                if let Some(i) = lp.hovered_sample.filter(|&i| i < lp.xc.len()) {
                    let (tw_disp, tw_u) = units.si_to_display("K", lp.tw[i]);
                    ui.label(RichText::new(format!("x/c {:.3} | Cp {:+.2} | Tw {:.1} {tw_u}", lp.xc[i], lp.cp[i], tw_disp)).monospace().size(10.0_f32).color(VIBRANT_PINK));
                } else {
                    ui.label(RichText::new("Hover Cp plot to inspect rake sample").size(9.5_f32).color(t.text_muted));
                }
                let btn = egui::Button::new(RichText::new("In-Situ Probe (Backend)").size(9.5_f32).color(if has_mesh { t.text_primary } else { t.text_muted }))
                    .min_size(egui::vec2(ui.available_width(), 19.0_f32))
                    .fill(t.active_pill)
                    .stroke(Stroke::new(1.0_f32, if has_mesh { VIBRANT_PINK } else { t.hairline }));
                if ui.add_enabled(has_mesh, btn).clicked() {
                    state.backend.push_action(BackendAction::RunInsituSlice { mode: "line".into() });
                }
                if let Some(msg) = state.backend.last_insitu_slice_summary.as_deref().filter(|m| !m.starts_with("Plane")) {
                    ui.label(RichText::new(msg).monospace().size(9.0_f32).color(t.text_muted));
                }
            });
    });
}

/// Bottom engineering post-processing drawer (delegates to `post_engineering_drawer`).
pub fn draw_post_plot_drawer(ctx: &egui::Context, state: &mut CockpitState) {
    crate::ui::post_engineering_drawer::draw_post_engineering_drawer(ctx, state);
}

/// Matte vertical colorbar on the right edge of `vp_rect` (safely below ViewCube).
pub fn draw_post_legend_overlay(ui: &egui::Ui, vp_rect: Rect, state: &CockpitState) {
    let t = current_tokens(ui.ctx());
    let painter = ui.painter_at(vp_rect);
    let card_w = 156.0_f32;
    let bar_h = (vp_rect.height() * 0.42_f32).clamp(130.0_f32, 220.0_f32);
    let card_h = bar_h + 74.0_f32;
    let top_min = vp_rect.top() + 114.0_f32;
    let bottom_max = (vp_rect.bottom() - 44.0_f32 - card_h).max(top_min);
    let card_rect = Rect::from_min_size(
        Pos2::new(vp_rect.right() - card_w - 12.0_f32, (vp_rect.center().y - card_h * 0.5_f32).clamp(top_min, bottom_max)),
        egui::vec2(card_w, card_h),
    );
    painter.rect_filled(card_rect, CornerRadius::same(2), Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 238));
    painter.rect_stroke(card_rect, CornerRadius::same(2), Stroke::new(1.0_f32, t.hairline), StrokeKind::Inside);

    let (field, units) = (state.post.active_field, state.backend.display_units);
    let unit_si = field.unit();
    let (_, disp_unit) = units.si_to_display(unit_si, 0.0_f64);
    let (lo, hi) = (state.post.min_val, state.post.max_val);
    let use_log = state.post.viz.log_scale && lo > 0.0_f32 && hi > lo;
    let subtitle = if use_log { format!("{} (Unlit | Log)", state.post.colormap.label()) } else { format!("{} (Unlit)", state.post.colormap.label()) };

    painter.text(Pos2::new(card_rect.left() + 8.0_f32, card_rect.top() + 7.0_f32), egui::Align2::LEFT_TOP, format!("{} [{disp_unit}]", field.label()), FontId::proportional(10.5_f32), t.text_primary);
    painter.text(Pos2::new(card_rect.left() + 8.0_f32, card_rect.top() + 21.0_f32), egui::Align2::LEFT_TOP, subtitle, FontId::proportional(9.0_f32), t.text_muted);

    let bar_rect = Rect::from_min_size(Pos2::new(card_rect.left() + 10.0_f32, card_rect.top() + 38.0_f32), egui::vec2(16.0_f32, bar_h));
    let lut = build_lut_rgba_ex(state.post.colormap, state.post.discrete_bands, state.post.viz.reverse_lut);
    paint_lut_strip(&painter, bar_rect, &lut, LEGEND_STEPS, true);
    painter.rect_stroke(bar_rect, CornerRadius::ZERO, Stroke::new(1.0_f32, t.hairline), StrokeKind::Outside);

    let (log_lo, log_hi) = if use_log { (lo.log10(), hi.log10()) } else { (0.0_f32, 1.0_f32) };
    for i in 0..LEGEND_TICKS {
        let frac = (i as f32) / ((LEGEND_TICKS - 1) as f32);
        let y = bar_rect.top() + bar_h * frac;
        painter.line_segment([Pos2::new(bar_rect.right(), y), Pos2::new(bar_rect.right() + 4.0_f32, y)], Stroke::new(1.0_f32, t.active_border));
        let val_si = if use_log { 10.0_f32.powf(log_hi + (log_lo - log_hi) * frac) } else { hi + (lo - hi) * frac };
        let (val_disp, _) = units.si_to_display(unit_si, f64::from(val_si));
        painter.text(Pos2::new(bar_rect.right() + 7.0_f32, y), egui::Align2::LEFT_CENTER, format_tick(val_disp as f32), FontId::monospace(9.5_f32), t.text_primary);
    }

    let foot_y = bar_rect.bottom() + 14.0_f32;
    let (sig_rgb, _) = pick_signal_color(state.post.colormap);
    let swatch = Rect::from_min_size(Pos2::new(card_rect.left() + 10.0_f32, foot_y - 5.0_f32), egui::vec2(10.0_f32, 10.0_f32));
    painter.rect_filled(swatch, CornerRadius::same(1), Color32::from_rgb(sig_rgb[0], sig_rgb[1], sig_rgb[2]));
    painter.text(Pos2::new(swatch.right() + 4.0_f32, foot_y), egui::Align2::LEFT_CENTER, "NaN", FontId::monospace(8.5_f32), t.text_muted);

    let mut pill_right = card_rect.right() - 7.0_f32;
    let draw_pill = |rx: &mut f32, lbl: &str, w: f32, col: Color32| {
        let pill = Rect::from_min_size(Pos2::new(*rx - w, foot_y - 7.0_f32), egui::vec2(w, 14.0_f32));
        painter.rect_filled(pill, CornerRadius::same(2), t.active_pill);
        painter.rect_stroke(pill, CornerRadius::same(2), Stroke::new(1.0_f32, col), StrokeKind::Inside);
        painter.text(pill.center(), egui::Align2::CENTER_CENTER, lbl, FontId::monospace(7.5_f32), col);
        *rx -= w + 3.0_f32;
    };
    if state.post.zero_lock { draw_pill(&mut pill_right, "Zero-Lock", 46.0_f32, ELECTRIC_BLUE_TINT); }
    if state.post.viz.log_scale { draw_pill(&mut pill_right, "LOG", 24.0_f32, AMBER_GOLD); }
    if state.post.viz.reverse_lut { draw_pill(&mut pill_right, "REV", 24.0_f32, VIBRANT_PINK); }
}

fn format_tick(val: f32) -> String {
    let av = val.abs();
    if av >= 10_000.0_f32 || (av > 0.0_f32 && av < 0.01_f32) {
        format!("{val:.2e}")
    } else if av >= 100.0_f32 {
        format!("{val:.1}")
    } else {
        format!("{val:.2}")
    }
}

fn draw_backend_results_card(ui: &mut egui::Ui, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    draw_striped_card(ui, ELECTRIC_BLUE_TINT, |ui| {
        ui.horizontal(|ui| {
            ui.label(RichText::new("Backend Results").strong().size(11.5_f32).color(t.text_primary));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let btn = egui::Button::new(RichText::new("Open Case...").size(9.5_f32).color(t.text_primary))
                    .fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2));
                if ui.add(btn).clicked() {
                    if let Some(dir) = rfd::FileDialog::new().pick_folder() {
                        state.backend.push_action(BackendAction::OpenCaseDir(dir));
                    }
                }
            });
        });
        let case_lbl = state.backend.active_case_dir.as_deref()
            .and_then(|p| p.file_name()).map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| "(no case open)".into());
        ui.label(RichText::new(case_lbl).monospace().size(9.0_f32).color(t.text_muted));

        let cur_time = state.backend.selected_time_dir.clone();
        let mut next_time = cur_time.clone();
        ui.horizontal(|ui| {
            ui.label(RichText::new("Time").size(10.0_f32).color(t.text_muted));
            egui::ComboBox::from_id_salt("post_backend_time")
                .selected_text(if next_time.is_empty() { "(none)" } else { &next_time })
                .width((ui.available_width() - 4.0_f32).max(80.0_f32))
                .show_ui(ui, |ui| {
                    for tm in &state.backend.result_times { ui.selectable_value(&mut next_time, tm.name.clone(), &tm.name); }
                });
        });
        if next_time != cur_time && !next_time.is_empty() {
            state.backend.push_action(BackendAction::ListResultsFields(next_time));
        }

        let cur_field = state.backend.selected_result_field.clone();
        ui.horizontal(|ui| {
            ui.label(RichText::new("Field").size(10.0_f32).color(t.text_muted));
            let sel_txt = state.backend.result_fields.iter().find(|f| f.name == cur_field)
                .map(format_field_meta).unwrap_or_else(|| "(none)".into());
            egui::ComboBox::from_id_salt("post_backend_field")
                .selected_text(sel_txt)
                .width((ui.available_width() - 4.0_f32).max(80.0_f32))
                .show_ui(ui, |ui| {
                    for f in &state.backend.result_fields {
                        ui.selectable_value(&mut state.backend.selected_result_field, f.name.clone(), format_field_meta(f));
                    }
                });
        });

        let can_load = state.backend.active_case_dir.is_some()
            && !state.backend.selected_time_dir.is_empty()
            && !state.backend.selected_result_field.is_empty();
        let load_btn = egui::Button::new(RichText::new("Load Field").size(10.0_f32).color(if can_load { t.text_primary } else { t.text_muted }))
            .min_size(egui::vec2(ui.available_width(), 20.0_f32)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, if can_load { ELECTRIC_BLUE_TINT } else { t.hairline }));
        if ui.add_enabled(can_load, load_btn).clicked() {
            state.backend.push_action(BackendAction::LoadResultField {
                time_dir: state.backend.selected_time_dir.clone(),
                field_name: state.backend.selected_result_field.clone(),
            });
        }
    });
}

fn format_field_meta(f: &crate::ipc::protocol_ops::FieldMetaEntry) -> String {
    if f.dimensions.is_empty() {
        f.name.clone()
    } else {
        let dims: Vec<String> = f.dimensions.iter().map(|d| d.to_string()).collect();
        format!("{} [{}]", f.name, dims.join(" "))
    }
}
