//! Milestone M4 Compare HUD, Radial Pie Menu, Pareto Front Card & SI Field Calculator.
//!
//! Matches `frontend/design_reference/assets/target_compare_zen_wipe.jpg`:
//! - Top-left KPI delta pill (`ΔCd`, `Δp0 loss`, `ΔTmax`, `η`) + `Pie Menu (Tab)` & `LIC` toggles
//! - Top-right zero-centered `ΔT = T_B - T_A [K] · Cool-Warm` legend below the ViewCube
//! - Interactive A/B Wipe divider line and draggable handle pill
//! - Bottom-left `Pareto Front · Δp_loss vs Cd` compact `egui_plot` card above Scale-Jump HUD
//! - 6-sector matte radial Pie Menu with `#004AFD` hover highlight
//! - nTop-style striped SI Field Calculator card with live 7-exponent dimensional checks

use std::f32::consts::{PI, TAU};

use egui::{Color32, CornerRadius, FontId, Mesh, Pos2, Rect, RichText, Shape, Stroke, StrokeKind};
use egui_plot::{Corner, Legend, Line, Plot, PlotPoints, Points};

use crate::calc::si_eval::evaluate_derived_field_with_loaded;
use crate::calc::{check_expression, UnitRegistry};
use crate::render::colormaps::{build_lut_rgba, ColormapId};
use crate::state::backend_session::BackendAction;
use crate::state::compare_state::{CompareMode, CompareState};
use crate::state::post_state::ScalarFieldId;
use crate::state::{CockpitState, ShadingMode, WorkspaceTab};
use crate::ui::theme::{current_tokens, matte_toggle, ACID_LIME, ELECTRIC_BLUE};

const LEGEND_STEPS: usize = 64;
const PIE_SECTORS: usize = 6;
const PIE_ARC_STEPS: usize = 20;
const PIE_INNER_R: f32 = 34.0_f32;
const PIE_OUTER_R: f32 = 98.0_f32;
const PIE_GAP_RAD: f32 = 0.025_f32;
const DEFAULT_SI_EXPR: &str = "p + 0.5 * rho * dot(U, U)";
const PRESET_PTOTAL: &str = "p + 0.5 * rho * dot(U, U)";
const PRESET_QDYN: &str = "0.5 * rho * dot(U, U)";
const PRESET_BAD: &str = "p + 0.5 * dot(U, U)";

/// Draws all Compare-workspace viewport overlays: KPI delta pill, zero-centered dT legend,
/// interactive A/B Wipe divider + handle pill, and Pareto front plot card.
/// Note: `draw_radial_pie_menu` is called globally by `app.rs` across all workspaces.
pub fn draw_compare_overlays(ui: &mut egui::Ui, vp_rect: Rect, state: &mut CockpitState) {
    draw_kpi_delta_pill(ui, vp_rect, state);
    draw_delta_t_legend(ui, vp_rect, state);
    match state.compare.mode {
        CompareMode::Wipe => draw_compare_divider(ui, vp_rect, state, true),
        CompareMode::Split => draw_compare_divider(ui, vp_rect, state, false),
        CompareMode::DeltaOnly => {}
    }
    draw_pareto_front_card(ui, vp_rect, &state.compare);
}

/// Top-left monospace KPI delta pill paired with compact `Pie Menu (Tab)` and `LIC` toggles.
fn draw_kpi_delta_pill(ui: &mut egui::Ui, vp_rect: Rect, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let (d_cd, d_dp0, d_tmax, d_eta) = state.compare.kpi_deltas();
    let cd_col = if d_cd <= 0.0_f64 { t.ok_col } else { t.warn_col };
    let dp0_col = if d_dp0 <= 0.0_f64 { t.ok_col } else { t.warn_col };
    let tmax_col = if d_tmax <= 0.0_f64 { t.ok_col } else { t.warn_col };
    let eta_col = if d_eta >= 0.0_f64 { t.ok_col } else { t.warn_col };

    let pos = Pos2::new(vp_rect.left() + 12.0_f32, vp_rect.top() + 12.0_f32);
    egui::Area::new(egui::Id::new("compare_kpi_delta_pill"))
        .fixed_pos(pos)
        .order(egui::Order::Foreground)
        .show(ui.ctx(), |ui| {
            ui.vertical(|ui| {
                ui.spacing_mut().item_spacing.y = 4.0_f32;
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 6.0_f32;
                    egui::Frame::new()
                        .fill(Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 235))
                        .stroke(Stroke::new(1.0_f32, t.hairline))
                        .corner_radius(CornerRadius::same(2))
                        .inner_margin(egui::Margin::symmetric(9, 4))
                        .show(ui, |ui| {
                            ui.horizontal(|ui| {
                                ui.spacing_mut().item_spacing.x = 4.0_f32;
                                kpi_segment(ui, "ΔCd:", &format!("{d_cd:+.1} cts"), cd_col);
                                kpi_sep(ui);
                                kpi_segment(ui, "Δp0 loss:", &format!("{d_dp0:+.2}%"), dp0_col);
                                kpi_sep(ui);
                                kpi_segment(ui, "ΔTmax:", &format!("{d_tmax:+.0} K"), tmax_col);
                                kpi_sep(ui);
                                kpi_segment(ui, "η:", &format!("{d_eta:+.2}%"), eta_col);
                                if !state.compare.real_diff_active {
                                    kpi_sep(ui);
                                    ui.label(RichText::new("[Demo]").monospace().size(9.5_f32).color(t.warn_col));
                                }
                            });
                        });

                    egui::Frame::new()
                        .fill(Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 220))
                        .stroke(Stroke::new(1.0_f32, t.hairline))
                        .corner_radius(CornerRadius::same(2))
                        .inner_margin(egui::Margin::symmetric(4, 2))
                        .show(ui, |ui| {
                            ui.horizontal(|ui| {
                                ui.spacing_mut().item_spacing.x = 3.0_f32;
                                if matte_toggle(ui, state.compare.pie_menu_open, "Pie Menu (Tab)").clicked() {
                                    state.compare.pie_menu_open = !state.compare.pie_menu_open;
                                }
                                if matte_toggle(ui, state.compare.show_surface_lic, "LIC").clicked() {
                                    state.compare.show_surface_lic = !state.compare.show_surface_lic;
                                    state.viewport_dirty = true;
                                }
                                let mode_lbl = if state.compare.mode == CompareMode::Split { "Split" } else { "Wipe" };
                                if matte_toggle(ui, state.compare.mode == CompareMode::Split, mode_lbl)
                                    .on_hover_text("Toggle Compare mode: Wipe | Split")
                                    .clicked()
                                {
                                    state.compare.mode = if state.compare.mode == CompareMode::Split {
                                        CompareMode::Wipe
                                    } else {
                                        CompareMode::Split
                                    };
                                    state.viewport_dirty = true;
                                }
                                if state.zen_mode && matte_toggle(ui, false, "Panels").clicked() {
                                    state.zen_mode = false;
                                    state.viewport_dirty = true;
                                }
                            });
                        });
                });

                egui::Frame::new()
                    .fill(Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 220))
                    .stroke(Stroke::new(1.0_f32, t.hairline))
                    .corner_radius(CornerRadius::same(2))
                    .inner_margin(egui::Margin::symmetric(5, 2))
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.spacing_mut().item_spacing.x = 4.0_f32;
                            let n_runs = state.compare.runs.len();
                            if n_runs > 1 {
                                if ui.small_button("<").on_hover_text("Previous Run A").clicked() {
                                    state.compare.run_a_idx = (state.compare.run_a_idx + n_runs - 1) % n_runs;
                                    state.viewport_dirty = true;
                                }
                                ui.label(RichText::new("A").monospace().size(9.5_f32).color(t.info_col));
                                if ui.small_button(">").on_hover_text("Next Run A").clicked() {
                                    state.compare.run_a_idx = (state.compare.run_a_idx + 1) % n_runs;
                                    state.viewport_dirty = true;
                                }
                                if ui.small_button("<").on_hover_text("Previous Run B").clicked() {
                                    state.compare.run_b_idx = (state.compare.run_b_idx + n_runs - 1) % n_runs;
                                    state.viewport_dirty = true;
                                }
                                ui.label(RichText::new("B").monospace().size(9.5_f32).color(t.ok_col));
                                if ui.small_button(">").on_hover_text("Next Run B").clicked() {
                                    state.compare.run_b_idx = (state.compare.run_b_idx + 1) % n_runs;
                                    state.viewport_dirty = true;
                                }
                            }
                            if ui.add(egui::Button::new(RichText::new("Run A...").size(9.5_f32).color(t.text_primary)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2))).clicked() {
                                if let Some(dir) = rfd::FileDialog::new().pick_folder() {
                                    state.backend.push_action(BackendAction::SetCompareRun { slot_b: false, case_dir: dir });
                                }
                            }
                            if ui.add(egui::Button::new(RichText::new("Run B...").size(9.5_f32).color(t.text_primary)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2))).clicked() {
                                if let Some(dir) = rfd::FileDialog::new().pick_folder() {
                                    state.backend.push_action(BackendAction::SetCompareRun { slot_b: true, case_dir: dir });
                                }
                            }
                            egui::ComboBox::from_id_salt("compare_diff_field")
                                .selected_text(state.compare.compare_field_name.as_str())
                                .width(44.0_f32)
                                .show_ui(ui, |ui| {
                                    for fname in ["T", "p", "U"] {
                                        ui.selectable_value(&mut state.compare.compare_field_name, fname.to_string(), fname);
                                    }
                                });
                            let can_diff = state.compare.run_a_case.is_some() && state.compare.run_b_case.is_some();
                            if ui.add_enabled(can_diff, egui::Button::new(RichText::new("Diff").size(9.5_f32).color(if can_diff { t.text_primary } else { t.text_muted })).fill(t.active_pill).stroke(Stroke::new(1.0_f32, if can_diff { t.info_col } else { t.hairline })).corner_radius(CornerRadius::same(2))).clicked() {
                                state.backend.push_action(BackendAction::RunCompareDiff);
                            }
                            if state.compare.real_diff_active {
                                let mode_lbl = state.compare.diff_mapping_mode.as_deref().unwrap_or("real");
                                ui.label(RichText::new(format!("[{mode_lbl}]")).monospace().size(9.0_f32).color(t.ok_col));
                            }
                        });
                    });
            });
        });
}

fn kpi_segment(ui: &mut egui::Ui, label: &str, value: &str, color: Color32) {
    let t = current_tokens(ui.ctx());
    ui.label(RichText::new(label).monospace().size(10.5_f32).color(t.text_muted));
    ui.label(RichText::new(value).monospace().size(10.5_f32).color(color));
}

fn kpi_sep(ui: &mut egui::Ui) {
    let t = current_tokens(ui.ctx());
    ui.label(RichText::new("|").monospace().size(10.0_f32).color(t.active_border));
}

/// Top-right zero-centered `ΔT = T_B - T_A [K] · Cool-Warm` legend below the ViewCube.
fn draw_delta_t_legend(ui: &egui::Ui, vp_rect: Rect, state: &CockpitState) {
    let t = current_tokens(ui.ctx());
    let painter = ui.painter_at(vp_rect);
    let card_w = 178.0_f32;
    let bar_h = (vp_rect.height() * 0.28_f32).clamp(112.0_f32, 168.0_f32);
    let card_h = bar_h + 38.0_f32;
    let top_y = vp_rect.top() + 114.0_f32;
    let card_rect = Rect::from_min_size(
        Pos2::new(vp_rect.right() - card_w - 12.0_f32, top_y),
        egui::vec2(card_w, card_h),
    );

    painter.rect_filled(
        card_rect,
        CornerRadius::same(2),
        Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 238),
    );
    painter.rect_stroke(card_rect, CornerRadius::same(2), Stroke::new(1.0_f32, t.hairline), StrokeKind::Inside);
    painter.text(
        Pos2::new(card_rect.left() + 8.0_f32, card_rect.top() + 7.0_f32),
        egui::Align2::LEFT_TOP,
        "ΔT = T_B - T_A [K] · Cool-Warm",
        FontId::proportional(10.0_f32),
        t.text_primary,
    );

    let bar_rect = Rect::from_min_size(
        Pos2::new(card_rect.left() + 12.0_f32, card_rect.top() + 26.0_f32),
        egui::vec2(16.0_f32, bar_h),
    );
    let lut = build_lut_rgba(ColormapId::MorelandCoolWarm, state.post.discrete_bands);
    let step_h = bar_h / (LEGEND_STEPS as f32);
    for s in 0..LEGEND_STEPS {
        let u = ((s as f32) + 0.5_f32) / (LEGEND_STEPS as f32);
        let tv = 1.0_f32 - u;
        let base = ((tv * 255.0_f32).round() as usize).min(255) * 4;
        let col = Color32::from_rgb(lut[base], lut[base + 1], lut[base + 2]);
        let y0 = bar_rect.top() + (s as f32) * step_h;
        let y1 = if s + 1 == LEGEND_STEPS { bar_rect.bottom() } else { y0 + step_h + 0.5_f32 };
        painter.rect_filled(Rect::from_min_max(Pos2::new(bar_rect.left(), y0), Pos2::new(bar_rect.right(), y1)), CornerRadius::ZERO, col);
    }
    painter.rect_stroke(bar_rect, CornerRadius::ZERO, Stroke::new(1.0_f32, t.hairline), StrokeKind::Outside);

    let lim = state.compare.delta_max_k.abs().max(1.0_f32);
    let ticks = [lim, lim * 0.5_f32, 0.0_f32, -lim * 0.5_f32, -lim];
    for (i, val) in ticks.iter().enumerate() {
        let frac = (i as f32) / 4.0_f32;
        let y = bar_rect.top() + bar_h * frac;
        let tick_col = if i == 2 { t.text_primary } else { t.active_border };
        painter.line_segment([Pos2::new(bar_rect.right(), y), Pos2::new(bar_rect.right() + 5.0_f32, y)], Stroke::new(1.0_f32, tick_col));
        painter.text(
            Pos2::new(bar_rect.right() + 9.0_f32, y),
            egui::Align2::LEFT_CENTER,
            format_delta_tick(*val),
            FontId::monospace(9.5_f32),
            t.text_primary,
        );
    }
}

/// Vertical A/B divider line and matte pill (draggable in Wipe mode, centered in Split mode).
fn draw_compare_divider(ui: &mut egui::Ui, vp_rect: Rect, state: &mut CockpitState, interactive: bool) {
    let t = current_tokens(ui.ctx());
    let x = if interactive {
        vp_rect.left() + state.compare.wipe_pos.clamp(0.08_f32, 0.92_f32) * vp_rect.width()
    } else {
        vp_rect.center().x
    };
    let painter = ui.painter_at(vp_rect);
    let line_col = Color32::from_rgba_unmultiplied(t.text_primary.r(), t.text_primary.g(), t.text_primary.b(), 238);
    let halo_col = Color32::from_rgba_unmultiplied(t.canvas.r(), t.canvas.g(), t.canvas.b(), 150);

    painter.line_segment([Pos2::new(x - 1.5_f32, vp_rect.top()), Pos2::new(x - 1.5_f32, vp_rect.bottom())], Stroke::new(1.0_f32, halo_col));
    painter.line_segment([Pos2::new(x + 1.5_f32, vp_rect.top()), Pos2::new(x + 1.5_f32, vp_rect.bottom())], Stroke::new(1.0_f32, halo_col));
    painter.line_segment([Pos2::new(x, vp_rect.top()), Pos2::new(x, vp_rect.bottom())], Stroke::new(2.0_f32, line_col));

    let label_a = state.compare.run_a().map(|r| r.name.as_str()).unwrap_or("Run A");
    let label_b = state.compare.run_b().map(|r| r.name.as_str()).unwrap_or("Run B");
    let pill_text = format!("< {label_a} | {label_b} (dT) >");
    let galley = painter.layout_no_wrap(pill_text.clone(), FontId::proportional(10.5_f32), t.text_primary);
    let pill_w = (galley.size().x + 22.0_f32).clamp(180.0_f32, vp_rect.width() * 0.65_f32);
    let pill_rect = Rect::from_center_size(Pos2::new(x, vp_rect.center().y), egui::vec2(pill_w, 24.0_f32));

    let mut dragged_dx = 0.0_f32;
    egui::Area::new(egui::Id::new("compare_wipe_handle_area"))
        .fixed_pos(pill_rect.min)
        .order(egui::Order::Foreground)
        .show(ui.ctx(), |ui| {
            let sense = if interactive { egui::Sense::drag() } else { egui::Sense::hover() };
            let (rect, resp) = ui.allocate_exact_size(pill_rect.size(), sense);
            let is_active = interactive && (resp.hovered() || resp.dragged());
            if interactive {
                let resp = resp.on_hover_cursor(egui::CursorIcon::ResizeHorizontal);
                if resp.dragged() {
                    dragged_dx += resp.drag_delta().x;
                }
            }
            let p = ui.painter();
            let base = if is_active { t.active_pill } else { t.panel };
            let border = if is_active { t.info_col } else { t.active_border };
            p.rect_filled(rect, CornerRadius::same(2), Color32::from_rgba_unmultiplied(base.r(), base.g(), base.b(), 240));
            p.rect_stroke(rect, CornerRadius::same(2), Stroke::new(1.0_f32, border), StrokeKind::Inside);
            p.text(rect.center(), egui::Align2::CENTER_CENTER, pill_text, FontId::proportional(10.5_f32), t.text_primary);
        });

    if interactive {
        let line_hit = Rect::from_min_max(Pos2::new(x - 6.0_f32, vp_rect.top()), Pos2::new(x + 6.0_f32, vp_rect.bottom()));
        let line_resp = ui
            .interact(line_hit, ui.id().with("compare_wipe_line_drag"), egui::Sense::drag())
            .on_hover_cursor(egui::CursorIcon::ResizeHorizontal);
        if line_resp.dragged() {
            dragged_dx += line_resp.drag_delta().x;
        }
        if dragged_dx.abs() > 0.0_f32 {
            let next = (state.compare.wipe_pos + dragged_dx / vp_rect.width().max(1.0_f32)).clamp(0.08_f32, 0.92_f32);
            if (next - state.compare.wipe_pos).abs() > 1.0e-5_f32 {
                state.compare.wipe_pos = next;
                state.viewport_dirty = true;
            }
        }
    }
}

/// Bottom-left `Pareto Front · Δp_loss vs Cd` compact `egui_plot` card above Scale-Jump HUD.
fn draw_pareto_front_card(ui: &mut egui::Ui, vp_rect: Rect, compare: &CompareState) {
    let t = current_tokens(ui.ctx());
    let pos = Pos2::new(vp_rect.left() + 12.0_f32, (vp_rect.bottom() - 216.0_f32).max(vp_rect.top() + 56.0_f32));
    let mut non_pareto: Vec<[f64; 2]> = Vec::new();
    let mut pareto: Vec<[f64; 2]> = Vec::new();
    for (idx, run) in compare.runs.iter().enumerate() {
        let pt = [run.cd_counts, run.dp0_loss_pct];
        if run.pareto_optimal {
            pareto.push(pt);
        } else if idx != compare.run_a_idx && idx != compare.run_b_idx {
            non_pareto.push(pt);
        }
    }
    pareto.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let pareto_line = pareto.clone();
    let run_a_pt = compare.runs.get(compare.run_a_idx).map(|r| vec![[r.cd_counts, r.dp0_loss_pct]]);
    let run_b_pt = compare.runs.get(compare.run_b_idx).map(|r| vec![[r.cd_counts, r.dp0_loss_pct]]);

    egui::Area::new(egui::Id::new("compare_pareto_front_card"))
        .fixed_pos(pos)
        .order(egui::Order::Foreground)
        .show(ui.ctx(), |ui| {
            egui::Frame::new()
                .fill(Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 238))
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .corner_radius(CornerRadius::same(2))
                .inner_margin(egui::Margin::same(7))
                .show(ui, |ui| {
                    ui.set_width(244.0_f32);
                    ui.label(RichText::new("Pareto Front · Δp_loss vs Cd").strong().size(10.5_f32).color(t.text_primary));
                    ui.add_space(2.0_f32);
                    Plot::new("compare_pareto_plot")
                        .width(244.0_f32)
                        .height(138.0_f32)
                        .include_x(128.0_f64)
                        .include_x(156.0_f64)
                        .include_y(2.95_f64)
                        .include_y(4.05_f64)
                        .x_axis_label("Cd (cts)")
                        .y_axis_label("Δp_loss (%)")
                        .legend(Legend::default().position(Corner::RightTop).background_alpha(0.75_f32).text_style(egui::TextStyle::Small))
                        .label_formatter(|name, pt| format!("{name}\nCd: {:.1} cts\nΔp0: {:.2}%", pt.x, pt.y))
                        .show(ui, |plot_ui| {
                            if !non_pareto.is_empty() {
                                plot_ui.points(Points::new(PlotPoints::new(non_pareto)).color(t.text_muted.gamma_multiply(0.8_f32)).radius(2.5_f32));
                            }
                            if !pareto_line.is_empty() {
                                plot_ui.line(Line::new(PlotPoints::new(pareto_line)).color(t.info_col.gamma_multiply(0.85_f32)).width(1.5_f32));
                                plot_ui.points(Points::new(PlotPoints::new(pareto)).color(t.info_col).radius(2.9_f32));
                            }
                            if let Some(pts) = run_a_pt {
                                plot_ui.points(Points::new(PlotPoints::new(pts)).color(ELECTRIC_BLUE).radius(4.8_f32).name("Run A"));
                            }
                            if let Some(pts) = run_b_pt {
                                plot_ui.points(Points::new(PlotPoints::new(pts)).color(ACID_LIME).radius(4.8_f32).name("Run B"));
                            }
                        });
                });
        });
}

/// 6-sector matte radial Pie Menu centered inside `vp_rect` (or at `state.compare.pie_center`).
/// Invoked globally by `app.rs` across all workspaces when `Tab` is pressed.
pub fn draw_radial_pie_menu(ui: &mut egui::Ui, vp_rect: Rect, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let pad = PIE_OUTER_R + 14.0_f32;
    let raw_c = if state.compare.pie_center[0] > 1.0_f32 && state.compare.pie_center[1] > 1.0_f32 {
        Pos2::new(state.compare.pie_center[0], state.compare.pie_center[1])
    } else {
        Pos2::new(vp_rect.center().x + vp_rect.width() * 0.23_f32, vp_rect.center().y)
    };
    let min_x = (vp_rect.left() + pad).min(vp_rect.center().x);
    let max_x = (vp_rect.right() - pad).max(min_x);
    let min_y = (vp_rect.top() + pad).min(vp_rect.center().y);
    let max_y = (vp_rect.bottom() - pad).max(min_y);
    let center = Pos2::new(raw_c.x.clamp(min_x, max_x), raw_c.y.clamp(min_y, max_y));
    let menu_rect = Rect::from_center_size(center, egui::vec2(PIE_OUTER_R * 2.0_f32 + 8.0_f32, PIE_OUTER_R * 2.0_f32 + 8.0_f32));

    let labels = ["Unlit Field", "Surface LIC", "Section Cut", "Line Probe", "A/B Wipe", "MatCap"];
    let active_flags = [
        state.shading == ShadingMode::UnlitScientific,
        state.compare.show_surface_lic,
        state.post.section_plane.enabled,
        state.post.line_probe.enabled,
        state.compare.mode == CompareMode::Wipe,
        state.shading == ShadingMode::MatCap,
    ];
    let step = TAU / (PIE_SECTORS as f32);
    let start_offset = -PI * 0.5_f32 - step * 0.5_f32;
    let mut clicked_sector: Option<usize> = None;
    let mut close_menu = ui.ctx().input(|i| i.key_pressed(egui::Key::Escape));

    egui::Area::new(egui::Id::new("compare_radial_pie_menu"))
        .fixed_pos(menu_rect.min)
        .order(egui::Order::Foreground)
        .show(ui.ctx(), |ui| {
            let (rect, resp) = ui.allocate_exact_size(menu_rect.size(), egui::Sense::click());
            let c = rect.center();
            let pointer = resp.hover_pos().or_else(|| ui.ctx().input(|i| i.pointer.hover_pos()));
            let hovered = pointer.and_then(|pt| {
                let dx = pt.x - c.x;
                let dy = pt.y - c.y;
                let dist = (dx * dx + dy * dy).sqrt();
                if (PIE_INNER_R..=PIE_OUTER_R).contains(&dist) {
                    let rel = (dy.atan2(dx) - start_offset).rem_euclid(TAU);
                    Some(((rel / step).floor() as usize).min(PIE_SECTORS - 1))
                } else {
                    None
                }
            });

            let p = ui.painter();
            for i in 0..PIE_SECTORS {
                let a0 = start_offset + (i as f32) * step + PIE_GAP_RAD * 0.5_f32;
                let a1 = start_offset + ((i + 1) as f32) * step - PIE_GAP_RAD * 0.5_f32;
                let is_hov = hovered == Some(i);
                let fill = if is_hov {
                    Color32::from_rgba_unmultiplied(t.primary_cta.r(), t.primary_cta.g(), t.primary_cta.b(), 228)
                } else if active_flags[i] {
                    Color32::from_rgba_unmultiplied(t.active_pill.r(), t.active_pill.g(), t.active_pill.b(), 242)
                } else {
                    Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 232)
                };
                let stroke = if is_hov {
                    Stroke::new(1.2_f32, t.info_col)
                } else if active_flags[i] {
                    Stroke::new(1.4_f32, t.info_col)
                } else {
                    Stroke::new(1.0_f32, t.hairline)
                };
                paint_annular_sector(p, c, PIE_INNER_R, PIE_OUTER_R, a0, a1, fill, stroke);

                let mid_a = 0.5_f32 * (a0 + a1);
                let mid_r = 0.5_f32 * (PIE_INNER_R + PIE_OUTER_R);
                let text_pos = Pos2::new(c.x + mid_a.cos() * mid_r, c.y + mid_a.sin() * mid_r);
                let txt_col = if is_hov { t.primary_cta_fg } else { t.text_primary };
                p.text(text_pos, egui::Align2::CENTER_CENTER, labels[i], FontId::proportional(10.5_f32), txt_col);
            }

            // Center matte hub with reticle crosshair
            p.circle_filled(c, PIE_INNER_R - 2.0_f32, Color32::from_rgba_unmultiplied(t.canvas.r(), t.canvas.g(), t.canvas.b(), 228));
            p.circle_stroke(c, PIE_INNER_R - 2.0_f32, Stroke::new(1.0_f32, t.hairline));
            let ret = Stroke::new(1.0_f32, t.text_muted);
            p.line_segment([Pos2::new(c.x - 6.0_f32, c.y), Pos2::new(c.x + 6.0_f32, c.y)], ret);
            p.line_segment([Pos2::new(c.x, c.y - 6.0_f32), Pos2::new(c.x, c.y + 6.0_f32)], ret);

            if resp.clicked() {
                if let Some(idx) = hovered {
                    clicked_sector = Some(idx);
                } else if let Some(pt) = resp.interact_pointer_pos() {
                    if (pt - c).length() < PIE_INNER_R {
                        close_menu = true;
                    }
                }
            }
        });

    if let Some(idx) = clicked_sector {
        apply_pie_action(state, idx);
        close_menu = true;
    }
    if close_menu {
        state.compare.pie_menu_open = false;
    }
}

fn apply_pie_action(state: &mut CockpitState, idx: usize) {
    match idx {
        0 => {
            state.shading = ShadingMode::UnlitScientific;
            state.sci_lut_dirty = true;
            state.last_status_msg = "View: Unlit Scientific field".to_string();
        }
        1 => {
            state.compare.show_surface_lic = !state.compare.show_surface_lic;
            state.last_status_msg = format!("Surface LIC: {}", if state.compare.show_surface_lic { "On" } else { "Off" });
        }
        2 => {
            state.post.section_plane.enabled = !state.post.section_plane.enabled;
            state.previz_dirty = true;
            state.last_status_msg = format!("Section Cut: {}", if state.post.section_plane.enabled { "On" } else { "Off" });
        }
        3 => {
            state.post.line_probe.enabled = !state.post.line_probe.enabled;
            state.previz_dirty = true;
            state.last_status_msg = format!("Line Probe: {}", if state.post.line_probe.enabled { "On" } else { "Off" });
        }
        4 => {
            state.compare.mode = CompareMode::Wipe;
            state.set_tab(WorkspaceTab::Compare);
            state.last_status_msg = "View: Comparative A/B Wipe".to_string();
        }
        _ => {
            state.shading = ShadingMode::MatCap;
            state.last_status_msg = "View: Studio MatCap".to_string();
        }
    }
    state.viewport_dirty = true;
}

#[allow(clippy::too_many_arguments)]
fn paint_annular_sector(
    painter: &egui::Painter,
    center: Pos2,
    r_in: f32,
    r_out: f32,
    a0: f32,
    a1: f32,
    fill: Color32,
    stroke: Stroke,
) {
    let mut mesh = Mesh::default();
    let mut inner_pts: Vec<Pos2> = Vec::with_capacity(PIE_ARC_STEPS + 1);
    let mut outer_pts: Vec<Pos2> = Vec::with_capacity(PIE_ARC_STEPS + 1);
    for i in 0..=PIE_ARC_STEPS {
        let frac = (i as f32) / (PIE_ARC_STEPS as f32);
        let (sa, ca) = (a0 + (a1 - a0) * frac).sin_cos();
        let pi = Pos2::new(center.x + ca * r_in, center.y + sa * r_in);
        let po = Pos2::new(center.x + ca * r_out, center.y + sa * r_out);
        inner_pts.push(pi);
        outer_pts.push(po);
        mesh.colored_vertex(pi, fill);
        mesh.colored_vertex(po, fill);
    }
    for i in 0..PIE_ARC_STEPS {
        let b = (i * 2) as u32;
        mesh.add_triangle(b, b + 1, b + 3);
        mesh.add_triangle(b, b + 3, b + 2);
    }
    painter.add(Shape::mesh(mesh));
    for i in 0..PIE_ARC_STEPS {
        painter.line_segment([inner_pts[i], inner_pts[i + 1]], stroke);
        painter.line_segment([outer_pts[i], outer_pts[i + 1]], stroke);
    }
    painter.line_segment([inner_pts[0], outer_pts[0]], stroke);
    painter.line_segment([inner_pts[PIE_ARC_STEPS], outer_pts[PIE_ARC_STEPS]], stroke);
}

/// Compact nTop-style striped SI Field Calculator card with live 7-exponent dimensional checking.
pub fn draw_si_calculator_card(ui: &mut egui::Ui, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let expr_id = egui::Id::new("si_calc_expr_text");
    let res_tag_id = egui::Id::new("si_calc_last_result");
    let mut expr = ui.data_mut(|d| {
        d.get_temp::<String>(expr_id).unwrap_or_else(|| DEFAULT_SI_EXPR.to_string())
    });
    let mut last_res = ui.data_mut(|d| d.get_temp::<(bool, String)>(res_tag_id));
    let reg = UnitRegistry::default();
    let frame = egui::Frame::new()
        .fill(t.elevated)
        .stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(egui::Margin { left: 10, right: 7, top: 6, bottom: 6 });

    let resp = frame.show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.horizontal(|ui| {
            ui.label(RichText::new("SI Field Calculator").strong().size(11.5_f32).color(t.text_primary));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.label(RichText::new("7-dim SI").monospace().size(9.5_f32).color(t.info_col));
            });
        });
        ui.add(
            egui::TextEdit::singleline(&mut expr)
                .font(FontId::monospace(10.0_f32))
                .desired_width(ui.available_width()),
        );
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 3.0_f32;
            for (lbl, preset) in [("p_total", PRESET_PTOTAL), ("q_dyn", PRESET_QDYN), ("Bad (p+½U²)", PRESET_BAD)] {
                if matte_toggle(ui, expr.trim() == preset, lbl).clicked() {
                    expr = preset.to_string();
                }
            }
        });

        let check = check_expression(&expr, &reg);
        let is_valid = check.is_ok();
        let target_unit_si = match &check {
            Ok(typed) => typed.dim.to_string(),
            Err(_) => "-".to_string(),
        };
        match check {
            Ok(typed) => {
                ui.label(RichText::new(format!("OK {} {}", typed.quantity(), typed.dim)).monospace().size(9.5_f32).color(t.ok_col));
            }
            Err(err) => {
                ui.add(
                    egui::Label::new(
                        RichText::new(format!("ERR {err}")).monospace().size(9.0_f32).color(t.err_col),
                    )
                    .wrap_mode(egui::TextWrapMode::Wrap),
                );
            }
        }

        let eval_btn = egui::Button::new(RichText::new("Evaluate to Viewport").size(10.5_f32).color(if is_valid { t.text_primary } else { t.text_muted }))
            .fill(if is_valid { t.active_pill } else { t.elevated })
            .stroke(Stroke::new(1.0_f32, if is_valid { t.info_col } else { t.hairline }))
            .corner_radius(CornerRadius::same(2))
            .min_size(egui::vec2(ui.available_width(), 22.0_f32));
        if ui.add_enabled(is_valid, eval_btn).clicked() {
            match evaluate_derived_field_with_loaded(
                &expr,
                &state.surface,
                &state.post.loaded_field_name,
                &state.post.loaded_field_raw,
                &state.post.cell_vectors,
            ) {
                Ok((typed, vert, cell, used_loaded)) => {
                    let (lo, hi) = finite_bounds(&vert, &cell, state.post.zero_lock);
                    if typed.quantity() == "Pressure" {
                        state.post.active_field = ScalarFieldId::Pressure;
                    } else if typed.quantity() == "Temperature" {
                        state.post.active_field = ScalarFieldId::Temperature;
                    } else if typed.quantity() == "Velocity" {
                        state.post.active_field = ScalarFieldId::VelocityMag;
                    }
                    state.post.set_real_field(expr.clone(), None, vert, cell, lo, hi);
                    state.shading = ShadingMode::UnlitScientific;
                    state.custom_field_upload_pending = true;
                    state.sci_field_dirty = false;
                    state.sci_lut_dirty = true;
                    state.viewport_dirty = true;
                    let src_tag = if used_loaded { "[Real]" } else { "[Demo]" };
                    let summary = format!("{src_tag} {} [{lo:.2e} .. {hi:.2e}]", typed.quantity());
                    state.last_status_msg = format!("Derived {summary}");
                    last_res = Some((used_loaded, summary));
                }
                Err(err) => {
                    state.last_status_msg = format!("SI eval error: {err}");
                }
            }
        }
        if let Some((used_real, ref msg)) = last_res {
            let col = if used_real { t.ok_col } else { t.warn_col };
            ui.label(RichText::new(msg).monospace().size(9.0_f32).color(col));
        }

        let can_verify = !expr.trim().is_empty();
        let verify_btn = egui::Button::new(
            RichText::new("Verify Backend")
                .size(10.0_f32)
                .color(if can_verify { t.text_primary } else { t.text_muted }),
        )
        .fill(t.active_pill)
        .stroke(Stroke::new(1.0_f32, if can_verify { t.active_border } else { t.hairline }))
        .corner_radius(CornerRadius::same(2))
        .min_size(egui::vec2(ui.available_width(), 20.0_f32));
        if ui.add_enabled(can_verify, verify_btn).clicked() {
            state.backend.push_action(BackendAction::ValidateExpression {
                expression: expr.clone(),
                target_unit_si,
            });
        }

        if let Some((ok, summary)) = &state.backend.last_expression_check {
            let (label, col) = if *ok {
                (format!("Backend OK: {summary}"), t.ok_col)
            } else {
                (format!("Backend ERR: {summary}"), t.err_col)
            };
            ui.add(
                egui::Label::new(RichText::new(label).monospace().size(9.0_f32).color(col))
                    .wrap_mode(egui::TextWrapMode::Wrap),
            );
        }
    });

    let r = resp.response.rect;
    ui.painter().rect_filled(Rect::from_min_max(r.min, Pos2::new(r.min.x + 4.0_f32, r.max.y)), CornerRadius::same(1), t.info_col);
    ui.data_mut(|d| {
        d.insert_temp(expr_id, expr);
        if let Some(res) = last_res {
            d.insert_temp(res_tag_id, res);
        }
    });
}

fn finite_bounds(vert: &[f32], cell: &[f32], zero_lock: bool) -> (f32, f32) {
    let src = if !vert.is_empty() { vert } else { cell };
    let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
    for &v in src {
        if v.is_finite() {
            lo = lo.min(v);
            hi = hi.max(v);
        }
    }
    if !lo.is_finite() || !hi.is_finite() {
        return (0.0_f32, 1.0_f32);
    }
    if (hi - lo).abs() < 1.0e-6_f32 {
        hi = lo + 1.0_f32;
    }
    if zero_lock {
        let lim = lo.abs().max(hi.abs()).max(1.0e-6_f32);
        (-lim, lim)
    } else {
        (lo, hi)
    }
}

fn format_delta_tick(val: f32) -> String {
    if val.abs() < 1.0e-4_f32 {
        "0".to_string()
    } else if (val - val.round()).abs() < 1.0e-3_f32 {
        format!("{:+.0}", val.round())
    } else {
        format!("{val:+.1}")
    }
}
