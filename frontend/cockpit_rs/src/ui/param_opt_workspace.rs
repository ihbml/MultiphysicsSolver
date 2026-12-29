//! Parameter & Optimization drawer rendered on `WorkspaceTab::ParamOpt`
//! alongside the physics block stack, coupling node graph, and node inspector.

use egui::{CornerRadius, Id, RichText, Stroke};
use egui_plot::{Corner, Legend, Line, Plot, PlotPoints, Points};

use crate::state::backend_session::BackendAction;
use crate::state::setup_tree::ParamBinding;
use crate::state::{CockpitState, WorkspaceTab};
use crate::ui::theme::{current_tokens, ThemeTokens};

fn dp_status_color(t: &ThemeTokens, status: &str) -> egui::Color32 {
    let lc = status.to_ascii_lowercase();
    if lc.contains("fail") || lc.contains("err") {
        t.err_col
    } else if lc.contains("out") || lc.contains("stale") {
        t.warn_col
    } else if lc.contains("run") {
        t.info_col
    } else if lc.contains("done") || lc.contains("up") || lc.contains("ok") || lc.contains("base") {
        t.ok_col
    } else {
        t.text_muted
    }
}

fn small_btn(ui: &mut egui::Ui, t: &ThemeTokens, label: &str, border: egui::Color32, primary: bool) -> egui::Response {
    let (fill, fg, stroke) = if primary {
        (t.primary_cta, t.primary_cta_fg, Stroke::new(1.0_f32, t.primary_cta))
    } else {
        (t.elevated, t.text_primary, Stroke::new(1.0_f32, border))
    };
    ui.add(
        egui::Button::new(RichText::new(label).size(10.0_f32).color(fg))
            .fill(fill)
            .stroke(stroke)
            .corner_radius(CornerRadius::same(2)),
    )
}

fn draw_design_points_table(
    ui: &mut egui::Ui,
    t: &ThemeTokens,
    state: &mut CockpitState,
    avail_h: f32,
) {
    let sel_id = Id::new("param_opt_selected_dp");
    let mut selected_dp = ui.ctx().data(|d| d.get_temp::<usize>(sel_id)).unwrap_or(0);
    if !state.setup_tree.design_points.is_empty() && selected_dp >= state.setup_tree.design_points.len() {
        selected_dp = state.setup_tree.design_points.len() - 1;
    }

    ui.horizontal(|ui| {
        ui.label(RichText::new("Design Points").strong().size(11.5_f32).color(t.text_primary));
        if small_btn(ui, t, "+ Add DP", t.info_col, false).clicked() {
            state.setup_tree.add_design_point();
        }
        if small_btn(ui, t, "Run Selected", t.active_border, false).clicked() {
            let name = state
                .setup_tree
                .design_points
                .get(selected_dp)
                .map(|dp| dp.name.clone())
                .unwrap_or_else(|| "DP0".into());
            if let Some(dp) = state.setup_tree.design_points.get_mut(selected_dp) {
                dp.status = "Queued".into();
            }
            state.backend.opt_status_summary = format!("Queued {name}");
            state.last_status_msg = format!("Optimization queued for {name}");
            state.backend.push_action(BackendAction::StartOptimization);
        }
        if small_btn(ui, t, "Run All", t.primary_cta, true).clicked() {
            let count = state.setup_tree.design_points.len();
            for dp in &mut state.setup_tree.design_points {
                dp.status = "Queued".into();
            }
            state.backend.opt_status_summary = format!("Queued {count} design points");
            state.last_status_msg = format!("Optimization queued for {count} design points");
            state.backend.push_action(BackendAction::StartOptimization);
        }
        let n_bound = state.setup_tree.param_bindings.len();
        ui.label(
            RichText::new(format!("{n_bound} [P] bound"))
                .monospace()
                .size(10.0_f32)
                .color(t.info_col),
        );
        if !state.backend.opt_status_summary.is_empty() {
            ui.label(
                RichText::new(&state.backend.opt_status_summary)
                    .monospace()
                    .size(9.5_f32)
                    .color(t.text_muted),
            );
        }
    });
    ui.add_space(4.0_f32);

    let bindings: Vec<ParamBinding> = state.setup_tree.param_bindings.clone();
    let mut assign_slot: Option<(bool, String, f64, f64, f64)> = None;
    let mut dirty = false;

    egui::ScrollArea::both()
        .id_salt("param_opt_dp_scroll")
        .max_height((avail_h - 30.0_f32).max(96.0_f32))
        .show(ui, |ui| {
            egui::Grid::new("param_opt_dp_grid")
                .striped(true)
                .spacing([8.0_f32, 4.0_f32])
                .show(ui, |ui| {
                    ui.label(RichText::new("DP").strong().size(10.0_f32).color(t.text_muted));
                    for b in &bindings {
                        let hdr = if b.unit.is_empty() {
                            b.label.clone()
                        } else {
                            format!("{} [{}]", b.label, b.unit)
                        };
                        ui.label(RichText::new(hdr).strong().size(10.0_f32).color(t.info_col));
                    }
                    for h in ["Cd (cts)", "dp0 (%)", "Tmax (K)", "Mass (kg)", "Status", "Compare"] {
                        ui.label(RichText::new(h).strong().size(10.0_f32).color(t.text_muted));
                    }
                    ui.end_row();

                    for (row_idx, dp) in state.setup_tree.design_points.iter_mut().enumerate() {
                        let is_sel = row_idx == selected_dp;
                        if ui
                            .selectable_label(is_sel, RichText::new(&dp.name).monospace().size(10.0_f32).color(t.text_primary))
                            .clicked()
                        {
                            selected_dp = row_idx;
                        }
                        for b in &bindings {
                            let inp_idx = match dp.inputs.iter().position(|(k, _)| k == &b.id) {
                                Some(i) => i,
                                None => {
                                    dp.inputs.push((b.id.clone(), b.base_value));
                                    dp.inputs.len() - 1
                                }
                            };
                            let val = &mut dp.inputs[inp_idx].1;
                            let step = ((b.max_value - b.min_value).abs() * 0.01).max(1.0e-4);
                            if ui.add(egui::DragValue::new(val).speed(step).max_decimals(4)).changed() {
                                dp.status = "OutOfDate".into();
                                dirty = true;
                            }
                        }
                        ui.label(RichText::new(format!("{:.2}", dp.cd_counts)).monospace().size(10.0_f32).color(t.text_primary));
                        ui.label(RichText::new(format!("{:.2}", dp.dp0_loss_pct)).monospace().size(10.0_f32).color(t.text_primary));
                        ui.label(RichText::new(format!("{:.1}", dp.tmax_k)).monospace().size(10.0_f32).color(t.text_primary));
                        ui.label(RichText::new(format!("{:.3}", dp.mass_kg)).monospace().size(10.0_f32).color(t.text_primary));
                        ui.label(RichText::new(&dp.status).monospace().size(9.5_f32).color(dp_status_color(t, &dp.status)));
                        ui.horizontal(|ui| {
                            ui.spacing_mut().item_spacing.x = 3.0_f32;
                            if small_btn(ui, t, "-> A", t.info_col, false).clicked() {
                                assign_slot = Some((false, dp.name.clone(), dp.cd_counts, dp.dp0_loss_pct, dp.tmax_k));
                            }
                            if small_btn(ui, t, "-> B", t.ok_col, false).clicked() {
                                assign_slot = Some((true, dp.name.clone(), dp.cd_counts, dp.dp0_loss_pct, dp.tmax_k));
                            }
                        });
                        ui.end_row();
                    }
                });
        });

    ui.ctx().data_mut(|d| d.insert_temp(sel_id, selected_dp));
    if dirty {
        state.setup_tree.dirty = true;
    }
    if let Some((slot_b, name, cd, dp0, tmax)) = assign_slot {
        state.compare.update_run_kpi_from_backend(slot_b, name, cd, dp0, tmax);
        state.set_tab(WorkspaceTab::Compare);
    }
}

fn draw_live_pareto_plot(ui: &mut egui::Ui, t: &ThemeTokens, state: &CockpitState, height: f32) {
    ui.horizontal(|ui| {
        ui.label(RichText::new("Live Pareto Front").strong().size(11.5_f32).color(t.text_primary));
        if !state.backend.opt_live_summary.is_empty() {
            ui.label(
                RichText::new(&state.backend.opt_live_summary)
                    .monospace()
                    .size(9.5_f32)
                    .color(t.text_muted),
            );
        }
    });
    ui.add_space(4.0_f32);

    let mut non_pareto: Vec<[f64; 2]> = Vec::new();
    let mut pareto: Vec<[f64; 2]> = Vec::new();
    for (idx, run) in state.compare.runs.iter().enumerate() {
        let pt = [run.cd_counts, run.dp0_loss_pct];
        if run.pareto_optimal {
            pareto.push(pt);
        } else if idx != state.compare.run_a_idx && idx != state.compare.run_b_idx {
            non_pareto.push(pt);
        }
    }
    pareto.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let dp_pts: Vec<[f64; 2]> = state
        .setup_tree
        .design_points
        .iter()
        .filter(|dp| dp.cd_counts.abs() > 0.0 || dp.dp0_loss_pct.abs() > 0.0)
        .map(|dp| [dp.cd_counts, dp.dp0_loss_pct])
        .collect();
    let run_a_pt = state.compare.runs.get(state.compare.run_a_idx).map(|r| vec![[r.cd_counts, r.dp0_loss_pct]]);
    let run_b_pt = state.compare.runs.get(state.compare.run_b_idx).map(|r| vec![[r.cd_counts, r.dp0_loss_pct]]);

    Plot::new("param_opt_live_pareto")
        .height((height - 28.0_f32).max(96.0_f32))
        .x_axis_label("Cd (cts)")
        .y_axis_label("dp0 (%)")
        .legend(Legend::default().position(Corner::RightTop).background_alpha(0.75_f32).text_style(egui::TextStyle::Small))
        .label_formatter(|name, pt| format!("{name}\nCd: {:.2} cts\ndp0: {:.2}%", pt.x, pt.y))
        .show(ui, |plot_ui| {
            if !non_pareto.is_empty() {
                plot_ui.points(Points::new(PlotPoints::new(non_pareto)).color(t.text_muted).radius(2.6_f32).name("Runs"));
            }
            if !pareto.is_empty() {
                plot_ui.line(Line::new(PlotPoints::new(pareto.clone())).color(t.info_col).width(1.6_f32).name("Pareto"));
                plot_ui.points(Points::new(PlotPoints::new(pareto)).color(t.info_col).radius(3.2_f32));
            }
            if !dp_pts.is_empty() {
                plot_ui.points(Points::new(PlotPoints::new(dp_pts)).color(t.warn_col).radius(3.8_f32).name("DPs"));
            }
            if let Some(pts) = run_a_pt {
                plot_ui.points(Points::new(PlotPoints::new(pts)).color(t.primary_cta).radius(4.8_f32).name("Run A"));
            }
            if let Some(pts) = run_b_pt {
                plot_ui.points(Points::new(PlotPoints::new(pts)).color(t.ok_col).radius(4.8_f32).name("Run B"));
            }
        });
}

/// Bottom Design Points + Live Pareto drawer shown on `WorkspaceTab::ParamOpt`.
pub fn draw_param_opt_drawer(ctx: &egui::Context, state: &mut CockpitState) {
    if state.zen_mode || state.tab != WorkspaceTab::ParamOpt {
        return;
    }
    let t = current_tokens(ctx);

    egui::TopBottomPanel::bottom("cfd_param_opt_drawer")
        .resizable(true)
        .default_height(225.0_f32)
        .height_range(150.0_f32..=360.0_f32)
        .frame(
            egui::Frame::new()
                .fill(t.canvas)
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .inner_margin(egui::Margin::same(8)),
        )
        .show(ctx, |ui| {
            let (total_w, total_h) = (ui.available_width(), ui.available_height());
            let left_w = (total_w * 0.68_f32 - 6.0_f32).max(260.0_f32);
            let right_w = (total_w - left_w - 12.0_f32).max(200.0_f32);

            ui.horizontal_top(|ui| {
                ui.allocate_ui(egui::vec2(left_w, total_h), |ui| {
                    draw_design_points_table(ui, &t, state, total_h);
                });
                ui.separator();
                ui.allocate_ui(egui::vec2(right_w, total_h), |ui| {
                    draw_live_pareto_plot(ui, &t, state, total_h);
                });
            });
        });
}
