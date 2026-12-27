//! Milestone M3 Solve UI:
//! - Bottom monitor drawer: `log10` residual convergence plot (~72%) + tabular diagnostics (~28%)
//! - Right inspector: 16-bin mesh-quality histograms + live solver controls
//! - 3D Acid-Lime (`#B9F500`) defect cell callout projected via camera-relative `f64 -> f32`

use egui::{Color32, CornerRadius, FontId, Pos2, Rect, RichText, Shape, Stroke, StrokeKind};
use egui_plot::{Corner, HLine, Legend, Line, LineStyle, Plot, PlotPoints, VLine};
use glam::{DVec3, Vec4};

use crate::render::camera::camera_relative_f32;
use crate::render::CameraState;
use crate::state::backend_session::{BackendAction, RefinementZoneSpec, SolverExecMode};
use crate::state::{CockpitState, WorkspaceTab};
use crate::ui::theme::{current_tokens, ACID_LIME, ELECTRIC_VIOLET, VIBRANT_PINK};

/// Bottom `Solve Monitor` drawer with `log10` residual curves and tabular diagnostics.
pub fn draw_solve_monitor_drawer(ctx: &egui::Context, state: &mut CockpitState) {
    if state.zen_mode {
        return;
    }
    let t = current_tokens(ctx);

    egui::TopBottomPanel::bottom("cfd_solve_monitor_drawer")
        .resizable(true)
        .default_height(205.0_f32)
        .height_range(145.0_f32..=340.0_f32)
        .frame(egui::Frame::new().fill(t.canvas).stroke(Stroke::new(1.0_f32, t.hairline)).inner_margin(egui::Margin::same(8)))
        .show(ctx, |ui| {
            let (total_w, total_h) = (ui.available_width(), ui.available_height());
            let left_w = (total_w * 0.65_f32 - 6.0_f32).max(240.0_f32);
            let right_w = (total_w - left_w - 12.0_f32).max(230.0_f32);

            ui.horizontal_top(|ui| {
                // Left ~72%: Residual History Plot
                ui.allocate_ui(egui::vec2(left_w, total_h), |ui| {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("Solve Monitor - Residual History").strong().size(11.5_f32).color(t.text_primary));
                        if state.solve.is_demo_data {
                            ui.label(RichText::new("[Demo]").monospace().size(9.5_f32).color(t.warn_col));
                        }
                        let (badge, col) = if state.solve.running && !state.solve.paused {
                            ("RUNNING", t.ok_col)
                        } else if state.solve.paused {
                            ("PAUSED", t.warn_col)
                        } else {
                            ("STANDBY", t.text_muted)
                        };
                        ui.label(RichText::new(badge).monospace().size(9.5_f32).color(col));
                        if state.backend.active_solver_job_id.is_some() {
                            ui.label(RichText::new("ASYNC").monospace().size(9.5_f32).color(t.info_col));
                        }
                    });
                    ui.add_space(2.0_f32);

                    let hist = &state.solve.residuals;
                    let ux: Vec<[f64; 2]> = hist.iter().map(|r| [f64::from(r.iter), r.ux.max(1.0e-16_f64).log10()]).collect();
                    let p: Vec<[f64; 2]> = hist.iter().map(|r| [f64::from(r.iter), r.p.max(1.0e-16_f64).log10()]).collect();
                    let tv: Vec<[f64; 2]> = hist.iter().map(|r| [f64::from(r.iter), r.t.max(1.0e-16_f64).log10()]).collect();
                    let k: Vec<[f64; 2]> = hist.iter().map(|r| [f64::from(r.iter), r.k.max(1.0e-16_f64).log10()]).collect();
                    let omega: Vec<[f64; 2]> = hist.iter().map(|r| [f64::from(r.iter), r.omega.max(1.0e-16_f64).log10()]).collect();
                    let target_log = state.solve.target_residual.max(1.0e-16_f64).log10();
                    let cur_iter = f64::from(state.solve.iteration);

                    Plot::new("solve_residual_plot")
                        .height((total_h - 24.0_f32).max(110.0_f32))
                        .x_axis_label("Iteration")
                        .y_axis_formatter(|gm, _| format!("1e{:.0}", gm.value))
                        .label_formatter(|name, pt| format!("{name}\niter {:.0}\nres {:.2e}", pt.x, 10.0_f64.powf(pt.y)))
                        .legend(Legend::default().position(Corner::RightTop).background_alpha(0.78_f32).text_style(egui::TextStyle::Small))
                        .show(ui, |plot_ui| {
                            plot_ui.hline(HLine::new(target_log).color(t.ok_col.gamma_multiply(0.55_f32)).width(1.0_f32).style(LineStyle::dashed_dense()));
                            plot_ui.vline(VLine::new(cur_iter).color(t.text_muted.gamma_multiply(0.7_f32)).width(1.0_f32).style(LineStyle::dashed_dense()));
                            plot_ui.line(Line::new(PlotPoints::new(ux)).color(t.text_primary).width(1.6_f32).name("Ux"));
                            plot_ui.line(Line::new(PlotPoints::new(p)).color(t.info_col).width(1.5_f32).name("p"));
                            plot_ui.line(Line::new(PlotPoints::new(tv)).color(t.warn_col).width(1.5_f32).name("T"));
                            plot_ui.line(Line::new(PlotPoints::new(k)).color(VIBRANT_PINK).width(1.4_f32).name("k"));
                            plot_ui.line(Line::new(PlotPoints::new(omega)).color(ELECTRIC_VIOLET).width(1.4_f32).name("omega"));
                        });
                });

                ui.separator();

                // Right ~28%: Tabular Diagnostics KV Grid
                ui.allocate_ui(egui::vec2(right_w, total_h), |ui| {
                    ui.label(RichText::new("Telemetry & Diagnostics").strong().size(11.5_f32).color(t.text_primary));
                    ui.add_space(4.0_f32);
                    egui::Frame::new()
                        .fill(t.elevated)
                        .stroke(Stroke::new(1.0_f32, t.hairline))
                        .corner_radius(CornerRadius::same(2))
                        .inner_margin(egui::Margin::same(8))
                        .show(ui, |ui| {
                            ui.set_min_width(ui.available_width());
                            egui::Grid::new("solve_diag_kv").num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
                                kv_row(ui, "Mass Imbalance", &format!("{:.2e} kg/s", state.solve.mass_imbalance), t.text_primary, t.text_muted);
                                kv_row(ui, "Peak Temperature", &format!("{:.1} K", state.solve.peak_temp_k), t.warn_col, t.text_muted);
                                let nan_cnt = state.solve.quality.nan_count;
                                kv_row(ui, "NaN Cells", &format!("{nan_cnt}"), if nan_cnt > 0 { t.err_col } else { t.ok_col }, t.text_muted);
                                let (shm_txt, shm_col) = if state.solve.shm_connected {
                                    (format!("LIVE #{}", state.solve.shm_last_seq), t.ok_col)
                                } else {
                                    ("STANDBY".to_string(), t.text_muted)
                                };
                                kv_row(ui, "SHM Ring", &shm_txt, shm_col, t.text_muted);
                                kv_row(ui, "Iteration", &format!("{} / {}", state.solve.iteration, state.solve.max_iterations), t.text_primary, t.text_muted);
                                kv_row(ui, "Courant Max", &format!("{:.2}", state.solve.courant_max), if state.solve.courant_max > 1.0_f64 { t.warn_col } else { t.text_primary }, t.text_muted);
                                kv_row(ui, "Worst Skew", &format!("{:.2}", state.solve.quality.worst_skew), if state.solve.quality.worst_skew > 4.0_f32 { t.warn_col } else { t.ok_col }, t.text_muted);
                                let (oq_txt, oq_col) = match state.backend.min_ortho_quality {
                                    Some(v) => (format!("{v:.3}"), if v >= 0.2 { t.ok_col } else { t.warn_col }),
                                    None => ("n/a".to_string(), t.text_muted),
                                };
                                kv_row(ui, "Fluent OQ Min", &oq_txt, oq_col, t.text_muted);
                            });
                        });
                });
            });
        });
}

/// Right inspector showing 16-bin mesh-quality histograms and solver controls.
pub fn draw_solve_right_inspector(ctx: &egui::Context, state: &mut CockpitState) {
    if state.zen_mode || !state.show_right_panel {
        return;
    }
    let t = current_tokens(ctx);

    egui::SidePanel::right("cfd_solve_inspector")
        .resizable(true)
        .default_width(308.0_f32)
        .width_range(250.0_f32..=390.0_f32)
        .frame(egui::Frame::new().fill(t.panel).stroke(Stroke::new(1.0_f32, t.hairline)).inner_margin(egui::Margin::same(8)))
        .show(ctx, |ui| {
            ui.label(RichText::new("Mesh Metrics").strong().size(12.5_f32).color(t.text_primary));
            ui.separator();

            egui::ScrollArea::vertical().id_salt("solve_inspector_scroll").show(ui, |ui| {
                let q = &state.solve.quality;
                draw_histogram_card(ui, "Non-Orthogonality", &q.non_ortho_hist, &format!("Mean: {:.1} deg | Max: {:.1} deg", q.mean_non_ortho, q.max_non_ortho), (q.max_non_ortho > 70.0_f32).then_some("Warn: > 70 deg"), t.info_col);
                ui.add_space(5.0_f32);
                draw_histogram_card(ui, "Skewness", &q.skew_hist, &format!("Mean: {:.2} | Max: {:.2}", q.mean_skew, q.max_skew), (q.max_skew > 4.0_f32).then_some("Warn: > 4.0"), t.info_col);
                ui.add_space(5.0_f32);
                draw_histogram_card(ui, "Aspect Ratio", &q.ar_hist, &format!("Mean: {:.1} | Max: {:.1}", q.mean_ar, q.max_ar), None, t.info_col);

                if state.tab == WorkspaceTab::Meshing {
                    ui.add_space(8.0_f32);
                    draw_yplus_calculator_card(ui, state);
                }

                if state.tab == WorkspaceTab::Solve {
                ui.add_space(10.0_f32);
                ui.label(RichText::new("Solver Controls").strong().size(12.0_f32).color(t.text_primary));
                ui.separator();

                ui.horizontal(|ui| {
                    if ui
                        .add(
                            egui::Button::new(RichText::new("Start/Run").strong().size(11.0_f32).color(t.text_primary))
                                .fill(t.active_pill)
                                .stroke(Stroke::new(1.5_f32, t.ok_col))
                                .corner_radius(CornerRadius::same(2)),
                        )
                        .clicked()
                    {
                        state.backend.push_action(BackendAction::StartSolver);
                    }
                    let is_active = state.solve.running && !state.solve.paused;
                    let (lbl, border) = if is_active { ("Pause", t.warn_col) } else { ("Resume", t.hairline) };
                    if action_button(ui, lbl, t.text_primary, border).clicked() {
                        if is_active {
                            state.solve.paused = true;
                            state.last_status_msg = format!("Solver paused at iter {}", state.solve.iteration);
                        } else {
                            state.solve.running = true;
                            state.solve.paused = false;
                            state.last_status_msg = format!("Solver running from iter {}", state.solve.iteration);
                        }
                    }
                    if action_button(ui, "Write Now", t.text_primary, t.hairline).clicked() {
                        state.backend.push_action(BackendAction::WriteNow);
                    }
                });
                ui.add_space(4.0_f32);
                ui.horizontal(|ui| {
                    if action_button(ui, "Stop", t.warn_col, t.warn_col.gamma_multiply(0.6_f32)).clicked() {
                        state.backend.push_action(BackendAction::StopGraceful);
                    }
                    if action_button(ui, "Abort", t.err_col, t.err_col.gamma_multiply(0.6_f32)).clicked() {
                        state.backend.push_action(BackendAction::AbortSolver);
                    }
                    if action_button(ui, "Reset Solver", t.text_primary, t.hairline).clicked() {
                        state.backend.reset_solver_defaults();
                        state.last_status_msg = "Solver settings reset to defaults".into();
                    }
                });

                ui.add_space(6.0_f32);
                egui::Grid::new("solver_controls_grid").num_columns(2).spacing([8.0_f32, 5.0_f32]).show(ui, |ui| {
                    ui.label(RichText::new("Solver Mode").size(10.0_f32).color(t.text_muted));
                    egui::ComboBox::from_id_salt("solve_exec_mode")
                        .selected_text(state.backend.selected_solver_mode.label())
                        .width(136.0_f32)
                        .show_ui(ui, |ui| {
                            for mode in SolverExecMode::ALL {
                                ui.selectable_value(&mut state.backend.selected_solver_mode, mode, mode.label());
                            }
                        });
                    ui.end_row();
                    ui.label(RichText::new("MPI Ranks").size(10.0_f32).color(t.text_muted));
                    ui.add(egui::DragValue::new(&mut state.backend.mpi_ranks).range(1..=512).speed(0.2));
                    ui.end_row();
                    ui.label(RichText::new("End Time [s]").size(10.0_f32).color(t.text_muted));
                    ui.add(egui::DragValue::new(&mut state.backend.end_time).range(1.0e-6_f64..=1.0e6_f64).speed(0.05_f64).max_decimals(4));
                    ui.end_row();
                    ui.label(RichText::new("Write Interval [s]").size(10.0_f32).color(t.text_muted));
                    ui.add(egui::DragValue::new(&mut state.backend.write_interval).range(1.0e-6_f64..=1.0e5_f64).speed(0.01_f64).max_decimals(4));
                    ui.end_row();
                    ui.label(RichText::new("Target Residual").size(10.0_f32).color(t.text_muted));
                    ui.add(egui::DragValue::new(&mut state.solve.target_residual).range(1.0e-12_f64..=1.0e-1_f64).speed(1.0e-7_f64).custom_formatter(|v, _| format!("{v:.1e}")));
                    ui.end_row();
                    ui.label(RichText::new("Courant Max").size(10.0_f32).color(t.text_muted));
                    ui.add(egui::DragValue::new(&mut state.solve.courant_max).range(0.05_f64..=5.0_f64).speed(0.02_f64).max_decimals(2));
                    ui.end_row();
                    ui.label(RichText::new("Time Step dt [s]").size(10.0_f32).color(t.text_muted));
                    ui.add(egui::DragValue::new(&mut state.solve.dt_s).range(1.0e-9_f64..=1.0_f64).speed(1.0e-6_f64).custom_formatter(|v, _| format!("{v:.2e}")));
                    ui.end_row();
                    ui.label(RichText::new("SHM Ring").size(10.0_f32).color(t.text_muted));
                    ui.horizontal(|ui| {
                        ui.spacing_mut().item_spacing.x = 3.0_f32;
                        ui.add(egui::TextEdit::singleline(&mut state.solve.shm_ring_name).font(FontId::monospace(9.5_f32)).desired_width(136.0_f32));
                        let border = if state.solve.shm_connected { t.ok_col } else { t.hairline };
                        if ui
                            .add(egui::Button::new(RichText::new("Connect").size(9.5_f32).color(t.text_primary)).fill(t.elevated).stroke(Stroke::new(1.0_f32, border)).corner_radius(CornerRadius::same(2)))
                            .on_hover_text("Attach lock-free CFDFLD03 OS shared memory ring")
                            .clicked()
                        {
                            state.backend.push_action(BackendAction::ConnectShm);
                        }
                    });
                    ui.end_row();
                    if state.solve.shm_connected {
                        ui.label(RichText::new("SHM Fields").size(10.0_f32).color(t.text_muted));
                        ui.label(
                            RichText::new(format!("{} live (t={:.2e} s)", state.solve.shm_fields.len(), state.solve.shm_sim_time))
                                .monospace()
                                .size(9.5_f32)
                                .color(t.ok_col),
                        );
                        ui.end_row();
                    }
                    ui.label(RichText::new("Max Iters").size(10.0_f32).color(t.text_muted));
                    ui.add(egui::DragValue::new(&mut state.backend.solver_max_iters).range(1..=5000).speed(1.0));
                    ui.end_row();
                    ui.label(RichText::new("Execution").size(10.0_f32).color(t.text_muted));
                    ui.checkbox(&mut state.backend.solver_async_mode, "Async Non-Blocking");
                    ui.end_row();
                    ui.label(RichText::new("Output").size(10.0_f32).color(t.text_muted));
                    ui.checkbox(&mut state.backend.solver_write_results, "Write Results");
                    ui.end_row();
                });

                ui.add_space(6.0_f32);
                if ui.checkbox(&mut state.post.inject_demo_nan, "Inject Demo NaN").changed() {
                    state.post.rebuild_field_buffers(&state.surface);
                    state.sci_field_dirty = true;
                    state.viewport_dirty = true;
                }
                }

                ui.add_space(8.0_f32);
                egui::CollapsingHeader::new(RichText::new("Refinement Zones").strong().size(11.0_f32))
                    .id_salt("solve_refinement_zones_hdr")
                    .default_open(state.tab == WorkspaceTab::Meshing)
                    .show(ui, |ui| {
                        let patch_names: Vec<String> = state.patches.iter().map(|p| p.name.clone()).collect();
                        if action_button(ui, "+ Add Zone", t.text_primary, t.info_col).clicked() {
                            let target_patch = patch_names.first().cloned().unwrap_or_default();
                            state.backend.refinement_zones.push(RefinementZoneSpec {
                                target_patch,
                                level: 2,
                                radius_m: 0.05_f64,
                                size_m: None,
                            });
                        }
                        let mut remove_idx: Option<usize> = None;
                        for (i, zone) in state.backend.refinement_zones.iter_mut().enumerate() {
                            ui.add_space(3.0_f32);
                            egui::Frame::new()
                                .fill(t.elevated)
                                .stroke(Stroke::new(1.0_f32, t.hairline))
                                .corner_radius(CornerRadius::same(2))
                                .inner_margin(egui::Margin::symmetric(6, 4))
                                .show(ui, |ui| {
                                    ui.horizontal(|ui| {
                                        let sel = if zone.target_patch.is_empty() { "(patch)" } else { zone.target_patch.as_str() };
                                        egui::ComboBox::from_id_salt(("ref_zone_patch", i))
                                            .selected_text(sel)
                                            .width(156.0_f32)
                                            .show_ui(ui, |ui| {
                                                for name in &patch_names {
                                                    ui.selectable_value(&mut zone.target_patch, name.clone(), name);
                                                }
                                            });
                                        if ui.add(egui::Button::new(RichText::new("x").monospace().size(9.5_f32).color(t.err_col)).fill(t.panel).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2))).clicked() {
                                            remove_idx = Some(i);
                                        }
                                    });
                                    ui.horizontal(|ui| {
                                        ui.label(RichText::new("Level").size(9.5_f32).color(t.text_muted));
                                        ui.add(egui::DragValue::new(&mut zone.level).range(1..=6).speed(0.1_f64));
                                        ui.label(RichText::new("Radius [m]").size(9.5_f32).color(t.text_muted));
                                        ui.add(egui::DragValue::new(&mut zone.radius_m).range(1.0e-5_f64..=100.0_f64).speed(0.005_f64).max_decimals(4));
                                    });
                                });
                        }
                        if let Some(idx) = remove_idx {
                            state.backend.refinement_zones.remove(idx);
                        }
                    });

                if state.tab == WorkspaceTab::Solve {
                ui.add_space(8.0_f32);
                egui::CollapsingHeader::new(RichText::new("Phase-4 Optimization").strong().size(11.0_f32))
                    .default_open(false)
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("Mode").size(10.0_f32).color(t.text_muted));
                            let opt_modes = state.backend.opt_modes.clone();
                            let sel = if state.backend.opt_selected_mode.is_empty() {
                                "(none)".to_string()
                            } else {
                                state.backend.opt_selected_mode.clone()
                            };
                            egui::ComboBox::from_id_salt("opt_mode_combo")
                                .selected_text(sel)
                                .width(150.0_f32)
                                .show_ui(ui, |ui| {
                                    for mode in &opt_modes {
                                        ui.selectable_value(&mut state.backend.opt_selected_mode, mode.clone(), mode);
                                    }
                                });
                        });
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("Mapping").size(10.0_f32).color(t.text_muted));
                            egui::ComboBox::from_id_salt("opt_mapping_combo")
                                .selected_text(state.backend.opt_design_mapping.as_str())
                                .width(136.0_f32)
                                .show_ui(ui, |ui| {
                                    for m in ["ffd_lattice", "simp_helmholtz", "nurbs_rbf", "differentiable_cad"] {
                                        ui.selectable_value(&mut state.backend.opt_design_mapping, m.to_string(), m);
                                    }
                                });
                        });
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("Max Iters").size(10.0_f32).color(t.text_muted));
                            ui.add(egui::DragValue::new(&mut state.backend.opt_max_iters).range(2..=100).speed(0.2_f64));
                        });
                        ui.add_space(4.0_f32);
                        ui.horizontal(|ui| {
                            if action_button(ui, "Start Opt", t.text_primary, t.info_col).clicked() {
                                state.backend.push_action(BackendAction::StartOptimization);
                            }
                            if state.backend.active_opt_job_id.is_some()
                                && action_button(ui, "Poll", t.text_primary, t.hairline).clicked()
                            {
                                state.backend.push_action(BackendAction::PollOptimizationJob);
                            }
                            if action_button(ui, "Cancel", t.err_col, t.err_col.gamma_multiply(0.6_f32)).clicked() {
                                state.backend.push_action(BackendAction::CancelOptimizationJob);
                            }
                        });
                        ui.add_space(3.0_f32);
                        ui.label(
                            RichText::new(&state.backend.opt_status_summary)
                                .monospace()
                                .size(9.5_f32)
                                .color(t.text_muted),
                        );
                        if !state.backend.opt_live_summary.is_empty() {
                            ui.label(
                                RichText::new(&state.backend.opt_live_summary)
                                    .monospace()
                                    .size(9.0_f32)
                                    .color(t.ok_col),
                            );
                        }
                    });
                }
            });
        });
}

#[derive(Clone, Copy)]
struct YPlusCalcState {
    target_y_plus: f64,
    u_inf_ms: f64,
    l_ref_m: f64,
    rho_kg_m3: f64,
    mu_pa_s: f64,
}

impl Default for YPlusCalcState {
    fn default() -> Self {
        Self {
            target_y_plus: 1.0_f64,
            u_inf_ms: 100.0_f64,
            l_ref_m: 0.1_f64,
            rho_kg_m3: 1.225_f64,
            mu_pa_s: 1.81e-5_f64,
        }
    }
}

fn draw_yplus_calculator_card(ui: &mut egui::Ui, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let id = egui::Id::new("meshing_yplus_calc_state");
    let mut cfg = ui.data_mut(|d| *d.get_temp_mut_or_default::<YPlusCalcState>(id));

    egui::Frame::new()
        .fill(t.elevated)
        .stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(egui::Margin::symmetric(8, 6))
        .show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            ui.horizontal(|ui| {
                ui.label(RichText::new("y+ <-> 1st Layer Calculator").strong().size(11.0_f32).color(t.text_primary));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    ui.label(RichText::new("Schlichting").monospace().size(9.0_f32).color(t.info_col));
                });
            });
            ui.add_space(3.0_f32);
            egui::Grid::new("yplus_calc_grid").num_columns(2).spacing([8.0_f32, 4.0_f32]).show(ui, |ui| {
                ui.label(RichText::new("Target y+").size(10.0_f32).color(t.text_muted));
                ui.add(egui::DragValue::new(&mut cfg.target_y_plus).range(0.05_f64..=300.0_f64).speed(0.05_f64).max_decimals(2));
                ui.end_row();
                ui.label(RichText::new("U_inf [m/s]").size(10.0_f32).color(t.text_muted));
                ui.add(egui::DragValue::new(&mut cfg.u_inf_ms).range(0.01_f64..=2000.0_f64).speed(0.5_f64).max_decimals(2));
                ui.end_row();
                ui.label(RichText::new("L_ref [m]").size(10.0_f32).color(t.text_muted));
                ui.add(egui::DragValue::new(&mut cfg.l_ref_m).range(1.0e-5_f64..=100.0_f64).speed(0.005_f64).max_decimals(4));
                ui.end_row();
                ui.label(RichText::new("rho [kg/m^3]").size(10.0_f32).color(t.text_muted));
                ui.add(egui::DragValue::new(&mut cfg.rho_kg_m3).range(1.0e-4_f64..=20000.0_f64).speed(0.05_f64).max_decimals(4));
                ui.end_row();
                ui.label(RichText::new("mu [Pa*s]").size(10.0_f32).color(t.text_muted));
                ui.add(egui::DragValue::new(&mut cfg.mu_pa_s).range(1.0e-7_f64..=10.0_f64).speed(1.0e-6_f64).custom_formatter(|v, _| format!("{v:.2e}")));
                ui.end_row();
            });

            let re = (cfg.rho_kg_m3 * cfg.u_inf_ms * cfg.l_ref_m / cfg.mu_pa_s.max(1.0e-12_f64)).max(1.0_f64);
            let cf = 0.058_f64 * re.powf(-0.2_f64);
            let tau_w = 0.5_f64 * cf * cfg.rho_kg_m3 * cfg.u_inf_ms * cfg.u_inf_ms;
            let u_tau = (tau_w / cfg.rho_kg_m3.max(1.0e-12_f64)).max(1.0e-12_f64).sqrt();
            let dy1_um = (cfg.target_y_plus * cfg.mu_pa_s / (cfg.rho_kg_m3.max(1.0e-12_f64) * u_tau)) * 1.0e6_f64;

            ui.add_space(4.0_f32);
            ui.label(RichText::new(format!("Re = {re:.2e} | Cf = {cf:.4e}")).monospace().size(9.5_f32).color(t.text_muted));
            ui.label(RichText::new(format!("u_tau = {u_tau:.3} m/s | dy1 = {dy1_um:.2} um")).monospace().size(9.5_f32).color(t.ok_col));
            ui.add_space(4.0_f32);
            if ui
                .add(
                    egui::Button::new(RichText::new("Apply dy1 to BL").size(10.5_f32).color(t.text_primary))
                        .min_size(egui::vec2(ui.available_width(), 22.0_f32))
                        .fill(t.active_pill)
                        .stroke(Stroke::new(1.0_f32, t.ok_col))
                        .corner_radius(CornerRadius::same(2)),
                )
                .clicked()
                && dy1_um.is_finite()
                && dy1_um > 0.0_f64
            {
                state.backend.bl_first_layer_um = dy1_um;
                state.last_status_msg = format!("Applied BL 1st layer dy1 = {dy1_um:.2} um");
            }
        });

    ui.data_mut(|d| d.insert_temp(id, cfg));
}

/// Projects `state.solve.quality.worst_cell_pos` and paints an Acid-Lime (`#B9F500`)
/// highlight diamond, bent leader line, and matte-carbon callout badge over the viewport.
pub fn draw_defect_cell_callout(
    ui: &egui::Ui,
    vp_rect: Rect,
    camera: &CameraState,
    render_origin: DVec3,
    state: &CockpitState,
) {
    let aspect = vp_rect.width() / vp_rect.height().max(1.0_f32);
    let (_, vp_mat, _) = camera.view_proj_relative(aspect, render_origin);
    let p_rel = camera_relative_f32(DVec3::from(state.solve.quality.worst_cell_pos), render_origin);
    let clip = vp_mat * Vec4::new(p_rel[0], p_rel[1], p_rel[2], 1.0_f32);
    if clip.w <= 1.0e-6_f32 {
        return;
    }
    let ndc = clip / clip.w;
    if ndc.x < -1.02_f32 || ndc.x > 1.02_f32 || ndc.y < -1.02_f32 || ndc.y > 1.02_f32 {
        return;
    }

    let anchor = Pos2::new(
        vp_rect.left() + (ndc.x * 0.5_f32 + 0.5_f32) * vp_rect.width(),
        vp_rect.top() + (0.5_f32 - ndc.y * 0.5_f32) * vp_rect.height(),
    );
    let painter = ui.painter_at(vp_rect);
    let q = &state.solve.quality;
    let t = current_tokens(ui.ctx());
    let label = format!("Cell #{} | Skewness {:.2} | y+ {:.2}", q.worst_cell_id, q.worst_skew, q.worst_yplus);

    let galley = painter.layout_no_wrap(label.clone(), FontId::monospace(10.0_f32), t.text_primary);
    let badge_w = (galley.size().x + 20.0_f32).max(210.0_f32);
    let badge_h = 24.0_f32;
    let raw_x = if anchor.x < vp_rect.right() - badge_w - 52.0_f32 { anchor.x + 36.0_f32 } else { anchor.x - 36.0_f32 - badge_w };
    let bx = raw_x.clamp(vp_rect.left() + 10.0_f32, (vp_rect.right() - badge_w - 10.0_f32).max(vp_rect.left() + 10.0_f32));
    let by = (anchor.y - 34.0_f32).clamp(vp_rect.top() + 12.0_f32, (vp_rect.bottom() - badge_h - 40.0_f32).max(vp_rect.top() + 12.0_f32));
    let badge_rect = Rect::from_min_size(Pos2::new(bx, by), egui::vec2(badge_w, badge_h));

    let right_side = badge_rect.center().x >= anchor.x;
    let connect_x = if right_side { badge_rect.left() } else { badge_rect.right() };
    let elbow = Pos2::new(if right_side { connect_x - 14.0_f32 } else { connect_x + 14.0_f32 }, badge_rect.center().y);
    painter.line_segment([anchor, elbow], Stroke::new(1.3_f32, ACID_LIME));
    painter.line_segment([elbow, Pos2::new(connect_x, elbow.y)], Stroke::new(1.3_f32, ACID_LIME));

    let r = 8.0_f32;
    let diamond = vec![Pos2::new(anchor.x, anchor.y - r), Pos2::new(anchor.x + r, anchor.y), Pos2::new(anchor.x, anchor.y + r), Pos2::new(anchor.x - r, anchor.y)];
    painter.add(Shape::convex_polygon(diamond, ACID_LIME.gamma_multiply(0.28_f32), Stroke::new(2.0_f32, ACID_LIME)));
    painter.circle_filled(anchor, 2.2_f32, ACID_LIME);

    painter.rect_filled(badge_rect, CornerRadius::same(2), Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 240));
    painter.rect_stroke(badge_rect, CornerRadius::same(2), Stroke::new(1.0_f32, ACID_LIME), StrokeKind::Inside);
    painter.rect_filled(Rect::from_min_max(badge_rect.min, Pos2::new(badge_rect.left() + 3.0_f32, badge_rect.bottom())), CornerRadius::same(1), ACID_LIME);
    painter.text(Pos2::new(badge_rect.left() + 9.0_f32, badge_rect.center().y), egui::Align2::LEFT_CENTER, label, FontId::monospace(10.0_f32), t.text_primary);
}

fn action_button(ui: &mut egui::Ui, label: &str, text_color: Color32, border: Color32) -> egui::Response {
    let t = current_tokens(ui.ctx());
    ui.add(egui::Button::new(RichText::new(label).size(11.0_f32).color(text_color)).fill(t.elevated).stroke(Stroke::new(1.0_f32, border)).corner_radius(CornerRadius::same(2)))
}

fn draw_histogram_card(ui: &mut egui::Ui, title: &str, bins: &[u32; 16], stats_line: &str, warning: Option<&str>, base_color: Color32) {
    let t = current_tokens(ui.ctx());
    egui::Frame::new().fill(t.elevated).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)).inner_margin(egui::Margin::symmetric(8, 6)).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.horizontal(|ui| {
            ui.label(RichText::new(title).strong().size(10.5_f32).color(t.text_primary));
            if let Some(warn) = warning {
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    ui.label(RichText::new(warn).monospace().size(9.0_f32).color(t.warn_col));
                });
            }
        });
        ui.add_space(3.0_f32);
        let (rect, resp) = ui.allocate_exact_size(egui::vec2(ui.available_width().max(80.0_f32), 34.0_f32), egui::Sense::hover());
        let painter = ui.painter();
        let peak = (*bins.iter().max().unwrap_or(&1)).max(1) as f32;
        let total_cells: u32 = bins.iter().sum();
        let slot_w = rect.width() / 16.0_f32;
        let hovered_bin: Option<usize> = resp.hover_pos().filter(|p| rect.contains(*p)).map(|p| {
            (((p.x - rect.left()) / slot_w).floor() as isize).clamp(0, 15) as usize
        });
        for (i, &count) in bins.iter().enumerate() {
            let sx0 = rect.left() + (i as f32) * slot_w;
            let sx1 = rect.left() + ((i + 1) as f32) * slot_w;
            let is_hov = hovered_bin == Some(i);
            if is_hov {
                painter.rect_filled(Rect::from_min_max(Pos2::new(sx0, rect.top()), Pos2::new(sx1, rect.bottom())), CornerRadius::ZERO, t.active_pill.gamma_multiply(0.85_f32));
            }
            if count == 0 {
                continue;
            }
            let h = (((count as f32) / peak) * (rect.height() - 2.0_f32)).max(2.0_f32);
            let col = if is_hov {
                if warning.is_some() && i >= 13 { t.text_primary } else { t.warn_col }
            } else if warning.is_some() && i >= 13 {
                t.warn_col
            } else {
                base_color
            };
            painter.rect_filled(Rect::from_min_max(Pos2::new(sx0 + 0.75_f32, rect.bottom() - h), Pos2::new(sx1 - 0.75_f32, rect.bottom())), CornerRadius::ZERO, col);
        }
        painter.line_segment([Pos2::new(rect.left(), rect.bottom()), Pos2::new(rect.right(), rect.bottom())], Stroke::new(1.0_f32, t.hairline));
        if let Some(i) = hovered_bin {
            let count = bins[i];
            let pct = if total_cells > 0 { (count as f32) * 100.0_f32 / (total_cells as f32) } else { 0.0_f32 };
            resp.on_hover_text(format!("Bin {}/16 | {} cells ({:.1}%)", i + 1, count, pct));
        }
        ui.add_space(2.0_f32);
        ui.label(RichText::new(stats_line).monospace().size(9.5_f32).color(t.text_muted));
    });
}

fn kv_row(ui: &mut egui::Ui, key: &str, value: &str, value_color: Color32, key_color: Color32) {
    ui.label(RichText::new(key).size(10.0_f32).color(key_color));
    ui.label(RichText::new(value).monospace().size(10.0_f32).color(value_color));
    ui.end_row();
}
