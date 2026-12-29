//! Solution task pages for Methods, Controls, Report Definitions, Monitors,
//! Cell Registers, Initialization, Calculation Activities, and Run Calculation.

use egui::{CornerRadius, FontId, RichText, Stroke};

use crate::state::backend_session::{BackendAction, SolverExecMode};
use crate::state::setup_tree::{RegionPatchRule, TreeNodeId};
use crate::state::CockpitState;
use crate::ui::hover_explainer::HoverExplainerState;
use crate::ui::theme::{current_tokens, ThemeTokens};

const COUPLING_SCHEMES: &[&str] = &[
    "Coupled 5x5 JFNK",
    "Coupled 4x4",
    "SIMPLE",
    "SIMPLEC",
    "PISO",
    "PIMPLE",
];

const GRAD_SCHEMES: &[&str] = &[
    "Least Squares Cell Based",
    "Green-Gauss Cell Based",
    "Green-Gauss Node Based",
];

const DISCR_SCHEMES: &[&str] = &[
    "First Order Upwind",
    "Second Order Upwind",
    "MUSCL",
    "Bounded Central",
    "QUICK",
];

const TIME_FORMULATIONS: &[&str] = &["Steady", "BDF1", "BDF2", "Harmonic Balance"];
const LINEAR_SOLVERS: &[&str] = &["Two-Stage CPR", "buoyantLSC", "FP32-AMG", "BiCGStab"];
const HARDWARE_BACKENDS: &[&str] = &["Auto", "CPU OpenMP", "CUDA FP32-AMG", "CUDA FP64"];
const INIT_METHODS: &[&str] = &["hybrid", "standard", "warmstart_ip"];
const PATCH_FIELDS: &[&str] = &["p", "Ux", "Uy", "Uz", "T", "k", "omega", "alpha"];

fn card(ui: &mut egui::Ui, t: &ThemeTokens, title: &str, body: impl FnOnce(&mut egui::Ui)) {
    egui::Frame::new()
        .fill(t.elevated)
        .stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(egui::Margin::same(8))
        .show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            ui.label(RichText::new(title).strong().size(11.0_f32).color(t.text_primary));
            ui.add_space(4.0_f32);
            body(ui);
        });
}

fn muted(ui: &mut egui::Ui, t: &ThemeTokens, text: &str) {
    ui.label(RichText::new(text).size(10.5_f32).color(t.text_muted));
}

fn combo_row(ui: &mut egui::Ui, t: &ThemeTokens, id: &str, label: &str, value: &mut String, opts: &[&str]) -> bool {
    let mut changed = false;
    muted(ui, t, label);
    egui::ComboBox::from_id_salt(id)
        .selected_text(value.as_str())
        .width(185.0_f32)
        .show_ui(ui, |ui| {
            for opt in opts {
                changed |= ui.selectable_value(value, (*opt).into(), *opt).changed();
            }
        });
    ui.end_row();
    changed
}

fn action_btn(ui: &mut egui::Ui, t: &ThemeTokens, label: &str, accent: egui::Color32, primary: bool) -> egui::Response {
    let (fill, fg, stroke) = if primary {
        (t.primary_cta, t.primary_cta_fg, Stroke::new(1.0_f32, t.primary_cta))
    } else {
        (t.elevated, t.text_primary, Stroke::new(1.2_f32, accent))
    };
    ui.add(
        egui::Button::new(RichText::new(label).strong().size(10.5_f32).color(fg))
            .fill(fill)
            .stroke(stroke)
            .corner_radius(CornerRadius::same(2)),
    )
}

fn draw_methods_page(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    let sol = &mut state.setup_tree.solution;
    let mut changed = false;
    card(ui, t, "Solution Methods", |ui| {
        egui::Grid::new("sol_methods_grid").num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            changed |= combo_row(ui, t, "sol_coupling", "Pressure-Velocity", &mut sol.coupling_scheme, COUPLING_SCHEMES);
            changed |= combo_row(ui, t, "sol_grad", "Gradient", &mut sol.grad_scheme, GRAD_SCHEMES);
            changed |= combo_row(ui, t, "sol_mom", "Momentum", &mut sol.momentum_scheme, DISCR_SCHEMES);
            changed |= combo_row(ui, t, "sol_eng", "Energy", &mut sol.energy_scheme, DISCR_SCHEMES);
            changed |= combo_row(ui, t, "sol_turb", "Turbulence", &mut sol.turb_scheme, DISCR_SCHEMES);
            changed |= combo_row(ui, t, "sol_time", "Time Formulation", &mut sol.time_formulation, TIME_FORMULATIONS);
            if sol.time_formulation == "Harmonic Balance" {
                muted(ui, t, "Harmonic Modes");
                changed |= ui.add(egui::DragValue::new(&mut sol.harmonic_modes).range(1..=16)).changed();
                ui.end_row();
            }
            muted(ui, t, "Non-Ortho Correctors");
            changed |= ui.add(egui::DragValue::new(&mut sol.non_ortho_correctors).range(0..=10)).changed();
            ui.end_row();
        });
    });
    if changed { state.setup_tree.dirty = true; }
}

fn draw_controls_page(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    let caps_loaded = state.backend.physics_capabilities_loaded;
    let sol = &mut state.setup_tree.solution;
    let mut changed = false;
    card(ui, t, "Under-Relaxation Factors & Pseudo-Time", |ui| {
        egui::Grid::new("sol_urf_grid").num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            for (lbl, val) in [
                ("URF Pressure (p)", &mut sol.urf_p),
                ("URF Velocity (U)", &mut sol.urf_u),
                ("URF Temperature (T)", &mut sol.urf_t),
                ("URF Turb Kinetic (k)", &mut sol.urf_k),
                ("URF Turb Rate (omega)", &mut sol.urf_omega),
                ("URF Density (rho)", &mut sol.urf_rho),
            ] {
                muted(ui, t, lbl);
                changed |= ui.add(egui::DragValue::new(val).range(0.01..=1.0).speed(0.01).max_decimals(3)).changed();
                ui.end_row();
            }
            muted(ui, t, "Pseudo CFL");
            changed |= ui.add(egui::DragValue::new(&mut sol.pseudo_cfl).range(0.1..=1.0e5).speed(1.0).max_decimals(1)).changed();
            ui.end_row();
        });
    });

    ui.add_space(6.0_f32);
    card(ui, t, "Linear Solver & Compute Backend", |ui| {
        egui::Grid::new("sol_lin_grid").num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            changed |= combo_row(ui, t, "sol_linear", "Linear Solver", &mut sol.linear_solver, LINEAR_SOLVERS);
            muted(ui, t, "Hardware Backend");
            ui.horizontal(|ui| {
                egui::ComboBox::from_id_salt("sol_hw_backend")
                    .selected_text(sol.hardware_backend.as_str())
                    .width(145.0_f32)
                    .show_ui(ui, |ui| {
                        for b in HARDWARE_BACKENDS {
                            changed |= ui.selectable_value(&mut sol.hardware_backend, (*b).into(), *b).changed();
                        }
                    });
                let (tag, col) = if caps_loaded { ("[caps loaded]", t.ok_col) } else { ("[default]", t.text_muted) };
                ui.label(RichText::new(tag).monospace().size(9.5_f32).color(col));
            });
            ui.end_row();
        });
    });
    if changed { state.setup_tree.dirty = true; }
}

fn draw_report_defs_page(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    card(ui, t, "Report Definitions & Stopping Criteria", |ui| {
        ui.horizontal_wrapped(|ui| {
            for (lbl, kind) in [
                ("+ Force", "force"),
                ("+ Surf Int", "surface_integral"),
                ("+ Vol Int", "volume_integral"),
                ("+ Flux", "flux"),
            ] {
                if action_btn(ui, t, lbl, t.info_col, false).clicked() {
                    state.setup_tree.add_report_def(kind);
                }
            }
        });
        ui.add_space(6.0_f32);
        let mut changed = false;
        let mut remove_idx: Option<usize> = None;
        egui::ScrollArea::horizontal().id_salt("sol_rep_scroll").show(ui, |ui| {
            egui::Grid::new("sol_rep_grid").striped(true).spacing([6.0_f32, 4.0_f32]).show(ui, |ui| {
                for h in ["Name", "Kind", "Field", "Plot", "File", "Stop", "Std Tol", "Win", ""] {
                    ui.label(RichText::new(h).strong().size(10.0_f32).color(t.text_muted));
                }
                ui.end_row();
                for (i, r) in state.setup_tree.report_defs.iter_mut().enumerate() {
                    changed |= ui.add(egui::TextEdit::singleline(&mut r.name).desired_width(115.0_f32)).changed();
                    ui.label(RichText::new(&r.kind).monospace().size(9.5_f32).color(t.info_col));
                    changed |= ui.add(egui::TextEdit::singleline(&mut r.field).desired_width(72.0_f32)).changed();
                    changed |= ui.checkbox(&mut r.report_plot, "").changed();
                    changed |= ui.checkbox(&mut r.report_file, "").changed();
                    changed |= ui.checkbox(&mut r.stop_enabled, "").changed();
                    changed |= ui
                        .add_enabled(
                            r.stop_enabled,
                            egui::DragValue::new(&mut r.stop_std_tol)
                                .range(1.0e-12..=1.0e3)
                                .speed(1.0e-5)
                                .custom_formatter(|v, _| format!("{v:.1e}")),
                        )
                        .changed();
                    changed |= ui
                        .add_enabled(r.stop_enabled, egui::DragValue::new(&mut r.stop_window_iters).range(5..=5000))
                        .changed();
                    if ui.small_button("x").on_hover_text("Remove report definition").clicked() {
                        remove_idx = Some(i);
                    }
                    ui.end_row();
                }
            });
        });
        if let Some(i) = remove_idx {
            state.setup_tree.report_defs.remove(i);
            changed = true;
        }
        if changed { state.setup_tree.dirty = true; }
    });
}

fn draw_monitors_page(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    let mut changed = false;
    card(ui, t, "Convergence Monitors", |ui| {
        egui::Grid::new("sol_mon_grid").num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            muted(ui, t, "Target Residual");
            ui.add(
                egui::DragValue::new(&mut state.solve.target_residual)
                    .range(1.0e-12..=1.0e-1)
                    .speed(1.0e-7)
                    .custom_formatter(|v, _| format!("{v:.1e}")),
            );
            ui.end_row();
            muted(ui, t, "Auto-Stop Check");
            changed |= ui
                .checkbox(&mut state.setup_tree.solution.convergence_check_enabled, "Enable convergence check")
                .changed();
            ui.end_row();
        });
    });
    if changed { state.setup_tree.dirty = true; }

    ui.add_space(6.0_f32);
    card(ui, t, "Latest Residual Summary", |ui| {
        ui.horizontal(|ui| {
            ui.label(RichText::new(format!("Iter: {}", state.solve.iteration)).monospace().size(10.5_f32).color(t.text_primary));
            if state.solve.is_demo_data {
                ui.label(RichText::new("[Demo]").monospace().size(9.5_f32).color(t.warn_col));
            }
        });
        ui.add_space(3.0_f32);
        if let Some(last) = state.solve.residuals.last() {
            egui::Grid::new("sol_mon_res_kv").num_columns(2).spacing([14.0_f32, 4.0_f32]).show(ui, |ui| {
                for (lbl, val) in [
                    ("Ux", last.ux),
                    ("p", last.p),
                    ("T", last.t),
                    ("k", last.k),
                    ("omega", last.omega),
                    ("Mass Imbalance", state.solve.mass_imbalance),
                    ("Courant Max", state.solve.courant_max),
                ] {
                    muted(ui, t, lbl);
                    let col = if lbl != "Courant Max" && val <= state.solve.target_residual { t.ok_col } else { t.text_primary };
                    ui.label(RichText::new(format!("{val:.3e}")).monospace().size(10.5_f32).color(col));
                    ui.end_row();
                }
            });
        } else {
            muted(ui, t, "No residual samples recorded yet.");
        }
    });
}

fn draw_registers_page(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    card(ui, t, "Cell Registers", |ui| {
        let mut changed = false;
        if action_btn(ui, t, "+ Add Register", t.info_col, false).clicked() {
            let idx = state.setup_tree.cell_registers.len() + 1;
            state.setup_tree.cell_registers.push((format!("register_{idx}"), "yPlus > 1.0".into()));
            changed = true;
        }
        ui.add_space(5.0_f32);
        let mut remove_idx: Option<usize> = None;
        for (i, (name, expr)) in state.setup_tree.cell_registers.iter_mut().enumerate() {
            ui.horizontal(|ui| {
                changed |= ui.add(egui::TextEdit::singleline(name).desired_width(120.0_f32)).changed();
                changed |= ui.add(egui::TextEdit::singleline(expr).font(FontId::monospace(10.0_f32)).desired_width(190.0_f32)).changed();
                if ui.small_button("x").clicked() { remove_idx = Some(i); }
            });
        }
        if let Some(i) = remove_idx {
            state.setup_tree.cell_registers.remove(i);
            changed = true;
        }
        if changed { state.setup_tree.dirty = true; }
    });
}

fn draw_init_page(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    let zones: Vec<String> = state.setup_tree.cell_zones.iter().map(|z| z.name.clone()).collect();
    let mut trigger_ip_import = false;
    let mut changed = false;
    let init = &mut state.setup_tree.init_cfg;

    card(ui, t, "Solution Initialization", |ui| {
        egui::Grid::new("sol_init_grid").num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            changed |= combo_row(ui, t, "sol_init_method", "Method", &mut init.method, INIT_METHODS);
            muted(ui, t, "Reference Zone");
            egui::ComboBox::from_id_salt("sol_init_zone")
                .selected_text(init.ref_zone.as_str())
                .width(165.0_f32)
                .show_ui(ui, |ui| {
                    for z in &zones {
                        changed |= ui.selectable_value(&mut init.ref_zone, z.clone(), z).changed();
                    }
                });
            ui.end_row();
            muted(ui, t, "Gauge Pressure [Pa]");
            changed |= ui.add(egui::DragValue::new(&mut init.init_p_pa).speed(50.0).max_decimals(2)).changed();
            ui.end_row();
            muted(ui, t, "Velocity [m/s]");
            ui.horizontal(|ui| {
                for (ax, c) in ["X", "Y", "Z"].iter().zip(init.init_u_ms.iter_mut()) {
                    ui.label(RichText::new(*ax).monospace().size(9.5_f32).color(t.text_muted));
                    changed |= ui.add(egui::DragValue::new(c).speed(0.2).max_decimals(3)).changed();
                }
            });
            ui.end_row();
            muted(ui, t, "Temperature [K]");
            changed |= ui.add(egui::DragValue::new(&mut init.init_t_k).range(1.0..=10000.0).speed(1.0)).changed();
            ui.end_row();
            muted(ui, t, "Turb k [m2/s2]");
            changed |= ui.add(egui::DragValue::new(&mut init.init_k).range(1.0e-8..=1.0e5).speed(0.01)).changed();
            ui.end_row();
            muted(ui, t, "Turb omega [1/s]");
            changed |= ui.add(egui::DragValue::new(&mut init.init_omega).range(1.0e-4..=1.0e8).speed(1.0)).changed();
            ui.end_row();
            muted(ui, t, "Warmstart .ip Path");
            ui.horizontal(|ui| {
                changed |= ui.add(egui::TextEdit::singleline(&mut init.warmstart_ip_path).font(FontId::monospace(9.5_f32)).desired_width(145.0_f32)).changed();
                if action_btn(ui, t, "Import .ip...", t.info_col, false).clicked() {
                    trigger_ip_import = true;
                }
            });
            ui.end_row();
        });
    });

    ui.add_space(6.0_f32);
    card(ui, t, "Region Patch Rules", |ui| {
        if action_btn(ui, t, "+ Add Patch Rule", t.info_col, false).clicked() {
            let default_zone = zones.first().cloned().unwrap_or_else(|| "fluid_domain".into());
            init.region_patches.push(RegionPatchRule { zone_or_register: default_zone, field: "T".into(), value: 300.0 });
            changed = true;
        }
        ui.add_space(4.0_f32);
        let mut remove_idx: Option<usize> = None;
        for (i, rp) in init.region_patches.iter_mut().enumerate() {
            ui.horizontal(|ui| {
                changed |= ui.add(egui::TextEdit::singleline(&mut rp.zone_or_register).desired_width(105.0_f32)).changed();
                egui::ComboBox::from_id_salt(("sol_rp_field", i))
                    .selected_text(rp.field.as_str())
                    .width(68.0_f32)
                    .show_ui(ui, |ui| {
                        for f in PATCH_FIELDS {
                            changed |= ui.selectable_value(&mut rp.field, (*f).into(), *f).changed();
                        }
                    });
                changed |= ui.add(egui::DragValue::new(&mut rp.value).speed(1.0).max_decimals(4)).changed();
                if ui.small_button("x").clicked() { remove_idx = Some(i); }
            });
        }
        if let Some(i) = remove_idx {
            init.region_patches.remove(i);
            changed = true;
        }
    });
    if changed { state.setup_tree.dirty = true; }
    if trigger_ip_import { state.backend.push_action(BackendAction::InterpolateIp); }
}

fn draw_activities_page(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    card(ui, t, "Calculation Activities & Setup I/O", |ui| {
        ui.horizontal(|ui| {
            muted(ui, t, "Autosave Every [iters]");
            if ui.add(egui::DragValue::new(&mut state.setup_tree.solution.autosave_every).range(0..=10000)).changed() {
                state.setup_tree.dirty = true;
            }
        });
        ui.add_space(6.0_f32);
        ui.horizontal_wrapped(|ui| {
            if action_btn(ui, t, "Export Setup (.set)", t.active_border, false).clicked() {
                state.backend.push_action(BackendAction::ExportSet);
            }
            if action_btn(ui, t, "Import Setup (.set)", t.active_border, false).clicked() {
                state.backend.push_action(BackendAction::ImportSet);
            }
            if action_btn(ui, t, "Export .ip", t.info_col, false).clicked() {
                state.backend.push_action(BackendAction::ExportIp);
            }
        });
    });
}

fn draw_run_page(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    card(ui, t, "Run Calculation", |ui| {
        ui.horizontal_wrapped(|ui| {
            if action_btn(ui, t, "Start/Run", t.ok_col, true).clicked() {
                state.backend.push_action(BackendAction::StartSolver);
            }
            let active = state.solve.running && !state.solve.paused;
            let pause_lbl = if active { "Pause" } else { "Resume" };
            if action_btn(ui, t, pause_lbl, t.warn_col, false).clicked() {
                if active {
                    state.solve.paused = true;
                    state.last_status_msg = format!("Solver paused at iter {}", state.solve.iteration);
                } else {
                    state.solve.running = true;
                    state.solve.paused = false;
                    state.last_status_msg = format!("Solver running from iter {}", state.solve.iteration);
                }
            }
            if action_btn(ui, t, "Write Now", t.active_border, false).clicked() {
                state.backend.push_action(BackendAction::WriteNow);
            }
            if action_btn(ui, t, "Stop", t.warn_col, false).clicked() {
                state.backend.push_action(BackendAction::StopGraceful);
            }
            if action_btn(ui, t, "Abort", t.err_col, false).clicked() {
                state.backend.push_action(BackendAction::AbortSolver);
            }
        });
        ui.add_space(6.0_f32);
        egui::Grid::new("sol_run_grid").num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            muted(ui, t, "Exec Mode");
            egui::ComboBox::from_id_salt("sol_run_exec_mode")
                .selected_text(state.backend.selected_solver_mode.label())
                .width(165.0_f32)
                .show_ui(ui, |ui| {
                    for m in SolverExecMode::ALL {
                        ui.selectable_value(&mut state.backend.selected_solver_mode, m, m.label());
                    }
                });
            ui.end_row();
            muted(ui, t, "MPI Ranks");
            ui.add(egui::DragValue::new(&mut state.backend.mpi_ranks).range(1..=512));
            ui.end_row();
            muted(ui, t, "End Time [s]");
            ui.add(egui::DragValue::new(&mut state.backend.end_time).range(1.0e-6..=1.0e6).speed(0.05).max_decimals(4));
            ui.end_row();
            muted(ui, t, "Write Interval [s]");
            ui.add(egui::DragValue::new(&mut state.backend.write_interval).range(1.0e-6..=1.0e5).speed(0.01).max_decimals(4));
            ui.end_row();
            muted(ui, t, "Max Iterations");
            ui.add(egui::DragValue::new(&mut state.backend.solver_max_iters).range(1..=100_000));
            ui.end_row();
            muted(ui, t, "Time Step dt [s]");
            ui.add(
                egui::DragValue::new(&mut state.solve.dt_s)
                    .range(1.0e-9..=1.0)
                    .speed(1.0e-6)
                    .custom_formatter(|v, _| format!("{v:.2e}")),
            );
            ui.end_row();
            muted(ui, t, "SHM Ring");
            ui.horizontal(|ui| {
                ui.add(egui::TextEdit::singleline(&mut state.solve.shm_ring_name).font(FontId::monospace(9.5_f32)).desired_width(120.0_f32));
                let ring_accent = if state.solve.shm_connected { t.ok_col } else { t.active_border };
                if action_btn(ui, t, "Connect SHM", ring_accent, false).clicked() {
                    state.backend.push_action(BackendAction::ConnectShm);
                }
            });
            ui.end_row();
            muted(ui, t, "Async Mode");
            ui.checkbox(&mut state.backend.solver_async_mode, "Non-blocking execution");
            ui.end_row();
            muted(ui, t, "Write Results");
            ui.checkbox(&mut state.backend.solver_write_results, "Persist output fields");
            ui.end_row();
        });
    });
}

/// Dispatches the active Solution tree node to its dedicated task page.
pub fn draw_solution_task_page(
    ui: &mut egui::Ui,
    state: &mut CockpitState,
    hover: &mut HoverExplainerState,
    node: &TreeNodeId,
) {
    let t = current_tokens(ui.ctx());
    match node {
        TreeNodeId::SolMethods => draw_methods_page(ui, &t, state),
        TreeNodeId::SolControls => {
            let hdr = ui.label(RichText::new("Stabilization & Hardware Controls").size(10.0_f32).color(t.text_muted));
            hover.hover_key("viscous_sst", &hdr);
            draw_controls_page(ui, &t, state);
        }
        TreeNodeId::SolReportDefs => draw_report_defs_page(ui, &t, state),
        TreeNodeId::SolMonitors => draw_monitors_page(ui, &t, state),
        TreeNodeId::SolCellRegisters => draw_registers_page(ui, &t, state),
        TreeNodeId::SolInit => draw_init_page(ui, &t, state),
        TreeNodeId::SolActivities => draw_activities_page(ui, &t, state),
        TreeNodeId::SolRun => draw_run_page(ui, &t, state),
        other => {
            ui.label(RichText::new(format!("No solution controls for {}.", other.title())).color(t.text_muted));
        }
    }
}
