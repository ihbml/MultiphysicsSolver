//! Engineering plot, wall-gradient analysis, probe table, and report export drawer.
//!
//! All UI labels, tooltips, units, and readouts use strict pure ASCII.

use std::time::Duration;

use egui::{Align, Color32, CornerRadius, Layout, RichText, Stroke};
use egui_plot::{Corner, Legend, Line, LineStyle, Plot, PlotPoints, Points, VLine};

use crate::state::backend_session::BackendAction;
use crate::state::post_state::PostExportKind;
use crate::state::spline_probe::{EngineeringSample, ProbeKind, ProbePickMode};
use crate::state::CockpitState;
use crate::ui::display_units::TempUnit;
use crate::ui::theme::{current_tokens, matte_toggle, ACID_LIME, ELECTRIC_BLUE_TINT, VIBRANT_PINK};

const TAB_STORAGE_ID: &str = "post_eng_drawer_tab";
const TAB_OVERRIDE_ID: &str = "post_eng_drawer_tab_override";
const LEFT_MODE_ID: &str = "post_eng_left_mode";
const RIGHT_MODE_ID: &str = "post_eng_right_mode";

const DRAWER_TABS: [(usize, &str); 4] = [
    (0, "Wall Gradient"),
    (1, "Aero & BL"),
    (2, "Table & Pts"),
    (3, "Report & Export"),
];

#[derive(Clone, Copy, PartialEq, Eq)]
enum LeftThermalMode { Temp, DtDs }

impl LeftThermalMode {
    fn from_usize(v: usize) -> Self { if v == 1 { Self::DtDs } else { Self::Temp } }
    fn as_usize(self) -> usize { match self { Self::Temp => 0, Self::DtDs => 1 } }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum RightNormalMode { DtDn, HeatFlux, Htc }

impl RightNormalMode {
    fn from_usize(v: usize) -> Self { match v { 1 => Self::HeatFlux, 2 => Self::Htc, _ => Self::DtDn } }
    fn as_usize(self) -> usize { match self { Self::DtDn => 0, Self::HeatFlux => 1, Self::Htc => 2 } }
}

/// Renders the bottom post-processing engineering analysis drawer.
pub fn draw_post_engineering_drawer(ctx: &egui::Context, state: &mut CockpitState) {
    if state.zen_mode { return; }

    let tab_id = egui::Id::new(TAB_STORAGE_ID);
    let override_id = egui::Id::new(TAB_OVERRIDE_ID);
    let mut active_tab = ctx.data_mut(|d| {
        if let Some(forced) = d.remove_temp::<usize>(override_id) {
            let clamped = forced.min(3);
            d.insert_temp(tab_id, clamped);
            clamped
        } else {
            (*d.get_temp_mut_or(tab_id, 0usize)).min(3)
        }
    });

    let t = current_tokens(ctx);
    egui::TopBottomPanel::bottom("cfd_post_plot_drawer")
        .resizable(true)
        .default_height(238.0_f32)
        .height_range(165.0_f32..=400.0_f32)
        .frame(egui::Frame::new().fill(t.panel).stroke(Stroke::new(1.0_f32, t.hairline)).inner_margin(egui::Margin::same(7)))
        .show(ctx, |ui| {
            draw_toolbar_strip(ctx, ui, state, &mut active_tab);
            ui.add_space(4.0_f32);
            ui.painter().hline(ui.max_rect().x_range(), ui.cursor().top(), Stroke::new(1.0_f32, t.hairline));
            ui.add_space(4.0_f32);

            match active_tab {
                0 => draw_wall_gradient_tab(ctx, ui, state),
                1 => draw_aero_bl_tab(ui, state),
                2 => draw_table_and_points_tab(ui, state),
                _ => draw_report_export_tab(ui, state),
            }
        });

    ctx.data_mut(|d| d.insert_temp(tab_id, active_tab));
}

fn draw_toolbar_strip(ctx: &egui::Context, ui: &mut egui::Ui, state: &mut CockpitState, active_tab: &mut usize) {
    let t = current_tokens(ctx);
    let has_mesh = state.backend.active_mesh_id.is_some() || state.backend.active_case_dir.is_some();
    let mut dirty = false;

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = egui::vec2(4.0_f32, 2.0_f32);

        let n_probes = state.post.splines.probes.len();
        let active_idx = (n_probes > 0).then(|| state.post.splines.active_probe_idx.min(n_probes - 1));
        let selected_label = active_idx
            .map(|i| {
                let p = &state.post.splines.probes[i];
                format!("{} [{}]", p.name, p.kind.label())
            })
            .unwrap_or_else(|| "(no probe)".into());

        let mut next_idx = active_idx.unwrap_or(0);
        egui::ComboBox::from_id_salt("post_eng_active_probe")
            .selected_text(RichText::new(selected_label).size(10.0_f32))
            .width(168.0_f32)
            .show_ui(ui, |ui| {
                for (i, p) in state.post.splines.probes.iter().enumerate() {
                    ui.selectable_value(&mut next_idx, i, format!("{} [{}]", p.name, p.kind.label()));
                }
            });
        if let Some(cur) = active_idx {
            if next_idx != cur && next_idx < n_probes {
                state.post.splines.active_probe_idx = next_idx;
                state.post.splines.hovered_sample = None;
                dirty = true;
            }
        }

        let from_backend = active_idx
            .map(|i| state.post.splines.probes[i].from_backend)
            .unwrap_or(state.post.probe_from_backend);
        let (src_lbl, src_col) = if from_backend { ("[Backend]", t.ok_col) } else { ("[Demo]", t.text_muted) };
        egui::Frame::new()
            .fill(t.canvas)
            .stroke(Stroke::new(1.0_f32, src_col.gamma_multiply(0.55_f32)))
            .corner_radius(CornerRadius::same(2))
            .inner_margin(egui::Margin::symmetric(4, 1))
            .show(ui, |ui| {
                ui.label(RichText::new(src_lbl).monospace().size(9.0_f32).color(src_col));
            });

        let pick_mode = state.post.splines.pick_mode;
        if tool_chip(ui, matches!(pick_mode, ProbePickMode::PickLineStart | ProbePickMode::PickLineEnd), "Line (2pt)").clicked() {
            state.post.splines.start_new_probe(ProbeKind::Line, ProbePickMode::PickLineStart);
            dirty = true;
        }
        if tool_chip(ui, pick_mode == ProbePickMode::AppendSplinePoint, "Wall Spline").clicked() {
            state.post.splines.start_new_probe(ProbeKind::WallSpline, ProbePickMode::AppendSplinePoint);
            dirty = true;
        }
        if tool_chip(ui, pick_mode == ProbePickMode::PickBlNormalPoint, "BL Rake").clicked() {
            state.post.splines.start_new_probe(ProbeKind::BoundaryLayerNormalRake, ProbePickMode::PickBlNormalPoint);
            dirty = true;
        }

        if pick_mode != ProbePickMode::None {
            let done_btn = egui::Button::new(RichText::new("Done Picking").size(9.5_f32).strong().color(t.warn_col))
                .fill(t.active_pill)
                .stroke(Stroke::new(1.0_f32, t.warn_col))
                .corner_radius(CornerRadius::same(2));
            if ui.add(done_btn).clicked() {
                state.post.splines.pick_mode = ProbePickMode::None;
                dirty = true;
            }
            let pulse = (0.55_f64 + 0.45_f64 * (ctx.input(|i| i.time) * 4.5_f64).sin()) as f32;
            ui.label(RichText::new(format!("> {}", pick_mode.label())).monospace().size(9.0_f32).color(t.warn_col.gamma_multiply(pulse)));
            ctx.request_repaint_after(Duration::from_millis(80));
        }

        let can_snap = active_idx.map(|i| state.post.splines.probes[i].kind != ProbeKind::BoundaryLayerNormalRake).unwrap_or(false);
        let mut snap_val = active_idx.map(|i| state.post.splines.probes[i].snap_to_wall).unwrap_or(false);
        if ui.add_enabled(can_snap, egui::Checkbox::new(&mut snap_val, RichText::new("Snap").size(9.5_f32))).changed() {
            if let Some(i) = active_idx {
                let probe = &mut state.post.splines.probes[i];
                probe.snap_to_wall = snap_val;
                probe.recompute(&state.surface, None);
                state.post.splines.hovered_sample = None;
                dirty = true;
            }
        }

        if matte_toggle(ui, state.post.splines.show_normal_needles, "Needles").clicked() {
            state.post.splines.show_normal_needles = !state.post.splines.show_normal_needles;
            dirty = true;
        }

        ui.menu_button(RichText::new("More v").size(9.5_f32).color(t.text_primary), |ui| {
            if ui.button("Add Chord Spline Preset").clicked() {
                state.post.splines.add_preset_chord_spline(&state.surface, None);
                dirty = true;
                ui.close_menu();
            }
            if ui.button("Add LE Span Spline Preset").clicked() {
                state.post.splines.add_preset_le_span_spline(&state.surface, None);
                dirty = true;
                ui.close_menu();
            }
            ui.separator();
            if ui.add_enabled(active_idx.is_some(), egui::Button::new("Clear Control Points")).clicked() {
                state.post.splines.clear_active_points();
                dirty = true;
                ui.close_menu();
            }
            if ui.add_enabled(active_idx.is_some(), egui::Button::new("Delete Active Probe")).clicked() {
                state.post.splines.remove_active_probe();
                dirty = true;
                ui.close_menu();
            }
            ui.separator();
            if ui.add_enabled(has_mesh, egui::Button::new("In-Situ Probe (Backend)")).clicked() {
                state.backend.push_action(BackendAction::RunInsituSlice { mode: "line".into() });
                ui.close_menu();
            }
        });

        let mut draw_tabs = |ui: &mut egui::Ui, rev: bool| {
            let iter: Box<dyn Iterator<Item = &(usize, &str)>> = if rev {
                Box::new(DRAWER_TABS.iter().rev())
            } else {
                Box::new(DRAWER_TABS.iter())
            };
            for &(tab_idx, label) in iter {
                let active = *active_tab == tab_idx;
                let btn = egui::Button::new(RichText::new(label).size(9.5_f32).color(if active { t.text_primary } else { t.text_muted }))
                    .fill(if active { t.active_pill } else { t.canvas })
                    .stroke(Stroke::new(1.0_f32, if active { t.info_col } else { t.hairline }))
                    .corner_radius(CornerRadius::same(2));
                if ui.add(btn).clicked() { *active_tab = tab_idx; }
            }
        };
        if ui.available_width() >= 340.0_f32 {
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                ui.spacing_mut().item_spacing = egui::vec2(3.0_f32, 2.0_f32);
                draw_tabs(ui, true);
            });
        } else {
            draw_tabs(ui, false);
        }
    });

    if dirty { mark_viewport_dirty(state); }
}

fn draw_wall_gradient_tab(ctx: &egui::Context, ui: &mut egui::Ui, state: &mut CockpitState) {
    let t = current_tokens(ctx);
    let temp_unit = state.backend.display_units.temp;
    let t_lbl = temp_unit.label();
    let Some(active_idx) = active_probe_index(state) else {
        draw_empty_notice(ui, "No active probe. Use 'Line (2pt)', 'Wall Spline', 'BL Rake', or 'More v' to create one.");
        return;
    };

    let hovered_idx = state.post.splines.hovered_sample;
    let mut next_hover = hovered_idx;
    let left_id = egui::Id::new(LEFT_MODE_ID);
    let right_id = egui::Id::new(RIGHT_MODE_ID);
    let mut left_mode = LeftThermalMode::from_usize(ctx.data_mut(|d| *d.get_temp_mut_or(left_id, 0usize)));
    let mut right_mode = RightNormalMode::from_usize(ctx.data_mut(|d| *d.get_temp_mut_or(right_id, 0usize)));

    {
        let probe = &state.post.splines.probes[active_idx];
        let k = &probe.kpis;
        let kpi_txt = format!(
            "L = {} mm | T: {}..{} {} | max |dT/ds| = {} K/m | max |dT/dn| = {} K/m | q_w max = {} W/m^2 | Q_line = {} W/m",
            fmt_f(k.total_length_m * 1000.0_f64, 1),
            fmt_f(convert_temp(temp_unit, k.t_min_k), 1),
            fmt_f(convert_temp(temp_unit, k.t_max_k), 1),
            t_lbl,
            fmt_f(k.max_abs_dt_ds, 0),
            fmt_f(k.max_abs_dt_dn, 0),
            fmt_f(k.q_w_max_w_m2, 0),
            fmt_f(k.q_line_integral_w_m, 1),
        );
        ui.horizontal(|ui| {
            ui.label(RichText::new(kpi_txt).monospace().size(9.5_f32).color(t.text_primary));
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                if let Some(s) = hovered_idx.and_then(|i| probe.samples.get(i)) {
                    let txt = format!(
                        "s={}mm T={}{} dT/dn={} q_w={} patch={}",
                        fmt_f(s.s_m * 1000.0_f64, 1), fmt_f(convert_temp(temp_unit, s.temp_k), 1), t_lbl,
                        fmt_f(s.dt_dn_k_m, 0), fmt_f(s.q_w_w_m2, 0), sanitize_ascii(&s.patch_name),
                    );
                    ui.label(RichText::new(txt).monospace().size(9.5_f32).color(t.ok_col));
                } else {
                    ui.label(RichText::new(format!("{} samples", probe.samples.len())).monospace().size(9.0_f32).color(t.text_muted));
                }
            });
        });
    }
    ui.add_space(2.0_f32);

    if state.post.splines.probes[active_idx].samples.is_empty() {
        draw_empty_notice(ui, "Active probe has no evaluated samples yet. Pick points on the CAD wall or choose a preset.");
        return;
    }

    let plot_h = (ui.available_height() - 24.0_f32).max(90.0_f32);
    let (left_pts, left_idxs, right_pts, right_idxs, s_axis, hover_s_mm) = {
        let probe = &state.post.splines.probes[active_idx];
        let cap = probe.samples.len();
        let (mut lp, mut li, mut rp, mut ri, mut sa) = (Vec::with_capacity(cap), Vec::with_capacity(cap), Vec::with_capacity(cap), Vec::with_capacity(cap), Vec::with_capacity(cap));
        for (i, s) in probe.samples.iter().enumerate() {
            let s_mm = s.s_m * 1000.0_f64;
            sa.push(s_mm);
            let ly = match left_mode { LeftThermalMode::Temp => convert_temp(temp_unit, s.temp_k), LeftThermalMode::DtDs => s.dt_ds_k_m };
            if s_mm.is_finite() && ly.is_finite() { lp.push([s_mm, ly]); li.push(i); }
            let ry = match right_mode { RightNormalMode::DtDn => s.dt_dn_k_m, RightNormalMode::HeatFlux => s.q_w_w_m2, RightNormalMode::Htc => s.htc_w_m2k };
            if s_mm.is_finite() && ry.is_finite() { rp.push([s_mm, ry]); ri.push(i); }
        }
        let hs = hovered_idx.and_then(|i| probe.samples.get(i)).map(|s| s.s_m * 1000.0_f64).filter(|v| v.is_finite());
        (lp, li, rp, ri, sa, hs)
    };

    ui.columns(2, |cols| {
        cols[0].horizontal(|ui| {
            ui.spacing_mut().item_spacing = egui::vec2(3.0_f32, 0.0_f32);
            if mode_pill(ui, left_mode == LeftThermalMode::Temp, "T(s)").clicked() { left_mode = LeftThermalMode::Temp; }
            if mode_pill(ui, left_mode == LeftThermalMode::DtDs, "dT/ds(s)").clicked() { left_mode = LeftThermalMode::DtDs; }
        });
        let (l_ylabel, l_name, l_col, l_unit) = match left_mode {
            LeftThermalMode::Temp => (format!("T [{t_lbl}]"), "T(s)", t.info_col, t_lbl),
            LeftThermalMode::DtDs => ("dT/ds [K/m]".to_string(), "dT/ds(s)", t.warn_col, "K/m"),
        };
        let l_hover = find_point_for_sample(&left_pts, &left_idxs, hovered_idx);
        if let Some(idx) = render_sync_plot(&mut cols[0], "post_eng_left_thermal", plot_h, l_ylabel, l_name, l_col, l_unit, left_pts, hover_s_mm, l_hover, &s_axis) {
            next_hover = Some(idx);
        }

        cols[1].horizontal(|ui| {
            ui.spacing_mut().item_spacing = egui::vec2(3.0_f32, 0.0_f32);
            if mode_pill(ui, right_mode == RightNormalMode::DtDn, "dT/dn [K/m]").clicked() { right_mode = RightNormalMode::DtDn; }
            if mode_pill(ui, right_mode == RightNormalMode::HeatFlux, "q_w [W/m^2]").clicked() { right_mode = RightNormalMode::HeatFlux; }
            if mode_pill(ui, right_mode == RightNormalMode::Htc, "HTC h [W/(m^2 K)]").clicked() { right_mode = RightNormalMode::Htc; }
        });
        let (r_ylabel, r_name, r_col, r_unit) = match right_mode {
            RightNormalMode::DtDn => ("dT/dn [K/m]", "dT/dn(s)", VIBRANT_PINK, "K/m"),
            RightNormalMode::HeatFlux => ("q_w [W/m^2]", "q_w(s)", t.warn_col, "W/m^2"),
            RightNormalMode::Htc => ("h [W/(m^2 K)]", "h(s)", t.ok_col, "W/(m^2 K)"),
        };
        let r_hover = find_point_for_sample(&right_pts, &right_idxs, hovered_idx);
        if let Some(idx) = render_sync_plot(&mut cols[1], "post_eng_right_normal", plot_h, r_ylabel.into(), r_name, r_col, r_unit, right_pts, hover_s_mm, r_hover, &s_axis) {
            next_hover = Some(idx);
        }
    });

    ctx.data_mut(|d| {
        d.insert_temp(left_id, left_mode.as_usize());
        d.insert_temp(right_id, right_mode.as_usize());
    });
    if next_hover != state.post.splines.hovered_sample {
        state.post.splines.hovered_sample = next_hover;
        mark_viewport_dirty(state);
    }
}

#[allow(clippy::too_many_arguments)]
fn render_sync_plot(
    ui: &mut egui::Ui,
    id: &str,
    height: f32,
    y_label: String,
    series_name: &'static str,
    color: Color32,
    unit: &str,
    pts: Vec<[f64; 2]>,
    hover_s_mm: Option<f64>,
    hover_pt: Option<[f64; 2]>,
    s_axis: &[f64],
) -> Option<usize> {
    let t = current_tokens(ui.ctx());
    let unit_owned = unit.to_string();
    Plot::new(id)
        .height(height)
        .x_axis_label("s [mm]")
        .y_axis_label(y_label)
        .label_formatter(move |name, pt| format!("{name}\ns = {:.2} mm\n{:.2} {unit_owned}", pt.x, pt.y))
        .show(ui, |plot_ui| {
            if !pts.is_empty() {
                plot_ui.line(Line::new(PlotPoints::new(pts)).color(color).width(1.8_f32).name(series_name));
            }
            if let Some(hx) = hover_s_mm {
                plot_ui.vline(VLine::new(hx).color(t.text_muted).width(1.0_f32).style(LineStyle::dashed_dense()));
            }
            if let Some(hp) = hover_pt {
                plot_ui.points(Points::new(vec![hp]).color(ACID_LIME).radius(4.2_f32).name("Cursor"));
            }
            if plot_ui.response().hovered() {
                return plot_ui.pointer_coordinate().and_then(|pt| find_nearest_x(s_axis, pt.x));
            }
            None
        })
        .inner
}

fn draw_aero_bl_tab(ui: &mut egui::Ui, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let active_idx = active_probe_index(state);
    let use_spline = active_idx.map(|i| !state.post.splines.probes[i].samples.is_empty()).unwrap_or(false);

    let (cp_pts, cp_x_all, cp_idxs, bl_pts, bl_logx_all, bl_idxs, hovered_idx, src_note) = if use_spline {
        let probe = &state.post.splines.probes[active_idx.unwrap()];
        let cap = probe.samples.len();
        let (mut cp, mut cx, mut ci, mut bp, mut bx, mut bi) = (
            Vec::with_capacity(cap), Vec::with_capacity(cap), Vec::with_capacity(cap),
            Vec::with_capacity(cap), Vec::with_capacity(cap), Vec::with_capacity(cap),
        );
        for (i, s) in probe.samples.iter().enumerate() {
            cx.push(s.s_norm);
            if s.s_norm.is_finite() && s.cp.is_finite() { cp.push([s.s_norm, -s.cp]); ci.push(i); }
            let lx = s.y_plus.max(1.0e-6_f64).log10();
            bx.push(lx);
            if lx.is_finite() && s.u_plus.is_finite() && s.y_plus > 0.0_f64 { bp.push([lx, s.u_plus]); bi.push(i); }
        }
        (cp, cx, ci, bp, bx, bi, state.post.splines.hovered_sample, format!("Active probe: {}", sanitize_ascii(&probe.name)))
    } else {
        let lp = &state.post.line_probe;
        let (mut cp, mut ci, mut bp, mut bx, mut bi) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (i, (&x, &c)) in lp.xc.iter().zip(lp.cp.iter()).enumerate() {
            if x.is_finite() && c.is_finite() { cp.push([x, -c]); ci.push(i); }
        }
        for (i, (&yp, &up)) in lp.yplus.iter().zip(lp.uplus.iter()).enumerate() {
            let lx = yp.max(1.0e-6_f64).log10();
            bx.push(lx);
            if lx.is_finite() && up.is_finite() && yp > 0.0_f64 { bp.push([lx, up]); bi.push(i); }
        }
        (cp, lp.xc.clone(), ci, bp, bx, bi, lp.hovered_sample, "Fallback: Line Probe 01 (active probe empty)".into())
    };

    ui.label(RichText::new(src_note).monospace().size(9.0_f32).color(t.text_muted));
    ui.add_space(2.0_f32);

    let plot_h = (ui.available_height() - 22.0_f32).max(90.0_f32);
    let mut next_hover = hovered_idx;
    let cp_hover = find_point_for_sample(&cp_pts, &cp_idxs, hovered_idx);
    let bl_hover = find_point_for_sample(&bl_pts, &bl_idxs, hovered_idx);

    let visc_ref: Vec<[f64; 2]> = (0..=28).map(|k| {
        let log_y = -0.8_f64 + (k as f64) / 28.0_f64 * (11.0_f64.log10() + 0.8_f64);
        [log_y, 10.0_f64.powf(log_y)]
    }).collect();
    let log_ref: Vec<[f64; 2]> = (0..=32).map(|k| {
        let yp = 10.0_f64.powf(1.0_f64 + (k as f64) / 32.0_f64 * 2.0_f64);
        [yp.log10(), (1.0_f64 / 0.41_f64) * yp.ln() + 5.2_f64]
    }).collect();

    ui.columns(2, |cols| {
        cols[0].label(RichText::new("Cp vs s/L (inverted)").size(10.0_f32).color(t.text_primary));
        let cp_resp = Plot::new("post_eng_cp_vs_sl")
            .height(plot_h)
            .x_axis_label("Normalized Arc Length s/L")
            .y_axis_label("Cp (inverted)")
            .include_x(0.0_f64)
            .include_x(1.0_f64)
            .y_axis_formatter(|gm, _| format!("{:.2}", -gm.value))
            .label_formatter(|name, pt| format!("{name}\ns/L = {:.3}\nCp = {:.3}", pt.x, -pt.y))
            .show(&mut cols[0], |plot_ui| {
                if !cp_pts.is_empty() {
                    plot_ui.line(Line::new(PlotPoints::new(cp_pts.clone())).color(t.info_col).width(1.8_f32).name("Cp(s/L)"));
                    plot_ui.points(Points::new(PlotPoints::new(cp_pts)).color(t.info_col).radius(2.0_f32).name("Samples"));
                }
                if let Some(hp) = cp_hover {
                    plot_ui.vline(VLine::new(hp[0]).color(t.text_muted).width(1.0_f32).style(LineStyle::dashed_dense()));
                    plot_ui.points(Points::new(vec![hp]).color(ACID_LIME).radius(4.2_f32).name("Cursor"));
                }
                if plot_ui.response().hovered() {
                    return plot_ui.pointer_coordinate().and_then(|pt| find_nearest_x(&cp_x_all, pt.x));
                }
                None
            });
        if let Some(idx) = cp_resp.inner { next_hover = Some(idx); }

        cols[1].label(RichText::new("Law of the Wall u+(y+)").size(10.0_f32).color(t.text_primary));
        let bl_resp = Plot::new("post_eng_law_of_wall")
            .height(plot_h)
            .x_axis_label("y+")
            .y_axis_label("u+")
            .x_axis_formatter(|gm, _| format!("10^{:.1}", gm.value))
            .label_formatter(|name, pt| format!("{name}\ny+ = {:.2}\nu+ = {:.2}", 10.0_f64.powf(pt.x), pt.y))
            .legend(Legend::default().position(Corner::LeftTop).background_alpha(0.75_f32).text_style(egui::TextStyle::Small))
            .show(&mut cols[1], |plot_ui| {
                plot_ui.line(Line::new(PlotPoints::new(visc_ref)).color(t.text_muted).width(1.1_f32).style(LineStyle::dashed_dense()).name("u+ = y+"));
                plot_ui.line(Line::new(PlotPoints::new(log_ref)).color(t.text_muted).width(1.1_f32).style(LineStyle::dashed_loose()).name("Log-law (k=0.41, B=5.2)"));
                if !bl_pts.is_empty() {
                    plot_ui.line(Line::new(PlotPoints::new(bl_pts.clone())).color(VIBRANT_PINK.gamma_multiply(0.75_f32)).width(1.4_f32));
                    plot_ui.points(Points::new(PlotPoints::new(bl_pts)).color(VIBRANT_PINK).radius(2.5_f32).name("Probe Samples"));
                }
                if let Some(hp) = bl_hover {
                    plot_ui.points(Points::new(vec![hp]).color(ACID_LIME).radius(4.2_f32).name("Cursor"));
                }
                if plot_ui.response().hovered() {
                    return plot_ui.pointer_coordinate().and_then(|pt| find_nearest_x(&bl_logx_all, pt.x));
                }
                None
            });
        if let Some(idx) = bl_resp.inner { next_hover = Some(idx); }
    });

    if use_spline {
        if next_hover != state.post.splines.hovered_sample {
            state.post.splines.hovered_sample = next_hover;
            mark_viewport_dirty(state);
        }
    } else if next_hover != state.post.line_probe.hovered_sample {
        state.post.line_probe.hovered_sample = next_hover;
        mark_viewport_dirty(state);
    }
}

fn draw_table_and_points_tab(ui: &mut egui::Ui, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let Some(active_idx) = active_probe_index(state) else {
        draw_empty_notice(ui, "No active probe. Create a probe or add a preset from 'More v' to edit points and inspect samples.");
        return;
    };

    let temp_unit = state.backend.display_units.temp;
    let t_col_hdr = format!("T [{}]", temp_unit.label());
    let avail_h = ui.available_height().max(80.0_f32);
    let mut dirty = false;

    ui.horizontal_top(|ui| {
        ui.allocate_ui_with_layout(egui::vec2(280.0_f32, avail_h), Layout::top_down(Align::LEFT), |ui| {
            egui::Frame::new()
                .fill(t.elevated)
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .corner_radius(CornerRadius::same(2))
                .inner_margin(egui::Margin::same(6))
                .show(ui, |ui| {
                    ui.set_min_width(ui.available_width());
                    let mut recompute = false;
                    let mut remove_cp: Option<usize> = None;
                    {
                        let probe = &mut state.post.splines.probes[active_idx];
                        ui.label(RichText::new("Thermal Model Constants").strong().size(10.0_f32));
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("k_fluid [W/(m K)]").size(9.5_f32).color(t.text_muted));
                            if ui.add(egui::DragValue::new(&mut probe.k_fluid_w_mk).speed(0.002_f64).range(1.0e-4_f64..=1000.0_f64).max_decimals(4)).changed() {
                                recompute = true;
                            }
                        });
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("T_ref [K]").size(9.5_f32).color(t.text_muted));
                            if ui.add(egui::DragValue::new(&mut probe.t_ref_k).speed(1.0_f64).range(1.0_f64..=5000.0_f64).max_decimals(1)).changed() {
                                recompute = true;
                            }
                        });

                        ui.add_space(4.0_f32);
                        ui.label(RichText::new(format!("Control Points ({})", probe.control_points.len())).strong().size(10.0_f32));
                        let cp_h = (avail_h - 94.0_f32).max(40.0_f32);
                        egui::ScrollArea::vertical().id_salt("post_eng_cp_scroll").max_height(cp_h).auto_shrink([false, false]).show(ui, |ui| {
                            if probe.control_points.is_empty() {
                                ui.label(RichText::new("(empty)").size(9.0_f32).color(t.text_muted));
                            }
                            for (i, cp) in probe.control_points.iter().enumerate() {
                                ui.horizontal(|ui| {
                                    ui.label(RichText::new(format!("#{i}")).monospace().size(9.0_f32).color(t.info_col));
                                    let info = format!(
                                        "{} [{:.1},{:.1},{:.1}]mm",
                                        sanitize_ascii(&cp.patch_name),
                                        cp.world_pos[0] * 1000.0_f64, cp.world_pos[1] * 1000.0_f64, cp.world_pos[2] * 1000.0_f64,
                                    );
                                    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                                        let x_btn = egui::Button::new(RichText::new("x").size(8.5_f32).color(t.text_muted))
                                            .min_size(egui::vec2(16.0_f32, 15.0_f32))
                                            .fill(t.canvas)
                                            .stroke(Stroke::new(1.0_f32, t.hairline));
                                        if ui.add(x_btn).on_hover_text("Remove control point").clicked() { remove_cp = Some(i); }
                                        ui.with_layout(Layout::left_to_right(Align::Center), |ui| {
                                            ui.add(egui::Label::new(RichText::new(info).monospace().size(8.5_f32).color(t.text_primary)).truncate());
                                        });
                                    });
                                });
                            }
                        });
                    }
                    if let Some(rm_i) = remove_cp {
                        let probe = &mut state.post.splines.probes[active_idx];
                        if rm_i < probe.control_points.len() {
                            probe.control_points.remove(rm_i);
                            recompute = true;
                            state.post.splines.hovered_sample = None;
                        }
                    }
                    if recompute {
                        state.post.splines.probes[active_idx].recompute(&state.surface, None);
                        dirty = true;
                    }
                });
        });

        ui.add_space(6.0_f32);

        let mut clicked_row: Option<usize> = None;
        let hovered_idx = state.post.splines.hovered_sample;
        let probe = &state.post.splines.probes[active_idx];
        ui.vertical(|ui| {
            egui::ScrollArea::both().id_salt("post_eng_sample_scroll").max_height(avail_h).auto_shrink([false, false]).show(ui, |ui| {
                if probe.samples.is_empty() {
                    ui.label(RichText::new("No samples computed for active probe.").size(9.5_f32).color(t.text_muted));
                    return;
                }
                egui::Grid::new("post_eng_sample_table").striped(true).spacing([9.0_f32, 2.0_f32]).show(ui, |ui| {
                    for hdr in ["s [mm]", "Patch", t_col_hdr.as_str(), "dT/ds", "dT/dn", "q_w", "h", "p [Pa]", "|U|", "y+"] {
                        ui.label(RichText::new(hdr).monospace().strong().size(9.0_f32).color(t.text_muted));
                    }
                    ui.end_row();
                    for (i, s) in probe.samples.iter().enumerate() {
                        let is_sel = hovered_idx == Some(i);
                        let col = if is_sel { t.ok_col } else { t.text_primary };
                        if render_sample_row(ui, s, temp_unit, is_sel, col) { clicked_row = Some(i); }
                        ui.end_row();
                    }
                });
            });
        });
        if let Some(i) = clicked_row {
            state.post.splines.hovered_sample = Some(i);
            dirty = true;
        }
    });

    if dirty { mark_viewport_dirty(state); }
}

fn render_sample_row(ui: &mut egui::Ui, s: &EngineeringSample, temp_unit: TempUnit, selected: bool, col: Color32) -> bool {
    let t = current_tokens(ui.ctx());
    let resp = ui.selectable_label(selected, RichText::new(fmt_f(s.s_m * 1000.0_f64, 2)).monospace().size(9.0_f32).color(col))
        .on_hover_text("Click row to move 3D cursor");
    ui.label(RichText::new(sanitize_ascii(&s.patch_name)).monospace().size(9.0_f32).color(if selected { col } else { t.text_muted }));
    for val in [
        fmt_f(convert_temp(temp_unit, s.temp_k), 1), fmt_f(s.dt_ds_k_m, 0), fmt_f(s.dt_dn_k_m, 0),
        fmt_f(s.q_w_w_m2, 0), fmt_f(s.htc_w_m2k, 1), fmt_f(s.p_pa, 0), fmt_f(s.u_mag_ms, 1), fmt_f(s.y_plus, 2),
    ] {
        ui.label(RichText::new(val).monospace().size(9.0_f32).color(col));
    }
    resp.clicked()
}

fn draw_report_export_tab(ui: &mut egui::Ui, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let has_mesh = state.backend.active_mesh_id.is_some() || state.backend.active_case_dir.is_some();
    let from_backend = active_probe_index(state)
        .map(|i| state.post.splines.probes[i].from_backend)
        .unwrap_or(state.post.probe_from_backend);

    ui.columns(2, |cols| {
        let cfg = &mut state.post.report_cfg;
        egui::Frame::new().fill(t.elevated).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)).inner_margin(egui::Margin::same(7)).show(&mut cols[0], |ui| {
            ui.set_min_width(ui.available_width());
            egui::Grid::new("post_eng_report_meta_grid").num_columns(2).spacing([8.0_f32, 4.0_f32]).show(ui, |ui| {
                ui.label(RichText::new("Report Title").size(9.5_f32).color(t.text_muted));
                ui.add(egui::TextEdit::singleline(&mut cfg.title).desired_width(ui.available_width().max(120.0_f32)).font(egui::FontId::proportional(10.0_f32)));
                ui.end_row();
                ui.label(RichText::new("Engineer").size(9.5_f32).color(t.text_muted));
                ui.add(egui::TextEdit::singleline(&mut cfg.engineer).desired_width(ui.available_width().max(120.0_f32)).font(egui::FontId::proportional(10.0_f32)));
                ui.end_row();
                ui.label(RichText::new("Technical Notes").size(9.5_f32).color(t.text_muted));
                ui.add(egui::TextEdit::multiline(&mut cfg.notes).desired_rows(3).desired_width(ui.available_width().max(120.0_f32)).font(egui::FontId::proportional(10.0_f32)));
                ui.end_row();
            });
            ui.add_space(4.0_f32);
            ui.horizontal_wrapped(|ui| {
                ui.checkbox(&mut cfg.include_viewport_image, RichText::new("Include 3D Viewport PNG").size(9.5_f32));
                ui.checkbox(&mut cfg.include_mesh_summary, RichText::new("Include Mesh Summary").size(9.5_f32));
                ui.checkbox(&mut cfg.include_svg_plots, RichText::new("Include SVG Plots").size(9.5_f32));
                ui.checkbox(&mut cfg.include_probe_table, RichText::new("Include Sample Table").size(9.5_f32));
            });
            ui.add_space(2.0_f32);
            let (src_lbl, src_col) = if from_backend { ("Source: [Backend]", t.ok_col) } else { ("Source: [Demo]", t.text_muted) };
            ui.label(RichText::new(src_lbl).monospace().size(9.5_f32).color(src_col));
        });

        egui::Frame::new().fill(t.elevated).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)).inner_margin(egui::Margin::same(7)).show(&mut cols[1], |ui| {
            ui.set_min_width(ui.available_width());
            ui.label(RichText::new("Export Actions").strong().size(10.0_f32));
            ui.add_space(2.0_f32);
            let btn_w = ui.available_width().max(160.0_f32);
            let html_btn = egui::Button::new(RichText::new("Export Engineering Report (.html)").size(10.0_f32).strong().color(t.primary_cta_fg))
                .min_size(egui::vec2(btn_w, 24.0_f32))
                .fill(t.primary_cta)
                .stroke(Stroke::new(1.0_f32, ELECTRIC_BLUE_TINT))
                .corner_radius(CornerRadius::same(2));
            if ui.add(html_btn).clicked() { state.post.pending_export = Some(PostExportKind::ReportHtml); }
            if export_btn(ui, btn_w, "Export Markdown Report (.md)").clicked() { state.post.pending_export = Some(PostExportKind::ReportMd); }
            if export_btn(ui, btn_w, "Export Active Probe (.csv)").clicked() { state.post.pending_export = Some(PostExportKind::ProbeCsv); }
            if export_btn(ui, btn_w, "Export Clean Viewport (.png)").clicked() { state.post.pending_export = Some(PostExportKind::ViewportPng); }
            ui.add_space(3.0_f32);
            ui.horizontal(|ui| {
                let half = ((btn_w - 6.0_f32) * 0.5_f32).max(80.0_f32);
                if export_btn(ui, half, "Export Solver Residuals (.csv)").clicked() {
                    state.post.pending_export = Some(PostExportKind::ResidualsCsv);
                }
                let insitu_btn = egui::Button::new(RichText::new("In-Situ Probe (Backend)").size(9.5_f32).color(t.text_primary))
                    .min_size(egui::vec2(half, 21.0_f32))
                    .fill(t.active_pill)
                    .stroke(Stroke::new(1.0_f32, VIBRANT_PINK))
                    .corner_radius(CornerRadius::same(2));
                if ui.add_enabled(has_mesh, insitu_btn).clicked() {
                    state.backend.push_action(BackendAction::RunInsituSlice { mode: "line".into() });
                }
            });
            if let Some(msg) = state.backend.last_insitu_slice_summary.as_deref() {
                ui.label(RichText::new(sanitize_ascii(msg)).monospace().size(9.0_f32).color(t.text_muted));
            }
        });
    });
}

fn active_probe_index(state: &CockpitState) -> Option<usize> {
    (!state.post.splines.probes.is_empty()).then(|| state.post.splines.active_probe_idx.min(state.post.splines.probes.len() - 1))
}

fn convert_temp(unit: TempUnit, temp_k: f64) -> f64 {
    match unit { TempUnit::Kelvin => temp_k, TempUnit::Celsius => temp_k - 273.15_f64 }
}

fn mark_viewport_dirty(state: &mut CockpitState) {
    state.previz_dirty = true;
    state.viewport_dirty = true;
}

fn fmt_f(v: f64, prec: usize) -> String {
    if v.is_finite() { format!("{v:.prec$}") } else { "n/a".into() }
}

fn sanitize_ascii(s: &str) -> String {
    s.chars().map(|c| if c.is_ascii() { c } else { '?' }).collect()
}

fn find_nearest_x(xs: &[f64], target: f64) -> Option<usize> {
    if !target.is_finite() { return None; }
    xs.iter().enumerate()
        .filter(|(_, v)| v.is_finite())
        .min_by(|(_, a), (_, b)| ((*a - target).abs()).total_cmp(&(*b - target).abs()))
        .map(|(i, _)| i)
}

fn find_point_for_sample(pts: &[[f64; 2]], idxs: &[usize], hovered: Option<usize>) -> Option<[f64; 2]> {
    let target = hovered?;
    pts.get(idxs.iter().position(|&i| i == target)?).copied()
}

fn tool_chip(ui: &mut egui::Ui, active: bool, label: &str) -> egui::Response {
    let t = current_tokens(ui.ctx());
    let stroke = Stroke::new(1.0_f32, if active { t.active_border } else { t.hairline });
    let text = RichText::new(label).size(9.5_f32).color(if active { t.text_primary } else { t.text_muted });
    ui.add(egui::Button::new(text).fill(if active { t.active_pill } else { t.canvas }).stroke(stroke).corner_radius(CornerRadius::same(2)))
}

fn mode_pill(ui: &mut egui::Ui, active: bool, label: &str) -> egui::Response {
    let t = current_tokens(ui.ctx());
    let stroke = Stroke::new(1.0_f32, if active { t.active_border } else { t.hairline });
    let text = RichText::new(label).size(9.0_f32).color(if active { t.text_primary } else { t.text_muted });
    ui.add(egui::Button::new(text).fill(if active { t.active_pill } else { Color32::TRANSPARENT }).stroke(stroke).corner_radius(CornerRadius::same(2)))
}

fn export_btn(ui: &mut egui::Ui, width: f32, label: &str) -> egui::Response {
    let t = current_tokens(ui.ctx());
    ui.add(
        egui::Button::new(RichText::new(label).size(9.5_f32).color(t.text_primary))
            .min_size(egui::vec2(width, 21.0_f32))
            .fill(t.active_pill)
            .stroke(Stroke::new(1.0_f32, t.hairline))
            .corner_radius(CornerRadius::same(2)),
    )
}

fn draw_empty_notice(ui: &mut egui::Ui, msg: &str) {
    let t = current_tokens(ui.ctx());
    ui.centered_and_justified(|ui| {
        ui.label(RichText::new(msg).size(10.0_f32).color(t.text_muted));
    });
}
