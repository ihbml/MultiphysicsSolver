//! Milestone M3 Post-Processing UI:
//! - Compact nTop-style left operator stack (`Field`, `Colormap`, `Section Plane`, `Line Probe`)
//! - 50/50 bottom plot drawer (`Cp vs x/c` inverted + `u+(y+)` log10 Law of the Wall)
//! - Matte-carbon vertical viewport legend sampled bit-for-bit from `build_lut_rgba`

use egui::{Color32, CornerRadius, FontId, Pos2, Rect, RichText, Stroke, StrokeKind};
use egui_plot::{Corner, Legend, Line, LineStyle, Plot, PlotPoint, PlotPoints, Points, Text, VLine};

use crate::render::colormaps::{build_lut_rgba, pick_signal_color, ColormapId};
use crate::state::backend_session::BackendAction;
use crate::state::post_state::ScalarFieldId;
use crate::state::CockpitState;
use crate::ui::theme::{
    matte_toggle, ACTIVE_BORDER, ACTIVE_PILL, AMBER_GOLD, CARBON, ELECTRIC_BLUE_TINT, ELEVATED,
    EMERALD_OK, HAIRLINE, OBSIDIAN, TEXT_MUTED, TEXT_PRIMARY, VIBRANT_PINK,
};

const LEGEND_STEPS: usize = 64;
const LEGEND_TICKS: usize = 6;
const PREVIEW_STEPS: usize = 64;

/// Renders the compact nTop-style Post operator cards in the left panel.
pub fn draw_post_operator_stack(ui: &mut egui::Ui, state: &mut CockpitState) {
    ui.spacing_mut().slider_width = 104.0_f32;
    let (mut lut_dirty, mut field_dirty, mut view_dirty) = (false, false, false);

    draw_backend_results_card(ui, state);
    ui.add_space(5.0_f32);

    // 1. Scalar Field Card (Amber Gold semantic stripe)
    draw_striped_card(ui, AMBER_GOLD, |ui| {
        let field = state.post.active_field;
        ui.horizontal(|ui| {
            ui.label(RichText::new(format!("Field: {} [{}]", field.label(), field.unit())).strong().size(11.5_f32));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.label(RichText::new("Unlit").monospace().size(9.5_f32).color(TEXT_MUTED));
            });
        });

        let mut next_field = field;
        egui::ComboBox::from_id_salt("post_scalar_field")
            .selected_text(format!("{} [{}]", next_field.label(), next_field.unit()))
            .width(ui.available_width())
            .show_ui(ui, |ui| {
                for f in ScalarFieldId::ALL {
                    ui.selectable_value(&mut next_field, f, format!("{} [{}]", f.label(), f.unit()));
                }
            });
        if next_field != state.post.active_field {
            state.post.active_field = next_field;
            state.post.colormap = next_field.default_colormap();
            state.post.flat_per_cell = next_field.is_cell_flat();
            if next_field.is_signed() {
                state.post.zero_lock = true;
            }
            state.post.rebuild_field_buffers(&state.surface);
            lut_dirty = true;
            field_dirty = true;
        }

        let speed = ((state.post.max_val - state.post.min_val).abs().max(1.0_f32) * 0.005_f32).max(1.0e-3_f32);
        ui.horizontal(|ui| {
            ui.label(RichText::new("Min").size(10.0_f32).color(TEXT_MUTED));
            if ui.add(egui::DragValue::new(&mut state.post.min_val).speed(speed).max_decimals(3)).changed() {
                state.post.auto_range = false;
                if state.post.zero_lock {
                    let lim = state.post.min_val.abs().max(1.0e-6_f32);
                    state.post.min_val = -lim;
                    state.post.max_val = lim;
                } else if state.post.min_val >= state.post.max_val {
                    state.post.max_val = state.post.min_val + 1.0e-4_f32;
                }
                field_dirty = true;
            }
            ui.label(RichText::new("Max").size(10.0_f32).color(TEXT_MUTED));
            if ui.add(egui::DragValue::new(&mut state.post.max_val).speed(speed).max_decimals(3)).changed() {
                state.post.auto_range = false;
                if state.post.zero_lock {
                    let lim = state.post.max_val.abs().max(1.0e-6_f32);
                    state.post.min_val = -lim;
                    state.post.max_val = lim;
                } else if state.post.max_val <= state.post.min_val {
                    state.post.min_val = state.post.max_val - 1.0e-4_f32;
                }
                field_dirty = true;
            }
        });

        ui.horizontal(|ui| {
            if matte_toggle(ui, state.post.auto_range, "Auto Range").clicked() {
                state.post.auto_range = !state.post.auto_range;
                state.post.rebuild_field_buffers(&state.surface);
                field_dirty = true;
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
                field_dirty = true;
            }
        });

        let has_vectors = !state.post.cell_vectors.is_empty();
        if ui
            .add_enabled(
                has_vectors,
                egui::Checkbox::new(&mut state.post.show_velocity_vectors, "Velocity Vectors (U)"),
            )
            .changed()
        {
            view_dirty = true;
        }
    });
    ui.add_space(5.0_f32);

    // 2. Colormap & LUT Card (Amber Gold semantic stripe)
    draw_striped_card(ui, AMBER_GOLD, |ui| {
        ui.label(RichText::new(format!("Colormap: {} · Unlit", state.post.colormap.label())).strong().size(11.5_f32));
        let mut next_cmap = state.post.colormap;
        egui::ComboBox::from_id_salt("post_colormap")
            .selected_text(next_cmap.label())
            .width(ui.available_width())
            .show_ui(ui, |ui| {
                for c in ColormapId::ALL {
                    ui.selectable_value(&mut next_cmap, c, c.label());
                }
            });
        if next_cmap != state.post.colormap {
            state.post.colormap = next_cmap;
            lut_dirty = true;
        }

        let desired = egui::vec2(ui.available_width().max(80.0_f32), 14.0_f32);
        let (bar_rect, _) = ui.allocate_exact_size(desired, egui::Sense::hover());
        let lut = build_lut_rgba(state.post.colormap, state.post.discrete_bands);
        paint_lut_strip(ui.painter(), bar_rect, &lut, PREVIEW_STEPS, false);
        ui.painter().rect_stroke(bar_rect, CornerRadius::ZERO, Stroke::new(1.0_f32, HAIRLINE), StrokeKind::Inside);

        ui.horizontal(|ui| {
            let lbl = if state.post.discrete_bands <= 1 { "Bands: Cont.".to_string() } else { format!("Bands: {}", state.post.discrete_bands) };
            ui.allocate_ui_with_layout(
                egui::vec2(78.0_f32, 18.0_f32),
                egui::Layout::left_to_right(egui::Align::Center),
                |ui| {
                    ui.label(RichText::new(lbl).monospace().size(10.0_f32).color(TEXT_MUTED));
                },
            );
            ui.spacing_mut().slider_width = (ui.available_width() - 4.0_f32).max(56.0_f32);
            if ui.add(egui::Slider::new(&mut state.post.discrete_bands, 1..=24).show_value(false)).changed() {
                lut_dirty = true;
            }
        });

        ui.horizontal_wrapped(|ui| {
            if ui.checkbox(&mut state.post.show_iso_lines, "Iso-Contour Lines").changed() {
                view_dirty = true;
            }
            if ui.checkbox(&mut state.post.flat_per_cell, "Flat per Cell").changed() {
                state.post.rebuild_field_buffers(&state.surface);
                field_dirty = true;
            }
            if ui.checkbox(&mut state.post.oor_hatching, "OOR Hatching").changed() {
                view_dirty = true;
            }
            if ui.checkbox(&mut state.post.inject_demo_nan, "Inject Demo NaN").changed() {
                state.post.rebuild_field_buffers(&state.surface);
                field_dirty = true;
            }
        });

        if !state.post.colormap.is_lstar_monotone() {
            ui.label(RichText::new("! Non-monotone L* (not grayscale-uniform)").size(9.5_f32).color(AMBER_GOLD));
        }
    });
    ui.add_space(5.0_f32);

    // 3. Section Plane Card (Vibrant Pink semantic stripe)
    let hy_half = ((state.surface.aabb_max[1] - state.surface.aabb_min[1]).abs() * 0.5_f64).max(1.0e-3_f64) as f32;
    let has_mesh = state.backend.active_mesh_id.is_some() || state.backend.active_case_dir.is_some();
    draw_striped_card(ui, VIBRANT_PINK, |ui| {
        let sp = &mut state.post.section_plane;
        ui.horizontal(|ui| {
            ui.label(RichText::new(format!("Section Plane: Y = {:+.3} m", sp.origin[1])).strong().size(11.5_f32));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if matte_toggle(ui, sp.enabled, if sp.enabled { "On" } else { "Off" }).clicked() {
                    sp.enabled = !sp.enabled;
                    view_dirty = true;
                }
            });
        });
        ui.horizontal(|ui| {
            ui.allocate_ui_with_layout(
                egui::vec2(78.0_f32, 18.0_f32),
                egui::Layout::left_to_right(egui::Align::Center),
                |ui| {
                    ui.label(RichText::new("Origin Y").size(10.0_f32).color(TEXT_MUTED));
                },
            );
            ui.spacing_mut().slider_width = (ui.available_width() - 64.0_f32).max(56.0_f32);
            if ui.add(egui::Slider::new(&mut sp.origin[1], -hy_half..=hy_half).suffix(" m")).changed() {
                view_dirty = true;
            }
        });
        ui.horizontal(|ui| {
            ui.label(RichText::new("Normal").size(10.0_f32).color(TEXT_MUTED));
            for (lbl, axis) in [("X", [1.0_f32, 0.0_f32, 0.0_f32]), ("Y", [0.0_f32, 1.0_f32, 0.0_f32]), ("Z", [0.0_f32, 0.0_f32, 1.0_f32])] {
                let active = (sp.normal[0] - axis[0]).abs() < 0.01_f32
                    && (sp.normal[1] - axis[1]).abs() < 0.01_f32
                    && (sp.normal[2] - axis[2]).abs() < 0.01_f32;
                if matte_toggle(ui, active, lbl).clicked() {
                    sp.normal = axis;
                    view_dirty = true;
                }
            }
        });
        ui.horizontal(|ui| {
            if ui.checkbox(&mut sp.cap_hatched, "Cap Hatched").changed() {
                view_dirty = true;
            }
            if ui.checkbox(&mut sp.amber_rim, "Amber Rim").changed() {
                view_dirty = true;
            }
        });
        if ui
            .add_enabled(
                has_mesh,
                egui::Button::new(RichText::new("In-Situ Slice (Backend)").size(9.5_f32).color(TEXT_PRIMARY))
                    .min_size(egui::vec2(ui.available_width(), 19.0_f32))
                    .fill(ACTIVE_PILL)
                    .stroke(Stroke::new(1.0_f32, VIBRANT_PINK)),
            )
            .clicked()
        {
            state.backend.push_action(BackendAction::RunInsituSlice { mode: "plane".into() });
        }
        if let Some(msg) = state.backend.last_insitu_slice_summary.as_deref().filter(|m| m.starts_with("Plane")) {
            ui.label(RichText::new(msg).monospace().size(9.0_f32).color(TEXT_MUTED));
        }
    });
    ui.add_space(5.0_f32);

    // 4. Line Probe Rake Card (Vibrant Pink semantic stripe)
    draw_striped_card(ui, VIBRANT_PINK, |ui| {
        let lp = &mut state.post.line_probe;
        ui.horizontal(|ui| {
            ui.label(RichText::new("Line Probe Rake: pA <-> pB").strong().size(11.5_f32));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if matte_toggle(ui, lp.enabled, if lp.enabled { "Active" } else { "Off" }).clicked() {
                    lp.enabled = !lp.enabled;
                    view_dirty = true;
                }
            });
        });
        ui.label(RichText::new(format!("pA: [{:+.3}, {:+.3}, {:+.3}] m", lp.point_a[0], lp.point_a[1], lp.point_a[2])).monospace().size(9.5_f32).color(TEXT_MUTED));
        ui.label(RichText::new(format!("pB: [{:+.3}, {:+.3}, {:+.3}] m ({} pts)", lp.point_b[0], lp.point_b[1], lp.point_b[2], lp.n_samples)).monospace().size(9.5_f32).color(TEXT_MUTED));
        if let Some(i) = lp.hovered_sample.filter(|&i| i < lp.xc.len()) {
            ui.label(RichText::new(format!("x/c {:.3} · Cp {:+.2} · Tw {:.1} K", lp.xc[i], lp.cp[i], lp.tw[i])).monospace().size(10.0_f32).color(VIBRANT_PINK));
        } else {
            ui.label(RichText::new("Hover Cp plot to inspect rake sample").size(9.5_f32).color(TEXT_MUTED));
        }
        if ui
            .add_enabled(
                has_mesh,
                egui::Button::new(RichText::new("In-Situ Probe (Backend)").size(9.5_f32).color(TEXT_PRIMARY))
                    .min_size(egui::vec2(ui.available_width(), 19.0_f32))
                    .fill(ACTIVE_PILL)
                    .stroke(Stroke::new(1.0_f32, VIBRANT_PINK)),
            )
            .clicked()
        {
            state.backend.push_action(BackendAction::RunInsituSlice { mode: "line".into() });
        }
        if let Some(msg) = state.backend.last_insitu_slice_summary.as_deref().filter(|m| !m.starts_with("Plane")) {
            ui.label(RichText::new(msg).monospace().size(9.0_f32).color(TEXT_MUTED));
        }
    });
    ui.add_space(5.0_f32);
    crate::ui::compare_hud::draw_si_calculator_card(ui, state);

    if lut_dirty { state.sci_lut_dirty = true; }
    if field_dirty { state.sci_field_dirty = true; }
    if lut_dirty || field_dirty || view_dirty {
        state.previz_dirty = true;
        state.viewport_dirty = true;
    }
}

/// Bottom 50/50 post-processing plot drawer (`Cp vs x/c` and `u+(y+)` Law of the Wall).
pub fn draw_post_plot_drawer(ctx: &egui::Context, state: &mut CockpitState) {
    if state.zen_mode {
        return;
    }

    egui::TopBottomPanel::bottom("cfd_post_plot_drawer")
        .resizable(true)
        .default_height(215.0_f32)
        .height_range(150.0_f32..=360.0_f32)
        .frame(egui::Frame::new().fill(OBSIDIAN).stroke(Stroke::new(1.0_f32, HAIRLINE)).inner_margin(egui::Margin::same(8)))
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label(RichText::new("Post-Processing Plot Drawer — Active Rake Metrics").strong().size(11.5_f32));
                ui.label(RichText::new("·").size(10.0_f32).color(TEXT_MUTED));
                ui.label(RichText::new("Line Probe 01").monospace().size(9.5_f32).color(VIBRANT_PINK));
                let (src_lbl, src_col) = if state.post.probe_from_backend {
                    ("[Backend]", EMERALD_OK)
                } else {
                    ("[Demo]", TEXT_MUTED)
                };
                ui.label(RichText::new(src_lbl).monospace().size(9.5_f32).color(src_col));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let lp = &state.post.line_probe;
                    let (txt, col) = if let Some(i) = lp.hovered_sample.filter(|&i| i < lp.xc.len()) {
                        (format!("x/c = {:.3} · Cp = {:+.2} · Tw = {:.1} K · y+ = {:.1}", lp.xc[i], lp.cp[i], lp.tw[i], lp.yplus[i]), VIBRANT_PINK)
                    } else {
                        (format!("{} samples", lp.xc.len()), TEXT_MUTED)
                    };
                    ui.label(RichText::new(txt).monospace().size(9.5_f32).color(col));
                });
            });
            ui.add_space(3.0_f32);

            let plot_h = (ui.available_height() - 22.0_f32).max(115.0_f32);
            let hovered_idx = state.post.line_probe.hovered_sample;
            let mut next_hover = hovered_idx;

            ui.columns(2, |cols| {
                // Left 50%: Cp vs x/c (inverted Y via negated values + negated axis formatter)
                cols[0].label(RichText::new("Cp vs x/c — Chordwise Pressure Distribution").size(10.5_f32).color(TEXT_PRIMARY));
                let cp_pts: Vec<[f64; 2]> = state.post.line_probe.xc.iter().zip(state.post.line_probe.cp.iter()).map(|(&x, &cp)| [x, -cp]).collect();
                let cp_line_pts = cp_pts.clone();

                let cp_resp = Plot::new("post_cp_vs_xc")
                    .height(plot_h)
                    .x_axis_label("Normalized Chord x/c")
                    .y_axis_label("Cp (inverted)")
                    .include_x(0.0_f64)
                    .include_x(1.0_f64)
                    .y_axis_formatter(|gm, _| format!("{:.1}", -gm.value))
                    .label_formatter(|name, pt| format!("{name}\nx/c = {:.3}\nCp = {:.2}", pt.x, -pt.y))
                    .show(&mut cols[0], |plot_ui| {
                        plot_ui.line(Line::new(PlotPoints::new(cp_line_pts)).color(ELECTRIC_BLUE_TINT).width(1.8_f32).name("Cp(x/c)"));
                        plot_ui.points(Points::new(PlotPoints::new(cp_pts)).color(ELECTRIC_BLUE_TINT).radius(2.2_f32).name("Samples"));
                        if let Some(i) = hovered_idx.filter(|&i| i < state.post.line_probe.xc.len()) {
                            let (hx, hy) = (state.post.line_probe.xc[i], -state.post.line_probe.cp[i]);
                            plot_ui.vline(VLine::new(hx).color(TEXT_MUTED).width(1.0_f32).style(LineStyle::dashed_dense()));
                            plot_ui.points(Points::new(vec![[hx, hy]]).color(AMBER_GOLD).radius(4.0_f32).name("Hovered"));
                        }
                        if plot_ui.response().hovered() {
                            return plot_ui.pointer_coordinate().and_then(|pt| find_nearest_xc(&state.post.line_probe.xc, pt.x));
                        }
                        None
                    });
                if let Some(idx) = cp_resp.inner {
                    next_hover = Some(idx);
                }

                // Right 50%: Law of the Wall u+(y+) on log10(y+) x-axis
                cols[1].label(RichText::new("Law of the Wall u+(y+) — Boundary Layer Profile").size(10.5_f32).color(TEXT_PRIMARY));
                let wall_pts: Vec<[f64; 2]> = state.post.line_probe.yplus.iter().zip(state.post.line_probe.uplus.iter()).map(|(&yp, &up)| [yp.max(1.0e-6_f64).log10(), up]).collect();
                let wall_line_pts = wall_pts.clone();
                let visc_ref: Vec<[f64; 2]> = (0..=24).map(|k| {
                    let yp = 10.0_f64.powf((k as f64) / 24.0_f64 * 11.0_f64.log10());
                    [yp.log10(), yp]
                }).collect();
                let log_ref: Vec<[f64; 2]> = (0..=32).map(|k| {
                    let yp = 10.0_f64.powf(1.0_f64 + (k as f64) / 32.0_f64 * 2.0_f64);
                    [yp.log10(), (1.0_f64 / 0.41_f64) * yp.ln() + 5.2_f64]
                }).collect();

                Plot::new("post_law_of_wall")
                    .height(plot_h)
                    .x_axis_label("y+")
                    .y_axis_label("u+")
                    .x_axis_formatter(|gm, _| format!("10^{:.0}", gm.value))
                    .label_formatter(|name, pt| format!("{name}\ny+ = {:.1}\nu+ = {:.2}", 10.0_f64.powf(pt.x), pt.y))
                    .legend(Legend::default().position(Corner::LeftTop).background_alpha(0.75_f32).text_style(egui::TextStyle::Small))
                    .show(&mut cols[1], |plot_ui| {
                        plot_ui.line(Line::new(PlotPoints::new(visc_ref)).color(TEXT_MUTED).width(1.1_f32).style(LineStyle::dashed_dense()).name("u+ = y+"));
                        plot_ui.line(Line::new(PlotPoints::new(log_ref)).color(TEXT_MUTED).width(1.1_f32).style(LineStyle::dashed_loose()).name("Log-law (k=0.41)"));
                        plot_ui.line(Line::new(PlotPoints::new(wall_line_pts)).color(VIBRANT_PINK.gamma_multiply(0.7_f32)).width(1.4_f32));
                        plot_ui.points(Points::new(PlotPoints::new(wall_pts)).color(VIBRANT_PINK).radius(2.6_f32).name("Rake Samples"));
                        plot_ui.text(
                            Text::new(PlotPoint::new(0.62_f64, 3.2_f64), RichText::new("viscous sublayer").size(9.5_f32).color(TEXT_MUTED))
                                .color(TEXT_MUTED)
                                .anchor(egui::Align2::LEFT_CENTER)
                                .allow_hover(false),
                        );
                        plot_ui.text(
                            Text::new(PlotPoint::new(2.05_f64, 13.8_f64), RichText::new("log-law (k=0.41)").size(9.5_f32).color(TEXT_MUTED))
                                .color(TEXT_MUTED)
                                .anchor(egui::Align2::LEFT_TOP)
                                .allow_hover(false),
                        );
                        if let Some(i) = hovered_idx.filter(|&i| i < state.post.line_probe.yplus.len()) {
                            let (hx, hy) = (state.post.line_probe.yplus[i].max(1.0e-6_f64).log10(), state.post.line_probe.uplus[i]);
                            plot_ui.points(Points::new(vec![[hx, hy]]).color(AMBER_GOLD).radius(4.2_f32));
                        }
                    });
            });
            state.post.line_probe.hovered_sample = next_hover;
        });
}

/// Matte-carbon vertical colorbar on the right edge of `vp_rect` (safely below ViewCube).
pub fn draw_post_legend_overlay(ui: &egui::Ui, vp_rect: Rect, state: &CockpitState) {
    let painter = ui.painter_at(vp_rect);
    let card_w = 132.0_f32;
    let bar_h = (vp_rect.height() * 0.42_f32).clamp(130.0_f32, 220.0_f32);
    let card_h = bar_h + 70.0_f32;
    let top_min = vp_rect.top() + 114.0_f32;
    let bottom_max = (vp_rect.bottom() - 44.0_f32 - card_h).max(top_min);
    let card_rect = Rect::from_min_size(
        Pos2::new(vp_rect.right() - card_w - 12.0_f32, (vp_rect.center().y - card_h * 0.5_f32).clamp(top_min, bottom_max)),
        egui::vec2(card_w, card_h),
    );

    painter.rect_filled(card_rect, CornerRadius::same(2), Color32::from_rgba_unmultiplied(CARBON.r(), CARBON.g(), CARBON.b(), 238));
    painter.rect_stroke(card_rect, CornerRadius::same(2), Stroke::new(1.0_f32, HAIRLINE), StrokeKind::Inside);

    let field = state.post.active_field;
    painter.text(Pos2::new(card_rect.left() + 8.0_f32, card_rect.top() + 7.0_f32), egui::Align2::LEFT_TOP, format!("{} [{}]", field.label(), field.unit()), FontId::proportional(10.5_f32), TEXT_PRIMARY);
    painter.text(Pos2::new(card_rect.left() + 8.0_f32, card_rect.top() + 21.0_f32), egui::Align2::LEFT_TOP, format!("{} (Unlit)", state.post.colormap.label()), FontId::proportional(9.0_f32), TEXT_MUTED);

    let bar_rect = Rect::from_min_size(Pos2::new(card_rect.left() + 10.0_f32, card_rect.top() + 38.0_f32), egui::vec2(16.0_f32, bar_h));
    let lut = build_lut_rgba(state.post.colormap, state.post.discrete_bands);
    paint_lut_strip(&painter, bar_rect, &lut, LEGEND_STEPS, true);
    painter.rect_stroke(bar_rect, CornerRadius::ZERO, Stroke::new(1.0_f32, HAIRLINE), StrokeKind::Outside);

    let (lo, hi) = (state.post.min_val, state.post.max_val);
    for i in 0..LEGEND_TICKS {
        let frac = (i as f32) / ((LEGEND_TICKS - 1) as f32);
        let y = bar_rect.top() + bar_h * frac;
        painter.line_segment([Pos2::new(bar_rect.right(), y), Pos2::new(bar_rect.right() + 4.0_f32, y)], Stroke::new(1.0_f32, ACTIVE_BORDER));
        painter.text(Pos2::new(bar_rect.right() + 7.0_f32, y), egui::Align2::LEFT_CENTER, format_tick(hi + (lo - hi) * frac), FontId::monospace(9.5_f32), TEXT_PRIMARY);
    }

    let foot_y = bar_rect.bottom() + 14.0_f32;
    let (sig_rgb, _) = pick_signal_color(state.post.colormap);
    let swatch = Rect::from_min_size(Pos2::new(card_rect.left() + 10.0_f32, foot_y - 5.0_f32), egui::vec2(10.0_f32, 10.0_f32));
    painter.rect_filled(swatch, CornerRadius::same(1), Color32::from_rgb(sig_rgb[0], sig_rgb[1], sig_rgb[2]));
    painter.text(Pos2::new(swatch.right() + 5.0_f32, foot_y), egui::Align2::LEFT_CENTER, "NaN", FontId::monospace(9.0_f32), TEXT_MUTED);
    if state.post.zero_lock {
        let pill = Rect::from_min_size(Pos2::new(card_rect.right() - 59.0_f32, foot_y - 7.0_f32), egui::vec2(51.0_f32, 14.0_f32));
        painter.rect_filled(pill, CornerRadius::same(2), ACTIVE_PILL);
        painter.rect_stroke(pill, CornerRadius::same(2), Stroke::new(1.0_f32, ELECTRIC_BLUE_TINT), StrokeKind::Inside);
        painter.text(pill.center(), egui::Align2::CENTER_CENTER, "Zero-Lock", FontId::monospace(8.0_f32), ELECTRIC_BLUE_TINT);
    }
}

fn paint_lut_strip(painter: &egui::Painter, rect: Rect, lut: &[u8; 256 * 4], steps: usize, vertical: bool) {
    let step_px = if vertical { rect.height() } else { rect.width() } / (steps as f32);
    for s in 0..steps {
        let u = ((s as f32) + 0.5_f32) / (steps as f32);
        let t = if vertical { 1.0_f32 - u } else { u };
        let base = ((t * 255.0_f32).round() as usize).min(255) * 4;
        let col = Color32::from_rgb(lut[base], lut[base + 1], lut[base + 2]);
        let seg = if vertical {
            let y0 = rect.top() + (s as f32) * step_px;
            let y1 = if s + 1 == steps { rect.bottom() } else { y0 + step_px + 0.5_f32 };
            Rect::from_min_max(Pos2::new(rect.left(), y0), Pos2::new(rect.right(), y1))
        } else {
            let x0 = rect.left() + (s as f32) * step_px;
            let x1 = if s + 1 == steps { rect.right() } else { x0 + step_px + 0.5_f32 };
            Rect::from_min_max(Pos2::new(x0, rect.top()), Pos2::new(x1, rect.bottom()))
        };
        painter.rect_filled(seg, CornerRadius::ZERO, col);
    }
}

fn find_nearest_xc(xc: &[f64], target: f64) -> Option<usize> {
    xc.iter().enumerate().min_by(|(_, a), (_, b)| ((*a - target).abs()).total_cmp(&(*b - target).abs())).map(|(i, _)| i)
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
    draw_striped_card(ui, ELECTRIC_BLUE_TINT, |ui| {
        ui.horizontal(|ui| {
            ui.label(RichText::new("Backend Results").strong().size(11.5_f32));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.add(egui::Button::new(RichText::new("Open Case...").size(9.5_f32).color(TEXT_PRIMARY)).fill(ACTIVE_PILL).stroke(Stroke::new(1.0_f32, HAIRLINE)).corner_radius(CornerRadius::same(2))).clicked() {
                    if let Some(dir) = rfd::FileDialog::new().pick_folder() {
                        state.backend.push_action(BackendAction::OpenCaseDir(dir));
                    }
                }
            });
        });
        let case_lbl = state
            .backend
            .active_case_dir
            .as_deref()
            .and_then(|p| p.file_name())
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| "(no case open)".into());
        ui.label(RichText::new(case_lbl).monospace().size(9.0_f32).color(TEXT_MUTED));

        let cur_time = state.backend.selected_time_dir.clone();
        let mut next_time = cur_time.clone();
        ui.horizontal(|ui| {
            ui.label(RichText::new("Time").size(10.0_f32).color(TEXT_MUTED));
            egui::ComboBox::from_id_salt("post_backend_time")
                .selected_text(if next_time.is_empty() { "(none)" } else { &next_time })
                .width((ui.available_width() - 4.0_f32).max(80.0_f32))
                .show_ui(ui, |ui| {
                    for t in &state.backend.result_times {
                        ui.selectable_value(&mut next_time, t.name.clone(), &t.name);
                    }
                });
        });
        if next_time != cur_time && !next_time.is_empty() {
            state.backend.push_action(BackendAction::ListResultsFields(next_time));
        }

        let cur_field = state.backend.selected_result_field.clone();
        ui.horizontal(|ui| {
            ui.label(RichText::new("Field").size(10.0_f32).color(TEXT_MUTED));
            let sel_txt = state
                .backend
                .result_fields
                .iter()
                .find(|f| f.name == cur_field)
                .map(format_field_meta)
                .unwrap_or_else(|| "(none)".into());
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
        if ui
            .add_enabled(
                can_load,
                egui::Button::new(RichText::new("Load Field").size(10.0_f32).color(TEXT_PRIMARY))
                    .min_size(egui::vec2(ui.available_width(), 20.0_f32))
                    .fill(ACTIVE_PILL)
                    .stroke(Stroke::new(1.0_f32, ELECTRIC_BLUE_TINT)),
            )
            .clicked()
        {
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

fn draw_striped_card(ui: &mut egui::Ui, stripe: Color32, add_contents: impl FnOnce(&mut egui::Ui)) {
    let frame = egui::Frame::new()
        .fill(ELEVATED)
        .stroke(Stroke::new(1.0_f32, HAIRLINE))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(egui::Margin { left: 10, right: 7, top: 6, bottom: 6 });
    let resp = frame.show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        add_contents(ui);
    });
    let r = resp.response.rect;
    ui.painter().rect_filled(Rect::from_min_max(r.min, Pos2::new(r.min.x + 4.0_f32, r.max.y)), CornerRadius::same(1), stripe);
}
