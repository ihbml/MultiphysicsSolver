//! Docked 26px viewport header strip, clickable 3D XYZ axis orientation gizmo,
//! bottom-left Scale-Jump HUD (5m -> 1um), bottom status bar with live cursor XYZ,
//! and `Ctrl+K` command palette.

use egui::{Color32, CornerRadius, Pos2, Rect, RichText, Stroke};
use glam::{DVec3, Vec3};

use crate::render::{CameraPreset, CameraState};
use crate::state::{CockpitState, OverlayMode, ScalePreset, ShadingMode};
use crate::ui::theme::{current_tokens, matte_toggle, CRIMSON_RED};

#[derive(Debug, Default)]
pub struct ViewportHeaderActions {
    pub preset: Option<CameraPreset>,
    pub fit_requested: bool,
    pub scale_jump: Option<f64>,
}

/// Renders the slim 26px docked viewport header bar (calm matte pills, themed).
pub fn draw_viewport_header(
    ui: &mut egui::Ui,
    state: &mut CockpitState,
) -> ViewportHeaderActions {
    let mut actions = ViewportHeaderActions::default();
    let t = current_tokens(ui.ctx());

    egui::Frame::new()
        .fill(t.canvas)
        .stroke(Stroke::new(1.0_f32, t.hairline))
        .inner_margin(egui::Margin::symmetric(8, 3))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                for mode in [
                    ShadingMode::MatCap,
                    ShadingMode::MatCapEdges,
                    ShadingMode::Wireframe,
                    ShadingMode::XRay,
                    ShadingMode::UnlitScientific,
                ] {
                    if matte_toggle(ui, state.shading == mode, mode.label()).clicked() {
                        state.shading = mode;
                        state.viewport_dirty = true;
                    }
                }
                ui.separator();

                if matte_toggle(ui, state.show_grid, "Grid").on_hover_text("Toggle floor grid (G)").clicked() {
                    state.show_grid = !state.show_grid;
                    state.viewport_dirty = true;
                }
                if matte_toggle(ui, state.show_open_edge_warnings, "Open Edges").clicked() {
                    state.show_open_edge_warnings = !state.show_open_edge_warnings;
                    state.viewport_dirty = true;
                }
                if matte_toggle(ui, state.show_flow_arrows, "Arrows").clicked() {
                    state.show_flow_arrows = !state.show_flow_arrows;
                    state.viewport_dirty = true;
                }
                if matte_toggle(ui, state.gizmos.show_any, "Gizmos").clicked() {
                    state.gizmos.show_any = !state.gizmos.show_any;
                    state.previz_dirty = true;
                    state.viewport_dirty = true;
                }
                ui.separator();

                for (lbl, preset) in [
                    ("Front", CameraPreset::Front),
                    ("Top", CameraPreset::Top),
                    ("Right", CameraPreset::Right),
                    ("ISO", CameraPreset::Iso),
                ] {
                    if matte_toggle(ui, false, lbl).clicked() {
                        actions.preset = Some(preset);
                    }
                }
                if matte_toggle(ui, false, "Fit").on_hover_text("Fit camera to geometry (F)").clicked() {
                    actions.fit_requested = true;
                }

                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if matte_toggle(ui, state.zen_mode, "Zen").on_hover_text("Toggle Zen mode (Shift+Space)").clicked() {
                        state.zen_mode = !state.zen_mode;
                        state.viewport_dirty = true;
                    }
                    if !state.zen_mode && matte_toggle(ui, state.show_right_panel, "Outliner").clicked() {
                        state.show_right_panel = !state.show_right_panel;
                    }
                    let ov_active = state.overlay_mode != OverlayMode::Off;
                    if matte_toggle(ui, ov_active, state.overlay_mode.label()).clicked() {
                        state.overlay_mode = state.overlay_mode.cycle();
                    }
                });
            });
        });

    actions
}

/// Compact unobtrusive top-left legend pill clarifying 3D arrow colors in Physics / X-Ray mode.
pub fn draw_arrow_legend_pill(ui: &egui::Ui, vp_rect: Rect, show: bool) {
    if !show {
        return;
    }
    let t = current_tokens(ui.ctx());
    let pos = Pos2::new(vp_rect.left() + 10.0_f32, vp_rect.top() + 10.0_f32);
    egui::Area::new(egui::Id::new("arrow_legend_pill"))
        .fixed_pos(pos)
        .order(egui::Order::Foreground)
        .show(ui.ctx(), |ui| {
            egui::Frame::new()
                .fill(Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 220))
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .corner_radius(CornerRadius::same(2))
                .inner_margin(egui::Margin::symmetric(8, 3))
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        let dot = |ui: &mut egui::Ui, c: Color32| {
                            let (r, _) = ui.allocate_exact_size(egui::vec2(8.0, 8.0), egui::Sense::hover());
                            ui.painter().circle_filled(r.center(), 3.2, c);
                        };
                        dot(ui, Color32::from_rgb(0x25, 0x63, 0xEB));
                        ui.label(RichText::new("Flow In").monospace().size(9.5).color(t.text_primary));
                        dot(ui, Color32::from_rgb(0x60, 0xA5, 0xFA));
                        ui.label(RichText::new("Flow Out").monospace().size(9.5).color(t.text_primary));
                        dot(ui, Color32::from_rgb(0xF9, 0x73, 0x16));
                        ui.label(RichText::new("Heat Flux q_w").monospace().size(9.5).color(t.text_primary));
                    });
                });
        });
}

/// Draws a Blender-style 2D-projected 3D XYZ axis gizmo in the top-right corner of the viewport.
pub fn draw_axis_gizmo(ui: &egui::Ui, vp_rect: Rect, camera: &CameraState) -> Option<CameraPreset> {
    let t = current_tokens(ui.ctx());
    let center = Pos2::new(vp_rect.right() - 42.0, vp_rect.top() + 42.0);
    let radius = 26.0_f32;
    let view = camera.view_matrix_relative(DVec3::ZERO);
    let painter = ui.painter_at(vp_rect);

    painter.circle_filled(center, radius + 6.0, Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 185));
    painter.circle_stroke(center, radius + 6.0, Stroke::new(1.0_f32, t.hairline));

    let axes = [
        (Vec3::X, "X", Color32::from_rgb(239, 68, 68), CameraPreset::Right),
        (Vec3::Y, "Y", Color32::from_rgb(34, 197, 94), CameraPreset::Top),
        (Vec3::Z, "Z", Color32::from_rgb(59, 130, 246), CameraPreset::Front),
    ];

    let mut projected: Vec<(f32, Pos2, &str, Color32, CameraPreset)> = axes
        .iter()
        .map(|&(dir, lbl, col, preset)| {
            let v = view.transform_vector3(dir);
            let p = Pos2::new(center.x + v.x * radius, center.y - v.y * radius);
            (v.z, p, lbl, col, preset)
        })
        .collect();
    projected.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut clicked_preset = None;
    for (_, tip, lbl, col, preset) in projected {
        painter.line_segment([center, tip], Stroke::new(1.8_f32, col));
        painter.circle_filled(tip, 7.5, col);
        painter.text(
            tip,
            egui::Align2::CENTER_CENTER,
            lbl,
            egui::FontId::monospace(9.0),
            Color32::WHITE,
        );
        let hit_rect = Rect::from_center_size(tip, egui::vec2(16.0, 16.0));
        let resp = ui.interact(hit_rect, ui.id().with(lbl), egui::Sense::click());
        if resp.clicked() {
            clicked_preset = Some(preset);
        }
    }
    clicked_preset
}

/// Draws the bottom-left Scale-Jump HUD highlighting the preset closest to `camera.distance`.
pub fn draw_scale_jump_hud(
    ui: &mut egui::Ui,
    vp_rect: Rect,
    camera: &CameraState,
) -> Option<f64> {
    let t = current_tokens(ui.ctx());
    let log_dist = camera.distance.max(1.0e-9).log10();
    let closest_idx = ScalePreset::ALL
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| {
            let da = (log_dist - a.distance_m().log10()).abs();
            let db = (log_dist - b.distance_m().log10()).abs();
            da.total_cmp(&db)
        })
        .map(|(i, _)| i)
        .unwrap_or(0);

    let mut jump = None;
    let pos = Pos2::new(vp_rect.left() + 10.0, vp_rect.bottom() - 32.0);
    egui::Area::new(egui::Id::new("scale_jump_hud"))
        .fixed_pos(pos)
        .order(egui::Order::Foreground)
        .show(ui.ctx(), |ui| {
            egui::Frame::new()
                .fill(Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 220))
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .corner_radius(CornerRadius::same(2))
                .inner_margin(egui::Margin::symmetric(8, 3))
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.label(
                            RichText::new(format!("Scale: {}", camera.scale_label()))
                                .monospace()
                                .size(10.5)
                                .color(t.text_primary),
                        );
                        ui.separator();
                        for (i, preset) in ScalePreset::ALL.iter().enumerate() {
                            let active = i == closest_idx;
                            let fill = if active { t.active_pill } else { Color32::TRANSPARENT };
                            let stroke = if active {
                                Stroke::new(1.0_f32, t.tab_underline)
                            } else {
                                Stroke::NONE
                            };
                            let fg = if active { t.text_primary } else { t.text_muted };
                            if ui
                                .add(
                                    egui::Button::new(RichText::new(preset.label()).monospace().size(10.0).color(fg))
                                        .fill(fill)
                                        .stroke(stroke)
                                        .corner_radius(CornerRadius::same(2)),
                                )
                                .clicked()
                            {
                                jump = Some(preset.distance_m());
                            }
                        }
                    });
                });
        });
    jump
}

/// Slim bottom telemetry status bar (with live cursor XYZ) + optional collapsible IPC stderr log drawer.
pub fn draw_status_bar(ctx: &egui::Context, state: &mut CockpitState, ipc_logs: &[String]) {
    let t = current_tokens(ctx);
    if state.show_log_drawer {
        egui::TopBottomPanel::bottom("cfd_log_drawer")
            .resizable(true)
            .default_height(140.0)
            .frame(
                egui::Frame::new()
                    .fill(t.canvas)
                    .stroke(Stroke::new(1.0_f32, t.hairline))
                    .inner_margin(egui::Margin::same(6)),
            )
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Backend IPC Log (stderr)").strong().size(11.0).color(t.text_primary));
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.small_button("Close").clicked() {
                            state.show_log_drawer = false;
                        }
                    });
                });
                ui.separator();
                egui::ScrollArea::vertical().stick_to_bottom(true).show(ui, |ui| {
                    if ipc_logs.is_empty() {
                        ui.label(
                            RichText::new("No stderr output from backend.ipc.service yet.")
                                .monospace()
                                .size(10.5)
                                .color(t.text_muted),
                        );
                    } else {
                        for line in ipc_logs {
                            ui.label(RichText::new(line).monospace().size(10.5).color(t.text_muted));
                        }
                    }
                });
            });
    }

    egui::TopBottomPanel::bottom("cfd_status_bar")
        .exact_height(24.0)
        .frame(
            egui::Frame::new()
                .fill(t.canvas)
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .inner_margin(egui::Margin::symmetric(10, 3)),
        )
        .show(ctx, |ui| {
            ui.horizontal_centered(|ui| {
                let graph_ok = state.graph.is_valid();
                let domain_cnt = state.active_blocks.len();
                ui.label(
                    RichText::new(if graph_ok {
                        format!(
                            "Mesh: {} tris | Graph valid ({domain_cnt} domains) | {}",
                            state.surface.triangle_count(),
                            state.last_status_msg
                        )
                    } else {
                        format!(
                            "Mesh: {} tris | Graph: {} issue(s) | {}",
                            state.surface.triangle_count(),
                            state.graph.error_count(),
                            state.last_status_msg
                        )
                    })
                    .monospace()
                    .size(10.5)
                    .color(if graph_ok { t.text_primary } else { CRIMSON_RED }),
                );
                if state.surface.open_edge_count > 0 {
                    ui.separator();
                    ui.label(
                        RichText::new(format!("{} open edges", state.surface.open_edge_count))
                            .monospace()
                            .size(10.5)
                            .color(CRIMSON_RED),
                    );
                }

                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    ui.toggle_value(&mut state.show_log_drawer, "IPC Log");
                    ui.separator();
                    ui.label(
                        RichText::new(format!(
                            "{} | {} tris | 0% Idle-GPU",
                            state.adapter_name,
                            state.surface.triangle_count()
                        ))
                        .monospace()
                        .size(10.5)
                        .color(t.text_muted),
                    );
                    if let Some([x, y, z]) = state.cursor_world_pos {
                        let units = state.backend.display_units;
                        let (dx, unit_lbl) = units.si_to_display("m", x);
                        let (dy, _) = units.si_to_display("m", y);
                        let (dz, _) = units.si_to_display("m", z);
                        ui.separator();
                        ui.label(
                            RichText::new(format!("Cursor: X {dx:+.1} Y {dy:+.1} Z {dz:+.1} {unit_lbl}"))
                                .monospace()
                                .size(10.0)
                                .color(t.text_primary),
                        );
                    }
                    ui.separator();
                    ui.label(
                        RichText::new("Right-click: Menu | F1: How-To")
                            .monospace()
                            .size(10.0)
                            .color(t.text_muted),
                    );
                });
            });
        });
}

/// `Ctrl+K` quick-add module command palette modal.
pub fn draw_command_palette(ctx: &egui::Context, state: &mut CockpitState) {
    if !state.command_palette_open {
        return;
    }
    let t = current_tokens(ctx);
    let mut close = false;
    let mut pick_module: Option<String> = None;

    egui::Window::new("Add Physics Block (Ctrl+K)")
        .order(egui::Order::Foreground)
        .collapsible(false)
        .resizable(false)
        .anchor(egui::Align2::CENTER_TOP, [0.0, 68.0])
        .fixed_size([360.0, 260.0])
        .frame(
            egui::Frame::new()
                .fill(t.elevated)
                .stroke(Stroke::new(1.0_f32, t.primary_cta))
                .corner_radius(CornerRadius::same(2))
                .inner_margin(egui::Margin::same(10)),
        )
        .show(ctx, |ui| {
            let edit = ui.add(
                egui::TextEdit::singleline(&mut state.command_palette_query)
                    .desired_width(ui.available_width())
                    .hint_text("Search 13 multiphysics modules (e.g. Radiation, Species, MHD)..."),
            );
            edit.request_focus();
            ui.add_space(6.0);

            let q = state.command_palette_query.to_ascii_lowercase();
            egui::ScrollArea::vertical().max_height(185.0).show(ui, |ui| {
                for sc in &state.schema_catalog {
                    if !q.is_empty()
                        && !sc.display_name.to_ascii_lowercase().contains(&q)
                        && !sc.module_id.to_ascii_lowercase().contains(&q)
                        && !sc.ui_category.to_ascii_lowercase().contains(&q)
                    {
                        continue;
                    }
                    let already = state
                        .active_blocks
                        .iter()
                        .any(|b| b.module_id == sc.module_id);
                    ui.horizontal(|ui| {
                        let label = if already {
                            format!("[active] {}", sc.display_name)
                        } else {
                            format!("+ {}  [{}]", sc.display_name, sc.ui_category)
                        };
                        if ui
                            .add_enabled(!already, egui::Button::new(label).min_size([330.0, 22.0].into()))
                            .clicked()
                        {
                            pick_module = Some(sc.module_id.clone());
                            close = true;
                        }
                    });
                }
                if state.schema_catalog.is_empty() {
                    ui.label(
                        RichText::new("Waiting for schema.get from backend.ipc.service...")
                            .size(11.0)
                            .color(t.text_muted),
                    );
                }
            });

            ui.add_space(4.0);
            if ui.button("Close (Esc)").clicked() || ctx.input(|i| i.key_pressed(egui::Key::Escape))
            {
                close = true;
            }
        });

    if let Some(id) = pick_module {
        state.add_block_by_id(&id);
    }
    if close {
        state.command_palette_open = false;
    }
}
