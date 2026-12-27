//! Post-processing 3D visualization operator cards, editable presets,
//! shared card/LUT helpers, and bottom viewport animation bar.
//! All UI labels use strictly pure ASCII characters for bitmap-font safety.

use egui::{Color32, CornerRadius, Pos2, Rect, RichText, Stroke};

use crate::state::backend_session::BackendAction;
use crate::state::post_state::ScalarFieldId;
use crate::state::post_viz_state::{
    AnimationMode, ExtraSlicePlane, StreamlineSeedMode, VolumeTransferPreset,
};
use crate::state::viz_presets::{field_key, FieldRepresentationPreset, PresentationLookPreset};
use crate::state::{CockpitState, ShadingMode};
use crate::ui::theme::{
    current_tokens, matte_toggle, ACID_LIME, AMBER_GOLD, ELECTRIC_BLUE, ELECTRIC_BLUE_TINT,
    ELECTRIC_VIOLET, EMERALD_OK, VIBRANT_PINK,
};

const COLOR_BY_CHOICES: [Option<ScalarFieldId>; 5] = [
    None,
    Some(ScalarFieldId::Temperature),
    Some(ScalarFieldId::Pressure),
    Some(ScalarFieldId::VelocityMag),
    Some(ScalarFieldId::QCriterion),
];

#[derive(Clone, Copy, PartialEq)]
struct PlaneSyncSnapshot {
    enabled: bool,
    origin: [f32; 3],
    normal: [f32; 3],
}

/// Renders a matte elevated card with a 4px colored semantic left stripe.
pub fn draw_striped_card(ui: &mut egui::Ui, stripe: Color32, add_contents: impl FnOnce(&mut egui::Ui)) {
    let t = current_tokens(ui.ctx());
    let frame = egui::Frame::new()
        .fill(t.elevated)
        .stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(egui::Margin { left: 10, right: 7, top: 6, bottom: 6 });
    let resp = frame.show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        add_contents(ui);
    });
    let r = resp.response.rect;
    ui.painter().rect_filled(Rect::from_min_max(r.min, Pos2::new(r.min.x + 4.0_f32, r.max.y)), CornerRadius::same(1), stripe);
}

/// Paints a 256-entry RGBA8 lookup table strip horizontally or vertically.
pub fn paint_lut_strip(painter: &egui::Painter, rect: Rect, lut: &[u8; 256 * 4], steps: usize, vertical: bool) {
    let steps = steps.max(1);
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

/// Renders all 5 compact nTop-style collapsible 3D post-visualization operator cards.
pub fn draw_post_viz_cards(
    ui: &mut egui::Ui,
    state: &mut CockpitState,
    lut_dirty: &mut bool,
    field_dirty: &mut bool,
    view_dirty: &mut bool,
) {
    draw_look_and_presets_card(ui, state, lut_dirty, field_dirty, view_dirty);
    ui.add_space(5.0_f32);
    draw_multi_plane_card(ui, state, view_dirty);
    ui.add_space(5.0_f32);
    draw_iso_surfaces_card(ui, state, view_dirty);
    ui.add_space(5.0_f32);
    draw_volume_card(ui, state, view_dirty);
    ui.add_space(5.0_f32);
    draw_streamlines_card(ui, state, view_dirty);
}

fn small_action_btn(ui: &mut egui::Ui, label: &str, w: f32, stroke: Color32, fg: Color32) -> bool {
    let t = current_tokens(ui.ctx());
    ui.add(
        egui::Button::new(RichText::new(label).size(9.0_f32).color(fg))
            .min_size(egui::vec2(w, 20.0_f32))
            .fill(t.active_pill)
            .stroke(Stroke::new(1.0_f32, stroke))
            .corner_radius(CornerRadius::same(2)),
    )
    .clicked()
}

fn slider_row(ui: &mut egui::Ui, label: &str, val: &mut f32, range: std::ops::RangeInclusive<f32>, sw: f32) -> bool {
    let t = current_tokens(ui.ctx());
    let mut changed = false;
    ui.horizontal(|ui| {
        ui.label(RichText::new(label).size(9.5_f32).color(t.text_muted));
        ui.spacing_mut().slider_width = sw;
        changed = ui.add(egui::Slider::new(val, range)).changed();
    });
    changed
}

fn draw_look_and_presets_card(
    ui: &mut egui::Ui,
    state: &mut CockpitState,
    lut_dirty: &mut bool,
    field_dirty: &mut bool,
    view_dirty: &mut bool,
) {
    let t = current_tokens(ui.ctx());
    draw_striped_card(ui, AMBER_GOLD, |ui| {
        egui::CollapsingHeader::new(RichText::new("Look Presets").strong().size(11.5_f32).color(t.text_primary))
            .id_salt("post_viz_look_card")
            .default_open(true)
            .show(ui, |ui| {
                let bw = ((ui.available_width() - 6.0_f32) * 0.5_f32).max(80.0_f32);
                for pair in PresentationLookPreset::ALL.chunks(2) {
                    ui.horizontal(|ui| {
                        ui.spacing_mut().item_spacing.x = 6.0_f32;
                        for &look in pair {
                            let active = state.post.viz.active_look == look;
                            let fill = if active { t.active_pill } else { Color32::TRANSPARENT };
                            let stroke = if active { Stroke::new(1.0_f32, t.active_border) } else { Stroke::new(1.0_f32, t.hairline) };
                            let fg = if active { t.text_primary } else { t.text_muted };
                            if ui
                                .add(
                                    egui::Button::new(RichText::new(look.label()).size(10.5_f32).color(fg))
                                        .min_size(egui::vec2(bw, 22.0_f32))
                                        .fill(fill)
                                        .stroke(stroke)
                                        .corner_radius(CornerRadius::same(2)),
                                )
                                .clicked()
                            {
                                state.post.apply_look_preset(look, &state.surface);
                                state.shading = ShadingMode::UnlitScientific;
                                *lut_dirty = true;
                                *field_dirty = true;
                                *view_dirty = true;
                            }
                        }
                    });
                }
                ui.add_space(2.0_f32);
                egui::CollapsingHeader::new(RichText::new("Field Palette Defaults").size(10.5_f32).color(t.text_primary))
                    .id_salt("post_field_palette_defaults")
                    .default_open(false)
                    .show(ui, |ui| {
                        let active = state.post.active_field;
                        let is_custom = state.post.viz.presets.has_override(active);
                        ui.horizontal(|ui| {
                            ui.label(RichText::new(field_key(active)).monospace().size(9.5_f32).color(t.text_muted));
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                let (badge, col) = if is_custom { ("[Custom]", AMBER_GOLD) } else { ("[Default]", t.text_muted) };
                                ui.label(RichText::new(badge).monospace().size(9.0_f32).color(col));
                            });
                        });
                        ui.horizontal(|ui| {
                            if matte_toggle(ui, state.post.viz.reverse_lut, "Reverse LUT").clicked() {
                                state.post.viz.reverse_lut = !state.post.viz.reverse_lut;
                                *lut_dirty = true;
                                *view_dirty = true;
                            }
                            if matte_toggle(ui, state.post.viz.log_scale, "Log Scale").clicked() {
                                state.post.viz.log_scale = !state.post.viz.log_scale;
                                *lut_dirty = true;
                                *view_dirty = true;
                            }
                        });
                        ui.horizontal(|ui| {
                            let bw = ((ui.available_width() - 8.0_f32) / 3.0_f32).max(52.0_f32);
                            if small_action_btn(ui, "Save Default", bw, AMBER_GOLD, t.text_primary) {
                                let preset = FieldRepresentationPreset {
                                    colormap: state.post.colormap,
                                    discrete_bands: state.post.discrete_bands,
                                    show_iso_lines: state.post.show_iso_lines,
                                    zero_lock: state.post.zero_lock,
                                    reverse_lut: state.post.viz.reverse_lut,
                                    log_scale: state.post.viz.log_scale,
                                    auto_range: state.post.auto_range,
                                    custom_min: if state.post.auto_range { None } else { Some(state.post.min_val) },
                                    custom_max: if state.post.auto_range { None } else { Some(state.post.max_val) },
                                };
                                state.post.viz.presets.save_override(active, preset);
                            }
                            if small_action_btn(ui, "Reset Field", bw, t.hairline, t.text_primary) {
                                state.post.viz.presets.reset_field(active);
                                state.post.apply_field_preset(&state.surface, active);
                                *lut_dirty = true;
                                *field_dirty = true;
                                *view_dirty = true;
                            }
                            if small_action_btn(ui, "Reset All", bw, t.hairline, t.text_muted) {
                                state.post.viz.presets.reset_all();
                                state.post.apply_field_preset(&state.surface, active);
                                *lut_dirty = true;
                                *field_dirty = true;
                                *view_dirty = true;
                            }
                        });
                    });
            });
    });
}

fn draw_multi_plane_card(ui: &mut egui::Ui, state: &mut CockpitState, view_dirty: &mut bool) {
    let sync_id = ui.id().with("post_p1_sync_snapshot");
    let snap = |en, origin, normal| PlaneSyncSnapshot { enabled: en, origin, normal };
    let cur_sp = snap(state.post.section_plane.enabled, state.post.section_plane.origin, state.post.section_plane.normal);
    let cur_p1 = snap(state.post.viz.planes[0].enabled, state.post.viz.planes[0].origin, state.post.viz.planes[0].normal);
    if let Some((prev_sp, prev_p1)) = ui.data(|d| d.get_temp::<(PlaneSyncSnapshot, PlaneSyncSnapshot)>(sync_id)) {
        if cur_sp != prev_sp && cur_p1 == prev_p1 {
            pull_section_plane_to_p1(cur_sp, &mut state.post.viz.planes[0]);
        } else if cur_p1 != prev_p1 {
            state.post.section_plane.enabled = cur_p1.enabled;
            state.post.section_plane.origin = cur_p1.origin;
            state.post.section_plane.normal = cur_p1.normal;
        }
    } else if cur_sp != cur_p1 {
        pull_section_plane_to_p1(cur_sp, &mut state.post.viz.planes[0]);
    }

    let half_ext = [
        ((state.surface.aabb_max[0] - state.surface.aabb_min[0]).abs() * 0.5_f64).max(1.0e-3_f64) as f32,
        ((state.surface.aabb_max[1] - state.surface.aabb_min[1]).abs() * 0.5_f64).max(1.0e-3_f64) as f32,
        ((state.surface.aabb_max[2] - state.surface.aabb_min[2]).abs() * 0.5_f64).max(1.0e-3_f64) as f32,
    ];
    let has_mesh = state.backend.active_mesh_id.is_some() || state.backend.active_case_dir.is_some();
    let active_count = state.post.viz.planes.iter().filter(|p| p.enabled).count();
    let title = if active_count > 0 { format!("Section Planes ({active_count}/3)") } else { "Section Planes".into() };

    let t = current_tokens(ui.ctx());
    draw_striped_card(ui, VIBRANT_PINK, |ui| {
        egui::CollapsingHeader::new(RichText::new(title).strong().size(11.5_f32).color(t.text_primary))
            .id_salt("post_viz_planes_card")
            .default_open(true)
            .show(ui, |ui| {
                let mut idx = state.post.viz.active_plane_idx.min(2);
                ui.horizontal(|ui| {
                    for (i, tab_lbl) in ["P1", "P2", "P3"].iter().enumerate() {
                        let lbl = if state.post.viz.planes[i].enabled { format!("{tab_lbl}*") } else { (*tab_lbl).into() };
                        if matte_toggle(ui, idx == i, &lbl).clicked() {
                            idx = i;
                            state.post.viz.active_plane_idx = i;
                        }
                        if i < 2 {
                            ui.label(RichText::new("|").size(9.5_f32).color(t.hairline));
                        }
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        let p_on = state.post.viz.planes[idx].enabled;
                        if matte_toggle(ui, p_on, if p_on { "On" } else { "Off" }).clicked() {
                            state.post.viz.planes[idx].enabled = !p_on;
                            state.post.viz.dirty_planes = true;
                            *view_dirty = true;
                        }
                    });
                });

                let mut plane_changed = false;
                {
                    let p = &mut state.post.viz.planes[idx];
                    let nu = unit_normal(p.normal);
                    let half_n = (nu[0].abs() * half_ext[0] + nu[1].abs() * half_ext[1] + nu[2].abs() * half_ext[2]).max(1.0e-3_f32);
                    let mut offset = p.origin[0] * nu[0] + p.origin[1] * nu[1] + p.origin[2] * nu[2];
                    let prev_offset = offset;
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("Origin").size(10.0_f32).color(t.text_muted));
                        ui.spacing_mut().slider_width = (ui.available_width() - 78.0_f32).max(48.0_f32);
                        if ui.add(egui::Slider::new(&mut offset, -half_n..=half_n).max_decimals(3).suffix(" m")).changed() {
                            let d = offset - prev_offset;
                            p.origin = [p.origin[0] + nu[0] * d, p.origin[1] + nu[1] * d, p.origin[2] + nu[2] * d];
                            plane_changed = true;
                        }
                    });
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("Normal").size(10.0_f32).color(t.text_muted));
                        for (lbl, axis, yaw, pitch) in [
                            ("X", [1.0_f32, 0.0_f32, 0.0_f32], 90.0_f32, 0.0_f32),
                            ("Y", [0.0_f32, 1.0_f32, 0.0_f32], 0.0_f32, 90.0_f32),
                            ("Z", [0.0_f32, 0.0_f32, 1.0_f32], 0.0_f32, 0.0_f32),
                        ] {
                            let is_axis = (p.normal[0] - axis[0]).abs() < 0.01_f32
                                && (p.normal[1] - axis[1]).abs() < 0.01_f32
                                && (p.normal[2] - axis[2]).abs() < 0.01_f32;
                            if matte_toggle(ui, is_axis, lbl).clicked() {
                                p.yaw_deg = yaw;
                                p.pitch_deg = pitch;
                                p.update_normal_from_angles();
                                plane_changed = true;
                            }
                        }
                    });
                    let sw = (ui.available_width() - 112.0_f32).max(48.0_f32);
                    let mut angle_dirty = false;
                    ui.horizontal(|ui| {
                        ui.allocate_ui_with_layout(egui::vec2(34.0, 18.0), egui::Layout::left_to_right(egui::Align::Center), |ui| {
                            ui.label(RichText::new("Yaw").size(10.0_f32).color(t.text_muted));
                        });
                        ui.spacing_mut().slider_width = sw;
                        angle_dirty |= ui.add(egui::Slider::new(&mut p.yaw_deg, -90.0_f32..=90.0_f32).max_decimals(0).suffix(" deg")).changed();
                    });
                    ui.horizontal(|ui| {
                        ui.allocate_ui_with_layout(egui::vec2(34.0, 18.0), egui::Layout::left_to_right(egui::Align::Center), |ui| {
                            ui.label(RichText::new("Pitch").size(10.0_f32).color(t.text_muted));
                        });
                        ui.spacing_mut().slider_width = sw;
                        angle_dirty |= ui.add(egui::Slider::new(&mut p.pitch_deg, -90.0_f32..=90.0_f32).max_decimals(0).suffix(" deg")).changed();
                    });
                    if angle_dirty {
                        p.update_normal_from_angles();
                        plane_changed = true;
                    }
                    ui.horizontal_wrapped(|ui| {
                        if idx == 0 {
                            plane_changed |= ui.checkbox(&mut p.clip_surface, "Clip Solid").changed();
                            plane_changed |= ui.checkbox(&mut state.post.section_plane.cap_hatched, "Cap Hatched").changed();
                            plane_changed |= ui.checkbox(&mut state.post.section_plane.amber_rim, "Amber Rim").changed();
                        } else {
                            plane_changed |= slider_row(ui, "Opacity", &mut p.opacity, 0.2_f32..=1.0_f32, 88.0_f32);
                        }
                        if ui.checkbox(&mut p.show_contours, "Contours").changed() {
                            if idx == 0 {
                                state.post.show_iso_lines = p.show_contours;
                            }
                            plane_changed = true;
                        }
                    });
                }

                if plane_changed {
                    state.post.viz.dirty_planes = true;
                    *view_dirty = true;
                }
                if idx == 0 {
                    state.post.section_plane.enabled = state.post.viz.planes[0].enabled;
                    state.post.section_plane.origin = state.post.viz.planes[0].origin;
                    state.post.section_plane.normal = state.post.viz.planes[0].normal;
                }
                let t = current_tokens(ui.ctx());
                if ui
                    .add_enabled(
                        has_mesh,
                        egui::Button::new(RichText::new("In-Situ Slice (Backend)").size(9.5_f32).color(if has_mesh { t.text_primary } else { t.text_muted }))
                            .min_size(egui::vec2(ui.available_width(), 19.0_f32))
                            .fill(t.active_pill)
                            .stroke(Stroke::new(1.0_f32, if has_mesh { VIBRANT_PINK } else { t.hairline })),
                    )
                    .clicked()
                {
                    state.backend.push_action(BackendAction::RunInsituSlice { mode: "plane".into() });
                }
                if let Some(msg) = state.backend.last_insitu_slice_summary.as_deref().filter(|m| m.starts_with("Plane")) {
                    ui.label(RichText::new(msg).monospace().size(9.0_f32).color(t.text_muted));
                }
            });
    });

    let next_sp = snap(state.post.section_plane.enabled, state.post.section_plane.origin, state.post.section_plane.normal);
    let next_p1 = snap(state.post.viz.planes[0].enabled, state.post.viz.planes[0].origin, state.post.viz.planes[0].normal);
    ui.data_mut(|d| d.insert_temp(sync_id, (next_sp, next_p1)));
}

fn draw_iso_surfaces_card(ui: &mut egui::Ui, state: &mut CockpitState, view_dirty: &mut bool) {
    let active_iso = state.post.viz.iso.layers.iter().filter(|l| l.enabled).count();
    let title = if active_iso > 0 { format!("Iso-Surfaces ({active_iso}/3)") } else { "Iso-Surfaces".into() };
    let t = current_tokens(ui.ctx());
    draw_striped_card(ui, ELECTRIC_VIOLET, |ui| {
        egui::CollapsingHeader::new(RichText::new(title).strong().size(11.5_f32).color(t.text_primary))
            .id_salt("post_viz_iso_card")
            .default_open(false)
            .show(ui, |ui| {
                let mut changed = false;
                for i in 0..3 {
                    let cur_field = state.post.viz.iso.layers[i].field;
                    let (lo, hi) = iso_range_for(cur_field, state);
                    let mut picked_field: Option<ScalarFieldId> = None;
                    let layer = &mut state.post.viz.iso.layers[i];
                    egui::Frame::new()
                        .fill(t.panel)
                        .stroke(Stroke::new(1.0_f32, t.hairline))
                        .corner_radius(CornerRadius::same(2))
                        .inner_margin(egui::Margin::same(5))
                        .show(ui, |ui| {
                            ui.horizontal(|ui| {
                                if matte_toggle(ui, layer.enabled, &format!("Iso {}", i + 1)).clicked() {
                                    layer.enabled = !layer.enabled;
                                    changed = true;
                                }
                                let mut next_field = layer.field;
                                egui::ComboBox::from_id_salt(("post_iso_field", i))
                                    .selected_text(next_field.label())
                                    .width((ui.available_width() - 4.0_f32).max(90.0_f32))
                                    .show_ui(ui, |ui| {
                                        for f in ScalarFieldId::ALL {
                                            ui.selectable_value(&mut next_field, f, f.label());
                                        }
                                    });
                                if next_field != layer.field {
                                    layer.field = next_field;
                                    picked_field = Some(next_field);
                                    changed = true;
                                }
                            });
                            let sw = (ui.available_width() - 56.0_f32).max(56.0_f32);
                            changed |= slider_row(ui, "Val", &mut layer.iso_value, lo..=hi, sw);
                            ui.horizontal(|ui| {
                                ui.label(RichText::new("Color").size(9.5_f32).color(t.text_muted));
                                let cur_lbl = layer.color_by.map_or("Solid", ScalarFieldId::label);
                                egui::ComboBox::from_id_salt(("post_iso_color_by", i))
                                    .selected_text(cur_lbl)
                                    .width(96.0_f32)
                                    .show_ui(ui, |ui| {
                                        for choice in COLOR_BY_CHOICES {
                                            let lbl = choice.map_or("Solid", ScalarFieldId::label);
                                            changed |= ui.selectable_value(&mut layer.color_by, choice, lbl).changed();
                                        }
                                    });
                                let lit_lbl = if layer.lit_shading { "Lit" } else { "Unlit" };
                                if matte_toggle(ui, layer.lit_shading, lit_lbl).on_hover_text("Lit Glass vs Unlit LUT").clicked() {
                                    layer.lit_shading = !layer.lit_shading;
                                    changed = true;
                                }
                            });
                            changed |= slider_row(ui, "Alpha", &mut layer.opacity, 0.05_f32..=1.0_f32, sw);
                        });
                    if let Some(nf) = picked_field {
                        let (nlo, nhi) = iso_range_for(nf, state);
                        let layer = &mut state.post.viz.iso.layers[i];
                        if !(nlo..=nhi).contains(&layer.iso_value) {
                            layer.iso_value = 0.5_f32 * (nlo + nhi);
                        }
                    }
                    if i < 2 {
                        ui.add_space(3.0_f32);
                    }
                }
                if changed {
                    state.post.viz.dirty_iso = true;
                    *view_dirty = true;
                }
            });
    });
}

fn draw_volume_card(ui: &mut egui::Ui, state: &mut CockpitState, view_dirty: &mut bool) {
    let t = current_tokens(ui.ctx());
    draw_striped_card(ui, ELECTRIC_BLUE, |ui| {
        ui.horizontal(|ui| {
            ui.label(RichText::new("Volumetric Rendering").strong().size(11.5_f32).color(t.text_primary));
            let (badge, col) = if state.post.viz.volume_from_backend { ("[Backend]", EMERALD_OK) } else { ("[Demo]", t.text_muted) };
            ui.label(RichText::new(badge).monospace().size(9.0_f32).color(col));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let on = state.post.viz.volume.enabled;
                if matte_toggle(ui, on, if on { "On" } else { "Off" }).clicked() {
                    state.post.viz.volume.enabled = !on;
                    state.post.viz.dirty_volume = true;
                    *view_dirty = true;
                }
            });
        });
        egui::CollapsingHeader::new(RichText::new("Transfer Function & Raymarch").size(10.0_f32).color(t.text_muted))
            .id_salt("post_viz_volume_card")
            .default_open(false)
            .show(ui, |ui| {
                let vol = &mut state.post.viz.volume;
                let mut changed = false;
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Field").size(10.0_f32).color(t.text_muted));
                    let mut next_field = vol.field;
                    egui::ComboBox::from_id_salt("post_volume_field")
                        .selected_text(next_field.label())
                        .width((ui.available_width() - 4.0_f32).max(90.0_f32))
                        .show_ui(ui, |ui| {
                            for f in ScalarFieldId::ALL {
                                ui.selectable_value(&mut next_field, f, f.label());
                            }
                        });
                    if next_field != vol.field {
                        vol.field = next_field;
                        changed = true;
                    }
                });
                ui.horizontal_wrapped(|ui| {
                    for p in VolumeTransferPreset::ALL {
                        if matte_toggle(ui, vol.preset == p, p.label()).clicked() {
                            vol.apply_preset(p);
                            changed = true;
                        }
                    }
                });
                let sw = (ui.available_width() - 62.0_f32).max(52.0_f32);
                changed |= slider_row(ui, "Density", &mut vol.density_scale, 0.1_f32..=8.0_f32, sw);
                if slider_row(ui, "Low", &mut vol.threshold_low, 0.0_f32..=1.0_f32, sw) {
                    vol.threshold_high = vol.threshold_high.max(vol.threshold_low);
                    changed = true;
                }
                if slider_row(ui, "High", &mut vol.threshold_high, 0.0_f32..=1.0_f32, sw) {
                    vol.threshold_low = vol.threshold_low.min(vol.threshold_high);
                    changed = true;
                }
                changed |= slider_row(ui, "Gamma", &mut vol.gamma, 0.2_f32..=3.0_f32, sw);
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Steps").size(9.5_f32).color(t.text_muted));
                    ui.spacing_mut().slider_width = sw;
                    changed |= ui.add(egui::Slider::new(&mut vol.step_count, 16..=64)).changed();
                });
                changed |= ui.checkbox(&mut vol.show_bounds_wire, "Bounds Wire").changed();
                if changed {
                    state.post.viz.dirty_volume = true;
                    *view_dirty = true;
                }
            });
    });
}

fn draw_streamlines_card(ui: &mut egui::Ui, state: &mut CockpitState, view_dirty: &mut bool) {
    let t = current_tokens(ui.ctx());
    let has_vectors = !state.post.cell_vectors.is_empty();
    draw_striped_card(ui, ACID_LIME, |ui| {
        ui.horizontal(|ui| {
            ui.label(RichText::new("Streamlines & Vectors").strong().size(11.5_f32).color(t.text_primary));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let on = state.post.viz.streamlines.enabled;
                if matte_toggle(ui, on, if on { "On" } else { "Off" }).clicked() {
                    state.post.viz.streamlines.enabled = !on;
                    state.post.viz.dirty_streamlines = true;
                    *view_dirty = true;
                }
            });
        });
        egui::CollapsingHeader::new(RichText::new("3D Streamlines & Seed Controls").size(10.0_f32).color(t.text_muted))
            .id_salt("post_viz_streamlines_card")
            .default_open(false)
            .show(ui, |ui| {
                let sl = &mut state.post.viz.streamlines;
                let mut geom_changed = ui.checkbox(&mut sl.enabled, "3D Streamlines").changed();
                let mut local_view = false;
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Seed").size(9.5_f32).color(t.text_muted));
                    let mut next_seed = sl.seed_mode;
                    egui::ComboBox::from_id_salt("post_streamline_seed")
                        .selected_text(next_seed.label())
                        .width((ui.available_width() - 4.0_f32).max(90.0_f32))
                        .show_ui(ui, |ui| {
                            for m in StreamlineSeedMode::ALL {
                                ui.selectable_value(&mut next_seed, m, m.label());
                            }
                        });
                    if next_seed != sl.seed_mode {
                        sl.seed_mode = next_seed;
                        geom_changed = true;
                    }
                });
                let sw = (ui.available_width() - 62.0_f32).max(52.0_f32);
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Lines").size(9.5_f32).color(t.text_muted));
                    ui.spacing_mut().slider_width = sw;
                    geom_changed |= ui.add(egui::Slider::new(&mut sl.n_lines, 12..=96)).changed();
                });
                geom_changed |= slider_row(ui, "Width", &mut sl.ribbon_width_factor, 0.4_f32..=2.5_f32, sw);
                geom_changed |= ui.checkbox(&mut sl.color_by_speed, "Color by |U|").changed();
                local_view |= ui.checkbox(&mut sl.animate_pulses, "Flow Pulses").changed();
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Pulse Spd").size(9.5_f32).color(t.text_muted));
                    ui.spacing_mut().slider_width = sw;
                    local_view |= ui.add(egui::Slider::new(&mut sl.pulse_speed, 0.2_f32..=3.0_f32).suffix("x")).changed();
                });
                local_view |= ui
                    .add_enabled(has_vectors, egui::Checkbox::new(&mut state.post.show_velocity_vectors, "Velocity Vectors (U)"))
                    .changed();
                if geom_changed {
                    state.post.viz.dirty_streamlines = true;
                    *view_dirty = true;
                } else if local_view {
                    *view_dirty = true;
                }
            });
    });
}

/// Floating matte-carbon transport pill anchored bottom-center of `vp_rect`.
pub fn draw_post_animation_bar(ui: &egui::Ui, vp_rect: Rect, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let top_y = if vp_rect.width() < 980.0_f32 { vp_rect.bottom() - 66.0_f32 } else { vp_rect.bottom() - 34.0_f32 };
    let n_times = state.backend.result_times.len();
    egui::Area::new(egui::Id::new("post_anim_bar"))
        .order(egui::Order::Foreground)
        .pivot(egui::Align2::CENTER_TOP)
        .fixed_pos(Pos2::new(vp_rect.center().x, top_y))
        .show(ui.ctx(), |ui| {
            egui::Frame::new()
                .fill(Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 236))
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .corner_radius(CornerRadius::same(2))
                .inner_margin(egui::Margin::symmetric(8, 3))
                .show(ui, |ui| {
                    ui.spacing_mut().item_spacing.x = 5.0_f32;
                    ui.horizontal(|ui| {
                        let anim = &mut state.post.viz.anim;
                        let mut changed = false;
                        let mut next_mode = anim.mode;
                        egui::ComboBox::from_id_salt("post_anim_mode")
                            .selected_text(next_mode.label())
                            .width(92.0_f32)
                            .show_ui(ui, |ui| {
                                for m in AnimationMode::ALL {
                                    ui.selectable_value(&mut next_mode, m, m.label());
                                }
                            })
                            .response
                            .on_hover_text("Animation playback mode");
                        if next_mode != anim.mode {
                            anim.mode = next_mode;
                            changed = true;
                        }
                        if ui
                            .add(
                                egui::Button::new(RichText::new("|<<").size(9.0_f32).color(t.text_primary))
                                    .min_size(egui::vec2(26.0_f32, 20.0_f32))
                                    .fill(t.active_pill)
                                    .stroke(Stroke::new(1.0_f32, t.hairline))
                                    .corner_radius(CornerRadius::same(2)),
                            )
                            .on_hover_text("Reset (|<<)")
                            .clicked()
                        {
                            anim.phase = 0.0_f32;
                            anim.time_s = 0.0_f32;
                            anim.active_time_idx = 0;
                            changed = true;
                        }
                        let (play_lbl, fill, stroke, fg) = if anim.playing {
                            ("Pause", t.primary_cta, ELECTRIC_BLUE_TINT, t.primary_cta_fg)
                        } else {
                            ("Play", t.active_pill, t.active_border, t.text_primary)
                        };
                        if ui
                            .add(egui::Button::new(RichText::new(play_lbl).size(10.0_f32).color(fg)).fill(fill).stroke(Stroke::new(1.0_f32, stroke)).corner_radius(CornerRadius::same(2)))
                            .on_hover_text("Play / Pause (Space)")
                            .clicked()
                        {
                            anim.playing = !anim.playing;
                            changed = true;
                        }
                        if ui
                            .add(
                                egui::Button::new(RichText::new(">>|").size(9.0_f32).color(t.text_primary))
                                    .min_size(egui::vec2(26.0_f32, 20.0_f32))
                                    .fill(t.active_pill)
                                    .stroke(Stroke::new(1.0_f32, t.hairline))
                                    .corner_radius(CornerRadius::same(2)),
                            )
                            .on_hover_text("Step forward (>>|)")
                            .clicked()
                        {
                            let next = anim.phase + 0.1_f32;
                            anim.phase = if anim.looping && next > 1.0_f32 { next - 1.0_f32 } else { next.clamp(0.0_f32, 1.0_f32) };
                            if anim.mode == AnimationMode::TransientTimes && n_times > 0 {
                                anim.active_time_idx = if anim.looping { (anim.active_time_idx + 1) % n_times } else { (anim.active_time_idx + 1).min(n_times - 1) };
                            }
                            changed = true;
                        }
                        if matte_toggle(ui, anim.looping, "Loop").on_hover_text("Toggle loop playback").clicked() {
                            anim.looping = !anim.looping;
                        }
                        ui.add(egui::DragValue::new(&mut anim.speed).range(0.2_f32..=3.0_f32).speed(0.05_f32).max_decimals(1).suffix("x"))
                            .on_hover_text("Playback speed");
                        ui.spacing_mut().slider_width = 86.0_f32;
                        if ui.add(egui::Slider::new(&mut anim.phase, 0.0_f32..=1.0_f32).show_value(false))
                            .on_hover_text("Scrub animation timeline")
                            .changed()
                        {
                            if anim.mode == AnimationMode::TransientTimes && n_times > 1 {
                                anim.active_time_idx = ((anim.phase * ((n_times - 1) as f32)).round() as usize).min(n_times - 1);
                            }
                            changed = true;
                        }
                        let readout = if anim.mode == AnimationMode::TransientTimes {
                            state.backend.result_times.get(anim.active_time_idx)
                                .map(|e| format!("t={}", e.name))
                                .unwrap_or_else(|| format!("t={:.2}s", anim.time_s))
                        } else {
                            format!("{:3.0}%", anim.phase * 100.0_f32)
                        };
                        ui.label(RichText::new(readout).monospace().size(9.5_f32).color(t.text_muted));
                        let anim_mode = anim.mode;
                        let anim_phase = anim.phase;
                        if changed {
                            match anim_mode {
                                AnimationMode::PlaneSweep => {
                                    let axis = crate::state::post_state::detect_dominant_axis(state.surface.aabb_min, state.surface.aabb_max);
                                    let span = (state.surface.aabb_max[axis] - state.surface.aabb_min[axis]).abs().max(1.0e-3_f64) as f32;
                                    let s = (anim_phase * 2.0_f32 - 1.0_f32) * 0.38_f32 * span;
                                    let nu = unit_normal(state.post.section_plane.normal);
                                    let origin = [nu[0] * s, nu[1] * s, nu[2] * s];
                                    state.post.section_plane.origin = origin;
                                    state.post.viz.planes[0].origin = origin;
                                    state.post.viz.dirty_planes = true;
                                }
                                AnimationMode::IsoSweep => {
                                    let (lo, hi) = iso_range_for(state.post.viz.iso.layers[0].field, state);
                                    state.post.viz.iso.layers[0].iso_value = lo + (hi - lo) * anim_phase;
                                    state.post.viz.dirty_iso = true;
                                }
                                _ => {}
                            }
                            state.viewport_dirty = true;
                        }
                    });
                });
        });
}

fn iso_range_for(field: ScalarFieldId, state: &CockpitState) -> (f32, f32) {
    if state.post.has_real_field && field == state.post.active_field && state.post.max_val > state.post.min_val {
        return (state.post.min_val, state.post.max_val);
    }
    match field {
        ScalarFieldId::Temperature => (1070.0_f32, 1415.0_f32),
        ScalarFieldId::Pressure => (-45_000.0_f32, 35_000.0_f32),
        ScalarFieldId::VelocityMag => (0.0_f32, 340.0_f32),
        ScalarFieldId::Cp => (-1.5_f32, 1.1_f32),
        ScalarFieldId::YPlus => (0.1_f32, 5.0_f32),
        ScalarFieldId::QCriterion => (1_000.0_f32, 450_000.0_f32),
        ScalarFieldId::Skewness => (0.05_f32, 3.5_f32),
        ScalarFieldId::NonOrthogonality => (5.0_f32, 70.0_f32),
    }
}

fn unit_normal(n: [f32; 3]) -> [f32; 3] {
    let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt().max(1.0e-6_f32);
    [n[0] / len, n[1] / len, n[2] / len]
}

fn pull_section_plane_to_p1(sp: PlaneSyncSnapshot, p1: &mut ExtraSlicePlane) {
    p1.enabled = sp.enabled;
    p1.origin = sp.origin;
    let nu = unit_normal(sp.normal);
    if (p1.normal[0] - nu[0]).abs() > 1.0e-4_f32
        || (p1.normal[1] - nu[1]).abs() > 1.0e-4_f32
        || (p1.normal[2] - nu[2]).abs() > 1.0e-4_f32
    {
        p1.normal = nu;
        p1.pitch_deg = nu[1].clamp(-1.0_f32, 1.0_f32).asin().to_degrees();
        p1.yaw_deg = nu[0].atan2(nu[2]).to_degrees().clamp(-90.0_f32, 90.0_f32);
    }
}
