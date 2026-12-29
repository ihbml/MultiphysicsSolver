//! M10 viewport UX helpers: extended keyboard shortcuts, live 3D cursor world coordinates,
//! direct 3D section-plane P1 drag handle, and spline control-point viewport dragging.

use egui::{Color32, CornerRadius, FontId, Pos2, Rect, Stroke, StrokeKind};
use glam::{DVec3, Vec3, Vec4};

use crate::render::raycast::{project_point_to_surface, raycast_surface_from_screen, SurfaceHit};
use crate::render::volume_grid::VolumeGrid3D;
use crate::render::CameraState;
use crate::state::spline_probe::ProbePickMode;
use crate::state::{CockpitState, ShadingMode, WorkspaceTab};
use crate::ui::theme::{current_tokens, AMBER_GOLD, CARBON, ELECTRIC_BLUE_TINT};

const HANDLE_HIT_R: f32 = 12.0_f32;
const PLANE_OFFSET_MIN_FRAC: f32 = -0.60_f32;
const PLANE_OFFSET_MAX_FRAC: f32 = 0.60_f32;

/// Persistent lightweight interaction state for CPU cursor raycasting and 3D handle dragging.
#[derive(Debug, Default)]
pub struct ViewportUxState {
    last_cursor_screen: Option<Pos2>,
    dragging_plane_p1: bool,
    dragging_ctrl_idx: Option<usize>,
}

/// Handles global and workspace-scoped keyboard shortcuts (guarded against text input focus).
pub fn handle_extended_shortcuts(
    ctx: &egui::Context,
    state: &mut CockpitState,
    camera: &mut CameraState,
) {
    let wants_kb = ctx.wants_keyboard_input();
    ctx.input(|i| {
        if i.key_pressed(egui::Key::F1) {
            state.howto_open = !state.howto_open;
        }
        if wants_kb {
            return;
        }
        if i.modifiers.ctrl && i.key_pressed(egui::Key::K) {
            state.command_palette_open = !state.command_palette_open;
            state.command_palette_query.clear();
        }
        if i.modifiers.shift && i.key_pressed(egui::Key::Space) {
            state.zen_mode = !state.zen_mode;
            state.viewport_dirty = true;
        }
        if i.modifiers.ctrl && i.key_pressed(egui::Key::Z) {
            if i.modifiers.shift {
                state.redo();
            } else {
                state.undo();
            }
        }
        if i.modifiers.ctrl && i.key_pressed(egui::Key::Y) {
            state.redo();
        }
        if i.modifiers.ctrl && i.key_pressed(egui::Key::F) {
            state.setup_tree.tree_collapsed = false;
            state.setup_tree.focus_filter_requested = true;
        }
        if i.modifiers.alt && !i.modifiers.ctrl && !i.modifiers.shift {
            let target_tab = [
                (egui::Key::Num1, WorkspaceTab::Setup),
                (egui::Key::Num2, WorkspaceTab::Solve),
                (egui::Key::Num3, WorkspaceTab::Post),
                (egui::Key::Num4, WorkspaceTab::Compare),
                (egui::Key::Num5, WorkspaceTab::ParamOpt),
            ]
            .into_iter()
            .find_map(|(k, tab)| i.key_pressed(k).then_some(tab));
            if let Some(tab) = target_tab {
                state.set_tab(tab);
            }
        }
        if !i.modifiers.any() {
            if i.key_pressed(egui::Key::F) {
                camera.fit_aabb(state.surface.aabb_min, state.surface.aabb_max);
                state.viewport_dirty = true;
            }
            if i.key_pressed(egui::Key::H) {
                camera.apply_preset(crate::render::CameraPreset::Iso);
                camera.fit_aabb(state.surface.aabb_min, state.surface.aabb_max);
                state.viewport_dirty = true;
            }
            if i.key_pressed(egui::Key::G) {
                state.show_grid = !state.show_grid;
                state.viewport_dirty = true;
            }
            if i.key_pressed(egui::Key::X) {
                state.shading = if state.shading == ShadingMode::XRay {
                    ShadingMode::MatCapEdges
                } else {
                    ShadingMode::XRay
                };
                state.viewport_dirty = true;
            }
            if i.key_pressed(egui::Key::Tab) {
                state.compare.pie_menu_open = !state.compare.pie_menu_open;
            }
            if i.key_pressed(egui::Key::Space) && state.tab == WorkspaceTab::Post {
                state.post.viz.anim.playing = !state.post.viz.anim.playing;
                state.viewport_dirty = true;
            }
        }
    });
}

/// Updates `state.cursor_world_pos` via CPU raycasting ONLY when the mouse moved > 1.5 px
/// inside `vp_rect` while not dragging — preserving 0% Idle-GPU when stationary.
pub fn update_cursor_world_coords(
    ux: &mut ViewportUxState,
    ui: &egui::Ui,
    vp_rect: Rect,
    camera: &CameraState,
    render_origin: DVec3,
    is_dragging_camera: bool,
    state: &mut CockpitState,
) {
    if is_dragging_camera || ux.dragging_plane_p1 || ux.dragging_ctrl_idx.is_some() {
        return;
    }
    let pointer = ui.input(|i| i.pointer.hover_pos());
    let Some(pos) = pointer.filter(|p| vp_rect.contains(*p)) else {
        if ux.last_cursor_screen.is_some() {
            ux.last_cursor_screen = None;
            state.cursor_world_pos = None;
        }
        return;
    };
    if let Some(prev) = ux.last_cursor_screen {
        if prev.distance(pos) <= 1.5_f32 {
            return;
        }
    }
    ux.last_cursor_screen = Some(pos);
    let local = [pos.x - vp_rect.left(), pos.y - vp_rect.top()];
    let vp_size = [vp_rect.width().max(1.0_f32), vp_rect.height().max(1.0_f32)];
    let hit = raycast_surface_from_screen(camera, vp_size, local, &state.surface, render_origin);
    state.cursor_world_pos = hit.map(|h| h.world_pos);
}

/// Draws interactive 3D drag handles in `Post`:
/// - Amber diamond normal-tip handle for `Section Plane P1` (slides along plane normal)
/// - Amber/Electric-Blue circular handles for active spline control points
/// Returns `true` when any handle consumed a drag event (so camera orbit stays locked).
#[allow(clippy::too_many_arguments)]
pub fn draw_and_handle_post_gizmos(
    ux: &mut ViewportUxState,
    ui: &mut egui::Ui,
    vp_rect: Rect,
    camera: &CameraState,
    render_origin: DVec3,
    vol_grid: Option<&VolumeGrid3D>,
    state: &mut CockpitState,
) -> bool {
    if state.tab != WorkspaceTab::Post {
        ux.dragging_plane_p1 = false;
        ux.dragging_ctrl_idx = None;
        return false;
    }

    let tokens = current_tokens(ui.ctx());
    let aspect = vp_rect.width() / vp_rect.height().max(1.0_f32);
    let (_, vp_mat, _) = camera.view_proj_relative(aspect, render_origin);
    let painter = ui.painter_at(vp_rect);
    let diag = (DVec3::from(state.surface.aabb_max) - DVec3::from(state.surface.aabb_min))
        .length()
        .max(1.0e-3_f64) as f32;
    let mut consumed = false;

    // 1. Draggable Section Plane P1 normal-tip handle
    if state.post.section_plane.enabled && state.post.splines.pick_mode == ProbePickMode::None {
        let origin_p = Vec3::from(state.post.section_plane.origin);
        let normal_p = Vec3::from(state.post.section_plane.normal).normalize_or(Vec3::Y);
        let tip_p = origin_p + normal_p * (diag * 0.16_f32);

        if let (Some(c_scr), Some(t_scr)) = (
            project_rel(vp_mat, vp_rect, origin_p),
            project_rel(vp_mat, vp_rect, tip_p),
        ) {
            let line_col = AMBER_GOLD.gamma_multiply(0.85_f32);
            painter.line_segment([c_scr, t_scr], Stroke::new(1.5_f32, line_col));
            painter.circle_filled(c_scr, 2.5_f32, AMBER_GOLD);

            let hit_rect = Rect::from_center_size(t_scr, egui::vec2(HANDLE_HIT_R * 2.0, HANDLE_HIT_R * 2.0));
            let resp = ui
                .interact(hit_rect, ui.id().with("post_p1_drag_handle"), egui::Sense::drag())
                .on_hover_text("Drag to slide Section Plane P1 along normal");
            let active = resp.hovered() || resp.dragged();
            if active {
                ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeVertical);
            }
            let r = if active { 7.5_f32 } else { 6.0_f32 };
            let diamond = vec![
                Pos2::new(t_scr.x, t_scr.y - r),
                Pos2::new(t_scr.x + r, t_scr.y),
                Pos2::new(t_scr.x, t_scr.y + r),
                Pos2::new(t_scr.x - r, t_scr.y),
            ];
            let fill = if active { AMBER_GOLD } else { CARBON.gamma_multiply(0.92_f32) };
            painter.add(egui::Shape::convex_polygon(diamond, fill, Stroke::new(1.6_f32, AMBER_GOLD)));

            let label_pos = Pos2::new(t_scr.x + 11.0_f32, t_scr.y);
            painter.text(label_pos, egui::Align2::LEFT_CENTER, "P1", FontId::monospace(9.0_f32), AMBER_GOLD);

            if resp.drag_started() {
                ux.dragging_plane_p1 = true;
            }
            if resp.dragged() {
                consumed = true;
                let axis_scr = t_scr - c_scr;
                let axis_len = axis_scr.length().max(1.0_f32);
                let axis_dir = axis_scr / axis_len;
                let delta_px = resp.drag_delta().dot(axis_dir);
                let meters_per_px = (diag * 0.16_f32) / axis_len;
                let next_offset = (origin_p.dot(normal_p) + delta_px * meters_per_px)
                    .clamp(diag * PLANE_OFFSET_MIN_FRAC, diag * PLANE_OFFSET_MAX_FRAC);
                let lateral = origin_p - normal_p * origin_p.dot(normal_p);
                let next_origin = lateral + normal_p * next_offset;
                state.post.section_plane.origin = next_origin.to_array();
                state.post.viz.dirty_planes = true;
                state.previz_dirty = true;
                state.viewport_dirty = true;

                let (d_val, d_unit) = state.backend.display_units.si_to_display("m", f64::from(next_offset));
                let pill_txt = format!("P1 offset: {d_val:+.2} {d_unit}");
                let pill_rect = Rect::from_min_size(Pos2::new(t_scr.x + 12.0, t_scr.y - 26.0), egui::vec2(138.0, 19.0));
                painter.rect_filled(pill_rect, CornerRadius::same(2), tokens.panel.gamma_multiply(0.94));
                painter.rect_stroke(pill_rect, CornerRadius::same(2), Stroke::new(1.0_f32, AMBER_GOLD), StrokeKind::Inside);
                painter.text(pill_rect.center(), egui::Align2::CENTER_CENTER, pill_txt, FontId::monospace(9.5), tokens.text_primary);
            }
            if resp.drag_stopped() {
                ux.dragging_plane_p1 = false;
            }
        }
    } else {
        ux.dragging_plane_p1 = false;
    }

    // 2. Draggable active spline control points
    let active_idx = state.post.splines.active_probe_idx;
    if state.post.splines.pick_mode == ProbePickMode::None && active_idx < state.post.splines.probes.len() {
        let ctrl_pts: Vec<[f32; 3]> = state.post.splines.probes[active_idx]
            .control_points
            .iter()
            .map(|cp| cp.rel_pos)
            .collect();
        let snap_wall = state.post.splines.probes[active_idx].snap_to_wall;
        let mut updated_pt: Option<(usize, SurfaceHit)> = None;

        for (ci, pt) in ctrl_pts.iter().enumerate() {
            let Some(scr) = project_rel(vp_mat, vp_rect, Vec3::from(*pt)) else {
                continue;
            };
            let hit = Rect::from_center_size(scr, egui::vec2(16.0_f32, 16.0_f32));
            let resp = ui
                .interact(hit, ui.id().with(("spline_cp_drag", active_idx, ci)), egui::Sense::drag())
                .on_hover_text("Drag spline control point");
            let active = resp.hovered() || resp.dragged() || ux.dragging_ctrl_idx == Some(ci);
            if active {
                ui.ctx().set_cursor_icon(egui::CursorIcon::Grab);
                painter.circle_stroke(scr, 7.0_f32, Stroke::new(1.6_f32, ELECTRIC_BLUE_TINT));
            }
            if resp.drag_started() {
                ux.dragging_ctrl_idx = Some(ci);
            }
            if resp.dragged() {
                consumed = true;
                if let Some(pos) = resp.interact_pointer_pos() {
                    let local = [pos.x - vp_rect.left(), pos.y - vp_rect.top()];
                    let vp_size = [vp_rect.width().max(1.0_f32), vp_rect.height().max(1.0_f32)];
                    if let Some(hit_s) = raycast_surface_from_screen(camera, vp_size, local, &state.surface, render_origin) {
                        let next_hit = if snap_wall {
                            project_point_to_surface(hit_s.world_pos, &state.surface, None).unwrap_or(hit_s)
                        } else {
                            hit_s
                        };
                        updated_pt = Some((ci, next_hit));
                    }
                }
            }
            if resp.drag_stopped() {
                ux.dragging_ctrl_idx = None;
            }
        }

        if let Some((ci, next_hit)) = updated_pt {
            let patch_name = state
                .surface
                .patch_names
                .get(next_hit.patch_id as usize)
                .cloned()
                .unwrap_or_else(|| format!("Patch_{}", next_hit.patch_id));
            if let Some(probe) = state.post.splines.probes.get_mut(active_idx) {
                if let Some(cp) = probe.control_points.get_mut(ci) {
                    cp.world_pos = next_hit.world_pos;
                    cp.rel_pos = next_hit.rel_pos;
                    cp.wall_normal = next_hit.normal;
                    cp.patch_id = Some(next_hit.patch_id);
                    cp.patch_name = patch_name;
                    probe.from_backend = false;
                }
            }
            state.post.splines.recompute_active(&state.surface, vol_grid);
            state.previz_dirty = true;
            state.viewport_dirty = true;
        }
    } else {
        ux.dragging_ctrl_idx = None;
    }

    consumed
}

fn project_rel(vp_mat: glam::Mat4, vp_rect: Rect, p_rel: Vec3) -> Option<Pos2> {
    let clip = vp_mat * Vec4::new(p_rel.x, p_rel.y, p_rel.z, 1.0_f32);
    if clip.w <= 1.0e-6_f32 {
        return None;
    }
    let ndc = clip / clip.w;
    if ndc.x < -1.05_f32 || ndc.x > 1.05_f32 || ndc.y < -1.05_f32 || ndc.y > 1.05_f32 {
        return None;
    }
    Some(Pos2::new(
        vp_rect.left() + (ndc.x * 0.5_f32 + 0.5_f32) * vp_rect.width(),
        vp_rect.top() + (0.5_f32 - ndc.y * 0.5_f32) * vp_rect.height(),
    ))
}

/// Resolves `--theme <t1..t6>` CLI argument into a `CockpitThemeId` (case-insensitive).
pub fn parse_theme_arg(arg: &str) -> Option<crate::ui::theme::CockpitThemeId> {
    crate::ui::theme::CockpitThemeId::from_id_str(arg)
}

/// Syncs `state.toasts` to display lightweight visual feedback on key actions.
pub fn push_status_toast_if_changed(
    last_seen: &mut String,
    state: &mut CockpitState,
) {
    let cur = &state.last_status_msg;
    if cur == last_seen || cur.is_empty() || cur.starts_with("Ready ") {
        return;
    }
    let kind = if cur.to_ascii_lowercase().contains("fail") || cur.to_ascii_lowercase().contains("error") {
        crate::ui::toasts::ToastKind::Error
    } else if cur.to_ascii_lowercase().contains("warn") || cur.to_ascii_lowercase().contains("offline") {
        crate::ui::toasts::ToastKind::Warn
    } else if cur.to_ascii_lowercase().contains("saved")
        || cur.to_ascii_lowercase().contains("loaded")
        || cur.to_ascii_lowercase().contains("exported")
        || cur.to_ascii_lowercase().contains("connected")
        || cur.to_ascii_lowercase().contains("reset")
    {
        crate::ui::toasts::ToastKind::Success
    } else {
        crate::ui::toasts::ToastKind::Info
    };
    crate::ui::toasts::push_toast(&mut state.toasts, kind, cur.clone());
    *last_seen = cur.clone();
}

#[allow(dead_code)]
fn _unused_color_check() -> Color32 {
    ELECTRIC_BLUE_TINT
}
