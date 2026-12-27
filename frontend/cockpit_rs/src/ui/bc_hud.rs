//! Contextual 3-stage 3D BC/IC HUD Overlays strictly matching `DESIGN_REFERENCE.md` §7.5:
//! - Stage 0 (`Off`): Zero HUD clutter
//! - Stage 1 (`Pins`): Compact semantic anchor pins (`IN`, `OUT`, `CHT`, `WALL`) at patch centroids
//! - Stage 2 (`ExpandedBcs` or hovered/selected pin): Bent leader line + matte-carbon card with
//!   deterministic 2D screen-space anti-overlap solver and click-to-select patch linkage.

use egui::{Color32, CornerRadius, Pos2, Rect, Stroke};
use glam::{DVec3, Vec4};

use crate::render::camera::camera_relative_f32;
use crate::render::CameraState;
use crate::state::spatial_rules::{BcKind, BoundaryRule};
use crate::state::{CockpitState, OverlayMode};
use crate::ui::theme::{current_tokens, ThemeTokens, ELECTRIC_BLUE, ROSE_RED};

fn project_to_vp(vp_mat: glam::Mat4, vp_rect: Rect, p_rel: [f32; 3]) -> Option<Pos2> {
    let clip = vp_mat * Vec4::new(p_rel[0], p_rel[1], p_rel[2], 1.0);
    if clip.w <= 1e-6 {
        return None;
    }
    let ndc = clip / clip.w;
    if ndc.x < -1.05 || ndc.x > 1.05 || ndc.y < -1.05 || ndc.y > 1.05 {
        return None;
    }
    let sx = vp_rect.left() + (ndc.x * 0.5 + 0.5) * vp_rect.width();
    let sy = vp_rect.top() + (0.5 - ndc.y * 0.5) * vp_rect.height();
    Some(Pos2::new(sx, sy))
}

fn bc_accent(kind: BcKind, conflict: bool, t: &ThemeTokens) -> Color32 {
    if conflict {
        return t.err_col;
    }
    match kind {
        BcKind::Inlet => {
            if t.is_light {
                t.info_col
            } else {
                ELECTRIC_BLUE
            }
        }
        BcKind::Outlet => t.info_col,
        BcKind::ChtWall => t.warn_col,
        BcKind::RadiationWall => {
            if t.is_light {
                t.err_col
            } else {
                ROSE_RED
            }
        }
        _ => t.text_muted,
    }
}

fn format_rule_values(rule: &BoundaryRule) -> String {
    let mut parts = Vec::new();
    if let Some(v) = rule.velocity_ms {
        parts.push(format!("v = {v:.1} m/s"));
    }
    if let Some(t) = rule.temperature_k {
        parts.push(format!("T = {t:.0} K"));
    }
    if let Some(p) = rule.pressure_pa {
        parts.push(format!("p = {:.1} kPa", p * 1e-3));
    }
    if let Some(q) = rule.heat_flux_w_m2 {
        parts.push(format!("q = {:.1} kW/m²", q * 1e-3));
    }
    if parts.is_empty() {
        "adiabatic / default".into()
    } else {
        parts.join(" · ")
    }
}

/// Deterministic 2D screen-space anti-overlap solver keeping callout cards separated and inside `bounds`.
pub fn resolve_card_overlaps(rects: &mut [Rect], bounds: Rect) {
    let pad = 6.0_f32;
    let safe_min = Pos2::new(bounds.left() + 10.0, bounds.top() + 10.0);
    let safe_max = Pos2::new(bounds.right() - 10.0, bounds.bottom() - 40.0);

    for _ in 0..8 {
        let mut moved = false;
        for i in 0..rects.len() {
            for j in (i + 1)..rects.len() {
                let a = rects[i].expand(pad * 0.5);
                let b = rects[j].expand(pad * 0.5);
                if a.intersects(b) {
                    let dy = if rects[i].center().y <= rects[j].center().y {
                        -(b.top() - a.bottom()).abs() * 0.5 - pad * 0.5
                    } else {
                        (a.top() - b.bottom()).abs() * 0.5 + pad * 0.5
                    };
                    let push = if dy.abs() < 4.0 { 16.0 } else { dy.abs() };
                    let sign = if rects[i].center().y <= rects[j].center().y {
                        -1.0_f32
                    } else {
                        1.0_f32
                    };
                    rects[i] = rects[i].translate(egui::vec2(0.0, sign * push * 0.5));
                    rects[j] = rects[j].translate(egui::vec2(0.0, -sign * push * 0.5));
                    moved = true;
                }
            }
        }
        for r in rects.iter_mut() {
            let mut dx = 0.0_f32;
            let mut dy = 0.0_f32;
            if r.left() < safe_min.x {
                dx = safe_min.x - r.left();
            } else if r.right() > safe_max.x {
                dx = safe_max.x - r.right();
            }
            if r.top() < safe_min.y {
                dy = safe_min.y - r.top();
            } else if r.bottom() > safe_max.y {
                dy = safe_max.y - r.bottom();
            }
            if dx != 0.0 || dy != 0.0 {
                *r = r.translate(egui::vec2(dx, dy));
            }
        }
        if !moved {
            break;
        }
    }
}

struct ProjectedPin {
    group: u32,
    anchor: Pos2,
    tag: &'static str,
    title: String,
    values: String,
    accent: Color32,
    conflict: bool,
    expanded: bool,
}

pub fn draw_bc_hud_overlays(
    ui: &mut egui::Ui,
    vp_rect: Rect,
    camera: &CameraState,
    render_origin: DVec3,
    state: &mut CockpitState,
) {
    if state.overlay_mode == OverlayMode::Off {
        return;
    }

    let t = current_tokens(ui.ctx());
    let aspect = vp_rect.width() / vp_rect.height().max(1.0);
    let (_, vp_mat, _) = camera.view_proj_relative(aspect, render_origin);
    let painter = ui.painter_at(vp_rect);
    let pointer = ui.input(|i| i.pointer.hover_pos());

    let mut pins: Vec<ProjectedPin> = Vec::new();
    for pm in &state.spatial_rules.patch_metrics {
        let p_rel = camera_relative_f32(pm.centroid, render_origin);
        let Some(anchor) = project_to_vp(vp_mat, vp_rect, p_rel) else {
            continue;
        };
        let conflict = state.spatial_rules.group_has_conflict(pm.group);
        let (tag, title, values, kind) = if let Some(r) = state.spatial_rules.rule_for_group(pm.group)
        {
            (
                r.kind.short_tag(),
                format!("{} · {}", r.name, r.kind.display_name()),
                format_rule_values(r),
                r.kind,
            )
        } else {
            (
                "WALL",
                format!("{} · Patch #{}", pm.name, pm.group),
                format!("{:.1} mm²", pm.area_m2 * 1e6),
                BcKind::Wall,
            )
        };
        let pin_hit = Rect::from_center_size(anchor, egui::vec2(40.0, 22.0));
        let hovered = pointer.is_some_and(|p| pin_hit.contains(p));
        let expanded = state.overlay_mode == OverlayMode::ExpandedBcs
            || state.selected_patch == Some(pm.group)
            || hovered
            || conflict;

        pins.push(ProjectedPin {
            group: pm.group,
            anchor,
            tag,
            title,
            values,
            accent: bc_accent(kind, conflict, &t),
            conflict,
            expanded,
        });
    }

    // Reserve card rects for expanded pins and solve overlaps cleanly
    let mut expanded_indices: Vec<usize> = Vec::new();
    let mut card_rects: Vec<Rect> = Vec::new();
    let mid_x = vp_rect.center().x;

    for (idx, pin) in pins.iter().enumerate() {
        if !pin.expanded {
            continue;
        }
        let card_w = 210.0_f32.max((pin.title.len() as f32) * 6.0 + 18.0).min(270.0);
        let card_h = if pin.conflict { 48.0_f32 } else { 36.0_f32 };
        let side_dx = if pin.anchor.x < mid_x { -card_w - 42.0 } else { 42.0 };
        let top_left = Pos2::new(pin.anchor.x + side_dx, pin.anchor.y - card_h * 0.5 - 12.0);
        expanded_indices.push(idx);
        card_rects.push(Rect::from_min_size(top_left, egui::vec2(card_w, card_h)));
    }
    resolve_card_overlaps(&mut card_rects, vp_rect);

    let mut select_req: Option<u32> = None;

    // 1. Draw Stage 2 bent leader lines FIRST so anchor pins sit cleanly on top
    for (slot, &pin_idx) in expanded_indices.iter().enumerate() {
        let pin = &pins[pin_idx];
        let rect = card_rects[slot];
        let elbow_x = if rect.center().x >= pin.anchor.x {
            rect.left() - 14.0
        } else {
            rect.right() + 14.0
        };
        let connect_x = if rect.center().x >= pin.anchor.x {
            rect.left()
        } else {
            rect.right()
        };
        let connect_y = rect.center().y;
        painter.line_segment(
            [pin.anchor, Pos2::new(elbow_x, connect_y)],
            Stroke::new(1.1_f32, pin.accent),
        );
        painter.line_segment(
            [Pos2::new(elbow_x, connect_y), Pos2::new(connect_x, connect_y)],
            Stroke::new(1.1_f32, pin.accent),
        );
    }

    // 2. Draw Stage 1 compact anchor pins ON TOP of leader origins
    for pin in &pins {
        let badge_w = (pin.tag.len() as f32 * 7.2 + 12.0).max(28.0);
        let badge_rect = Rect::from_center_size(pin.anchor, egui::vec2(badge_w, 17.0));
        painter.rect_filled(
            badge_rect,
            CornerRadius::same(2),
            Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 240),
        );
        painter.rect_stroke(
            badge_rect,
            CornerRadius::same(2),
            Stroke::new(1.2_f32, pin.accent),
            egui::StrokeKind::Inside,
        );
        painter.text(
            badge_rect.center(),
            egui::Align2::CENTER_CENTER,
            pin.tag,
            egui::FontId::monospace(9.5),
            if !t.is_light && pin.accent == ELECTRIC_BLUE {
                t.info_col
            } else {
                pin.accent
            },
        );
        let resp = ui.interact(
            badge_rect,
            ui.id().with(("bc_pin", pin.group)),
            egui::Sense::click(),
        );
        if resp.clicked() {
            select_req = Some(pin.group);
        }
    }

    // 3. Draw Stage 2 Matte-Carbon callout cards
    for (slot, &pin_idx) in expanded_indices.iter().enumerate() {
        let pin = &pins[pin_idx];
        let rect = card_rects[slot];

        painter.rect_filled(
            rect,
            CornerRadius::same(2),
            Color32::from_rgba_unmultiplied(t.panel.r(), t.panel.g(), t.panel.b(), 238),
        );
        painter.rect_stroke(
            rect,
            CornerRadius::same(2),
            Stroke::new(1.0_f32, if pin.conflict { t.err_col } else { t.hairline }),
            egui::StrokeKind::Inside,
        );
        // 3px semantic left accent stripe
        painter.rect_filled(
            Rect::from_min_max(rect.min, Pos2::new(rect.left() + 3.0, rect.bottom())),
            CornerRadius::same(1),
            pin.accent,
        );
        painter.text(
            Pos2::new(rect.left() + 8.0, rect.top() + 6.0),
            egui::Align2::LEFT_TOP,
            &pin.title,
            egui::FontId::proportional(10.5),
            t.text_primary,
        );
        painter.text(
            Pos2::new(rect.left() + 8.0, rect.top() + 20.0),
            egui::Align2::LEFT_TOP,
            &pin.values,
            egui::FontId::monospace(9.5),
            t.text_muted,
        );
        if pin.conflict {
            painter.text(
                Pos2::new(rect.left() + 8.0, rect.top() + 33.0),
                egui::Align2::LEFT_TOP,
                "OVERLAP CONFLICT",
                egui::FontId::monospace(9.0),
                t.err_col,
            );
        }

        let card_resp = ui.interact(
            rect,
            ui.id().with(("bc_card", pin.group)),
            egui::Sense::click(),
        );
        if card_resp.clicked() {
            select_req = Some(pin.group);
        }
    }

    if let Some(g) = select_req {
        state.select_patch(Some(g));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn anti_overlap_solver_separates_overlapping_cards() {
        let bounds = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(800.0, 600.0));
        let mut cards = vec![
            Rect::from_min_size(Pos2::new(200.0, 200.0), egui::vec2(180.0, 36.0)),
            Rect::from_min_size(Pos2::new(205.0, 204.0), egui::vec2(180.0, 36.0)),
        ];
        resolve_card_overlaps(&mut cards, bounds);
        assert!(
            !cards[0].intersects(cards[1]),
            "cards still overlap: {:?} vs {:?}",
            cards[0],
            cards[1]
        );
        assert!(bounds.contains_rect(cards[0]));
        assert!(bounds.contains_rect(cards[1]));
    }
}
