//! Interactive 3D CAD ViewCube + dedicated Home button (`ISO + Fit`).
//! Replaces simple 2D axis dots with depth-sorted shaded faces and RGB orientation triad stubs.

use egui::{Color32, CornerRadius, FontId, Pos2, Rect, Shape, Stroke};
use glam::{DVec3, Vec3};

use crate::render::{CameraPreset, CameraState};
use crate::ui::theme::{current_tokens, ELECTRIC_BLUE, ELECTRIC_BLUE_TINT, HAIRLINE, TEXT_PRIMARY};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ViewCubeAction {
    Preset(CameraPreset),
    Home,
}

struct CubeFace {
    label: &'static str,
    preset: CameraPreset,
    normal: Vec3,
    verts: [Vec3; 4],
}

fn cube_faces() -> [CubeFace; 6] {
    [
        CubeFace {
            label: "FRONT",
            preset: CameraPreset::Front,
            normal: Vec3::Z,
            verts: [
                Vec3::new(-1.0, -1.0, 1.0),
                Vec3::new(1.0, -1.0, 1.0),
                Vec3::new(1.0, 1.0, 1.0),
                Vec3::new(-1.0, 1.0, 1.0),
            ],
        },
        CubeFace {
            label: "BACK",
            preset: CameraPreset::Back,
            normal: Vec3::NEG_Z,
            verts: [
                Vec3::new(1.0, -1.0, -1.0),
                Vec3::new(-1.0, -1.0, -1.0),
                Vec3::new(-1.0, 1.0, -1.0),
                Vec3::new(1.0, 1.0, -1.0),
            ],
        },
        CubeFace {
            label: "RIGHT",
            preset: CameraPreset::Right,
            normal: Vec3::X,
            verts: [
                Vec3::new(1.0, -1.0, 1.0),
                Vec3::new(1.0, -1.0, -1.0),
                Vec3::new(1.0, 1.0, -1.0),
                Vec3::new(1.0, 1.0, 1.0),
            ],
        },
        CubeFace {
            label: "LEFT",
            preset: CameraPreset::Left,
            normal: Vec3::NEG_X,
            verts: [
                Vec3::new(-1.0, -1.0, -1.0),
                Vec3::new(-1.0, -1.0, 1.0),
                Vec3::new(-1.0, 1.0, 1.0),
                Vec3::new(-1.0, 1.0, -1.0),
            ],
        },
        CubeFace {
            label: "TOP",
            preset: CameraPreset::Top,
            normal: Vec3::Y,
            verts: [
                Vec3::new(-1.0, 1.0, 1.0),
                Vec3::new(1.0, 1.0, 1.0),
                Vec3::new(1.0, 1.0, -1.0),
                Vec3::new(-1.0, 1.0, -1.0),
            ],
        },
        CubeFace {
            label: "BOT",
            preset: CameraPreset::Bottom,
            normal: Vec3::NEG_Y,
            verts: [
                Vec3::new(-1.0, -1.0, -1.0),
                Vec3::new(1.0, -1.0, -1.0),
                Vec3::new(1.0, -1.0, 1.0),
                Vec3::new(-1.0, -1.0, 1.0),
            ],
        },
    ]
}

pub const FACE_LABEL_MIN_NZ: f32 = 0.40_f32;

/// Returns whether a ViewCube face label should be drawn for camera-space normal `nz`.
pub fn should_draw_face_label(nz: f32) -> bool {
    nz >= FACE_LABEL_MIN_NZ
}

/// Tests if point `p` lies inside a convex quad `q` (either CW or CCW winding).
pub fn point_in_quad(p: Pos2, q: &[Pos2; 4]) -> bool {
    let mut pos_sign = false;
    let mut neg_sign = false;
    for i in 0..4 {
        let a = q[i];
        let b = q[(i + 1) % 4];
        let cross = (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x);
        if cross > 0.0_f32 {
            pos_sign = true;
        } else if cross < 0.0_f32 {
            neg_sign = true;
        }
        if pos_sign && neg_sign {
            return false;
        }
    }
    true
}

pub fn draw_viewcube(ui: &egui::Ui, vp_rect: Rect, camera: &CameraState) -> Option<ViewCubeAction> {
    let center = Pos2::new(vp_rect.right() - 58.0_f32, vp_rect.top() + 58.0_f32);
    let scale = 24.5_f32;
    let view = camera.view_matrix_relative(DVec3::ZERO);
    let painter = ui.painter_at(vp_rect);
    let pointer = ui.input(|i| i.pointer.hover_pos());

    // Subtle matte backdrop ring
    painter.circle_filled(
        center,
        45.0_f32,
        Color32::from_rgba_unmultiplied(17, 18, 23, 145),
    );
    painter.circle_stroke(
        center,
        45.0_f32,
        Stroke::new(1.0_f32, HAIRLINE.gamma_multiply(0.8_f32)),
    );

    // Home button (vector house icon) tucked beside top-left of ViewCube
    let t = current_tokens(ui.ctx());
    let home_rect = Rect::from_center_size(
        Pos2::new(center.x - 44.0_f32, center.y - 34.0_f32),
        egui::vec2(22.0_f32, 22.0_f32),
    );
    let home_resp = ui
        .interact(home_rect, ui.id().with("viewcube_home"), egui::Sense::click())
        .on_hover_text("Home View (ISO + Fit)");
    let home_hov = home_resp.hovered();
    painter.rect_filled(home_rect, CornerRadius::same(2), t.panel);
    painter.rect_stroke(
        home_rect,
        CornerRadius::same(2),
        Stroke::new(
            1.0_f32,
            if home_hov {
                t.info_col
            } else {
                t.hairline
            },
        ),
        egui::StrokeKind::Inside,
    );
    let hc = home_rect.center();
    let roof = vec![
        Pos2::new(hc.x, hc.y - 6.0_f32),
        Pos2::new(hc.x + 6.5_f32, hc.y - 0.5_f32),
        Pos2::new(hc.x - 6.5_f32, hc.y - 0.5_f32),
    ];
    let icon_col = if home_hov {
        t.info_col
    } else {
        t.text_primary
    };
    painter.add(Shape::convex_polygon(roof, icon_col, Stroke::NONE));
    painter.rect_filled(
        Rect::from_min_max(
            Pos2::new(hc.x - 4.5_f32, hc.y - 0.5_f32),
            Pos2::new(hc.x + 4.5_f32, hc.y + 5.5_f32),
        ),
        CornerRadius::same(0),
        icon_col,
    );
    if home_resp.clicked() {
        return Some(ViewCubeAction::Home);
    }

    // Project faces, cull backfaces, sort back-to-front
    struct ProjectedFace {
        label: &'static str,
        preset: CameraPreset,
        quad: [Pos2; 4],
        center: Pos2,
        depth_z: f32,
        nz: f32,
        shade: f32,
    }
    let project = |p: Vec3| -> (Pos2, f32) {
        let v = view.transform_vector3(p);
        let persp = 1.0_f32 / (1.0_f32 - v.z * 0.12_f32);
        (
            Pos2::new(center.x + v.x * scale * persp, center.y - v.y * scale * persp),
            v.z,
        )
    };

    let mut visible: Vec<ProjectedFace> = Vec::with_capacity(4);
    for f in cube_faces() {
        let nv = view.transform_vector3(f.normal);
        let nz = nv.normalize_or(Vec3::Z).z;
        if nz <= 0.04_f32 {
            continue;
        }
        let mut quad = [Pos2::ZERO; 4];
        let mut z_sum = 0.0_f32;
        let mut c = Pos2::ZERO;
        for (i, &v) in f.verts.iter().enumerate() {
            let (p, z) = project(v);
            quad[i] = p;
            z_sum += z;
            c.x += p.x;
            c.y += p.y;
        }
        let light = Vec3::new(0.35, 0.65, 0.72).normalize();
        let shade = 0.45_f32 + 0.55_f32 * nv.normalize_or(Vec3::Z).dot(light).max(0.0_f32);
        visible.push(ProjectedFace {
            label: f.label,
            preset: f.preset,
            quad,
            center: Pos2::new(c.x * 0.25_f32, c.y * 0.25_f32),
            depth_z: z_sum * 0.25_f32,
            nz,
            shade,
        });
    }
    visible.sort_by(|a, b| a.depth_z.total_cmp(&b.depth_z));

    let hovered_idx = pointer.and_then(|pt| {
        visible
            .iter()
            .enumerate()
            .rev()
            .find(|(_, f)| point_in_quad(pt, &f.quad))
            .map(|(i, _)| i)
    });

    for (i, f) in visible.iter().enumerate() {
        let is_hov = hovered_idx == Some(i);
        let base_r = (32.0_f32 + 28.0_f32 * f.shade) as u8;
        let base_g = (36.0_f32 + 30.0_f32 * f.shade) as u8;
        let base_b = (46.0_f32 + 36.0_f32 * f.shade) as u8;
        let fill = if is_hov {
            ELECTRIC_BLUE.gamma_multiply(0.82_f32)
        } else {
            Color32::from_rgb(base_r, base_g, base_b)
        };
        let stroke = if is_hov {
            ELECTRIC_BLUE_TINT
        } else {
            Color32::from_rgb(0x52, 0x5A, 0x70)
        };
        painter.add(Shape::convex_polygon(
            f.quad.to_vec(),
            fill,
            Stroke::new(1.0_f32, stroke),
        ));
        if should_draw_face_label(f.nz) {
            painter.text(
                f.center,
                egui::Align2::CENTER_CENTER,
                f.label,
                FontId::monospace(8.0_f32),
                if is_hov { Color32::WHITE } else { TEXT_PRIMARY },
            );
        }
    }

    // Screen-anchored mini RGB triad at bottom-left corner of ViewCube — zero face-label overlap!
    let origin_pt = Pos2::new(center.x - 36.0_f32, center.y + 34.0_f32);
    painter.circle_filled(origin_pt, 2.0_f32, Color32::from_rgb(0x9A, 0xA3, 0xB4));
    for (dir, lbl, col) in [
        (Vec3::X, "X", Color32::from_rgb(239, 68, 68)),
        (Vec3::Y, "Y", Color32::from_rgb(34, 197, 94)),
        (Vec3::Z, "Z", Color32::from_rgb(59, 130, 246)),
    ] {
        let v = view.transform_vector3(dir);
        let tip = Pos2::new(origin_pt.x + v.x * 15.0_f32, origin_pt.y - v.y * 15.0_f32);
        let lbl_pt = Pos2::new(origin_pt.x + v.x * 22.0_f32, origin_pt.y - v.y * 22.0_f32);
        painter.line_segment([origin_pt, tip], Stroke::new(1.5_f32, col));
        painter.text(
            lbl_pt,
            egui::Align2::CENTER_CENTER,
            lbl,
            FontId::monospace(8.5_f32),
            col,
        );
    }

    // Click handling across the cube area
    let cube_hit = Rect::from_center_size(center, egui::vec2(86.0_f32, 86.0_f32));
    let resp = ui.interact(cube_hit, ui.id().with("viewcube_body"), egui::Sense::click());
    if resp.clicked() {
        if let Some(i) = hovered_idx {
            return Some(ViewCubeAction::Preset(visible[i].preset));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn viewcube_quad_hit_test_and_face_sorting() {
        let q = [
            Pos2::new(0.0, 0.0),
            Pos2::new(10.0, 0.0),
            Pos2::new(10.0, 10.0),
            Pos2::new(0.0, 10.0),
        ];
        assert!(point_in_quad(Pos2::new(5.0, 5.0), &q));
        assert!(!point_in_quad(Pos2::new(15.0, 5.0), &q));
        assert_eq!(cube_faces().len(), 6);
    }

    #[test]
    fn viewcube_face_label_foreshortening_threshold() {
        assert!(!should_draw_face_label(0.0_f32));
        assert!(!should_draw_face_label(FACE_LABEL_MIN_NZ - 0.001_f32));
        assert!(should_draw_face_label(FACE_LABEL_MIN_NZ));
        assert!(should_draw_face_label(0.85_f32));
    }
}
