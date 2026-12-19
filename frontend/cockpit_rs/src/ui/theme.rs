//! Obsidian (#111217) / Carbon (#18181C) industrial matte CAE theme matching `DESIGN_REFERENCE.md`.

use egui::{Color32, CornerRadius, RichText, Shadow, Stroke, Visuals};

pub const OBSIDIAN: Color32 = Color32::from_rgb(0x11, 0x12, 0x17);
pub const CARBON: Color32 = Color32::from_rgb(0x18, 0x18, 0x1C);
pub const ELEVATED: Color32 = Color32::from_rgb(0x1F, 0x21, 0x28);
pub const ACTIVE_PILL: Color32 = Color32::from_rgb(0x25, 0x28, 0x36);
pub const ACTIVE_BORDER: Color32 = Color32::from_rgb(0x3E, 0x45, 0x59);
pub const HAIRLINE: Color32 = Color32::from_rgb(0x28, 0x2B, 0x36);
pub const TEXT_PRIMARY: Color32 = Color32::from_rgb(0xDF, 0xE5, 0xEB);
pub const TEXT_MUTED: Color32 = Color32::from_rgb(0x8E, 0x96, 0xA6);

pub const ELECTRIC_BLUE: Color32 = Color32::from_rgb(0x00, 0x4A, 0xFD);
pub const ELECTRIC_BLUE_TINT: Color32 = Color32::from_rgb(0x5E, 0x92, 0xFF);
pub const ACID_LIME: Color32 = Color32::from_rgb(0xB9, 0xF5, 0x00);
pub const AMBER_GOLD: Color32 = Color32::from_rgb(0xFE, 0xC4, 0x0B);
pub const VIBRANT_PINK: Color32 = Color32::from_rgb(0xFC, 0x75, 0xB4);
pub const ELECTRIC_VIOLET: Color32 = Color32::from_rgb(0x72, 0x3B, 0xFA);
pub const CRIMSON_RED: Color32 = Color32::from_rgb(0xEF, 0x23, 0x3C);
pub const ROSE_RED: Color32 = Color32::from_rgb(0xE5, 0x21, 0x50);
pub const EMERALD_OK: Color32 = Color32::from_rgb(0x00, 0x9E, 0x73);

pub fn category_stripe_color(ui_category: &str) -> Color32 {
    match ui_category.to_ascii_lowercase().as_str() {
        "cad" | "geometry" | "domain" => ELECTRIC_BLUE,
        "mesh" | "meshing" => ACID_LIME,
        "radiation" | "combustion" => ROSE_RED,
        "thermal" | "energy" | "cht" | "battery" => AMBER_GOLD,
        "flow" | "flow_turbulence" | "viscous" => TEXT_PRIMARY,
        "reactions" | "species" | "chemistry" | "ablation" => VIBRANT_PINK,
        "mhd" | "acoustics" | "solver" | "multiphase" => ELECTRIC_VIOLET,
        _ => TEXT_PRIMARY,
    }
}

/// Calm, reference-faithful matte toggle button (NO screaming blue fill!).
pub fn matte_toggle(ui: &mut egui::Ui, active: bool, label: &str) -> egui::Response {
    let fill = if active { ACTIVE_PILL } else { Color32::TRANSPARENT };
    let stroke = if active {
        Stroke::new(1.0_f32, ACTIVE_BORDER)
    } else {
        Stroke::NONE
    };
    let text = RichText::new(label).size(11.0).color(if active {
        TEXT_PRIMARY
    } else {
        TEXT_MUTED
    });
    ui.add(
        egui::Button::new(text)
            .fill(fill)
            .stroke(stroke)
            .corner_radius(CornerRadius::same(2)),
    )
}

pub fn apply_cockpit_theme(ctx: &egui::Context) {
    let mut visuals = Visuals::dark();
    visuals.panel_fill = CARBON;
    visuals.window_fill = CARBON;
    visuals.extreme_bg_color = OBSIDIAN;
    visuals.faint_bg_color = ELEVATED;
    visuals.window_stroke = Stroke::new(1.0_f32, HAIRLINE);
    visuals.window_shadow = Shadow::NONE;
    visuals.popup_shadow = Shadow::NONE;
    visuals.window_corner_radius = CornerRadius::same(2);

    visuals.override_text_color = Some(TEXT_PRIMARY);
    // Calm matte charcoal selection — Electric Blue is reserved strictly for Run Solver, tab underline & 3D selection!
    visuals.selection.bg_fill = ACTIVE_PILL;
    visuals.selection.stroke = Stroke::new(1.0_f32, ACTIVE_BORDER);

    visuals.widgets.noninteractive.bg_fill = CARBON;
    visuals.widgets.noninteractive.bg_stroke = Stroke::new(1.0_f32, HAIRLINE);
    visuals.widgets.noninteractive.corner_radius = CornerRadius::same(2);

    visuals.widgets.inactive.bg_fill = Color32::from_rgb(0x13, 0x15, 0x1B);
    visuals.widgets.inactive.bg_stroke = Stroke::new(1.0_f32, Color32::from_rgb(0x36, 0x3C, 0x4C));
    visuals.widgets.inactive.corner_radius = CornerRadius::same(2);

    visuals.widgets.hovered.bg_fill = Color32::from_rgb(0x27, 0x2A, 0x36);
    visuals.widgets.hovered.bg_stroke = Stroke::new(1.0_f32, ACTIVE_BORDER);
    visuals.widgets.hovered.corner_radius = CornerRadius::same(2);

    visuals.widgets.active.bg_fill = ACTIVE_PILL;
    visuals.widgets.active.bg_stroke = Stroke::new(1.0_f32, ELECTRIC_BLUE_TINT);
    visuals.widgets.active.corner_radius = CornerRadius::same(2);

    visuals.slider_trailing_fill = true;

    ctx.set_visuals(visuals);

    let mut style = (*ctx.style()).clone();
    style.spacing.item_spacing = egui::vec2(5.0, 4.0);
    style.spacing.button_padding = egui::vec2(7.0, 2.5);
    style.spacing.interact_size.y = 21.0;
    ctx.set_style(style);
}
