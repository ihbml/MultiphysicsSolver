//! Live UI theme system (T1-T6 from `palettes.json`) and matte CAE styling helpers.

use egui::{Color32, CornerRadius, Id, RichText, Shadow, Stroke, Visuals};

// Legacy obsidian/carbon constants kept for compatibility across unmigrated UI modules.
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

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CockpitThemeId {
    #[default]
    ObsidianAlertT3,
    CarbonCyberT4,
    ElectricPrecisionT2,
    ThermalGoldT5,
    HighEnergyRoseT6,
    WarmEditorialT1,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ThemeTokens {
    pub canvas: Color32,
    pub panel: Color32,
    pub elevated: Color32,
    pub active_pill: Color32,
    pub active_border: Color32,
    pub hairline: Color32,
    pub text_primary: Color32,
    pub text_muted: Color32,
    pub primary_cta: Color32,
    pub primary_cta_fg: Color32,
    pub tab_underline: Color32,
    pub ok_col: Color32,
    pub warn_col: Color32,
    pub err_col: Color32,
    pub info_col: Color32,
    pub is_light: bool,
}

impl CockpitThemeId {
    pub const ALL: [Self; 6] = [
        Self::ObsidianAlertT3,
        Self::CarbonCyberT4,
        Self::ElectricPrecisionT2,
        Self::ThermalGoldT5,
        Self::HighEnergyRoseT6,
        Self::WarmEditorialT1,
    ];

    pub fn id_str(self) -> &'static str {
        match self {
            Self::ObsidianAlertT3 => "t3",
            Self::CarbonCyberT4 => "t4",
            Self::ElectricPrecisionT2 => "t2",
            Self::ThermalGoldT5 => "t5",
            Self::HighEnergyRoseT6 => "t6",
            Self::WarmEditorialT1 => "t1",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::ObsidianAlertT3 => "T3 Obsidian Alert",
            Self::CarbonCyberT4 => "T4 Carbon Cyber",
            Self::ElectricPrecisionT2 => "T2 Electric Precision",
            Self::ThermalGoldT5 => "T5 Thermal Gold",
            Self::HighEnergyRoseT6 => "T6 Rose & Sun",
            Self::WarmEditorialT1 => "T1 Warm Editorial (Light)",
        }
    }

    pub fn from_id_str(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "t1" => Some(Self::WarmEditorialT1),
            "t2" => Some(Self::ElectricPrecisionT2),
            "t3" => Some(Self::ObsidianAlertT3),
            "t4" => Some(Self::CarbonCyberT4),
            "t5" => Some(Self::ThermalGoldT5),
            "t6" => Some(Self::HighEnergyRoseT6),
            _ => None,
        }
    }

    /// Triad swatches copied verbatim from `frontend/design_reference/palettes.json`.
    pub fn triad_colors(self) -> [Color32; 3] {
        match self {
            Self::WarmEditorialT1 => [
                Color32::from_rgb(0xF0, 0xE5, 0xDB),
                Color32::from_rgb(0x47, 0x43, 0x26),
                Color32::from_rgb(0xFC, 0x75, 0xB4),
            ],
            Self::ElectricPrecisionT2 => [
                Color32::from_rgb(0xFA, 0xC7, 0xE1),
                Color32::from_rgb(0xA5, 0x46, 0x7C),
                Color32::from_rgb(0x00, 0x4A, 0xFD),
            ],
            Self::ObsidianAlertT3 => [
                Color32::from_rgb(0x11, 0x12, 0x17),
                Color32::from_rgb(0xDF, 0xE5, 0xEB),
                Color32::from_rgb(0xEF, 0x23, 0x3C),
            ],
            Self::CarbonCyberT4 => [
                Color32::from_rgb(0x18, 0x18, 0x1C),
                Color32::from_rgb(0x72, 0x3B, 0xFA),
                Color32::from_rgb(0xB9, 0xF5, 0x00),
            ],
            Self::ThermalGoldT5 => [
                Color32::from_rgb(0xFD, 0xEF, 0xD6),
                Color32::from_rgb(0x73, 0x13, 0x28),
                Color32::from_rgb(0xFE, 0xC4, 0x0B),
            ],
            Self::HighEnergyRoseT6 => [
                Color32::from_rgb(0x6D, 0x03, 0x17),
                Color32::from_rgb(0xE5, 0x21, 0x50),
                Color32::from_rgb(0xF4, 0xEB, 0x06),
            ],
        }
    }

    pub fn tokens(self) -> ThemeTokens {
        match self {
            Self::ObsidianAlertT3 => ThemeTokens {
                canvas: Color32::from_rgb(0x11, 0x12, 0x17),
                panel: Color32::from_rgb(0x15, 0x17, 0x1D),
                elevated: Color32::from_rgb(0x1F, 0x21, 0x28),
                active_pill: Color32::from_rgb(0x25, 0x28, 0x36),
                active_border: Color32::from_rgb(0x3E, 0x45, 0x59),
                hairline: Color32::from_rgb(0x28, 0x2B, 0x36),
                text_primary: Color32::from_rgb(0xDF, 0xE5, 0xEB),
                text_muted: Color32::from_rgb(0x8E, 0x96, 0xA6),
                primary_cta: ELECTRIC_BLUE,
                primary_cta_fg: Color32::WHITE,
                tab_underline: ELECTRIC_BLUE,
                ok_col: EMERALD_OK,
                warn_col: AMBER_GOLD,
                err_col: CRIMSON_RED,
                info_col: ELECTRIC_BLUE_TINT,
                is_light: false,
            },
            Self::CarbonCyberT4 => ThemeTokens {
                canvas: Color32::from_rgb(0x14, 0x14, 0x18),
                panel: Color32::from_rgb(0x18, 0x18, 0x1C),
                elevated: Color32::from_rgb(0x22, 0x21, 0x2A),
                active_pill: Color32::from_rgb(0x2B, 0x27, 0x3A),
                active_border: Color32::from_rgb(0x3C, 0x35, 0x54),
                hairline: Color32::from_rgb(0x2D, 0x2A, 0x3A),
                text_primary: Color32::from_rgb(0xE6, 0xE8, 0xF0),
                text_muted: Color32::from_rgb(0x9B, 0x99, 0xB0),
                primary_cta: ELECTRIC_VIOLET,
                primary_cta_fg: Color32::WHITE,
                tab_underline: ACID_LIME,
                ok_col: EMERALD_OK,
                warn_col: AMBER_GOLD,
                err_col: CRIMSON_RED,
                info_col: ELECTRIC_BLUE_TINT,
                is_light: false,
            },
            Self::ElectricPrecisionT2 => ThemeTokens {
                canvas: Color32::from_rgb(0x11, 0x12, 0x19),
                panel: Color32::from_rgb(0x17, 0x18, 0x22),
                elevated: Color32::from_rgb(0x21, 0x23, 0x32),
                active_pill: Color32::from_rgb(0x2A, 0x2D, 0x42),
                active_border: Color32::from_rgb(0x45, 0x4A, 0x69),
                hairline: Color32::from_rgb(0x2A, 0x2E, 0x40),
                text_primary: Color32::from_rgb(0xE7, 0xEB, 0xF2),
                text_muted: Color32::from_rgb(0x97, 0xA0, 0xB5),
                primary_cta: ELECTRIC_BLUE,
                primary_cta_fg: Color32::WHITE,
                tab_underline: VIBRANT_PINK,
                ok_col: EMERALD_OK,
                warn_col: AMBER_GOLD,
                err_col: CRIMSON_RED,
                info_col: ELECTRIC_BLUE_TINT,
                is_light: false,
            },
            Self::ThermalGoldT5 => ThemeTokens {
                canvas: Color32::from_rgb(0x14, 0x12, 0x10),
                panel: Color32::from_rgb(0x1B, 0x17, 0x15),
                elevated: Color32::from_rgb(0x26, 0x20, 0x1C),
                active_pill: Color32::from_rgb(0x32, 0x29, 0x23),
                active_border: Color32::from_rgb(0x59, 0x46, 0x38),
                hairline: Color32::from_rgb(0x36, 0x2D, 0x26),
                text_primary: Color32::from_rgb(0xFD, 0xEF, 0xD6),
                text_muted: Color32::from_rgb(0xBC, 0xA9, 0x90),
                primary_cta: AMBER_GOLD,
                primary_cta_fg: Color32::from_rgb(0x18, 0x13, 0x0B),
                tab_underline: AMBER_GOLD,
                ok_col: EMERALD_OK,
                warn_col: AMBER_GOLD,
                err_col: CRIMSON_RED,
                info_col: ELECTRIC_BLUE_TINT,
                is_light: false,
            },
            Self::HighEnergyRoseT6 => ThemeTokens {
                canvas: Color32::from_rgb(0x16, 0x10, 0x13),
                panel: Color32::from_rgb(0x1E, 0x14, 0x18),
                elevated: Color32::from_rgb(0x29, 0x1A, 0x20),
                active_pill: Color32::from_rgb(0x36, 0x21, 0x29),
                active_border: Color32::from_rgb(0x5F, 0x32, 0x42),
                hairline: Color32::from_rgb(0x3A, 0x22, 0x2B),
                text_primary: Color32::from_rgb(0xF7, 0xEC, 0xEF),
                text_muted: Color32::from_rgb(0xC2, 0xA2, 0xAC),
                primary_cta: ROSE_RED,
                primary_cta_fg: Color32::WHITE,
                tab_underline: Color32::from_rgb(0xF4, 0xEB, 0x06),
                ok_col: EMERALD_OK,
                warn_col: AMBER_GOLD,
                err_col: CRIMSON_RED,
                info_col: ELECTRIC_BLUE_TINT,
                is_light: false,
            },
            Self::WarmEditorialT1 => ThemeTokens {
                canvas: Color32::from_rgb(0xE6, 0xD9, 0xCC),
                panel: Color32::from_rgb(0xF0, 0xE5, 0xDB),
                elevated: Color32::from_rgb(0xF8, 0xF2, 0xEC),
                active_pill: Color32::from_rgb(0xDF, 0xD0, 0xC1),
                active_border: Color32::from_rgb(0x8C, 0x84, 0x6B),
                hairline: Color32::from_rgb(0xC7, 0xB8, 0xA8),
                text_primary: Color32::from_rgb(0x2B, 0x28, 0x16),
                text_muted: Color32::from_rgb(0x5A, 0x55, 0x3A),
                primary_cta: Color32::from_rgb(0x47, 0x43, 0x26),
                primary_cta_fg: Color32::from_rgb(0xF8, 0xF2, 0xEC),
                tab_underline: VIBRANT_PINK,
                ok_col: Color32::from_rgb(0x04, 0x78, 0x57),
                warn_col: Color32::from_rgb(0xB4, 0x53, 0x09),
                err_col: Color32::from_rgb(0xB9, 0x1C, 0x1C),
                info_col: Color32::from_rgb(0x1D, 0x4E, 0xD8),
                is_light: true,
            },
        }
    }
}

fn theme_tokens_id() -> Id {
    Id::new("cfd_cockpit_theme_tokens")
}

/// Returns the active theme tokens stored in `egui::Context::data` (defaults to `T3 Obsidian Alert`).
pub fn current_tokens(ctx: &egui::Context) -> ThemeTokens {
    ctx.data(|d| d.get_temp::<ThemeTokens>(theme_tokens_id()))
        .unwrap_or_else(|| CockpitThemeId::default().tokens())
}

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

/// Theme-aware calm matte toggle button.
pub fn matte_toggle_themed(ui: &mut egui::Ui, active: bool, label: &str) -> egui::Response {
    let t = current_tokens(ui.ctx());
    let fill = if active { t.active_pill } else { Color32::TRANSPARENT };
    let stroke = if active {
        Stroke::new(1.0_f32, t.active_border)
    } else {
        Stroke::NONE
    };
    let text = RichText::new(label).size(11.0).color(if active {
        t.text_primary
    } else {
        t.text_muted
    });
    ui.add(
        egui::Button::new(text)
            .fill(fill)
            .stroke(stroke)
            .corner_radius(CornerRadius::same(2)),
    )
}

/// Calm, reference-faithful matte toggle button adapting automatically to T1-T6 themes.
pub fn matte_toggle(ui: &mut egui::Ui, active: bool, label: &str) -> egui::Response {
    matte_toggle_themed(ui, active, label)
}

pub fn apply_cockpit_theme(ctx: &egui::Context, theme: CockpitThemeId) {
    let t = theme.tokens();
    ctx.data_mut(|d| d.insert_temp(theme_tokens_id(), t));

    let mut visuals = if t.is_light {
        Visuals::light()
    } else {
        Visuals::dark()
    };
    visuals.panel_fill = t.panel;
    visuals.window_fill = t.panel;
    visuals.extreme_bg_color = t.canvas;
    visuals.faint_bg_color = t.elevated;
    visuals.window_stroke = Stroke::new(1.0_f32, t.hairline);
    visuals.window_shadow = Shadow::NONE;
    visuals.popup_shadow = Shadow::NONE;
    visuals.window_corner_radius = CornerRadius::same(2);

    visuals.override_text_color = Some(t.text_primary);
    visuals.selection.bg_fill = t.active_pill;
    visuals.selection.stroke = Stroke::new(1.0_f32, t.active_border);

    visuals.widgets.noninteractive.bg_fill = t.panel;
    visuals.widgets.noninteractive.bg_stroke = Stroke::new(1.0_f32, t.hairline);
    visuals.widgets.noninteractive.fg_stroke.color = t.text_primary;
    visuals.widgets.noninteractive.corner_radius = CornerRadius::same(2);

    let inactive_fill = if t.is_light {
        t.elevated
    } else {
        Color32::from_rgb(
            t.canvas.r().saturating_add(2),
            t.canvas.g().saturating_add(3),
            t.canvas.b().saturating_add(4),
        )
    };
    let inactive_stroke = if t.is_light {
        t.active_border
    } else {
        Color32::from_rgb(
            t.hairline.r().saturating_add(14),
            t.hairline.g().saturating_add(17),
            t.hairline.b().saturating_add(22),
        )
    };
    visuals.widgets.inactive.bg_fill = inactive_fill;
    visuals.widgets.inactive.bg_stroke = Stroke::new(1.0_f32, inactive_stroke);
    visuals.widgets.inactive.fg_stroke.color = t.text_primary;
    visuals.widgets.inactive.corner_radius = CornerRadius::same(2);

    visuals.widgets.hovered.bg_fill = t.active_pill;
    visuals.widgets.hovered.bg_stroke = Stroke::new(1.0_f32, t.active_border);
    visuals.widgets.hovered.fg_stroke.color = t.text_primary;
    visuals.widgets.hovered.corner_radius = CornerRadius::same(2);

    visuals.widgets.active.bg_fill = t.active_pill;
    visuals.widgets.active.bg_stroke = Stroke::new(1.0_f32, t.tab_underline);
    visuals.widgets.active.fg_stroke.color = t.text_primary;
    visuals.widgets.active.corner_radius = CornerRadius::same(2);

    visuals.widgets.open.bg_fill = t.active_pill;
    visuals.widgets.open.bg_stroke = Stroke::new(1.0_f32, t.active_border);
    visuals.widgets.open.fg_stroke.color = t.text_primary;
    visuals.widgets.open.corner_radius = CornerRadius::same(2);

    visuals.slider_trailing_fill = true;

    ctx.set_visuals(visuals);

    let mut style = (*ctx.style()).clone();
    style.spacing.item_spacing = egui::vec2(5.0, 4.0);
    style.spacing.button_padding = egui::vec2(7.0, 2.5);
    style.spacing.interact_size.y = 21.0;
    ctx.set_style(style);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rel_lum(c: Color32) -> f64 {
        let lin = |ch: u8| {
            let s = f64::from(ch) / 255.0;
            if s <= 0.03928 { s / 12.92 } else { ((s + 0.055) / 1.055).powf(2.4) }
        };
        0.2126 * lin(c.r()) + 0.7152 * lin(c.g()) + 0.0722 * lin(c.b())
    }

    fn contrast(a: Color32, b: Color32) -> f64 {
        let (l1, l2) = (rel_lum(a), rel_lum(b));
        (l1.max(l2) + 0.05) / (l1.min(l2) + 0.05)
    }

    #[test]
    fn theme_all_roundtrip_and_polarity() {
        assert_eq!(CockpitThemeId::ALL.len(), 6);
        for theme in CockpitThemeId::ALL {
            let id = theme.id_str();
            assert_eq!(CockpitThemeId::from_id_str(id), Some(theme));
            assert_eq!(CockpitThemeId::from_id_str(&id.to_ascii_uppercase()), Some(theme));
            let t = theme.tokens();
            assert!(contrast(t.text_primary, t.panel) >= 4.5, "{} primary/panel", theme.label());
            assert!(contrast(t.text_primary, t.canvas) >= 4.5, "{} primary/canvas", theme.label());
            assert!(contrast(t.primary_cta_fg, t.primary_cta) >= 4.5, "{} cta", theme.label());
        }
        assert_eq!(CockpitThemeId::from_id_str("unknown"), None);
        assert!(CockpitThemeId::WarmEditorialT1.tokens().is_light);
        assert!(!CockpitThemeId::ObsidianAlertT3.tokens().is_light);
    }
}
