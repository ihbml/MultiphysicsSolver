//! Right-click viewport context menu and direct thermal/flow BC assignment helpers.

use egui::{Color32, CornerRadius, Pos2, RichText, Stroke};

use crate::render::CameraPreset;
use crate::state::spatial_rules::BcKind;
use crate::state::spline_probe::{ProbeKind, ProbePickMode};
use crate::state::{CockpitState, ParamValue, ShadingMode, WorkspaceTab};
use crate::ui::theme::{current_tokens, AMBER_GOLD, ELECTRIC_BLUE_TINT};

pub const THERMAL_BC_MODES: [&str; 7] = [
    "Heat Flux",
    "Temperature",
    "Convective Heat Transfer",
    "Radiation",
    "Mixed",
    "Coupled (CHT)",
    "System Coupling",
];

#[derive(Debug, Default)]
pub struct ViewportContextMenu {
    pub open: bool,
    pub screen_pos: egui::Pos2,
    pub picked_patch: Option<u32>,
}

#[derive(Debug, Default)]
pub struct ContextMenuAction {
    pub preset: Option<crate::render::CameraPreset>,
    pub fit_requested: bool,
    pub import_cad_clicked: bool,
}

/// Assigns a thermal wall BC mode to a patch, updating `Energy` block params and spatial rules.
pub fn assign_patch_thermal_bc(state: &mut CockpitState, patch_id: u32, mode: &str) {
    state.select_patch(Some(patch_id));
    let patch_name = patch_name_for(state, patch_id);
    let kind = match mode {
        "Coupled (CHT)" | "System Coupling" => BcKind::ChtWall,
        "Radiation" => BcKind::RadiationWall,
        _ => BcKind::Wall,
    };

    let has_energy = if let Some(b) = state.active_blocks.iter_mut().find(|b| b.module_id == "Energy") {
        b.values.insert("thermal_bc_mode".into(), ParamValue::Text(mode.to_string()));
        true
    } else {
        false
    };

    if let Some(p) = state.patches.iter_mut().find(|p| p.id == patch_id) {
        p.bc_type = format!("{} · {mode}", kind.short_tag());
    }

    upsert_patch_rule(state, patch_id, &patch_name, kind);
    mark_bc_dirty(state);
    state.last_status_msg = if has_energy {
        format!("Patch #{patch_id} ({patch_name}) -> Thermal BC: {mode} ({})", kind.short_tag())
    } else {
        format!("Patch #{patch_id} ({patch_name}) -> {mode} (Energy block inactive)")
    };
}

/// Assigns a flow/interface BC kind to a patch, updating patch metadata and spatial rules.
pub fn assign_patch_flow_bc(state: &mut CockpitState, patch_id: u32, kind: BcKind) {
    state.select_patch(Some(patch_id));
    let patch_name = patch_name_for(state, patch_id);

    if let Some(p) = state.patches.iter_mut().find(|p| p.id == patch_id) {
        p.bc_type = kind.display_name().to_string();
    }

    upsert_patch_rule(state, patch_id, &patch_name, kind);
    mark_bc_dirty(state);
    state.last_status_msg = format!("Patch #{patch_id} ({patch_name}) -> Flow BC: {}", kind.display_name());
}

/// Draws the right-click context menu for either a picked patch or empty viewport space.
pub fn draw_viewport_context_menu(
    ctx: &egui::Context,
    state: &mut CockpitState,
    menu: &mut ViewportContextMenu,
) -> ContextMenuAction {
    let mut action = ContextMenuAction::default();
    if !menu.open {
        return action;
    }

    const MENU_W: f32 = 248.0;
    let thermal_open_id = egui::Id::new("vp_ctx_thermal_open");
    let mut thermal_open = ctx.data_mut(|d| *d.get_temp_mut_or(thermal_open_id, false));

    let screen = ctx.screen_rect();
    let est_h = if menu.picked_patch.is_some() { if thermal_open { 500.0 } else { 300.0 } } else { 315.0 };
    let max_x = (screen.right() - MENU_W - 6.0).max(screen.left() + 6.0);
    let max_y = (screen.bottom() - est_h - 6.0).max(screen.top() + 6.0);
    let pos = Pos2::new(menu.screen_pos.x.clamp(screen.left() + 6.0, max_x), menu.screen_pos.y.clamp(screen.top() + 6.0, max_y));

    let t = current_tokens(ctx);
    let mut should_close = false;
    let area_resp = egui::Area::new(egui::Id::new("viewport_ctx_menu"))
        .order(egui::Order::Foreground)
        .fixed_pos(pos)
        .constrain(true)
        .show(ctx, |ui| {
            egui::Frame::new()
                .fill(t.panel)
                .stroke(Stroke::new(1.0_f32, t.active_border))
                .corner_radius(CornerRadius::same(2))
                .inner_margin(egui::Margin::same(6))
                .show(ui, |ui| {
                    ui.set_width(MENU_W - 12.0);
                    ui.spacing_mut().item_spacing = egui::vec2(4.0, 2.5);
                    ui.spacing_mut().button_padding = egui::vec2(5.0, 2.0);
                    if let Some(pid) = menu.picked_patch {
                        draw_patch_menu(ui, state, pid, &mut thermal_open, &mut action, &mut should_close);
                    } else {
                        draw_viewport_menu(ui, state, &mut action, &mut should_close);
                    }
                });
        });

    ctx.data_mut(|d| d.insert_temp(thermal_open_id, thermal_open));

    let menu_rect = area_resp.response.rect;
    let (esc_pressed, primary_outside) = ctx.input(|i| {
        let outside = i.pointer.interact_pos().is_some_and(|p| !menu_rect.contains(p));
        (i.key_pressed(egui::Key::Escape), i.pointer.primary_clicked() && outside)
    });
    if should_close || esc_pressed || primary_outside {
        menu.open = false;
    }

    action
}

fn draw_patch_menu(
    ui: &mut egui::Ui,
    state: &mut CockpitState,
    pid: u32,
    thermal_open: &mut bool,
    action: &mut ContextMenuAction,
    should_close: &mut bool,
) {
    let (patch_name, bc_label, tri_count, visible) = state
        .patches
        .iter()
        .find(|p| p.id == pid)
        .map(|p| (p.name.clone(), p.bc_type.clone(), p.triangle_count, p.visible))
        .unwrap_or_else(|| (format!("Patch_{pid:02}"), "No-Slip Wall".into(), 0, true));

    let t = current_tokens(ui.ctx());
    ui.label(RichText::new(format!("Patch: {patch_name} (#{pid})")).strong().size(11.5).color(t.text_primary));
    ui.label(RichText::new(format!("{bc_label} · {tri_count} tris")).monospace().size(9.5).color(t.text_muted));
    ui.separator();

    let (active_mode, shell_on) = match state.active_blocks.iter().find(|b| b.module_id == "Energy") {
        Some(b) => (
            match b.values.get("thermal_bc_mode") { Some(ParamValue::Text(s)) => Some(s.clone()), _ => None },
            matches!(b.values.get("shell_conduction_enabled"), Some(ParamValue::Bool(true))),
        ),
        None => (None, false),
    };

    let arrow = if *thermal_open { "v" } else { ">" };
    if menu_row(ui, &format!("Assign Thermal BC  {arrow}"), AMBER_GOLD, *thermal_open).clicked() {
        *thermal_open = !*thermal_open;
    }
    if *thermal_open {
        egui::Frame::new()
            .fill(t.elevated)
            .stroke(Stroke::new(1.0_f32, t.hairline))
            .corner_radius(CornerRadius::same(2))
            .inner_margin(egui::Margin::symmetric(4, 3))
            .show(ui, |ui| {
                for mode in THERMAL_BC_MODES {
                    let is_active = active_mode.as_deref() == Some(mode);
                    let col = if is_active { AMBER_GOLD } else { t.text_primary };
                    if menu_row(ui, mode, col, is_active).clicked() {
                        assign_patch_thermal_bc(state, pid, mode);
                        *should_close = true;
                    }
                }
                ui.separator();
                let lbl = if shell_on { "Toggle Shell Conduction  [ON]" } else { "Toggle Shell Conduction  [OFF]" };
                if menu_row(ui, lbl, if shell_on { AMBER_GOLD } else { t.text_muted }, shell_on).clicked() {
                    let next = toggle_shell_conduction(state);
                    state.last_status_msg = format!("Shell Conduction {}", if next { "enabled" } else { "disabled" });
                    *should_close = true;
                }
            });
    }

    ui.label(RichText::new("Assign Flow BC").size(10.0).color(t.text_muted));
    ui.horizontal(|ui| {
        for (lbl, kind) in [("Inlet", BcKind::Inlet), ("Outlet", BcKind::Outlet), ("Wall", BcKind::Wall), ("CHT", BcKind::ChtWall)] {
            if compact_chip(ui, lbl, false).clicked() {
                assign_patch_flow_bc(state, pid, kind);
                *should_close = true;
            }
        }
    });
    ui.separator();

    if menu_row(ui, "Synthesize Spatial Rule", ELECTRIC_BLUE_TINT, false).clicked() {
        state.select_patch(Some(pid));
        state.spatial_rules.propose_from_patch(pid);
        state.last_status_msg = format!("Synthesized spatial rule proposal for {patch_name}");
        *should_close = true;
    }
    if menu_row(ui, "Configure Energy (Wall BC / Shell)...", t.text_primary, false).clicked() {
        state.config_modal_module_id = Some("Energy".into());
        *should_close = true;
    }
    if menu_row(ui, "Configure Turbulence Constants...", t.text_primary, false).clicked() {
        state.config_modal_module_id = Some("Viscous".into());
        *should_close = true;
    }
    ui.separator();

    let vis_lbl = if visible { "Toggle Visibility  [Shown]" } else { "Toggle Visibility  [Hidden]" };
    if menu_row(ui, vis_lbl, t.text_primary, false).clicked() {
        if let Some(p) = state.patches.iter_mut().find(|p| p.id == pid) {
            p.visible = !p.visible;
            state.last_status_msg = format!("Patch {} {}", p.name, if p.visible { "shown" } else { "hidden" });
        }
        state.face_style_dirty = true;
        state.viewport_dirty = true;
        *should_close = true;
    }
    let already_isolated = state.patches.len() > 1
        && state.patches.iter().all(|p| (p.id == pid) == p.visible);
    if menu_row(ui, "Isolate Patch", t.text_primary, already_isolated).clicked() {
        for p in &mut state.patches {
            p.visible = already_isolated || p.id == pid;
        }
        state.face_style_dirty = true;
        state.viewport_dirty = true;
        state.last_status_msg = if already_isolated {
            "All patches shown".into()
        } else {
            format!("Isolated patch {patch_name}")
        };
        *should_close = true;
    }
    if state.patches.iter().any(|p| !p.visible)
        && menu_row(ui, "Show All Patches", t.text_primary, false).clicked()
    {
        for p in &mut state.patches {
            p.visible = true;
        }
        state.face_style_dirty = true;
        state.viewport_dirty = true;
        state.last_status_msg = "All patches shown".into();
        *should_close = true;
    }
    if menu_row(ui, "Fit Camera (F)", t.text_primary, false).clicked() {
        action.fit_requested = true;
        *should_close = true;
    }
}

fn draw_viewport_menu(
    ui: &mut egui::Ui,
    state: &mut CockpitState,
    action: &mut ContextMenuAction,
    should_close: &mut bool,
) {
    let t = current_tokens(ui.ctx());
    ui.label(RichText::new("Viewport Actions").strong().size(11.5).color(t.text_primary));
    ui.separator();

    ui.label(RichText::new("View Preset").size(10.0).color(t.text_muted));
    ui.horizontal(|ui| {
        for (lbl, preset) in [("Front", CameraPreset::Front), ("Top", CameraPreset::Top), ("Right", CameraPreset::Right), ("ISO", CameraPreset::Iso)] {
            if compact_chip(ui, lbl, false).clicked() {
                action.preset = Some(preset);
                *should_close = true;
            }
        }
        if compact_chip(ui, "Fit", false).clicked() {
            action.fit_requested = true;
            *should_close = true;
        }
    });

    ui.label(RichText::new("Shading").size(10.0).color(t.text_muted));
    ui.horizontal_wrapped(|ui| {
        for (lbl, mode) in [
            ("MatCap", ShadingMode::MatCap),
            ("Edges", ShadingMode::MatCapEdges),
            ("Wire", ShadingMode::Wireframe),
            ("X-Ray", ShadingMode::XRay),
            ("Unlit", ShadingMode::UnlitScientific),
        ] {
            if compact_chip(ui, lbl, state.shading == mode).clicked() {
                state.shading = mode;
                state.viewport_dirty = true;
                *should_close = true;
            }
        }
    });
    ui.separator();

    if toggle_row(ui, "Toggle Grid", state.show_grid).clicked() {
        state.show_grid = !state.show_grid;
        state.viewport_dirty = true;
        *should_close = true;
    }
    if toggle_row(ui, "Toggle Flow Arrows", state.show_flow_arrows).clicked() {
        state.show_flow_arrows = !state.show_flow_arrows;
        state.viewport_dirty = true;
        *should_close = true;
    }
    if toggle_row(ui, "Toggle 3D Gizmos", state.gizmos.show_any).clicked() {
        state.gizmos.show_any = !state.gizmos.show_any;
        state.previz_dirty = true;
        state.viewport_dirty = true;
        *should_close = true;
    }
    if state.tab == WorkspaceTab::Post {
        ui.separator();
        ui.label(RichText::new("Post Probes & 3D Viz").size(10.0).color(t.text_muted));
        if menu_row(ui, "Start Line Probe (2pt)", t.text_primary, false).clicked() {
            state.post.splines.start_new_probe(ProbeKind::Line, ProbePickMode::PickLineStart);
            *should_close = true;
        }
        if menu_row(ui, "Draw Wall Spline", t.text_primary, false).clicked() {
            state.post.splines.start_new_probe(ProbeKind::WallSpline, ProbePickMode::AppendSplinePoint);
            *should_close = true;
        }
        if menu_row(ui, "Place BL Normal Rake", t.text_primary, false).clicked() {
            state.post.splines.start_new_probe(ProbeKind::BoundaryLayerNormalRake, ProbePickMode::PickBlNormalPoint);
            *should_close = true;
        }
        let iso_on = state.post.viz.iso.layers.iter().any(|l| l.enabled);
        if toggle_row(ui, "Iso-Surfaces", iso_on).clicked() {
            let next = !iso_on;
            state.post.viz.iso.layers[0].enabled = next;
            state.post.viz.dirty_iso = true;
            state.viewport_dirty = true;
            *should_close = true;
        }
        let vol_on = state.post.viz.volume.enabled;
        if toggle_row(ui, "Volume Plume", vol_on).clicked() {
            state.post.viz.volume.enabled = !vol_on;
            state.post.viz.dirty_volume = true;
            state.viewport_dirty = true;
            *should_close = true;
        }
        let str_on = state.post.viz.streamlines.enabled;
        if toggle_row(ui, "3D Streamlines", str_on).clicked() {
            state.post.viz.streamlines.enabled = !str_on;
            state.post.viz.dirty_streamlines = true;
            state.viewport_dirty = true;
            *should_close = true;
        }
    }
    if menu_row(ui, &format!("Cycle Overlays  [{}]", state.overlay_mode.label()), t.text_primary, false).clicked() {
        state.overlay_mode = state.overlay_mode.cycle();
        *should_close = true;
    }
    ui.separator();

    if toggle_row(ui, "Pie Menu (Tab)", state.compare.pie_menu_open).clicked() {
        state.compare.pie_menu_open = !state.compare.pie_menu_open;
        *should_close = true;
    }
    if toggle_row(ui, "Zen Inspect (Shift+Space)", state.zen_mode).clicked() {
        state.zen_mode = !state.zen_mode;
        state.viewport_dirty = true;
        *should_close = true;
    }
    ui.separator();

    if menu_row(ui, "Add Physics Block (Ctrl+K)", ELECTRIC_BLUE_TINT, false).clicked() {
        state.command_palette_open = true;
        state.command_palette_query.clear();
        *should_close = true;
    }
    if menu_row(ui, "Import CAD...", t.text_primary, false).clicked() {
        action.import_cad_clicked = true;
        *should_close = true;
    }
    if menu_row(ui, "How-To & Shortcuts (F1)", t.text_primary, false).clicked() {
        state.howto_open = true;
        *should_close = true;
    }
}

fn patch_name_for(state: &CockpitState, patch_id: u32) -> String {
    state.patches.iter().find(|p| p.id == patch_id).map(|p| p.name.clone()).unwrap_or_else(|| format!("Patch_{patch_id:02}"))
}

fn upsert_patch_rule(state: &mut CockpitState, patch_id: u32, patch_name: &str, kind: BcKind) {
    let existing = state.spatial_rules.rules.iter().position(|r| {
        r.target_groups.contains(&patch_id) || (!patch_name.is_empty() && r.name.eq_ignore_ascii_case(patch_name))
    });
    if let Some(idx) = existing {
        let rule = &mut state.spatial_rules.rules[idx];
        rule.kind = kind;
        rule.enabled = true;
        if !rule.target_groups.contains(&patch_id) { rule.target_groups.push(patch_id); }
    } else {
        state.spatial_rules.propose_from_patch(patch_id);
        let name = if patch_name.is_empty() { format!("Patch_{patch_id:02}_{}", kind.short_tag()) } else { format!("{patch_name}_{}", kind.short_tag()) };
        let _ = state.spatial_rules.commit_proposed(name, kind);
    }
    let focus = state.focused_rule_id.clone();
    state.spatial_rules.recompute_styles(focus.as_deref());
}

fn toggle_shell_conduction(state: &mut CockpitState) -> bool {
    let mut next = false;
    if let Some(b) = state.active_blocks.iter_mut().find(|b| b.module_id == "Energy") {
        let cur = matches!(b.values.get("shell_conduction_enabled"), Some(ParamValue::Bool(true)));
        next = !cur;
        b.values.insert("shell_conduction_enabled".into(), ParamValue::Bool(next));
    }
    state.previz_dirty = true;
    state.viewport_dirty = true;
    state.sync_graph();
    next
}

fn mark_bc_dirty(state: &mut CockpitState) {
    state.face_style_dirty = true;
    state.previz_dirty = true;
    state.viewport_dirty = true;
    state.sync_graph();
}

fn menu_row(ui: &mut egui::Ui, label: &str, color: Color32, active: bool) -> egui::Response {
    let t = current_tokens(ui.ctx());
    let fill = if active { t.active_pill } else { Color32::TRANSPARENT };
    let stroke = if active { Stroke::new(1.0_f32, t.active_border) } else { Stroke::NONE };
    ui.add_sized(
        [ui.available_width(), 20.0],
        egui::Button::new(RichText::new(label).size(10.5).color(color))
            .fill(fill)
            .stroke(stroke)
            .corner_radius(CornerRadius::same(2)),
    )
}

fn toggle_row(ui: &mut egui::Ui, label: &str, on: bool) -> egui::Response {
    let t = current_tokens(ui.ctx());
    let (tag, col) = if on { ("ON", t.text_primary) } else { ("OFF", t.text_muted) };
    menu_row(ui, &format!("{label}  [{tag}]"), col, on)
}

fn compact_chip(ui: &mut egui::Ui, label: &str, active: bool) -> egui::Response {
    let t = current_tokens(ui.ctx());
    let fill = if active { t.active_pill } else { t.elevated };
    let stroke = Stroke::new(1.0_f32, if active { t.active_border } else { t.hairline });
    let col = if active { t.text_primary } else { t.text_muted };
    ui.add(
        egui::Button::new(RichText::new(label).size(10.0).color(col))
            .fill(fill)
            .stroke(stroke)
            .corner_radius(CornerRadius::same(2)),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn assign_patch_thermal_bc_updates_energy_and_rules() {
        let mut state = CockpitState::default();
        state.face_style_dirty = false;
        state.previz_dirty = false;
        state.viewport_dirty = false;

        assign_patch_thermal_bc(&mut state, 1, "Coupled (CHT)");
        assert_eq!(state.selected_patch, Some(1));
        let energy = state.active_blocks.iter().find(|b| b.module_id == "Energy").unwrap();
        match energy.values.get("thermal_bc_mode") {
            Some(ParamValue::Text(v)) => assert_eq!(v, "Coupled (CHT)"),
            other => panic!("expected thermal_bc_mode text, got {other:?}"),
        }
        assert_eq!(state.spatial_rules.rule_for_group(1).unwrap().kind, BcKind::ChtWall);
        assert!(state.face_style_dirty && state.previz_dirty && state.viewport_dirty);

        assign_patch_thermal_bc(&mut state, 1, "Radiation");
        assert_eq!(state.spatial_rules.rule_for_group(1).unwrap().kind, BcKind::RadiationWall);
        assign_patch_thermal_bc(&mut state, 1, "Heat Flux");
        assert_eq!(state.spatial_rules.rule_for_group(1).unwrap().kind, BcKind::Wall);
    }

    #[test]
    fn assign_patch_flow_bc_updates_patch_type_and_dirty_flags() {
        let mut state = CockpitState::default();
        state.face_style_dirty = false;
        state.previz_dirty = false;
        state.viewport_dirty = false;

        assign_patch_flow_bc(&mut state, 2, BcKind::Outlet);
        let patch = state.patches.iter().find(|p| p.id == 2).unwrap();
        assert_eq!(patch.bc_type, BcKind::Outlet.display_name());
        assert_eq!(state.spatial_rules.rule_for_group(2).unwrap().kind, BcKind::Outlet);
        assert!(state.face_style_dirty && state.previz_dirty && state.viewport_dirty);
    }
}
