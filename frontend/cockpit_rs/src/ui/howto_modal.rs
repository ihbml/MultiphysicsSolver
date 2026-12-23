//! Interactive `F1` How-To, shortcuts, UI overview, and Ansys Fluent mapping modal.

use egui::{Align2, Color32, CornerRadius, RichText, Stroke};

use crate::state::{CockpitState, WorkspaceTab};
use crate::ui::theme::{
    current_tokens, matte_toggle, ACID_LIME, AMBER_GOLD, ELECTRIC_BLUE, ELECTRIC_BLUE_TINT,
    ELECTRIC_VIOLET, EMERALD_OK, ROSE_RED,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HowToTab {
    Workflow,
    Shortcuts,
    Panels,
    AnsysMap,
}

impl HowToTab {
    const ALL: [(Self, &'static str); 4] = [
        (Self::Workflow, "6-Step Workflow"),
        (Self::Shortcuts, "Mouse & Shortcuts"),
        (Self::Panels, "UI Panels"),
        (Self::AnsysMap, "Ansys -> CFDSolver"),
    ];
}

pub fn draw_howto_modal(ctx: &egui::Context, state: &mut CockpitState) {
    if !state.howto_open {
        return;
    }

    if ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
        state.howto_open = false;
        return;
    }

    let tab_id = egui::Id::new("howto_modal_active_tab");
    let mut active_tab = ctx.data_mut(|d| *d.get_temp_mut_or(tab_id, HowToTab::Workflow));
    let mut open = state.howto_open;
    let mut close_clicked = false;
    let t = current_tokens(ctx);

    let win_resp = egui::Window::new("CFDSolver - How-To & Workflow Guide (F1)")
        .open(&mut open)
        .order(egui::Order::Foreground)
        .anchor(Align2::CENTER_CENTER, egui::Vec2::ZERO)
        .default_width(660.0)
        .min_width(520.0)
        .default_height(510.0)
        .min_height(430.0)
        .collapsible(false)
        .resizable(true)
        .frame(
            egui::Frame::new()
                .fill(t.panel)
                .stroke(Stroke::new(1.0_f32, t.active_border))
                .corner_radius(CornerRadius::same(2))
                .inner_margin(egui::Margin::same(12)),
        )
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                for (tab, label) in HowToTab::ALL {
                    if matte_toggle(ui, active_tab == tab, label).clicked() {
                        active_tab = tab;
                    }
                }
            });
            ui.separator();

            let scroll_max_h = (ui.available_height() - 40.0).max(210.0);
            egui::ScrollArea::vertical()
                .id_salt("howto_modal_scroll")
                .max_height(scroll_max_h)
                .show(ui, |ui| match active_tab {
                    HowToTab::Workflow => draw_workflow_tab(ui, state, &mut close_clicked),
                    HowToTab::Shortcuts => draw_shortcuts_tab(ui),
                    HowToTab::Panels => draw_panels_tab(ui),
                    HowToTab::AnsysMap => draw_ansys_map_tab(ui),
                });

            ui.separator();
            ui.horizontal(|ui| {
                ui.label(
                    RichText::new("Tip: Right-click any patch, physics block, or viewport space for context actions.")
                        .size(10.0)
                        .color(t.text_muted),
                );
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.button("Close (Esc)").clicked() {
                        close_clicked = true;
                    }
                });
            });
        });
    if let Some(ir) = win_resp {
        ctx.move_to_top(ir.response.layer_id);
    }

    ctx.data_mut(|d| d.insert_temp(tab_id, active_tab));
    state.howto_open = open && !close_clicked;
}

fn draw_workflow_tab(ui: &mut egui::Ui, state: &mut CockpitState, close_clicked: &mut bool) {
    let t = current_tokens(ui.ctx());
    let steps: [(&str, &str, &str, Color32, WorkspaceTab); 6] = [
        (
            "01",
            "CAD & Domain",
            "Import .step / .stl / .obj / .prt in SI metres, check watertight status and farfield blockage gizmos.",
            ELECTRIC_BLUE,
            WorkspaceTab::CadDomain,
        ),
        (
            "02",
            "Meshing",
            "Inspect surface skewness with unlit Ampel LUT, verify boundary layers and target y+ before solving.",
            ACID_LIME,
            WorkspaceTab::Meshing,
        ),
        (
            "03",
            "Physics & Ansys Constants",
            "Configure k-omega SST / k-epsilon constants, thermal Wall BCs, Shell Conduction, Radiation, and Coupling Graph.",
            AMBER_GOLD,
            WorkspaceTab::Physics,
        ),
        (
            "04",
            "Solve & Mesh Quality",
            "Run coupled FVM iterations, watch residuals, inspect defect cell callouts, and pause/resume anytime.",
            ELECTRIC_VIOLET,
            WorkspaceTab::Solve,
        ),
        (
            "05",
            "Post-Processing",
            "Analyze unlit Oklab fields (Inferno / Viridis), drag section planes & line probes, or run SI calculator.",
            ROSE_RED,
            WorkspaceTab::Post,
        ),
        (
            "06",
            "Compare & Pareto",
            "Compare A/B designs with Wipe/Split mode, zero-locked dT diverging scale, and Pareto KPI ledger.",
            EMERALD_OK,
            WorkspaceTab::Compare,
        ),
    ];

    for (num, title, desc, accent, tab) in steps {
        egui::Frame::new()
            .fill(t.elevated)
            .stroke(Stroke::new(1.0_f32, t.hairline))
            .corner_radius(CornerRadius::same(2))
            .inner_margin(egui::Margin::symmetric(8, 6))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new(num)
                            .monospace()
                            .strong()
                            .size(12.0)
                            .color(accent),
                    );
                    ui.vertical(|ui| {
                        ui.label(RichText::new(title).strong().size(11.5).color(t.text_primary));
                        ui.label(RichText::new(desc).size(10.5).color(t.text_muted));
                    });
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.small_button("Jump ->").clicked() {
                            state.set_tab(tab);
                            *close_clicked = true;
                        }
                    });
                });
            });
        ui.add_space(3.0);
    }

    ui.add_space(4.0);
    ui.horizontal(|ui| {
        ui.label(
            RichText::new("Quick Config:")
                .size(10.5)
                .color(t.text_muted),
        );
        if ui.small_button("Viscous Constants...").clicked() {
            state.config_modal_module_id = Some("Viscous".into());
            *close_clicked = true;
        }
        if ui.small_button("Energy Wall BCs...").clicked() {
            state.config_modal_module_id = Some("Energy".into());
            *close_clicked = true;
        }
    });
}

fn draw_shortcuts_tab(ui: &mut egui::Ui) {
    let t = current_tokens(ui.ctx());
    let rows = [
        ("Alt+1 .. Alt+6", "Switch workspace (CAD, Meshing, Physics, Solve, Post, Compare)"),
        ("H", "Home view (ISO + Fit)"),
        ("G", "Toggle CAD floor grid"),
        ("X", "Toggle X-Ray / Shaded + Edges"),
        ("Space (Post)", "Play / Pause animation"),
        ("Drag P1 / Pts (Post)", "Drag section plane handle or spline control points"),
        ("Left-Click (Viewport)", "Select CAD patch and synthesize candidate spatial rule"),
        (
            "Right-Click",
            "Context menu on Viewport, Physics Block, Outliner patch, or Graph node",
        ),
        ("Right-Drag / Shift+Drag", "Pan camera in target plane"),
        ("Left-Drag / Middle-Drag", "Orbit camera around double-precision target"),
        ("Mouse Wheel", "Logarithmic zoom (5 m -> 1 um, Reverse-Z)"),
        ("F", "Fit camera smoothly to geometry AABB"),
        ("Tab", "Toggle radial Pie Menu"),
        ("Ctrl+K", "Open Command Palette / Add Physics Block"),
        ("Shift+Space", "Toggle Zen Inspect mode (hide side panels)"),
        ("Ctrl+Z / Ctrl+Y", "Undo / Redo physics block & patch selection changes"),
        ("F1", "Open or close this How-To & Workflow Guide"),
        ("Esc", "Close active modal, context menu, or overlay"),
    ];

    egui::Grid::new("howto_shortcuts_grid")
        .num_columns(2)
        .striped(true)
        .spacing([18.0, 6.0])
        .show(ui, |ui| {
            ui.label(RichText::new("Input").strong().size(11.0).color(t.text_muted));
            ui.label(RichText::new("Action").strong().size(11.0).color(t.text_muted));
            ui.end_row();

            for (key, desc) in rows {
                ui.label(
                    RichText::new(key)
                        .monospace()
                        .size(10.5)
                        .color(ELECTRIC_BLUE_TINT),
                );
                ui.label(RichText::new(desc).size(10.5).color(t.text_primary));
                ui.end_row();
            }
        });
}

fn draw_panels_tab(ui: &mut egui::Ui) {
    let t = current_tokens(ui.ctx());
    let panels = [
        (
            "Simulation Setup (Block Stack)",
            ELECTRIC_BLUE,
            "Left docked stack holding active multiphysics blocks (Viscous, Energy, Radiation, Species). Expand inline sliders or right-click a block for full Ansys-style constants.",
        ),
        (
            "Scene Outliner & Spatial Rules DSL",
            ACID_LIME,
            "Right panel combining patch tree (visibility, triangle count, conflict dots) with topology-independent spatial predicates and a live-preview DSL editor.",
        ),
        (
            "Multiphysics Coupling Graph",
            AMBER_GOLD,
            "Drawer in Physics mode showing coupled domains, CHT interface contact resistance, validation checks, and live sync from active blocks and rule overlaps.",
        ),
        (
            "Post | Unlit Oklab LUTs + SI Field Calculator",
            ROSE_RED,
            "Perceptually uniform unlit scientific shading with discrete bands, iso-lines, interactive section planes, line probes, and SI-consistent derived field expressions.",
        ),
        (
            "Compare | A/B Wipe & Pareto Front",
            EMERALD_OK,
            "Side-by-side Split or Wipe comparison between Run A and Run B with a zero-locked diverging dT field and interactive Pareto KPI design ledger.",
        ),
    ];

    for (title, accent, body) in panels {
        egui::Frame::new()
            .fill(t.elevated)
            .stroke(Stroke::new(1.0_f32, t.hairline))
            .corner_radius(CornerRadius::same(2))
            .inner_margin(egui::Margin::symmetric(8, 6))
            .show(ui, |ui| {
                ui.label(RichText::new(title).strong().size(11.5).color(accent));
                ui.label(RichText::new(body).size(10.5).color(t.text_primary));
            });
        ui.add_space(4.0);
    }
}

fn draw_ansys_map_tab(ui: &mut egui::Ui) {
    let t = current_tokens(ui.ctx());
    let mappings = [
        (
            "Viscous Model (k-omega SST / k-epsilon)",
            "Viscous",
            "Right-click patch/block -> Turbulence Constants",
        ),
        (
            "Energy / Thermal Wall BC / Shell Conduction / Solidification",
            "Energy",
            "Right-click patch -> Assign Thermal BC / Shell",
        ),
        (
            "Radiation (DO / P1 / S2S) + Solar Load",
            "Radiation",
            "Block Stack -> Radiation (fvDOM S8)",
        ),
        (
            "Multiphase (VOF / Eulerian / Mixture)",
            "Multiphase",
            "Ctrl+K -> Add Multiphase block",
        ),
        (
            "Species Transport & Reactions",
            "Species",
            "Block Stack -> Species Chemistry (Arrhenius)",
        ),
        (
            "Discrete Phase Model (DPM / Rosin-Rammler)",
            "DPM",
            "Outliner -> 3D Gizmos -> DPM Spray Cone",
        ),
        (
            "Battery MSMD / Thermal Runaway",
            "Battery",
            "Ctrl+K -> Add Battery block",
        ),
        (
            "Acoustics (FW-H / Broadband)",
            "Acoustics",
            "Outliner -> 3D Gizmos -> FW-H Mic Array",
        ),
        (
            "Eulerian Wall Film (EWF)",
            "EWF",
            "Ctrl+K -> Add EWF block",
        ),
        (
            "Porous Media / Heat Exchanger (HEX)",
            "Porous / HEX",
            "Outliner -> 3D Gizmos -> Porous Zone",
        ),
        (
            "Structural / Thermal Stress (FSI)",
            "Structural",
            "Ctrl+K -> Add Structural block",
        ),
        (
            "Electric Potential / Joule Heating",
            "Potential",
            "Ctrl+K -> Add Potential block",
        ),
        (
            "Virtual Blade Model (VBM / MRF)",
            "VBM / MRF",
            "Outliner -> 3D Gizmos -> MRF Rotating Zone",
        ),
        (
            "Fiber / Anisotropic Orientation",
            "Fiber",
            "Ctrl+K -> Add Fiber block",
        ),
    ];

    egui::Grid::new("howto_ansys_map_grid")
        .num_columns(3)
        .striped(true)
        .spacing([14.0, 5.0])
        .show(ui, |ui| {
            ui.label(
                RichText::new("Ansys Fluent Dialog")
                    .strong()
                    .size(10.5)
                    .color(t.text_muted),
            );
            ui.label(
                RichText::new("CFDSolver Module")
                    .strong()
                    .size(10.5)
                    .color(t.text_muted),
            );
            ui.label(
                RichText::new("Access Path")
                    .strong()
                    .size(10.5)
                    .color(t.text_muted),
            );
            ui.end_row();

            for (ansys, module, path) in mappings {
                ui.label(RichText::new(ansys).size(10.0).color(t.text_primary));
                ui.label(
                    RichText::new(module)
                        .monospace()
                        .size(10.0)
                        .color(AMBER_GOLD),
                );
                ui.label(RichText::new(path).size(10.0).color(t.text_muted));
                ui.end_row();
            }
        });
}
