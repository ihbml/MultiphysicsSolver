//! Reference-faithful Blender/nTop top workflow bar:
//! Left: Brand + compact File/View menus; Center: truly centered workflow tabs with 2px #004AFD underline;
//! Right: Primary Electric Blue `▶ Run Solver` CTA + subtle status dot.

use egui::{Color32, CornerRadius, RichText, Stroke};

use crate::state::{BackendStatus, CockpitState, WorkspaceTab};
use crate::ui::display_units::{LengthUnit, PressureUnit, TempUnit};
use crate::ui::theme::{
    ACTIVE_PILL, AMBER_GOLD, CRIMSON_RED, ELECTRIC_BLUE, EMERALD_OK, HAIRLINE, OBSIDIAN,
    TEXT_MUTED, TEXT_PRIMARY,
};

#[derive(Debug, Default)]
pub struct TopBarActions {
    pub import_cad_clicked: bool,
    pub open_case_clicked: bool,
    pub open_project_clicked: bool,
    pub save_project_clicked: bool,
    pub validate_case_clicked: bool,
    pub generate_case_clicked: bool,
    pub sync_patches_clicked: bool,
    pub material_editor_clicked: bool,
    pub export_png_clicked: bool,
    pub export_report_html_clicked: bool,
    pub export_probe_csv_clicked: bool,
    pub load_sample_cad: Option<std::path::PathBuf>,
    pub reset_demo_blade_clicked: bool,
    pub reset_all_clicked: bool,
    pub run_solver_clicked: bool,
}

pub fn draw_top_bar(ctx: &egui::Context, state: &mut CockpitState) -> TopBarActions {
    let mut actions = TopBarActions::default();

    egui::TopBottomPanel::top("cfd_top_bar")
        .exact_height(34.0)
        .frame(
            egui::Frame::new()
                .fill(OBSIDIAN)
                .stroke(Stroke::new(1.0_f32, HAIRLINE))
                .inner_margin(egui::Margin::symmetric(10, 4)),
        )
        .show(ctx, |ui| {
            let full_rect = ui.max_rect();

            ui.horizontal_centered(|ui| {
                // Left zone: Brand + File/View menus (keeps workflow tabs cleanly centered)
                ui.label(
                    RichText::new("CFDSolver")
                        .strong()
                        .size(13.0)
                        .color(TEXT_PRIMARY),
                );
                ui.label(RichText::new("v0.1").monospace().size(10.0).color(TEXT_MUTED));
                ui.add_space(6.0);

                ui.menu_button(RichText::new("File").size(11.5).color(TEXT_MUTED), |ui| {
                    if ui.button("Import CAD (.step / .stl / .obj / .prt)...").clicked() {
                        actions.import_cad_clicked = true;
                        ui.close_menu();
                    }
                    ui.menu_button("Load Sample CAD", |ui| {
                        for (lbl, rel) in [
                            ("BladeRev1CFD.prt (Siemens NX JT - Live Parser)", "resources/CADTestSamples/ComplexGeometryExample/BladeRev1CFD.prt"),
                            ("BladeRev1CFD.obj (Watertight CFD, 61k tris)", "resources/CADTestSamples/ComplexGeometryExample/BladeRev1CFD.obj"),
                            ("BladeFullRev1CFD.stp (STEP B-Rep)", "resources/CADTestSamples/ComplexGeometryExample/BladeFullRev1CFD.stp"),
                        ] {
                            if ui.button(lbl).clicked() {
                                actions.load_sample_cad = Some(std::path::PathBuf::from(rel));
                                ui.close_menu();
                            }
                        }
                        ui.separator();
                        if ui.button("Reset to Built-in Demo Blade").clicked() {
                            actions.reset_demo_blade_clicked = true;
                            ui.close_menu();
                        }
                    });
                    if ui.button("Open OpenFOAM Case Folder...").clicked() {
                        actions.open_case_clicked = true;
                        ui.close_menu();
                    }
                    if ui.button("Open project.toml...").clicked() {
                        actions.open_project_clicked = true;
                        ui.close_menu();
                    }
                    if ui.button("Save project.toml...").clicked() {
                        actions.save_project_clicked = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("Validate Case").clicked() {
                        actions.validate_case_clicked = true;
                        ui.close_menu();
                    }
                    if ui.button("Generate OpenFOAM Case").clicked() {
                        actions.generate_case_clicked = true;
                        ui.close_menu();
                    }
                    if ui.button("Sync Patches to Backend").clicked() {
                        actions.sync_patches_clicked = true;
                        ui.close_menu();
                    }
                    if ui.button("Custom Material Editor...").clicked() {
                        actions.material_editor_clicked = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("Export Viewport PNG...").clicked() {
                        actions.export_png_clicked = true;
                        ui.close_menu();
                    }
                    if ui.button("Export Engineering Report (.html)...").clicked() {
                        actions.export_report_html_clicked = true;
                        ui.close_menu();
                    }
                    if ui.button("Export Active Probe (.csv)...").clicked() {
                        actions.export_probe_csv_clicked = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("Reset All Settings to Defaults").clicked() {
                        actions.reset_all_clicked = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    ui.label(RichText::new("Import Source Unit").size(10.5).color(TEXT_MUTED));
                    for u in ["mm", "m", "cm", "in"] {
                        if ui
                            .selectable_label(state.import_unit == u, format!("Unit: {u}"))
                            .clicked()
                        {
                            state.import_unit = u.to_string();
                            ui.close_menu();
                        }
                    }
                });

                ui.menu_button(RichText::new("View").size(11.5).color(TEXT_MUTED), |ui| {
                    ui.checkbox(&mut state.show_right_panel, "Scene Outliner");
                    ui.checkbox(&mut state.show_graph_drawer, "Multiphysics Coupling Graph");
                    ui.checkbox(&mut state.show_log_drawer, "Backend IPC Log");
                    if ui.checkbox(&mut state.zen_mode, "Zen Inspect (Shift+Space)").changed() {
                        state.viewport_dirty = true;
                    }
                    ui.separator();
                    ui.menu_button("Display Units", |ui| {
                        ui.label(RichText::new("Temperature").size(10.0).color(TEXT_MUTED));
                        for u in TempUnit::ALL {
                            if ui
                                .selectable_label(state.backend.display_units.temp == u, u.label())
                                .clicked()
                            {
                                state.backend.display_units.temp = u;
                            }
                        }
                        ui.separator();
                        ui.label(RichText::new("Pressure").size(10.0).color(TEXT_MUTED));
                        for u in PressureUnit::ALL {
                            if ui
                                .selectable_label(state.backend.display_units.pressure == u, u.label())
                                .clicked()
                            {
                                state.backend.display_units.pressure = u;
                            }
                        }
                        ui.separator();
                        ui.label(RichText::new("Length").size(10.0).color(TEXT_MUTED));
                        for u in LengthUnit::ALL {
                            if ui
                                .selectable_label(state.backend.display_units.length == u, u.label())
                                .clicked()
                            {
                                state.backend.display_units.length = u;
                            }
                        }
                    });
                    ui.separator();
                    if ui.button("How-To & Shortcuts (F1)").clicked() {
                        state.howto_open = !state.howto_open;
                        ui.close_menu();
                    }
                });

                if crate::ui::theme::matte_toggle(ui, state.howto_open, "? How-To").clicked() {
                    state.howto_open = !state.howto_open;
                }

                // Right zone: Primary Run Solver CTA + status dot
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let (dot_col, label) = match &state.backend_status {
                        BackendStatus::Ready(_) => (EMERALD_OK, "Ready"),
                        BackendStatus::Connecting => (AMBER_GOLD, "Connecting"),
                        BackendStatus::Error(_) => (CRIMSON_RED, "Offline"),
                    };
                    ui.label(RichText::new(label).size(11.0).color(dot_col));
                    if !state.backend.schema_version.is_empty() {
                        ui.add_space(4.0);
                        egui::Frame::new()
                            .fill(ACTIVE_PILL)
                            .stroke(Stroke::new(1.0_f32, HAIRLINE))
                            .corner_radius(CornerRadius::same(2))
                            .inner_margin(egui::Margin::symmetric(4, 1))
                            .show(ui, |ui| {
                                ui.label(
                                    RichText::new(format!("v{}", state.backend.schema_version))
                                        .monospace()
                                        .size(9.5)
                                        .color(TEXT_MUTED),
                                );
                            });
                    }
                    let (dot_rect, _) =
                        ui.allocate_exact_size(egui::vec2(8.0, 8.0), egui::Sense::hover());
                    ui.painter()
                        .circle_filled(dot_rect.center(), 3.5, dot_col);
                    ui.add_space(6.0);

                    let run_btn = egui::Button::new(
                        RichText::new("▶ Run Solver").strong().size(11.5).color(Color32::WHITE),
                    )
                    .fill(ELECTRIC_BLUE)
                    .stroke(Stroke::NONE)
                    .corner_radius(CornerRadius::same(2));
                    if ui.add(run_btn).clicked() {
                        actions.run_solver_clicked = true;
                    }
                });
            });

            // Truly centered workflow tabs strip (independent of left/right widths!)
            let tabs_w = 450.0_f32;
            let tabs_rect = egui::Rect::from_center_size(
                full_rect.center(),
                egui::vec2(tabs_w, full_rect.height()),
            );
            ui.allocate_new_ui(egui::UiBuilder::new().max_rect(tabs_rect), |ui| {
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    ui.spacing_mut().item_spacing.x = 2.0;
                    for tab in WorkspaceTab::ALL {
                        let active = state.tab == tab;
                        let fill = if active { ACTIVE_PILL } else { Color32::TRANSPARENT };
                        let txt = RichText::new(tab.label()).size(11.5).color(if active {
                            TEXT_PRIMARY
                        } else {
                            TEXT_MUTED
                        });
                        let resp = ui.add(
                            egui::Button::new(txt)
                                .fill(fill)
                                .stroke(Stroke::NONE)
                                .corner_radius(CornerRadius::same(2)),
                        );
                        if active {
                            let r = resp.rect;
                            ui.painter().line_segment(
                                [
                                    egui::pos2(r.left() + 2.0, r.bottom() + 1.0),
                                    egui::pos2(r.right() - 2.0, r.bottom() + 1.0),
                                ],
                                Stroke::new(2.0_f32, ELECTRIC_BLUE),
                            );
                        }
                        if resp.clicked() {
                            state.set_tab(tab);
                        }
                    }
                });
            });
        });

    actions
}
