//! Reference-faithful Blender/nTop top workflow bar:
//! Left: Hex brand mark + compact File/View menus (with T1-T6 live theme switcher);
//! Center: truly centered workflow tabs with measured width & 2px themed underline;
//! Right: Active job pill + primary themed `Run Solver` CTA + status / Reconnect.

use egui::{Color32, CornerRadius, FontId, Pos2, Rect, RichText, Shape, Stroke};

use crate::state::{BackendStatus, CockpitState, WorkspaceTab};
use crate::ui::display_units::{LengthUnit, PressureUnit, TempUnit};
use crate::ui::theme::{apply_cockpit_theme, current_tokens, matte_toggle, CockpitThemeId};
use crate::ui::toasts::draw_active_job_pill;

#[derive(Debug, Default)]
pub struct TopBarActions {
    pub import_cad_clicked: bool,
    pub open_case_clicked: bool,
    pub open_project_clicked: bool,
    pub save_project_clicked: bool,
    pub export_set_clicked: bool,
    pub import_set_clicked: bool,
    pub export_ip_clicked: bool,
    pub interpolate_ip_clicked: bool,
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
    pub reconnect_clicked: bool,
    pub cancel_job_clicked: bool,
    pub active_theme_changed: Option<CockpitThemeId>,
}

fn draw_hex_brand_mark(painter: &egui::Painter, center: Pos2, accent: Color32, fg: Color32) {
    let r = 7.2_f32;
    let pts: Vec<Pos2> = (0..6)
        .map(|i| {
            let a = std::f32::consts::FRAC_PI_3 * (i as f32) - std::f32::consts::FRAC_PI_6;
            Pos2::new(center.x + r * a.cos(), center.y + r * a.sin())
        })
        .collect();
    painter.add(Shape::convex_polygon(pts.clone(), accent, Stroke::new(1.0_f32, fg.gamma_multiply(0.35_f32))));
    let inner: Vec<Pos2> = (0..3)
        .map(|i| {
            let a = (2.0_f32 * std::f32::consts::FRAC_PI_3) * (i as f32) - std::f32::consts::FRAC_PI_2;
            Pos2::new(center.x + 3.2_f32 * a.cos(), center.y + 3.2_f32 * a.sin())
        })
        .collect();
    painter.add(Shape::convex_polygon(inner, fg, Stroke::NONE));
}

pub fn draw_top_bar(ctx: &egui::Context, state: &mut CockpitState) -> TopBarActions {
    let mut actions = TopBarActions::default();
    let t = current_tokens(ctx);

    egui::TopBottomPanel::top("cfd_top_bar")
        .exact_height(34.0)
        .frame(
            egui::Frame::new()
                .fill(t.canvas)
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .inner_margin(egui::Margin::symmetric(10, 4)),
        )
        .show(ctx, |ui| {
            let full_rect = ui.max_rect();
            let narrow = full_rect.width() < 1160.0_f32;

            ui.horizontal_centered(|ui| {
                if narrow {
                    ui.spacing_mut().item_spacing.x = 3.0_f32;
                    ui.spacing_mut().button_padding.x = 4.5_f32;
                }
                // Left zone: Hex brand mark + CFDSolver + version + File/View menus
                let (mark_rect, _) = ui.allocate_exact_size(egui::vec2(16.0, 16.0), egui::Sense::hover());
                draw_hex_brand_mark(ui.painter(), mark_rect.center(), t.primary_cta, t.primary_cta_fg);
                ui.label(RichText::new("CFDSolver").strong().size(13.0).color(t.text_primary));
                let ver_text = if state.backend.schema_version.is_empty() {
                    "v0.3".to_string()
                } else {
                    format!("v{}", state.backend.schema_version)
                };
                egui::Frame::new()
                    .fill(t.active_pill)
                    .stroke(Stroke::new(1.0_f32, t.hairline))
                    .corner_radius(CornerRadius::same(2))
                    .inner_margin(egui::Margin::symmetric(4, 1))
                    .show(ui, |ui| {
                        ui.label(RichText::new(ver_text).monospace().size(9.5).color(t.text_muted));
                    });
                ui.add_space(4.0);

                ui.menu_button(RichText::new("File").size(11.5).color(t.text_muted), |ui| {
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
                    ui.menu_button("Setup (.set) & Warm-Start (.ip)", |ui| {
                        if ui.button("Export Setup (.set)...").clicked() {
                            actions.export_set_clicked = true;
                            ui.close_menu();
                        }
                        if ui.button("Import Setup (.set)...").clicked() {
                            actions.import_set_clicked = true;
                            ui.close_menu();
                        }
                        ui.separator();
                        if ui.button("Export Warm-Start (.ip)...").clicked() {
                            actions.export_ip_clicked = true;
                            ui.close_menu();
                        }
                        if ui.button("Interpolate Fields (.ip)...").clicked() {
                            actions.interpolate_ip_clicked = true;
                            ui.close_menu();
                        }
                    });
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
                    ui.label(RichText::new("Import Source Unit").size(10.5).color(t.text_muted));
                    for u in ["mm", "m", "cm", "in"] {
                        if ui.selectable_label(state.import_unit == u, format!("Unit: {u}")).clicked() {
                            state.import_unit = u.to_string();
                            ui.close_menu();
                        }
                    }
                });

                ui.menu_button(RichText::new("View").size(11.5).color(t.text_muted), |ui| {
                    ui.checkbox(&mut state.show_right_panel, "Scene Outliner");
                    ui.checkbox(&mut state.show_graph_drawer, "Multiphysics Coupling Graph");
                    ui.checkbox(&mut state.show_log_drawer, "Backend IPC Log");
                    if ui.checkbox(&mut state.zen_mode, "Zen Inspect (Shift+Space)").changed() {
                        state.viewport_dirty = true;
                    }
                    ui.separator();
                    ui.menu_button("Theme", |ui| {
                        for theme in CockpitThemeId::ALL {
                            let active = state.ui_theme == theme;
                            let resp = ui.horizontal(|ui| {
                                ui.spacing_mut().item_spacing.x = 3.0;
                                for c in theme.triad_colors() {
                                    let (sw, _) = ui.allocate_exact_size(egui::vec2(9.0, 9.0), egui::Sense::hover());
                                    ui.painter().rect_filled(sw, CornerRadius::same(1), c);
                                    ui.painter().rect_stroke(sw, CornerRadius::same(1), Stroke::new(0.8_f32, t.hairline), egui::StrokeKind::Inside);
                                }
                                let lbl = if active { format!("{} [x]", theme.label()) } else { theme.label().to_string() };
                                ui.selectable_label(active, lbl)
                            }).inner;
                            if resp.clicked() {
                                state.ui_theme = theme;
                                state.theme_dirty = true;
                                actions.active_theme_changed = Some(theme);
                                apply_cockpit_theme(ctx, theme);
                                ui.close_menu();
                            }
                        }
                    });
                    ui.menu_button("Display Units", |ui| {
                        ui.label(RichText::new("Temperature").size(10.0).color(t.text_muted));
                        for u in TempUnit::ALL {
                            if ui.selectable_label(state.backend.display_units.temp == u, u.label()).clicked() {
                                state.backend.display_units.temp = u;
                            }
                        }
                        ui.separator();
                        ui.label(RichText::new("Pressure").size(10.0).color(t.text_muted));
                        for u in PressureUnit::ALL {
                            if ui.selectable_label(state.backend.display_units.pressure == u, u.label()).clicked() {
                                state.backend.display_units.pressure = u;
                            }
                        }
                        ui.separator();
                        ui.label(RichText::new("Length").size(10.0).color(t.text_muted));
                        for u in LengthUnit::ALL {
                            if ui.selectable_label(state.backend.display_units.length == u, u.label()).clicked() {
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

                if matte_toggle(ui, state.howto_open, "? How-To").clicked() {
                    state.howto_open = !state.howto_open;
                }

                // Right zone: Run Solver CTA + Active Job pill + status / Reconnect
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    match &state.backend_status {
                        BackendStatus::Ready(_) => {
                            ui.label(RichText::new("Ready").size(11.0).color(t.ok_col));
                            let (dot_rect, _) = ui.allocate_exact_size(egui::vec2(8.0, 8.0), egui::Sense::hover());
                            ui.painter().circle_filled(dot_rect.center(), 3.5, t.ok_col);
                        }
                        BackendStatus::Connecting => {
                            ui.label(RichText::new("Connecting").size(11.0).color(t.warn_col));
                            let (dot_rect, _) = ui.allocate_exact_size(egui::vec2(8.0, 8.0), egui::Sense::hover());
                            ui.painter().circle_filled(dot_rect.center(), 3.5, t.warn_col);
                        }
                        BackendStatus::Error(err) => {
                            if ui
                                .add(
                                    egui::Button::new(RichText::new("Reconnect").size(10.0).color(t.err_col))
                                        .fill(t.active_pill)
                                        .stroke(Stroke::new(1.0_f32, t.err_col.gamma_multiply(0.7_f32)))
                                        .corner_radius(CornerRadius::same(2)),
                                )
                                .on_hover_text(format!("Backend offline: {err}. Click to reconnect."))
                                .clicked()
                            {
                                actions.reconnect_clicked = true;
                            }
                            let (dot_rect, _) = ui.allocate_exact_size(egui::vec2(8.0, 8.0), egui::Sense::hover());
                            ui.painter().circle_filled(dot_rect.center(), 3.5, t.err_col);
                        }
                    }

                    let job_label = if state.backend.active_solver_job_id.is_some() {
                        Some("Solver Job")
                    } else if state.backend.active_opt_job_id.is_some() {
                        Some("Opt Job")
                    } else {
                        None
                    };
                    if let Some(lbl) = job_label {
                        ui.add_space(4.0);
                        if draw_active_job_pill(ui, lbl, true) {
                            actions.cancel_job_clicked = true;
                        }
                    }

                    ui.add_space(6.0);
                    let run_btn = egui::Button::new(
                        RichText::new("Run Solver").strong().size(11.5).color(t.primary_cta_fg),
                    )
                    .fill(t.primary_cta)
                    .stroke(Stroke::NONE)
                    .corner_radius(CornerRadius::same(2));
                    if ui.add(run_btn).on_hover_text("Start coupled solver (Solve tab)").clicked() {
                        actions.run_solver_clicked = true;
                    }
                });
            });

            // Truly centered workflow tabs strip clamped strictly between left and right zones.
            let tab_font = FontId::proportional(if narrow { 11.0_f32 } else { 11.5_f32 });
            let btn_pad_x = if narrow { 4.5_f32 } else { 7.0_f32 };
            let h_pad = btn_pad_x * 2.0_f32 + 1.0_f32;
            let gap = if narrow { 1.0_f32 } else { 2.0_f32 };
            let mut total_tabs_w = 0.0_f32;
            for (i, tab) in WorkspaceTab::ALL.iter().enumerate() {
                let lbl = if narrow && *tab == WorkspaceTab::ParamOpt {
                    "Param"
                } else {
                    tab.label()
                };
                let g = ui.painter().layout_no_wrap(lbl.to_string(), tab_font.clone(), t.text_primary);
                total_tabs_w += g.size().x + h_pad + if i > 0 { gap } else { 0.0 };
            }
            let min_x = full_rect.left() + 260.0_f32;
            let max_x = (full_rect.right() - 210.0_f32).max(min_x + 40.0_f32);
            let avail_w = (max_x - min_x).max(40.0_f32);
            let strip_w = total_tabs_w.ceil().min(avail_w);
            let clamped_left = (full_rect.center().x - strip_w * 0.5_f32)
                .clamp(min_x, (max_x - strip_w).max(min_x));
            let tabs_rect = Rect::from_min_size(
                Pos2::new(clamped_left, full_rect.top()),
                egui::vec2(strip_w, full_rect.height()),
            );
            ui.allocate_new_ui(egui::UiBuilder::new().max_rect(tabs_rect), |ui| {
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    ui.spacing_mut().item_spacing.x = gap;
                    ui.spacing_mut().button_padding.x = btn_pad_x;
                    for (i, tab) in WorkspaceTab::ALL.iter().enumerate() {
                        let active = state.tab == *tab;
                        let fill = if active { t.active_pill } else { Color32::TRANSPARENT };
                        let lbl = if narrow && *tab == WorkspaceTab::ParamOpt {
                            "Param"
                        } else {
                            tab.label()
                        };
                        let txt = RichText::new(lbl).font(tab_font.clone()).color(if active {
                            t.text_primary
                        } else {
                            t.text_muted
                        });
                        let resp = ui
                            .add(
                                egui::Button::new(txt)
                                    .fill(fill)
                                    .stroke(Stroke::NONE)
                                    .corner_radius(CornerRadius::same(2)),
                            )
                            .on_hover_text(format!("{} (Alt+{})", tab.label(), i + 1));
                        if active {
                            let r = resp.rect;
                            ui.painter().line_segment(
                                [
                                    egui::pos2(r.left() + 2.0, r.bottom() + 1.0),
                                    egui::pos2(r.right() - 2.0, r.bottom() + 1.0),
                                ],
                                Stroke::new(2.0_f32, t.tab_underline),
                            );
                        }
                        if resp.clicked() {
                            state.set_tab(*tab);
                        }
                    }
                });
            });
        });

    actions
}

/// Compact 28px contextual action ribbon rendered on `WorkspaceTab::Setup`.
pub fn draw_setup_context_ribbon(ctx: &egui::Context, state: &mut CockpitState) -> TopBarActions {
    let mut actions = TopBarActions::default();
    if state.zen_mode || state.tab != WorkspaceTab::Setup {
        return actions;
    }
    let t = current_tokens(ctx);
    egui::TopBottomPanel::top("cfd_setup_context_ribbon")
        .exact_height(28.0)
        .frame(
            egui::Frame::new()
                .fill(t.panel)
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .inner_margin(egui::Margin::symmetric(8, 2)),
        )
        .show(ctx, |ui| {
            ui.horizontal_centered(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0_f32;
                let btn = |ui: &mut egui::Ui, lbl: &str| {
                    ui.add(
                        egui::Button::new(RichText::new(lbl).size(10.5_f32).color(t.text_primary))
                            .fill(t.elevated)
                            .stroke(Stroke::new(1.0_f32, t.hairline))
                            .corner_radius(CornerRadius::same(2)),
                    )
                };
                if btn(ui, "Import CAD").clicked() { actions.import_cad_clicked = true; }
                if btn(ui, "Mesh").clicked() {
                    state.setup_tree.selected = crate::state::setup_tree::TreeNodeId::MeshGlobal;
                    state.setup_tree.details_collapsed = false;
                }
                if btn(ui, "Models").clicked() {
                    state.setup_tree.selected = crate::state::setup_tree::TreeNodeId::Model("Viscous".into());
                    state.setup_tree.details_collapsed = false;
                }
                if btn(ui, "Material Studio").clicked() { actions.material_editor_clicked = true; }
                if btn(ui, "Init").clicked() {
                    state.setup_tree.selected = crate::state::setup_tree::TreeNodeId::SolInit;
                    state.setup_tree.details_collapsed = false;
                }
                if btn(ui, "Validate").clicked() { actions.validate_case_clicked = true; }
                if btn(ui, "Generate").clicked() { actions.generate_case_clicked = true; }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if state.setup_tree.tree_collapsed && btn(ui, "Show Tree").clicked() {
                        state.setup_tree.tree_collapsed = false;
                    }
                    let n_p = state.setup_tree.param_bindings.len();
                    if n_p > 0 {
                        ui.label(RichText::new(format!("[P] {n_p} bound")).monospace().size(9.5_f32).color(t.info_col));
                    }
                    let status = if state.surface.open_edge_count == 0 {
                        ("Watertight OK", t.ok_col)
                    } else {
                        ("Open Edges", t.warn_col)
                    };
                    ui.label(RichText::new(status.0).monospace().size(9.5_f32).color(status.1));
                });
            });
        });
    actions
}
