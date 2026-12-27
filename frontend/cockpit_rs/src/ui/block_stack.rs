//! Authentic compact nTop-style left block stack:
//! - Clear pipeline subtitle & role badges (`FLOW`, `CHT`, `RAD`, `CHEM`)
//! - Vector disclosure chevrons (`>` / `v` painted cleanly, zero tofu glyphs)
//! - Clicking a physics block expands it AND focuses the matching node in the Coupling Graph
//! - Offline default editable parameters so every card is immediately inspectable
//! - On the `Post` tab, delegates cleanly to `draw_post_operator_stack`

use egui::{Color32, CornerRadius, Pos2, RichText, Shape, Stroke};

use crate::ipc::ModuleSchema;
use crate::state::backend_session::BackendAction;
use crate::state::physics_catalog;
use crate::state::workflow_graph::GraphSelection;
use crate::state::{CockpitState, ParamValue, WorkspaceTab};
use crate::ui::post_drawer::draw_post_operator_stack;
use crate::ui::theme::{
    category_stripe_color, current_tokens, ACID_LIME, ELECTRIC_BLUE, ELECTRIC_BLUE_TINT, ROSE_RED,
    VIBRANT_PINK,
};

pub fn draw_block_stack(ctx: &egui::Context, state: &mut CockpitState) {
    if state.zen_mode || state.tab == WorkspaceTab::Solve {
        return;
    }
    let t = current_tokens(ctx);

    egui::SidePanel::left("cfd_block_stack")
        .resizable(true)
        .default_width(288.0)
        .width_range(240.0..=370.0)
        .frame(
            egui::Frame::new()
                .fill(t.panel)
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .inner_margin(egui::Margin::same(8)),
        )
        .show(ctx, |ui| {
            if state.tab == WorkspaceTab::Post {
                draw_post_operator_stack(ui, state);
                return;
            }

            let show_core_blocks = state.tab != WorkspaceTab::Physics;
            let total_active = state.active_blocks.len() + if show_core_blocks { 2 } else { 0 };
            ui.horizontal(|ui| {
                let heading = if state.tab == WorkspaceTab::Physics {
                    "Active Physics Pipeline"
                } else {
                    "Simulation Setup"
                };
                ui.label(RichText::new(heading).strong().size(12.5).color(t.text_primary));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    ui.label(
                        RichText::new(format!("{total_active} active"))
                            .monospace()
                            .size(10.0)
                            .color(t.text_muted),
                    );
                });
            });
            ui.label(
                RichText::new("Ordered recipe: CAD -> Mesh -> Physics -> BCs (click to edit)")
                    .size(9.5)
                    .color(t.text_muted),
            );
            ui.add_space(4.0);

            let add_btn = egui::Button::new(
                RichText::new("+ Add Physics Block (Ctrl+K)")
                    .size(11.0)
                    .color(t.text_primary),
            )
            .min_size(egui::vec2(ui.available_width(), 24.0))
            .fill(t.elevated);
            if ui.add(add_btn).clicked() {
                state.command_palette_open = true;
                state.command_palette_query.clear();
            }
            ui.add_space(6.0);

            egui::ScrollArea::vertical().show(ui, |ui| {
                let mut changed = false;
                if show_core_blocks {
                    let tab_key = state.tab as u8;
                    let geo_exp_id = ui.id().with(("blk_01_geo_expanded", tab_key));
                    let mut geo_expanded = ui.data_mut(|d| {
                        *d.get_temp_mut_or(geo_exp_id, state.tab == WorkspaceTab::CadDomain)
                    });

                    draw_striped_card(ui, ELECTRIC_BLUE, |ui| {
                        ui.horizontal(|ui| {
                            let (chev_r, chev_resp) = ui.allocate_exact_size(
                                egui::vec2(10.0, 14.0),
                                egui::Sense::click(),
                            );
                            paint_chevron(ui.painter(), chev_r.center(), geo_expanded, t.text_muted);
                            let hdr_resp = ui.add(
                                egui::Label::new(
                                    RichText::new("01 Geometry").strong().size(11.5).color(t.text_primary),
                                )
                                .sense(egui::Sense::click()),
                            );
                            if chev_resp.clicked() || hdr_resp.clicked() { geo_expanded = !geo_expanded; }
                            hdr_resp.context_menu(|ui| {
                                if ui.button("Import CAD...").clicked() {
                                    state.import_cad_requested = true;
                                    ui.close_menu();
                                }
                            });
                            ui.with_layout(
                                egui::Layout::right_to_left(egui::Align::Center),
                                |ui| {
                                    let (badge_col, badge_txt) =
                                        if state.surface.open_edge_count == 0 {
                                            (t.ok_col, "Watertight OK")
                                        } else {
                                            (t.err_col, "Open Edges!")
                                        };
                                    ui.label(
                                        RichText::new(badge_txt)
                                            .monospace()
                                            .size(9.5)
                                            .color(badge_col),
                                    );
                                },
                            );
                        });
                        ui.add(
                            egui::Label::new(
                                RichText::new(&state.surface.name)
                                    .size(10.5)
                                    .color(t.text_primary),
                            )
                            .truncate(),
                        )
                        .on_hover_text(&state.surface.name);
                        ui.label(
                            RichText::new(format!(
                                "{} verts · {} tris · {} patches",
                                state.surface.vertex_count(),
                                state.surface.triangle_count(),
                                state.patches.len()
                            ))
                            .monospace()
                            .size(9.5)
                            .color(t.text_muted),
                        );

                        if geo_expanded {
                            ui.add_space(4.0);
                            ui.horizontal(|ui| {
                                ui.label(
                                    RichText::new("Import Unit").size(10.0).color(t.text_muted),
                                );
                                ui.with_layout(
                                    egui::Layout::right_to_left(egui::Align::Center),
                                    |ui| {
                                        ui.label(
                                            RichText::new(&state.import_unit)
                                                .monospace()
                                                .size(10.0)
                                                .color(t.text_primary),
                                        );
                                    },
                                );
                            });
                            ui.add_space(2.0);
                            ui.horizontal(|ui| {
                                let w = (ui.available_width() - 4.0) * 0.5;
                                if ui.add(egui::Button::new(RichText::new("Import CAD...").size(10.0).color(t.text_primary)).min_size(egui::vec2(w, 22.0)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline))).clicked() {
                                    state.import_cad_requested = true;
                                }
                                if ui.add(egui::Button::new(RichText::new("GLOBE Preview").size(10.0).color(t.text_primary)).min_size(egui::vec2(w, 22.0)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, ELECTRIC_BLUE))).clicked() {
                                    state.backend.push_action(BackendAction::PreviewGlobe);
                                }
                            });
                            if let Some(gp) = &state.backend.last_globe_preview {
                                ui.label(RichText::new(format!("Cl {:+.3} | Cd {:.4} | Re {:.2e}", gp.cl_est, gp.cd_p_est + gp.cd_f_est, gp.reynolds_num)).monospace().size(9.0).color(t.ok_col));
                            }
                        }
                    });
                    ui.data_mut(|d| d.insert_temp(geo_exp_id, geo_expanded));
                    ui.add_space(5.0);

                    let mesh_exp_id = ui.id().with(("blk_02_mesh_expanded", tab_key));
                    let mut mesh_expanded = ui.data_mut(|d| {
                        *d.get_temp_mut_or(mesh_exp_id, state.tab == WorkspaceTab::Meshing)
                    });
                    let yplus_tmp_id = ui.id().with("blk_02_target_y_plus");
                    let linked_yplus = state.active_blocks.iter().find_map(|b| {
                        if b.module_id == "Viscous" {
                            if let Some(ParamValue::Float(v)) = b.values.get("target_y_plus") {
                                return Some(*v);
                            }
                        }
                        None
                    });
                    let mut target_y_plus = linked_yplus.unwrap_or_else(|| {
                        ui.data_mut(|d| *d.get_temp_mut_or(yplus_tmp_id, 0.9_f64))
                    });

                    draw_striped_card(ui, ACID_LIME, |ui| {
                        ui.horizontal(|ui| {
                            ui.with_layout(
                                egui::Layout::right_to_left(egui::Align::Center),
                                |ui| {
                                    ui.label(
                                        RichText::new(format!("rev {}", state.revisions.mesh()))
                                            .monospace()
                                            .size(9.5)
                                            .color(t.text_muted),
                                    );
                                    ui.with_layout(
                                        egui::Layout::left_to_right(egui::Align::Center),
                                        |ui| {
                                            let (chev_r, chev_resp) = ui.allocate_exact_size(
                                                egui::vec2(10.0, 14.0),
                                                egui::Sense::click(),
                                            );
                                            paint_chevron(
                                                ui.painter(),
                                                chev_r.center(),
                                                mesh_expanded,
                                                t.text_muted,
                                            );
                                            let hdr_resp = ui
                                                .add(
                                                    egui::Label::new(
                                                        RichText::new(
                                                            "02 Mesh · Octree HexCore + BL",
                                                        )
                                                        .strong()
                                                        .size(11.0)
                                                        .color(t.text_primary),
                                                    )
                                                    .truncate()
                                                    .sense(egui::Sense::click()),
                                                )
                                                .on_hover_text("02 Mesh · Octree HexCore + BL");
                                            if chev_resp.clicked() || hdr_resp.clicked() {
                                                mesh_expanded = !mesh_expanded;
                                            }
                                        },
                                    );
                                },
                            );
                        });
                        let yp_chip = format!("y+ = {target_y_plus:.2}");
                        draw_chips(ui, &["Strategy C", "16B Morton Octree", yp_chip.as_str()]);

                        if mesh_expanded {
                            ui.add_space(4.0);
                            draw_mesh_drag_row(ui, "Base Cell [mm]", &mut state.backend.mesh_base_cell_mm, 0.05..=200.0, 0.1, 2);
                            ui.horizontal(|ui| {
                                ui.label(RichText::new("Domain").size(10.0).color(t.text_muted));
                                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                    egui::ComboBox::from_id_salt("blk_02_domain_mode").selected_text(state.backend.mesh_domain_mode.clone()).width(122.0).show_ui(ui, |ui| {
                                        for m in ["internal_fluid", "external_fluid", "cht_coupled", "solid_only"] {
                                            ui.selectable_value(&mut state.backend.mesh_domain_mode, m.into(), m);
                                        }
                                    });
                                });
                            });
                            ui.horizontal(|ui| {
                                ui.label(RichText::new("BL Layers").size(10.0).color(t.text_muted));
                                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                    ui.add(egui::DragValue::new(&mut state.backend.bl_layers).range(0..=40).speed(0.25));
                                });
                            });
                            draw_mesh_drag_row(ui, "BL Growth", &mut state.backend.bl_growth_ratio, 1.05..=2.0, 0.01, 2);
                            draw_mesh_drag_row(ui, "1st Layer [um]", &mut state.backend.bl_first_layer_um, 0.1..=5000.0, 0.5, 1);
                            if draw_mesh_drag_row(ui, "Target y+", &mut target_y_plus, 0.05..=300.0, 0.05, 2) {
                                if let Some(visc) = state.active_blocks.iter_mut().find(|b| b.module_id == "Viscous") {
                                    if let Some(ParamValue::Float(v)) = visc.values.get_mut("target_y_plus") { *v = target_y_plus; changed = true; }
                                }
                            }
                            ui.add_space(3.0);
                            ui.horizontal(|ui| {
                                let w = (ui.available_width() - 4.0) * 0.62;
                                if ui.add(egui::Button::new(RichText::new("Generate Mesh").size(10.0).color(t.text_primary)).min_size(egui::vec2(w, 21.0)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, ACID_LIME))).clicked() {
                                    state.backend.push_action(BackendAction::GenerateMesh);
                                }
                                if ui.add(egui::Button::new(RichText::new("Reset").size(10.0).color(t.text_muted)).min_size(egui::vec2(ui.available_width(), 21.0)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline))).clicked() {
                                    state.backend.reset_mesh_defaults();
                                }
                            });
                        }
                    });
                    ui.data_mut(|d| {
                        d.insert_temp(mesh_exp_id, mesh_expanded);
                        d.insert_temp(yplus_tmp_id, target_y_plus);
                    });
                    ui.add_space(5.0);

                    ui.label(
                        RichText::new("03 Physics Modules")
                            .strong()
                            .size(10.0)
                            .color(t.text_muted),
                    );
                    ui.add_space(2.0);
                }

                let schemas: Vec<ModuleSchema> = state.schema_catalog.clone();
                let (mut remove_id, mut select_node, mut open_config) = (None, None, None);
                let mut open_graph = false;

                for block in &mut state.active_blocks {
                    let stripe = category_stripe_color(&block.ui_category);
                    let schema = schemas.iter().find(|s| s.module_id == block.module_id);
                    let chips = block_summary_chips(block);
                    let role = block_role_badge(&block.module_id, t);

                    draw_striped_card(ui, stripe, |ui| {
                        ui.horizontal(|ui| {
                            let (chev_r, chev_resp) = ui.allocate_exact_size(egui::vec2(10.0, 14.0), egui::Sense::click());
                            paint_chevron(ui.painter(), chev_r.center(), block.expanded, t.text_muted);
                            let lbl_resp = ui.add(
                                egui::Label::new(RichText::new(&block.display_name).strong().size(11.0).color(t.text_primary))
                                    .truncate().sense(egui::Sense::click()),
                            );
                            if chev_resp.clicked() || lbl_resp.clicked() {
                                block.expanded = !block.expanded;
                                select_node = Some(format!("mod:{}", block.module_id));
                            }
                            lbl_resp.context_menu(|ui| {
                                if ui.button("Configure All Parameters...").clicked() { open_config = Some(block.module_id.clone()); ui.close_menu(); }
                                if ui.button("Expand / Collapse").clicked() { block.expanded = !block.expanded; ui.close_menu(); }
                                if ui.button("Focus in Coupling Graph").clicked() { select_node = Some(format!("mod:{}", block.module_id)); open_graph = true; ui.close_menu(); }
                                if ui.button("Reset Block Defaults").clicked() { physics_catalog::reset_block_defaults(block); changed = true; ui.close_menu(); }
                                ui.separator();
                                if ui.button("Remove Module").clicked() { remove_id = Some(block.module_id.clone()); ui.close_menu(); }
                            });
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if ui.small_button("×").on_hover_text("Remove module (syncs with Graph)").clicked() {
                                    remove_id = Some(block.module_id.clone());
                                }
                                draw_role_badge(ui, role.0, role.1);
                            });
                        });

                        let chip_refs: Vec<&str> = chips.iter().map(String::as_str).collect();
                        draw_chips(ui, &chip_refs);
                        if !block.expanded { return; }

                        ui.add_space(4.0);
                        let mut total_params = block.values.len();
                        if let Some(sc) = schema {
                            total_params = sc.parameters.len();
                            if !sc.variants.is_empty() {
                                ui.horizontal(|ui| {
                                    ui.label(RichText::new("Model").size(10.0).color(t.text_muted));
                                    let prev = block.variant.clone();
                                    egui::ComboBox::from_id_salt(format!("var_{}", block.module_id))
                                        .selected_text(&block.variant).width(142.0)
                                        .show_ui(ui, |ui| { for v in &sc.variants { ui.selectable_value(&mut block.variant, v.clone(), v); } });
                                    if block.variant != prev { changed = true; }
                                });
                            }
                            let vis_keys: Vec<String> = sc.parameters.iter()
                                .filter(|(k, p)| block.values.contains_key(*k) && p.visible_if.as_ref().is_none_or(|v| v.matches_variant(&block.variant)))
                                .map(|(k, _)| k.clone()).collect();
                            let preferred: &[&str] = match block.module_id.as_str() {
                                "Viscous" => &["turbulence_intensity_pct", "target_y_plus"],
                                "Energy" => &["r_contact_m2kw", "wall_temp_k"],
                                "Radiation" => &["emissivity"],
                                "Species" => &["activation_ea_kj"],
                                _ => &[],
                            };
                            let mut inline_keys: Vec<String> = preferred.iter().filter(|k| vis_keys.iter().any(|vk| vk == *k)).map(|k| (*k).to_string()).collect();
                            for k in vis_keys {
                                if inline_keys.len() >= 4 { break; }
                                if !inline_keys.contains(&k) { inline_keys.push(k); }
                            }
                            for param_key in inline_keys {
                                if let (Some(p_schema), Some(val)) = (sc.parameters.get(&param_key), block.values.get_mut(&param_key)) {
                                    changed |= draw_param_row(ui, &block.module_id, &param_key, &p_schema.label, &p_schema.description, p_schema.display_unit_default.as_deref().or(p_schema.unit_si.as_deref()).unwrap_or(""), p_schema.min, p_schema.max, &p_schema.options, val);
                                }
                            }
                        } else {
                            for (param_key, val) in block.values.iter_mut().take(4) {
                                let (label, unit, min, max) = offline_param_meta(param_key);
                                changed |= draw_param_row(ui, &block.module_id, param_key, &label, "Active solver parameter (synced)", unit, min, max, &[], val);
                            }
                        }
                        ui.add_space(2.0);
                        let cfg_btn = egui::Button::new(RichText::new("Configure (Ansys)...").size(10.0).color(t.text_primary))
                            .min_size(egui::vec2(ui.available_width(), 20.0)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline));
                        if ui.add(cfg_btn).on_hover_text(format!("Edit all {total_params} solver parameters")).clicked() {
                            open_config = Some(block.module_id.clone());
                        }
                    });
                    ui.add_space(5.0);
                }

                // Human-readable Spatial BC Rules summary card (expandable to raw DSL expression)
                let conflicts = state.spatial_rules.overlaps.len();
                let rule_stripe = if conflicts > 0 { t.err_col } else { ELECTRIC_BLUE };
                let bc_exp_id = ui.id().with("bc_rules_show_expr");
                let mut show_expr = ui.data_mut(|d| *d.get_temp_mut_or(bc_exp_id, false));

                draw_striped_card(ui, rule_stripe, |ui| {
                    ui.horizontal(|ui| {
                        let (chev_r, chev_resp) = ui.allocate_exact_size(
                            egui::vec2(10.0, 14.0),
                            egui::Sense::click(),
                        );
                        paint_chevron(ui.painter(), chev_r.center(), show_expr, t.text_muted);
                        let hdr_resp = ui.add(
                            egui::Label::new(
                                RichText::new("04 Boundary Conditions").strong().size(11.0).color(t.text_primary),
                            )
                            .sense(egui::Sense::click()),
                        );
                        if chev_resp.clicked() || hdr_resp.clicked() { show_expr = !show_expr; }
                        hdr_resp.context_menu(|ui| {
                            if ui.button("Cycle 3D Overlays").clicked() {
                                state.overlay_mode = state.overlay_mode.cycle();
                                state.viewport_dirty = true;
                                ui.close_menu();
                            }
                            if ui.button("Test Overlap Conflict").clicked() {
                                state.spatial_rules.add_demo_overlap_conflict();
                                state.face_style_dirty = true;
                                state.previz_dirty = true;
                                state.viewport_dirty = true;
                                state.sync_graph();
                                ui.close_menu();
                            }
                        });
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            let (txt, col) = if conflicts > 0 {
                                (format!("{conflicts} overlap!"), t.err_col)
                            } else {
                                (format!("{} active", state.spatial_rules.rules.len()), t.ok_col)
                            };
                            ui.label(RichText::new(txt).monospace().size(9.5).color(col));
                        });
                    });

                    let rule_chips: Vec<String> = state
                        .spatial_rules
                        .rules
                        .iter()
                        .filter(|r| r.enabled)
                        .map(|r| format!("{}: {}", r.kind.short_tag(), r.name))
                        .collect();
                    let refs: Vec<&str> = rule_chips.iter().map(String::as_str).collect();
                    draw_chips(ui, &refs);

                    if show_expr {
                        ui.add_space(3.0);
                        ui.label(
                            RichText::new("Auto-generated predicates survive CAD re-meshing:")
                                .size(9.0)
                                .color(t.text_muted),
                        );
                        for r in &state.spatial_rules.rules {
                            ui.add(
                                egui::Label::new(
                                    RichText::new(format!("{} -> {}", r.name, r.rhai_preview))
                                        .monospace()
                                        .size(8.8)
                                        .color(t.text_muted),
                                )
                                .wrap_mode(egui::TextWrapMode::Wrap),
                            );
                        }
                    }
                    if conflicts > 0 {
                        ui.label(
                            RichText::new("Overlap faces highlighted in Crimson (#EF233C)")
                                .size(9.5)
                                .color(t.err_col),
                        );
                    }
                });
                ui.data_mut(|d| d.insert_temp(bc_exp_id, show_expr));
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    let bw = (ui.available_width() - 8.0) / 3.0;
                    if ui.add(egui::Button::new(RichText::new("Validate").size(10.0).color(t.text_primary)).min_size(egui::vec2(bw, 22.0)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline))).clicked() {
                        state.backend.push_action(BackendAction::ValidateCase);
                    }
                    if ui.add(egui::Button::new(RichText::new("Generate Case").size(9.5).color(t.text_primary)).min_size(egui::vec2(bw, 22.0)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, ELECTRIC_BLUE))).clicked() {
                        state.backend.push_action(BackendAction::GenerateCase);
                    }
                    if ui.add(egui::Button::new(RichText::new("Reset All").size(10.0).color(t.text_muted)).min_size(egui::vec2(bw, 22.0)).fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.hairline))).clicked() {
                        state.backend.push_action(BackendAction::ResetAllDefaults);
                    }
                });
                if let Some(v) = &state.backend.last_validation {
                    let (msg, col) = if v.is_valid && v.warnings.is_empty() {
                        (format!("Valid | {}", v.selected_solver), t.ok_col)
                    } else if v.is_valid {
                        (format!("Valid | {} ({} warn)", v.selected_solver, v.warnings.len()), t.warn_col)
                    } else {
                        (format!("{} error(s) | {} warn(s)", v.errors.len(), v.warnings.len()), t.err_col)
                    };
                    ui.label(RichText::new(msg).monospace().size(9.5).color(col));
                }

                if let Some(id) = open_config {
                    state.config_modal_module_id = Some(id);
                }
                if open_graph {
                    state.show_graph_drawer = true;
                }
                if let Some(nid) = select_node {
                    state.graph.selection = GraphSelection::Node(nid);
                }
                if let Some(id) = remove_id {
                    state.remove_block_by_id(&id);
                } else if changed {
                    state.sync_graph();
                    state.previz_dirty = true;
                }
            });
        });
}

#[allow(clippy::too_many_arguments)]
fn draw_param_row(
    ui: &mut egui::Ui,
    module_id: &str,
    param_key: &str,
    label: &str,
    desc: &str,
    unit: &str,
    min: Option<f64>,
    max: Option<f64>,
    options: &[String],
    val: &mut ParamValue,
) -> bool {
    let mut changed = false;
    let t = current_tokens(ui.ctx());
    ui.horizontal(|ui| {
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if !unit.is_empty() && unit != "-" {
                ui.label(RichText::new(unit).monospace().size(9.5).color(t.text_muted));
            }
            match val {
                ParamValue::Float(f) => {
                    let lo = min.unwrap_or(-1.0e12_f64);
                    let hi = max.unwrap_or(1.0e12_f64);
                    let spd = if max.is_some() && min.is_some() {
                        ((hi - lo) * 0.002_f64).clamp(1.0e-5_f64, 1.0_f64)
                    } else {
                        (f.abs() * 0.02_f64).max(1.0e-4_f64)
                    };
                    if ui
                        .add(egui::DragValue::new(f).range(lo..=hi).speed(spd).max_decimals(4))
                        .changed()
                    {
                        changed = true;
                    }
                }
                ParamValue::Bool(b) => {
                    changed |= ui.checkbox(b, "").changed();
                }
                ParamValue::Text(s) => {
                    if !options.is_empty() {
                        egui::ComboBox::from_id_salt(format!("p_{module_id}_{param_key}"))
                            .selected_text(s.as_str())
                            .width(105.0)
                            .show_ui(ui, |ui| {
                                for opt in options {
                                    if ui.selectable_value(s, opt.clone(), opt).changed() {
                                        changed = true;
                                    }
                                }
                            });
                    } else if ui
                        .add(egui::TextEdit::singleline(s).desired_width(95.0))
                        .changed()
                    {
                        changed = true;
                    }
                }
            }
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.add(
                    egui::Label::new(RichText::new(label).size(10.0).color(t.text_muted)).truncate(),
                )
                .on_hover_text(desc);
            });
        });
    });
    changed
}

fn draw_mesh_drag_row(
    ui: &mut egui::Ui,
    label: &str,
    value: &mut f64,
    range: std::ops::RangeInclusive<f64>,
    speed: f64,
    max_decimals: usize,
) -> bool {
    let mut changed = false;
    let t = current_tokens(ui.ctx());
    ui.horizontal(|ui| {
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            changed = ui
                .add(
                    egui::DragValue::new(value)
                        .range(range)
                        .speed(speed)
                        .max_decimals(max_decimals),
                )
                .changed();
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.label(RichText::new(label).size(10.0).color(t.text_muted));
            });
        });
    });
    changed
}

fn offline_param_meta(key: &str) -> (String, &'static str, Option<f64>, Option<f64>) {
    match key {
        "turbulence_intensity_pct" => ("Turbulence Intensity".into(), "%", Some(0.1), Some(50.0)),
        "target_y_plus" => ("Target y+".into(), "", Some(0.05), Some(300.0)),
        "r_contact_m2kw" => ("Contact Resistance".into(), "m²K/W", Some(0.0), Some(1.0)),
        "wall_temp_k" => ("Wall Temperature".into(), "K", Some(100.0), Some(3500.0)),
        "emissivity" => ("Emissivity".into(), "", Some(0.01), Some(1.0)),
        "activation_ea_kj" => ("Activation Ea".into(), "kJ/mol", Some(1.0), Some(500.0)),
        _ => (key.replace('_', " "), "", None, None),
    }
}

fn block_role_badge(module_id: &str, t: crate::ui::theme::ThemeTokens) -> (&'static str, Color32) {
    let l = module_id.to_ascii_lowercase();
    if l.contains("viscous") || l.contains("flow") {
        ("FLOW", t.text_primary)
    } else if l.contains("energy") || l.contains("cht") {
        ("CHT", t.warn_col)
    } else if l.contains("rad") {
        ("RAD", ROSE_RED)
    } else if l.contains("species") || l.contains("chem") {
        ("CHEM", VIBRANT_PINK)
    } else {
        ("MOD", ELECTRIC_BLUE_TINT)
    }
}

fn draw_role_badge(ui: &mut egui::Ui, label: &str, col: Color32) {
    egui::Frame::new()
        .fill(col.gamma_multiply(0.14_f32))
        .stroke(Stroke::new(1.0_f32, col.gamma_multiply(0.45_f32)))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(egui::Margin::symmetric(4, 0))
        .show(ui, |ui| {
            ui.label(RichText::new(label).monospace().size(8.5_f32).color(col));
        });
}

fn paint_chevron(painter: &egui::Painter, c: Pos2, expanded: bool, col: Color32) {
    let pts = if expanded {
        vec![
            Pos2::new(c.x - 3.5, c.y - 2.0),
            Pos2::new(c.x + 3.5, c.y - 2.0),
            Pos2::new(c.x, c.y + 3.0),
        ]
    } else {
        vec![
            Pos2::new(c.x - 2.0, c.y - 3.5),
            Pos2::new(c.x + 3.0, c.y),
            Pos2::new(c.x - 2.0, c.y + 3.5),
        ]
    };
    painter.add(Shape::convex_polygon(pts, col, Stroke::NONE));
}

fn block_summary_chips(block: &crate::state::ActivePhysicsBlock) -> Vec<String> {
    let id = block.module_id.to_ascii_lowercase();
    let mut chips = vec![block.variant.clone()];
    if id.contains("viscous") {
        if let Some(ParamValue::Float(ti)) = block.values.get("turbulence_intensity_pct") {
            chips.push(format!("I = {ti:.1}%"));
        }
        if let Some(ParamValue::Float(yp)) = block.values.get("target_y_plus") {
            chips.push(format!("y+ = {yp:.2}"));
        }
    } else if id.contains("energy") || id.contains("cht") {
        if let Some(ParamValue::Text(mode)) = block.values.get("thermal_bc_mode") {
            if !mode.is_empty() {
                chips.push(mode.clone());
            }
        }
        if let Some(ParamValue::Float(tw)) = block.values.get("wall_temp_k") {
            chips.push(format!("Tw = {tw:.0} K"));
        }
    } else if id.contains("rad") {
        if let Some(ParamValue::Float(eps)) = block.values.get("emissivity") {
            chips.push(format!("eps = {eps:.2}"));
        }
    } else if id.contains("species") || id.contains("chem") {
        if let Some(ParamValue::Float(ea)) = block.values.get("activation_ea_kj") {
            chips.push(format!("Ea = {ea:.0} kJ/mol"));
        }
    }
    chips
}

fn draw_chips(ui: &mut egui::Ui, labels: &[&str]) {
    let max_w = ui.available_width();
    let font_id = egui::FontId::monospace(9.5);
    let mut rows: Vec<Vec<&str>> = vec![Vec::new()];
    let mut row_w = 0.0_f32;
    let gap = 4.0_f32;

    for &lbl in labels {
        let approx_w = (lbl.chars().count() as f32) * 5.8 + 12.0;
        if !rows.last().unwrap().is_empty() && row_w + gap + approx_w > max_w {
            rows.push(vec![lbl]);
            row_w = approx_w;
        } else {
            if !rows.last().unwrap().is_empty() {
                row_w += gap;
            }
            rows.last_mut().unwrap().push(lbl);
            row_w += approx_w;
        }
    }

    let t = current_tokens(ui.ctx());
    ui.vertical(|ui| {
        ui.spacing_mut().item_spacing.y = 3.0;
        for row in rows {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = gap;
                for lbl in row {
                    egui::Frame::new()
                        .fill(t.active_pill)
                        .stroke(Stroke::new(1.0_f32, t.hairline))
                        .corner_radius(CornerRadius::same(2))
                        .inner_margin(egui::Margin::symmetric(5, 1))
                        .show(ui, |ui| {
                            ui.add(
                                egui::Label::new(
                                    RichText::new(lbl).font(font_id.clone()).color(t.text_primary),
                                )
                                .wrap_mode(egui::TextWrapMode::Extend),
                            );
                        });
                }
            });
        }
    });
}

fn draw_striped_card(ui: &mut egui::Ui, stripe: Color32, add_contents: impl FnOnce(&mut egui::Ui)) {
    let t = current_tokens(ui.ctx());
    let frame = egui::Frame::new()
        .fill(t.elevated)
        .stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(egui::Margin {
            left: 10,
            right: 7,
            top: 6,
            bottom: 6,
        });
    let resp = frame.show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        add_contents(ui);
    });
    let r = resp.response.rect;
    let stripe_rect = egui::Rect::from_min_max(r.min, egui::pos2(r.min.x + 4.0, r.max.y));
    ui.painter().rect_filled(stripe_rect, 1.0, stripe);
}
