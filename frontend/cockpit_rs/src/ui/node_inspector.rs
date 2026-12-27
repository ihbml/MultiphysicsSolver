//! Right-bottom `Node Inspector` pane for the `Multiphysics Coupling Graph` drawer.
//! Displays `CHT Interface` coupling settings, live `resources/materials_db` Fluid/Solid
//! selectors, editable physics module parameters, wire metadata, and graph diagnostics.

use egui::{CornerRadius, Pos2, RichText, Stroke};

use crate::ipc::ModuleSchema;
use crate::state::workflow_graph::{DiagnosticSeverity, GraphNodeKind, GraphSelection};
use crate::state::{CockpitState, ParamValue};
use crate::ui::theme::{current_tokens, ThemeTokens};

const CHT_SCHEMES: [&str; 3] = [
    "Aitken-Delta2 Robin-Robin",
    "Dirichlet-Neumann",
    "Monolithic",
];

pub fn draw_inspector_pane(ui: &mut egui::Ui, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let header_title = match &state.graph.selection {
        GraphSelection::ChtInterface => "Node Inspector - CHT Interface".to_string(),
        GraphSelection::Node(id) => state
            .graph
            .nodes
            .iter()
            .find(|n| n.id == *id)
            .map(|n| format!("Node Inspector - {}", n.title))
            .unwrap_or_else(|| "Node Inspector".to_string()),
        GraphSelection::Edge(_) => "Node Inspector - Wire".to_string(),
        GraphSelection::None => "Node Inspector".to_string(),
    };

    ui.add_space(4.0_f32);
    ui.horizontal(|ui| {
        ui.add_space(10.0_f32);
        ui.add(
            egui::Label::new(
                RichText::new(header_title)
                    .strong()
                    .size(11.5_f32)
                    .color(t.text_primary),
            )
            .truncate(),
        );
    });
    ui.add_space(2.0_f32);
    let line_y = ui.cursor().top();
    let max_r = ui.max_rect();
    ui.painter().line_segment(
        [Pos2::new(max_r.left(), line_y), Pos2::new(max_r.right(), line_y)],
        Stroke::new(1.0_f32, t.hairline),
    );
    ui.add_space(5.0_f32);

    egui::ScrollArea::vertical()
        .id_salt("node_inspector_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            egui::Frame::new()
                .inner_margin(egui::Margin::symmetric(10, 2))
                .show(ui, |ui| {
                    let selection = state.graph.selection.clone();
                    match selection {
                        GraphSelection::ChtInterface => draw_cht_inspector(ui, &t, state),
                        GraphSelection::Node(node_id) => draw_node_inspector(ui, &t, state, &node_id),
                        GraphSelection::Edge(edge_id) => draw_edge_inspector(ui, &t, state, &edge_id),
                        GraphSelection::None => {
                            ui.label(
                                RichText::new("Select a node or wire to inspect coupling parameters.")
                                    .size(10.5_f32)
                                    .color(t.text_muted),
                            );
                            if ui.small_button("Inspect CHT Interface").clicked() {
                                state.graph.selection = GraphSelection::ChtInterface;
                            }
                        }
                    }

                    if !state.graph.diagnostics.is_empty() {
                        ui.add_space(6.0_f32);
                        ui.separator();
                        let mut focus_node: Option<String> = None;
                        for diag in &state.graph.diagnostics {
                            let (tag, col) = match diag.severity {
                                DiagnosticSeverity::Error => ("ERR", t.err_col),
                                DiagnosticSeverity::Warning => ("WRN", t.warn_col),
                            };
                            ui.horizontal_wrapped(|ui| {
                                ui.label(
                                    RichText::new(tag)
                                        .monospace()
                                        .strong()
                                        .size(9.5_f32)
                                        .color(col),
                                );
                                let lbl = egui::Label::new(
                                    RichText::new(&diag.message)
                                        .size(10.0_f32)
                                        .color(t.text_primary),
                                );
                                let resp = if diag.related_node.is_some() {
                                    ui.add(lbl.sense(egui::Sense::click()))
                                } else {
                                    ui.add(lbl)
                                };
                                if let Some(rel) = &diag.related_node {
                                    if resp
                                        .on_hover_cursor(egui::CursorIcon::PointingHand)
                                        .on_hover_text("Focus node")
                                        .clicked()
                                    {
                                        focus_node = Some(rel.clone());
                                    }
                                }
                            });
                        }
                        if let Some(rel) = focus_node {
                            state.graph.selection = GraphSelection::Node(rel);
                        }
                    }
                });
        });
}

fn draw_material_selectors(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    let fluids: Vec<String> = state
        .materials
        .iter()
        .filter(|m| m.is_fluid())
        .map(|m| m.name.clone())
        .collect();
    let solids: Vec<String> = state
        .materials
        .iter()
        .filter(|m| m.is_solid())
        .map(|m| m.name.clone())
        .collect();

    if !fluids.is_empty() {
        kv_label(ui, t, "Fluid Mat");
        egui::ComboBox::from_id_salt("ni_fluid_mat")
            .selected_text(RichText::new(&state.selected_fluid_material).monospace().size(10.0_f32))
            .width(150.0_f32)
            .show_ui(ui, |ui| {
                for name in &fluids {
                    ui.selectable_value(&mut state.selected_fluid_material, name.clone(), name);
                }
            });
        ui.end_row();
    }
    if !solids.is_empty() {
        kv_label(ui, t, "Solid Mat");
        egui::ComboBox::from_id_salt("ni_solid_mat")
            .selected_text(RichText::new(&state.selected_solid_material).monospace().size(10.0_f32))
            .width(150.0_f32)
            .show_ui(ui, |ui| {
                for name in &solids {
                    ui.selectable_value(&mut state.selected_solid_material, name.clone(), name);
                }
            });
        ui.end_row();
    }
}

fn draw_cht_inspector(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState) {
    let is_valid = state.graph.is_valid();
    let err_count = state.graph.error_count();

    egui::Grid::new("cht_inspector_kv_grid")
        .num_columns(2)
        .spacing([12.0_f32, 4.0_f32])
        .show(ui, |ui| {
            kv_label(ui, t, "Selected");
            ui.label(
                RichText::new("CHT Interface")
                    .monospace()
                    .size(10.5_f32)
                    .color(t.text_primary),
            );
            ui.end_row();

            kv_label(ui, t, "Coupling");
            egui::ComboBox::from_id_salt("cht_coupling_scheme")
                .selected_text(
                    RichText::new(&state.graph.cht_params.scheme)
                        .monospace()
                        .size(10.0_f32),
                )
                .width(172.0_f32)
                .show_ui(ui, |ui| {
                    for scheme in CHT_SCHEMES {
                        ui.selectable_value(
                            &mut state.graph.cht_params.scheme,
                            scheme.to_string(),
                            scheme,
                        );
                    }
                });
            ui.end_row();

            kv_label(ui, t, "R_contact");
            ui.horizontal(|ui| {
                ui.add(
                    egui::DragValue::new(&mut state.graph.cht_params.r_contact_m2kw)
                        .range(0.0_f64..=1.0_f64)
                        .speed(1.0e-5_f64)
                        .custom_formatter(|v, _| format!("{v:.1e}"))
                        .custom_parser(|s| s.parse::<f64>().ok()),
                );
                ui.label(
                    RichText::new("m^2*K/W")
                        .monospace()
                        .size(9.5_f32)
                        .color(t.text_muted),
                );
            });
            ui.end_row();

            kv_label(ui, t, "Under-relax");
            ui.add(
                egui::DragValue::new(&mut state.graph.cht_params.under_relaxation)
                    .range(0.1_f64..=1.0_f64)
                    .speed(0.01_f64)
                    .max_decimals(2),
            );
            ui.end_row();

            kv_label(ui, t, "Max Iter");
            ui.add(
                egui::DragValue::new(&mut state.graph.cht_params.max_iter)
                    .range(1..=500)
                    .speed(1.0_f64),
            );
            ui.end_row();

            draw_material_selectors(ui, t, state);

            kv_label(ui, t, "Convergence");
            let res = state.graph.cht_params.last_residual;
            let (conv_txt, conv_col) = if is_valid {
                (format!("{res:.1e} (OK)"), t.ok_col)
            } else {
                (format!("{res:.1e} ({err_count} err)"), t.err_col)
            };
            ui.label(
                RichText::new(conv_txt)
                    .monospace()
                    .size(10.5_f32)
                    .color(conv_col),
            );
            ui.end_row();
        });

    if let Some(m) = state
        .materials
        .iter()
        .find(|m| m.name == state.selected_solid_material)
    {
        ui.add_space(3.0_f32);
        ui.label(
            RichText::new(format!("Solid: {}", m.summary_line()))
                .monospace()
                .size(9.0_f32)
                .color(t.text_muted),
        );
    }
}

fn draw_node_inspector(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState, node_id: &str) {
    let Some(node) = state.graph.nodes.iter().find(|n| n.id == node_id).cloned() else {
        ui.label(RichText::new("Node removed.").size(10.5_f32).color(t.text_muted));
        return;
    };

    if let GraphNodeKind::PhysicsModule(mod_id) = &node.kind {
        let schema_opt: Option<ModuleSchema> = state
            .schema_catalog
            .iter()
            .find(|s| s.module_id == *mod_id)
            .cloned();
        let mut variant_changed = false;
        let mut remove_clicked = false;
        let is_fluid_or_energy = {
            let l = mod_id.to_ascii_lowercase();
            l.contains("viscous") || l.contains("energy") || l.contains("cht")
        };

        if let Some(block) = state.active_blocks.iter_mut().find(|b| b.module_id == *mod_id) {
            egui::Grid::new("phys_node_inspector_kv")
                .num_columns(2)
                .spacing([10.0_f32, 4.0_f32])
                .show(ui, |ui| {
                    kv_label(ui, t, "Module");
                    ui.label(
                        RichText::new(&block.module_id)
                            .monospace()
                            .size(10.5_f32)
                            .color(t.text_primary),
                    );
                    ui.end_row();

                    if let Some(schema) = &schema_opt {
                        if !schema.variants.is_empty() {
                            kv_label(ui, t, "Variant");
                            let prev = block.variant.clone();
                            egui::ComboBox::from_id_salt(format!("node_var_{mod_id}"))
                                .selected_text(
                                    RichText::new(&block.variant).monospace().size(10.0_f32),
                                )
                                .width(155.0_f32)
                                .show_ui(ui, |ui| {
                                    for v in &schema.variants {
                                        ui.selectable_value(&mut block.variant, v.clone(), v);
                                    }
                                });
                            if block.variant != prev {
                                variant_changed = true;
                            }
                            ui.end_row();
                        }

                        let mut shown = 0usize;
                        for (param_key, p_schema) in &schema.parameters {
                            if shown >= 5 {
                                break;
                            }
                            if let Some(vis) = &p_schema.visible_if {
                                if !vis.matches_variant(&block.variant) {
                                    continue;
                                }
                            }
                            let Some(val) = block.values.get_mut(param_key) else {
                                continue;
                            };
                            kv_label(ui, t, &p_schema.label);
                            match val {
                                ParamValue::Float(f) => {
                                    let lo = p_schema.min.unwrap_or(-1.0e12_f64);
                                    let hi = p_schema.max.unwrap_or(1.0e12_f64);
                                    ui.add(
                                        egui::DragValue::new(f)
                                            .range(lo..=hi)
                                            .speed(
                                                ((hi - lo) * 0.002_f64)
                                                    .clamp(1.0e-5_f64, 1.0_f64),
                                            )
                                            .max_decimals(4),
                                    );
                                }
                                ParamValue::Bool(b) => {
                                    ui.checkbox(b, "");
                                }
                                ParamValue::Text(s) => {
                                    if !p_schema.options.is_empty() {
                                        egui::ComboBox::from_id_salt(format!(
                                            "ni_{mod_id}_{param_key}"
                                        ))
                                        .selected_text(s.as_str())
                                        .width(120.0_f32)
                                        .show_ui(ui, |ui| {
                                            for opt in &p_schema.options {
                                                ui.selectable_value(s, opt.clone(), opt);
                                            }
                                        });
                                    } else {
                                        ui.add(
                                            egui::TextEdit::singleline(s)
                                                .desired_width(120.0_f32),
                                        );
                                    }
                                }
                            }
                            ui.end_row();
                            shown += 1;
                        }
                    } else {
                        kv_label(ui, t, "Variant");
                        ui.label(
                            RichText::new(&block.variant)
                                .monospace()
                                .size(10.5_f32)
                                .color(t.text_primary),
                        );
                        ui.end_row();
                    }
                });

            if is_fluid_or_energy {
                ui.add_space(3.0_f32);
                if let Some(m) = state
                    .materials
                    .iter()
                    .find(|m| m.name == state.selected_fluid_material)
                {
                    ui.label(
                        RichText::new(format!("{}: {}", m.name, m.summary_line()))
                            .monospace()
                            .size(9.0_f32)
                            .color(t.text_muted),
                    );
                }
            }

            ui.add_space(5.0_f32);
            let rm_btn = egui::Button::new(
                RichText::new("Remove Block")
                    .size(10.5_f32)
                    .color(t.err_col),
            )
            .fill(t.elevated)
            .stroke(Stroke::new(1.0_f32, t.err_col.gamma_multiply(0.45_f32)))
            .corner_radius(CornerRadius::same(2));
            if ui.add(rm_btn).clicked() {
                remove_clicked = true;
            }
        }

        if variant_changed {
            state.sync_graph();
        }
        if remove_clicked {
            state.remove_block_by_id(mod_id);
        }
        return;
    }

    egui::Grid::new("meta_node_inspector_kv")
        .num_columns(2)
        .spacing([12.0_f32, 4.0_f32])
        .show(ui, |ui| {
            kv_row_mono(ui, t, "Node", &node.title);
            kv_row_mono(ui, t, "Surface", &state.surface.name);
            let open_col = if state.surface.open_edge_count == 0 {
                t.ok_col
            } else {
                t.err_col
            };
            kv_label(ui, t, "Open Edges");
            ui.label(
                RichText::new(format!("{}", state.surface.open_edge_count))
                    .monospace()
                    .size(10.5_f32)
                    .color(open_col),
            );
            ui.end_row();
            kv_row_mono(ui, t, "Mesh Rev", &format!("{}", state.revisions.mesh()));
            kv_row_mono(ui, t, "Domains", &format!("{}", state.active_blocks.len()));
            kv_row_mono(ui, t, "Diagnostics", &format!("{}", state.graph.diagnostics.len()));
        });
}

fn draw_edge_inspector(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState, edge_id: &str) {
    let Some(edge) = state.graph.edges.iter().find(|e| e.id == edge_id).cloned() else {
        ui.label(RichText::new("Wire removed.").size(10.5_f32).color(t.text_muted));
        return;
    };

    egui::Grid::new("edge_inspector_kv")
        .num_columns(2)
        .spacing([12.0_f32, 4.0_f32])
        .show(ui, |ui| {
            kv_row_mono(ui, t, "Port Type", edge.port_type.label());
            kv_row_mono(ui, t, "Source", &edge.from_node);
            kv_row_mono(ui, t, "Target", &edge.to_node);
            kv_label(ui, t, "Status");
            let (lbl, col) = if edge.valid {
                ("Valid", t.ok_col)
            } else {
                ("Invalid", t.err_col)
            };
            ui.label(RichText::new(lbl).monospace().size(10.5_f32).color(col));
            ui.end_row();
            if let Some(warn) = &edge.warning {
                kv_label(ui, t, "Note");
                ui.label(
                    RichText::new(warn)
                        .size(10.0_f32)
                        .color(if edge.valid { t.warn_col } else { t.err_col }),
                );
                ui.end_row();
            }
        });
}

fn kv_label(ui: &mut egui::Ui, t: &ThemeTokens, key: &str) {
    ui.label(RichText::new(key).size(10.5_f32).color(t.text_muted));
}

fn kv_row_mono(ui: &mut egui::Ui, t: &ThemeTokens, key: &str, value: &str) {
    kv_label(ui, t, key);
    ui.label(RichText::new(value).monospace().size(10.5_f32).color(t.text_primary));
    ui.end_row();
}
