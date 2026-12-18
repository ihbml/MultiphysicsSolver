//! Authentic compact nTop-style left block stack:
//! - Clear pipeline subtitle & role badges (`FLOW`, `CHT`, `RAD`, `CHEM`)
//! - Vector disclosure chevrons (`>` / `v` painted cleanly, zero tofu glyphs)
//! - Clicking a physics block expands it AND focuses the matching node in the Coupling Graph
//! - Offline default editable parameters so every card is immediately inspectable
//! - On the `Post` tab, delegates cleanly to `draw_post_operator_stack`

use egui::{Color32, CornerRadius, Pos2, RichText, Shape, Stroke};

use crate::ipc::ModuleSchema;
use crate::state::workflow_graph::GraphSelection;
use crate::state::{CockpitState, ParamValue, WorkspaceTab};
use crate::ui::post_drawer::draw_post_operator_stack;
use crate::ui::theme::{
    category_stripe_color, ACID_LIME, ACTIVE_PILL, AMBER_GOLD, CRIMSON_RED, ELECTRIC_BLUE,
    ELECTRIC_BLUE_TINT, ELEVATED, EMERALD_OK, HAIRLINE, OBSIDIAN, ROSE_RED, TEXT_MUTED,
    TEXT_PRIMARY, VIBRANT_PINK,
};

pub fn draw_block_stack(ctx: &egui::Context, state: &mut CockpitState) {
    if state.zen_mode {
        return;
    }

    egui::SidePanel::left("cfd_block_stack")
        .resizable(true)
        .default_width(274.0)
        .width_range(225.0..=370.0)
        .frame(
            egui::Frame::new()
                .fill(OBSIDIAN)
                .stroke(Stroke::new(1.0_f32, HAIRLINE))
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
                    "Block Stack"
                };
                ui.label(RichText::new(heading).strong().size(12.5));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    ui.label(
                        RichText::new(format!("{total_active} active"))
                            .monospace()
                            .size(10.0)
                            .color(TEXT_MUTED),
                    );
                });
            });
            ui.label(
                RichText::new(if state.tab == WorkspaceTab::Physics {
                    "Click block to edit & focus node in Graph"
                } else {
                    "Top-to-bottom setup · synced with Outliner"
                })
                .size(9.5)
                .color(TEXT_MUTED),
            );
            ui.add_space(4.0);

            let add_btn = egui::Button::new(
                RichText::new("+ Add Physics Block (Ctrl+K)")
                    .size(11.0)
                    .color(TEXT_PRIMARY),
            )
            .min_size(egui::vec2(ui.available_width(), 24.0))
            .fill(ELEVATED);
            if ui.add(add_btn).clicked() {
                state.command_palette_open = true;
                state.command_palette_query.clear();
            }
            ui.add_space(6.0);

            egui::ScrollArea::vertical().show(ui, |ui| {
                if show_core_blocks {
                    draw_striped_card(ui, ELECTRIC_BLUE, |ui| {
                        ui.horizontal(|ui| {
                            ui.with_layout(
                                egui::Layout::right_to_left(egui::Align::Center),
                                |ui| {
                                    let (badge_col, badge_txt) =
                                        if state.surface.open_edge_count == 0 {
                                            (EMERALD_OK, "Watertight OK")
                                        } else {
                                            (CRIMSON_RED, "Open Edges!")
                                        };
                                    ui.label(
                                        RichText::new(badge_txt)
                                            .monospace()
                                            .size(9.5)
                                            .color(badge_col),
                                    );
                                    ui.with_layout(
                                        egui::Layout::left_to_right(egui::Align::Center),
                                        |ui| {
                                            ui.add(
                                                egui::Label::new(
                                                    RichText::new(format!(
                                                        "CAD — {}",
                                                        state.surface.name
                                                    ))
                                                    .strong()
                                                    .size(11.5),
                                                )
                                                .truncate(),
                                            );
                                        },
                                    );
                                },
                            );
                        });
                        ui.label(
                            RichText::new(format!(
                                "{} verts · {} tris · {} patches",
                                state.surface.vertex_count(),
                                state.surface.triangle_count(),
                                state.patches.len()
                            ))
                            .monospace()
                            .size(10.0)
                            .color(TEXT_MUTED),
                        );
                    });
                    ui.add_space(5.0);

                    draw_striped_card(ui, ACID_LIME, |ui| {
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("Octree HexCore + BL").strong().size(11.5));
                            ui.with_layout(
                                egui::Layout::right_to_left(egui::Align::Center),
                                |ui| {
                                    ui.label(
                                        RichText::new(format!("rev {}", state.revisions.mesh()))
                                            .monospace()
                                            .size(9.5)
                                            .color(TEXT_MUTED),
                                    );
                                },
                            );
                        });
                        draw_chips(ui, &["Strategy C", "16B Morton Octree", "y+ < 1.0"]);
                    });
                    ui.add_space(5.0);
                }

                let schemas: Vec<ModuleSchema> = state.schema_catalog.clone();
                let mut remove_id: Option<String> = None;
                let mut select_node: Option<String> = None;
                let mut changed = false;

                for block in &mut state.active_blocks {
                    let stripe = category_stripe_color(&block.ui_category);
                    let schema = schemas.iter().find(|s| s.module_id == block.module_id);
                    let chips = block_summary_chips(block);
                    let role = block_role_badge(&block.module_id);

                    draw_striped_card(ui, stripe, |ui| {
                        ui.horizontal(|ui| {
                            let (chev_r, chev_resp) = ui.allocate_exact_size(
                                egui::vec2(10.0, 14.0),
                                egui::Sense::click(),
                            );
                            paint_chevron(ui.painter(), chev_r.center(), block.expanded, TEXT_MUTED);
                            let lbl_resp = ui.add(
                                egui::Label::new(
                                    RichText::new(&block.display_name).strong().size(11.0),
                                )
                                .truncate()
                                .sense(egui::Sense::click()),
                            );
                            if chev_resp.clicked() || lbl_resp.clicked() {
                                block.expanded = !block.expanded;
                                select_node = Some(format!("mod:{}", block.module_id));
                            }
                            ui.with_layout(
                                egui::Layout::right_to_left(egui::Align::Center),
                                |ui| {
                                    if ui
                                        .small_button("×")
                                        .on_hover_text("Remove module (syncs with Graph)")
                                        .clicked()
                                    {
                                        remove_id = Some(block.module_id.clone());
                                    }
                                    draw_role_badge(ui, role.0, role.1);
                                },
                            );
                        });

                        let chip_refs: Vec<&str> = chips.iter().map(String::as_str).collect();
                        draw_chips(ui, &chip_refs);

                        if !block.expanded {
                            return;
                        }

                        ui.add_space(4.0);
                        if let Some(sc) = schema {
                            if !sc.variants.is_empty() {
                                ui.horizontal(|ui| {
                                    ui.label(RichText::new("Model").size(10.0).color(TEXT_MUTED));
                                    let prev = block.variant.clone();
                                    egui::ComboBox::from_id_salt(format!("var_{}", block.module_id))
                                        .selected_text(&block.variant)
                                        .width(142.0)
                                        .show_ui(ui, |ui| {
                                            for v in &sc.variants {
                                                ui.selectable_value(&mut block.variant, v.clone(), v);
                                            }
                                        });
                                    if block.variant != prev {
                                        changed = true;
                                    }
                                });
                            }
                            for (param_key, p_schema) in &sc.parameters {
                                if let Some(vis) = &p_schema.visible_if {
                                    if !vis.matches_variant(&block.variant) {
                                        continue;
                                    }
                                }
                                let Some(val) = block.values.get_mut(param_key) else {
                                    continue;
                                };
                                changed |= draw_param_row(ui, &block.module_id, param_key, &p_schema.label, &p_schema.description, p_schema.display_unit_default.as_deref().or(p_schema.unit_si.as_deref()).unwrap_or(""), p_schema.min, p_schema.max, &p_schema.options, val);
                            }
                        } else if !block.values.is_empty() {
                            // Offline built-in editable parameters so cards work immediately without backend
                            for (param_key, val) in &mut block.values {
                                let label = param_key.replace('_', " ");
                                changed |= draw_param_row(ui, &block.module_id, param_key, &label, "Active solver parameter (synced)", "", None, None, &[], val);
                            }
                        }
                    });
                    ui.add_space(5.0);
                }

                // Human-readable Spatial BC Rules summary card (expandable to raw DSL expression)
                let conflicts = state.spatial_rules.overlaps.len();
                let rule_stripe = if conflicts > 0 { CRIMSON_RED } else { ELECTRIC_BLUE };
                let bc_exp_id = ui.id().with("bc_rules_show_expr");
                let mut show_expr = ui.data_mut(|d| *d.get_temp_mut_or(bc_exp_id, false));

                draw_striped_card(ui, rule_stripe, |ui| {
                    ui.horizontal(|ui| {
                        let (chev_r, chev_resp) = ui.allocate_exact_size(
                            egui::vec2(10.0, 14.0),
                            egui::Sense::click(),
                        );
                        paint_chevron(ui.painter(), chev_r.center(), show_expr, TEXT_MUTED);
                        let hdr_resp = ui.add(
                            egui::Label::new(
                                RichText::new("Boundary Conditions (Rules)").strong().size(11.0),
                            )
                            .sense(egui::Sense::click()),
                        );
                        if chev_resp.clicked() || hdr_resp.clicked() {
                            show_expr = !show_expr;
                        }
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            let (txt, col) = if conflicts > 0 {
                                (format!("{conflicts} overlap!"), CRIMSON_RED)
                            } else {
                                (format!("{} active", state.spatial_rules.rules.len()), EMERALD_OK)
                            };
                            ui.label(RichText::new(txt).monospace().size(9.5).color(col));
                        });
                    });

                    let rule_chips: Vec<String> = state
                        .spatial_rules
                        .rules
                        .iter()
                        .filter(|r| r.enabled)
                        .take(4)
                        .map(|r| format!("{}: {}", r.kind.short_tag(), r.name))
                        .collect();
                    let refs: Vec<&str> = rule_chips.iter().map(String::as_str).collect();
                    draw_chips(ui, &refs);

                    if show_expr {
                        ui.add_space(3.0);
                        ui.label(
                            RichText::new("Auto-generated predicates survive CAD re-meshing:")
                                .size(9.0)
                                .color(TEXT_MUTED),
                        );
                        for r in &state.spatial_rules.rules {
                            ui.label(
                                RichText::new(format!("{} -> {}", r.name, r.rhai_preview))
                                    .monospace()
                                    .size(8.8)
                                    .color(TEXT_MUTED),
                            );
                        }
                    }
                    if conflicts > 0 {
                        ui.label(
                            RichText::new("Overlap faces highlighted in Crimson (#EF233C)")
                                .size(9.5)
                                .color(CRIMSON_RED),
                        );
                    }
                });
                ui.data_mut(|d| d.insert_temp(bc_exp_id, show_expr));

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
    ui.horizontal(|ui| {
        ui.label(RichText::new(label).size(10.0).color(TEXT_MUTED))
            .on_hover_text(desc);
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if !unit.is_empty() && unit != "-" {
                ui.label(RichText::new(unit).monospace().size(9.5).color(TEXT_MUTED));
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
        });
    });
    changed
}

fn block_role_badge(module_id: &str) -> (&'static str, Color32) {
    let l = module_id.to_ascii_lowercase();
    if l.contains("viscous") || l.contains("flow") {
        ("FLOW", TEXT_PRIMARY)
    } else if l.contains("energy") || l.contains("cht") {
        ("CHT", AMBER_GOLD)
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
        chips.push("I = 5.0%".into());
        chips.push("y+ < 1.0".into());
    } else if id.contains("energy") || id.contains("cht") {
        chips.push("Solid-Fluid".into());
        chips.push("Robin-Robin".into());
    } else if id.contains("rad") {
        chips.push("ε = 0.85".into());
        chips.push("1-Band".into());
    } else if id.contains("species") || id.contains("chem") {
        chips.push("Air, CO2, H2O".into());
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

    ui.vertical(|ui| {
        ui.spacing_mut().item_spacing.y = 3.0;
        for row in rows {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = gap;
                for lbl in row {
                    egui::Frame::new()
                        .fill(ACTIVE_PILL)
                        .stroke(Stroke::new(1.0_f32, HAIRLINE))
                        .corner_radius(CornerRadius::same(2))
                        .inner_margin(egui::Margin::symmetric(5, 1))
                        .show(ui, |ui| {
                            ui.add(
                                egui::Label::new(
                                    RichText::new(lbl).font(font_id.clone()).color(TEXT_PRIMARY),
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
    let frame = egui::Frame::new()
        .fill(ELEVATED)
        .stroke(Stroke::new(1.0_f32, HAIRLINE))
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
