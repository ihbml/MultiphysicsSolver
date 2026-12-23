//! Bottom `Multiphysics Coupling Graph` drawer + `Node Inspector` (Milestone M2).
//!
//! Styled after `frontend/design_reference/assets/target_physics_xray_graph.jpg`:
//! - Left ~73%: Obsidian (`#111217`) node-graph canvas on a subtle 22px grid with cubic Bézier wires
//! - Right ~27%: Tabular monospace `Node Inspector` (defaults to `CHT Interface`)

use std::collections::HashMap;

use egui::{Color32, CornerRadius, FontId, Pos2, Rect, RichText, Stroke, StrokeKind, Vec2};

use crate::state::workflow_graph::{
    GraphEdge, GraphNode, GraphNodeKind, GraphSelection, PortType,
};
use crate::state::CockpitState;
use crate::ui::node_inspector::draw_inspector_pane;
use crate::ui::theme::{
    current_tokens, matte_toggle, ThemeTokens, ACID_LIME, AMBER_GOLD, CRIMSON_RED, ELECTRIC_BLUE,
    ELECTRIC_BLUE_TINT, ELECTRIC_VIOLET, EMERALD_OK, ROSE_RED, VIBRANT_PINK,
};

const GRID_STEP: f32 = 22.0_f32;
const NODE_HEADER_H: f32 = 18.0_f32;
const PORT_RADIUS: f32 = 3.5_f32;
const DESIGN_GRAPH_SPAN_X: f32 = 1005.0_f32;

fn blend_color(base: Color32, accent: Color32, t: f32) -> Color32 {
    let k = t.clamp(0.0_f32, 1.0_f32);
    let inv = 1.0_f32 - k;
    Color32::from_rgb(
        (base.r() as f32 * inv + accent.r() as f32 * k).round() as u8,
        (base.g() as f32 * inv + accent.g() as f32 * k).round() as u8,
        (base.b() as f32 * inv + accent.b() as f32 * k).round() as u8,
    )
}

pub fn draw_workflow_graph_drawer(ctx: &egui::Context, state: &mut CockpitState) {
    if state.zen_mode || !state.show_graph_drawer {
        return;
    }
    let tokens = current_tokens(ctx);

    egui::TopBottomPanel::bottom("cfd_workflow_graph_drawer")
        .resizable(true)
        .default_height(215.0_f32)
        .height_range(160.0_f32..=360.0_f32)
        .frame(
            egui::Frame::new()
                .fill(tokens.canvas)
                .stroke(Stroke::new(1.0_f32, tokens.hairline))
                .inner_margin(egui::Margin::ZERO),
        )
        .show(ctx, |ui| {
            let full_rect = ui.max_rect();
            let split_x = (full_rect.left() + full_rect.width() * 0.73_f32).round();
            let left_rect = Rect::from_min_max(full_rect.min, Pos2::new(split_x, full_rect.bottom()));
            let right_rect =
                Rect::from_min_max(Pos2::new(split_x + 1.0_f32, full_rect.top()), full_rect.max);

            ui.painter().line_segment(
                [
                    Pos2::new(split_x + 0.5_f32, full_rect.top()),
                    Pos2::new(split_x + 0.5_f32, full_rect.bottom()),
                ],
                Stroke::new(1.0_f32, tokens.hairline),
            );

            ui.allocate_new_ui(egui::UiBuilder::new().max_rect(left_rect), |ui| {
                ui.set_clip_rect(left_rect);
                draw_graph_pane(ui, state, left_rect, tokens);
            });

            ui.allocate_new_ui(egui::UiBuilder::new().max_rect(right_rect), |ui| {
                ui.set_clip_rect(right_rect);
                draw_inspector_pane(ui, state);
            });
        });
}

fn draw_graph_pane(ui: &mut egui::Ui, state: &mut CockpitState, pane_rect: Rect, tokens: ThemeTokens) {
    let header_h = 26.0_f32;
    let header_rect =
        Rect::from_min_max(pane_rect.min, Pos2::new(pane_rect.right(), pane_rect.top() + header_h));
    let canvas_rect =
        Rect::from_min_max(Pos2::new(pane_rect.left(), pane_rect.top() + header_h), pane_rect.max);

    ui.painter().line_segment(
        [
            Pos2::new(header_rect.left(), header_rect.bottom() - 0.5_f32),
            Pos2::new(header_rect.right(), header_rect.bottom() - 0.5_f32),
        ],
        Stroke::new(1.0_f32, tokens.hairline),
    );

    let inner_header = header_rect.shrink2(Vec2::new(8.0_f32, 2.0_f32));
    ui.allocate_new_ui(egui::UiBuilder::new().max_rect(inner_header), |ui| {
        ui.horizontal_centered(|ui| {
            ui.label(
                RichText::new("Multiphysics Coupling Graph")
                    .strong()
                    .size(11.5_f32)
                    .color(tokens.text_primary),
            );
            ui.add_space(6.0_f32);

            let add_btn = egui::Button::new(
                RichText::new("+ Add Node")
                    .size(10.5_f32)
                    .color(tokens.text_primary),
            )
            .fill(tokens.elevated)
            .stroke(Stroke::new(1.0_f32, tokens.hairline))
            .corner_radius(CornerRadius::same(2));
            if ui.add(add_btn).clicked() {
                state.command_palette_open = true;
                state.command_palette_query.clear();
            }

            if matte_toggle(ui, false, "Auto Layout").clicked() {
                state.graph.auto_layout();
            }

            if matte_toggle(ui, state.graph.show_opt_stub, "Opt Loop").clicked() {
                state.graph.show_opt_stub = !state.graph.show_opt_stub;
                state.sync_graph();
            }

            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let valid = state.graph.is_valid();
                let domain_count = state.active_blocks.len();
                let (pill_col, pill_txt) = if valid {
                    let noun = if domain_count == 1 { "domain" } else { "domains" };
                    (EMERALD_OK, format!("Graph valid · {domain_count} {noun}"))
                } else {
                    (
                        CRIMSON_RED,
                        format!("{} error(s)", state.graph.error_count()),
                    )
                };

                egui::Frame::new()
                    .fill(tokens.active_pill)
                    .stroke(Stroke::new(1.0_f32, pill_col.gamma_multiply(0.55_f32)))
                    .corner_radius(CornerRadius::same(2))
                    .inner_margin(egui::Margin::symmetric(6, 1))
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.spacing_mut().item_spacing.x = 4.0_f32;
                            let (dot_rect, _) = ui.allocate_exact_size(
                                Vec2::splat(6.0_f32),
                                egui::Sense::hover(),
                            );
                            ui.painter()
                                .circle_filled(dot_rect.center(), 2.5_f32, pill_col);
                            ui.label(
                                RichText::new(pill_txt)
                                    .monospace()
                                    .size(10.0_f32)
                                    .color(pill_col),
                            );
                        });
                    });
            });
        });
    });

    let painter = ui.painter_at(canvas_rect);
    painter.rect_filled(canvas_rect, CornerRadius::ZERO, tokens.canvas);
    draw_subtle_grid(&painter, canvas_rect, state.graph.pan, blend_color(tokens.canvas, tokens.hairline, 0.45_f32));

    if ui.rect_contains_pointer(canvas_rect) {
        let scroll_y = ui.input(|i| i.smooth_scroll_delta.y);
        if scroll_y.abs() > 0.01_f32 {
            let zoom_factor = (1.0_f32 + scroll_y * 0.0018_f32).clamp(0.85_f32, 1.18_f32);
            state.graph.zoom = (state.graph.zoom * zoom_factor).clamp(0.6_f32, 1.5_f32);
        }
    }

    let zoom = state.graph.zoom;
    let center_pad_x = ((canvas_rect.width() - DESIGN_GRAPH_SPAN_X * zoom) * 0.5_f32).max(0.0_f32);
    let base_origin = Pos2::new(
        canvas_rect.left() + center_pad_x + state.graph.pan[0],
        canvas_rect.top() + state.graph.pan[1],
    );

    let physics_count = state
        .graph
        .nodes
        .iter()
        .filter(|n| matches!(n.kind, GraphNodeKind::PhysicsModule(_)))
        .count();

    let node_rects: HashMap<String, Rect> = state
        .graph
        .nodes
        .iter()
        .map(|node| {
            let size = node_size(node, physics_count) * zoom;
            let min = Pos2::new(
                base_origin.x + node.pos[0] * zoom,
                base_origin.y + node.pos[1] * zoom,
            );
            (node.id.clone(), Rect::from_min_size(min, size))
        })
        .collect();

    // Precompute edge curves for both rendering and click hit-testing.
    let node_lookup: HashMap<&str, &GraphNode> = state
        .graph
        .nodes
        .iter()
        .map(|n| (n.id.as_str(), n))
        .collect();
    let edge_curves: Vec<(&GraphEdge, [Pos2; 4])> = state
        .graph
        .edges
        .iter()
        .filter_map(|edge| {
            let from_node = node_lookup.get(edge.from_node.as_str())?;
            let to_node = node_lookup.get(edge.to_node.as_str())?;
            let from_rect = node_rects.get(&edge.from_node)?;
            let to_rect = node_rects.get(&edge.to_node)?;
            let p0 = port_position(
                from_node,
                *from_rect,
                false,
                edge.from_port,
                from_node.out_ports.len(),
                zoom,
            );
            let p3 = port_position(
                to_node,
                *to_rect,
                true,
                edge.to_port,
                to_node.in_ports.len(),
                zoom,
            );
            let dx = ((p3.x - p0.x).abs() * 0.5_f32).max(28.0_f32 * zoom);
            let p1 = Pos2::new(p0.x + dx, p0.y);
            let p2 = Pos2::new(p3.x - dx, p3.y);
            Some((edge, [p0, p1, p2, p3]))
        })
        .collect();

    // Draw background canvas interaction first so nodes and close buttons win overlapping clicks.
    let canvas_resp = ui.interact(
        canvas_rect,
        ui.id().with("cfd_graph_canvas"),
        egui::Sense::click_and_drag(),
    );
    let mut pan_delta = Vec2::ZERO;
    if canvas_resp.dragged_by(egui::PointerButton::Secondary)
        || canvas_resp.dragged_by(egui::PointerButton::Middle)
    {
        pan_delta += canvas_resp.drag_delta();
        ui.ctx().set_cursor_icon(egui::CursorIcon::Grabbing);
    }

    for (edge, pts) in &edge_curves {
        let is_selected = match &state.graph.selection {
            GraphSelection::Edge(id) => id == &edge.id,
            GraphSelection::ChtInterface => edge.port_type == PortType::EnergyCht,
            _ => false,
        };
        let is_preview = edge.to_node == "opt_loop";
        let color = if !edge.valid {
            CRIMSON_RED
        } else {
            port_color(edge.port_type)
        };
        let width = if is_selected {
            2.4_f32
        } else if !edge.valid {
            2.0_f32
        } else {
            1.6_f32
        };
        if is_preview {
            draw_dashed_bezier(&painter, *pts, Stroke::new(1.3_f32, tokens.text_muted.gamma_multiply(0.8_f32)));
        } else {
            if is_selected || !edge.valid {
                painter.add(egui::epaint::CubicBezierShape::from_points_stroke(
                    *pts,
                    false,
                    Color32::TRANSPARENT,
                    Stroke::new(width + 2.8_f32, color.gamma_multiply(0.22_f32)),
                ));
            }
            painter.add(egui::epaint::CubicBezierShape::from_points_stroke(
                *pts,
                false,
                Color32::TRANSPARENT,
                Stroke::new(width, color),
            ));
        }
    }

    let mut next_selection: Option<GraphSelection> = None;
    if canvas_resp.clicked() {
        if let Some(pointer) = canvas_resp.interact_pointer_pos() {
            let mut hit_edge: Option<&GraphEdge> = None;
            let mut best_dist = 7.5_f32;
            for (edge, pts) in &edge_curves {
                let d = distance_to_cubic_bezier(pointer, *pts, 20);
                if d < best_dist {
                    best_dist = d;
                    hit_edge = Some(*edge);
                }
            }
            if let Some(edge) = hit_edge {
                next_selection = Some(if edge.port_type == PortType::EnergyCht {
                    GraphSelection::ChtInterface
                } else {
                    GraphSelection::Edge(edge.id.clone())
                });
            } else {
                next_selection = Some(GraphSelection::None);
            }
        }
    }

    // Draw nodes and collect interactions.
    let menu_id = ui.id().with("graph_node_ctx_menu");
    let mut ctx_menu: Option<(String, Pos2)> = ui.data_mut(|d| d.get_temp(menu_id));
    let mut just_opened_ctx = false;
    let mut node_moves: Vec<(String, [f32; 2])> = Vec::new();
    let mut remove_module_id: Option<String> = None;

    let pointer_pos = ui.input(|i| i.pointer.hover_pos());
    for node in &state.graph.nodes {
        let Some(&rect) = node_rects.get(&node.id) else {
            continue;
        };
        let is_selected = matches!(&state.graph.selection, GraphSelection::Node(id) if id == &node.id);
        let is_hovered = pointer_pos.is_some_and(|p| rect.contains(p));
        let is_opt_stub = matches!(node.kind, GraphNodeKind::OptimizationLoop);
        draw_node_card(&painter, node, rect, zoom, is_selected, is_hovered, is_opt_stub, tokens);

        let node_resp = ui.interact(
            rect,
            ui.id().with(("graph_node", &node.id)),
            egui::Sense::click_and_drag(),
        );
        if node_resp.dragged_by(egui::PointerButton::Primary) {
            let d = node_resp.drag_delta() / zoom;
            node_moves.push((node.id.clone(), [node.pos[0] + d.x, node.pos[1] + d.y]));
            ui.ctx().set_cursor_icon(egui::CursorIcon::Grabbing);
        } else if node_resp.dragged_by(egui::PointerButton::Secondary)
            || node_resp.dragged_by(egui::PointerButton::Middle)
        {
            pan_delta += node_resp.drag_delta();
            ui.ctx().set_cursor_icon(egui::CursorIcon::Grabbing);
        } else if node_resp.hovered() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::Grab);
        }

        if node_resp.clicked() {
            next_selection = Some(GraphSelection::Node(node.id.clone()));
        }

        if let GraphNodeKind::PhysicsModule(mod_id) = &node.kind {
            if node_resp.secondary_clicked() {
                if let Some(pos) = node_resp.interact_pointer_pos() {
                    ctx_menu = Some((mod_id.clone(), pos));
                    just_opened_ctx = true;
                    next_selection = Some(GraphSelection::Node(node.id.clone()));
                }
            }
            let header_h = NODE_HEADER_H * zoom;
            let close_rect = Rect::from_center_size(
                Pos2::new(rect.right() - 9.0_f32 * zoom, rect.top() + header_h * 0.5_f32),
                Vec2::splat((14.0_f32 * zoom).max(11.0_f32)),
            );
            let close_resp = ui
                .interact(close_rect, ui.id().with(("graph_rm", mod_id)), egui::Sense::click())
                .on_hover_text("Remove physics block");
            let (_, _, header_fg) = header_palette(&node.accent_category, tokens);
            if close_resp.hovered() {
                painter.rect_filled(
                    close_rect,
                    CornerRadius::same(2),
                    Color32::from_rgba_unmultiplied(0, 0, 0, 55),
                );
                ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
            }
            painter.text(
                close_rect.center(),
                egui::Align2::CENTER_CENTER,
                "×",
                FontId::proportional((11.0_f32 * zoom).max(9.0_f32)),
                header_fg.gamma_multiply(if close_resp.hovered() { 1.0_f32 } else { 0.8_f32 }),
            );
            if close_resp.clicked() {
                remove_module_id = Some(mod_id.clone());
                next_selection = None;
            }
        }
    }

    if pan_delta != Vec2::ZERO {
        state.graph.pan[0] += pan_delta.x;
        state.graph.pan[1] += pan_delta.y;
    }
    for (id, pos) in node_moves {
        state.graph.set_node_pos(&id, pos);
    }
    if let Some(sel) = next_selection {
        state.graph.selection = sel;
    }
    if let Some(mod_id) = remove_module_id {
        state.remove_block_by_id(&mod_id);
        state.sync_graph();
    }
    if let Some((ref mod_id, pos)) = ctx_menu {
        let mut close = ui.input(|i| i.key_pressed(egui::Key::Escape));
        let area_resp = egui::Area::new(egui::Id::new("graph_node_ctx_area"))
            .fixed_pos(pos)
            .order(egui::Order::Foreground)
            .show(ui.ctx(), |ui| {
                egui::Frame::new()
                    .fill(tokens.elevated)
                    .stroke(Stroke::new(1.0_f32, tokens.active_border))
                    .corner_radius(CornerRadius::same(2))
                    .inner_margin(egui::Margin::same(4))
                    .show(ui, |ui| {
                        ui.set_min_width(185.0_f32);
                        if ui.button("Configure Module Parameters...").clicked() {
                            state.config_modal_module_id = Some(mod_id.clone());
                            close = true;
                        }
                        if ui.button("Auto-Layout Graph").clicked() {
                            state.graph.auto_layout();
                            close = true;
                        }
                        ui.separator();
                        if ui.button("Remove Module").clicked() {
                            state.remove_block_by_id(mod_id);
                            state.sync_graph();
                            close = true;
                        }
                    });
            });
        let outside = ui.input(|i| {
            i.pointer.any_click()
                && i.pointer.interact_pos().is_some_and(|p| !area_resp.response.rect.contains(p))
        });
        if close || (outside && !just_opened_ctx) {
            ctx_menu = None;
        }
    }
    ui.data_mut(|d| {
        if let Some(m) = ctx_menu { d.insert_temp(menu_id, m); } else { d.remove::<(String, Pos2)>(menu_id); }
    });
}

fn draw_subtle_grid(painter: &egui::Painter, rect: Rect, pan: [f32; 2], grid_color: Color32) {
    let stroke = Stroke::new(1.0_f32, grid_color);
    let ox = pan[0].rem_euclid(GRID_STEP);
    let oy = pan[1].rem_euclid(GRID_STEP);

    let mut x = rect.left() + ox;
    while x <= rect.right() {
        painter.line_segment(
            [Pos2::new(x, rect.top()), Pos2::new(x, rect.bottom())],
            stroke,
        );
        x += GRID_STEP;
    }
    let mut y = rect.top() + oy;
    while y <= rect.bottom() {
        painter.line_segment(
            [Pos2::new(rect.left(), y), Pos2::new(rect.right(), y)],
            stroke,
        );
        y += GRID_STEP;
    }
}

#[allow(clippy::too_many_arguments)]
fn draw_node_card(
    painter: &egui::Painter,
    node: &GraphNode,
    rect: Rect,
    zoom: f32,
    is_selected: bool,
    is_hovered: bool,
    is_opt_stub: bool,
    tokens: ThemeTokens,
) {
    let radius = CornerRadius::same(2);
    let (accent, header_bg, header_fg) = header_palette(&node.accent_category, tokens);
    let header_h = NODE_HEADER_H * zoom;
    let header_rect =
        Rect::from_min_max(rect.min, Pos2::new(rect.right(), (rect.top() + header_h).min(rect.bottom())));

    painter.rect_filled(rect, radius, tokens.panel);
    painter.rect_filled(header_rect, CornerRadius { nw: 2, ne: 2, sw: 0, se: 0 }, header_bg);
    painter.rect_filled(
        Rect::from_min_max(rect.min, Pos2::new(rect.right(), (rect.top() + 2.0_f32).min(header_rect.bottom()))),
        CornerRadius { nw: 2, ne: 2, sw: 0, se: 0 },
        accent,
    );
    painter.rect_filled(
        Rect::from_min_max(rect.min, Pos2::new(rect.left() + 3.0_f32, header_rect.bottom())),
        CornerRadius::ZERO,
        accent,
    );

    let border_col = if is_selected || is_hovered {
        accent
    } else if is_opt_stub {
        tokens.active_border
    } else {
        accent.gamma_multiply(0.55_f32)
    };
    let border_w = if is_selected { 1.6_f32 } else if is_hovered { 1.3_f32 } else { 1.0_f32 };
    if is_opt_stub && !is_selected && !is_hovered {
        draw_dashed_rect(painter, rect, Stroke::new(border_w, border_col));
    } else {
        painter.rect_stroke(rect, radius, Stroke::new(border_w, border_col), StrokeKind::Inside);
    }

    let is_physics = matches!(node.kind, GraphNodeKind::PhysicsModule(_));
    let title_right_pad = if is_physics { 18.0_f32 * zoom } else { 6.0_f32 * zoom };
    let title_clip = Rect::from_min_max(
        Pos2::new(header_rect.left() + 7.0_f32 * zoom, header_rect.top()),
        Pos2::new((header_rect.right() - title_right_pad).max(header_rect.left() + 12.0_f32), header_rect.bottom()),
    );
    painter.with_clip_rect(title_clip).text(
        Pos2::new(header_rect.left() + 7.0_f32 * zoom, header_rect.center().y + 0.5_f32),
        egui::Align2::LEFT_CENTER,
        &node.title,
        FontId::proportional((10.5_f32 * zoom).max(8.5_f32)),
        header_fg,
    );

    let body_rect = Rect::from_min_max(Pos2::new(rect.left(), header_rect.bottom()), rect.max);
    let label_font = FontId::monospace((8.8_f32 * zoom).max(7.2_f32));
    let sub_clip = body_rect.shrink2(Vec2::new(7.0_f32 * zoom, 1.0_f32));

    if matches!(node.kind, GraphNodeKind::CoupledMatrix) {
        painter.with_clip_rect(sub_clip).text(
            Pos2::new(sub_clip.center().x, body_rect.top() + 6.5_f32 * zoom),
            egui::Align2::CENTER_CENTER,
            &node.subtitle,
            FontId::monospace((8.3_f32 * zoom).max(6.8_f32)),
            tokens.text_muted,
        );
    } else if node.in_ports.is_empty() && node.out_ports.len() == 1 && body_rect.height() >= 24.0_f32 * zoom {
        painter.with_clip_rect(sub_clip).text(
            Pos2::new(sub_clip.left(), body_rect.top() + body_rect.height() * 0.30_f32),
            egui::Align2::LEFT_CENTER,
            &node.subtitle,
            FontId::monospace((8.5_f32 * zoom).max(7.0_f32)),
            tokens.text_muted,
        );
    } else if node.in_ports.len() <= 1 && node.out_ports.len() <= 1 {
        let sub_y = if body_rect.height() >= 24.0_f32 * zoom {
            body_rect.top() + body_rect.height() * 0.30_f32
        } else {
            body_rect.center().y
        };
        painter.with_clip_rect(sub_clip).text(
            Pos2::new(sub_clip.center().x, sub_y),
            egui::Align2::CENTER_CENTER,
            &node.subtitle,
            FontId::monospace((8.5_f32 * zoom).max(7.0_f32)),
            tokens.text_muted,
        );
    }

    for (idx, &port) in node.in_ports.iter().enumerate() {
        let p = port_position(node, rect, true, idx, node.in_ports.len(), zoom);
        let col = port_color(port);
        painter.circle_filled(p, PORT_RADIUS * zoom.max(0.75_f32), col);
        painter.circle_stroke(p, PORT_RADIUS * zoom.max(0.75_f32), Stroke::new(1.0_f32, tokens.canvas));
        if body_rect.height() >= 24.0_f32 * zoom || node.in_ports.len() > 1 {
            painter.with_clip_rect(body_rect).text(
                Pos2::new(p.x + 6.5_f32 * zoom, p.y),
                egui::Align2::LEFT_CENTER,
                port.label(),
                label_font.clone(),
                tokens.text_muted,
            );
        }
    }

    for (idx, &port) in node.out_ports.iter().enumerate() {
        let p = port_position(node, rect, false, idx, node.out_ports.len(), zoom);
        let col = port_color(port);
        painter.circle_filled(p, PORT_RADIUS * zoom.max(0.75_f32), col);
        painter.circle_stroke(p, PORT_RADIUS * zoom.max(0.75_f32), Stroke::new(1.0_f32, tokens.canvas));
        if body_rect.height() >= 24.0_f32 * zoom || !matches!(node.kind, GraphNodeKind::PhysicsModule(_)) {
            painter.with_clip_rect(body_rect).text(
                Pos2::new(p.x - 6.5_f32 * zoom, p.y),
                egui::Align2::RIGHT_CENTER,
                port.label(),
                label_font.clone(),
                tokens.text_primary.gamma_multiply(0.88_f32),
            );
        }
    }

    if !node.badges.is_empty() && !matches!(node.kind, GraphNodeKind::CoupledMatrix) {
        let badge = &node.badges[0];
        let badge_col = if badge.contains("open") || badge.contains("No Energy") {
            CRIMSON_RED
        } else if badge.contains("Check") {
            AMBER_GOLD
        } else {
            tokens.text_muted
        };
        let badge_pos = Pos2::new(rect.right() - 5.0_f32 * zoom, rect.bottom() - 2.0_f32 * zoom);
        if body_rect.height() >= 28.0_f32 * zoom && badge.contains("No Energy") {
            painter.with_clip_rect(body_rect).text(
                badge_pos,
                egui::Align2::RIGHT_BOTTOM,
                badge,
                FontId::monospace((7.5_f32 * zoom).max(6.5_f32)),
                badge_col,
            );
        }
    }
}

fn node_size(node: &GraphNode, physics_count: usize) -> Vec2 {
    match node.kind {
        GraphNodeKind::Cad => Vec2::new(152.0_f32, 48.0_f32),
        GraphNodeKind::HexCore => Vec2::new(152.0_f32, 48.0_f32),
        GraphNodeKind::PhysicsModule(_) => {
            let h = if physics_count >= 4 {
                38.0_f32
            } else if physics_count == 3 {
                46.0_f32
            } else {
                48.0_f32
            };
            Vec2::new(190.0_f32, h)
        }
        GraphNodeKind::CoupledMatrix => {
            let h = (NODE_HEADER_H + 14.0_f32 + (node.in_ports.len().max(1) as f32) * 13.0_f32)
                .max(56.0_f32);
            Vec2::new(166.0_f32, h)
        }
        GraphNodeKind::ShmRing => Vec2::new(156.0_f32, 48.0_f32),
        GraphNodeKind::OptimizationLoop => Vec2::new(156.0_f32, 40.0_f32),
    }
}

fn port_position(
    node: &GraphNode,
    rect: Rect,
    is_input: bool,
    port_idx: usize,
    port_count: usize,
    zoom: f32,
) -> Pos2 {
    let raw_body_top = rect.top() + NODE_HEADER_H * zoom;
    let raw_body_h = (rect.height() - NODE_HEADER_H * zoom).max(12.0_f32 * zoom);
    let (zone_top, zone_h) = if matches!(node.kind, GraphNodeKind::CoupledMatrix) {
        let reserve = 12.0_f32 * zoom;
        (raw_body_top + reserve, (raw_body_h - reserve).max(10.0_f32 * zoom))
    } else if raw_body_h >= 24.0_f32 * zoom && node.in_ports.len() <= 1 && node.out_ports.len() <= 1 {
        let reserve = raw_body_h * 0.44_f32;
        (raw_body_top + reserve, (raw_body_h - reserve).max(10.0_f32 * zoom))
    } else {
        (raw_body_top, raw_body_h)
    };
    let frac = (port_idx as f32 + 0.5_f32) / (port_count.max(1) as f32);
    Pos2::new(
        if is_input { rect.left() } else { rect.right() },
        zone_top + zone_h * frac,
    )
}

fn header_palette(accent_category: &str, tokens: ThemeTokens) -> (Color32, Color32, Color32) {
    let accent = match accent_category {
        "cad" => ELECTRIC_BLUE,
        "mesh" => ACID_LIME,
        "energy" => AMBER_GOLD,
        "radiation" => ROSE_RED,
        "species" => Color32::from_rgb(0xA5, 0x46, 0x7C),
        "solver" => ELECTRIC_VIOLET,
        "mhd" => Color32::from_rgb(0x5B, 0x74, 0xD6),
        "shm" => Color32::from_rgb(0x5C, 0x67, 0x80),
        "opt" => tokens.active_border,
        _ => Color32::from_rgb(0x6D, 0x78, 0x8E),
    };
    let bg = blend_color(tokens.panel, accent, 0.24_f32);
    let fg = if accent_category == "opt" { tokens.text_muted } else { tokens.text_primary };
    (accent, bg, fg)
}

fn port_color(port: PortType) -> Color32 {
    match port {
        PortType::Geometry => ELECTRIC_BLUE,
        PortType::Mesh => ACID_LIME,
        PortType::FlowUp => Color32::from_rgb(0x8A, 0x97, 0xAD),
        PortType::EnergyCht => AMBER_GOLD,
        PortType::Radiation => ROSE_RED,
        PortType::Species => VIBRANT_PINK,
        PortType::Electromagnetics => ELECTRIC_BLUE_TINT,
        PortType::CoupledState => ELECTRIC_VIOLET,
    }
}

fn eval_cubic_bezier(pts: [Pos2; 4], t: f32) -> Pos2 {
    let inv = 1.0_f32 - t;
    let b0 = inv * inv * inv;
    let b1 = 3.0_f32 * inv * inv * t;
    let b2 = 3.0_f32 * inv * t * t;
    let b3 = t * t * t;
    Pos2::new(
        b0 * pts[0].x + b1 * pts[1].x + b2 * pts[2].x + b3 * pts[3].x,
        b0 * pts[0].y + b1 * pts[1].y + b2 * pts[2].y + b3 * pts[3].y,
    )
}

fn distance_to_cubic_bezier(p: Pos2, pts: [Pos2; 4], steps: usize) -> f32 {
    let mut best = f32::INFINITY;
    let mut prev = pts[0];
    for i in 1..=steps {
        let t = (i as f32) / (steps as f32);
        let curr = eval_cubic_bezier(pts, t);
        let d = distance_to_segment(p, prev, curr);
        if d < best {
            best = d;
        }
        prev = curr;
    }
    best
}

fn distance_to_segment(p: Pos2, a: Pos2, b: Pos2) -> f32 {
    let ab = b - a;
    let len_sq = ab.length_sq();
    if len_sq <= 1.0e-6_f32 {
        return p.distance(a);
    }
    let t = ((p - a).dot(ab) / len_sq).clamp(0.0_f32, 1.0_f32);
    p.distance(a + ab * t)
}

fn draw_dashed_bezier(painter: &egui::Painter, pts: [Pos2; 4], stroke: Stroke) {
    let steps = 20usize;
    for i in (0..steps).step_by(2) {
        let t0 = (i as f32) / (steps as f32);
        let t1 = ((i + 1) as f32) / (steps as f32);
        painter.line_segment([eval_cubic_bezier(pts, t0), eval_cubic_bezier(pts, t1)], stroke);
    }
}

fn draw_dashed_rect(painter: &egui::Painter, rect: Rect, stroke: Stroke) {
    let edges = [
        (rect.left_top(), rect.right_top()),
        (rect.right_top(), rect.right_bottom()),
        (rect.right_bottom(), rect.left_bottom()),
        (rect.left_bottom(), rect.left_top()),
    ];
    let dash = 5.0_f32;
    let gap = 4.0_f32;
    for (a, b) in edges {
        let vec = b - a;
        let total = vec.length();
        if total <= 1.0e-3_f32 {
            continue;
        }
        let dir = vec / total;
        let mut s = 0.0_f32;
        while s < total {
            let e = (s + dash).min(total);
            painter.line_segment([a + dir * s, a + dir * e], stroke);
            s += dash + gap;
        }
    }
}
