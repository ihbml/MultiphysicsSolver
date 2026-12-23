//! Right collapsible panel: Blender-style Scene Outliner (top) + Patch / Spatial Rule / Gizmo Inspector (bottom).

use egui::{RichText, Stroke};

use crate::state::spatial_rules::BcKind;
use crate::state::CockpitState;
use crate::ui::context_menu::{assign_patch_flow_bc, assign_patch_thermal_bc, THERMAL_BC_MODES};
use crate::ui::theme::{
    current_tokens, matte_toggle, AMBER_GOLD, CRIMSON_RED, ELECTRIC_BLUE_TINT, EMERALD_OK,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum InspectorTab {
    PatchRules,
    Gizmos,
}

pub fn draw_outliner_and_inspector(ctx: &egui::Context, state: &mut CockpitState) {
    if state.zen_mode
        || !state.show_right_panel
        || matches!(
            state.tab,
            crate::state::WorkspaceTab::Solve | crate::state::WorkspaceTab::Meshing
        )
    {
        return;
    }

    let t = current_tokens(ctx);
    egui::SidePanel::right("cfd_right_panel")
        .resizable(true)
        .default_width(270.0)
        .width_range(220.0..=380.0)
        .frame(
            egui::Frame::new()
                .fill(t.panel)
                .stroke(Stroke::new(1.0_f32, t.hairline))
                .inner_margin(egui::Margin::same(8)),
        )
        .show(ctx, |ui| {
            // Top section: Scene Outliner
            let any_hidden = state.patches.iter().any(|p| !p.visible);
            let mut show_all_clicked = false;
            ui.horizontal(|ui| {
                ui.label(RichText::new("Scene Outliner").strong().size(12.5).color(t.text_primary));
                if any_hidden {
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.small_button("Show All").clicked() {
                            show_all_clicked = true;
                        }
                    });
                }
            });
            ui.separator();

            let filter_id = egui::Id::new("outliner_filter_query");
            let mut filter_query = ui
                .data_mut(|d| d.get_temp::<String>(filter_id).unwrap_or_default());
            if state.patches.len() > 6 {
                ui.add(
                    egui::TextEdit::singleline(&mut filter_query)
                        .hint_text("Filter patches...")
                        .desired_width(ui.available_width()),
                );
            }
            let filter_lc = filter_query.trim().to_ascii_lowercase();
            ui.data_mut(|d| d.insert_temp(filter_id, filter_query));

            if show_all_clicked {
                for p in &mut state.patches {
                    p.visible = true;
                }
                state.face_style_dirty = true;
                state.viewport_dirty = true;
            }

            egui::ScrollArea::vertical()
                .id_salt("outliner_scroll")
                .max_height((ui.available_height() * 0.34).max(110.0))
                .show(ui, |ui| {
                    egui::CollapsingHeader::new(
                        RichText::new(format!("Assembly - {}", state.surface.name))
                            .size(11.0)
                            .color(t.text_primary),
                    )
                    .default_open(true)
                    .show(ui, |ui| {
                        let mut clicked_patch: Option<u32> = None;
                        let mut synth_patch: Option<u32> = None;
                        let mut isolate_patch: Option<u32> = None;
                        let mut ctx_show_all = false;
                        let mut vis_changed = false;
                        let mut thermal_assign: Option<(u32, &'static str)> = None;
                        let mut flow_assign: Option<(u32, BcKind)> = None;
                        let mut open_energy_cfg = false;
                        let patch_iso_id = state.patches.iter().find(|row| {
                            state.patches.len() > 1
                                && state.patches.iter().all(|r2| (r2.id == row.id) == r2.visible)
                        }).map(|row| row.id);
                        for p in &mut state.patches {
                            if !filter_lc.is_empty() && !p.name.to_ascii_lowercase().contains(&filter_lc) {
                                continue;
                            }
                            let pid = p.id;
                            let is_sel = state.selected_patch == Some(pid);
                            let is_iso = patch_iso_id == Some(pid);
                            let conflict = state.spatial_rules.group_has_conflict(pid);
                            ui.horizontal(|ui| {
                                let (eye_rect, eye_resp) = ui.allocate_exact_size(
                                    egui::vec2(16.0, 14.0),
                                    egui::Sense::click(),
                                );
                                let eye_col = if conflict {
                                    CRIMSON_RED
                                } else if p.visible {
                                    ELECTRIC_BLUE_TINT
                                } else {
                                    t.text_muted
                                };
                                draw_eye_icon(ui.painter(), eye_rect.center(), p.visible, eye_col);
                                if eye_resp.on_hover_text(if p.visible { "Hide patch" } else { "Show patch" }).clicked() {
                                    p.visible = !p.visible;
                                    vis_changed = true;
                                }
                                let txt = RichText::new(&p.name).size(11.0).color(if conflict {
                                    CRIMSON_RED
                                } else if is_sel {
                                    ELECTRIC_BLUE_TINT
                                } else if p.visible {
                                    t.text_primary
                                } else {
                                    t.text_muted
                                });
                                let lbl_resp = ui.selectable_label(is_sel, txt);
                                if lbl_resp.clicked() {
                                    clicked_patch = Some(pid);
                                }
                                lbl_resp.context_menu(|ui| {
                                    let sel_lbl = if is_sel {
                                        "Deselect Patch"
                                    } else {
                                        "Select Patch"
                                    };
                                    if ui.button(sel_lbl).clicked() {
                                        clicked_patch = Some(pid);
                                        ui.close_menu();
                                    }
                                    if ui.button("Toggle Visibility").clicked() {
                                        p.visible = !p.visible;
                                        vis_changed = true;
                                        ui.close_menu();
                                    }
                                    let iso_lbl = if is_iso { "Show All Patches" } else { "Isolate" };
                                    if ui.button(iso_lbl).clicked() {
                                        if is_iso {
                                            ctx_show_all = true;
                                        } else {
                                            isolate_patch = Some(pid);
                                        }
                                        ui.close_menu();
                                    }
                                    if ui.button("Synthesize Spatial Rule").clicked() {
                                        synth_patch = Some(pid);
                                        ui.close_menu();
                                    }
                                    ui.separator();
                                    ui.menu_button("Assign Thermal BC", |ui| {
                                        for mode in THERMAL_BC_MODES {
                                            if ui.button(mode).clicked() {
                                                thermal_assign = Some((pid, mode));
                                                ui.close_menu();
                                            }
                                        }
                                    });
                                    ui.menu_button("Assign Flow BC", |ui| {
                                        for (label, kind) in [
                                            ("Inlet", BcKind::Inlet),
                                            ("Outlet", BcKind::Outlet),
                                            ("Wall", BcKind::Wall),
                                            ("CHT", BcKind::ChtWall),
                                        ] {
                                            if ui.button(label).clicked() {
                                                flow_assign = Some((pid, kind));
                                                ui.close_menu();
                                            }
                                        }
                                    });
                                    ui.separator();
                                    if ui.button("Configure Energy Module...").clicked() {
                                        open_energy_cfg = true;
                                        ui.close_menu();
                                    }
                                });
                                ui.with_layout(
                                    egui::Layout::right_to_left(egui::Align::Center),
                                    |ui| {
                                        ui.label(
                                            RichText::new(format!("{}", p.triangle_count))
                                                .monospace()
                                                .size(9.5)
                                                .color(t.text_muted),
                                        );
                                    },
                                );
                            });
                        }
                        if ctx_show_all {
                            for p in &mut state.patches {
                                p.visible = true;
                            }
                            vis_changed = true;
                        } else if let Some(iso_pid) = isolate_patch {
                            for p in &mut state.patches {
                                p.visible = p.id == iso_pid;
                            }
                            vis_changed = true;
                        }
                        if vis_changed {
                            state.face_style_dirty = true;
                            state.viewport_dirty = true;
                        }
                        if let Some(pid) = clicked_patch {
                            let next = if state.selected_patch == Some(pid) {
                                None
                            } else {
                                Some(pid)
                            };
                            state.select_patch(next);
                        }
                        if let Some(pid) = synth_patch {
                            state.select_patch(Some(pid));
                            state.spatial_rules.propose_from_patch(pid);
                        }
                        if let Some((pid, mode)) = thermal_assign {
                            assign_patch_thermal_bc(state, pid, mode);
                        }
                        if let Some((pid, kind)) = flow_assign {
                            assign_patch_flow_bc(state, pid, kind);
                        }
                        if open_energy_cfg {
                            state.config_modal_module_id = Some("Energy".into());
                        }
                    });
                });

            ui.add_space(6.0);
            ui.separator();

            // Inspector sub-mode selector
            let tab_id = ui.id().with("inspector_tab");
            let mut active_tab = ui
                .data_mut(|d| *d.get_temp_mut_or(tab_id, InspectorTab::PatchRules));
            ui.horizontal(|ui| {
                if matte_toggle(ui, active_tab == InspectorTab::PatchRules, "Patch & Rules")
                    .clicked()
                {
                    active_tab = InspectorTab::PatchRules;
                }
                if matte_toggle(ui, active_tab == InspectorTab::Gizmos, "3D Gizmos").clicked() {
                    active_tab = InspectorTab::Gizmos;
                }
            });
            ui.data_mut(|d| d.insert_temp(tab_id, active_tab));
            ui.add_space(4.0);

            egui::ScrollArea::vertical()
                .id_salt("inspector_body_scroll")
                .show(ui, |ui| match active_tab {
                    InspectorTab::PatchRules => draw_patch_and_rules_inspector(ui, state),
                    InspectorTab::Gizmos => draw_gizmos_inspector(ui, state),
                });
        });
}

fn draw_patch_and_rules_inspector(ui: &mut egui::Ui, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let header = match state.selected_patch {
        Some(id) => state
            .patches
            .iter()
            .find(|p| p.id == id)
            .map(|p| format!("Patch Inspector - {}", p.name))
            .unwrap_or_else(|| "Patch Inspector".into()),
        None => "Geometry Audit & Spatial Rules".into(),
    };
    ui.label(RichText::new(header).strong().size(11.5).color(t.text_primary));
    ui.add_space(4.0);

    egui::Grid::new("inspector_kv_grid")
        .num_columns(2)
        .spacing([10.0, 3.0])
        .show(ui, |ui| {
            if let Some(pid) = state.selected_patch {
                if let Some(pm) = state.spatial_rules.patch_metrics.iter().find(|m| m.group == pid)
                {
                    kv_row(ui, "Patch ID", &format!("{}", pm.group));
                    kv_row(ui, "Area", &format!("{:.1} mm²", pm.area_m2 * 1e6));
                    kv_row(ui, "Triangles", &format!("{}", pm.tri_count));
                    kv_row(
                        ui,
                        "Normal",
                        &format!(
                            "({:.2}, {:.2}, {:.2})",
                            pm.mean_normal.x, pm.mean_normal.y, pm.mean_normal.z
                        ),
                    );
                }
            }
            let wt = state.surface.open_edge_count == 0;
            ui.label(RichText::new("Watertight").size(10.5).color(t.text_muted));
            ui.label(
                RichText::new(if wt { "YES (0 open)" } else { "NO — LEAK" })
                    .monospace()
                    .size(10.5)
                    .color(if wt { EMERALD_OK } else { CRIMSON_RED }),
            );
            ui.end_row();
            kv_row(ui, "Vertices", &format!("{}", state.surface.vertex_count()));
            kv_row(ui, "Triangles", &format!("{}", state.surface.triangle_count()));
            let bmin = state.surface.aabb_min;
            let bmax = state.surface.aabb_max;
            kv_row(
                ui,
                "Bounds [m]",
                &format!(
                    "{:.3} × {:.3} × {:.3}",
                    bmax[0] - bmin[0],
                    bmax[1] - bmin[1],
                    bmax[2] - bmin[2]
                ),
            );
        });

    ui.add_space(6.0);
    // Live Spatial-Rule DSL Editor (adapted from `CAEVisOpus55Max.txt` rules/dsl.rs)
    ui.label(RichText::new("Spatial Rule DSL (live preview)").size(10.0).color(t.text_muted));
    let dsl_resp = ui.add(
        egui::TextEdit::multiline(&mut state.spatial_rules.custom_dsl_text)
            .font(egui::FontId::monospace(9.5))
            .hint_text("normal.x < -0.9 and abs(x - bbox.x_min) < 1e-2")
            .desired_rows(2)
            .desired_width(ui.available_width()),
    );
    if dsl_resp.changed() {
        let focus = state.focused_rule_id.clone();
        state.spatial_rules.recompute_styles(focus.as_deref());
        state.face_style_dirty = true;
        state.viewport_dirty = true;
    }
    if let Some(err) = &state.spatial_rules.custom_dsl_error {
        ui.label(RichText::new(err).monospace().size(9.0).color(CRIMSON_RED));
    } else if !state.spatial_rules.custom_dsl_text.trim().is_empty() {
        ui.horizontal(|ui| {
            ui.label(
                RichText::new(format!("{} triangles matched", state.spatial_rules.custom_dsl_matches))
                    .monospace()
                    .size(9.5)
                    .color(ELECTRIC_BLUE_TINT),
            );
            if ui.small_button("Commit DSL").clicked() {
                let n = state.spatial_rules.rules.len() + 1;
                if let Some(id) = state.spatial_rules.commit_custom_dsl(format!("DSL_Rule_{n}"), BcKind::Wall) {
                    state.focused_rule_id = Some(id);
                    state.face_style_dirty = true;
                    state.previz_dirty = true;
                    state.viewport_dirty = true;
                    state.sync_graph();
                }
            }
        });
    }

    ui.add_space(6.0);
    // SmartSpatialRuleSynth authoring controls
    if let Some(pid) = state.selected_patch {
        if ui
            .small_button("Synthesize Spatial Rule from Patch")
            .clicked()
        {
            state.spatial_rules.propose_from_patch(pid);
        }
    }
    let mut commit_req = false;
    if let Some(prop) = &state.spatial_rules.proposed {
        ui.add_space(4.0);
        egui::Frame::new()
            .fill(t.elevated)
            .stroke(Stroke::new(1.0_f32, ELECTRIC_BLUE_TINT))
            .inner_margin(egui::Margin::same(6))
            .show(ui, |ui| {
                ui.label(
                    RichText::new(format!(
                        "Proposed Rule ({:.0}% conf · {} faces)",
                        prop.confidence, prop.matched_faces
                    ))
                    .size(10.0)
                    .color(ELECTRIC_BLUE_TINT),
                );
                ui.label(RichText::new(&prop.rhai).monospace().size(9.5).color(t.text_primary));
                if ui.small_button("Commit Rule").clicked() {
                    commit_req = true;
                }
            });
    }
    if commit_req {
        let name = state
            .spatial_rules
            .proposed
            .as_ref()
            .map(|p| format!("Rule_{}", p.patch_name))
            .unwrap_or_else(|| "Rule_New".into());
        if let Some(id) = state.spatial_rules.commit_proposed(name, BcKind::Wall) {
            state.focused_rule_id = Some(id);
            state.face_style_dirty = true;
            state.previz_dirty = true;
            state.viewport_dirty = true;
            state.sync_graph();
        }
    }

    ui.add_space(8.0);
    ui.separator();
    ui.horizontal(|ui| {
        ui.label(RichText::new("Active Spatial Rules").strong().size(11.0));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui
                .small_button("Test Overlap")
                .on_hover_text("Inject a duplicate rule to verify #EF233C conflict highlighting")
                .clicked()
            {
                state.spatial_rules.add_demo_overlap_conflict();
                state.face_style_dirty = true;
                state.previz_dirty = true;
                state.viewport_dirty = true;
                state.sync_graph();
            }
        });
    });

    if !state.spatial_rules.overlaps.is_empty() {
        for ov in &state.spatial_rules.overlaps {
            ui.label(
                RichText::new(format!(
                    "CONFLICT patch {}: {} vs {} ({} tris)",
                    ov.face_group, ov.rule_a, ov.rule_b, ov.tri_count
                ))
                .monospace()
                .size(9.5)
                .color(CRIMSON_RED),
            );
        }
    }

    let mut rules_changed = false;
    let mut remove_rule: Option<String> = None;
    for r in &mut state.spatial_rules.rules {
        ui.horizontal(|ui| {
            if ui.checkbox(&mut r.enabled, "").changed() {
                rules_changed = true;
            }
            let focused = state.focused_rule_id.as_deref() == Some(r.id.as_str());
            if ui
                .selectable_label(
                    focused,
                    RichText::new(format!("[{}] {}", r.kind.short_tag(), r.name)).size(10.5),
                )
                .clicked()
            {
                state.focused_rule_id = if focused { None } else { Some(r.id.clone()) };
                rules_changed = true;
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.small_button("×").clicked() {
                    remove_rule = Some(r.id.clone());
                }
            });
        });
        if state.focused_rule_id.as_deref() == Some(r.id.as_str()) {
            ui.label(RichText::new(&r.rhai_preview).monospace().size(9.0).color(t.text_muted));
            if let Some(v) = &mut r.velocity_ms {
                ui.horizontal(|ui| {
                    ui.label(RichText::new("v [m/s]").size(10.0).color(t.text_muted));
                    if ui.add(egui::DragValue::new(v).range(0.0..=500.0).speed(0.5)).changed() {
                        rules_changed = true;
                    }
                });
            }
            if let Some(tv) = &mut r.temperature_k {
                ui.horizontal(|ui| {
                    ui.label(RichText::new("T [K]").size(10.0).color(t.text_muted));
                    if ui.add(egui::DragValue::new(tv).range(100.0..=3000.0).speed(2.0)).changed() {
                        rules_changed = true;
                    }
                });
            }
        }
    }
    if let Some(id) = remove_rule {
        state.spatial_rules.remove_rule(&id);
        if state.focused_rule_id.as_deref() == Some(id.as_str()) {
            state.focused_rule_id = None;
        }
        rules_changed = true;
    }
    if rules_changed {
        let focus = state.focused_rule_id.clone();
        state.spatial_rules.recompute_styles(focus.as_deref());
        state.face_style_dirty = true;
        state.previz_dirty = true;
        state.viewport_dirty = true;
        state.sync_graph();
    }
}

fn draw_gizmos_inspector(ui: &mut egui::Ui, state: &mut CockpitState) {
    let t = current_tokens(ui.ctx());
    let mut dirty = false;
    dirty |= ui.checkbox(&mut state.gizmos.show_any, "Show 3D Gizmos in Viewport").changed();
    ui.add_space(4.0);

    // 1. Farfield Domain Box
    dirty |= ui.checkbox(&mut state.gizmos.farfield.enabled, "Farfield Box (multiples of L)").changed();
    if state.gizmos.farfield.enabled {
        let ff = &mut state.gizmos.farfield;
        ui.horizontal(|ui| {
            ui.label(RichText::new("Up/Down").size(10.0).color(t.text_muted));
            dirty |= ui.add(egui::DragValue::new(&mut ff.upstream_l).range(0.5..=20.0).speed(0.25)).changed();
            dirty |= ui.add(egui::DragValue::new(&mut ff.downstream_l).range(0.5..=30.0).speed(0.25)).changed();
        });
        ui.horizontal(|ui| {
            ui.label(RichText::new("Lateral").size(10.0).color(t.text_muted));
            dirty |= ui.add(egui::DragValue::new(&mut ff.lateral_l).range(0.5..=15.0).speed(0.25)).changed();
            dirty |= ui.checkbox(&mut ff.snap_quarter_l, "1/4 L snap").changed();
        });
        let br = ff.blockage_ratio_pct(state.surface.aabb_min, state.surface.aabb_max);
        ui.label(
            RichText::new(format!("Blockage ratio: {br:.2}%"))
                .monospace()
                .size(10.0)
                .color(if br > 5.0 { AMBER_GOLD } else { EMERALD_OK }),
        );
    }

    ui.separator();
    // 2. MRF Rotor Zone
    dirty |= ui.checkbox(&mut state.gizmos.mrf.enabled, "MRF Rotor Cylinder").changed();
    if state.gizmos.mrf.enabled {
        let mrf = &mut state.gizmos.mrf;
        ui.horizontal(|ui| {
            ui.label(RichText::new("RPM").size(10.0).color(t.text_muted));
            dirty |= ui.add(egui::DragValue::new(&mut mrf.rpm).range(0.0..=100_000.0).speed(100.0)).changed();
        });
        ui.horizontal(|ui| {
            ui.label(RichText::new("Radius [m]").size(10.0).color(t.text_muted));
            dirty |= ui.add(egui::DragValue::new(&mut mrf.radius_m).range(0.005..=5.0).speed(0.002)).changed();
        });
        let m_tip = mrf.tip_mach();
        let m_col = if m_tip > 0.85 {
            CRIMSON_RED
        } else if m_tip > 0.70 {
            AMBER_GOLD
        } else {
            EMERALD_OK
        };
        ui.label(
            RichText::new(format!(
                "U_tip={:.1} m/s | M_tip={m_tip:.2} | M_hel={:.2} | BPF={:.0} Hz",
                mrf.tip_speed_ms(),
                mrf.helical_mach(),
                mrf.bpf_hz()
            ))
            .monospace()
            .size(9.5)
            .color(m_col),
        );
    }

    ui.separator();
    // 3. DPM Spray, FWH Mics, Porous Axes
    dirty |= ui.checkbox(&mut state.gizmos.dpm.enabled, "DPM Spray Cone").changed();
    if state.gizmos.dpm.enabled {
        ui.horizontal(|ui| {
            ui.label(RichText::new("Angle / d32").size(10.0).color(t.text_muted));
            dirty |= ui.add(egui::DragValue::new(&mut state.gizmos.dpm.half_angle_deg).range(2.0..=60.0)).changed();
            dirty |= ui.add(egui::DragValue::new(&mut state.gizmos.dpm.d32_um).range(1.0..=500.0)).changed();
        });
        ui.label(
            RichText::new(format!(
                "Rosin-Rammler X_bar = {:.1} um (n={:.1})",
                state.gizmos.dpm.x_bar_um(),
                state.gizmos.dpm.spread_n
            ))
            .monospace()
            .size(9.5)
            .color(t.text_muted),
        );
    }
    dirty |= ui.checkbox(&mut state.gizmos.fwh.enabled, "FWH Microphone Ring").changed();
    if state.gizmos.fwh.enabled {
        let oaspl = state.gizmos.fwh.gutin_oaspl_db(&state.gizmos.mrf, 90.0);
        ui.label(
            RichText::new(format!(
                "Gutin OASPL @90 deg = {oaspl:.1} dB re 20 uPa"
            ))
            .monospace()
            .size(9.5)
            .color(t.text_muted),
        );
    }
    dirty |= ui.checkbox(&mut state.gizmos.porous.enabled, "Anisotropic Porous Axes").changed();
    if state.gizmos.porous.enabled {
        ui.horizontal(|ui| {
            ui.label(RichText::new("Yaw / Pitch [deg]").size(10.0).color(t.text_muted));
            dirty |= ui.add(egui::DragValue::new(&mut state.gizmos.porous.yaw_deg).range(-180.0..=180.0)).changed();
            dirty |= ui.add(egui::DragValue::new(&mut state.gizmos.porous.pitch_deg).range(-89.0..=89.0)).changed();
        });
        let d = state.gizmos.porous.darcy_viscous_tensor();
        ui.label(
            RichText::new(format!(
                "D diag = [{:.1e}, {:.1e}, {:.1e}] m^-2",
                d.x_axis.x, d.y_axis.y, d.z_axis.z
            ))
            .monospace()
            .size(9.0)
            .color(t.text_muted),
        );
    }

    if dirty {
        state.previz_dirty = true;
        state.viewport_dirty = true;
    }
}

fn draw_eye_icon(painter: &egui::Painter, c: egui::Pos2, visible: bool, color: egui::Color32) {
    let st = Stroke::new(1.15_f32, color);
    let top_pts = [
        egui::pos2(c.x - 6.0, c.y),
        egui::pos2(c.x - 3.0, c.y - 3.2),
        egui::pos2(c.x, c.y - 4.0),
        egui::pos2(c.x + 3.0, c.y - 3.2),
        egui::pos2(c.x + 6.0, c.y),
    ];
    let bot_pts = [
        egui::pos2(c.x - 6.0, c.y),
        egui::pos2(c.x - 3.0, c.y + 3.2),
        egui::pos2(c.x, c.y + 4.0),
        egui::pos2(c.x + 3.0, c.y + 3.2),
        egui::pos2(c.x + 6.0, c.y),
    ];
    painter.add(egui::Shape::line(top_pts.to_vec(), st));
    painter.add(egui::Shape::line(bot_pts.to_vec(), st));
    if visible {
        painter.circle_filled(c, 1.9_f32, color);
    } else {
        painter.line_segment([egui::pos2(c.x - 5.2, c.y + 4.2), egui::pos2(c.x + 5.2, c.y - 4.2)], st);
    }
}

fn kv_row(ui: &mut egui::Ui, k: &str, v: &str) {
    let t = current_tokens(ui.ctx());
    ui.label(RichText::new(k).size(10.5).color(t.text_muted));
    ui.label(RichText::new(v).monospace().size(10.5).color(t.text_primary));
    ui.end_row();
}
