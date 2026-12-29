//! Left Ansys-style Simulation Outline Tree (5 root sections, live filter, badges, context menus).

use egui::{Color32, CornerRadius, Margin, Pos2, RichText, Shape, Stroke};

use crate::state::physics_catalog;
use crate::state::setup_tree::{PatchBcConfig, TaskPageDockMode, TreeNodeId};
use crate::state::{CockpitState, ParamValue, WorkspaceTab};
use crate::ui::hover_explainer::HoverExplainerState;
use crate::ui::theme::{current_tokens, ThemeTokens};

const MODEL_ROWS: &[(&str, &str)] = &[
    ("Multiphase", "Multiphase"),
    ("Energy", "Energy"),
    ("Viscous", "Viscous"),
    ("Radiation", "Radiation"),
    ("Porous", "Porous"),
    ("Species", "Species"),
    ("DPM", "DPM (Discrete Phase)"),
    ("Solidification", "Solidification / Melting"),
    ("Acoustics", "Acoustics"),
    ("Structural", "Structural"),
    ("EWF", "EWF (Wall Film)"),
    ("Potential", "Potential / Electrochem"),
    ("Battery", "Battery (MSMD / CHT)"),
    ("VBM", "VBM (Virtual Blade)"),
    ("Fiber", "Fiber"),
];

#[derive(Clone, Copy)]
enum Badge { On, Off, Warn, Invalid }

#[derive(Default)]
struct TreeActions {
    select: Option<(TreeNodeId, Option<u32>, bool)>,
    open_studio: bool,
    open_modal: Option<String>,
    toggle_model: Option<String>,
    reset_model: Option<String>,
    isolate_patch: Option<u32>,
    toggle_patch_vis: Option<u32>,
    reset_patch_bc: Option<u32>,
    toggle_zone_mrf: Option<String>,
    toggle_zone_porous: Option<String>,
    reset_zone: Option<String>,
    scrolled_to_selected: bool,
}

pub fn draw_simulation_tree(
    ctx: &egui::Context,
    state: &mut CockpitState,
    hover: &mut HoverExplainerState,
) {
    if state.zen_mode
        || state.setup_tree.tree_collapsed
        || !matches!(state.tab, WorkspaceTab::Setup | WorkspaceTab::Solve)
    {
        return;
    }

    let t = current_tokens(ctx);
    let eff_dock = crate::ui::task_page::effective_dock_mode(ctx, state);
    let show_stacked = eff_dock == TaskPageDockMode::Stacked && !state.setup_tree.details_collapsed;

    egui::SidePanel::left("cfd_outline_tree")
        .resizable(true)
        .default_width(255.0)
        .width_range(210.0..=340.0)
        .frame(egui::Frame::new().fill(t.panel).stroke(Stroke::new(1.0_f32, t.hairline)).inner_margin(Margin::same(6)))
        .show(ctx, |ui| {
            draw_top_bar(ctx, ui, state, &t, eff_dock);
            ui.add_space(4.0);
            paint_hairline(ui, t.hairline);
            ui.add_space(4.0);

            let avail_h = ui.available_height();
            let tree_h = if show_stacked { (avail_h * 0.48).max(140.0) } else { avail_h.max(80.0) };
            let filter_lc = state.setup_tree.filter_query.trim().to_ascii_lowercase();
            let filtering = !filter_lc.is_empty();
            let mut act = TreeActions::default();

            egui::ScrollArea::vertical()
                .id_salt("cfd_outline_tree_scroll")
                .max_height(tree_h)
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    ui.spacing_mut().item_spacing.y = 2.0;
                    draw_geometry_section(ui, state, &t, &filter_lc, filtering, &mut act);
                    draw_mesh_section(ui, state, &t, &filter_lc, filtering, &mut act);
                    draw_setup_section(ui, state, hover, &t, &filter_lc, filtering, &mut act);
                    draw_solution_section(ui, state, &t, &filter_lc, filtering, &mut act);
                    draw_results_section(ui, state, &t, &filter_lc, filtering, &mut act);
                });

            apply_tree_actions(state, act);

            if show_stacked {
                ui.add_space(4.0);
                paint_hairline(ui, t.hairline);
                ui.add_space(4.0);
                crate::ui::task_page::draw_task_page_contents(ui, state, hover);
            }
        });
}

fn draw_top_bar(
    ctx: &egui::Context,
    ui: &mut egui::Ui,
    state: &mut CockpitState,
    t: &ThemeTokens,
    eff_dock: TaskPageDockMode,
) {
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 3.0;
        let filter_w = (ui.available_width() - 98.0).max(80.0);
        let resp = ui.add(
            egui::TextEdit::singleline(&mut state.setup_tree.filter_query)
                .hint_text("Filter tree... (Ctrl+F)")
                .font(egui::FontId::proportional(10.5))
                .desired_width(filter_w),
        );
        if state.setup_tree.focus_filter_requested {
            resp.request_focus();
            state.setup_tree.focus_filter_requested = false;
        }
        if resp.has_focus() && ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
            state.setup_tree.filter_query.clear();
        }
        let stk_on = eff_dock == TaskPageDockMode::Stacked;
        if mini_toggle_btn(ui, t, "Stack", stk_on, "Dock Task Page below outline tree") {
            state.setup_tree.dock_mode = TaskPageDockMode::Stacked;
            state.setup_tree.dock_mode_user_override = true;
        }
        if mini_toggle_btn(ui, t, "Side", !stk_on, "Dock Task Page beside outline tree") {
            state.setup_tree.dock_mode = TaskPageDockMode::SideBySide;
            state.setup_tree.dock_mode_user_override = true;
        }
        if mini_icon_btn(ui, t, "<", "Collapse Outline Tree") {
            state.setup_tree.tree_collapsed = true;
        }
    });
}

fn draw_geometry_section(ui: &mut egui::Ui, state: &CockpitState, t: &ThemeTokens, flt: &str, f: bool, act: &mut TreeActions) {
    let entries = [
        ("Bodies & Regions", TreeNodeId::GeometryBodies, if state.surface.open_edge_count == 0 { Badge::On } else { Badge::Warn }, false),
        ("Named Selections & Rules", TreeNodeId::NamedSelections, if state.spatial_rules.overlaps.is_empty() { Badge::On } else { Badge::Warn }, false),
        ("Coordinate Systems & Frames", TreeNodeId::CoordSystems, if state.gizmos.mrf.enabled { Badge::On } else { Badge::Off }, has_prefix(state, "csys.")),
    ];
    if f && !hits(flt, "geometry & domain") && !entries.iter().any(|(l, _, _, _)| hits(flt, l)) { return; }
    tree_hdr(ui, t, "root_geo", "Geometry & Domain", true, true, f, |ui| {
        let all = hits(flt, "geometry & domain");
        for (lbl, node, badge, bound) in entries {
            if !f || all || hits(flt, lbl) {
                draw_leaf_row(ui, state, t, lbl, &node, Some(badge), None, bound, false, act);
            }
        }
    });
}

fn draw_mesh_section(ui: &mut egui::Ui, state: &CockpitState, t: &ThemeTokens, flt: &str, f: bool, act: &mut TreeActions) {
    let q = &state.solve.quality;
    let qb = if q.nan_count > 0 { Badge::Invalid } else if q.max_non_ortho > 65.0 || q.max_skew > 3.5 { Badge::Warn } else { Badge::On };
    let ref_cnt = state.backend.refinement_zones.len();
    let ref_tag = (ref_cnt > 0).then(|| ref_cnt.to_string());
    let mesh_sz = format!("{:.0}mm", state.backend.mesh_base_cell_mm);
    let entries = [
        ("Global Sizing & HexCore", TreeNodeId::MeshGlobal, if state.backend.active_mesh_id.is_some() { Some(Badge::On) } else { None }, Some(mesh_sz.as_str()), has_prefix(state, "mesh.base_cell")),
        ("Boundary Layer Inflation", TreeNodeId::MeshInflation, if state.backend.bl_layers > 0 { Some(Badge::On) } else { Some(Badge::Off) }, None, has_prefix(state, "mesh.bl_")),
        ("Refinement Zones", TreeNodeId::MeshRefinementZones, if ref_cnt > 0 { Some(Badge::On) } else { Some(Badge::Off) }, ref_tag.as_deref(), false),
        ("Mesh Quality & CheckMesh", TreeNodeId::MeshQuality, Some(qb), None, false),
    ];
    if f && !hits(flt, "mesh") && !entries.iter().any(|(l, _, _, _, _)| hits(flt, l)) { return; }
    tree_hdr(ui, t, "root_mesh", "Mesh", true, true, f, |ui| {
        let all = hits(flt, "mesh");
        for (lbl, node, badge, extra, bound) in entries {
            if !f || all || hits(flt, lbl) {
                draw_leaf_row(ui, state, t, lbl, &node, badge, extra, bound, false, act);
            }
        }
    });
}

fn draw_setup_section(
    ui: &mut egui::Ui,
    state: &CockpitState,
    hover: &mut HoverExplainerState,
    t: &ThemeTokens,
    flt: &str,
    f: bool,
    act: &mut TreeActions,
) {
    let show_all = !f || hits(flt, "setup");
    let models_hit = show_all || hits(flt, "models") || MODEL_ROWS.iter().any(|(id, l)| hits(flt, id) || hits(flt, l));
    let zones_hit = show_all || hits(flt, "cell zone") || state.setup_tree.cell_zones.iter().any(|z| hits(flt, &z.name));
    let bcs_hit = show_all || hits(flt, "boundary") || state.patches.iter().any(|p| hits(flt, &p.name) || hits(flt, &p.bc_type));
    let misc_hit = show_all || ["general", "materials", "mesh interfaces", "dynamic / moving mesh", "operating & reference values", "named expressions"].iter().any(|s| hits(flt, s));
    if !(models_hit || zones_hit || bcs_hit || misc_hit) { return; }

    tree_hdr(ui, t, "root_setup", "Setup", true, true, f, |ui| {
        if show_all || hits(flt, "general") {
            draw_leaf_row(ui, state, t, "General", &TreeNodeId::SetupGeneral, None, None, false, false, act);
        }
        if models_hit {
            let m_all = show_all || hits(flt, "models");
            tree_hdr(ui, t, "grp_models", "Models", false, true, f, |ui| {
                for &(mod_id, label) in MODEL_ROWS {
                    if f && !m_all && !hits(flt, mod_id) && !hits(flt, label) { continue; }
                    let node = TreeNodeId::Model(mod_id.to_string());
                    let enabled = is_model_enabled(state, mod_id);
                    let badge = if enabled { Badge::On } else { Badge::Off };
                    let bound = has_prefix(state, &format!("model.{mod_id}."));
                    let resp = draw_leaf_row(ui, state, t, label, &node, Some(badge), None, bound, false, act);
                    hover.hover_key(mod_id, &resp);
                    resp.context_menu(|ui| {
                        if ui.button(if enabled { "Disable" } else { "Enable" }).clicked() {
                            act.toggle_model = Some(mod_id.to_string());
                            ui.close_menu();
                        }
                        if ui.button("Open Modal").clicked() {
                            act.open_modal = Some(if mod_id == "Solidification" { "Energy" } else { mod_id }.to_string());
                            ui.close_menu();
                        }
                        if ui.button("Reset Defaults").clicked() {
                            act.reset_model = Some(mod_id.to_string());
                            ui.close_menu();
                        }
                    });
                }
            });
        }
        if show_all || hits(flt, "materials") {
            draw_materials_row(ui, state, t, act);
        }
        if zones_hit {
            let z_all = show_all || hits(flt, "cell zone");
            tree_hdr(ui, t, "grp_cell_zones", "Cell Zone Conditions", false, true, f, |ui| {
                for z in &state.setup_tree.cell_zones {
                    if f && !z_all && !hits(flt, &z.name) { continue; }
                    let node = TreeNodeId::CellZone(z.name.clone());
                    let active = z.mrf_enabled || z.porous_enabled || z.heat_source_w_m3.abs() > 0.0;
                    let bound = has_prefix(state, &format!("zone.{}.", z.name));
                    let tag = if z.mrf_enabled {
                        format!("{} (MRF)", z.kind)
                    } else if z.porous_enabled {
                        format!("{} (Por)", z.kind)
                    } else {
                        format!("{} | {}", z.kind, z.material)
                    };
                    let badge = active.then_some(Badge::On);
                    let resp = draw_leaf_row(ui, state, t, &z.name, &node, badge, Some(&tag), bound, false, act);
                    let zn = z.name.clone();
                    resp.context_menu(|ui| {
                        if ui.button(if z.mrf_enabled { "Disable MRF" } else { "Enable MRF" }).clicked() {
                            act.toggle_zone_mrf = Some(zn.clone());
                            ui.close_menu();
                        }
                        if ui.button(if z.porous_enabled { "Disable Porous" } else { "Enable Porous" }).clicked() {
                            act.toggle_zone_porous = Some(zn.clone());
                            ui.close_menu();
                        }
                        if ui.button("Reset Zone Defaults").clicked() {
                            act.reset_zone = Some(zn);
                            ui.close_menu();
                        }
                    });
                }
            });
        }
        if bcs_hit {
            let b_all = show_all || hits(flt, "boundary");
            tree_hdr(ui, t, "grp_bcs", "Boundary Conditions", false, true, f, |ui| {
                for p in &state.patches {
                    if f && !b_all && !hits(flt, &p.name) && !hits(flt, &p.bc_type) { continue; }
                    let node = TreeNodeId::PatchBc(p.id);
                    let badge = if state.spatial_rules.group_has_conflict(p.id) { Badge::Invalid }
                        else if p.visible { Badge::On } else { Badge::Off };
                    let bc_tag = state.setup_tree.patch_bcs.get(&p.id).map(|c| c.flow_bc_kind.as_str()).unwrap_or(&p.bc_type);
                    let bound = has_prefix(state, &format!("patch.{}.", p.id));
                    let resp = draw_leaf_row(ui, state, t, &p.name, &node, Some(badge), Some(short_bc(bc_tag)), bound, false, act);
                    let (pid, vis) = (p.id, p.visible);
                    resp.context_menu(|ui| {
                        if ui.button("Isolate in 3D").clicked() { act.isolate_patch = Some(pid); ui.close_menu(); }
                        if ui.button(if vis { "Hide" } else { "Show" }).clicked() { act.toggle_patch_vis = Some(pid); ui.close_menu(); }
                        if ui.button("Reset BC").clicked() { act.reset_patch_bc = Some(pid); ui.close_menu(); }
                    });
                }
            });
        }
        let expr_cnt = state.setup_tree.named_expressions.len();
        let expr_tag = (expr_cnt > 0).then(|| expr_cnt.to_string());
        let tail = [
            ("Mesh Interfaces", TreeNodeId::MeshInterfaces, None, None, false),
            ("Dynamic / Moving Mesh", TreeNodeId::DynamicMesh, Some(if state.gizmos.mrf.enabled { Badge::On } else { Badge::Off }), None, false),
            ("Operating & Reference Values", TreeNodeId::OperatingConditions, None, None, has_prefix(state, "op.")),
            ("Named Expressions", TreeNodeId::NamedExpressions, None, expr_tag.as_deref(), false),
        ];
        for (lbl, node, badge, extra, bound) in tail {
            if show_all || hits(flt, lbl) {
                draw_leaf_row(ui, state, t, lbl, &node, badge, extra, bound, false, act);
            }
        }
    });
}

fn draw_materials_row(ui: &mut egui::Ui, state: &CockpitState, t: &ThemeTokens, act: &mut TreeActions) {
    let mat_node = TreeNodeId::MaterialsOverview;
    let selected = state.setup_tree.selected == mat_node;
    let fill = if selected { t.active_pill } else { Color32::TRANSPARENT };
    let stroke = if selected { Stroke::new(1.0_f32, t.active_border) } else { Stroke::NONE };
    let frame = egui::Frame::new().fill(fill).stroke(stroke).corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(3, 1));
    let resp = frame.show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.horizontal(|ui| {
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if mini_icon_btn(ui, t, "Studio", "Open Material Studio") {
                    act.open_studio = true;
                }
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    let fg = if selected { t.text_primary } else { t.text_muted };
                    let r = ui.add(egui::Label::new(RichText::new("Materials").size(10.8).color(fg)).truncate().sense(egui::Sense::click()));
                    if r.clicked() { act.select = Some((mat_node.clone(), None, false)); }
                    if r.double_clicked() { act.open_studio = true; }
                    r
                }).inner
            }).inner
        }).inner
    }).inner;
    if state.setup_tree.pending_scroll_to_selected && selected {
        resp.scroll_to_me(Some(egui::Align::Center));
        act.scrolled_to_selected = true;
    }
}

fn draw_solution_section(ui: &mut egui::Ui, state: &CockpitState, t: &ThemeTokens, flt: &str, f: bool, act: &mut TreeActions) {
    let show_all = !f || hits(flt, "solution");
    let rdef_hit = show_all || hits(flt, "report definitions") || state.setup_tree.report_defs.iter().any(|r| hits(flt, &r.name));
    let rows = [
        ("Methods", TreeNodeId::SolMethods, None),
        ("Controls", TreeNodeId::SolControls, None),
        ("Monitors", TreeNodeId::SolMonitors, None),
        ("Cell Registers", TreeNodeId::SolCellRegisters, None),
        ("Initialization & Patching", TreeNodeId::SolInit, None),
        ("Calculation Activities", TreeNodeId::SolActivities, None),
        ("Run Calculation", TreeNodeId::SolRun, Some(if state.solve.running { Badge::On } else { Badge::Off })),
    ];
    if !rdef_hit && !rows.iter().any(|(l, _, _)| hits(flt, l)) { return; }

    tree_hdr(ui, t, "root_solution", "Solution", true, true, f, |ui| {
        for (idx, (lbl, node, badge)) in rows.iter().enumerate() {
            if idx == 2 && rdef_hit {
                let hdr = format!("Report Definitions ({})", state.setup_tree.report_defs.len());
                let r_all = show_all || hits(flt, "report definitions");
                tree_hdr(ui, t, "grp_report_defs", &hdr, false, false, f, |ui| {
                    for r in &state.setup_tree.report_defs {
                        if f && !r_all && !hits(flt, &r.name) { continue; }
                        let b = if !r.valid { Badge::Invalid } else if r.report_plot || r.report_file { Badge::On } else { Badge::Off };
                        draw_leaf_row(ui, state, t, &r.name, &TreeNodeId::SolReportDefs, Some(b), None, false, false, act);
                    }
                });
            }
            if show_all || hits(flt, lbl) {
                draw_leaf_row(ui, state, t, lbl, node, *badge, None, false, false, act);
            }
        }
    });
}

fn draw_results_section(ui: &mut egui::Ui, state: &CockpitState, t: &ThemeTokens, flt: &str, f: bool, act: &mut TreeActions) {
    let entries = [
        ("Surfaces", TreeNodeId::ResSurfaces),
        ("Graphics", TreeNodeId::ResGraphics),
        ("Plots", TreeNodeId::ResPlots),
        ("Reports & Integrals", TreeNodeId::ResReports),
    ];
    if f && !hits(flt, "results") && !entries.iter().any(|(l, _)| hits(flt, l)) { return; }
    tree_hdr(ui, t, "root_results", "Results", true, false, f, |ui| {
        let all = hits(flt, "results");
        for (lbl, node) in entries {
            if !f || all || hits(flt, lbl) {
                draw_leaf_row(ui, state, t, lbl, &node, None, None, false, true, act);
            }
        }
    });
}

#[allow(clippy::too_many_arguments)]
fn draw_leaf_row(
    ui: &mut egui::Ui,
    state: &CockpitState,
    t: &ThemeTokens,
    label: &str,
    node: &TreeNodeId,
    badge: Option<Badge>,
    extra: Option<&str>,
    is_bound: bool,
    open_post: bool,
    act: &mut TreeActions,
) -> egui::Response {
    let selected = state.setup_tree.selected == *node;
    let fill = if selected { t.active_pill } else { Color32::TRANSPARENT };
    let stroke = if selected { Stroke::new(1.0_f32, t.active_border) } else { Stroke::NONE };
    let frame = egui::Frame::new().fill(fill).stroke(stroke).corner_radius(CornerRadius::same(2)).inner_margin(Margin::symmetric(3, 1));
    let resp = frame.show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 3.0;
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if let Some(b) = badge {
                    let (txt, col) = match b {
                        Badge::On => ("(On)", t.ok_col),
                        Badge::Off => ("(Off)", t.text_muted),
                        Badge::Warn => ("(Warn)", t.warn_col),
                        Badge::Invalid => ("(Invalid)", t.err_col),
                    };
                    ui.label(RichText::new(txt).monospace().size(8.8).color(col));
                }
                if is_bound {
                    ui.label(RichText::new("[P]").monospace().strong().size(8.6).color(t.info_col));
                }
                if let Some(ex) = extra {
                    ui.label(RichText::new(ex).monospace().size(8.6).color(t.text_muted));
                }
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    let fg = if selected { t.text_primary } else { t.text_muted };
                    let r = ui.add(egui::Label::new(RichText::new(label).size(10.6).color(fg)).truncate().sense(egui::Sense::click()));
                    if r.clicked() {
                        let pid = match node { TreeNodeId::PatchBc(id) => Some(*id), _ => None };
                        act.select = Some((node.clone(), pid, open_post));
                    }
                    r
                }).inner
            }).inner
        }).inner
    }).inner;
    if state.setup_tree.pending_scroll_to_selected && selected {
        resp.scroll_to_me(Some(egui::Align::Center));
        act.scrolled_to_selected = true;
    }
    resp
}

fn apply_tree_actions(state: &mut CockpitState, act: TreeActions) {
    if act.scrolled_to_selected { state.setup_tree.pending_scroll_to_selected = false; }
    if let Some((node, pid, open_post)) = act.select {
        state.setup_tree.selected = node;
        state.setup_tree.details_collapsed = false;
        if let Some(id) = pid { state.select_patch(Some(id)); }
        if open_post { state.set_tab(WorkspaceTab::Post); }
    }
    if act.open_studio { state.backend.material_editor_open = true; }
    if let Some(mid) = act.open_modal { state.config_modal_module_id = Some(mid); }
    if let Some(mod_id) = act.toggle_model { toggle_model_enabled(state, &mod_id); }
    if let Some(mod_id) = act.reset_model {
        if let Some(blk) = state.active_blocks.iter_mut().find(|b| b.module_id == mod_id) {
            physics_catalog::reset_block_defaults(blk);
            state.setup_tree.dirty = true;
            state.sync_graph();
        } else if mod_id == "Solidification" {
            if let Some(en) = state.active_blocks.iter_mut().find(|b| b.module_id == "Energy") {
                physics_catalog::reset_block_tab_defaults(en, "Solidification");
                state.setup_tree.dirty = true;
            }
        }
    }
    if let Some(pid) = act.isolate_patch {
        for p in &mut state.patches { p.visible = p.id == pid; }
        state.apply_patch_visibility_to_styles();
        state.face_style_dirty = true;
        state.viewport_dirty = true;
    }
    if let Some(pid) = act.toggle_patch_vis {
        if let Some(p) = state.patches.iter_mut().find(|p| p.id == pid) { p.visible = !p.visible; }
        state.apply_patch_visibility_to_styles();
        state.face_style_dirty = true;
        state.viewport_dirty = true;
    }
    if let Some(pid) = act.reset_patch_bc {
        if let Some(entry) = state.patches.iter().find(|p| p.id == pid).cloned() {
            state.setup_tree.patch_bcs.insert(pid, PatchBcConfig::from_patch_entry(&entry));
            state.setup_tree.dirty = true;
            state.last_status_msg = format!("Reset BC for patch {}", entry.name);
        }
    }
    if let Some(zn) = act.toggle_zone_mrf {
        if let Some(z) = state.setup_tree.cell_zones.iter_mut().find(|z| z.name == zn) {
            z.mrf_enabled = !z.mrf_enabled;
            state.setup_tree.dirty = true;
        }
    }
    if let Some(zn) = act.toggle_zone_porous {
        if let Some(z) = state.setup_tree.cell_zones.iter_mut().find(|z| z.name == zn) {
            z.porous_enabled = !z.porous_enabled;
            state.setup_tree.dirty = true;
        }
    }
    if let Some(zn) = act.reset_zone {
        if let Some(z) = state.setup_tree.cell_zones.iter_mut().find(|z| z.name == zn) {
            z.mrf_enabled = false;
            z.mrf_rpm = 0.0;
            z.porous_enabled = false;
            z.darcy_d = [0.0; 3];
            z.forchheimer_f = [0.0; 3];
            z.heat_source_w_m3 = 0.0;
            z.fixed_values_enabled = false;
            state.setup_tree.dirty = true;
        }
    }
}

fn is_model_enabled(state: &CockpitState, mod_id: &str) -> bool {
    if mod_id == "Solidification" {
        return state.active_blocks.iter().find(|b| b.module_id == "Energy")
            .is_some_and(|b| matches!(b.values.get("solidification_enabled"), Some(ParamValue::Bool(true))));
    }
    state.active_blocks.iter().find(|b| b.module_id == mod_id)
        .is_some_and(|b| !b.variant.eq_ignore_ascii_case("Off"))
}

fn toggle_model_enabled(state: &mut CockpitState, mod_id: &str) {
    if mod_id == "Solidification" {
        if !state.active_blocks.iter().any(|b| b.module_id == "Energy") { state.add_block_by_id("Energy"); }
        if let Some(en) = state.active_blocks.iter_mut().find(|b| b.module_id == "Energy") {
            let cur = matches!(en.values.get("solidification_enabled"), Some(ParamValue::Bool(true)));
            en.values.insert("solidification_enabled".into(), ParamValue::Bool(!cur));
            state.setup_tree.dirty = true;
        }
        return;
    }
    if state.active_blocks.iter().any(|b| b.module_id == mod_id) { state.remove_block_by_id(mod_id); }
    else { state.add_block_by_id(mod_id); }
    state.setup_tree.dirty = true;
}

fn tree_hdr(ui: &mut egui::Ui, t: &ThemeTokens, salt: &str, title: &str, is_root: bool, default_open: bool, force_open: bool, body: impl FnOnce(&mut egui::Ui)) {
    let txt = if is_root { RichText::new(title).strong().size(11.1).color(t.text_primary) }
        else { RichText::new(title).size(10.6).color(t.text_primary) };
    let mut hdr = egui::CollapsingHeader::new(txt).id_salt(salt).default_open(default_open);
    if force_open { hdr = hdr.open(Some(true)); }
    hdr.show(ui, body);
}

fn mini_toggle_btn(ui: &mut egui::Ui, t: &ThemeTokens, label: &str, active: bool, tip: &str) -> bool {
    let fill = if active { t.active_pill } else { Color32::TRANSPARENT };
    let stroke = Stroke::new(1.0_f32, if active { t.active_border } else { t.hairline });
    let fg = if active { t.text_primary } else { t.text_muted };
    ui.add(egui::Button::new(RichText::new(label).size(9.5).color(fg)).fill(fill).stroke(stroke).corner_radius(CornerRadius::same(2)).min_size(egui::vec2(34.0, 20.0)))
        .on_hover_text(tip).clicked()
}

fn mini_icon_btn(ui: &mut egui::Ui, t: &ThemeTokens, label: &str, tip: &str) -> bool {
    ui.add(egui::Button::new(RichText::new(label).monospace().size(9.2).color(t.text_primary)).fill(t.elevated).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)))
        .on_hover_text(tip).clicked()
}

fn paint_hairline(ui: &mut egui::Ui, col: Color32) {
    let (rect, _) = ui.allocate_exact_size(egui::vec2(ui.available_width().max(1.0), 1.0), egui::Sense::hover());
    ui.painter().add(Shape::line_segment([Pos2::new(rect.min.x, rect.center().y), Pos2::new(rect.max.x, rect.center().y)], Stroke::new(1.0_f32, col)));
}

fn hits(flt: &str, text: &str) -> bool { flt.is_empty() || text.to_ascii_lowercase().contains(flt) }
fn has_prefix(state: &CockpitState, prefix: &str) -> bool { state.setup_tree.param_bindings.iter().any(|b| b.id.starts_with(prefix)) }

fn short_bc(raw: &str) -> &str {
    match raw.to_ascii_lowercase().as_str() {
        "velocity_inlet" | "velocity inlet" => "vel_in",
        "mass_flow_inlet" => "mflow_in",
        "pressure_outlet" | "pressure outlet" => "p_out",
        "no_slip_wall" | "no-slip wall" => "wall",
        "moving_wall" => "mov_wall",
        "symmetry" => "sym",
        "cyclic_ami" => "ami",
        _ => if raw.len() > 8 { &raw[..8] } else { raw },
    }
}
