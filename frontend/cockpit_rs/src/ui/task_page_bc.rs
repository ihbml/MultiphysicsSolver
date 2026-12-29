//! Boundary-condition and cell-zone task pages for the unified Setup tree.
//! Strictly per-patch BC editing with pure-ASCII labels and T1-T6 theme tokens.

use egui::{Color32, CornerRadius, FontId, RichText, Stroke};

use crate::state::setup_tree::{CellZoneConfig, PatchBcConfig};
use crate::state::CockpitState;
use crate::ui::hover_explainer::HoverExplainerState;
use crate::ui::task_page::draw_param_pin;
use crate::ui::theme::{current_tokens, ThemeTokens};

const FLOW_BC_KINDS: &[(&str, &str)] = &[
    ("velocity_inlet", "Velocity Inlet"),
    ("mass_flow_inlet", "Mass Flow Inlet"),
    ("pressure_outlet", "Pressure Outlet"),
    ("no_slip_wall", "No-Slip Wall"),
    ("moving_wall", "Moving Wall"),
    ("symmetry", "Symmetry"),
    ("cyclic_ami", "Cyclic AMI"),
];
const TURB_SPEC_METHODS: &[&str] = &[
    "Intensity & Length Scale",
    "Intensity & Hydraulic Diameter",
    "k & omega",
];
const THERMAL_BC_MODES: &[&str] = &[
    "Heat Flux",
    "Temperature",
    "Convective Heat Transfer",
    "Radiation",
    "Mixed",
    "Coupled (CHT)",
    "System Coupling",
];
const DPM_BC_MODES: &[&str] = &["reflect", "trap", "escape"];
const BATTERY_ROLES: &[&str] = &["None", "ActiveCell", "Tab", "Busbar"];

#[derive(Clone, Copy, PartialEq, Eq)]
enum BcSubTab { Momentum, Turbulence, Thermal, Radiation, Species, Multiphase, Dpm }

impl BcSubTab {
    const ALL: [Self; 7] = [
        Self::Momentum, Self::Turbulence, Self::Thermal, Self::Radiation,
        Self::Species, Self::Multiphase, Self::Dpm,
    ];
    fn label(self) -> &'static str {
        match self {
            Self::Momentum => "Momentum",
            Self::Turbulence => "Turbulence",
            Self::Thermal => "Thermal",
            Self::Radiation => "Radiation",
            Self::Species => "Species",
            Self::Multiphase => "Multiphase",
            Self::Dpm => "DPM",
        }
    }
}

fn flow_bc_display_label(kind: &str) -> &'static str {
    FLOW_BC_KINDS.iter().find(|(k, _)| k.eq_ignore_ascii_case(kind)).map(|(_, lbl)| *lbl).unwrap_or("No-Slip Wall")
}

fn section_card(ui: &mut egui::Ui, t: &ThemeTokens, title: &str, body: impl FnOnce(&mut egui::Ui)) {
    egui::Frame::new()
        .fill(t.elevated)
        .stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(egui::Margin::same(8))
        .show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            ui.label(RichText::new(title).strong().size(11.0_f32).color(t.text_primary));
            ui.add_space(4.0_f32);
            body(ui);
        });
}

fn muted_label(ui: &mut egui::Ui, t: &ThemeTokens, text: &str) -> egui::Response {
    ui.label(RichText::new(text).size(10.5_f32).color(t.text_muted))
}

fn drag_f64(ui: &mut egui::Ui, val: &mut f64, speed: f64, range: std::ops::RangeInclusive<f64>) -> bool {
    ui.add(egui::DragValue::new(val).range(range).speed(speed).max_decimals(6)).changed()
}

fn pinned_row(
    ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState,
    label: &str, pin_id: String, pin_label: String, unit: &str,
    val: &mut f64, speed: f64, range: std::ops::RangeInclusive<f64>,
) -> bool {
    muted_label(ui, t, label);
    let mut changed = false;
    ui.horizontal(|ui| {
        changed = drag_f64(ui, val, speed, range);
        draw_param_pin(ui, state, &pin_id, &pin_label, unit, *val);
    });
    ui.end_row();
    changed
}

fn vec3_row(ui: &mut egui::Ui, t: &ThemeTokens, label: &str, v: &mut [f64; 3], speed: f64) -> bool {
    let mut changed = false;
    muted_label(ui, t, label);
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 3.0_f32;
        for (axis, comp) in ["X", "Y", "Z"].iter().zip(v.iter_mut()) {
            ui.label(RichText::new(*axis).monospace().size(9.5_f32).color(t.text_muted));
            changed |= ui.add(egui::DragValue::new(comp).speed(speed).max_decimals(4)).changed();
        }
    });
    ui.end_row();
    changed
}

fn draw_sub_tab_strip(ui: &mut egui::Ui, t: &ThemeTokens, active: &mut BcSubTab) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = egui::vec2(3.0_f32, 3.0_f32);
        for tab in BcSubTab::ALL {
            let is_active = *active == tab;
            let fill = if is_active { t.active_pill } else { Color32::TRANSPARENT };
            let stroke = if is_active { Stroke::new(1.0_f32, t.active_border) } else { Stroke::NONE };
            let fg = if is_active { t.text_primary } else { t.text_muted };
            let resp = ui.add(
                egui::Button::new(RichText::new(tab.label()).size(10.5_f32).color(fg))
                    .fill(fill).stroke(stroke).corner_radius(CornerRadius::same(2)),
            );
            if is_active {
                let r = resp.rect;
                ui.painter().line_segment(
                    [egui::pos2(r.left() + 2.0, r.bottom() - 1.0), egui::pos2(r.right() - 2.0, r.bottom() - 1.0)],
                    Stroke::new(2.0_f32, t.tab_underline),
                );
            }
            if resp.clicked() { *active = tab; }
        }
    });
}

fn draw_bc_header(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState, patch_id: u32, patch_name: &str) {
    let patch_idx = state.patches.iter().position(|p| p.id == patch_id);
    let (tri_count, is_visible) = patch_idx.map(|i| (state.patches[i].triangle_count, state.patches[i].visible)).unwrap_or((0, true));
    egui::Frame::new()
        .fill(t.elevated).stroke(Stroke::new(1.0_f32, t.hairline))
        .corner_radius(CornerRadius::same(2)).inner_margin(egui::Margin::symmetric(8, 6))
        .show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            ui.horizontal(|ui| {
                ui.label(RichText::new(patch_name).strong().size(12.0_f32).color(t.text_primary));
                ui.label(RichText::new(format!("#{patch_id} | {tri_count} tris")).monospace().size(10.0_f32).color(t.text_muted));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let iso = ui.add(
                        egui::Button::new(RichText::new("Isolate").size(10.0_f32).color(t.text_primary))
                            .fill(t.active_pill).stroke(Stroke::new(1.0_f32, t.active_border)).corner_radius(CornerRadius::same(2)),
                    );
                    if iso.on_hover_text("Show only this boundary patch").clicked() {
                        for p in &mut state.patches { p.visible = p.id == patch_id; }
                        state.apply_patch_visibility_to_styles();
                        state.face_style_dirty = true;
                        state.viewport_dirty = true;
                    }
                    let (vis_lbl, vis_fill, vis_stroke) = if is_visible {
                        ("Visible", t.active_pill, t.ok_col)
                    } else {
                        ("Hidden", t.panel, t.hairline)
                    };
                    let vis = ui.add(
                        egui::Button::new(RichText::new(vis_lbl).size(10.0_f32).color(t.text_primary))
                            .fill(vis_fill).stroke(Stroke::new(1.0_f32, vis_stroke)).corner_radius(CornerRadius::same(2)),
                    );
                    if vis.clicked() {
                        if let Some(i) = patch_idx {
                            state.patches[i].visible = !state.patches[i].visible;
                            state.apply_patch_visibility_to_styles();
                            state.face_style_dirty = true;
                            state.viewport_dirty = true;
                        }
                    }
                });
            });
        });
}

fn draw_momentum_tab(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState, bc: &mut PatchBcConfig, patch_id: u32) -> bool {
    let mut changed = false;
    section_card(ui, t, "Momentum Boundary Condition", |ui| {
        egui::Grid::new(("bc_mom_grid", patch_id)).num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            muted_label(ui, t, "Flow BC Kind");
            egui::ComboBox::from_id_salt(("bc_flow_kind", patch_id))
                .selected_text(flow_bc_display_label(&bc.flow_bc_kind)).width(160.0_f32)
                .show_ui(ui, |ui| {
                    for (k, lbl) in FLOW_BC_KINDS {
                        changed |= ui.selectable_value(&mut bc.flow_bc_kind, (*k).into(), *lbl).changed();
                    }
                });
            ui.end_row();
            match bc.flow_bc_kind.as_str() {
                "velocity_inlet" => {
                    changed |= pinned_row(
                        ui, t, state, "Velocity Mag [m/s]", format!("bc.{patch_id}.velocity_mag_ms"),
                        format!("{} Velocity", bc.patch_name), "m/s", &mut bc.velocity_mag_ms, 0.2, 0.0..=2000.0,
                    );
                    changed |= vec3_row(ui, t, "Velocity Vec [m/s]", &mut bc.velocity_vec_ms, 0.2);
                }
                "mass_flow_inlet" => {
                    changed |= pinned_row(
                        ui, t, state, "Mass Flow [kg/s]", format!("bc.{patch_id}.mass_flow_kgs"),
                        format!("{} Mass Flow", bc.patch_name), "kg/s", &mut bc.mass_flow_kgs, 0.01, 0.0..=1.0e5,
                    );
                }
                "pressure_outlet" => {
                    changed |= pinned_row(
                        ui, t, state, "Gauge Pressure [Pa]", format!("bc.{patch_id}.gauge_pressure_pa"),
                        format!("{} Pressure", bc.patch_name), "Pa", &mut bc.gauge_pressure_pa, 100.0, -1.0e7..=1.0e8,
                    );
                }
                "no_slip_wall" | "moving_wall" => {
                    if bc.flow_bc_kind == "moving_wall" {
                        changed |= vec3_row(ui, t, "Wall Velocity [m/s]", &mut bc.velocity_vec_ms, 0.2);
                    }
                    muted_label(ui, t, "Roughness Ks [m]");
                    changed |= drag_f64(ui, &mut bc.wall_roughness_ks_m, 1.0e-5, 0.0..=0.5);
                    ui.end_row();
                    muted_label(ui, t, "Roughness Cs [-]");
                    changed |= drag_f64(ui, &mut bc.wall_roughness_cs, 0.02, 0.0..=1.0);
                    ui.end_row();
                }
                _ => {
                    muted_label(ui, t, "Constraint");
                    ui.label(RichText::new("Zero normal flux / periodic interface").size(10.0_f32).color(t.info_col));
                    ui.end_row();
                }
            }
        });
    });
    ui.add_space(6.0_f32);
    section_card(ui, t, "Spatial Rule DSL Preview", |ui| {
        let mut dsl_buf = bc.spatial_rule_dsl.clone().unwrap_or_default();
        let resp = ui.add(
            egui::TextEdit::multiline(&mut dsl_buf).desired_rows(3).desired_width(f32::INFINITY)
                .font(FontId::monospace(10.0_f32)).hint_text("Optional Rhai spatial predicate, e.g. y > 0.02"),
        );
        if resp.changed() {
            bc.spatial_rule_dsl = if dsl_buf.trim().is_empty() { None } else { Some(dsl_buf) };
            changed = true;
        }
        if bc.spatial_rule_dsl.is_some() && ui.small_button("Clear DSL").clicked() {
            bc.spatial_rule_dsl = None;
            changed = true;
        }
    });
    changed
}

fn draw_turbulence_tab(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState, bc: &mut PatchBcConfig, patch_id: u32) -> bool {
    let mut changed = false;
    section_card(ui, t, "Turbulence Specification", |ui| {
        egui::Grid::new(("bc_turb_grid", patch_id)).num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            muted_label(ui, t, "Method");
            egui::ComboBox::from_id_salt(("bc_turb_method", patch_id))
                .selected_text(bc.turb_spec_method.as_str()).width(190.0_f32)
                .show_ui(ui, |ui| {
                    for m in TURB_SPEC_METHODS {
                        changed |= ui.selectable_value(&mut bc.turb_spec_method, (*m).into(), *m).changed();
                    }
                });
            ui.end_row();
            changed |= pinned_row(
                ui, t, state, "Intensity [%]", format!("bc.{patch_id}.turb_intensity_pct"),
                format!("{} Turb I", bc.patch_name), "%", &mut bc.turb_intensity_pct, 0.1, 0.01..=50.0,
            );
            muted_label(ui, t, "Length Scale [m]");
            changed |= drag_f64(ui, &mut bc.turb_length_scale_m, 0.001, 1.0e-6..=10.0);
            ui.end_row();
            muted_label(ui, t, "Hyd. Diameter [m]");
            changed |= drag_f64(ui, &mut bc.turb_hyd_diam_m, 0.005, 1.0e-5..=100.0);
            ui.end_row();
        });
    });
    changed
}

fn draw_thermal_tab(
    ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState,
    hover: &mut HoverExplainerState, bc: &mut PatchBcConfig, patch_id: u32,
) -> bool {
    let mut changed = false;
    section_card(ui, t, "Thermal Boundary Condition (Per-Patch)", |ui| {
        egui::Grid::new(("bc_therm_grid", patch_id)).num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            muted_label(ui, t, "Thermal Mode");
            egui::ComboBox::from_id_salt(("bc_thermal_mode", patch_id))
                .selected_text(bc.thermal_bc_mode.as_str()).width(185.0_f32)
                .show_ui(ui, |ui| {
                    for mode in THERMAL_BC_MODES {
                        changed |= ui.selectable_value(&mut bc.thermal_bc_mode, (*mode).into(), *mode).changed();
                    }
                });
            ui.end_row();
            let mode = bc.thermal_bc_mode.as_str();
            if matches!(mode, "Heat Flux" | "Mixed") {
                changed |= pinned_row(
                    ui, t, state, "Heat Flux [W/m2]", format!("bc.{patch_id}.heat_flux_w_m2"),
                    format!("{} q''", bc.patch_name), "W/m2", &mut bc.heat_flux_w_m2, 100.0, -1.0e9..=1.0e9,
                );
            }
            if mode == "Temperature" {
                changed |= pinned_row(
                    ui, t, state, "Wall Temp [K]", format!("bc.{patch_id}.wall_temp_k"),
                    format!("{} T_wall", bc.patch_name), "K", &mut bc.wall_temp_k, 1.0, 1.0..=10000.0,
                );
            }
            if matches!(mode, "Convective Heat Transfer" | "Mixed") {
                changed |= pinned_row(
                    ui, t, state, "h_conv [W/m2-K]", format!("bc.{patch_id}.h_conv_w_m2k"),
                    format!("{} h_conv", bc.patch_name), "W/m2-K", &mut bc.h_conv_w_m2k, 1.0, 0.0..=1.0e6,
                );
                muted_label(ui, t, "T_free_stream [K]");
                changed |= drag_f64(ui, &mut bc.t_free_stream_k, 1.0, 1.0..=10000.0);
                ui.end_row();
            }
            if matches!(mode, "Radiation" | "Mixed") {
                muted_label(ui, t, "Ext Emissivity [-]");
                changed |= drag_f64(ui, &mut bc.ext_emissivity, 0.02, 0.0..=1.0);
                ui.end_row();
                muted_label(ui, t, "T_ext_rad [K]");
                changed |= drag_f64(ui, &mut bc.t_ext_rad_k, 1.0, 1.0..=10000.0);
                ui.end_row();
            }
            if matches!(mode, "Coupled (CHT)" | "System Coupling") {
                let lbl = muted_label(ui, t, "R_contact [m2-K/W]");
                hover.hover_key("r_contact", &lbl);
                ui.horizontal(|ui| {
                    let resp = ui.add(
                        egui::DragValue::new(&mut bc.r_contact_m2kw).range(0.0..=1.0).speed(1.0e-5)
                            .custom_formatter(|v, _| format!("{v:.2e}")),
                    );
                    hover.hover_key("r_contact", &resp);
                    changed |= resp.changed();
                    draw_param_pin(ui, state, &format!("bc.{patch_id}.r_contact_m2kw"), &format!("{} R_contact", bc.patch_name), "m2-K/W", bc.r_contact_m2kw);
                });
                ui.end_row();
                if mode == "System Coupling" {
                    muted_label(ui, t, "Co-Sim Note");
                    ui.label(RichText::new("Exchanges T and q'' with external solver").size(10.0_f32).color(t.info_col));
                    ui.end_row();
                }
            }
        });
    });
    ui.add_space(6.0_f32);
    section_card(ui, t, "Shell Conduction", |ui| {
        changed |= ui.checkbox(&mut bc.shell_conduction_enabled, "Enable Shell Conduction").changed();
        ui.add_enabled_ui(bc.shell_conduction_enabled, |ui| {
            egui::Grid::new(("bc_shell_grid", patch_id)).num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
                muted_label(ui, t, "Thickness [m]");
                changed |= drag_f64(ui, &mut bc.shell_thickness_m, 1.0e-4, 1.0e-6..=1.0);
                ui.end_row();
                muted_label(ui, t, "Layers");
                changed |= ui.add(egui::DragValue::new(&mut bc.shell_layers).range(1..=16)).changed();
                ui.end_row();
                muted_label(ui, t, "k_shell [W/m-K]");
                changed |= drag_f64(ui, &mut bc.shell_k_wm_k, 0.5, 1.0e-4..=5000.0);
                ui.end_row();
                muted_label(ui, t, "Heat Gen [W/m3]");
                changed |= drag_f64(ui, &mut bc.internal_heat_gen_w_m3, 1000.0, -1.0e12..=1.0e12);
                ui.end_row();
            });
        });
    });
    changed
}

fn draw_secondary_tab(
    ui: &mut egui::Ui, t: &ThemeTokens, hover: &mut HoverExplainerState,
    bc: &mut PatchBcConfig, patch_id: u32, tab: BcSubTab,
) -> bool {
    let mut changed = false;
    match tab {
        BcSubTab::Radiation => section_card(ui, t, "Radiation Surface Properties", |ui| {
            egui::Grid::new(("bc_rad_grid", patch_id)).num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
                let lbl = muted_label(ui, t, "Emissivity [-]");
                hover.hover_key("radiation_fvdom", &lbl);
                changed |= drag_f64(ui, &mut bc.rad_emissivity, 0.02, 0.0..=1.0);
                ui.end_row();
                muted_label(ui, t, "Diffuse Fraction [-]");
                changed |= drag_f64(ui, &mut bc.rad_diffuse_frac, 0.02, 0.0..=1.0);
                ui.end_row();
            });
        }),
        BcSubTab::Species => section_card(ui, t, "Species Mass Fractions", |ui| {
            let add_btn = ui.button(RichText::new("+ Add Species").size(10.0_f32));
            hover.hover_key("species_chem", &add_btn);
            if add_btn.clicked() {
                bc.species_mass_fracs.push((format!("Y_{}", bc.species_mass_fracs.len() + 1), 0.0));
                changed = true;
            }
            let mut remove_idx = None;
            for (i, (name, frac)) in bc.species_mass_fracs.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    changed |= ui.add(egui::TextEdit::singleline(name).desired_width(90.0_f32)).changed();
                    changed |= drag_f64(ui, frac, 0.01, 0.0..=1.0);
                    if ui.small_button("x").clicked() { remove_idx = Some(i); }
                });
            }
            if let Some(i) = remove_idx { bc.species_mass_fracs.remove(i); changed = true; }
            if bc.species_mass_fracs.is_empty() { muted_label(ui, t, "No species overrides defined for this patch."); }
        }),
        BcSubTab::Multiphase => section_card(ui, t, "Multiphase Volume Fraction", |ui| {
            ui.horizontal(|ui| {
                let lbl = muted_label(ui, t, "Phase Alpha [-]");
                hover.hover_key("multiphase_vof", &lbl);
                changed |= drag_f64(ui, &mut bc.multiphase_alpha, 0.02, 0.0..=1.0);
            });
        }),
        BcSubTab::Dpm => section_card(ui, t, "Discrete Phase Boundary", |ui| {
            ui.horizontal(|ui| {
                let lbl = muted_label(ui, t, "DPM Behavior");
                hover.hover_key("dpm_model", &lbl);
                egui::ComboBox::from_id_salt(("bc_dpm_mode", patch_id))
                    .selected_text(bc.dpm_bc.as_str()).width(120.0_f32)
                    .show_ui(ui, |ui| {
                        for m in DPM_BC_MODES { changed |= ui.selectable_value(&mut bc.dpm_bc, (*m).into(), *m).changed(); }
                    });
            });
        }),
        _ => {}
    }
    changed
}

/// Renders the per-patch boundary-condition task page inside the Setup inspector.
pub fn draw_patch_bc_task_page(ui: &mut egui::Ui, state: &mut CockpitState, hover: &mut HoverExplainerState, patch_id: u32) {
    let t = current_tokens(ui.ctx());
    if !state.setup_tree.patch_bcs.contains_key(&patch_id) {
        if let Some(p) = state.patches.iter().find(|p| p.id == patch_id).cloned() {
            state.setup_tree.patch_bcs.insert(patch_id, PatchBcConfig::from_patch_entry(&p));
            state.setup_tree.dirty = true;
        } else {
            ui.label(RichText::new(format!("Patch #{patch_id} not found.")).color(t.warn_col));
            return;
        }
    }
    let mut bc = state.setup_tree.patch_bcs[&patch_id].clone();
    draw_bc_header(ui, &t, state, patch_id, &bc.patch_name);
    ui.add_space(6.0_f32);
    let tab_id = egui::Id::new(("bc_sub_tab", patch_id));
    let mut active_tab = ui.ctx().data(|d| d.get_temp::<BcSubTab>(tab_id)).unwrap_or(BcSubTab::Momentum);
    draw_sub_tab_strip(ui, &t, &mut active_tab);
    ui.ctx().data_mut(|d| d.insert_temp(tab_id, active_tab));
    ui.add_space(6.0_f32);

    let changed = match active_tab {
        BcSubTab::Momentum => draw_momentum_tab(ui, &t, state, &mut bc, patch_id),
        BcSubTab::Turbulence => draw_turbulence_tab(ui, &t, state, &mut bc, patch_id),
        BcSubTab::Thermal => draw_thermal_tab(ui, &t, state, hover, &mut bc, patch_id),
        other => draw_secondary_tab(ui, &t, hover, &mut bc, patch_id, other),
    };
    if changed {
        if let Some(p) = state.patches.iter_mut().find(|p| p.id == patch_id) {
            p.bc_type = flow_bc_display_label(&bc.flow_bc_kind).into();
        }
        state.setup_tree.patch_bcs.insert(patch_id, bc);
        state.setup_tree.dirty = true;
        state.face_style_dirty = true;
        state.viewport_dirty = true;
    }
}

/// Renders the cell-zone configuration task page (material, MRF, porous, sources, battery).
pub fn draw_cell_zone_task_page(ui: &mut egui::Ui, state: &mut CockpitState, hover: &mut HoverExplainerState, zone_name: &str) {
    let t = current_tokens(ui.ctx());
    let Some(idx) = state.setup_tree.cell_zones.iter().position(|z| z.name == zone_name) else {
        ui.label(RichText::new(format!("Cell zone '{zone_name}' not found.")).color(t.warn_col));
        return;
    };
    let mut zone: CellZoneConfig = state.setup_tree.cell_zones[idx].clone();
    let mat_names: Vec<String> = state.materials.iter().map(|m| m.name.clone()).collect();
    let mut changed = false;

    section_card(ui, &t, &format!("Cell Zone: {}", zone.name), |ui| {
        egui::Grid::new(("cz_base_grid", zone_name)).num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            muted_label(ui, &t, "Zone Kind");
            egui::ComboBox::from_id_salt(("cz_kind", zone_name)).selected_text(zone.kind.as_str()).width(140.0_f32).show_ui(ui, |ui| {
                for k in ["fluid", "solid"] { changed |= ui.selectable_value(&mut zone.kind, k.to_string(), k).changed(); }
            });
            ui.end_row();
            muted_label(ui, &t, "Material");
            egui::ComboBox::from_id_salt(("cz_mat", zone_name)).selected_text(zone.material.as_str()).width(160.0_f32).show_ui(ui, |ui| {
                for m in &mat_names { changed |= ui.selectable_value(&mut zone.material, m.clone(), m).changed(); }
            });
            ui.end_row();
        });
        ui.add_space(4.0_f32);
        let btn = ui.add(
            egui::Button::new(RichText::new("Open Material Studio...").size(10.5_f32).color(t.primary_cta_fg))
                .fill(t.primary_cta).corner_radius(CornerRadius::same(2)),
        );
        if btn.clicked() { state.backend.material_editor_open = true; }
    });
    ui.add_space(6.0_f32);
    section_card(ui, &t, "Frame Motion (MRF)", |ui| {
        changed |= ui.checkbox(&mut zone.mrf_enabled, "Enable Rotating Reference Frame").changed();
        ui.add_enabled_ui(zone.mrf_enabled, |ui| {
            egui::Grid::new(("cz_mrf_grid", zone_name)).num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
                changed |= pinned_row(
                    ui, &t, state, "Rotational Speed [RPM]", format!("zone.{zone_name}.mrf_rpm"),
                    format!("{zone_name} RPM"), "RPM", &mut zone.mrf_rpm, 50.0, -5.0e5..=5.0e5,
                );
                changed |= vec3_row(ui, &t, "Rotation Axis", &mut zone.mrf_axis, 0.05);
                changed |= vec3_row(ui, &t, "Rotation Origin [m]", &mut zone.mrf_origin, 0.005);
            });
        });
    });
    ui.add_space(6.0_f32);
    section_card(ui, &t, "Porous Zone", |ui| {
        changed |= ui.checkbox(&mut zone.porous_enabled, "Enable Porous Media").changed();
        ui.add_enabled_ui(zone.porous_enabled, |ui| {
            egui::Grid::new(("cz_por_grid", zone_name)).num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
                changed |= vec3_row(ui, &t, "Darcy d [1/m2]", &mut zone.darcy_d, 100.0);
                changed |= vec3_row(ui, &t, "Forchheimer f [1/m]", &mut zone.forchheimer_f, 1.0);
            });
        });
    });
    ui.add_space(6.0_f32);
    section_card(ui, &t, "Source Terms & Role", |ui| {
        egui::Grid::new(("cz_src_grid", zone_name)).num_columns(2).spacing([10.0_f32, 5.0_f32]).show(ui, |ui| {
            changed |= pinned_row(
                ui, &t, state, "Heat Source [W/m3]", format!("zone.{zone_name}.heat_source_w_m3"),
                format!("{zone_name} Q_vol"), "W/m3", &mut zone.heat_source_w_m3, 1000.0, -1.0e12..=1.0e12,
            );
            muted_label(ui, &t, "Fixed Values");
            changed |= ui.checkbox(&mut zone.fixed_values_enabled, "Lock zone field values").changed();
            ui.end_row();
            let role_lbl = muted_label(ui, &t, "Battery Active Role");
            hover.hover_key("battery_abuse", &role_lbl);
            egui::ComboBox::from_id_salt(("cz_batt_role", zone_name)).selected_text(zone.battery_role.as_str()).width(140.0_f32).show_ui(ui, |ui| {
                for role in BATTERY_ROLES {
                    let resp = ui.selectable_value(&mut zone.battery_role, (*role).into(), *role);
                    hover.hover_key("battery_abuse", &resp);
                    changed |= resp.changed();
                }
            });
            ui.end_row();
        });
    });
    if changed {
        if zone.mrf_enabled { state.gizmos.mrf.rpm = zone.mrf_rpm; }
        state.setup_tree.cell_zones[idx] = zone;
        state.setup_tree.dirty = true;
        state.viewport_dirty = true;
    }
}
