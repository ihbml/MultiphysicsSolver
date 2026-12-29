//! Post-visualization animation loop, interactive CAD-snapped spline picking,
//! `--post-mode` launch preset setup, `project.toml` v3 field preset sync, and report exports.

use eframe::egui_wgpu;
use glam::DVec3;

use crate::io::{
    export_engineering_report_html, export_engineering_report_md, export_probe_csv,
    export_residuals_csv, ProjectFieldPreset, ReportSnapshot,
};
use crate::render::{raycast_surface_from_screen, CameraState, ViewportRenderer};
use crate::state::backend_session::BackendAction;
use crate::state::post_state::{PostExportKind, ScalarFieldId};
use crate::state::post_viz_state::AnimationMode;
use crate::state::spline_probe::{ProbeKind, ProbePickMode};
use crate::state::viz_presets::{field_from_key, field_key, PresentationLookPreset};
use crate::state::{CockpitState, ShadingMode, WorkspaceTab};

/// Applies `--post-mode <planes|iso|volume|streamlines|spline|report>` startup state.
pub fn apply_post_mode_preset(state: &mut CockpitState, camera: &mut CameraState, mode: &str, ctx: &egui::Context) {
    state.set_tab(WorkspaceTab::Post);
    state.shading = ShadingMode::UnlitScientific;
    let span_axis = crate::state::post_state::detect_dominant_axis(
        state.surface.aabb_min,
        state.surface.aabb_max,
    );
    let span_ext = (state.surface.aabb_max[span_axis] - state.surface.aabb_min[span_axis])
        .abs()
        .max(1.0e-3) as f32;
    let mut span_normal = [0.0_f32; 3];
    span_normal[span_axis] = 1.0_f32;
    let (span_yaw, span_pitch) = match span_axis {
        0 => (90.0_f32, 0.0_f32),
        2 => (0.0_f32, 0.0_f32),
        _ => (0.0_f32, 90.0_f32),
    };
    match mode.to_ascii_lowercase().as_str() {
        "planes" | "plane" => {
            state.post.apply_look_preset(PresentationLookPreset::EngineeringUnlit, &state.surface);
            state.post.section_plane.enabled = true;
            state.post.section_plane.normal = span_normal;
            state.post.section_plane.origin = [0.0_f32, 0.0_f32, 0.0_f32];
            state.post.viz.planes[0].enabled = true;
            state.post.viz.planes[0].normal = span_normal;
            state.post.viz.planes[0].yaw_deg = span_yaw;
            state.post.viz.planes[0].pitch_deg = span_pitch;
            state.post.viz.planes[0].origin = [0.0_f32, 0.0_f32, 0.0_f32];
            state.post.viz.planes[1].enabled = true;
            state.post.viz.planes[1].opacity = 0.62_f32;
            state.post.viz.mark_all_dirty();
            camera.azimuth = 0.85;
            camera.elevation = 0.34;
            camera.distance *= 1.42;
        }
        "iso" | "isosurface" | "isosurfaces" => {
            state.post.apply_look_preset(PresentationLookPreset::ThermalPlumeStudio, &state.surface);
            state.post.viz.volume.enabled = false;
            state.post.section_plane.enabled = true;
            state.post.section_plane.normal = span_normal;
            state.post.section_plane.origin = [0.0_f32, 0.0_f32, 0.0_f32];
            state.post.section_plane.origin[span_axis] = span_ext * 0.28_f32;
            state.post.viz.planes[0].enabled = true;
            state.post.viz.planes[0].normal = span_normal;
            state.post.viz.planes[0].yaw_deg = span_yaw;
            state.post.viz.planes[0].pitch_deg = span_pitch;
            state.post.viz.iso.layers[0].enabled = true;
            state.post.viz.iso.layers[0].field = ScalarFieldId::Temperature;
            state.post.viz.iso.layers[0].iso_value = 1245.0_f32;
            state.post.viz.iso.layers[0].color_by = None;
            state.post.viz.iso.layers[0].opacity = 0.62_f32;
            state.post.viz.iso.layers[0].lit_shading = true;
            state.post.viz.iso.layers[0].tint_rgb = [1.0_f32, 0.72_f32, 0.16_f32];
            state.post.viz.iso.layers[1].enabled = true;
            state.post.viz.iso.layers[1].field = ScalarFieldId::Temperature;
            state.post.viz.iso.layers[1].iso_value = 1165.0_f32;
            state.post.viz.iso.layers[1].color_by = None;
            state.post.viz.iso.layers[1].opacity = 0.34_f32;
            state.post.viz.iso.layers[1].lit_shading = true;
            state.post.viz.iso.layers[1].tint_rgb = [0.95_f32, 0.28_f32, 0.65_f32];
            state.post.viz.mark_all_dirty();
            camera.azimuth = 1.05;
            camera.elevation = 0.28;
            camera.distance *= 1.56;
        }
        "volume" | "plume" => {
            state.post.apply_look_preset(PresentationLookPreset::ThermalPlumeStudio, &state.surface);
            state.post.section_plane.enabled = false;
            state.post.viz.planes[0].enabled = false;
            state.post.viz.iso.layers[0].enabled = false;
            state.post.viz.volume.enabled = true;
            state.post.viz.volume.show_bounds_wire = true;
            state.post.viz.volume.density_scale = 4.2_f32;
            state.post.viz.volume.threshold_low = 0.22_f32;
            state.post.viz.volume.threshold_high = 0.85_f32;
            state.post.viz.volume.gamma = 1.15_f32;
            state.post.viz.mark_all_dirty();
            camera.azimuth = 1.08;
            camera.elevation = 0.26;
            camera.distance *= 1.58;
        }
        "streamlines" | "stream" | "aero" => {
            state.post.apply_look_preset(PresentationLookPreset::AeroFlowStudio, &state.surface);
            state.post.viz.streamlines.enabled = true;
            state.post.viz.streamlines.n_lines = 28;
            state.post.viz.streamlines.animate_pulses = true;
            state.post.viz.streamlines.ribbon_width_factor = 1.05_f32;
            state.post.viz.iso.layers[0].enabled = true;
            state.post.viz.iso.layers[0].field = ScalarFieldId::QCriterion;
            state.post.viz.iso.layers[0].iso_value = 1.6e5_f32;
            state.post.viz.iso.layers[0].opacity = 0.48_f32;
            state.post.viz.anim.mode = AnimationMode::FlowPulses;
            state.post.viz.anim.playing = true;
            state.post.viz.anim.phase = 0.35_f32;
            state.post.viz.anim.time_s = 1.2_f32;
            state.post.viz.mark_all_dirty();
            camera.azimuth = 0.94;
            camera.elevation = 0.28;
            camera.distance *= 1.56;
        }
        "spline" | "gradient" => {
            state.post.apply_look_preset(PresentationLookPreset::EngineeringUnlit, &state.surface);
            state.post.section_plane.enabled = false;
            state.post.viz.planes[0].enabled = false;
            state.post.splines.show_normal_needles = true;
            state.post.splines.hovered_sample = Some(14);
            ctx.data_mut(|d| d.insert_temp(egui::Id::new("post_eng_drawer_tab_override"), 0usize));
            state.post.viz.mark_all_dirty();
            camera.azimuth = 0.36;
            camera.elevation = 0.18;
            camera.distance *= 1.44;
        }
        "report" | "export" => {
            state.post.apply_look_preset(PresentationLookPreset::EngineeringUnlit, &state.surface);
            state.post.splines.show_normal_needles = true;
            ctx.data_mut(|d| d.insert_temp(egui::Id::new("post_eng_drawer_tab_override"), 3usize));
            state.post.viz.mark_all_dirty();
            camera.azimuth = 0.78;
            camera.elevation = 0.32;
            camera.distance *= 1.48;
        }
        _ => {}
    }
    state.sci_lut_dirty = true;
    state.sci_field_dirty = true;
    state.previz_dirty = true;
    state.viewport_dirty = true;
}

/// Synchronizes P1 section plane geometry from `PostState::section_plane` (preserving `show_contours` & `clip_surface`).
pub fn sync_primary_plane_to_viz(state: &mut CockpitState) {
    let sp = &state.post.section_plane;
    let p0 = &mut state.post.viz.planes[0];
    p0.enabled = sp.enabled;
    p0.origin = sp.origin;
    p0.normal = sp.normal;
}

/// Advances the post-processing animation controller while `playing == true`.
/// Returns `true` when repaints must continue (`anim.playing == true`).
pub fn tick_post_animation(
    state: &mut CockpitState,
    camera: &mut CameraState,
    dt_s: f32,
) -> bool {
    if !state.post.viz.anim.playing {
        return false;
    }
    let dt = dt_s.clamp(0.0_f32, 0.1_f32);
    let speed = state.post.viz.anim.speed.clamp(0.1_f32, 4.0_f32);
    state.post.viz.anim.time_s += dt * speed;
    let mut next_phase = state.post.viz.anim.phase + dt * speed * 0.22_f32;
    if state.post.viz.anim.looping {
        next_phase = next_phase.rem_euclid(1.0_f32);
    } else if next_phase >= 1.0_f32 {
        next_phase = 1.0_f32;
        state.post.viz.anim.playing = false;
    }
    state.post.viz.anim.phase = next_phase;
    let phase = next_phase;

    match state.post.viz.anim.mode {
        AnimationMode::FlowPulses => {
            state.viewport_dirty = true;
        }
        AnimationMode::TransientTimes => {
            let n_times = state.backend.result_times.len();
            if n_times > 1 {
                let target_idx = ((phase * n_times as f32).floor() as usize).min(n_times - 1);
                if target_idx != state.post.viz.anim.active_time_idx {
                    state.post.viz.anim.active_time_idx = target_idx;
                    let t_name = state.backend.result_times[target_idx].name.clone();
                    let field = state.backend.selected_result_field.clone();
                    if !field.is_empty() {
                        state.backend.push_action(BackendAction::LoadResultField {
                            time_dir: t_name,
                            field_name: field,
                        });
                    }
                }
            } else {
                // Smooth harmonic demo preview when no multi-timestep case is open
                let shift = (phase * std::f32::consts::TAU).sin() * 0.12_f32;
                let base_iso = 1265.0_f32 + 95.0_f32 * shift * 8.0_f32;
                state.post.viz.iso.layers[0].iso_value = base_iso.clamp(1120.0_f32, 1380.0_f32);
                state.post.viz.dirty_iso = true;
            }
            state.viewport_dirty = true;
        }
        AnimationMode::PlaneSweep => {
            let hy_half = ((state.surface.aabb_max[1] - state.surface.aabb_min[1]).abs() * 0.45_f64)
                .max(1.0e-3_f64) as f32;
            let s = (phase * std::f32::consts::TAU).sin();
            state.post.section_plane.enabled = true;
            state.post.section_plane.origin[1] = s * hy_half;
            sync_primary_plane_to_viz(state);
            state.post.viz.dirty_planes = true;
            state.previz_dirty = true;
            state.viewport_dirty = true;
        }
        AnimationMode::IsoSweep => {
            let lo = state.post.min_val;
            let hi = state.post.max_val;
            let t = 0.18_f32 + 0.68_f32 * (0.5_f32 - 0.5_f32 * (phase * std::f32::consts::TAU).cos());
            state.post.viz.iso.layers[0].enabled = true;
            state.post.viz.iso.layers[0].iso_value = lo + (hi - lo) * t;
            state.post.viz.dirty_iso = true;
            state.viewport_dirty = true;
        }
        AnimationMode::Turntable => {
            camera.azimuth += f64::from(dt * speed * 0.65_f32);
            state.viewport_dirty = true;
        }
    }
    state.post.viz.anim.playing
}

/// Handles left-click CAD surface raycasting when spline/line/BL-rake picking is active.
/// Returns `true` if the click was consumed by probe picking.
pub fn handle_post_viewport_pick(
    state: &mut CockpitState,
    camera: &CameraState,
    vp_rect: egui::Rect,
    click_pos: egui::Pos2,
    render_origin: DVec3,
    grid: Option<&crate::render::VolumeGrid3D>,
) -> bool {
    if state.tab != WorkspaceTab::Post || state.post.splines.pick_mode == ProbePickMode::None {
        return false;
    }
    let local = click_pos - vp_rect.min;
    let vp_size = [vp_rect.width().max(1.0), vp_rect.height().max(1.0)];
    let Some(hit) = raycast_surface_from_screen(
        camera,
        vp_size,
        [local.x, local.y],
        &state.surface,
        render_origin,
    ) else {
        state.last_status_msg = "Probe pick missed CAD surface - click directly on geometry".into();
        return true;
    };
    let patch_name = state
        .patches
        .iter()
        .find(|p| p.id == hit.patch_id)
        .map(|p| p.name.clone())
        .unwrap_or_else(|| format!("patch_{}", hit.patch_id));
    state
        .post
        .splines
        .apply_surface_hit(&hit, patch_name.clone(), &state.surface, grid);
    state.previz_dirty = true;
    state.viewport_dirty = true;
    state.last_status_msg = format!(
        "Probe point added on {} (s-mode: {})",
        patch_name,
        state.post.splines.pick_mode.label()
    );
    true
}

/// Starts interactive probe picking from context menu or shortcuts.
pub fn start_probe_pick(state: &mut CockpitState, kind: ProbeKind, mode: ProbePickMode) {
    state.set_tab(WorkspaceTab::Post);
    state.post.splines.start_new_probe(kind, mode);
    state.previz_dirty = true;
    state.viewport_dirty = true;
    state.last_status_msg = format!("Probe pick active: {}", mode.label());
}

/// Dispatches pending CSV, Markdown, HTML, and clean viewport PNG exports via native save dialog.
pub fn handle_post_export_actions(
    state: &mut CockpitState,
    vp: Option<&ViewportRenderer>,
    rs: Option<&egui_wgpu::RenderState>,
) {
    let Some(kind) = state.post.pending_export.take() else {
        return;
    };
    match kind {
        PostExportKind::ProbeCsv => {
            let Some(probe) = state.post.splines.active() else {
                state.last_status_msg = "No active probe to export".into();
                return;
            };
            let Some(path) = rfd::FileDialog::new()
                .add_filter("CSV Table", &["csv"])
                .set_file_name("probe_wall_gradient.csv")
                .save_file()
            else {
                return;
            };
            state.last_status_msg = match export_probe_csv(&path, probe) {
                Ok(()) => format!("Exported probe CSV -> {}", path.display()),
                Err(e) => format!("CSV export failed: {e}"),
            };
        }
        PostExportKind::ResidualsCsv => {
            let Some(path) = rfd::FileDialog::new()
                .add_filter("CSV Table", &["csv"])
                .set_file_name("solver_residuals.csv")
                .save_file()
            else {
                return;
            };
            state.last_status_msg = match export_residuals_csv(&path, &state.solve) {
                Ok(()) => format!("Exported residuals CSV -> {}", path.display()),
                Err(e) => format!("Residuals CSV export failed: {e}"),
            };
        }
        PostExportKind::ViewportPng => {
            let (Some(vp), Some(rs)) = (vp, rs) else {
                state.last_status_msg = "GPU viewport unavailable for PNG export".into();
                return;
            };
            let Some(path) = rfd::FileDialog::new()
                .add_filter("PNG Image", &["png"])
                .set_file_name("cfdsolver_viewport.png")
                .save_file()
            else {
                return;
            };
            state.last_status_msg = match vp.export_viewport_png(&rs.device, &rs.queue, &path) {
                Ok(()) => format!("Exported clean viewport PNG -> {}", path.display()),
                Err(e) => format!("PNG export failed: {e}"),
            };
        }
        PostExportKind::ReportMd => {
            let Some(path) = rfd::FileDialog::new()
                .add_filter("Markdown Report", &["md"])
                .set_file_name("cfdsolver_report.md")
                .save_file()
            else {
                return;
            };
            let mut sidecar_png: Option<String> = None;
            if state.post.report_cfg.include_viewport_image {
                if let (Some(vp), Some(rs)) = (vp, rs) {
                    let png_path = path.with_extension("png");
                    if vp.export_viewport_png(&rs.device, &rs.queue, &png_path).is_ok() {
                        sidecar_png = png_path.file_name().map(|s| s.to_string_lossy().into_owned());
                    }
                }
            }
            let snap = build_report_snapshot(state);
            state.last_status_msg = match export_engineering_report_md(
                &path,
                &snap,
                &state.post.report_cfg,
                sidecar_png.as_deref(),
            ) {
                Ok(()) => format!("Exported Markdown report -> {}", path.display()),
                Err(e) => format!("Markdown report export failed: {e}"),
            };
        }
        PostExportKind::ReportHtml => {
            let Some(path) = rfd::FileDialog::new()
                .add_filter("HTML Technical Report", &["html"])
                .set_file_name("cfdsolver_report.html")
                .save_file()
            else {
                return;
            };
            let png_bytes = if state.post.report_cfg.include_viewport_image {
                match (vp, rs) {
                    (Some(vp), Some(rs)) => vp.export_viewport_png_bytes(&rs.device, &rs.queue).ok(),
                    _ => None,
                }
            } else {
                None
            };
            let snap = build_report_snapshot(state);
            state.last_status_msg = match export_engineering_report_html(
                &path,
                &snap,
                &state.post.report_cfg,
                png_bytes.as_deref(),
            ) {
                Ok(()) => format!("Exported HTML report -> {}", path.display()),
                Err(e) => format!("HTML report export failed: {e}"),
            };
        }
    }
}

/// Builds a `ReportSnapshot` from live `CockpitState`.
pub fn build_report_snapshot(state: &CockpitState) -> ReportSnapshot<'_> {
    let source_tag = if state.post.splines.active().is_some_and(|p| p.from_backend) {
        "Backend"
    } else {
        "Demo"
    };
    ReportSnapshot {
        geometry_name: &state.surface.name,
        tri_count: state.surface.triangle_count(),
        patch_count: state.patches.len(),
        active_field_label: state.post.active_field.label(),
        colormap_label: state.post.colormap.label(),
        field_min: state.post.min_val,
        field_max: state.post.max_val,
        mesh_cell_count: state.solve.quality.skew_hist.iter().map(|&c| c as usize).sum(),
        solver_mode: &state.backend.recommended_solver,
        active_modules: state
            .active_blocks
            .iter()
            .map(|b| format!("{} ({})", b.display_name, b.variant))
            .collect(),
        probe: state.post.splines.active(),
        source_tag,
    }
}

/// Exports field palette overrides for `project.toml` schema v3.
pub fn collect_project_field_presets(state: &CockpitState) -> Vec<ProjectFieldPreset> {
    state
        .post
        .viz
        .presets
        .overrides
        .iter()
        .map(|(k, p)| ProjectFieldPreset {
            field: k.clone(),
            colormap: format!("{:?}", p.colormap),
            discrete_bands: p.discrete_bands,
            reverse_lut: p.reverse_lut,
            log_scale: p.log_scale,
            zero_lock: p.zero_lock,
        })
        .collect()
}

/// Applies `project.toml` v3 `[[field_presets]]` back into `RepresentationPresetStore`.
pub fn apply_project_field_presets(state: &mut CockpitState, presets: Vec<ProjectFieldPreset>) {
    use crate::render::colormaps::ColormapId;
    for fp in presets {
        let Some(field) = field_from_key(&fp.field) else { continue };
        let cmap = ColormapId::ALL
            .iter()
            .copied()
            .find(|c| format!("{c:?}") == fp.colormap)
            .unwrap_or_else(|| field.default_colormap());
        let mut p = state.post.viz.presets.preset_for(field);
        p.colormap = cmap;
        p.discrete_bands = fp.discrete_bands.clamp(1, 24);
        p.reverse_lut = fp.reverse_lut;
        p.log_scale = fp.log_scale;
        p.zero_lock = fp.zero_lock;
        state.post.viz.presets.save_override(field, p);
        if state.post.active_field == field {
            state.post.apply_field_preset(&state.surface, field);
            state.sci_lut_dirty = true;
            state.sci_field_dirty = true;
        }
    }
    let _ = field_key(state.post.active_field);
}

/// Resolves a sample CAD path relative to repo root (from `ipc`, current dir, or `CARGO_MANIFEST_DIR`).
pub fn resolve_sample_cad_path(rel_or_abs: &std::path::Path, repo_root: Option<&std::path::Path>) -> std::path::PathBuf {
    if rel_or_abs.is_absolute() && rel_or_abs.exists() {
        return rel_or_abs.to_path_buf();
    }
    if rel_or_abs.exists() {
        return rel_or_abs.to_path_buf();
    }
    if let Some(root) = repo_root {
        let cand = root.join(rel_or_abs);
        if cand.exists() {
            return cand;
        }
    }
    std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel_or_abs)
}

static IMPORT_TEMP_SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Dispatches `geometry.import` using `"m"` automatically for Siemens NX `.prt` files.
pub fn dispatch_geometry_import(
    state: &mut CockpitState,
    ipc: Option<&crate::ipc::IpcClient>,
    path: &std::path::Path,
) -> Option<std::path::PathBuf> {
    let resolved = resolve_sample_cad_path(path, ipc.map(|c| c.repo_root()));
    let Some(ipc) = ipc else {
        state.last_status_msg = "Backend IPC not connected - cannot import CAD".into();
        return None;
    };
    let seq = IMPORT_TEMP_SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let tmp = std::env::temp_dir().join(format!("cfdsolver_import_{}_{seq}.cfdgeo01", std::process::id()));
    let is_prt = resolved
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("prt"));
    let unit = if is_prt { "m" } else { state.import_unit.as_str() };
    match ipc.request_geometry_import(&resolved, unit, &tmp) {
        Ok(_) => {
            state.last_status_msg = format!("Importing {} (unit={unit}) via backend...", resolved.display());
            Some(resolved)
        }
        Err(e) => {
            state.last_status_msg = format!("Import RPC failed: {e}");
            None
        }
    }
}

/// Exports a sample HTML report headless/non-interactively (used for automated audit verification).
pub fn export_sample_report_to_path(
    state: &CockpitState,
    vp: Option<&ViewportRenderer>,
    rs: Option<&egui_wgpu::RenderState>,
    path: &std::path::Path,
) -> Result<(), String> {
    let png_bytes = match (vp, rs) {
        (Some(vp), Some(rs)) => vp.export_viewport_png_bytes(&rs.device, &rs.queue).ok(),
        _ => None,
    };
    let snap = build_report_snapshot(state);
    export_engineering_report_html(path, &snap, &state.post.report_cfg, png_bytes.as_deref())
}

/// Builds the GPU `SciUniforms` struct from active post-processing and compare state.
pub fn build_sci_uniforms(state: &CockpitState, vp_width_px: u32) -> crate::render::SciUniforms {
    let p = &state.post;
    let mut flags = 0u32;
    if p.flat_per_cell { flags |= 1; }
    if p.show_iso_lines { flags |= 2; }
    if p.oor_hatching { flags |= 4; }
    if p.section_plane.enabled && p.viz.planes[0].clip_surface { flags |= 8; }
    if p.section_plane.cap_hatched { flags |= 16; }
    let cmp_mode = state.compare.mode;
    let wipe_on = state.tab == WorkspaceTab::Compare
        && matches!(
            cmp_mode,
            crate::state::compare_state::CompareMode::Wipe
                | crate::state::compare_state::CompareMode::Split
        );
    if wipe_on { flags |= 32; }
    if state.compare.show_surface_lic { flags |= 64; }
    let mesh_focus = state.tab == WorkspaceTab::Setup
        && matches!(
            state.setup_tree.selected,
            crate::state::setup_tree::TreeNodeId::MeshGlobal
                | crate::state::setup_tree::TreeNodeId::MeshInflation
                | crate::state::setup_tree::TreeNodeId::MeshRefinementZones
                | crate::state::setup_tree::TreeNodeId::MeshQuality
        );
    if state.tab == WorkspaceTab::Solve || mesh_focus { flags |= 128; }
    if p.viz.log_scale { flags |= 256; }
    let split_frac = if cmp_mode == crate::state::compare_state::CompareMode::Split {
        0.5_f32
    } else {
        state.compare.wipe_pos
    };
    let wipe_x_px = (split_frac * (vp_width_px as f32)).round().max(1.0) as u32;
    let ext = (state.surface.aabb_max[1] - state.surface.aabb_min[1]).max(0.01) as f32;
    let rim_w = if p.section_plane.amber_rim { ext * 0.012_f32 } else { 0.0_f32 };
    let n = glam::Vec3::from(p.section_plane.normal).normalize_or(glam::Vec3::Y);
    crate::render::SciUniforms {
        range: [p.min_val, p.max_val, p.discrete_bands as f32, rim_w],
        flags: [flags, wipe_x_px, 0, 0],
        plane_origin: [p.section_plane.origin[0], p.section_plane.origin[1], p.section_plane.origin[2], 0.0],
        plane_normal: [n.x, n.y, n.z, 0.0],
        nan_color: crate::render::nan_linear_rgba(p.colormap),
    }
}

/// Saves an `egui::ColorImage` screenshot directly to a PNG file.
pub fn save_color_image_png(path: &std::path::Path, image: &egui::ColorImage) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    let file = std::fs::File::create(path).map_err(|e| e.to_string())?;
    let w = std::io::BufWriter::new(file);
    let mut encoder = png::Encoder::new(w, image.size[0] as u32, image.size[1] as u32);
    encoder.set_color(png::ColorType::Rgba);
    encoder.set_depth(png::BitDepth::Eight);
    let mut writer = encoder.write_header().map_err(|e| e.to_string())?;
    let mut raw = Vec::with_capacity(image.pixels.len() * 4);
    for p in &image.pixels {
        raw.extend_from_slice(&p.to_array());
    }
    writer.write_image_data(&raw).map_err(|e| e.to_string())?;
    Ok(())
}
