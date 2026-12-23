//! Main `eframe::App` wiring together `CockpitState`, `IpcClient`, `ViewportRenderer`, and `src/ui/`.

use std::path::PathBuf;

use eframe::egui_wgpu;
use glam::Vec2;

use crate::app_backend::{dispatch_backend_actions, handle_ipc_event};
use crate::app_post_viz::{
    apply_post_mode_preset, apply_project_field_presets, build_sci_uniforms,
    collect_project_field_presets, dispatch_geometry_import, export_sample_report_to_path,
    handle_post_export_actions, handle_post_viewport_pick, save_color_image_png,
    sync_primary_plane_to_viz, tick_post_animation,
};
use crate::app_ux::{
    draw_and_handle_post_gizmos, handle_extended_shortcuts, push_status_toast_if_changed,
    update_cursor_world_coords, ViewportUxState,
};
use crate::ipc::IpcClient;
use crate::render::{CameraPreset, CameraState, ViewportRenderer};
use crate::state::backend_session::BackendAction;
use crate::state::post_state::PostExportKind;
use crate::state::spline_probe::ProbePickMode;
use crate::state::{BackendStatus, CockpitState, OverlayMode, WorkspaceTab};
use crate::ui::{
    bc_hud::draw_bc_hud_overlays,
    block_stack::draw_block_stack,
    compare_hud::{draw_compare_overlays, draw_radial_pie_menu},
    context_menu::{draw_viewport_context_menu, ViewportContextMenu},
    howto_modal::draw_howto_modal,
    material_editor_modal::draw_material_editor_modal,
    module_config_modal::draw_module_config_modal,
    node_graph::draw_workflow_graph_drawer,
    outliner::draw_outliner_and_inspector,
    post_drawer::{draw_post_legend_overlay, draw_post_plot_drawer},
    solve_drawer::{
        draw_defect_cell_callout, draw_solve_monitor_drawer, draw_solve_right_inspector,
    },
    theme::{apply_cockpit_theme, CockpitThemeId},
    toasts::{draw_modal_scrim, draw_toast_stack, prune_expired_toasts},
    top_bar::draw_top_bar,
    viewcube::{draw_viewcube, ViewCubeAction},
    viewport_chrome::{
        draw_arrow_legend_pill, draw_command_palette, draw_scale_jump_hud, draw_status_bar,
        draw_viewport_header,
    },
};

#[derive(Debug, Clone, Default)]
pub struct LaunchConfig {
    pub screenshot_path: Option<PathBuf>,
    pub initial_tab: Option<crate::state::WorkspaceTab>,
    pub initial_shading: Option<crate::state::ShadingMode>,
    pub initial_overlays: Option<crate::state::OverlayMode>,
    pub show_gizmos: Option<bool>,
    pub open_pie_menu: bool,
    pub open_howto: bool,
    pub open_material_editor: bool,
    pub open_config_module: Option<String>,
    pub post_mode: Option<String>,
    pub export_report_path: Option<PathBuf>,
    pub initial_cad_path: Option<PathBuf>,
    pub initial_theme: Option<CockpitThemeId>,
}

pub struct CfdCockpitApp {
    state: CockpitState,
    camera: CameraState,
    viewport: Option<ViewportRenderer>,
    render_state: Option<egui_wgpu::RenderState>,
    ipc: Option<IpcClient>,
    shm_consumer: Option<crate::io::ShmConsumer>,
    pending_import_file: Option<PathBuf>,
    awaiting_initial_cad: bool,
    screenshot_path: Option<PathBuf>,
    export_report_path: Option<PathBuf>,
    post_mode_init: Option<String>,
    screenshot_requested: bool,
    frame_counter: u32,
    viewport_ctx_menu: ViewportContextMenu,
    ux: ViewportUxState,
    last_toast_msg: String,
    startup_instant: std::time::Instant,
    last_frame_instant: std::time::Instant,
}

impl CfdCockpitApp {
    pub fn new(cc: &eframe::CreationContext<'_>, cfg: LaunchConfig) -> Self {
        let mut state = CockpitState::default();
        if let Some(th) = cfg.initial_theme { state.ui_theme = th; }
        apply_cockpit_theme(&cc.egui_ctx, state.ui_theme);
        if let Some(t) = cfg.initial_tab { state.set_tab(t); }
        if let Some(s) = cfg.initial_shading { state.shading = s; }
        if let Some(o) = cfg.initial_overlays { state.overlay_mode = o; }
        if let Some(g) = cfg.show_gizmos { state.gizmos.show_any = g; }
        if cfg.open_pie_menu { state.compare.pie_menu_open = true; }
        if cfg.open_howto { state.howto_open = true; }
        if cfg.open_material_editor { state.backend.material_editor_open = true; }
        if let Some(mod_id) = cfg.open_config_module { state.config_modal_module_id = Some(mod_id); }
        let mut camera = CameraState::default();
        camera.fit_aabb(state.surface.aabb_min, state.surface.aabb_max);
        if cfg.initial_tab == Some(WorkspaceTab::Post) || cfg.post_mode.is_some() {
            let hy = state.surface.aabb_max[1] - state.surface.aabb_min[1];
            camera.target.y += hy * 0.04;
            camera.distance *= 1.06;
        }
        if let Some(pm) = cfg.post_mode.as_deref() {
            apply_post_mode_preset(&mut state, &mut camera, pm, &cc.egui_ctx);
        }

        let render_state = cc.wgpu_render_state.clone();
        let viewport = render_state.as_ref().map(|rs| {
            let info = rs.adapter.get_info();
            state.adapter_name = format!("{} ({:?})", info.name, info.backend);
            let mut vp = ViewportRenderer::new(rs, 1280, 720);
            vp.upload_surface(&rs.device, &state.surface);
            vp.update_face_styles(&rs.queue, &state.spatial_rules.face_styles);
            vp.update_previz(
                &rs.device,
                &state.surface,
                &state.spatial_rules,
                &state.gizmos,
                &state.post,
            );
            vp.upload_sci_lut(&rs.queue, state.post.colormap, state.post.discrete_bands, state.post.viz.reverse_lut);
            vp.upload_sci_scalars(
                &rs.device,
                &state.post.vertex_scalars,
                &state.post.cell_scalars,
            );
            vp.update_post_viz(&rs.device, &rs.queue, &state.surface, &state.post, state.selected_patch);
            state.surface_dirty = false;
            state.face_style_dirty = false;
            state.previz_dirty = false;
            state.sci_lut_dirty = false;
            state.sci_field_dirty = false;
            state.post.viz.dirty_volume = false;
            state.post.viz.dirty_iso = false;
            state.post.viz.dirty_streamlines = false;
            state.post.viz.dirty_planes = false;
            vp
        });

        let ipc = match IpcClient::spawn_default() {
            Ok(client) => {
                let _ = client.request_hello();
                let _ = client.request_schema();
                let _ = client.request_materials_list();
                let _ = client.request_physics_capabilities();
                let _ = client.request_optimization_capabilities();
                Some(client)
            }
            Err(err) => {
                state.backend_status = BackendStatus::Error(err.clone());
                state.last_status_msg = format!("Offline mode: {err}");
                None
            }
        };

        let mut pending_import_file = None;
        let mut awaiting_initial_cad = false;
        if let Some(cad_path) = cfg.initial_cad_path {
            if let Some(resolved) = dispatch_geometry_import(&mut state, ipc.as_ref(), &cad_path) {
                pending_import_file = Some(resolved);
                awaiting_initial_cad = true;
            }
        }

        Self {
            state,
            camera,
            viewport,
            render_state,
            ipc,
            shm_consumer: None,
            pending_import_file,
            awaiting_initial_cad,
            screenshot_path: cfg.screenshot_path,
            export_report_path: cfg.export_report_path,
            post_mode_init: cfg.post_mode,
            screenshot_requested: false,
            frame_counter: 0,
            viewport_ctx_menu: ViewportContextMenu::default(),
            ux: ViewportUxState::default(),
            last_toast_msg: String::new(),
            startup_instant: std::time::Instant::now(),
            last_frame_instant: std::time::Instant::now(),
        }
    }

    fn poll_ipc(&mut self) {
        let Some(ipc) = self.ipc.as_ref() else { return };
        let events = ipc.poll_events();
        let pending = self.pending_import_file.as_deref();
        for ev in events {
            handle_ipc_event(ev, &mut self.state, &mut self.camera, pending, Some(ipc));
        }
    }

    fn poll_shm(&mut self) {
        if self.state.backend.shm_connect_requested {
            self.state.backend.shm_connect_requested = false;
            let ring = self.state.solve.shm_ring_name.clone();
            match crate::io::ShmConsumer::open(&ring) {
                Ok(c) => {
                    self.shm_consumer = Some(c);
                    self.state.solve.shm_connected = true;
                    self.state.last_status_msg = format!("Connected SHM ring '{ring}'");
                }
                Err(e) => {
                    self.shm_consumer = None;
                    self.state.solve.shm_connected = false;
                    self.state.last_status_msg = format!("SHM ring '{ring}' not ready: {e}");
                }
            }
        }
        if self.frame_counter % 4 != 0 { return; }
        let Some(consumer) = self.shm_consumer.as_mut() else { return };
        let preferred = match self.state.post.active_field {
            crate::state::post_state::ScalarFieldId::Pressure | crate::state::post_state::ScalarFieldId::Cp => "p",
            crate::state::post_state::ScalarFieldId::VelocityMag => "U",
            _ => "T",
        };
        let Some(snap) = consumer.poll_latest(preferred) else { return };
        self.state.solve.shm_last_seq = snap.step_id;
        self.state.solve.shm_sim_time = snap.sim_time;
        self.state.solve.shm_fields = snap.field_names;
        if let Some(r) = snap.residuals {
            self.state.solve.ingest_live_residual(r.iter, r.res_u, r.res_p, r.res_t, r.courant_max, r.max_cont_err);
        }
        if !snap.vectors.is_empty() { self.state.post.cell_vectors = snap.vectors; }
        if !snap.scalars.is_empty() {
            let n_tris = self.state.surface.triangle_count();
            let mapped = if self.state.surface.tri_cell_id.len() == n_tris && n_tris > 0 && self.state.surface.tri_cell_id.iter().all(|&c| (c as usize) < snap.scalars.len()) {
                self.state.surface.tri_cell_id.iter().map(|&c| snap.scalars[c as usize]).collect()
            } else if snap.scalars.len() == n_tris { snap.scalars.clone() } else { Vec::new() };
            self.state.post.loaded_field_raw = snap.scalars;
            if let Some(nm) = snap.active_field_name { self.state.post.loaded_field_name = nm; }
            if let Some(m) = Some(mapped).filter(|v| !v.is_empty()) {
                let n_verts = self.state.surface.positions_f64.len();
                let (mut vsum, mut vcnt) = (vec![0.0_f64; n_verts], vec![0u32; n_verts]);
                let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
                for (t, &v) in m.iter().enumerate() {
                    if !v.is_finite() { continue; }
                    lo = lo.min(v); hi = hi.max(v);
                    for k in 0..3 {
                        if let Some(&iu) = self.state.surface.indices.get(t * 3 + k) {
                            let vi = iu as usize;
                            if vi < n_verts { vsum[vi] += f64::from(v); vcnt[vi] += 1; }
                        }
                    }
                }
                self.state.post.vertex_scalars = vsum.into_iter().zip(vcnt).map(|(s, c)| if c > 0 { (s / f64::from(c)) as f32 } else { 0.0_f32 }).collect();
                self.state.post.cell_scalars = m;
                if lo.is_finite() && hi.is_finite() {
                    self.state.post.min_val = lo;
                    self.state.post.max_val = if (hi - lo).abs() < 1.0e-6 { lo + 1.0 } else { hi };
                }
                self.state.custom_field_upload_pending = true;
                self.state.previz_dirty = true;
                self.state.viewport_dirty = true;
            }
        }
    }

    fn trigger_open_project(&mut self) {
        let Some(path) = rfd::FileDialog::new().add_filter("CFDSolver Project Intent", &["toml"]).pick_file() else { return };
        let intent = match crate::io::ProjectIntent::load_from_path(&path) {
            Ok(i) => i,
            Err(e) => { self.state.last_status_msg = format!("Open project.toml failed: {e}"); return; }
        };
        self.state.import_unit = intent.import_unit;
        self.state.selected_fluid_material = intent.fluid_material;
        self.state.selected_solid_material = intent.solid_material;
        let fallbacks = crate::state::physics_catalog::build_fallback_schemas();
        let blocks: Vec<_> = intent.active_modules.into_iter().filter_map(|(id, var)| {
            let sc = self.state.schema_catalog.iter().find(|s| s.module_id == id).or_else(|| fallbacks.iter().find(|s| s.module_id == id))?;
            let mut b = crate::state::ActivePhysicsBlock::from_schema(sc);
            crate::state::physics_catalog::hydrate_block_defaults(&mut b);
            if !var.is_empty() { b.variant = var; }
            Some(b)
        }).collect();
        if !blocks.is_empty() { self.state.active_blocks = blocks; }
        self.state.graph.cht_params.scheme = intent.cht_scheme;
        self.state.graph.cht_params.r_contact_m2kw = intent.cht_r_contact;
        self.state.gizmos.farfield.upstream_l = intent.farfield_multipliers[0];
        self.state.gizmos.farfield.downstream_l = intent.farfield_multipliers[1];
        self.state.gizmos.farfield.lateral_l = intent.farfield_multipliers[2];
        self.state.gizmos.mrf.rpm = intent.mrf_rpm;
        if let Some(m) = intent.mesh {
            self.state.backend.mesh_base_cell_mm = m.base_cell_mm;
            self.state.backend.mesh_domain_mode = m.domain_mode;
            self.state.backend.bl_layers = m.bl_layers;
            self.state.backend.bl_growth_ratio = m.bl_growth_ratio;
            self.state.backend.bl_first_layer_um = m.bl_first_layer_um;
        }
        self.state.backend.refinement_zones = intent.refinement_zones.into_iter().map(|z| {
            crate::state::backend_session::RefinementZoneSpec { target_patch: z.target_patch, level: z.level, radius_m: z.radius_m, size_m: z.size_m }
        }).collect();
        apply_project_field_presets(&mut self.state, intent.field_presets);
        if let Some(th) = intent.ui_theme.as_deref().and_then(CockpitThemeId::from_id_str) {
            self.state.ui_theme = th;
            self.state.theme_dirty = true;
        }
        self.state.sync_graph();
        self.state.previz_dirty = true;
        self.state.viewport_dirty = true;
        self.state.last_status_msg = format!("Loaded {}", path.display());
    }

    fn trigger_open_case_dialog(&mut self) {
        if let Some(dir) = rfd::FileDialog::new().pick_folder() {
            self.state.backend.push_action(BackendAction::OpenCaseDir(dir));
        }
    }

    fn trigger_save_project(&mut self) {
        let Some(path) = rfd::FileDialog::new()
            .add_filter("CFDSolver Project Intent", &["toml"])
            .set_file_name("project.toml")
            .save_file()
        else {
            return;
        };
        let intent = crate::io::ProjectIntent {
            schema_version: 3,
            geometry_name: self.state.surface.name.clone(),
            import_unit: self.state.import_unit.clone(),
            fluid_material: self.state.selected_fluid_material.clone(),
            solid_material: self.state.selected_solid_material.clone(),
            active_modules: self
                .state
                .active_blocks
                .iter()
                .map(|b| (b.module_id.clone(), b.variant.clone()))
                .collect(),
            cht_scheme: self.state.graph.cht_params.scheme.clone(),
            cht_r_contact: self.state.graph.cht_params.r_contact_m2kw,
            spatial_rules_count: self.state.spatial_rules.rules.len(),
            farfield_multipliers: [
                self.state.gizmos.farfield.upstream_l,
                self.state.gizmos.farfield.downstream_l,
                self.state.gizmos.farfield.lateral_l,
            ],
            mrf_rpm: self.state.gizmos.mrf.rpm,
            mesh: Some(crate::io::ProjectMeshConfig {
                base_cell_mm: self.state.backend.mesh_base_cell_mm,
                domain_mode: self.state.backend.mesh_domain_mode.clone(),
                bl_layers: self.state.backend.bl_layers,
                bl_growth_ratio: self.state.backend.bl_growth_ratio,
                bl_first_layer_um: self.state.backend.bl_first_layer_um,
            }),
            refinement_zones: self.state.backend.refinement_zones.iter().map(|z| {
                crate::io::ProjectRefinementZone { target_patch: z.target_patch.clone(), level: z.level, radius_m: z.radius_m, size_m: z.size_m }
            }).collect(),
            field_presets: collect_project_field_presets(&self.state),
            ui_theme: Some(self.state.ui_theme.id_str().to_string()),
        };
        match intent.save_to_path(&path) {
            Ok(()) => {
                self.state.last_status_msg = format!("Saved {}", path.display());
            }
            Err(e) => {
                self.state.last_status_msg = format!("Save project.toml failed: {e}");
            }
        }
    }

    fn trigger_import_path(&mut self, path: PathBuf) {
        if let Some(resolved) = dispatch_geometry_import(&mut self.state, self.ipc.as_ref(), &path) {
            self.pending_import_file = Some(resolved);
        }
    }

    fn trigger_import_dialog(&mut self) {
        if let Some(path) = rfd::FileDialog::new()
            .add_filter("CAD Geometry", &["step", "stp", "stl", "obj", "prt"])
            .pick_file()
        {
            self.trigger_import_path(path);
        }
    }

    fn reconnect_ipc(&mut self) {
        match IpcClient::spawn_default() {
            Ok(client) => {
                let _ = client.request_hello();
                let _ = client.request_schema();
                let _ = client.request_materials_list();
                let _ = client.request_physics_capabilities();
                let _ = client.request_optimization_capabilities();
                self.ipc = Some(client);
                self.state.backend_status = BackendStatus::Connecting;
                self.state.last_status_msg = "Reconnecting to backend.ipc.service...".into();
            }
            Err(err) => {
                self.ipc = None;
                self.state.backend_status = BackendStatus::Error(err.clone());
                self.state.last_status_msg = format!("Reconnect failed: {err}");
            }
        }
    }

    fn handle_shortcuts(&mut self, ctx: &egui::Context) {
        handle_extended_shortcuts(ctx, &mut self.state, &mut self.camera);
    }
}

impl eframe::App for CfdCockpitApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.frame_counter = self.frame_counter.saturating_add(1);
        let now = std::time::Instant::now();
        let dt_s = now.duration_since(self.last_frame_instant).as_secs_f32();
        self.last_frame_instant = now;
        if self.state.theme_dirty {
            apply_cockpit_theme(ctx, self.state.ui_theme);
            self.state.theme_dirty = false;
            self.state.viewport_dirty = true;
        }
        self.poll_ipc();
        self.poll_shm();
        self.handle_shortcuts(ctx);
        if tick_post_animation(&mut self.state, &mut self.camera, dt_s) {
            ctx.request_repaint_after(std::time::Duration::from_millis(33));
        }
        push_status_toast_if_changed(&mut self.last_toast_msg, &mut self.state);
        if prune_expired_toasts(&mut self.state.toasts, now) {
            ctx.request_repaint_after(std::time::Duration::from_millis(180));
        }
        let _ = &self.post_mode_init;

        // Built-in self-screenshot mode (`--screenshot <out.png>`) for automated visual comparison
        if let Some(out_path) = self.screenshot_path.clone() {
            let captured = ctx.input(|i| {
                i.events.iter().find_map(|ev| match ev {
                    egui::Event::Screenshot { image, .. } => Some(image.clone()),
                    _ => None,
                })
            });
            if let Some(img) = captured {
                if let Err(e) = save_color_image_png(&out_path, &img) {
                    eprintln!("Screenshot save failed: {e}");
                }
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                return;
            }
            if !self.screenshot_requested
                && ((!self.awaiting_initial_cad && self.frame_counter >= 6)
                    || self.startup_instant.elapsed() >= std::time::Duration::from_secs(45))
            {
                self.screenshot_requested = true;
                self.state.viewport_dirty = true;
                if let Some(rp) = self.export_report_path.take() {
                    if let Err(e) = export_sample_report_to_path(&self.state, self.viewport.as_ref(), self.render_state.as_ref(), &rp) {
                        eprintln!("Report export failed: {e}");
                    }
                }
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(
                    egui::UserData::default(),
                ));
            }
            ctx.request_repaint_after(std::time::Duration::from_millis(40));
        }

        // Poll lightly while waiting for async backend responses or live demo solver; otherwise 0% idle!
        if self.state.backend.active_solver_job_id.is_some() {
            if self.frame_counter % 15 == 0 {
                self.state.backend.push_action(BackendAction::PollSolverJob);
            }
            let ms = if self.shm_consumer.is_some() { 80 } else { 120 };
            ctx.request_repaint_after(std::time::Duration::from_millis(ms));
        } else if self.state.solve.running && !self.state.solve.paused {
            if self.shm_consumer.is_none() {
                self.state.solve.step_demo_iteration();
            }
            ctx.request_repaint_after(std::time::Duration::from_millis(80));
        } else if self.ipc.as_ref().is_some_and(|c| c.has_pending()) {
            ctx.request_repaint_after(std::time::Duration::from_millis(50));
        }
        if self.state.backend.active_opt_job_id.is_some() {
            if self.frame_counter % 15 == 0 {
                self.state.backend.push_action(BackendAction::PollOptimizationJob);
                self.state.backend.push_action(BackendAction::PollOptTelemetry);
            }
            ctx.request_repaint_after(std::time::Duration::from_millis(120));
        }

        let top_actions = draw_top_bar(ctx, &mut self.state);
        if top_actions.import_cad_clicked { self.trigger_import_dialog(); }
        if let Some(sample_path) = top_actions.load_sample_cad { self.trigger_import_path(sample_path); }
        if top_actions.reset_demo_blade_clicked {
            let surf = crate::io::build_demo_turbine_blade();
            self.camera.fit_aabb(surf.aabb_min, surf.aabb_max);
            self.state.set_surface(surf);
            self.state.last_status_msg = "Reset to built-in Demo Turbine Blade".into();
        }
        if top_actions.open_case_clicked { self.trigger_open_case_dialog(); }
        if top_actions.open_project_clicked { self.trigger_open_project(); }
        if top_actions.save_project_clicked { self.trigger_save_project(); }
        if top_actions.validate_case_clicked { self.state.backend.push_action(BackendAction::ValidateCase); }
        if top_actions.generate_case_clicked { self.state.backend.push_action(BackendAction::GenerateCase); }
        if top_actions.sync_patches_clicked { self.state.backend.push_action(BackendAction::SyncPatchesToBackend); }
        if top_actions.material_editor_clicked { self.state.backend.material_editor_open = true; }
        if top_actions.export_png_clicked { self.state.post.pending_export = Some(PostExportKind::ViewportPng); }
        if top_actions.export_report_html_clicked { self.state.post.pending_export = Some(PostExportKind::ReportHtml); }
        if top_actions.export_probe_csv_clicked { self.state.post.pending_export = Some(PostExportKind::ProbeCsv); }
        if top_actions.reset_all_clicked { self.state.backend.push_action(BackendAction::ResetAllDefaults); }
        if top_actions.reconnect_clicked { self.reconnect_ipc(); }
        if top_actions.cancel_job_clicked { self.state.backend.push_action(BackendAction::CancelActiveJob); }
        if top_actions.run_solver_clicked {
            self.state.set_tab(WorkspaceTab::Solve);
            self.state.backend.push_action(BackendAction::StartSolver);
        }

        let logs = self
            .ipc
            .as_ref()
            .map(|c| c.recent_stderr_logs())
            .unwrap_or_default();
        draw_status_bar(ctx, &mut self.state, &logs);
        draw_block_stack(ctx, &mut self.state);
        if self.state.import_cad_requested {
            self.state.import_cad_requested = false;
            self.trigger_import_dialog();
        }
        draw_outliner_and_inspector(ctx, &mut self.state);
        if matches!(self.state.tab, WorkspaceTab::Solve | WorkspaceTab::Meshing) {
            draw_solve_right_inspector(ctx, &mut self.state);
        }
        draw_workflow_graph_drawer(ctx, &mut self.state);
        if self.state.tab == WorkspaceTab::Post {
            draw_post_plot_drawer(ctx, &mut self.state);
        } else if self.state.tab == WorkspaceTab::Solve {
            draw_solve_monitor_drawer(ctx, &mut self.state);
        }
        let ctx_act = draw_viewport_context_menu(ctx, &mut self.state, &mut self.viewport_ctx_menu);
        if let Some(p) = ctx_act.preset {
            self.camera.apply_preset(p);
            self.state.viewport_dirty = true;
        }
        if ctx_act.fit_requested {
            self.camera
                .fit_aabb(self.state.surface.aabb_min, self.state.surface.aabb_max);
            self.state.viewport_dirty = true;
        }
        if ctx_act.import_cad_clicked {
            self.trigger_import_dialog();
        }
        dispatch_backend_actions(&mut self.state, self.ipc.as_ref(), &mut self.camera);

        // Central 3D Viewport Panel
        egui::CentralPanel::default()
            .frame(egui::Frame::NONE)
            .show(ctx, |ui| {
                let hdr = draw_viewport_header(ui, &mut self.state);
                if let Some(p) = hdr.preset {
                    self.camera.apply_preset(p);
                    self.state.viewport_dirty = true;
                }
                if hdr.fit_requested {
                    self.camera
                        .fit_aabb(self.state.surface.aabb_min, self.state.surface.aabb_max);
                    self.state.viewport_dirty = true;
                }

                let avail = ui.available_size().max(egui::vec2(64.0, 64.0));
                let ppp = ctx.pixels_per_point();
                let target_w = (avail.x * ppp).round().max(1.0) as u32;
                let target_h = (avail.y * ppp).round().max(1.0) as u32;

                if let (Some(vp), Some(rs)) = (&mut self.viewport, &self.render_state) {
                    if vp.resize_if_needed(rs, target_w, target_h) {
                        self.state.viewport_dirty = true;
                    }
                    if self.state.surface_dirty {
                        if self.awaiting_initial_cad && self.state.backend.active_geometry_id.is_some() {
                            self.awaiting_initial_cad = false;
                            self.camera.fit_aabb(self.state.surface.aabb_min, self.state.surface.aabb_max);
                            if let Some(pm) = self.post_mode_init.clone() {
                                apply_post_mode_preset(&mut self.state, &mut self.camera, &pm, ctx);
                            }
                            self.frame_counter = 0;
                        }
                        vp.upload_surface(&rs.device, &self.state.surface);
                        self.state.surface_dirty = false;
                        self.state.face_style_dirty = true;
                        self.state.previz_dirty = true;
                        self.state.post.viz.mark_all_dirty();
                        self.state.viewport_dirty = true;
                    }
                    if self.state.face_style_dirty {
                        self.state.apply_patch_visibility_to_styles();
                        vp.update_face_styles(&rs.queue, &self.state.spatial_rules.face_styles);
                        self.state.face_style_dirty = false;
                        self.state.viewport_dirty = true;
                    }
                    if self.state.previz_dirty {
                        vp.update_previz(
                            &rs.device,
                            &self.state.surface,
                            &self.state.spatial_rules,
                            &self.state.gizmos,
                            &self.state.post,
                        );
                        self.state.previz_dirty = false;
                        self.state.viewport_dirty = true;
                    }
                    if self.state.sci_lut_dirty {
                        vp.upload_sci_lut(
                            &rs.queue,
                            self.state.post.colormap,
                            self.state.post.discrete_bands,
                            self.state.post.viz.reverse_lut,
                        );
                        self.state.sci_lut_dirty = false;
                        self.state.viewport_dirty = true;
                    }
                    if self.state.custom_field_upload_pending {
                        vp.upload_sci_scalars(
                            &rs.device,
                            &self.state.post.vertex_scalars,
                            &self.state.post.cell_scalars,
                        );
                        self.state.post.viz.dirty_volume = true;
                        self.state.custom_field_upload_pending = false;
                        self.state.sci_field_dirty = false;
                        self.state.viewport_dirty = true;
                    }
                    if self.state.sci_field_dirty {
                        self.state.post.rebuild_field_buffers(&self.state.surface);
                        vp.upload_sci_scalars(
                            &rs.device,
                            &self.state.post.vertex_scalars,
                            &self.state.post.cell_scalars,
                        );
                        self.state.post.viz.dirty_volume = true;
                        self.state.sci_field_dirty = false;
                        self.state.viewport_dirty = true;
                    }
                    sync_primary_plane_to_viz(&mut self.state);
                    let pv_dirty = self.state.post.viz.dirty_volume
                        || self.state.post.viz.dirty_iso
                        || self.state.post.viz.dirty_streamlines
                        || self.state.post.viz.dirty_planes;
                    if pv_dirty {
                        vp.update_post_viz(&rs.device, &rs.queue, &self.state.surface, &self.state.post, self.state.selected_patch);
                        self.state.post.viz.dirty_volume = false;
                        self.state.post.viz.dirty_iso = false;
                        self.state.post.viz.dirty_streamlines = false;
                        self.state.post.viz.dirty_planes = false;
                        self.state.viewport_dirty = true;
                    }
                    if self.state.viewport_dirty {
                        let sci_u = build_sci_uniforms(&self.state, vp.size().0);
                        vp.write_sci_uniforms(&rs.queue, &sci_u);
                        vp.write_post_viz_uniforms(&rs.queue, &self.state.post);
                        vp.render(
                            &rs.device,
                            &rs.queue,
                            &self.camera,
                            self.state.shading,
                            self.state.show_grid,
                            self.state.show_open_edge_warnings,
                            self.state.show_flow_arrows,
                            self.state.gizmos.show_any,
                            self.state.tab == WorkspaceTab::Post,
                            self.state.selected_patch,
                            self.state.hovered_patch,
                        );
                        self.state.viewport_dirty = false;
                    }

                    let img = egui::Image::new(egui::load::SizedTexture::new(
                        vp.texture_id(),
                        avail,
                    ))
                    .sense(egui::Sense::click_and_drag());
                    let resp = ui.add(img);
                    let vp_rect = resp.rect;
                    let render_origin = vp.render_origin();
                    let vol_grid_opt = vp.volume_grid().cloned();
                    let gizmo_dragging = draw_and_handle_post_gizmos(
                        &mut self.ux, ui, vp_rect, &self.camera, render_origin,
                        vol_grid_opt.as_ref(), &mut self.state,
                    );

                    // Camera interaction (locked while dragging a 3D plane/spline handle)
                    let mut cam_dragging = false;
                    if !gizmo_dragging {
                        if resp.dragged_by(egui::PointerButton::Secondary)
                            || (resp.dragged_by(egui::PointerButton::Primary)
                                && ctx.input(|i| i.modifiers.shift))
                        {
                            let d = resp.drag_delta();
                            self.camera.pan(Vec2::new(d.x, d.y));
                            self.state.viewport_dirty = true;
                            cam_dragging = true;
                        } else if resp.dragged_by(egui::PointerButton::Primary)
                            || resp.dragged_by(egui::PointerButton::Middle)
                        {
                            let d = resp.drag_delta();
                            self.camera.orbit(Vec2::new(d.x, d.y));
                            self.state.viewport_dirty = true;
                            cam_dragging = true;
                        }
                    }
                    update_cursor_world_coords(
                        &mut self.ux, ui, vp_rect, &self.camera, render_origin,
                        cam_dragging, &mut self.state,
                    );

                    if resp.hovered() {
                        let scroll = ctx.input(|i| i.smooth_scroll_delta.y);
                        if scroll.abs() > 0.01 {
                            self.camera.dolly(scroll);
                            self.state.viewport_dirty = true;
                        }
                    }

                    // 1-Pixel GPU R32Uint Patch Picking (or CAD spline/line/BL-rake probe raycast)
                    if resp.clicked() {
                        if let Some(pos) = resp.interact_pointer_pos() {
                            if self.state.tab == WorkspaceTab::Post && self.state.post.splines.pick_mode != ProbePickMode::None {
                                let ro = vp.render_origin();
                                let grid = vp.volume_grid().cloned();
                                handle_post_viewport_pick(&mut self.state, &self.camera, vp_rect, pos, ro, grid.as_ref());
                            } else {
                                let local = pos - vp_rect.min;
                                let px = (local.x * ppp).round().max(0.0) as u32;
                                let py = (local.y * ppp).round().max(0.0) as u32;
                                let picked = vp.pick_pixel(&rs.device, &rs.queue, &self.camera, px, py);
                                self.state.select_patch(picked);
                            }
                        }
                    }
                    if resp.secondary_clicked() {
                        if let Some(pos) = resp.interact_pointer_pos() {
                            let local = pos - vp_rect.min;
                            let px = (local.x * ppp).round().max(0.0) as u32;
                            let py = (local.y * ppp).round().max(0.0) as u32;
                            let picked = vp.pick_pixel(&rs.device, &rs.queue, &self.camera, px, py);
                            self.viewport_ctx_menu.open = true;
                            self.viewport_ctx_menu.screen_pos = pos;
                            self.viewport_ctx_menu.picked_patch = picked;
                            ctx.request_repaint();
                        }
                    }

                    // Contextual 3D overlays: BC HUD (CAD/Physics), Defect Cell (Solve), Legend (Post), ViewCube + Home
                    if self.state.tab == WorkspaceTab::Physics {
                        draw_bc_hud_overlays(
                            ui,
                            vp_rect,
                            &self.camera,
                            render_origin,
                            &mut self.state,
                        );
                        draw_arrow_legend_pill(ui, vp_rect, self.state.show_flow_arrows);
                    } else if self.state.tab == WorkspaceTab::CadDomain {
                        if self.state.overlay_mode == OverlayMode::ExpandedBcs {
                            draw_bc_hud_overlays(
                                ui,
                                vp_rect,
                                &self.camera,
                                render_origin,
                                &mut self.state,
                            );
                        }
                    } else if self.state.tab == WorkspaceTab::Solve {
                        draw_defect_cell_callout(
                            ui,
                            vp_rect,
                            &self.camera,
                            render_origin,
                            &self.state,
                        );
                    } else if self.state.tab == WorkspaceTab::Post {
                        draw_post_legend_overlay(ui, vp_rect, &self.state);
                        crate::ui::post_viz_cards::draw_post_animation_bar(ui, vp_rect, &mut self.state);
                    } else if self.state.tab == WorkspaceTab::Compare {
                        draw_compare_overlays(ui, vp_rect, &mut self.state);
                    }
                    if self.state.compare.pie_menu_open {
                        draw_radial_pie_menu(ui, vp_rect, &mut self.state);
                    }

                    if let Some(action) = draw_viewcube(ui, vp_rect, &self.camera) {
                        match action {
                            ViewCubeAction::Preset(preset) => {
                                self.camera.apply_preset(preset);
                            }
                            ViewCubeAction::Home => {
                                self.camera.apply_preset(CameraPreset::Iso);
                                self.camera.fit_aabb(
                                    self.state.surface.aabb_min,
                                    self.state.surface.aabb_max,
                                );
                            }
                        }
                        self.state.viewport_dirty = true;
                    }
                    if let Some(scale_m) = draw_scale_jump_hud(ui, vp_rect, &self.camera) {
                        self.camera.jump_to_scale(scale_m);
                        self.state.viewport_dirty = true;
                    }
                    handle_post_export_actions(&mut self.state, Some(vp), Some(rs));
                }
            });

        // Draw scrim + foreground modals + toasts AFTER CentralPanel so scrim never dims modals
        let modal_open = self.state.howto_open
            || self.state.config_modal_module_id.is_some()
            || self.state.backend.material_editor_open
            || self.state.command_palette_open;
        draw_modal_scrim(ctx, modal_open);
        draw_command_palette(ctx, &mut self.state);
        draw_module_config_modal(ctx, &mut self.state);
        draw_material_editor_modal(ctx, &mut self.state);
        draw_howto_modal(ctx, &mut self.state);
        draw_toast_stack(ctx, &mut self.state.toasts);
    }
}
