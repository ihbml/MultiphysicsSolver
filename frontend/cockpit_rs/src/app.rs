//! Main `eframe::App` wiring together `CockpitState`, `IpcClient`, `ViewportRenderer`, and `src/ui/`.

use std::path::PathBuf;

use eframe::egui_wgpu;
use glam::Vec2;

use crate::app_backend::{dispatch_backend_actions, handle_ipc_event};
use crate::ipc::IpcClient;
use crate::render::{nan_linear_rgba, CameraPreset, CameraState, SciUniforms, ViewportRenderer};
use crate::state::backend_session::BackendAction;
use crate::state::{BackendStatus, CockpitState, OverlayMode, WorkspaceTab};
use crate::ui::{
    bc_hud::draw_bc_hud_overlays,
    block_stack::draw_block_stack,
    compare_hud::draw_compare_overlays,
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
    theme::apply_cockpit_theme,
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
}

pub struct CfdCockpitApp {
    state: CockpitState,
    camera: CameraState,
    viewport: Option<ViewportRenderer>,
    render_state: Option<egui_wgpu::RenderState>,
    ipc: Option<IpcClient>,
    shm_consumer: Option<crate::io::ShmConsumer>,
    pending_import_file: Option<PathBuf>,
    screenshot_path: Option<PathBuf>,
    screenshot_requested: bool,
    frame_counter: u32,
    viewport_ctx_menu: ViewportContextMenu,
}

impl CfdCockpitApp {
    pub fn new(cc: &eframe::CreationContext<'_>, cfg: LaunchConfig) -> Self {
        apply_cockpit_theme(&cc.egui_ctx);

        let mut state = CockpitState::default();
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
        if cfg.initial_tab == Some(WorkspaceTab::Post) {
            let hy = state.surface.aabb_max[1] - state.surface.aabb_min[1];
            camera.target.y -= hy * 0.18;
            camera.distance *= 0.92;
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
            vp.upload_sci_lut(&rs.queue, state.post.colormap, state.post.discrete_bands);
            vp.upload_sci_scalars(
                &rs.device,
                &state.post.vertex_scalars,
                &state.post.cell_scalars,
            );
            state.surface_dirty = false;
            state.face_style_dirty = false;
            state.previz_dirty = false;
            state.sci_lut_dirty = false;
            state.sci_field_dirty = false;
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

        Self {
            state,
            camera,
            viewport,
            render_state,
            ipc,
            shm_consumer: None,
            pending_import_file: None,
            screenshot_path: cfg.screenshot_path,
            screenshot_requested: false,
            frame_counter: 0,
            viewport_ctx_menu: ViewportContextMenu::default(),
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
            schema_version: 2,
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

    fn trigger_import_dialog(&mut self) {
        let picked = rfd::FileDialog::new()
            .add_filter("CAD Geometry", &["step", "stp", "stl", "obj", "prt"])
            .pick_file();
        let Some(path) = picked else { return };
        self.pending_import_file = Some(path.clone());
        if let Some(ipc) = &self.ipc {
            let tmp = std::env::temp_dir().join("cfdsolver_import_latest.cfdgeo01");
            match ipc.request_geometry_import(&path, &self.state.import_unit, &tmp) {
                Ok(_) => {
                    self.state.last_status_msg =
                        format!("Importing {} via backend...", path.display());
                }
                Err(e) => {
                    self.state.last_status_msg = format!("Import RPC failed: {e}");
                }
            }
        } else {
            self.state.last_status_msg = "Backend IPC not connected — cannot import CAD".into();
        }
    }

    fn handle_shortcuts(&mut self, ctx: &egui::Context) {
        ctx.input(|i| {
            if i.modifiers.ctrl && i.key_pressed(egui::Key::K) {
                self.state.command_palette_open = !self.state.command_palette_open;
                self.state.command_palette_query.clear();
            }
            if i.modifiers.shift && i.key_pressed(egui::Key::Space) {
                self.state.zen_mode = !self.state.zen_mode;
                self.state.viewport_dirty = true;
            }
            if i.modifiers.ctrl && i.key_pressed(egui::Key::Z) {
                if i.modifiers.shift {
                    self.state.redo();
                } else {
                    self.state.undo();
                }
            }
            if i.modifiers.ctrl && i.key_pressed(egui::Key::Y) {
                self.state.redo();
            }
            if !i.modifiers.any() && i.key_pressed(egui::Key::F) && !ctx.wants_keyboard_input() {
                self.camera
                    .fit_aabb(self.state.surface.aabb_min, self.state.surface.aabb_max);
                self.state.viewport_dirty = true;
            }
            if i.key_pressed(egui::Key::F1) {
                self.state.howto_open = !self.state.howto_open;
            }
            if !i.modifiers.any() && i.key_pressed(egui::Key::Tab) && !ctx.wants_keyboard_input() {
                self.state.compare.pie_menu_open = !self.state.compare.pie_menu_open;
            }
        });
    }
}

impl eframe::App for CfdCockpitApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.frame_counter = self.frame_counter.saturating_add(1);
        self.poll_ipc();
        self.poll_shm();
        self.handle_shortcuts(ctx);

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
            if !self.screenshot_requested && self.frame_counter >= 6 {
                self.screenshot_requested = true;
                self.state.viewport_dirty = true;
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
        if top_actions.open_case_clicked { self.trigger_open_case_dialog(); }
        if top_actions.open_project_clicked { self.trigger_open_project(); }
        if top_actions.save_project_clicked { self.trigger_save_project(); }
        if top_actions.validate_case_clicked { self.state.backend.push_action(BackendAction::ValidateCase); }
        if top_actions.generate_case_clicked { self.state.backend.push_action(BackendAction::GenerateCase); }
        if top_actions.sync_patches_clicked { self.state.backend.push_action(BackendAction::SyncPatchesToBackend); }
        if top_actions.material_editor_clicked { self.state.backend.material_editor_open = true; }
        if top_actions.reset_all_clicked { self.state.backend.push_action(BackendAction::ResetAllDefaults); }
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
        draw_command_palette(ctx, &mut self.state);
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
        draw_module_config_modal(ctx, &mut self.state);
        draw_material_editor_modal(ctx, &mut self.state);
        draw_howto_modal(ctx, &mut self.state);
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
                        vp.upload_surface(&rs.device, &self.state.surface);
                        self.state.surface_dirty = false;
                        self.state.face_style_dirty = true;
                        self.state.previz_dirty = true;
                        self.state.viewport_dirty = true;
                    }
                    if self.state.face_style_dirty {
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
                        self.state.sci_field_dirty = false;
                        self.state.viewport_dirty = true;
                    }
                    if self.state.viewport_dirty {
                        let sci_u = build_sci_uniforms(&self.state, vp.size().0);
                        vp.write_sci_uniforms(&rs.queue, &sci_u);
                        vp.render(
                            &rs.device,
                            &rs.queue,
                            &self.camera,
                            self.state.shading,
                            self.state.show_grid,
                            self.state.show_open_edge_warnings,
                            self.state.show_flow_arrows,
                            self.state.gizmos.show_any,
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

                    // Camera interaction (Orbit = Left/Middle drag, Pan = Right or Shift+drag, Dolly = Wheel)
                    if resp.dragged_by(egui::PointerButton::Secondary)
                        || (resp.dragged_by(egui::PointerButton::Primary)
                            && ctx.input(|i| i.modifiers.shift))
                    {
                        let d = resp.drag_delta();
                        self.camera.pan(Vec2::new(d.x, d.y));
                        self.state.viewport_dirty = true;
                    } else if resp.dragged_by(egui::PointerButton::Primary)
                        || resp.dragged_by(egui::PointerButton::Middle)
                    {
                        let d = resp.drag_delta();
                        self.camera.orbit(Vec2::new(d.x, d.y));
                        self.state.viewport_dirty = true;
                    }

                    if resp.hovered() {
                        let scroll = ctx.input(|i| i.smooth_scroll_delta.y);
                        if scroll.abs() > 0.01 {
                            self.camera.dolly(scroll);
                            self.state.viewport_dirty = true;
                        }
                    }

                    // 1-Pixel GPU R32Uint Patch Picking on click
                    if resp.clicked() {
                        if let Some(pos) = resp.interact_pointer_pos() {
                            let local = pos - vp_rect.min;
                            let px = (local.x * ppp).round().max(0.0) as u32;
                            let py = (local.y * ppp).round().max(0.0) as u32;
                            let picked = vp.pick_pixel(&rs.device, &rs.queue, &self.camera, px, py);
                            self.state.select_patch(picked);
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
                    let render_origin = vp.render_origin();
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
                    } else if self.state.tab == WorkspaceTab::Compare {
                        draw_compare_overlays(ui, vp_rect, &mut self.state);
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
                }
            });
    }
}

fn build_sci_uniforms(state: &CockpitState, vp_width_px: u32) -> SciUniforms {
    let p = &state.post;
    let mut flags = 0u32;
    if p.flat_per_cell {
        flags |= 1;
    }
    if p.show_iso_lines {
        flags |= 2;
    }
    if p.oor_hatching {
        flags |= 4;
    }
    if p.section_plane.enabled {
        flags |= 8;
    }
    if p.section_plane.cap_hatched {
        flags |= 16;
    }
    let wipe_on = state.tab == WorkspaceTab::Compare
        && state.compare.mode == crate::state::compare_state::CompareMode::Wipe;
    if wipe_on {
        flags |= 32;
    }
    if state.compare.show_surface_lic {
        flags |= 64;
    }
    if matches!(state.tab, WorkspaceTab::Solve | WorkspaceTab::Meshing) {
        flags |= 128;
    }
    let wipe_x_px = (state.compare.wipe_pos * (vp_width_px as f32)).round().max(1.0) as u32;
    let ext = (state.surface.aabb_max[1] - state.surface.aabb_min[1]).max(0.01) as f32;
    let rim_w = if p.section_plane.amber_rim {
        ext * 0.012_f32
    } else {
        0.0_f32
    };
    let n = glam::Vec3::from(p.section_plane.normal).normalize_or(glam::Vec3::Y);
    SciUniforms {
        range: [p.min_val, p.max_val, p.discrete_bands as f32, rim_w],
        flags: [flags, wipe_x_px, 0, 0],
        plane_origin: [
            p.section_plane.origin[0],
            p.section_plane.origin[1],
            p.section_plane.origin[2],
            0.0,
        ],
        plane_normal: [n.x, n.y, n.z, 0.0],
        nan_color: nan_linear_rgba(p.colormap),
    }
}

fn save_color_image_png(path: &std::path::Path, image: &egui::ColorImage) -> Result<(), String> {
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
