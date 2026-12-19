//! Offscreen Reverse-Z + Vertex-Pulling `wgpu` CAD viewport registered into `egui_wgpu::Renderer`.
//! Dirty-flag gated for true 0% idle GPU usage, with on-demand 1x1 `R32Uint` GPU patch picking.

use bytemuck::{Pod, Zeroable};
use eframe::egui_wgpu;
use eframe::wgpu;
use eframe::wgpu::util::DeviceExt;
use glam::DVec3;

use crate::io::{EdgeKind, SurfaceRenderData};
use crate::render::camera::{camera_relative_f32, CameraState};
use crate::render::previz::PrevizPass;
use crate::render::scientific::{SciUniforms, ScientificPass};
use crate::render::targets::{Targets, COLOR_FORMAT, DEPTH_FORMAT, MSAA_SAMPLES, PICK_FORMAT};
use crate::state::gizmos::ActorGizmoState;
use crate::state::post_state::PostState;
use crate::state::spatial_rules::SpatialRuleStore;
use crate::state::ShadingMode;

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
struct FrameUniforms {
    view_proj: [[f32; 4]; 4],
    inv_view_proj: [[f32; 4]; 4],
    view: [[f32; 4]; 4],
    camera_eye_rel: [f32; 4],
    params: [f32; 4],
    selection: [u32; 4],
}

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
struct EdgeVertexGpu {
    pos: [f32; 3],
    kind: u32,
}

struct GpuSurfaceBuffers {
    bind_group: wgpu::BindGroup,
    face_style_buf: wgpu::Buffer,
    tri_count: usize,
    vertex_draw_count: u32,
    edge_vb: Option<wgpu::Buffer>,
    edge_vertex_count: u32,
    render_origin: DVec3,
    floor_y_rel: f32,
}

pub struct ViewportRenderer {
    frame_buf: wgpu::Buffer,
    frame_bg: wgpu::BindGroup,
    surf_bgl: wgpu::BindGroupLayout,
    bg_pipeline: wgpu::RenderPipeline,
    grid_pipeline: wgpu::RenderPipeline,
    surface_pipeline: wgpu::RenderPipeline,
    xray_pipeline: wgpu::RenderPipeline,
    edges_pipeline: wgpu::RenderPipeline,
    pick_pipeline: wgpu::RenderPipeline,
    previz: PrevizPass,
    scientific: ScientificPass,
    pick_staging: wgpu::Buffer,
    targets: Targets,
    egui_tex_id: egui::TextureId,
    gpu_surface: Option<GpuSurfaceBuffers>,
}

impl ViewportRenderer {
    pub fn new(render_state: &egui_wgpu::RenderState, init_w: u32, init_h: u32) -> Self {
        let device = &render_state.device;
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("cfd_cockpit_shaders"),
            source: wgpu::ShaderSource::Wgsl(include_str!("shaders.wgsl").into()),
        });

        let frame_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("cfd_frame_bgl"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX_FRAGMENT,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Uniform,
                    has_dynamic_offset: false,
                    min_binding_size: None,
                },
                count: None,
            }],
        });

        let ro_storage = |binding: u32| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::VERTEX,
            ty: wgpu::BindingType::Buffer {
                ty: wgpu::BufferBindingType::Storage { read_only: true },
                has_dynamic_offset: false,
                min_binding_size: None,
            },
            count: None,
        };
        let surf_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("cfd_surf_bgl"),
            entries: &[
                ro_storage(0),
                ro_storage(1),
                ro_storage(2),
                ro_storage(3),
                ro_storage(4),
            ],
        });

        let frame_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_frame_uniforms"),
            contents: bytemuck::bytes_of(&FrameUniforms::zeroed()),
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        });
        let frame_bg = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("cfd_frame_bg"),
            layout: &frame_bgl,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: frame_buf.as_entire_binding(),
            }],
        });

        let frame_only_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("cfd_frame_only_layout"),
            bind_group_layouts: &[&frame_bgl],
            push_constant_ranges: &[],
        });
        let surf_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("cfd_surf_layout"),
            bind_group_layouts: &[&frame_bgl, &surf_bgl],
            push_constant_ranges: &[],
        });

        let msaa_state = wgpu::MultisampleState {
            count: MSAA_SAMPLES,
            mask: !0,
            alpha_to_coverage_enabled: false,
        };

        let bg_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_bg_pipe"),
            layout: Some(&frame_only_layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_bg"),
                compilation_options: Default::default(),
                buffers: &[],
            },
            primitive: wgpu::PrimitiveState::default(),
            depth_stencil: None,
            multisample: msaa_state,
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs_bg"),
                compilation_options: Default::default(),
                targets: &[Some(COLOR_FORMAT.into())],
            }),
            multiview: None,
            cache: None,
        });

        let revz_depth = |write: bool| wgpu::DepthStencilState {
            format: DEPTH_FORMAT,
            depth_write_enabled: write,
            depth_compare: wgpu::CompareFunction::GreaterEqual,
            stencil: wgpu::StencilState::default(),
            bias: wgpu::DepthBiasState::default(),
        };

        let alpha_target = wgpu::ColorTargetState {
            format: COLOR_FORMAT,
            blend: Some(wgpu::BlendState::ALPHA_BLENDING),
            write_mask: wgpu::ColorWrites::ALL,
        };

        let grid_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_grid_pipe"),
            layout: Some(&frame_only_layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_grid"),
                compilation_options: Default::default(),
                buffers: &[],
            },
            primitive: wgpu::PrimitiveState::default(),
            depth_stencil: Some(revz_depth(false)),
            multisample: msaa_state,
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs_grid"),
                compilation_options: Default::default(),
                targets: &[Some(alpha_target.clone())],
            }),
            multiview: None,
            cache: None,
        });

        let surface_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_surface_pipe"),
            layout: Some(&surf_layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_surface"),
                compilation_options: Default::default(),
                buffers: &[],
            },
            primitive: wgpu::PrimitiveState {
                topology: wgpu::PrimitiveTopology::TriangleList,
                cull_mode: None,
                ..Default::default()
            },
            depth_stencil: Some(revz_depth(true)),
            multisample: msaa_state,
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs_surface"),
                compilation_options: Default::default(),
                targets: &[Some(COLOR_FORMAT.into())],
            }),
            multiview: None,
            cache: None,
        });

        let xray_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_xray_pipe"),
            layout: Some(&surf_layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_surface"),
                compilation_options: Default::default(),
                buffers: &[],
            },
            primitive: wgpu::PrimitiveState {
                topology: wgpu::PrimitiveTopology::TriangleList,
                cull_mode: None,
                ..Default::default()
            },
            depth_stencil: Some(revz_depth(false)),
            multisample: msaa_state,
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs_surface"),
                compilation_options: Default::default(),
                targets: &[Some(alpha_target.clone())],
            }),
            multiview: None,
            cache: None,
        });

        let edge_attrs = wgpu::vertex_attr_array![0 => Float32x3, 1 => Uint32];
        let edges_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_edges_pipe"),
            layout: Some(&frame_only_layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_edges"),
                compilation_options: Default::default(),
                buffers: &[wgpu::VertexBufferLayout {
                    array_stride: std::mem::size_of::<EdgeVertexGpu>() as wgpu::BufferAddress,
                    step_mode: wgpu::VertexStepMode::Vertex,
                    attributes: &edge_attrs,
                }],
            },
            primitive: wgpu::PrimitiveState {
                topology: wgpu::PrimitiveTopology::LineList,
                ..Default::default()
            },
            depth_stencil: Some(revz_depth(false)),
            multisample: msaa_state,
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs_edges"),
                compilation_options: Default::default(),
                targets: &[Some(alpha_target)],
            }),
            multiview: None,
            cache: None,
        });

        let pick_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_pick_pipe"),
            layout: Some(&surf_layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_surface"),
                compilation_options: Default::default(),
                buffers: &[],
            },
            primitive: wgpu::PrimitiveState {
                topology: wgpu::PrimitiveTopology::TriangleList,
                cull_mode: None,
                ..Default::default()
            },
            depth_stencil: Some(revz_depth(true)),
            multisample: wgpu::MultisampleState::default(),
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs_pick"),
                compilation_options: Default::default(),
                targets: &[Some(wgpu::ColorTargetState {
                    format: PICK_FORMAT,
                    blend: None,
                    write_mask: wgpu::ColorWrites::ALL,
                })],
            }),
            multiview: None,
            cache: None,
        });

        let pick_staging = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("cfd_pick_staging"),
            size: 256,
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });

        let previz = PrevizPass::new(device, &frame_bgl, COLOR_FORMAT, DEPTH_FORMAT, MSAA_SAMPLES);
        let scientific = ScientificPass::new(
            device,
            &frame_bgl,
            &surf_bgl,
            COLOR_FORMAT,
            DEPTH_FORMAT,
            MSAA_SAMPLES,
        );

        let targets = Targets::new(device, init_w, init_h);
        let egui_tex_id = render_state.renderer.write().register_native_texture(
            device,
            &targets.color_view,
            wgpu::FilterMode::Linear,
        );

        Self {
            frame_buf,
            frame_bg,
            surf_bgl,
            bg_pipeline,
            grid_pipeline,
            surface_pipeline,
            xray_pipeline,
            edges_pipeline,
            pick_pipeline,
            previz,
            scientific,
            pick_staging,
            targets,
            egui_tex_id,
            gpu_surface: None,
        }
    }

    pub fn texture_id(&self) -> egui::TextureId {
        self.egui_tex_id
    }

    pub fn size(&self) -> (u32, u32) {
        (self.targets.width, self.targets.height)
    }

    pub fn resize_if_needed(&mut self, render_state: &egui_wgpu::RenderState, w: u32, h: u32) -> bool {
        let w = w.max(1);
        let h = h.max(1);
        if self.targets.width == w && self.targets.height == h {
            return false;
        }
        self.targets = Targets::new(&render_state.device, w, h);
        render_state
            .renderer
            .write()
            .update_egui_texture_from_wgpu_texture(
                &render_state.device,
                &self.targets.color_view,
                wgpu::FilterMode::Linear,
                self.egui_tex_id,
            );
        true
    }

    pub fn render_origin(&self) -> DVec3 {
        self.gpu_surface
            .as_ref()
            .map(|s| s.render_origin)
            .unwrap_or(DVec3::ZERO)
    }

    pub fn update_face_styles(&self, queue: &wgpu::Queue, styles: &[u32]) {
        let Some(surf) = &self.gpu_surface else { return };
        if styles.len() == surf.tri_count {
            queue.write_buffer(&surf.face_style_buf, 0, bytemuck::cast_slice(styles));
        }
    }

    pub fn update_previz(
        &mut self,
        device: &wgpu::Device,
        surf: &SurfaceRenderData,
        rules: &SpatialRuleStore,
        gizmos: &ActorGizmoState,
        post: &PostState,
    ) {
        let origin = self.render_origin();
        self.previz.update_scene(device, surf, rules, gizmos, origin);
        self.previz.update_post_overlays(device, surf, post, origin);
        self.scientific.update_slice(device, surf, post, origin);
    }

    pub fn upload_sci_lut(&self, queue: &wgpu::Queue, cmap: crate::render::colormaps::ColormapId, bands: u32) {
        self.scientific.upload_lut(queue, cmap, bands);
    }

    pub fn upload_sci_scalars(&mut self, device: &wgpu::Device, vert: &[f32], cell: &[f32]) {
        self.scientific.upload_scalars(device, vert, cell);
    }

    pub fn write_sci_uniforms(&self, queue: &wgpu::Queue, u: &SciUniforms) {
        self.scientific.write_uniforms(queue, u);
    }

    pub fn upload_surface(&mut self, device: &wgpu::Device, surf: &SurfaceRenderData) {
        if surf.positions_f64.is_empty() || surf.indices.is_empty() {
            self.gpu_surface = None;
            return;
        }
        // Anchor render origin at the geometry AABB center in f64 so all GPU coordinates stay small.
        let origin = (DVec3::from(surf.aabb_min) + DVec3::from(surf.aabb_max)) * 0.5;

        let pos_vec4: Vec<[f32; 4]> = surf
            .positions_f64
            .iter()
            .map(|&p| {
                let r = camera_relative_f32(DVec3::from(p), origin);
                [r[0], r[1], r[2], 1.0]
            })
            .collect();
        let nrm_vec4: Vec<[f32; 4]> = surf
            .normals_f32
            .iter()
            .map(|&n| [n[0], n[1], n[2], 0.0])
            .collect();

        let pos_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_pos_ssbo"),
            contents: bytemuck::cast_slice(&pos_vec4),
            usage: wgpu::BufferUsages::STORAGE,
        });
        let nrm_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_nrm_ssbo"),
            contents: bytemuck::cast_slice(&nrm_vec4),
            usage: wgpu::BufferUsages::STORAGE,
        });
        let idx_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_idx_ssbo"),
            contents: bytemuck::cast_slice(&surf.indices),
            usage: wgpu::BufferUsages::STORAGE,
        });
        let grp_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_grp_ssbo"),
            contents: bytemuck::cast_slice(&surf.tri_group_id),
            usage: wgpu::BufferUsages::STORAGE,
        });
        let init_styles = vec![0u32; surf.tri_group_id.len().max(1)];
        let face_style_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_face_style_ssbo"),
            contents: bytemuck::cast_slice(&init_styles),
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
        });

        let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("cfd_surf_bg"),
            layout: &self.surf_bgl,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: pos_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: nrm_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: idx_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 3, resource: grp_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 4, resource: face_style_buf.as_entire_binding() },
            ],
        });

        let (edge_vb, edge_vertex_count) = if !surf.edges.is_empty() {
            let mut ev = Vec::with_capacity(surf.edges.len() * 2);
            for e in &surf.edges {
                let kind = match e.kind {
                    EdgeKind::Crease => 0u32,
                    EdgeKind::Boundary => 1u32,
                };
                ev.push(EdgeVertexGpu {
                    pos: camera_relative_f32(DVec3::from(e.p0), origin),
                    kind,
                });
                ev.push(EdgeVertexGpu {
                    pos: camera_relative_f32(DVec3::from(e.p1), origin),
                    kind,
                });
            }
            let buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("cfd_edges_vb"),
                contents: bytemuck::cast_slice(&ev),
                usage: wgpu::BufferUsages::VERTEX,
            });
            (Some(buf), ev.len() as u32)
        } else {
            (None, 0)
        };

        self.gpu_surface = Some(GpuSurfaceBuffers {
            bind_group,
            face_style_buf,
            tri_count: surf.tri_group_id.len(),
            vertex_draw_count: surf.indices.len() as u32,
            edge_vb,
            edge_vertex_count,
            render_origin: origin,
            floor_y_rel: (surf.aabb_min[1] - origin.y - (surf.aabb_max[1] - surf.aabb_min[1]).max(0.01) * 0.015) as f32,
        });
    }

    fn write_frame_uniforms(
        &self,
        queue: &wgpu::Queue,
        camera: &CameraState,
        shading: ShadingMode,
        show_open_warn: bool,
        selected_patch: Option<u32>,
        hovered_patch: Option<u32>,
    ) {
        let origin = self
            .gpu_surface
            .as_ref()
            .map(|s| s.render_origin)
            .unwrap_or(DVec3::ZERO);
        let aspect = self.targets.width as f32 / self.targets.height.max(1) as f32;
        let (view, vp, inv_vp) = camera.view_proj_relative(aspect, origin);
        let eye_rel = camera.eye_relative(origin);
        let pitch = 10.0_f64.powf((camera.distance * 0.15).log10().floor()) as f32;

        let mode_f = match shading {
            ShadingMode::MatCap | ShadingMode::MatCapEdges => 0.0,
            ShadingMode::XRay => 1.0,
            ShadingMode::Wireframe => 2.0,
            ShadingMode::UnlitScientific => 0.0,
        };

        let floor_y = self
            .gpu_surface
            .as_ref()
            .map(|s| s.floor_y_rel)
            .unwrap_or(0.0);
        let u = FrameUniforms {
            view_proj: vp.to_cols_array_2d(),
            inv_view_proj: inv_vp.to_cols_array_2d(),
            view: view.to_cols_array_2d(),
            camera_eye_rel: [eye_rel.x, eye_rel.y, eye_rel.z, pitch.max(1e-5)],
            params: [
                mode_f,
                0.00032,
                if show_open_warn { 1.0 } else { 0.0 },
                floor_y,
            ],
            selection: [
                selected_patch.map(|p| p + 1).unwrap_or(0),
                hovered_patch.map(|p| p + 1).unwrap_or(0),
                0,
                0,
            ],
        };
        queue.write_buffer(&self.frame_buf, 0, bytemuck::bytes_of(&u));
    }

    #[allow(clippy::too_many_arguments)]
    pub fn render(
        &self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        camera: &CameraState,
        shading: ShadingMode,
        show_grid: bool,
        show_open_warn: bool,
        show_flow_arrows: bool,
        show_gizmos: bool,
        selected_patch: Option<u32>,
        hovered_patch: Option<u32>,
    ) {
        self.write_frame_uniforms(
            queue,
            camera,
            shading,
            show_open_warn,
            selected_patch,
            hovered_patch,
        );

        let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
            label: Some("cfd_vp_encoder"),
        });

        // Pass 1: Background studio vignette (into MSAA target)
        {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("cfd_bg_pass"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &self.targets.msaa_color_view,
                    resolve_target: None,
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(wgpu::Color::BLACK),
                        store: wgpu::StoreOp::Store,
                    },
                })],
                depth_stencil_attachment: None,
                timestamp_writes: None,
                occlusion_query_set: None,
            });
            pass.set_pipeline(&self.bg_pipeline);
            pass.set_bind_group(0, &self.frame_bg, &[]);
            pass.draw(0..3, 0..1);
        }

        // Pass 2 + 3 + 4: Reverse-Z 3D Scene (4x MSAA resolving into color_view!)
        {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("cfd_scene_pass"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &self.targets.msaa_color_view,
                    resolve_target: Some(&self.targets.color_view),
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Load,
                        store: wgpu::StoreOp::Discard,
                    },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &self.targets.depth_view,
                    depth_ops: Some(wgpu::Operations {
                        load: wgpu::LoadOp::Clear(0.0),
                        store: wgpu::StoreOp::Store,
                    }),
                    stencil_ops: None,
                }),
                timestamp_writes: None,
                occlusion_query_set: None,
            });

            // Draw floor grid before translucent X-Ray volumes/shells so grid never punches through glass
            if show_grid && shading == ShadingMode::XRay {
                pass.set_pipeline(&self.grid_pipeline);
                pass.set_bind_group(0, &self.frame_bg, &[]);
                pass.draw(0..3, 0..1);
            }
            if let Some(surf) = &self.gpu_surface {
                if shading == ShadingMode::UnlitScientific {
                    self.scientific.render(&mut pass, &self.frame_bg, &surf.bind_group, surf.vertex_draw_count);
                    self.scientific.render_slice(&mut pass, &self.frame_bg, &surf.bind_group);
                    self.previz.render_post_overlays(&mut pass, &self.frame_bg);
                } else {
                    if shading == ShadingMode::XRay {
                        self.previz.render_volumes(&mut pass, &self.frame_bg);
                    }
                    let pipe = if shading == ShadingMode::XRay { &self.xray_pipeline } else { &self.surface_pipeline };
                    pass.set_pipeline(pipe);
                    pass.set_bind_group(0, &self.frame_bg, &[]);
                    pass.set_bind_group(1, &surf.bind_group, &[]);
                    pass.draw(0..surf.vertex_draw_count, 0..1);

                    let draw_edges = matches!(shading, ShadingMode::MatCapEdges | ShadingMode::Wireframe | ShadingMode::XRay) || show_open_warn;
                    if draw_edges {
                        if let Some(evb) = &surf.edge_vb {
                            pass.set_pipeline(&self.edges_pipeline);
                            pass.set_bind_group(0, &self.frame_bg, &[]);
                            pass.set_vertex_buffer(0, evb.slice(..));
                            pass.draw(0..surf.edge_vertex_count, 0..1);
                        }
                    }
                }
            }
            // Draw floor grid after opaque surface/scientific/slice passes (before arrows/gizmos)
            if show_grid && shading != ShadingMode::XRay {
                pass.set_pipeline(&self.grid_pipeline);
                pass.set_bind_group(0, &self.frame_bg, &[]);
                pass.draw(0..3, 0..1);
            }
            self.previz.render_arrows_and_gizmos(&mut pass, &self.frame_bg, show_flow_arrows, show_gizmos);
        }

        queue.submit(std::iter::once(enc.finish()));
    }

    /// Runs the `R32Uint` GPU picking pass and reads back the clicked pixel's `face_group_id`.
    pub fn pick_pixel(
        &self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        camera: &CameraState,
        px: u32,
        py: u32,
    ) -> Option<u32> {
        let surf = self.gpu_surface.as_ref()?;
        if px >= self.targets.width || py >= self.targets.height {
            return None;
        }
        self.write_frame_uniforms(queue, camera, ShadingMode::MatCap, false, None, None);

        let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
            label: Some("cfd_pick_encoder"),
        });
        {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("cfd_pick_pass"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &self.targets.pick_view,
                    resolve_target: None,
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(wgpu::Color::TRANSPARENT),
                        store: wgpu::StoreOp::Store,
                    },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &self.targets.pick_depth_view,
                    depth_ops: Some(wgpu::Operations {
                        load: wgpu::LoadOp::Clear(0.0),
                        store: wgpu::StoreOp::Store,
                    }),
                    stencil_ops: None,
                }),
                timestamp_writes: None,
                occlusion_query_set: None,
            });
            pass.set_pipeline(&self.pick_pipeline);
            pass.set_bind_group(0, &self.frame_bg, &[]);
            pass.set_bind_group(1, &surf.bind_group, &[]);
            pass.draw(0..surf.vertex_draw_count, 0..1);
        }

        enc.copy_texture_to_buffer(
            wgpu::TexelCopyTextureInfo {
                texture: &self.targets.pick_tex,
                mip_level: 0,
                origin: wgpu::Origin3d { x: px, y: py, z: 0 },
                aspect: wgpu::TextureAspect::All,
            },
            wgpu::TexelCopyBufferInfo {
                buffer: &self.pick_staging,
                layout: wgpu::TexelCopyBufferLayout {
                    offset: 0,
                    bytes_per_row: Some(256),
                    rows_per_image: Some(1),
                },
            },
            wgpu::Extent3d {
                width: 1,
                height: 1,
                depth_or_array_layers: 1,
            },
        );
        queue.submit(std::iter::once(enc.finish()));

        let slice = self.pick_staging.slice(0..4);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |res| {
            let _ = tx.send(res);
        });
        device.poll(wgpu::Maintain::Wait);
        let mapped_ok = rx.recv().ok().and_then(Result::ok).is_some();
        let picked = if mapped_ok {
            let data = slice.get_mapped_range();
            let raw = u32::from_le_bytes(data[0..4].try_into().unwrap());
            drop(data);
            self.pick_staging.unmap();
            if raw == 0 { None } else { Some(raw - 1) }
        } else {
            None
        };
        picked
    }
}
