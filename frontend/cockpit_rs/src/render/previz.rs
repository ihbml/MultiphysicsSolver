//! Milestone M2 GPU Previz Passes:
//! - Pass A: Internal semantic X-Ray volumes (Fluid cooling serpentine #004AFD, CHT core #FEC40B)
//! - Pass B: GPU-instanced 3D flow & heat-flux arrows on BC patches and MRF rotor zones
//! - Pass C: Colored 3D domain & physics actor gizmo wireframes

use std::f32::consts::TAU;

use bytemuck::{Pod, Zeroable};
use eframe::wgpu;
use eframe::wgpu::util::DeviceExt;
use glam::{DVec3, Vec3};

use crate::io::SurfaceRenderData;
use crate::render::camera::camera_relative_f32;
use crate::render::previz_gizmos::{build_gizmo_lines, push_line, GizmoLineVertexGpu};
use crate::render::previz_vectors::{append_insitu_slice_markers, append_velocity_vector_arrows};
use crate::state::gizmos::ActorGizmoState;
use crate::state::post_state::PostState;
use crate::state::spatial_rules::{BcKind, SpatialRuleStore};

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
struct VolVertexGpu {
    pos: [f32; 3],
    normal: [f32; 3],
    color: [f32; 4],
}

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
struct ArrowVertGpu {
    pos: [f32; 3],
    normal: [f32; 3],
}

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub(super) struct ArrowInstanceGpu {
    pub(super) origin: [f32; 3],
    pub(super) scale: f32,
    pub(super) dir: [f32; 3],
    pub(super) _pad: f32,
    pub(super) color: [f32; 4],
}

pub struct PrevizPass {
    vol_pipeline: wgpu::RenderPipeline,
    arrow_pipeline: wgpu::RenderPipeline,
    gizmo_pipeline: wgpu::RenderPipeline,

    arrow_vb: wgpu::Buffer,
    arrow_ib: wgpu::Buffer,
    arrow_index_count: u32,

    vol_vb: Option<wgpu::Buffer>,
    vol_vert_count: u32,
    arrow_inst_buf: Option<wgpu::Buffer>,
    arrow_inst_count: u32,
    post_arrow_inst_buf: Option<wgpu::Buffer>,
    post_arrow_inst_count: u32,
    gizmo_vb: Option<wgpu::Buffer>,
    gizmo_vert_count: u32,
    post_ov_vb: Option<wgpu::Buffer>,
    post_ov_vert_count: u32,
}

impl PrevizPass {
    pub fn new(
        device: &wgpu::Device,
        frame_bgl: &wgpu::BindGroupLayout,
        color_format: wgpu::TextureFormat,
        depth_format: wgpu::TextureFormat,
        msaa_samples: u32,
    ) -> Self {
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("cfd_previz_shaders"),
            source: wgpu::ShaderSource::Wgsl(include_str!("previz_shaders.wgsl").into()),
        });

        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("cfd_previz_layout"),
            bind_group_layouts: &[frame_bgl],
            push_constant_ranges: &[],
        });

        let msaa_state = wgpu::MultisampleState {
            count: msaa_samples,
            mask: !0,
            alpha_to_coverage_enabled: false,
        };

        let alpha_target = wgpu::ColorTargetState {
            format: color_format,
            blend: Some(wgpu::BlendState::ALPHA_BLENDING),
            write_mask: wgpu::ColorWrites::ALL,
        };

        let revz_depth = |write: bool| wgpu::DepthStencilState {
            format: depth_format,
            depth_write_enabled: write,
            depth_compare: wgpu::CompareFunction::GreaterEqual,
            stencil: wgpu::StencilState::default(),
            bias: wgpu::DepthBiasState::default(),
        };

        let vol_attrs = wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3, 2 => Float32x4];
        let vol_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_previz_vol_pipe"),
            layout: Some(&layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_vol"),
                compilation_options: Default::default(),
                buffers: &[wgpu::VertexBufferLayout {
                    array_stride: std::mem::size_of::<VolVertexGpu>() as wgpu::BufferAddress,
                    step_mode: wgpu::VertexStepMode::Vertex,
                    attributes: &vol_attrs,
                }],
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
                entry_point: Some("fs_vol"),
                compilation_options: Default::default(),
                targets: &[Some(alpha_target.clone())],
            }),
            multiview: None,
            cache: None,
        });

        let arrow_v_attrs = wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3];
        let arrow_i_attrs = [
            wgpu::VertexAttribute {
                format: wgpu::VertexFormat::Float32x3,
                offset: 0,
                shader_location: 2,
            },
            wgpu::VertexAttribute {
                format: wgpu::VertexFormat::Float32,
                offset: 12,
                shader_location: 3,
            },
            wgpu::VertexAttribute {
                format: wgpu::VertexFormat::Float32x3,
                offset: 16,
                shader_location: 4,
            },
            // Explicit offset 32 skips `_pad: f32` at byte 28!
            wgpu::VertexAttribute {
                format: wgpu::VertexFormat::Float32x4,
                offset: 32,
                shader_location: 5,
            },
        ];
        let arrow_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_previz_arrow_pipe"),
            layout: Some(&layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_arrow"),
                compilation_options: Default::default(),
                buffers: &[
                    wgpu::VertexBufferLayout {
                        array_stride: std::mem::size_of::<ArrowVertGpu>() as wgpu::BufferAddress,
                        step_mode: wgpu::VertexStepMode::Vertex,
                        attributes: &arrow_v_attrs,
                    },
                    wgpu::VertexBufferLayout {
                        array_stride: std::mem::size_of::<ArrowInstanceGpu>()
                            as wgpu::BufferAddress,
                        step_mode: wgpu::VertexStepMode::Instance,
                        attributes: &arrow_i_attrs,
                    },
                ],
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
                entry_point: Some("fs_arrow"),
                compilation_options: Default::default(),
                targets: &[Some(wgpu::ColorTargetState {
                    format: color_format,
                    blend: None,
                    write_mask: wgpu::ColorWrites::ALL,
                })],
            }),
            multiview: None,
            cache: None,
        });

        let gizmo_attrs = [
            wgpu::VertexAttribute {
                format: wgpu::VertexFormat::Float32x3,
                offset: 0,
                shader_location: 0,
            },
            // Explicit offset 16 skips `_pad: u32` at byte 12!
            wgpu::VertexAttribute {
                format: wgpu::VertexFormat::Float32x4,
                offset: 16,
                shader_location: 1,
            },
        ];
        let gizmo_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_previz_gizmo_pipe"),
            layout: Some(&layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_gizmo"),
                compilation_options: Default::default(),
                buffers: &[wgpu::VertexBufferLayout {
                    array_stride: std::mem::size_of::<GizmoLineVertexGpu>() as wgpu::BufferAddress,
                    step_mode: wgpu::VertexStepMode::Vertex,
                    attributes: &gizmo_attrs,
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
                entry_point: Some("fs_gizmo"),
                compilation_options: Default::default(),
                targets: &[Some(alpha_target)],
            }),
            multiview: None,
            cache: None,
        });

        let (arrow_verts, arrow_indices) = build_unit_arrow_mesh(12);
        let arrow_vb = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_arrow_mesh_vb"),
            contents: bytemuck::cast_slice(&arrow_verts),
            usage: wgpu::BufferUsages::VERTEX,
        });
        let arrow_ib = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_arrow_mesh_ib"),
            contents: bytemuck::cast_slice(&arrow_indices),
            usage: wgpu::BufferUsages::INDEX,
        });

        Self {
            vol_pipeline,
            arrow_pipeline,
            gizmo_pipeline,
            arrow_vb,
            arrow_ib,
            arrow_index_count: arrow_indices.len() as u32,
            vol_vb: None,
            vol_vert_count: 0,
            arrow_inst_buf: None,
            arrow_inst_count: 0,
            post_arrow_inst_buf: None,
            post_arrow_inst_count: 0,
            gizmo_vb: None,
            gizmo_vert_count: 0,
            post_ov_vb: None,
            post_ov_vert_count: 0,
        }
    }

    pub fn update_scene(
        &mut self,
        device: &wgpu::Device,
        surf: &SurfaceRenderData,
        rules: &SpatialRuleStore,
        gizmos: &ActorGizmoState,
        origin: DVec3,
    ) {
        // 1. Internal semantic X-Ray volumes (demo blade only; real CAD never fabricates tubes)
        let vol_verts = if surf.name.contains("Demo") {
            build_demo_internal_volumes(origin)
        } else {
            Vec::new()
        };
        if vol_verts.is_empty() {
            self.vol_vb = None;
            self.vol_vert_count = 0;
        } else {
            self.vol_vb = Some(device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("cfd_previz_vol_vb"),
                contents: bytemuck::cast_slice(&vol_verts),
                usage: wgpu::BufferUsages::VERTEX,
            }));
            self.vol_vert_count = vol_verts.len() as u32;
        }

        // 2. Instanced 3D flow & heat-flux arrows from active BC rules + MRF gizmo
        let arrow_insts = build_arrow_instances(surf, rules, gizmos, origin);
        if arrow_insts.is_empty() {
            self.arrow_inst_buf = None;
            self.arrow_inst_count = 0;
        } else {
            self.arrow_inst_buf =
                Some(device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                    label: Some("cfd_previz_arrow_inst"),
                    contents: bytemuck::cast_slice(&arrow_insts),
                    usage: wgpu::BufferUsages::VERTEX,
                }));
            self.arrow_inst_count = arrow_insts.len() as u32;
        }

        // 3. Domain & Physics Actor Gizmo wireframes
        let gizmo_verts = build_gizmo_lines(surf.aabb_min, surf.aabb_max, gizmos, origin);
        if gizmo_verts.is_empty() {
            self.gizmo_vb = None;
            self.gizmo_vert_count = 0;
        } else {
            self.gizmo_vb = Some(device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("cfd_previz_gizmo_vb"),
                contents: bytemuck::cast_slice(&gizmo_verts),
                usage: wgpu::BufferUsages::VERTEX,
            }));
            self.gizmo_vert_count = gizmo_verts.len() as u32;
        }
    }

    pub fn render_volumes<'a>(
        &'a self,
        pass: &mut wgpu::RenderPass<'a>,
        frame_bg: &'a wgpu::BindGroup,
    ) {
        if let Some(vb) = &self.vol_vb {
            if self.vol_vert_count > 0 {
                pass.set_pipeline(&self.vol_pipeline);
                pass.set_bind_group(0, frame_bg, &[]);
                pass.set_vertex_buffer(0, vb.slice(..));
                pass.draw(0..self.vol_vert_count, 0..1);
            }
        }
    }

    pub fn update_post_overlays(
        &mut self,
        device: &wgpu::Device,
        surf: &SurfaceRenderData,
        post: &PostState,
        origin: DVec3,
    ) {
        let mut lines = Vec::new();
        let lo = camera_relative_f32(DVec3::from(surf.aabb_min), origin);
        let hi = camera_relative_f32(DVec3::from(surf.aabb_max), origin);
        let span_x = (hi[0] - lo[0]).max(0.01_f32) * 1.45_f32;
        let span_y = (hi[1] - lo[1]).max(0.01_f32) * 1.15_f32;
        let span_z = (hi[2] - lo[2]).max(0.01_f32) * 2.2_f32;

        if post.section_plane.enabled {
            let c = Vec3::from(post.section_plane.origin);
            let n = Vec3::from(post.section_plane.normal).normalize_or(Vec3::Y);
            let ref_u = if n.y.abs() > 0.9_f32 { Vec3::Z } else { Vec3::Y };
            let r = n.cross(ref_u).normalize_or(Vec3::X);
            let u = r.cross(n).normalize_or(Vec3::Z);
            let hw = if n.x.abs() > 0.8_f32 { span_z * 0.5 } else { span_x * 0.5 };
            let hh = if n.y.abs() > 0.8_f32 { span_z * 0.5 } else { span_y * 0.5 };
            let p0 = c - r * hw - u * hh;
            let p1 = c + r * hw - u * hh;
            let p2 = c + r * hw + u * hh;
            let p3 = c - r * hw + u * hh;
            let col = [0.99_f32, 0.55_f32, 0.01_f32, 0.95_f32]; // Amber #FEC40B
            for (a, b) in [(p0, p1), (p1, p2), (p2, p3), (p3, p0)] {
                push_line(&mut lines, a, b, col);
            }
        }
        if post.line_probe.enabled {
            let a = Vec3::from(post.line_probe.point_a);
            let b = Vec3::from(post.line_probe.point_b);
            let pink = [0.98_f32, 0.19_f32, 0.45_f32, 1.0_f32]; // #FC75B4
            push_line(&mut lines, a, b, pink);
            let m = 0.004_f32.max(span_x * 0.035_f32);
            for pt in [a, b] {
                let px = pt + Vec3::X * m;
                let nx = pt - Vec3::X * m;
                let py = pt + Vec3::Y * m;
                let ny = pt - Vec3::Y * m;
                let pz = pt + Vec3::Z * m;
                let nz = pt - Vec3::Z * m;
                for (u, v) in [
                    (px, pz), (pz, nx), (nx, nz), (nz, px),
                    (py, px), (py, pz), (py, nx), (py, nz),
                    (ny, px), (ny, pz), (ny, nx), (ny, nz),
                ] {
                    push_line(&mut lines, u, v, pink);
                }
            }
            if let Some(hi_idx) = post.line_probe.hovered_sample {
                let n = post.line_probe.n_samples.max(2);
                let t = (hi_idx as f32 / (n - 1) as f32).clamp(0.0, 1.0);
                let hp = a.lerp(b, t);
                let lime = [0.68_f32, 0.95_f32, 0.02_f32, 1.0_f32];
                push_line(&mut lines, hp - Vec3::Y * m * 1.4, hp + Vec3::Y * m * 1.4, lime);
                push_line(&mut lines, hp - Vec3::X * m * 1.4, hp + Vec3::X * m * 1.4, lime);
            }
        }
        append_insitu_slice_markers(&mut lines, surf, post, origin);
        if lines.is_empty() {
            self.post_ov_vb = None;
            self.post_ov_vert_count = 0;
        } else {
            self.post_ov_vb = Some(device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("cfd_post_ov_vb"),
                contents: bytemuck::cast_slice(&lines),
                usage: wgpu::BufferUsages::VERTEX,
            }));
            self.post_ov_vert_count = lines.len() as u32;
        }
        let mut vec_arrows = Vec::new();
        append_velocity_vector_arrows(&mut vec_arrows, surf, post, origin);
        if vec_arrows.is_empty() {
            self.post_arrow_inst_buf = None;
            self.post_arrow_inst_count = 0;
        } else {
            self.post_arrow_inst_buf = Some(device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("cfd_post_arrow_inst"),
                contents: bytemuck::cast_slice(&vec_arrows),
                usage: wgpu::BufferUsages::VERTEX,
            }));
            self.post_arrow_inst_count = vec_arrows.len() as u32;
        }
    }

    pub fn render_post_overlays<'a>(
        &'a self,
        pass: &mut wgpu::RenderPass<'a>,
        frame_bg: &'a wgpu::BindGroup,
    ) {
        if let Some(vb) = &self.post_ov_vb {
            if self.post_ov_vert_count > 0 {
                pass.set_pipeline(&self.gizmo_pipeline);
                pass.set_bind_group(0, frame_bg, &[]);
                pass.set_vertex_buffer(0, vb.slice(..));
                pass.draw(0..self.post_ov_vert_count, 0..1);
            }
        }
    }

    pub fn render_arrows_and_gizmos<'a>(
        &'a self,
        pass: &mut wgpu::RenderPass<'a>,
        frame_bg: &'a wgpu::BindGroup,
        show_arrows: bool,
        show_gizmos: bool,
    ) {
        if show_arrows {
            if let Some(inst) = &self.arrow_inst_buf {
                if self.arrow_inst_count > 0 && self.arrow_index_count > 0 {
                    pass.set_pipeline(&self.arrow_pipeline);
                    pass.set_bind_group(0, frame_bg, &[]);
                    pass.set_vertex_buffer(0, self.arrow_vb.slice(..));
                    pass.set_vertex_buffer(1, inst.slice(..));
                    pass.set_index_buffer(self.arrow_ib.slice(..), wgpu::IndexFormat::Uint32);
                    pass.draw_indexed(0..self.arrow_index_count, 0, 0..self.arrow_inst_count);
                }
            }
        }
        if let (Some(inst), true) = (&self.post_arrow_inst_buf, self.post_arrow_inst_count > 0 && self.arrow_index_count > 0) {
            pass.set_pipeline(&self.arrow_pipeline);
            pass.set_bind_group(0, frame_bg, &[]);
            pass.set_vertex_buffer(0, self.arrow_vb.slice(..));
            pass.set_vertex_buffer(1, inst.slice(..));
            pass.set_index_buffer(self.arrow_ib.slice(..), wgpu::IndexFormat::Uint32);
            pass.draw_indexed(0..self.arrow_index_count, 0, 0..self.post_arrow_inst_count);
        }
        if show_gizmos {
            if let Some(vb) = &self.gizmo_vb {
                if self.gizmo_vert_count > 0 {
                    pass.set_pipeline(&self.gizmo_pipeline);
                    pass.set_bind_group(0, frame_bg, &[]);
                    pass.set_vertex_buffer(0, vb.slice(..));
                    pass.draw(0..self.gizmo_vert_count, 0..1);
                }
            }
        }
    }
}

/// Evaluates the exact centerline & half-thickness inside `build_demo_turbine_blade()`.
fn demo_blade_center(xc: f64, s: f64) -> (DVec3, f64) {
    let span = 0.14_f64;
    let y = (s - 0.5) * span;
    let chord = 0.062 - 0.010 * s;
    let twist = (-12.0 + 26.0 * s).to_radians();
    let (ct, st) = (twist.cos(), twist.sin());

    let camber = 0.10 * (4.0 * xc * (1.0 - xc));
    let thick = (0.14
        * (0.2969 * xc.sqrt() - 0.1260 * xc - 0.3516 * xc * xc
            + 0.2843 * xc.powi(3)
            - 0.1036 * xc.powi(4)))
    .max(0.001);
    let lx = (xc - 0.38) * chord;
    let lz = camber * chord;
    let x = lx * ct - lz * st;
    let z = lx * st + lz * ct;
    (DVec3::new(x, y, z), thick * chord)
}

fn build_demo_internal_volumes(origin: DVec3) -> Vec<VolVertexGpu> {
    let mut verts = Vec::new();
    // 1. Electric-Blue / Cyan internal serpentine cooling channel (3-pass spanwise loop)
    let mut spine: Vec<(Vec3, f32)> = Vec::new();
    let add_seg = |spine: &mut Vec<(Vec3, f32)>, xc0: f64, s0: f64, xc1: f64, s1: f64, n: usize| {
        for i in 0..=n {
            let t = i as f64 / n as f64;
            let xc = xc0 + (xc1 - xc0) * t;
            let s = s0 + (s1 - s0) * t;
            let (p, half_t) = demo_blade_center(xc, s);
            let r = (half_t * 0.52).clamp(0.0008, 0.0022) as f32;
            spine.push((Vec3::from(camera_relative_f32(p, origin)), r));
        }
    };
    let add_turn = |spine: &mut Vec<(Vec3, f32)>, xc_mid: f64, s_mid: f64, rx: f64, rs: f64, a0: f64, a1: f64| {
        for i in 1..=8 {
            let t = i as f64 / 8.0;
            let a = a0 + (a1 - a0) * t;
            let xc = (xc_mid + rx * a.cos()).clamp(0.12, 0.72);
            let s = (s_mid + rs * a.sin()).clamp(0.05, 0.94);
            let (p, half_t) = demo_blade_center(xc, s);
            let r = (half_t * 0.52).clamp(0.0008, 0.0022) as f32;
            spine.push((Vec3::from(camera_relative_f32(p, origin)), r));
        }
    };
    add_seg(&mut spine, 0.58, 0.05, 0.58, 0.84, 14);
    add_turn(&mut spine, 0.48, 0.84, 0.10, 0.08, 0.0, std::f64::consts::PI);
    add_seg(&mut spine, 0.38, 0.84, 0.38, 0.15, 14);
    add_turn(&mut spine, 0.30, 0.15, 0.08, 0.07, 0.0, -std::f64::consts::PI);
    add_seg(&mut spine, 0.22, 0.15, 0.22, 0.86, 14);
    // Linear sRGB Electric Blue -> bright cooling cyan
    append_tube(&mut verts, &spine, 10, [0.05, 0.32, 0.98, 0.62]);

    // 2. Leading-edge heated CHT thermal core (Amber Gold #FEC40B linear)
    let mut core: Vec<(Vec3, f32)> = Vec::new();
    for i in 0..=18 {
        let s = 0.08 + 0.82 * (i as f64 / 18.0);
        let (p, half_t) = demo_blade_center(0.11, s);
        let r = (half_t * 0.58).clamp(0.0010, 0.0026) as f32;
        core.push((Vec3::from(camera_relative_f32(p, origin)), r));
    }
    append_tube(&mut verts, &core, 10, [0.98, 0.48, 0.03, 0.66]);
    verts
}

fn append_tube(out: &mut Vec<VolVertexGpu>, spine: &[(Vec3, f32)], sides: usize, color: [f32; 4]) {
    if spine.len() < 2 {
        return;
    }
    let mut rings: Vec<Vec<(Vec3, Vec3)>> = Vec::with_capacity(spine.len());
    for i in 0..spine.len() {
        let tangent = if i == 0 {
            (spine[1].0 - spine[0].0).normalize_or(Vec3::Y)
        } else if i + 1 == spine.len() {
            (spine[i].0 - spine[i - 1].0).normalize_or(Vec3::Y)
        } else {
            (spine[i + 1].0 - spine[i - 1].0).normalize_or(Vec3::Y)
        };
        let ref_up = if tangent.z.abs() > 0.9 {
            Vec3::X
        } else {
            Vec3::Z
        };
        let right = tangent.cross(ref_up).normalize_or(Vec3::X);
        let up = right.cross(tangent).normalize_or(Vec3::Y);
        let (center, r) = spine[i];
        let mut ring = Vec::with_capacity(sides);
        for k in 0..sides {
            let a = TAU * (k as f32 / sides as f32);
            let n = (right * a.cos() + up * a.sin()).normalize_or(right);
            ring.push((center + n * r, n));
        }
        rings.push(ring);
    }

    for i in 0..(rings.len() - 1) {
        let r0 = &rings[i];
        let r1 = &rings[i + 1];
        for k in 0..sides {
            let kn = (k + 1) % sides;
            let (p00, n00) = r0[k];
            let (p01, n01) = r0[kn];
            let (p11, n11) = r1[kn];
            let (p10, n10) = r1[k];
            for (p, n) in [(p00, n00), (p01, n01), (p11, n11), (p00, n00), (p11, n11), (p10, n10)] {
                out.push(VolVertexGpu {
                    pos: p.to_array(),
                    normal: n.to_array(),
                    color,
                });
            }
        }
    }
}

fn build_unit_arrow_mesh(sides: usize) -> (Vec<ArrowVertGpu>, Vec<u32>) {
    let mut verts = Vec::new();
    let mut indices = Vec::new();
    let r_shaft = 0.055_f32;
    let r_head = 0.145_f32;
    let z_head = 0.66_f32;

    let push_ring = |verts: &mut Vec<ArrowVertGpu>, z: f32, r: f32, nz: f32| {
        let base = verts.len() as u32;
        for k in 0..sides {
            let a = TAU * (k as f32 / sides as f32);
            let n = Vec3::new(a.cos(), a.sin(), nz).normalize();
            verts.push(ArrowVertGpu {
                pos: [r * a.cos(), r * a.sin(), z],
                normal: n.to_array(),
            });
        }
        base
    };

    let b0 = push_ring(&mut verts, 0.0, r_shaft, 0.0);
    let b1 = push_ring(&mut verts, z_head, r_shaft, 0.0);
    let c0 = push_ring(&mut verts, z_head, r_head, 0.35);
    let tip = verts.len() as u32;
    verts.push(ArrowVertGpu {
        pos: [0.0, 0.0, 1.0],
        normal: [0.0, 0.0, 1.0],
    });
    let base_cap = verts.len() as u32;
    verts.push(ArrowVertGpu {
        pos: [0.0, 0.0, 0.0],
        normal: [0.0, 0.0, -1.0],
    });

    for k in 0..sides {
        let kn = (k + 1) % sides;
        let k_u = k as u32;
        let kn_u = kn as u32;
        indices.extend_from_slice(&[b0 + k_u, b0 + kn_u, b1 + kn_u, b0 + k_u, b1 + kn_u, b1 + k_u]);
        indices.extend_from_slice(&[c0 + k_u, c0 + kn_u, tip]);
        indices.extend_from_slice(&[base_cap, b0 + kn_u, b0 + k_u]);
    }
    (verts, indices)
}

fn build_arrow_instances(
    surf: &SurfaceRenderData,
    rules: &SpatialRuleStore,
    gizmos: &ActorGizmoState,
    origin: DVec3,
) -> Vec<ArrowInstanceGpu> {
    let min = DVec3::from(surf.aabb_min);
    let max = DVec3::from(surf.aabb_max);
    let ext_v = max - min;
    let ext = ext_v.max_element();
    let arrow_scale = (ext * 0.13).clamp(1e-4, 2.0) as f32;
    let mut insts = Vec::new();

    // Clean, unambiguous spanwise-uniform arrow columns (fixes diagonal/skewed triangle sampling!)
    let mut has_inlet = false;
    let mut has_outlet = false;
    let mut has_cht = false;
    for r in &rules.rules {
        if !r.enabled {
            continue;
        }
        match r.kind {
            BcKind::Inlet => has_inlet = true,
            BcKind::Outlet => has_outlet = true,
            BcKind::ChtWall | BcKind::RadiationWall => has_cht = true,
            _ => {}
        }
    }

    let z_mid = (min.z + max.z) * 0.5;
    let y0 = min.y + ext_v.y * 0.12;
    let y1 = max.y - ext_v.y * 0.12;

    if has_inlet {
        let n = 5usize;
        let x_in = min.x - (arrow_scale as f64) * 1.95;
        for i in 0..n {
            let t = i as f64 / (n - 1) as f64;
            let p = DVec3::new(x_in, y0 + (y1 - y0) * t, z_mid);
            insts.push(ArrowInstanceGpu {
                origin: camera_relative_f32(p, origin),
                scale: arrow_scale * 0.92,
                dir: [1.0_f32, 0.0_f32, 0.0_f32],
                _pad: 0.0_f32,
                color: [0.05_f32, 0.34_f32, 0.99_f32, 1.0_f32], // Electric Blue Flow In (+X)
            });
        }
    }

    if has_outlet {
        let n = 5usize;
        let x_out = max.x + (arrow_scale as f64) * 0.22;
        for i in 0..n {
            let t = i as f64 / (n - 1) as f64;
            let p = DVec3::new(x_out, y0 + (y1 - y0) * t, z_mid);
            insts.push(ArrowInstanceGpu {
                origin: camera_relative_f32(p, origin),
                scale: arrow_scale * 0.86,
                dir: [1.0_f32, 0.0_f32, 0.0_f32],
                _pad: 0.0_f32,
                color: [0.34_f32, 0.64_f32, 0.99_f32, 1.0_f32], // Sky Blue Flow Out (+X)
            });
        }
    }

    if has_cht {
        let n = 5usize;
        let x_cht = min.x + ext_v.x * 0.24;
        let cht_dir = Vec3::new(-0.25_f32, 0.0_f32, 0.968_f32).normalize().to_array();
        for i in 0..n {
            let t = (i as f64 + 0.5_f64) / n as f64;
            let y = y0 + (y1 - y0) * t;
            // Anchor on front/suction surface mid-chord, staggered cleanly from upstream Flow In
            let p = DVec3::new(x_cht, y, max.z + (arrow_scale as f64) * 0.14);
            insts.push(ArrowInstanceGpu {
                origin: camera_relative_f32(p, origin),
                scale: arrow_scale * 0.78,
                dir: cht_dir,
                _pad: 0.0_f32,
                color: [0.99_f32, 0.36_f32, 0.02_f32, 1.0_f32], // Vivid Orange Heat Flux q_w
            });
        }
    }

    // MRF tangential spin arrows when MRF gizmo is active
    if gizmos.show_any && gizmos.mrf.enabled {
        let c = Vec3::from(camera_relative_f32(DVec3::from(gizmos.mrf.center), origin));
        let r = gizmos.mrf.radius_m as f32;
        for i in 0..4 {
            let a = TAU * (i as f32 / 4.0);
            let p = c + Vec3::new(r * a.cos(), 0.0, r * a.sin());
            let tan = Vec3::new(-a.sin(), 0.0, a.cos());
            insts.push(ArrowInstanceGpu {
                origin: p.to_array(),
                scale: arrow_scale * 1.15,
                dir: tan.to_array(),
                _pad: 0.0,
                color: [0.35, 0.15, 0.96, 1.0],
            });
        }
    }
    insts
}
