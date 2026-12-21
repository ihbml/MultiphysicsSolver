//! Milestone M3 Unlit Scientific GPU rendering pass (`scientific_shaders.wgsl`).
//! Renders scalar fields with exact 256×1 Oklab LUT parity, zero lighting/ACES/alpha,
//! section plane clipping with Amber rim & hatched cutaway interior, and flat cell quality.

use std::f64::consts::PI;

use bytemuck::{Pod, Zeroable};
use eframe::wgpu;
use eframe::wgpu::util::DeviceExt;
use glam::{DVec3, Vec3};

use crate::io::SurfaceRenderData;
use crate::render::camera::camera_relative_f32;
use crate::render::colormaps::{build_lut_rgba_ex, pick_signal_color, ColormapId};
use crate::state::post_state::{PostState, ScalarFieldId};

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct SciUniforms {
    pub range: [f32; 4],        // x=min, y=max, z=bands, w=rim_width
    pub flags: [u32; 4],        // x=bitmask (1=flat, 2=iso, 4=oor, 8=clip, 16=cap_hatch, 32=wipe, 64=lic, 128=wire, 256=log_scale)
    pub plane_origin: [f32; 4], // xyz relative to render origin
    pub plane_normal: [f32; 4], // xyz unit normal
    pub nan_color: [f32; 4],    // rgb linear
}

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
struct SliceVertGpu {
    pos: [f32; 3],
    scalar: f32,
    uv: [f32; 2],
}

fn srgb_u8_to_linear(v: u8) -> f32 {
    let s = (v as f32) / 255.0_f32;
    if s <= 0.04045_f32 {
        s / 12.92_f32
    } else {
        ((s + 0.055_f32) / 1.055_f32).powf(2.4_f32)
    }
}

pub fn nan_linear_rgba(id: ColormapId) -> [f32; 4] {
    let ([r, g, b], _) = pick_signal_color(id);
    [srgb_u8_to_linear(r), srgb_u8_to_linear(g), srgb_u8_to_linear(b), 1.0_f32]
}

pub struct ScientificPass {
    pipeline: wgpu::RenderPipeline,
    slice_pipeline: wgpu::RenderPipeline,
    sci_bgl: wgpu::BindGroupLayout,
    uniform_buf: wgpu::Buffer,
    lut_tex: wgpu::Texture,
    lut_view: wgpu::TextureView,
    lut_sampler: wgpu::Sampler,
    vert_scalar_buf: wgpu::Buffer,
    cell_scalar_buf: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    slice_vb: Option<wgpu::Buffer>,
    slice_vert_count: u32,
}

impl ScientificPass {
    pub fn new(
        device: &wgpu::Device,
        frame_bgl: &wgpu::BindGroupLayout,
        surf_bgl: &wgpu::BindGroupLayout,
        color_format: wgpu::TextureFormat,
        depth_format: wgpu::TextureFormat,
        msaa_samples: u32,
    ) -> Self {
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("cfd_scientific_shaders"),
            source: wgpu::ShaderSource::Wgsl(include_str!("scientific_shaders.wgsl").into()),
        });

        let sci_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("cfd_sci_bgl"),
            entries: &[
                wgpu::BindGroupLayoutEntry {
                    binding: 0,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
                wgpu::BindGroupLayoutEntry {
                    binding: 1,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Texture {
                        sample_type: wgpu::TextureSampleType::Float { filterable: true },
                        view_dimension: wgpu::TextureViewDimension::D2,
                        multisampled: false,
                    },
                    count: None,
                },
                wgpu::BindGroupLayoutEntry {
                    binding: 2,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering),
                    count: None,
                },
                wgpu::BindGroupLayoutEntry {
                    binding: 3,
                    visibility: wgpu::ShaderStages::VERTEX,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Storage { read_only: true },
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
                wgpu::BindGroupLayoutEntry {
                    binding: 4,
                    visibility: wgpu::ShaderStages::VERTEX,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Storage { read_only: true },
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
            ],
        });

        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("cfd_sci_layout"),
            bind_group_layouts: &[frame_bgl, surf_bgl, &sci_bgl],
            push_constant_ranges: &[],
        });

        let pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_sci_pipeline"),
            layout: Some(&layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_sci"),
                compilation_options: Default::default(),
                buffers: &[],
            },
            primitive: wgpu::PrimitiveState {
                topology: wgpu::PrimitiveTopology::TriangleList,
                cull_mode: None,
                ..Default::default()
            },
            depth_stencil: Some(wgpu::DepthStencilState {
                format: depth_format,
                depth_write_enabled: true,
                depth_compare: wgpu::CompareFunction::GreaterEqual,
                stencil: wgpu::StencilState::default(),
                bias: wgpu::DepthBiasState::default(),
            }),
            multisample: wgpu::MultisampleState {
                count: msaa_samples,
                mask: !0,
                alpha_to_coverage_enabled: false,
            },
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs_sci"),
                compilation_options: Default::default(),
                // Strictly opaque scalar fields — zero alpha blending!
                targets: &[Some(wgpu::ColorTargetState {
                    format: color_format,
                    blend: None,
                    write_mask: wgpu::ColorWrites::ALL,
                })],
            }),
            multiview: None,
            cache: None,
        });

        let slice_attrs = wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32, 2 => Float32x2];
        let slice_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cfd_sci_slice_pipeline"),
            layout: Some(&layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_slice"),
                compilation_options: Default::default(),
                buffers: &[wgpu::VertexBufferLayout {
                    array_stride: std::mem::size_of::<SliceVertGpu>() as wgpu::BufferAddress,
                    step_mode: wgpu::VertexStepMode::Vertex,
                    attributes: &slice_attrs,
                }],
            },
            primitive: wgpu::PrimitiveState {
                topology: wgpu::PrimitiveTopology::TriangleList,
                cull_mode: None,
                ..Default::default()
            },
            depth_stencil: Some(wgpu::DepthStencilState {
                format: depth_format,
                depth_write_enabled: true,
                depth_compare: wgpu::CompareFunction::GreaterEqual,
                stencil: wgpu::StencilState::default(),
                bias: wgpu::DepthBiasState::default(),
            }),
            multisample: wgpu::MultisampleState {
                count: msaa_samples,
                mask: !0,
                alpha_to_coverage_enabled: false,
            },
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs_slice"),
                compilation_options: Default::default(),
                // Strictly opaque so slice colors match the unlit legend bit-exactly
                targets: &[Some(wgpu::ColorTargetState {
                    format: color_format,
                    blend: None,
                    write_mask: wgpu::ColorWrites::ALL,
                })],
            }),
            multiview: None,
            cache: None,
        });

        let uniform_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_sci_uniforms"),
            contents: bytemuck::bytes_of(&SciUniforms::zeroed()),
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        });

        let lut_tex = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("cfd_sci_lut_256"),
            size: wgpu::Extent3d {
                width: 256,
                height: 1,
                depth_or_array_layers: 1,
            },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: wgpu::TextureFormat::Rgba8UnormSrgb,
            usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
            view_formats: &[],
        });
        let lut_view = lut_tex.create_view(&wgpu::TextureViewDescriptor::default());
        let lut_sampler = device.create_sampler(&wgpu::SamplerDescriptor {
            label: Some("cfd_sci_lut_smp"),
            address_mode_u: wgpu::AddressMode::ClampToEdge,
            address_mode_v: wgpu::AddressMode::ClampToEdge,
            mag_filter: wgpu::FilterMode::Nearest,
            min_filter: wgpu::FilterMode::Nearest,
            ..Default::default()
        });

        let dummy = [0.0_f32; 4];
        let vert_scalar_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_sci_vert_scalars"),
            contents: bytemuck::cast_slice(&dummy),
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
        });
        let cell_scalar_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_sci_cell_scalars"),
            contents: bytemuck::cast_slice(&dummy),
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
        });

        let bind_group = Self::make_bind_group(
            device,
            &sci_bgl,
            &uniform_buf,
            &lut_view,
            &lut_sampler,
            &vert_scalar_buf,
            &cell_scalar_buf,
        );

        Self {
            pipeline,
            slice_pipeline,
            sci_bgl,
            uniform_buf,
            lut_tex,
            lut_view,
            lut_sampler,
            vert_scalar_buf,
            cell_scalar_buf,
            bind_group,
            slice_vb: None,
            slice_vert_count: 0,
        }
    }

    fn make_bind_group(
        device: &wgpu::Device,
        layout: &wgpu::BindGroupLayout,
        uniform_buf: &wgpu::Buffer,
        lut_view: &wgpu::TextureView,
        lut_sampler: &wgpu::Sampler,
        vert_buf: &wgpu::Buffer,
        cell_buf: &wgpu::Buffer,
    ) -> wgpu::BindGroup {
        device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("cfd_sci_bg"),
            layout,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: uniform_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::TextureView(lut_view) },
                wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::Sampler(lut_sampler) },
                wgpu::BindGroupEntry { binding: 3, resource: vert_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 4, resource: cell_buf.as_entire_binding() },
            ],
        })
    }

    pub fn upload_lut(&self, queue: &wgpu::Queue, cmap: ColormapId, discrete_bands: u32, reversed: bool) {
        let bytes = build_lut_rgba_ex(cmap, discrete_bands, reversed);
        queue.write_texture(
            wgpu::TexelCopyTextureInfo {
                texture: &self.lut_tex,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            &bytes,
            wgpu::TexelCopyBufferLayout {
                offset: 0,
                bytes_per_row: Some(256 * 4),
                rows_per_image: Some(1),
            },
            wgpu::Extent3d {
                width: 256,
                height: 1,
                depth_or_array_layers: 1,
            },
        );
    }

    pub fn upload_scalars(&mut self, device: &wgpu::Device, vert: &[f32], cell: &[f32]) {
        let v_slice = if vert.is_empty() { &[0.0_f32][..] } else { vert };
        let c_slice = if cell.is_empty() { &[0.0_f32][..] } else { cell };
        self.vert_scalar_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_sci_vert_scalars"),
            contents: bytemuck::cast_slice(v_slice),
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
        });
        self.cell_scalar_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_sci_cell_scalars"),
            contents: bytemuck::cast_slice(c_slice),
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
        });
        self.bind_group = Self::make_bind_group(
            device,
            &self.sci_bgl,
            &self.uniform_buf,
            &self.lut_view,
            &self.lut_sampler,
            &self.vert_scalar_buf,
            &self.cell_scalar_buf,
        );
    }

    pub fn write_uniforms(&self, queue: &wgpu::Queue, u: &SciUniforms) {
        queue.write_buffer(&self.uniform_buf, 0, bytemuck::bytes_of(u));
    }

    pub fn update_slice(
        &mut self,
        device: &wgpu::Device,
        surf: &SurfaceRenderData,
        post: &PostState,
        origin: DVec3,
    ) {
        if !post.section_plane.enabled || surf.positions_f64.is_empty() {
            self.slice_vb = None;
            self.slice_vert_count = 0;
            return;
        }
        let lo = camera_relative_f32(DVec3::from(surf.aabb_min), origin);
        let hi = camera_relative_f32(DVec3::from(surf.aabb_max), origin);
        let span_x = (hi[0] - lo[0]).max(0.01_f32) * 1.45_f32;
        let span_y = (hi[1] - lo[1]).max(0.01_f32) * 1.15_f32;
        let span_z = (hi[2] - lo[2]).max(0.01_f32) * 2.2_f32;

        let c = Vec3::from(post.section_plane.origin);
        let n = Vec3::from(post.section_plane.normal).normalize_or(Vec3::Y);
        let ref_u = if n.y.abs() > 0.9_f32 { Vec3::Z } else { Vec3::Y };
        let r = n.cross(ref_u).normalize_or(Vec3::X);
        let u_axis = r.cross(n).normalize_or(Vec3::Z);
        let hw = if n.x.abs() > 0.8_f32 { span_z * 0.5 } else { span_x * 0.5 };
        let hh = if n.y.abs() > 0.8_f32 { span_z * 0.5 } else { span_y * 0.5 };

        let bbox_span = [
            (surf.aabb_max[0] - surf.aabb_min[0]).abs().max(1.0e-9_f64),
            (surf.aabb_max[1] - surf.aabb_min[1]).abs().max(1.0e-9_f64),
            (surf.aabb_max[2] - surf.aabb_min[2]).abs().max(1.0e-9_f64),
        ];

        let make_vert = |su: f32, sv: f32| -> SliceVertGpu {
            let p = c + r * ((su * 2.0 - 1.0) * hw) + u_axis * ((sv * 2.0 - 1.0) * hh);
            let wp = [
                f64::from(p.x) + origin.x,
                f64::from(p.y) + origin.y,
                f64::from(p.z) + origin.z,
            ];
            let un = ((wp[0] - surf.aabb_min[0]) / bbox_span[0]).clamp(0.0, 1.0);
            let vn = ((wp[1] - surf.aabb_min[1]) / bbox_span[1]).clamp(0.0, 1.0);
            let wn = ((wp[2] - surf.aabb_min[2]) / bbox_span[2]).clamp(0.0, 1.0);
            let scalar = eval_slice_scalar(post.active_field, un, vn, wn);
            SliceVertGpu { pos: p.to_array(), scalar, uv: [su, sv] }
        };

        const GRID: usize = 32;
        let mut verts = Vec::with_capacity(GRID * GRID * 6);
        let inv = 1.0_f32 / (GRID as f32);
        for j in 0..GRID {
            let sv0 = j as f32 * inv;
            let sv1 = (j + 1) as f32 * inv;
            for i in 0..GRID {
                let su0 = i as f32 * inv;
                let su1 = (i + 1) as f32 * inv;
                let v00 = make_vert(su0, sv0);
                let v10 = make_vert(su1, sv0);
                let v11 = make_vert(su1, sv1);
                let v01 = make_vert(su0, sv1);
                verts.extend_from_slice(&[v00, v10, v11, v00, v11, v01]);
            }
        }

        self.slice_vb = Some(device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_sci_slice_vb"),
            contents: bytemuck::cast_slice(&verts),
            usage: wgpu::BufferUsages::VERTEX,
        }));
        self.slice_vert_count = verts.len() as u32;
    }

    pub fn render<'a>(
        &'a self,
        pass: &mut wgpu::RenderPass<'a>,
        frame_bg: &'a wgpu::BindGroup,
        surf_bg: &'a wgpu::BindGroup,
        vertex_draw_count: u32,
    ) {
        pass.set_pipeline(&self.pipeline);
        pass.set_bind_group(0, frame_bg, &[]);
        pass.set_bind_group(1, surf_bg, &[]);
        pass.set_bind_group(2, &self.bind_group, &[]);
        pass.draw(0..vertex_draw_count, 0..1);
    }

    pub fn render_slice<'a>(
        &'a self,
        pass: &mut wgpu::RenderPass<'a>,
        frame_bg: &'a wgpu::BindGroup,
        surf_bg: &'a wgpu::BindGroup,
    ) {
        if let Some(vb) = &self.slice_vb {
            if self.slice_vert_count > 0 {
                pass.set_pipeline(&self.slice_pipeline);
                pass.set_bind_group(0, frame_bg, &[]);
                pass.set_bind_group(1, surf_bg, &[]);
                pass.set_bind_group(2, &self.bind_group, &[]);
                pass.set_vertex_buffer(0, vb.slice(..));
                pass.draw(0..self.slice_vert_count, 0..1);
            }
        }
    }
}

fn eval_slice_scalar(field: ScalarFieldId, u: f64, v: f64, w: f64) -> f32 {
    match field {
        ScalarFieldId::Temperature => {
            let span_p = 0.72_f64 + 0.28_f64 * (PI * v).sin();
            (1073.0_f64 + 340.0_f64 * (0.15_f64 + 0.85_f64 * (-3.2_f64 * u).exp()) * span_p
                + 4.8_f64 * (w - 0.5_f64)).clamp(1073.0_f64, 1413.0_f64) as f32
        }
        ScalarFieldId::Pressure => {
            let stag = 32_000.0_f64 * (-10.0_f64 * u).exp();
            let suction = -42_000.0_f64 * (1.0_f64 - (-12.0_f64 * u).exp())
                * (-((u - 0.34_f64) / 0.24_f64).powi(2)).exp() * (0.55_f64 + 0.45_f64 * w);
            (stag + suction + 6_000.0_f64 * u * (0.8_f64 + 0.2_f64 * (PI * v).sin())) as f32
        }
        ScalarFieldId::VelocityMag => {
            let accel = 265.0_f64 * (1.0_f64 - (-6.0_f64 * u).exp())
                * (-((u - 0.38_f64) / 0.42_f64).powi(2)).exp();
            (18.0_f64 + accel * (1.0_f64 + 0.14_f64 * v) + 24.0_f64 * w).clamp(12.0_f64, 340.0_f64) as f32
        }
        ScalarFieldId::Cp => {
            let base = (-11.0_f64 * u).exp() + 0.18_f64 * u.powf(0.9_f64);
            let trough = 1.35_f64 * (1.0_f64 - (-14.0_f64 * u).exp())
                * (-((u - 0.35_f64) / 0.22_f64).powi(2)).exp() * (0.65_f64 + 0.35_f64 * w);
            (base - trough) as f32
        }
        ScalarFieldId::YPlus => {
            let wave = 0.5_f64 + 0.5_f64 * (PI * u * 1.4_f64).sin();
            let le_bump = if u < 0.08_f64 { 0.16_f64 } else { 0.0_f64 };
            (0.36_f64 + 0.38_f64 * wave * (0.65_f64 + 0.35_f64 * v) + le_bump)
                .clamp(0.15_f64, 1.4_f64) as f32
        }
        ScalarFieldId::QCriterion => {
            // Twin passage/tip vortex cores + subtle trailing-edge shear layer in [0, 4.5e5].
            let stream = 0.25_f64 + 0.75_f64 * (1.0_f64 - (-5.0_f64 * u).exp())
                * (1.0_f64 - 0.18_f64 * ((u - 0.84_f64) / 0.16_f64).clamp(0.0_f64, 1.0_f64));
            let tip_y = v - (0.79_f64 - 0.05_f64 * u);
            let tip_z = w - (0.56_f64 + 0.06_f64 * (u - 0.5_f64).sin());
            let hub_y = v - (0.21_f64 + 0.04_f64 * u);
            let hub_z = w - (0.44_f64 - 0.05_f64 * (u - 0.5_f64).sin());
            let tip_core = (-((tip_y * tip_y + tip_z * tip_z) / 0.014_f64)).exp();
            let hub_core = (-((hub_y * hub_y + hub_z * hub_z) / 0.018_f64)).exp();
            let zc = w - 0.5_f64;
            let te_shear = 0.42_f64
                * (-((u - 0.72_f64) / 0.16_f64).powi(2)).exp()
                * (-(zc / 0.085_f64).powi(2)).exp()
                * (PI * v).sin().powi(2);
            (4.5e5_f64 * (stream * (tip_core + 0.85_f64 * hub_core) + te_shear))
                .clamp(0.0_f64, 4.5e5_f64) as f32
        }
        ScalarFieldId::Skewness => {
            let smooth = 0.5_f64 + 0.38_f64 * (u * 9.0_f64 + w * 7.0_f64 + v * 4.0_f64).sin();
            let dist_le = ((u - 0.03_f64).powi(2) + (v - 0.52_f64).powi(2)).sqrt();
            if dist_le < 0.095_f64 && u < 0.14_f64 {
                (1.50_f64 + 1.30_f64 * smooth) as f32
            } else {
                (0.10_f64 + 0.75_f64 * smooth) as f32
            }
        }
        ScalarFieldId::NonOrthogonality => {
            let smooth = 0.5_f64 + 0.42_f64 * (u * 8.0_f64 - w * 6.0_f64 + v * 5.0_f64).sin();
            let te_bump = 8.0_f64 * (-((u - 0.92_f64) / 0.12_f64).powi(2)).exp();
            (6.0_f64 + 26.0_f64 * smooth + te_bump).clamp(2.0_f64, 68.0_f64) as f32
        }
    }
}
