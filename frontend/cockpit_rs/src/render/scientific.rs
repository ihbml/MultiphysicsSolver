//! Milestone M3 Unlit Scientific GPU rendering pass (`scientific_shaders.wgsl`).
//! Renders scalar fields with exact 256×1 Oklab LUT parity, zero lighting/ACES/alpha,
//! section plane clipping with Amber rim & hatched cutaway interior, and flat cell quality.

use bytemuck::{Pod, Zeroable};
use eframe::wgpu;
use eframe::wgpu::util::DeviceExt;

use crate::render::colormaps::{build_lut_rgba, pick_signal_color, ColormapId};

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct SciUniforms {
    pub range: [f32; 4],        // x=min, y=max, z=bands, w=rim_width
    pub flags: [u32; 4],        // x=bitmask (1=flat, 2=iso, 4=oor, 8=clip, 16=cap_hatch)
    pub plane_origin: [f32; 4], // xyz relative to render origin
    pub plane_normal: [f32; 4], // xyz unit normal
    pub nan_color: [f32; 4],    // rgb linear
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
    sci_bgl: wgpu::BindGroupLayout,
    uniform_buf: wgpu::Buffer,
    lut_tex: wgpu::Texture,
    lut_view: wgpu::TextureView,
    lut_sampler: wgpu::Sampler,
    vert_scalar_buf: wgpu::Buffer,
    cell_scalar_buf: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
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
            sci_bgl,
            uniform_buf,
            lut_tex,
            lut_view,
            lut_sampler,
            vert_scalar_buf,
            cell_scalar_buf,
            bind_group,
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

    pub fn upload_lut(&self, queue: &wgpu::Queue, cmap: ColormapId, discrete_bands: u32) {
        let bytes = build_lut_rgba(cmap, discrete_bands);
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
}
